"""JSON 控制文件驱动的组合运行器。

将“读配置 → 导入片段 → 选择 core → 运行组合 → 写库 → 校验 → 可选导出”
封装为 :class:`ControlFileRunner`，脚本只保留参数解析和结果打印。

控制文件字段见 ``controls/README.md``；路径均相对于执行命令的当前目录。
"""

from __future__ import annotations

import csv
import json
import time
import uuid
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import dataclass, field, fields, replace
from pathlib import Path

from . import provenance, selection, templates
from .assembly import run_assembly
from .core_preparation import CorePreparation
from .config import (
    AssemblyConfig, CoreSpec, AssessConfig, SpliceConfig, FfFilterConfig, XtbFilterConfig,
    IngestConfig,
    PrepConfig,
    assembly_config_from_dict,
    splice_config_from_dict,
    ff_filter_config_from_dict,
    xtb_filter_config_from_dict,
)
from .db import Database
from .export import ProductExporter
from .fragments import FragmentLibrary
from .pipeline import FragmentIngestor
from .models import ProductRecord
from .symmetric import AutoCoreSelector


class ControlFileError(ValueError):
    """控制文件/运行前置条件不合法。"""


@dataclass
class ControlRunReport:
    """一次控制文件执行的汇总结果。"""

    control_path: Path
    run_ids: list[str] = field(default_factory=list)
    imported_fragments: list[str] = field(default_factory=list)
    auto_cores: list[str] = field(default_factory=list)
    core_preparation: dict = field(default_factory=dict)
    ingest_summary: dict = field(default_factory=dict)
    skipped_runs: list[dict] = field(default_factory=list)
    products: list[ProductRecord] = field(default_factory=list)
    verification_ok: int = 0
    verified_records: int = 0
    redundant_records: int = 0
    verification_errors: list[dict] = field(default_factory=list)
    run_summaries: list[dict] = field(default_factory=list)
    exported_files: list[str] = field(default_factory=list)
    error: str | None = None

    def summary(self) -> dict:
        return {
            "ok": self.ok, "control": str(self.control_path), "run_ids": self.run_ids,
            "imported_fragments": self.imported_fragments, "auto_cores": self.auto_cores,
            "core_preparation": self.core_preparation,
            "ingest": self.ingest_summary, "skipped_runs": self.skipped_runs, "runs": self.run_summaries,
            "products": len(self.products), "statuses": self.statuses,
            "unique_structures": len({p.inchi_key or p.smiles for p in self.products}),
            "verification_ok": self.verification_ok, "verification_errors": self.verification_errors,
            "verified_records": self.verified_records, "redundant_records": self.redundant_records,
            "exported_files": self.exported_files, "error": self.error,
        }

    @property
    def ok(self) -> bool:
        return self.error is None and self.verification_ok == len(self.products)

    @property
    def statuses(self) -> dict[str, int]:
        counts: dict[str, int] = {}
        for product in self.products:
            counts[product.status] = counts.get(product.status, 0) + 1
        return counts


def _is_core_filter_failure(error: str | None) -> bool:
    """两片段 core 在构建/几何过滤阶段失败时，允许跳过该 core 继续下一个。"""
    text = str(error or "")
    return ("两片段核心" in text or "两片段 core" in text) and (
        "二面角" in text or "优化失败" in text or "构建失败" in text
    )


def _run_assembly_job(task) -> dict:
    """子进程入口：打开同一个 prod_db，运行一个独立组合 run。"""
    target_db, _core_id, _layers, config, prepared_core = task
    db = Database(Path(target_db), create=False)
    try:
        library = FragmentLibrary(list(db.list_fragments(limit=None)))
        result = run_assembly(db, library, config, prepared_core=prepared_core)
        return {
            "run_id": result.run_id,
            "ok": bool(result.ok),
            "error": result.error,
            "core_id": _core_id,
            "layers": _layers,
        }
    finally:
        db.close()


class ControlFileRunner:
    """按控制文件运行一次（或一组）组合。

    职责边界：
    * 只负责“组合并写入 SQLite”；CSV/SDF/PNG 默认不生成；
    * 可以运行固定 core，也可以根据 ``auto_core`` 从片段库自动挑选
      单片段/双片段对称 core；
    * 最后调用 :mod:`molassembly.provenance` 回放校验每个最终产物。

    Args:
        control_path: JSON 控制文件路径。
    """

    def __init__(self, control_path: str | Path) -> None:
        self.control_path = Path(control_path).expanduser().resolve()
        if not self.control_path.exists():
            raise FileNotFoundError(f"控制文件不存在: {self.control_path}")
        self.control: dict = json.loads(self.control_path.read_text(encoding="utf-8"))
        if not isinstance(self.control, dict):
            raise ControlFileError("控制文件顶层必须是 JSON 对象")
        self._input_ids: set[str] = set()
        self.input_csv = self._resolve(self.control.get("input_csv") or self.control.get("csv"))
        # 新格式：frag_db + prod_db；兼容旧格式：source_db + db
        self.target_db_path = self._resolve(self.control.get("prod_db") or self.control.get("db"))
        frag_db = self._resolve(self.control.get("frag_db") or self.control.get("source_db"))
        if not self.target_db_path:
            raise ControlFileError("控制文件缺少 prod_db（或旧字段 db）")
        if self.input_csv and frag_db is None:
            frag_db = self.target_db_path.with_name(self.target_db_path.stem + "_fragments.db")
        if not self.input_csv and frag_db is None:
            raise ControlFileError("控制文件需要 frag_db/source_db 或 input_csv")
        self.source_db = frag_db
        if self.input_csv and self.source_db.resolve() == self.target_db_path.resolve():
            raise ControlFileError("input_csv 模式下 frag_db 与 prod_db 必须是不同的数据库")
        if not self.input_csv and not self.source_db.exists():
            raise ControlFileError(f"frag_db/source_db 不存在: {self.source_db}")

    def validate(self):
        """Read-only validation. Execute before ingest and before any clean operation."""
        data = self.control

        def boolean_fields(obj, names, prefix):
            for name in set(obj).intersection(names):
                if not isinstance(obj[name], bool):
                    raise ControlFileError(f"{prefix}.{name} 必须为 true 或 false")

        def check(obj, allowed, prefix):
            if not isinstance(obj, dict):
                raise ControlFileError(f"{prefix} 需要 JSON 对象")
            invalid = sorted(set(obj) - set(allowed) - {"_comment", "description"})
            if invalid:
                raise ControlFileError(f"{prefix} 未知字段 {invalid}")

        check(data, {"input_csv", "csv", "frag_db", "source_db", "prod_db", "db", "clean",
                     "fragments", "ingest", "parallel_runs", "auto_core", "assembly", "output",
                     "run_id"}, "control")
        for new, legacy in (("input_csv", "csv"), ("frag_db", "source_db"), ("prod_db", "db")):
            if new in data and legacy in data:
                raise ControlFileError(f"请只使用 {new} 或 {legacy} 其中一个字段")
        if not isinstance(data.get("clean", False), bool):
            raise ControlFileError("clean 必须是布尔值")
        if (self.source_db == self.target_db_path and data.get("clean")):
            raise ControlFileError("clean=true 不可清理片段来源库")
        if data.get("fragments") == "input" and not self.input_csv:
            raise ControlFileError("fragments=input 需要 input_csv")
        if ("fragments" in data and data["fragments"] not in ("input", "all", "*")
                and not isinstance(data["fragments"], list)):
            raise ControlFileError("fragments 需要 all、input 或片段 ID 列表")
        if type(data.get("parallel_runs", 1)) is not int or data.get("parallel_runs", 1) < 1:
            raise ControlFileError("parallel_runs 必须为正整数")
        output = data.get("output", {})
        check(output, {"sdf", "csv", "png", "summary_json", "merge_runs", "unique_structures"}, "output")
        boolean_fields(output, ("merge_runs", "unique_structures"), "output")
        reserved = {self.input_csv, self.control_path}
        if self.target_db_path in reserved or self.source_db in reserved:
            raise ControlFileError("数据库路径不可与输入 CSV 或控制文件相同")
        reserved.update((self.source_db, self.target_db_path))
        for key in ("sdf", "csv", "png", "summary_json"):
            path = self._resolve(output.get(key))
            if path:
                if path in reserved:
                    raise ControlFileError(f"output.{key} 与输入、数据库或其他输出文件同名")
                reserved.add(path)

        ingest = data.get("ingest", {})
        check(ingest, {"method", "ff", "ff_max_iters", "seed", "workers", "smiles_col", "name_col", "id_col",
                       "xtb_bin", "xtb_gfn", "xtb_timeout_sec", "xtb_extra_args", "require_xtb", "strict",
                       "site_elements", "include_methyl", "allow_unsaturated_2h_as_1h", "limit", "overwrite"}, "ingest")
        boolean_fields(ingest, ("strict", "require_xtb", "include_methyl", "allow_unsaturated_2h_as_1h",
                                "overwrite"), "ingest")
        if ingest.get("method", "ff") not in ("auto", "ff", "xtb", "none"):
            raise ControlFileError("ingest.method 需要 auto、ff、xtb 或 none")
        for key in ("workers", "ff_max_iters", "limit"):
            value = ingest.get(key)
            if value is not None and (type(value) is not int or value < (0 if key == "workers" else 1)):
                raise ControlFileError(f"ingest.{key} 取值无效")
        if self.input_csv:
            with self.input_csv.open(newline="", encoding="utf-8-sig") as handle:
                header = next(csv.reader(handle), [])
            if len(header) != len(set(header)):
                raise ControlFileError("CSV 表头含有重复列名")
            for key in ("smiles_col", "id_col", "name_col"):
                required = ingest.get(key)
                if key == "smiles_col" and not required:
                    required = next((name for name in header if name.lower() == "smiles"), "smiles")
                if required and required not in header:
                    raise ControlFileError(f"CSV 找不到 {key} 指定的列 {required}")
        assembly = data.get("assembly", {})
        check(assembly, {f.name for f in fields(AssemblyConfig)}, "assembly")
        for key, cls in (("assess", AssessConfig), ("splice", SpliceConfig), ("core", CoreSpec),
                         ("xtb_filter", XtbFilterConfig), ("ff_filter", FfFilterConfig),
                         ("core_xtb_filter", XtbFilterConfig), ("core_ff_filter", FfFilterConfig)):
            check(assembly.get(key, {}), {f.name for f in fields(cls)}, f"assembly.{key}")
        if assembly.get("fragment_ids") is not None and not isinstance(assembly["fragment_ids"], list):
            raise ControlFileError("assembly.fragment_ids 需要 ID 列表")
        core = assembly.get("core", {})
        for key in ("units", "open_sites", "joins", "edges"):
            if core.get(key) is not None and not isinstance(core[key], list):
                raise ControlFileError(f"assembly.core.{key} 需要列表")
        if core.get("open_sites") is not None:
            sites = core["open_sites"]
            if len(sites) != 2 or any(type(i) is not int or i < 0 for i in sites) or sites[0] == sites[1]:
                raise ControlFileError("core.open_sites 需要两个不同的非负位点序号")
        if type(core.get("join_bond_type", 0)) is not int:
            raise ControlFileError("core.join_bond_type 需要整数")
        if not core.get("edges") and core.get("units"):
            units, joins = core["units"], core.get("joins", [])
            if len(units) > 2 or len(joins) != len(units) - 1 or any(
                not isinstance(pair, list) or len(pair) != 2 or
                any(type(i) is not int or i < 0 for i in pair) for pair in joins
            ):
                raise ControlFileError("线性核心支持一个单元，或两个单元和一对 core.joins 位点序号")
        auto = data.get("auto_core")
        if auto is not None and not isinstance(auto, (bool, dict)):
            raise ControlFileError("auto_core 需要 JSON 对象或布尔值")
        if auto and assembly.get("core"):
            raise ControlFileError("请在 auto_core 和 assembly.core 中选择一种核心定义")
        if not auto and not (assembly.get("core") or {}).get("units"):
            raise ControlFileError("缺少 assembly.core.units 或 auto_core")
        if isinstance(auto, dict):
            check(auto, {"types", "max_per_type", "pick_mode", "all_sites", "pick_seed", "symmetric",
                         "enumerate_ez", "max_stereoisomers", "preserve_assigned_stereo", "initial_clash_scale",
                         "join_bond_type", "double_bond_only", "dedupe_cores", "open_bond_type", "opposite_units",
                         "dedupe_site_pairs", "ff_filter", "xtb_filter"}, "auto_core")
            boolean_fields(auto, ("all_sites", "symmetric", "double_bond_only", "dedupe_cores",
                                  "dedupe_site_pairs", "opposite_units", "enumerate_ez",
                                  "preserve_assigned_stereo"), "auto_core")
            limit = auto.get("max_stereoisomers", 32)
            if type(limit) is not int or limit < 1:
                raise ControlFileError("auto_core.max_stereoisomers 必须是正整数")
            scale = auto.get("initial_clash_scale", 0.5)
            if type(scale) not in (int, float) or not 0 < scale <= 1:
                raise ControlFileError("auto_core.initial_clash_scale 必须在 (0, 1] 内")
            kinds = auto.get("types", ["single", "double"])
            if isinstance(kinds, str):
                kinds = [kinds]
            if not isinstance(kinds, list) or not kinds or any(t not in ("single", "double") for t in kinds):
                raise ControlFileError("auto_core.types 仅支持 single、double")
            for key in ("open_bond_type", "join_bond_type"):
                order = auto.get(key, 0)
                if type(order) is not int or order not in (0, 1, 2):
                    raise ControlFileError(f"auto_core.{key} 必须为 0、1 或 2")
            limit = auto.get("max_per_type", 1)
            if limit not in ("all", "*", None) and (type(limit) is not int or limit < 1):
                raise ControlFileError("auto_core.max_per_type 必须为正整数或 all")
            if auto.get("pick_mode", "best") not in ("best", "ranked", "distance", "sequential", "random"):
                raise ControlFileError("auto_core.pick_mode 需要 best、sequential 或 random")
            if auto.get("double_bond_only") and auto.get("join_bond_type") == 1:
                raise ControlFileError("auto_core.double_bond_only 与 join_bond_type 冲突")
            if "symmetric" in auto and "symmetric" in assembly and auto["symmetric"] != assembly["symmetric"]:
                raise ControlFileError("auto_core.symmetric 与 assembly.symmetric 冲突")
            for key, cls in (("ff_filter", FfFilterConfig), ("xtb_filter", XtbFilterConfig)):
                check(auto.get(key, {}), {f.name for f in fields(cls)}, f"auto_core.{key}")
        levels = assembly.get("layers", 2)
        levels = levels if isinstance(levels, list) else [levels]
        if not levels or any(type(n) is not int or n < 0 for n in levels):
            raise ControlFileError("assembly.layers 必须为非负整数或非空整数列表")
        for level in levels:
            cfg = self._make_config(layers=level)
            selection.validate(cfg)
            templates.validate_rules(cfg)
            if isinstance(auto, dict) and auto.get("open_bond_type"):
                first = templates.rule_at(cfg, "L", 1).get("bond_order", 0)
                if any(order not in (0, auto["open_bond_type"]) for order in (cfg.splice.bond_type, first)):
                    raise ControlFileError("auto_core.open_bond_type 与第一层键级冲突")
            if not level and cfg.symmetric:
                raise ControlFileError("symmetric=true 需要 layers >= 1")
            if any(x.enabled and y.enabled for x, y in (
                (cfg.ff_filter, cfg.xtb_filter), (cfg.core_ff_filter, cfg.core_xtb_filter)
            )):
                raise ControlFileError("同一步不能同时启用 ff_filter 和 xtb_filter")

    @staticmethod
    def _resolve(path: str | None) -> Path | None:
        return Path(path).expanduser().resolve() if path else None

    @staticmethod
    def _remove_db_files(db_path: Path) -> None:
        for suffix in ("", "-wal", "-shm"):
            target = Path(str(db_path) + suffix)
            if target.exists():
                target.unlink()

    def _ingest_csv(self) -> dict:
        """把 ``input_csv`` 导入 ``frag_db``；CSV 列可自动识别。

        默认使用 MMFF 力场（不依赖外部 xTB）；可用控制文件 ``ingest`` 字段覆盖：
        ``method`` / ``workers`` / ``smiles_col`` / ``name_col`` / ``id_col``。
        """
        assert self.input_csv is not None
        self._input_ids.clear()
        if not self.input_csv.exists():
            raise ControlFileError(f"input_csv 不存在: {self.input_csv}")
        ingest_data = dict(self.control.get("ingest") or {})
        with self.input_csv.open(newline="", encoding="utf-8-sig") as handle:
            header = next(csv.reader(handle), [])
        lower = {str(name).lower(): name for name in header}
        smiles_col = ingest_data.get("smiles_col") or lower.get("smiles", "smiles")
        if smiles_col not in header:
            raise ControlFileError(f"input_csv 缺少 smiles 列；实际列：{header}")
        # 默认不使用 CSV 的 id 作为 fragment_id；只有显式配置 ingest.id_col 才沿用 CSV id。
        id_col = ingest_data.get("id_col", "")
        name_col = ingest_data.get("name_col", "")
        if not name_col and "name" in lower:
            name_col = lower["name"]
        site_elements = ingest_data.get("site_elements", ("C",))
        if isinstance(site_elements, str):
            site_elements = tuple(x.strip() for x in site_elements.split(",") if x.strip())
        else:
            site_elements = tuple(str(x) for x in site_elements)
        config = IngestConfig(
            smiles_col=str(smiles_col),
            name_col=str(name_col),
            id_col=str(id_col),
            site_elements=site_elements,
            include_methyl=bool(ingest_data.get("include_methyl", False)),
            allow_unsaturated_2h_as_1h=bool(ingest_data.get("allow_unsaturated_2h_as_1h", True)),
            limit=(int(ingest_data["limit"]) if ingest_data.get("limit") is not None else None),
            overwrite=bool(ingest_data.get("overwrite", False)),
            prep=PrepConfig(
                method=str(ingest_data.get("method", "ff")),
                ff=str(ingest_data.get("ff", "MMFF")),
                ff_max_iters=int(ingest_data.get("ff_max_iters", 500)),
                seed=int(ingest_data.get("seed", PrepConfig().seed)),
                xtb_bin=str(ingest_data.get("xtb_bin", "xtb")),
                xtb_gfn=str(ingest_data.get("xtb_gfn", "2")),
                xtb_timeout_sec=float(ingest_data.get("xtb_timeout_sec", 900.0)),
                xtb_extra_args=tuple(str(x) for x in (ingest_data.get("xtb_extra_args") or [])),
                require_xtb=bool(ingest_data.get("require_xtb", False)),
                n_workers=int(ingest_data.get("workers", 8)),
            ),
        )
        self.source_db.parent.mkdir(parents=True, exist_ok=True)
        db = Database(self.source_db)
        try:
            report = FragmentIngestor(db, config).run(self.input_csv)
            for row in report.rows:
                if row.state in {"READY", "DUPLICATE"}:
                    frag = (db.get_fragment(row.fragment_id) if row.state == "READY"
                            else db.find_fragment_by_inchi_key(row.inchi_key))
                    if frag is None or frag.inchi_key != row.inchi_key:
                        raise ControlFileError(f"CSV 第 {row.row_index} 行找不到与原始分子身份相符的片段")
                    self._input_ids.add(frag.fragment_id)
            return {
                "errors": [{"row": row.row_index, "error": row.error} for row in report.rows if row.error],
                "run_id": report.run_id,
                "n_rows": report.n_rows,
                "added": report.added,
                "duplicates": report.duplicates,
                "failed": report.failed,
                "counts": dict(report.counts),
            }
        finally:
            db.close()

    def _import_fragments(self, source: Database, target: Database) -> list[str]:
        spec = self.control.get("fragments")
        if spec == "input":
            needed = set(self._input_ids)
        elif spec in ("all", "*") or spec is None:
            needed = {fragment.fragment_id for fragment in source.list_fragments(limit=None)}
        else:
            needed = {str(x) for x in spec}
        assembly = self.control.get("assembly") or {}
        core = assembly.get("core") or {}
        if isinstance(core, dict):
            needed.update(str(x) for x in core.get("units", []) or [])
        needed.update(str(x) for x in assembly.get("fragment_ids", []) or [])
        for ids in assembly.get("roles", {}).values():
            needed.update(str(x) for x in ids)
        if spec == "input" and needed - self._input_ids:
            raise ControlFileError(f"以下片段不属于本次 CSV {sorted(needed - self._input_ids)}")
        imported: list[str] = []
        for fragment_id in sorted(needed):
            fragment = source.get_fragment(fragment_id)
            if fragment is None:
                raise ControlFileError(f"片段不存在于 source_db: {fragment_id}")
            previous = target.get_fragment(fragment_id)
            if previous is not None and previous.molblock != fragment.molblock:
                raise ControlFileError(f"目标库已有不同的片段 {fragment_id}，请使用新的 prod_db")
            if previous is None:
                target.upsert_fragment(fragment)
            imported.append(fragment_id)
        return imported

    def _make_config(self, core=None, layers: int | None = None) -> AssemblyConfig:
        assembly = dict(self.control.get("assembly") or {})
        if layers is not None:
            assembly["layers"] = int(layers)
        # auto_core 模式不需要显式 core
        if core is not None:
            assembly["core"] = {
                "core_id": core.core_id,
                "units": list(core.units),
                "joins": [list(j) for j in core.joins],
                "join_bond_type": core.join_bond_type,
                "open_sites": list(core.open_sites or []),
            }
        config = assembly_config_from_dict(assembly)
        # auto_core 自己的过滤器只作用于 core join；assembly 的过滤器只作用于后续层。
        # 没有 auto_core 的显式 core 仍沿用旧行为（assembly 过滤器同时作用于 core）。
        auto = self.control.get("auto_core")
        if isinstance(auto, dict):
            if "symmetric" in auto:
                config.symmetric = bool(auto.get("symmetric"))
            config.core_xtb_filter = xtb_filter_config_from_dict(auto.get("xtb_filter"))
            config.core_ff_filter = ff_filter_config_from_dict(auto.get("ff_filter"))
        elif not auto:
            if "core_xtb_filter" not in assembly and "core_ff_filter" not in assembly:
                config.core_xtb_filter = replace(config.xtb_filter)
                config.core_ff_filter = replace(config.ff_filter)
        if self.control.get("run_id"):
            config.run_id = str(self.control["run_id"])
        return config

    def run(self) -> ControlRunReport:
        """执行控制文件并返回汇总报告（不抛业务异常）。"""
        report = ControlRunReport(control_path=self.control_path)
        try:
            self.validate()
            if self.input_csv is not None:
                report.ingest_summary = self._ingest_csv()
                if not self._input_ids or (report.ingest_summary["failed"]
                                           and self.control.get("ingest", {}).get("strict")):
                    raise ControlFileError(f"片段导入失败 {report.ingest_summary['errors'][:3]}")
            self.target_db_path.parent.mkdir(parents=True, exist_ok=True)
            if self.control.get("clean", False):
                if self.target_db_path.exists():
                    # Never unlink a non-database or an unrelated SQLite file.
                    with Database(self.target_db_path, create=False):
                        pass
                self._remove_db_files(self.target_db_path)
            result = self._assemble(report)
            if result.ok:
                self._export_if_requested(result)
            summary_path = self._resolve((self.control.get("output") or {}).get("summary_json"))
            if summary_path:
                summary_path.parent.mkdir(parents=True, exist_ok=True)
                report.exported_files.append(str(summary_path))
                summary_path.write_text(json.dumps(report.summary(), indent=2, ensure_ascii=False) + "\n",
                                        encoding="utf-8")
        except Exception as exc:
            report.error = str(exc)
        return report

    def _assemble(self, report: ControlRunReport) -> ControlRunReport:
        source = Database(self.source_db, create=False)
        target = Database(self.target_db_path)
        try:
            report.imported_fragments = self._import_fragments(source, target)
            library = FragmentLibrary(target.get_fragment(fid) for fid in report.imported_fragments)
            auto = self.control.get("auto_core")
            assembly = dict(self.control.get("assembly") or {})
            raw_layers = assembly.get("layers", 2)
            if isinstance(raw_layers, (list, tuple)):
                layer_values = []
                for value in raw_layers:
                    level = int(value)
                    if level not in layer_values:
                        layer_values.append(level)
                if not layer_values:
                    raise ControlFileError("assembly.layers 列表不能为空")
            else:
                layer_values = [int(raw_layers)]

            jobs: list[tuple[str | None, int | None, AssemblyConfig]] = []
            prepared = {}
            if auto:
                raw_types = auto.get("types", ["single", "double"]) if isinstance(auto, dict) else ["single", "double"]
                if isinstance(raw_types, str):
                    raw_types = [raw_types]
                types = tuple(raw_types)
                raw_limit = auto.get("max_per_type", 1) if isinstance(auto, dict) else 1
                if raw_limit in ("all", "*", None):
                    max_per_type = None
                else:
                    max_per_type = int(raw_limit)
                all_sites = bool(auto.get("all_sites", False)) if isinstance(auto, dict) else False
                pick_mode = str(auto.get("pick_mode", "best")) if isinstance(auto, dict) else "best"
                pick_seed = int(auto.get("pick_seed", 0)) if isinstance(auto, dict) else 0
                join_bond_type = int(auto.get("join_bond_type", 0) or 0) if isinstance(auto, dict) else 0
                if isinstance(auto, dict) and auto.get("double_bond_only"):
                    join_bond_type = 2
                dedupe_cores = bool(auto.get("dedupe_cores", True)) if isinstance(auto, dict) else True
                preparation = CorePreparation(
                    self._make_config(layers=layer_values[0]), auto if isinstance(auto, dict) else {},
                    report.core_preparation, report.skipped_runs,
                )
                cores = AutoCoreSelector(
                    library,
                    preparation=preparation,
                    types=types,
                    max_per_type=max_per_type,
                    all_sites=all_sites,
                    pick_mode=pick_mode,
                    pick_seed=pick_seed,
                    join_bond_type=join_bond_type,
                    dedupe_cores=dedupe_cores, splice=splice_config_from_dict(assembly.get("splice")),
                    dedupe_site_pairs=auto.get("dedupe_site_pairs", True) if isinstance(auto, dict) else True,
                    open_bond_type=int(auto.get("open_bond_type", 0)) if isinstance(auto, dict) else 0,
                    opposite_units=bool(auto.get("opposite_units", False)) if isinstance(auto, dict) else False,
                ).select()
                prepared = preparation.seeds
                if not cores:
                    detail = report.skipped_runs[0]["error"] if report.skipped_runs else "无可用的对称连接"
                    raise ControlFileError(f"auto_core 未找到合格的对称 core，首个原因为 {detail}")
                report.auto_cores = [core.core_id for core in cores]
                for core in cores:
                    for layer_value in layer_values:
                        jobs.append((core.core_id, layer_value, self._make_config(core, layers=layer_value)))
            else:
                for layer_value in layer_values:
                    jobs.append((None, layer_value, self._make_config(layers=layer_value)))

            # 同一个 prod_db 同时跑多个组合 run；SQLite WAL + busy_timeout
            # 让各子进程短事务串行写入，父进程负责汇总/校验。
            parallel_runs = int(self.control.get("parallel_runs", 1) or 1)
            for _, _, cfg in jobs:
                templates.validate_rules(cfg, library)
                if cfg.fragment_ids is None:
                    cfg.fragment_ids = list(report.imported_fragments)
            if len(jobs) > 1 and any(cfg.run_id for _, _, cfg in jobs):
                raise ControlFileError("多个核心或层数的任务不能共用同一个 run_id")
            if parallel_runs > 1 and len(jobs) > 1:
                # fork 子进程可能在同一秒生成相同的短 run_id；父进程统一分配唯一 ID
                batch = f"{time.strftime('%Y%m%d-%H%M%S')}-par-{uuid.uuid4().hex[:6]}"
                for index, (_core_id, _layers, config) in enumerate(jobs):
                    config.run_id = f"{batch}-{index:02d}"

            if parallel_runs > 1 and len(jobs) > 1:
                target.close()
                results = []
                with ProcessPoolExecutor(max_workers=min(parallel_runs, len(jobs))) as pool:
                    futures = {
                        pool.submit(_run_assembly_job, (str(self.target_db_path), core_id, layers,
                                                       cfg, prepared.get(core_id))): (core_id, layers)
                        for core_id, layers, cfg in jobs
                    }
                    for future in as_completed(futures):
                        results.append(future.result())
                target = Database(self.target_db_path, create=False)
                for item in sorted(results, key=lambda x: x["run_id"]):
                    if not item.get("ok"):
                        if auto and _is_core_filter_failure(item.get("error")):
                            report.skipped_runs.append(item)
                            continue
                        raise ControlFileError(
                            f"组合失败（{item.get('core_id')}, layers={item.get('layers')}）：{item.get('error')}"
                        )
                    report.run_ids.append(str(item["run_id"]))
            else:
                for core_id, layer_value, config in jobs:
                    result = run_assembly(target, library, config, prepared_core=prepared.get(core_id))
                    if not result.ok:
                        if auto and _is_core_filter_failure(result.error):
                            report.skipped_runs.append({
                                "core_id": core_id,
                                "layers": layer_value,
                                "error": result.error,
                            })
                            continue
                        raise ControlFileError(
                            f"组合失败（{core_id or 'core'}, layers={layer_value}）：{result.error}"
                        )
                    report.run_ids.append(result.run_id)

            if not report.run_ids and report.skipped_runs:
                raise ControlFileError("所有 core 候选都在构建/几何过滤阶段失败，没有产生组合 run")

            for rid in report.run_ids:
                info = target.get_run(rid)
                stats = {k: v for k, v in info["stats"].items() if k != "final_ids"}
                core = info["config"]["core"]
                if core["core_id"] in prepared:
                    seed = json.loads(prepared[core["core_id"]].seed_json)
                    core = {**core, "ez": seed["ez"], "optimization": seed["optimization"],
                            "stereo_truncated": seed["stereo_truncated"]}
                report.run_summaries.append({"run_id": rid, "core": core,
                                             "status": info["status"], "stats": stats})
                for product in target.iter_products(run_id=rid, kind="product"):
                    if product.status == "reject":
                        continue
                    report.products.append(product)
                    verification = provenance.verify_provenance(target, library, product.product_id)
                    if verification.get("ok"):
                        report.verification_ok += 1
                    else:
                        report.verification_errors.append(verification)
            report.verified_records = report.verification_ok
            if report.verification_errors:
                report.error = f"回放校验失败 {report.verification_errors[:2]}"
            elif self.control.get("output", {}).get("unique_structures", False):
                selected = {}
                for product in report.products:
                    key = product.inchi_key or product.smiles
                    if key not in selected or selection.conformer_rank(product.assessment) < (
                        selection.conformer_rank(selected[key].assessment)
                    ):
                        selected[key] = product
                report.redundant_records = len(report.products) - len(selected)
                report.products = list(selected.values())
                report.verification_ok = len(report.products)
            return report
        except Exception as exc:  # noqa: BLE001 - 控制文件运行边界统一报告
            report.error = str(exc)
            return report
        finally:
            source.close()
            target.close()

    def _export_if_requested(self, report: ControlRunReport) -> None:
        """控制文件可选 output 字段；默认不导出，保持组合阶段只写库。"""
        output = self.control.get("output") or {}
        if not output:
            return
        merge = output.get("merge_runs", False)
        groups = [None] if merge else report.run_ids
        with ProductExporter(self.target_db_path) as exporter:
            for run_id in groups:
                suffix = "" if merge or len(groups) == 1 else f".{run_id}"
                paths = {}
                for kind in ("sdf", "csv", "png"):
                    path = self._resolve(output.get(kind))
                    if path:
                        path = path.with_name(f"{path.stem}{suffix}{path.suffix}")
                        paths[kind + "_path"] = path
                rows = [p for p in report.products if run_id is None or p.run_id == run_id]
                rows.sort(key=lambda row: (-row.total_score, row.inchi_key))
                exporter.write_records(rows, **paths)
                report.exported_files.extend(str(p) for p in paths.values() if p.exists())
