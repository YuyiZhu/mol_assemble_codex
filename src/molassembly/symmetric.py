"""对称组合模式（symmetric growth，owner: Lead）。

用户设定：CORE（1 或 2 个片段）必须具有对称性；两条臂使用**相同 fragment**，
分别从 CORE 的两个对称位点接入；下一层再从上一层 fragment 的对称位点继续，
从而直接枚举 C2 对称的产物，而不是左右臂自由组合。

实现要点：
* CORE：单片段时选两个 symmetry_rank 相同（且 H 数相同）的位点；两片段时要求两个
  单元是同一 fragment、且 build_core 的两个开放位点对称（用 core.open_sites 或自动
  生成后校验）。
* 生长：每层以一个 fragment 为一个候选 job；左右两臂使用该 fragment 的两个
  对称位点（attach pair），非末端层再选对称 growth 位点；xTB/几何失败只跳过
  当前候选 job，父状态保留，继续尝试其他 fragment。
* 组装：逐层先左后右成对拼接；`n_workers` 用线程池并行候选片段 job（xTB 子进程并行），
  节点写入仍由主线程串行完成；`verify_provenance` 可回放。
* 支持 xtb_filter：每层左侧 splice 后做一次 xTB+二面角检查，右侧 splice 后再做
  一次；任一侧失败/超阈值只淘汰当前候选片段 job。
* 对称性：有序 (attach, growth) 位点对轨道检查 + 每层整图交换两臂检查；
  verify_3d_c2 可对最终重原子坐标额外检查 180° 旋转的最小 RMSD。
"""

from __future__ import annotations

import logging
import os
import random
import time
import uuid
from collections import defaultdict, deque
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from contextlib import nullcontext
from functools import partial
from itertools import combinations, combinations_with_replacement, islice, chain
from dataclasses import dataclass, field, replace
from typing import Any, Callable, Sequence

import numpy as np
from rdkit import Chem

from . import assess, chem, provenance, selection, stereo, templates
from .config import AssemblyConfig, AssessConfig, CoreSpec, PrepConfig, SpliceConfig, config_to_dict
from .core_preparation import CorePreparation, with_open_sites
from .db import Database
from .fragments import FragmentLibrary
from .models import (
    FragmentSpec, Kind, atom_sources_to_json,
    OpenSite,
    ProductRecord,
    SiteSpec,
    Status,
    utcnow_str,
)

logger = logging.getLogger(__name__)

ProgressCallback = Callable[[dict], None]
def _site_rank_in_mol(mol: Chem.Mol) -> list[int]:
    try:
        return list(Chem.CanonicalRankAtoms(mol, breakTies=False))
    except Exception:  # pragma: no cover
        return list(chem._canonical_ranks(mol))


def _symmetric_open_pair(
    mol: Chem.Mol,
    open_sites: Sequence[OpenSite],
) -> bool:
    """两个开放位点在整分子中是否对称等价（用 canonical ranks 判断）。"""
    if len(open_sites) != 2 or open_sites[0].atom_idx == open_sites[1].atom_idx:
        return False
    ranks = _site_rank_in_mol(mol)
    try:
        a, b = open_sites[0].atom_idx, open_sites[1].atom_idx
        return ranks[a] == ranks[b] and templates.labeled_pair_key(mol, a, b) == templates.labeled_pair_key(mol, b, a)
    except IndexError:  # pragma: no cover
        return False


def _distance(mol: Chem.Mol, a: int, b: int) -> float:
    conf = mol.GetConformer()
    pa = np.asarray(conf.GetAtomPosition(int(a)), dtype=np.float64)
    pb = np.asarray(conf.GetAtomPosition(int(b)), dtype=np.float64)
    return float(np.linalg.norm(pa - pb))


def _prepare_core(
    config: AssemblyConfig,
    library: FragmentLibrary,
) -> tuple[provenance.CoreBuildResult, CoreSpec]:
    """构建对称 core，返回 (build_result, 实际使用的 CoreSpec)。"""
    core = replace(config.core)
    units = list(core.units)
    if not units:
        raise ValueError("symmetric 模式需要 core.units")
    if len(units) > 2:
        raise ValueError("core 最多 2 个片段")
    if len(units) == 2 and units[0] != units[1]:
        raise ValueError("symmetric 模式要求两片段 core 的两个单元是同一个 fragment")

    if len(units) == 2:
        if core.open_sites is not None:
            seed = provenance.build_core(core, library, config.core_splice)
            if not seed.ok or seed.mol is None:
                raise ValueError(f"核心构建失败：{seed.error}")
            if not _symmetric_open_pair(seed.mol, seed.open_sites):
                raise ValueError("两片段 core.open_sites 指定的位点不对称")
            return seed, core
        probe = provenance.build_core(replace(core, open_sites=None), library, config.core_splice)
        if not probe.ok or probe.mol is None:
            raise ValueError(f"核心构建失败：{probe.error}")
        candidates: list[tuple[float, list[int]]] = []
        sites = list(probe.available_sites)
        groups: dict[tuple[int, int], list[int]] = defaultdict(list)
        for idx, site in enumerate(sites):
            if chem.coupling_order(probe.mol.GetAtomWithIdx(site.atom_idx), config.core_splice.allow_unsaturated_2h_as_1h):
                groups[(site.symmetry_rank, site.h_count)].append(idx)
        for key in sorted(groups):
            items = sorted(groups[key])
            for i in range(len(items)):
                for j in range(i + 1, len(items)):
                    if sites[items[i]].atom_idx == sites[items[j]].atom_idx:
                        continue
                    dist = _distance(probe.mol, sites[items[i]].atom_idx, sites[items[j]].atom_idx)
                    candidates.append((dist, [items[i], items[j]]))
        for _, pair in sorted(candidates, key=lambda item: (-item[0], item[1])):
            trial = replace(core, open_sites=pair)
            seed = provenance.build_core(trial, library, config.core_splice)
            if seed.ok and seed.mol is not None and _symmetric_open_pair(seed.mol, seed.open_sites):
                return seed, trial
        raise ValueError(
            "两片段 core 找不到对称的开放位点；请用 core.open_sites 显式指定一对对称位点"
        )

    if len(units) == 1:
        frag = library.get(units[0])
        if core.open_sites is None:
            groups: dict[tuple[int, int], list[tuple[int, SiteSpec]]] = defaultdict(list)
            frag_mol = chem.load_molblock(frag.molblock)
            for idx, site in enumerate(frag.sites):
                if chem.coupling_order(frag_mol.GetAtomWithIdx(site.atom_idx), config.core_splice.allow_unsaturated_2h_as_1h):
                    groups[(site.symmetry_rank, site.h_count)].append((idx, site))
            best: tuple[float, list[int]] | None = None
            for key in sorted(groups):
                items = sorted(groups[key], key=lambda item: item[0])
                for i in range(len(items)):
                    for j in range(i + 1, len(items)):
                        if items[i][1].atom_idx == items[j][1].atom_idx:
                            continue
                        dist = _distance(frag_mol, items[i][1].atom_idx, items[j][1].atom_idx)
                        candidate = (dist, [items[i][0], items[j][0]])
                        if best is None or candidate[0] > best[0]:
                            best = candidate
            if best is None:
                raise ValueError(
                    f"core 片段 {frag.fragment_id!r} 没有两个对称等价位点，无法对称生长"
                )
            core.open_sites = best[1]
        else:
            if len(core.open_sites) != 2:
                raise ValueError("symmetric core.open_sites 必须是两个位点序号")
            try:
                left = frag.sites[int(core.open_sites[0])]
                right = frag.sites[int(core.open_sites[1])]
            except IndexError as exc:
                raise ValueError(f"core.open_sites 越界：{core.open_sites}") from exc
            if left.symmetry_rank != right.symmetry_rank or left.h_count != right.h_count:
                raise ValueError("symmetric core.open_sites 不是对称等价位点（rank/H 数不同）")

    seed = provenance.build_core(core, library, config.core_splice)
    if not seed.ok or seed.mol is None:
        raise ValueError(f"核心构建失败：{seed.error}")
    if not _symmetric_open_pair(seed.mol, seed.open_sites):
        raise ValueError(
            "core 的两个开放位点不对称（canonical ranks 不同）；"
            "请换对称 core，或用 core.open_sites 指定对称位点"
        )
    return seed, core


def _labeled_site_pair_key(mol, attach_atom, growth_atom):
    return templates.labeled_pair_key(mol, attach_atom, growth_atom)


def _labeled_arm_smiles(mol, left_atoms, right_atoms, *, swap_labels, open_pair=()):
    """Encode roles separately from isotopes and real stereochemical labels."""
    m = Chem.Mol(mol)
    left, right = (2, 1) if swap_labels else (1, 2)
    for atom in m.GetAtoms():
        i = atom.GetIdx()
        atom.SetAtomMapNum(left if i in left_atoms else right if i in right_atoms else 0)
    if open_pair:
        m.GetAtomWithIdx(open_pair[0].atom_idx).SetAtomMapNum(left + 2)
        m.GetAtomWithIdx(open_pair[1].atom_idx).SetAtomMapNum(right + 2)
    return Chem.MolToSmiles(m, isomericSmiles=True, canonical=True)


def _arms_graph_symmetric(mol, left_atoms, right_atoms, open_pair=()):
    """One graph mapping must exchange the arms AND their continuation sites."""
    if not left_atoms or len(left_atoms) != len(right_atoms) or left_atoms & right_atoms:
        return False
    if open_pair and (open_pair[0].atom_idx not in left_atoms or open_pair[1].atom_idx not in right_atoms):
        return False
    return _labeled_arm_smiles(mol, left_atoms, right_atoms, swap_labels=False, open_pair=open_pair) == (
        _labeled_arm_smiles(mol, left_atoms, right_atoms, swap_labels=True, open_pair=open_pair)
    )


def _halfturn_rmsd(mol, left_atoms, right_atoms, max_matches=64):
    """Best *proper 180°* rotation among sampled involutions of the heavy graph.

    For a centered coordinate set X and its mate Y, a half-turn is 2uu' - I.
    The leading eigenvector of sym(X'Y) gives the optimal axis, even when
    unconstrained Kabsch alignment would return a different rotation angle.
    """
    marked = Chem.Mol(mol)
    for a in marked.GetAtoms():
        i = a.GetIdx()
        a.SetIntProp("_arm", 1 if i in left_atoms else 2 if i in right_atoms else 0)
    target = Chem.RemoveHs(marked)
    query = Chem.Mol(target)
    for a in query.GetAtoms():
        arm = a.GetIntProp("_arm")
        a.SetIntProp("_arm", 3 - arm if arm else 0)
    params = Chem.SubstructMatchParameters()
    params.atomProperties = ["_arm"]
    params.uniquify = False
    params.useChirality = True
    params.maxMatches = max_matches
    params.setExtraFinalCheck(lambda _, g: all(g[g[i]] == i for i in range(len(g))))
    coords = np.asarray(target.GetConformer().GetPositions())
    coords -= coords.mean(axis=0)
    best = float("inf")
    for g in target.GetSubstructMatches(query, params):
        other = coords[list(g)]
        cross = coords.T @ other
        axis = np.linalg.eigh(cross + cross.T)[1][:, -1]
        delta = 2 * np.outer(coords @ axis, axis) - coords - other
        best = min(best, float(np.sqrt(np.mean(np.sum(delta**2, axis=1)))))
    return best


def _arms_3d_c2(mol, left_atoms, right_atoms, tolerance):
    return _halfturn_rmsd(mol, left_atoms, right_atoms) <= tolerance


def _map_atom_set(atoms: set[int], mapping: dict[int, int]) -> set[int]:
    return {int(mapping[i]) for i in atoms if i in mapping}


def _new_fragment_atoms(splice) -> set[int]:
    old = {int(splice.num_parent_atoms) + i for i in range(int(splice.num_fragment_atoms))}
    return _map_atom_set(old, splice.merged_to_final)


def _site_h_count(mol: Chem.Mol, site: OpenSite, allow_unsaturated: bool = True) -> int:
    atom = mol.GetAtomWithIdx(int(site.atom_idx))
    return chem.coupling_order(atom, allow_unsaturated)


def _filter_one_side_xtb(
    mol: Chem.Mol,
    junction: object,
    config: AssemblyConfig,
    counters: dict,
) -> Chem.Mol | None:
    """对一次 splice 后的分子做 xTB 优化，并检查该侧新键二面角。"""
    from . import prep as prep_mod

    xtb_cfg = config.xtb_filter
    prep_cfg = PrepConfig(
        method="xtb",
        xtb_bin=str(xtb_cfg.xtb_bin),
        xtb_gfn=str(xtb_cfg.gfn),
        xtb_timeout_sec=float(xtb_cfg.timeout_sec),
        require_xtb=True,
    )
    opt_mol, _energy, _version, error = prep_mod.optimize_with_xtb(mol, prep_cfg)
    if opt_mol is None:
        counters["xtb_fail"] += 1
        logger.warning("symmetric xTB 优化失败，丢弃当前片段 job：%s", error)
        return None
    angle = None
    definition = "unavailable"
    if junction is not None:
        angle, definition = chem.junction_dihedral(
            opt_mol, int(junction.parent_atom), int(junction.fragment_atom)
        )
    if angle is not None and angle > float(xtb_cfg.max_dihedral_deg):
        counters["xtb_rejected"] += 1
        logger.debug(
            "symmetric xTB 二面角超阈值：%.2f > %.2f (%s)",
            angle, float(xtb_cfg.max_dihedral_deg), definition,
        )
        return None
    counters["xtb_opt"] += 1
    return opt_mol


def _record_arm(
    *,
    run_id: str,
    kind: str,
    layer: int,
    parent_id: int | None,
    side: str,
    fragment_id: str,
    depth_l: int,
    depth_r: int,
    mol: Chem.Mol,
    sources: Sequence,
    junction: Any,
    open_sites: Sequence[OpenSite],
    bond_type: int,
    status: str,
) -> ProductRecord:
    props = chem.mol_properties(mol)
    return ProductRecord(
        run_id=run_id,
        kind=kind,
        layer=int(layer),
        parent_id=parent_id,
        fragment_id=fragment_id,
        depth_l=int(depth_l),
        depth_r=int(depth_r),
        smiles=str(props["smiles"]),
        inchi_key=str(props["inchi_key"]),
        molblock=chem.mol_to_molblock(mol),
        formula=str(props["formula"]),
        n_atoms=int(props["n_atoms"]),
        n_heavy_atoms=int(props["n_heavy_atoms"]),
        exact_mass=float(props["exact_mass"]),
        mw=float(props["mw"]),
        bond_type=int(bond_type),
        site_parent_atom=int(junction.parent_site_atom),
        site_parent_h=int(junction.parent_site_h),
        site_fragment_atom=int(junction.fragment_site_atom),
        site_fragment_h=int(junction.fragment_site_h),
        side=str(side),
        atom_sources=list(sources),
        open_sites=list(open_sites),
        seed_json="",
        status=status,
        created_at=utcnow_str(),
        updated_at=utcnow_str(),
    )




def _filter_one_side_ff(
    mol: Chem.Mol,
    junction: object,
    config: AssemblyConfig,
    counters: dict,
) -> Chem.Mol | None:
    """对一次 splice 后的分子做力场优化，并检查该侧新键二面角。"""
    from . import prep as prep_mod

    ff_cfg = config.ff_filter
    prep_cfg = PrepConfig(method="ff", ff=str(ff_cfg.ff), ff_max_iters=int(ff_cfg.max_iters))
    ok, ff_name, energy, error = prep_mod.optimize_with_ff(mol, prep_cfg)
    if not ok:
        counters["ff_fail"] += 1
        logger.warning("symmetric 力场优化失败，丢弃当前片段 job：%s", error)
        return None
    angle = None
    definition = "unavailable"
    if junction is not None:
        angle, definition = chem.junction_dihedral(
            mol, int(junction.parent_atom), int(junction.fragment_atom)
        )
    if angle is not None and angle > float(ff_cfg.max_dihedral_deg):
        counters["ff_rejected"] += 1
        logger.debug(
            "symmetric 力场二面角超阈值：%.2f > %.2f (%s)",
            angle, float(ff_cfg.max_dihedral_deg), definition,
        )
        return None
    counters["ff_opt"] += 1
    return mol


@dataclass
class _SymState:
    """对称递归搜索中的一个父状态。"""

    mol: Chem.Mol
    sources: list
    left_parent: OpenSite
    right_parent: OpenSite
    chain_parent: int
    depth: int
    left_atoms: set[int] = field(default_factory=set)
    right_atoms: set[int] = field(default_factory=set)
    junctions: list[list[int]] = field(default_factory=list)
    route: tuple[str, ...] = ()


class SymmetricJobSearch:
    """按“候选片段 job”逐层搜索对称组合树。

    与普通模式一致：每一层的候选 fragment 是独立 job；某个 job 的
    splice/xTB 检查失败时只跳过该 job，父状态保留并继续尝试下一个片段。
    两侧使用同一 fragment；每层左侧、右侧各做一次 xTB（最多 2 次/层）。
    """

    def __init__(
        self,
        db: Database,
        library: FragmentLibrary,
        config: AssemblyConfig,
        seed: provenance.CoreBuildResult,
        core_id: int,
        run_id: str,
        counters: dict,
        *,
        progress: ProgressCallback | None = None,
    ) -> None:
        self.db = db
        self.library = library
        self.config = config
        self.seed = seed
        self.core_id = core_id
        self.run_id = run_id
        self.counters = counters
        self.progress = progress
        self.candidates = list(dict.fromkeys(config.fragment_ids or sorted(library.ids())))
        self.layers = int(config.layers)
        self.accepted_by_depth: dict[int, int] = defaultdict(int)
        self.truncated = False
        requested = int(config.n_workers or 0)
        self.workers = max(1, requested or min(8, os.cpu_count() or 1))
        self._executor = ThreadPoolExecutor(max_workers=self.workers, thread_name_prefix="sym-xtb")

    def run(self) -> None:
        state = _SymState(
            mol=Chem.Mol(self.seed.mol),
            sources=list(self.seed.atom_sources),
            left_parent=self.seed.open_sites[0],
            right_parent=self.seed.open_sites[1],
            chain_parent=self.core_id,
            depth=0,
            left_atoms=set(),
            right_atoms=set(),
            junctions=selection.seed_junctions(self.seed),
        )
        try:
            frontier = [state]
            for depth in range(1, self.layers + 1):
                frontier = self._grow(frontier, depth)
                if not frontier:
                    break
        finally:
            self._executor.shutdown(wait=True, cancel_futures=False)

    def _splice_pair(self, state: _SymState, fragment_id: str, attach: tuple[SiteSpec, SiteSpec]):
        """完成左右两次 splice 与两侧 FF/xTB 检查；返回 (结果, 本 job 统计) 或 (None, 统计)。

        当 ``splice.sample_select=energy`` 且层过滤器启用时，每个 torsion 角度都构建
        候选并进行 FF/xTB 优化，再按能量/位阻择优；否则沿用单角度启发式拼接。
        """
        local = {"splice_jobs": 0, "splice_ok": 0, "splice_fail": 0,
                 "xtb_opt": 0, "xtb_rejected": 0, "xtb_fail": 0,
                 "ff_opt": 0, "ff_rejected": 0, "ff_fail": 0}
        # 复制父分子，避免多个线程共享 RDKit 可变对象
        mol = Chem.Mol(state.mol)
        fragment = self.library.get(fragment_id)
        fragment_mol = chem.load_molblock(fragment.molblock)
        energy_select = (
            str(self.config.splice.sample_select).lower() == "energy"
            and (self.config.xtb_filter.enabled or self.config.ff_filter.enabled)
        )

        local["splice_jobs"] += 1
        if energy_select:
            from . import sampling as sampling_mod

            chosen = sampling_mod.sample_splices(
                mol,
                state.left_parent,
                fragment_mol,
                attach[0],
                self.config.splice,
                xtb_filter=self.config.xtb_filter,
                ff_filter=self.config.ff_filter,
                counters=local,
            )
            if chosen is None:
                local["splice_fail"] += 1
                return None, local
            splice_left = chosen.candidate.base
            mol_left = chosen.candidate.mol
            local["splice_ok"] += 1
        else:
            splice_left = chem.splice_molecules(
                mol,
                chem.SiteRef(state.left_parent.atom_idx, state.left_parent.h_idx),
                fragment_mol,
                chem.SiteRef(attach[0].atom_idx, attach[0].h_idx),
                self.config.splice,
            )
            if not splice_left.ok or splice_left.mol is None:
                local["splice_fail"] += 1
                return None, local
            local["splice_ok"] += 1
            mol_left = splice_left.mol
            if self.config.xtb_filter.enabled:
                optimized = _filter_one_side_xtb(mol_left, splice_left.junction, self.config, local)
                if optimized is None:
                    return None, local
                mol_left = optimized
            elif self.config.ff_filter.enabled:
                optimized = _filter_one_side_ff(mol_left, splice_left.junction, self.config, local)
                if optimized is None:
                    return None, local
                mol_left = optimized

        right_atom = int(splice_left.merged_to_final.get(state.right_parent.atom_idx, state.right_parent.atom_idx))
        right_h = int(splice_left.merged_to_final.get(state.right_parent.h_idx, state.right_parent.h_idx))

        local["splice_jobs"] += 1
        if energy_select:
            from . import sampling as sampling_mod

            chosen = sampling_mod.sample_splices(
                mol_left,
                chem.SiteRef(right_atom, right_h),
                fragment_mol,
                attach[1],
                self.config.splice,
                xtb_filter=self.config.xtb_filter,
                ff_filter=self.config.ff_filter,
                counters=local,
            )
            if chosen is None:
                local["splice_fail"] += 1
                return None, local
            splice_right = chosen.candidate.base
            mol_right = chosen.candidate.mol
            local["splice_ok"] += 1
        else:
            splice_right = chem.splice_molecules(
                mol_left,
                chem.SiteRef(right_atom, right_h),
                fragment_mol,
                chem.SiteRef(attach[1].atom_idx, attach[1].h_idx),
                self.config.splice,
            )
            if not splice_right.ok or splice_right.mol is None:
                local["splice_fail"] += 1
                return None, local
            local["splice_ok"] += 1
            mol_right = splice_right.mol
            if self.config.xtb_filter.enabled:
                optimized = _filter_one_side_xtb(mol_right, splice_right.junction, self.config, local)
                if optimized is None:
                    return None, local
                mol_right = optimized
            elif self.config.ff_filter.enabled:
                optimized = _filter_one_side_ff(mol_right, splice_right.junction, self.config, local)
                if optimized is None:
                    return None, local
                mol_right = optimized

        # 追踪左右臂原子集合（经两次 splice 映射），用于整图 C2 对称检查。
        left_old = _map_atom_set(
            _map_atom_set(state.left_atoms, splice_left.merged_to_final),
            splice_right.merged_to_final,
        )
        right_old = _map_atom_set(
            _map_atom_set(state.right_atoms, splice_left.merged_to_final),
            splice_right.merged_to_final,
        )
        left_new = _map_atom_set(_new_fragment_atoms(splice_left), splice_right.merged_to_final)
        right_new = _new_fragment_atoms(splice_right)
        left_atoms = left_old | left_new
        right_atoms = right_old | right_new

        sources_left = provenance.merge_atom_sources(state.sources, fragment_id, splice_left)
        sources_right = provenance.merge_atom_sources(sources_left, fragment_id, splice_right)
        left_history = selection.extend_junctions(state.junctions, splice_left)
        history = selection.extend_junctions(left_history, splice_right)
        return {
            "fragment": fragment,
            "left_history": left_history, "history": history,
            "splice_left": splice_left,
            "splice_right": splice_right,
            "mol_left": mol_left,
            "mol_right": mol_right,
            "sources_left": sources_left,
            "sources_right": sources_right,
            "left_atoms": left_atoms,
            "right_atoms": right_atoms,
        }, local

    def _merge_counts(self, local: dict) -> None:
        for key in ("splice_jobs", "splice_ok", "splice_fail",
                    "xtb_opt", "xtb_rejected", "xtb_fail",
                    "ff_opt", "ff_rejected", "ff_fail"):
            self.counters[key] = self.counters.get(key, 0) + int(local.get(key, 0))

    def _next_parents(
        self,
        growth: tuple[SiteSpec, SiteSpec],
        pair: dict,
    ) -> tuple[OpenSite, OpenSite] | None:
        splice_left = pair["splice_left"]
        splice_right = pair["splice_right"]
        # 左侧 growth 在 mol_left 中，再经右 splice 映射
        gla = splice_left.merged_to_final.get(splice_left.num_parent_atoms + int(growth[0].atom_idx))
        glh = splice_left.merged_to_final.get(splice_left.num_parent_atoms + int(growth[0].h_idx))
        if gla is None or glh is None:
            return None
        gla = int(splice_right.merged_to_final.get(gla, gla))
        glh = int(splice_right.merged_to_final.get(glh, glh))
        # 右侧 growth 直接在右 splice 的 fragment 偏移中
        gra = splice_right.merged_to_final.get(splice_right.num_parent_atoms + int(growth[1].atom_idx))
        grh = splice_right.merged_to_final.get(splice_right.num_parent_atoms + int(growth[1].h_idx))
        if gra is None or grh is None:
            return None
        return OpenSite(gla, glh, "L"), OpenSite(int(gra), int(grh), "R")

    def _assess_arm(self, rec, mol, history):
        if self.config.assess_intermediates:
            rec.assessment = assess.assess_molecule(
                mol, AssessConfig(), junctions=history,
                context={"layer": rec.layer, "bond_type": rec.bond_type,
                         "n_fragments": len(history) + 1},
            )
            rec.status = rec.assessment.status
            self.counters["assessed"] += 1

    def _insert_left(self, state: _SymState, pair: dict, depth: int) -> int | None:
        rec = _record_arm(
            run_id=self.run_id,
            kind=Kind.ARM.value,
            layer=depth,
            parent_id=state.chain_parent,
            side="L",
            fragment_id=pair["fragment"].fragment_id,
            depth_l=depth,
            depth_r=depth - 1,
            mol=pair["mol_left"],
            sources=pair["sources_left"],
            junction=pair["splice_left"].junction,
            open_sites=[],
            bond_type=int(pair["splice_left"].junction.bond_type) if pair["splice_left"].junction else 1,
            status=Status.INTERMEDIATE.value,
        )
        self._assess_arm(rec, pair["mol_left"], pair["left_history"])
        pid = self.db.insert_product(rec)
        if pid is not None:
            self.counters["inserted"]["arm"] += 1
        return int(pid) if pid is not None else None

    def _insert_right(self, left_id: int, pair: dict, depth: int, parents) -> int | None:
        rec = _record_arm(
            run_id=self.run_id,
            kind=Kind.ARM.value,
            layer=depth,
            parent_id=left_id,
            side="R",
            fragment_id=pair["fragment"].fragment_id,
            depth_l=depth,
            depth_r=depth,
            mol=pair["mol_right"],
            sources=pair["sources_right"],
            junction=pair["splice_right"].junction,
            open_sites=list(parents),
            bond_type=int(pair["splice_right"].junction.bond_type) if pair["splice_right"].junction else 1,
            status=Status.INTERMEDIATE.value,
        )
        self._assess_arm(rec, pair["mol_right"], pair["history"])
        pid = self.db.insert_product(rec)
        if pid is not None:
            self.counters["inserted"]["arm"] += 1
        return int(pid) if pid is not None else None

    def _jobs(self, frontier, depth):
        rule = templates.rule_at(self.config, "L", depth)
        next_rule = templates.rule_at(self.config, "L", depth + 1)
        terminal = depth == self.layers
        families = [
            [(fid, plan) for plan in templates.plan_fragment(self.library.get(fid), self.config, rule, terminal, next_rule)]
            for fid in self.candidates
        ]
        families = [f for f in families if f]
        balanced = self.config.sampling_strategy == "stratified"
        if not families:
            return
        if balanced:
            frontier = selection.balanced(
                frontier, lambda s: s.route[0] if s.route else "", self.config.sampling_strategy
            )

        def plans_for(state, offset):
            a = templates.parent_order(state.mol, state.left_parent.atom_idx, rule, self.config)
            b = templates.parent_order(state.mol, state.right_parent.atom_idx, rule, self.config)
            if not a or a != b:
                return
            shift = offset % len(families)
            plans = (selection.interleave(families[shift:] + families[:shift])
                     if balanced else chain.from_iterable(families))
            for fid, plan in plans:
                if plan.attach.h_count == a:
                    yield state, fid, plan

        chunks = [plans_for(s, n) for n, s in enumerate(frontier)]
        yield from (selection.interleave(chunks) if balanced else chain.from_iterable(chunks))

    def _compute(self, task):
        parent, fid, plan = task
        # Both arms use independent copies of the very same labelled template.
        return self._splice_pair(parent, fid, (plan.attach, plan.attach))

    def _grow(self, frontier, depth):
        from .assembly import _finish_candidates, _Runner

        terminal = depth == self.layers
        jobs = self._jobs(frontier, depth)
        ids = self.counters["final_ids"]
        children = []
        cap = self.config.max_products if terminal else self.config.max_states_per_layer
        batch_size = min(max(1, self.config.chunk_size), max(1, 2 * self.workers))
        # Consume results in plan order regardless of thread completion order.
        while True:
            count = len(ids) if terminal else len(children)
            if cap is not None and count >= cap:
                if next(jobs, None) is not None:
                    self.truncated = True
                break
            size = min(batch_size, cap - count) if cap is not None else batch_size
            if self.config.max_splice_jobs is not None:
                remaining = self.config.max_splice_jobs - self.counters["splice_jobs"]
                # A symmetric step requires both arms. Do not schedule half a pair.
                if remaining < 2:
                    if next(jobs, None) is not None:
                        self.truncated = self.counters["budget_exhausted"] = True
                    break
                size = min(size, remaining // 2)
            batch = list(islice(jobs, size))
            if not batch:
                break
            start = time.perf_counter()
            results = list(self._executor.map(self._compute, batch))
            self.counters["timings"]["splice_sec"] += time.perf_counter() - start
            finals = []
            for (state, fid, plan), (pair, counts) in zip(batch, results):
                self._merge_counts(counts)
                if pair is None:
                    continue
                if not _arms_graph_symmetric(pair["mol_right"], pair["left_atoms"], pair["right_atoms"]):
                    self.counters["symmetry_rejected"] += 1
                    continue
                if terminal:
                    finals.append(self._terminal_state(state, pair, fid))
                    continue
                # Reuse the same pair of expensive splices for all continuation sites.
                left_id = None
                for growth in plan.growth:
                    if cap is not None and len(children) >= cap:
                        self.truncated = True
                        break
                    parents = self._next_parents((growth, growth), pair)
                    if not parents or not _arms_graph_symmetric(
                        pair["mol_right"], pair["left_atoms"], pair["right_atoms"], parents
                    ):
                        self.counters["symmetry_rejected"] += 1
                        continue
                    if left_id is None:
                        left_id = self._insert_left(state, pair, depth)
                    right_id = self._insert_right(left_id, pair, depth, parents)
                    children.append(_SymState(
                        mol=pair["mol_right"], sources=pair["sources_right"],
                        left_parent=parents[0], right_parent=parents[1],
                        chain_parent=right_id, depth=depth, left_atoms=pair["left_atoms"],
                        right_atoms=pair["right_atoms"], junctions=pair["history"],
                        route=state.route + (fid,),
                    ))
            if finals:
                with _Runner(1, self.library, self.config) as runner:
                    _finish_candidates(self.db, finals, runner, self.config, self.run_id,
                                       self.counters, ids, check=self._check_final)
            if self.progress:
                self.progress({"event": "symmetric_job", "depth": depth,
                               "arms": self.counters["inserted"]["arm"], "products": len(ids)})
        self.accepted_by_depth[depth] = len(ids) if terminal else len(children)
        return children

    def _terminal_state(self, state, pair, fragment_id):
        left_id = self._insert_left(state, pair, self.layers)
        mol = pair["mol_right"]
        junction = pair["splice_right"].junction
        return {
            **chem.mol_properties(mol), "molblock": chem.mol_to_molblock(mol),
            "parent_product_id": left_id, "fragment_id": fragment_id,
            "depth_l": self.layers, "depth_r": self.layers, "layer": self.layers,
            "side": "R", "open_sites": [], "bond_type": junction.bond_type,
            "sources_rle": atom_sources_to_json(pair["sources_right"]),
            "site_parent_atom": junction.parent_site_atom, "site_parent_h": junction.parent_site_h,
            "site_fragment_atom": junction.fragment_site_atom, "site_fragment_h": junction.fragment_site_h,
            "junctions": pair["history"], "route": list(state.route) + [fragment_id],
            "left_atoms": pair["left_atoms"], "right_atoms": pair["right_atoms"],
        }

    def _check_final(self, state, report):
        # E/Z expansion and the optional relaxation both happen after splicing.
        mol = chem.load_molblock(report.relaxed_molblock or state["molblock"])
        left, right = state["left_atoms"], state["right_atoms"]
        if not _arms_graph_symmetric(mol, left, right):
            self.counters["symmetry_rejected"] += 1
            return False
        report.details["arm_exchange"] = True
        if self.config.verify_3d_c2:
            rmsd = _halfturn_rmsd(mol, left, right)
            if rmsd > float(self.config.c2_3d_tolerance):
                self.counters["symmetry_3d_rejected"] += 1
                return False
            report.metrics["c2_rmsd_A"] = rmsd
        return True


def run_symmetric_assembly(
    db: Database,
    library: FragmentLibrary,
    config: AssemblyConfig,
    *,
    progress: ProgressCallback | None = None,
    prepared_core: provenance.CoreBuildResult | None = None,
) -> Any:
    """对称组合入口；返回与 run_assembly 兼容的 AssemblyRunResult。"""
    from .assembly import AssemblyRunResult

    started = time.perf_counter()
    result = AssemblyRunResult()
    stats: dict[str, Any] = {
        "layers": int(config.layers),
        "symmetric": True,
        "splice_jobs": 0,
        "splice_ok": 0,
        "splice_fail": 0,
        "dedupe_in_run": 0,
        "dedupe_db": 0,
        "missing_identity": 0,
        "rejected": 0,
        "assessed": 0,
        "xtb_opt": 0,
        "xtb_rejected": 0,
        "xtb_fail": 0,
        "ff_opt": 0,
        "ff_rejected": 0,
        "ff_fail": 0,
        "symmetry_rejected": 0,
        "symmetry_3d_rejected": 0,
        "inserted": {"core": 0, "arm": 0, "product": 0},
        "duplicates": {"core": 0, "arm": 0, "product": 0},
        "truncated": False,
        "phase_l": {},
        "phase_r": {},
        "timings": {"splice_sec": 0.0, "assess_sec": 0.0, "insert_sec": 0.0},
        "elapsed_sec": 0.0,
        "final_products": 0,
    }
    counters = {
        "splice_jobs": 0,
        "splice_ok": 0,
        "splice_fail": 0,
        "assessed": 0,
        "rejected": 0,
        "xtb_opt": 0,
        "xtb_rejected": 0,
        "xtb_fail": 0,
        "ff_opt": 0,
        "ff_rejected": 0,
        "ff_fail": 0,
        "symmetry_rejected": 0,
        "symmetry_3d_rejected": 0,
        "inserted": {"core": 0, "arm": 0, "product": 0},
        "duplicates": {"core": 0, "arm": 0, "product": 0},
        "final_ids": [],
        "timings": stats["timings"], "dedupe_in_run": 0, "dedupe_db": 0,
    }
    run_id = config.run_id or f"{time.strftime('%Y%m%d-%H%M%S')}-sym-{uuid.uuid4().hex[:8]}"
    result.run_id = run_id
    run_created = False
    try:
        selection.validate(config)
        templates.validate_rules(config, library)
        selection.check_xtb_programs(config, prepared=prepared_core is not None)
        if not library:
            raise ValueError("片段库为空")
        if config.layers <= 0:
            raise ValueError("symmetric 模式要求 layers >= 1")

        if not config.allow_terminal_monotopic and not any(
            len(library.get(fid).sites) >= 2 for fid in config.fragment_ids or library.ids()
        ):
            raise ValueError("没有可用作最外层的片段（需要至少两个位点）")
        if prepared_core is not None:
            seed, core_spec = prepared_core, config.core
            if not _symmetric_open_pair(seed.mol, seed.open_sites):
                raise ValueError("优化后的核心开放位点不对称")
        else:
            seed, core_spec = _prepare_core(config, library)
        # 两片段 core 本身也是一次 splice；启用 core 过滤器时做几何优化与二面角检查。
        if (
            prepared_core is None and (config.core_xtb_filter.enabled or config.core_ff_filter.enabled)
            and seed.join_junction is not None
            and str(config.core_splice.sample_select).lower() == "energy"
        ):
            from . import sampling as sampling_mod

            selected = sampling_mod.sample_cores(
                core_spec,
                library,
                config.core_splice,
                xtb_filter=config.core_xtb_filter,
                ff_filter=config.core_ff_filter,
                counters=counters,
            )
            if selected is None:
                raise ValueError(
                    "两片段 core 的所有 torsion 采样均优化失败或二面角超阈值"
                )
            seed = selected.candidate.base
        elif prepared_core is None and config.core_xtb_filter.enabled and seed.join_junction is not None:
            from . import prep as prep_mod

            core_cfg = PrepConfig(
                method="xtb",
                xtb_bin=str(config.core_xtb_filter.xtb_bin),
                xtb_gfn=str(config.core_xtb_filter.gfn),
                xtb_timeout_sec=float(config.core_xtb_filter.timeout_sec),
                require_xtb=True,
            )
            opt_mol, _, _, xtb_error = prep_mod.optimize_with_xtb(seed.mol, core_cfg)
            if opt_mol is None:
                raise ValueError(f"两片段 core xTB 优化失败：{xtb_error}")
            angle, definition = chem.junction_dihedral(
                opt_mol, int(seed.join_junction.parent_atom), int(seed.join_junction.fragment_atom)
            )
            if angle is not None and angle > float(config.core_xtb_filter.max_dihedral_deg):
                counters["xtb_rejected"] += 1
                raise ValueError(
                    "两片段 core 连接位点二面角超阈值："
                    f"{angle:.2f} > {config.core_xtb_filter.max_dihedral_deg:g} ({definition})"
                )
            counters["xtb_opt"] += 1
            props = chem.mol_properties(opt_mol)
            seed.mol = opt_mol
            seed.molblock = chem.mol_to_molblock(opt_mol)
            seed.smiles = str(props["smiles"])
            seed.inchi_key = str(props["inchi_key"])
            seed.formula = str(props["formula"])
            seed.mw = float(props["mw"])
            seed.exact_mass = float(props["exact_mass"])
            seed.n_atoms = int(props["n_atoms"])
            seed.n_heavy_atoms = int(props["n_heavy_atoms"])
        elif prepared_core is None and config.core_ff_filter.enabled and seed.join_junction is not None:
            from . import prep as prep_mod

            core_ff = PrepConfig(
                method="ff",
                ff=str(config.core_ff_filter.ff),
                ff_max_iters=int(config.core_ff_filter.max_iters),
            )
            ff_ok, ff_name, ff_energy, ff_error = prep_mod.optimize_with_ff(seed.mol, core_ff)
            if not ff_ok:
                raise ValueError(f"两片段 core 力场优化失败：{ff_error}")
            angle, definition = chem.junction_dihedral(
                seed.mol, int(seed.join_junction.parent_atom), int(seed.join_junction.fragment_atom)
            )
            if angle is not None and angle > float(config.core_ff_filter.max_dihedral_deg):
                counters["ff_rejected"] += 1
                raise ValueError(
                    "两片段 core 力场二面角超阈值："
                    f"{angle:.2f} > {config.core_ff_filter.max_dihedral_deg:g} ({definition})"
                )
            counters["ff_opt"] += 1
            props = chem.mol_properties(seed.mol)
            seed.molblock = chem.mol_to_molblock(seed.mol)
            seed.smiles = str(props["smiles"])
            seed.inchi_key = str(props["inchi_key"])
            seed.formula = str(props["formula"])
            seed.mw = float(props["mw"])
            seed.exact_mass = float(props["exact_mass"])
            seed.n_atoms = int(props["n_atoms"])
            seed.n_heavy_atoms = int(props["n_heavy_atoms"])
        open_h = [_site_h_count(seed.mol, s, config.core_splice.allow_unsaturated_2h_as_1h) for s in seed.open_sites]
        if 0 in open_h or len(set(open_h)) != 1:
            raise ValueError(f"core 两个对称开放位点的 H 数不一致：{open_h}")
        if progress:
            progress({"event": "run_start", "symmetric": True, "run_id": run_id, "mode": "job_search"})

        db.create_run(run_id, config_to_dict(config))
        run_created = True
        now = utcnow_str()
        core_rec = ProductRecord(
            run_id=run_id,
            kind=Kind.CORE.value,
            layer=0,
            parent_id=None,
            fragment_id=None,
            seed_fragment_ids=list(seed.seed_fragment_ids),
            depth_l=0,
            depth_r=0,
            smiles=seed.smiles,
            inchi_key=seed.inchi_key,
            molblock=seed.molblock,
            formula=seed.formula,
            n_atoms=seed.n_atoms,
            n_heavy_atoms=seed.n_heavy_atoms,
            exact_mass=seed.exact_mass,
            mw=seed.mw,
            bond_type=seed.join_junction.bond_type if seed.join_junction else 0,
            atom_sources=seed.atom_sources,
            open_sites=seed.open_sites,
            seed_json=seed.seed_json,
            status=Status.CORE.value,
            created_at=now,
            updated_at=now,
        )
        if config.assess_intermediates:
            core_rec.assessment = assess.assess_molecule(
                seed.mol, AssessConfig(), junctions=selection.seed_junctions(seed)
            )
            counters["assessed"] += 1
        pid = db.insert_product(core_rec)
        if pid is None:
            raise RuntimeError("core 节点写入失败")
        core_id = int(pid)
        counters["inserted"]["core"] += 1

        search = SymmetricJobSearch(
            db, library, config, seed, core_id, run_id, counters, progress=progress
        )
        search.run()
        stats["states_by_depth"] = dict(search.accepted_by_depth)
        stats["n_workers"] = search.workers
        stats.update(counters)
        stats["truncated"] = search.truncated or counters.get("truncated", False)
        stats["final_products"] = len(counters["final_ids"])
        stats["elapsed_sec"] = time.perf_counter() - started
        db.finish_run(run_id, status="completed", stats=stats)
        result.ok = True
        result.stats = stats
        result.final_product_ids = list(counters["final_ids"])
        return result
    except Exception as exc:  # noqa: BLE001
        logger.exception("对称组合失败")
        result.ok = False
        result.error = f"{type(exc).__name__}: {exc}"
        result.stats = stats
        try:
            if run_created:
                db.finish_run(run_id, status="failed", stats=stats)
        except Exception:
            pass
        return result


def _order_core_candidates(
    items: list[tuple[float, CoreSpec, provenance.CoreBuildResult]],
    pick_mode: str,
    pick_seed: int,
) -> list[tuple[float, CoreSpec, provenance.CoreBuildResult]]:
    """按 pick_mode 排列候选 core。

    - best/distance/ranked：按开放位点距离降序（默认，保持旧行为）；
    - sequential：保持片段库/位点枚举顺序；
    - random：用 pick_seed 随机打乱。
    """
    mode = str(pick_mode or "best").strip().lower()
    ordered = list(items)
    if mode in {"best", "distance", "ranked"}:
        ordered.sort(key=lambda item: -item[0])
    elif mode == "sequential":
        pass
    elif mode == "random":
        random.Random(int(pick_seed)).shuffle(ordered)
    else:
        raise ValueError(
            f"未知 auto_core.pick_mode={pick_mode!r}（可选 best/sequential/random）"
        )
    return ordered


def _auto_open_pairs(base, seed, cfg, unit_size, open_bond_type, opposite_units, all_sites,
                     *, dedupe_site_pairs, preparation):
    # E/Z assignments can split symmetry classes. Rank the finished graph anew.
    ranks = _site_rank_in_mol(seed.mol)
    groups = defaultdict(list)
    for idx, site in enumerate(seed.available_sites):
        order = chem.coupling_order(seed.mol.GetAtomWithIdx(site.atom_idx), cfg.allow_unsaturated_2h_as_1h)
        if order and open_bond_type in (0, order):
            groups[(ranks[site.atom_idx], order)].append((idx, site.atom_idx))
    # Each invocation sees exactly one prepared stereoisomer. Keep the two
    # marked atoms on the *same* graph so e.g. ortho/meta/para stay distinct.
    classes = defaultdict(list)
    for group in groups.values():
        for (i, a), (j, b) in combinations(group, 2):
            if opposite_units and seed.join_junction:
                boundary = unit_size - seed.join_junction.bond_type
                if (a < boundary) == (b < boundary):
                    continue
            if a == b:
                continue
            key = templates.labeled_pair_key(seed.mol, a, b)
            if key != templates.labeled_pair_key(seed.mol, b, a):
                continue
            # Swappability above makes the ordered key independent of pair order.
            classes[key if dedupe_site_pairs else (i, j)].append((i, j, a, b, _distance(seed.mol, a, b)))

    prefer_c2 = preparation is not None and preparation.prefer_c2

    def rank(pair):
        i, j, a, b, distance = pair
        # Equivalent sites need not be equivalent in this particular conformer.
        # Use the core fit only to choose a representative, never as a cutoff.
        rmsd = _halfturn_rmsd(seed.mol, {a}, {b}) if prefer_c2 else 0.0
        return round(rmsd, 6), -distance, i, j

    if preparation:
        raw = sum(map(len, classes.values()))
        preparation.stats["raw_site_pairs"] += raw
        preparation.stats["equivalent_site_pairs_removed"] += raw - len(classes)
    pairs = []
    for members in classes.values():
        i, j, _, _, distance = members[0] if len(members) == 1 else min(members, key=rank)
        label = f"{base.core_id}-{i}-{j}" if all_sites else base.core_id
        core = replace(base, core_id=label, open_sites=[i, j])
        pairs.append((distance, core, seed))
    return pairs


def _init_core_worker():
    # The xTB processes launched by concurrent core jobs share the CPU budget.
    for key in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
        os.environ[key] = "1"


def _ordered_core_map(pool, workers, fn, jobs):
    """Bound the pending 3D structures and preserve the input order for ranking."""
    if pool is None:
        yield from map(fn, jobs)
        return
    pending = deque()
    for job in jobs:
        pending.append(pool.submit(fn, job))
        if len(pending) >= 2 * workers:
            yield pending.popleft().result()
    while pending:
        yield pending.popleft().result()


@dataclass
class _AutoCandidate:
    spec: CoreSpec
    fragment: FragmentSpec
    unit_size: int
    seed: provenance.CoreBuildResult | None = None
    recipe: list[list[int]] = field(default_factory=list)
    truncated: bool = False


def _auto_bases(library, kind, cfg, join_bond_type, dedupe_cores):
    for frag in library:
        if len(frag.sites) < 2:
            continue
        fid = frag.fragment_id
        raw = chem.load_molblock(frag.molblock)
        if kind == "single":
            spec = CoreSpec(core_id=f"auto-single-{fid}", units=[fid])
            yield _AutoCandidate(spec, frag, raw.GetNumAtoms())
            continue
        # Independent identical copies need only one representative per
        # attachment orbit, unless the caller explicitly requests every join.
        seen_classes = set()
        orders = [chem.coupling_order(raw.GetAtomWithIdx(site.atom_idx), cfg.allow_unsaturated_2h_as_1h)
                  for site in frag.sites]
        for i, j in combinations_with_replacement(range(len(frag.sites)), 2):
            if not orders[i] or join_bond_type not in (0, orders[i]) or orders[j] != orders[i]:
                continue
            key = tuple(sorted((frag.sites[i].symmetry_rank, frag.sites[j].symmetry_rank)))
            if dedupe_cores and key in seen_classes:
                continue
            seen_classes.add(key)
            spec = CoreSpec(core_id=f"auto-double-{fid}-{i}-{j}", units=[fid, fid],
                            joins=[(i, j)], join_bond_type=join_bond_type)
            yield _AutoCandidate(spec, frag, raw.GetNumAtoms())


def _build_auto(candidate, *, cfg):
    library = FragmentLibrary([candidate.fragment])
    seed = provenance.build_core(candidate.spec, library, cfg, defer_open_sites=True)
    return replace(candidate, seed=seed)


def _auto_assignments(built, preparation, dedupe_cores):
    # Keep the first representative globally, before any optimization is submitted.
    structures = set()
    for candidate in built:
        seed = candidate.seed
        if not seed.ok:
            # Keep build failures in sequence with optimization/site failures.
            yield candidate
            continue
        if dedupe_cores:
            identity = seed.inchi_key or seed.smiles
            if preparation and preparation.reset:
                identity = chem.mol_properties(stereo.clear_alkene_assignments(seed.mol))["smiles"]
            if identity in structures:
                continue
            structures.add(identity)
        if preparation is None:
            yield candidate
            continue
        for spec, variant in preparation.assignments(candidate.spec, seed):
            yield replace(candidate, spec=spec, seed=replace(seed, mol=variant.mol),
                          recipe=variant.recipe, truncated=variant.truncated)


def _finish_auto(candidate, *, options, cfg, open_bond_type, opposite_units, all_sites, dedupe_site_pairs):
    """Optimize and rank sites of a single assignment, without shared mutable state."""
    spec, seed = candidate.spec, candidate.seed
    if not seed.ok:
        return [], {}, [{"core_id": spec.core_id, "stage": "build", "error": seed.error}]
    stats, skipped = {}, []
    local = CorePreparation(options, stats, skipped) if options is not None else None
    if local:
        variant = stereo.Variant(seed.mol, candidate.recipe, candidate.truncated)
        seed = local.prepare(spec, seed, variant, FragmentLibrary([candidate.fragment]))
        if seed is None:
            return [], stats, skipped
    pairs = _auto_open_pairs(spec, seed, cfg, candidate.unit_size, open_bond_type, opposite_units, all_sites,
                             dedupe_site_pairs=dedupe_site_pairs, preparation=local)
    if not pairs:
        skipped.append({"core_id": spec.core_id, "stage": "open_sites", "error": "没有合格的对称开放位点对"})
    elif not all_sites:
        pairs = [max(pairs, key=lambda x: x[0])]
    return pairs, stats, skipped


def find_auto_symmetric_cores(
    library: FragmentLibrary,
    *,
    types: tuple[str, ...] = ("single", "double"),
    max_per_type: int | None = 1,
    all_sites: bool = False,
    pick_mode: str = "best",
    pick_seed: int = 0,
    join_bond_type: int = 0,
    dedupe_cores: bool = True,
    dedupe_site_pairs: bool = True,
    splice: SpliceConfig | None = None,
    open_bond_type: int = 0,
    opposite_units: bool = False,
    preparation: CorePreparation | None = None,
) -> list[CoreSpec]:
    """Rank all feasible distinct joins before limiting core types or open sites."""
    if not types or set(types) - {"single", "double"}:
        raise ValueError("auto_core.types 只支持 single 和 double")
    if max_per_type is not None and max_per_type < 1:
        raise ValueError("auto_core.max_per_type 必须为正整数或 all")
    if join_bond_type not in (0, 1, 2):
        raise ValueError("auto_core.join_bond_type 只支持 0/1/2")
    if open_bond_type not in (0, 1, 2):
        raise ValueError("auto_core.open_bond_type 只支持 0/1/2")
    cfg = splice or SpliceConfig()
    cores = []
    workers = preparation.workers if preparation else 1
    build = partial(_build_auto, cfg=cfg)
    finish = partial(_finish_auto, options=preparation.options if preparation else None, cfg=cfg,
                     open_bond_type=open_bond_type, opposite_units=opposite_units, all_sites=all_sites,
                     dedupe_site_pairs=dedupe_site_pairs)
    # Both stages use one pool. It closes before the independent assembly runs.
    with (ProcessPoolExecutor(max_workers=workers, initializer=_init_core_worker)
          if workers > 1 else nullcontext()) as pool:
        for kind in dict.fromkeys(types):
            bases = _auto_bases(library, kind, cfg, join_bond_type, dedupe_cores)
            built = _ordered_core_map(pool, workers, build, bases)
            assignments = _auto_assignments(built, preparation, dedupe_cores)
            ranked = []
            for pairs, stats, skipped in _ordered_core_map(pool, workers, finish, assignments):
                if preparation:
                    preparation.merge(stats, skipped)
                ranked.extend(pairs)
            if not dedupe_cores and not all_sites and not preparation:
                per_fragment = defaultdict(list)
                for item in ranked:
                    per_fragment[item[1].units[0]].append(item)
                ranked = [max(group, key=lambda x: x[0]) for group in per_fragment.values()]
            ordered = _order_core_candidates(ranked, pick_mode, pick_seed)
            if preparation:
                preparation.stats["site_pairs"] += len(ordered)
                preparation.stats["selected"] += len(ordered[:max_per_type])
            for _, core, seed in ordered[:max_per_type]:
                cores.append(core)
                if preparation:
                    preparation.seeds[core.core_id] = with_open_sites(seed, core)
    return cores


class AutoCoreSelector:
    """从片段库中自动挑选对称 core。

    这是对 :func:`find_auto_symmetric_cores` 的面向对象封装，便于控制文件、
    服务端任务和单元测试注入不同片段库/策略。

    Args:
        library: 片段库。
        types: 要搜索的 core 类型，可包含 ``"single"`` / ``"double"``。
        max_per_type: 每种类型最多返回多少个候选。
    """

    def __init__(
        self,
        library: FragmentLibrary,
        *,
        types: tuple[str, ...] = ("single", "double"),
        max_per_type: int | None = 1,
        all_sites: bool = False,
        pick_mode: str = "best",
        pick_seed: int = 0,
        join_bond_type: int = 0,
        dedupe_cores: bool = True,
        dedupe_site_pairs: bool = True,
        splice: SpliceConfig | None = None,
        open_bond_type: int = 0,
        opposite_units: bool = False,
        preparation: CorePreparation | None = None,
    ) -> None:
        self.library = library
        self.types = types
        self.max_per_type = max_per_type
        self.all_sites = bool(all_sites)
        self.pick_mode = str(pick_mode or "best")
        self.pick_seed = int(pick_seed)
        self.join_bond_type = int(join_bond_type or 0)
        self.dedupe_cores = bool(dedupe_cores)
        self.dedupe_site_pairs = bool(dedupe_site_pairs)
        self.splice = splice
        self.open_bond_type = open_bond_type
        self.opposite_units = opposite_units
        self.preparation = preparation

    def select(self) -> list[CoreSpec]:
        """返回按对称性/位点距离挑选出的 core 列表。"""
        return find_auto_symmetric_cores(
            self.library,
            types=self.types,
            max_per_type=self.max_per_type,
            all_sites=self.all_sites,
            pick_mode=self.pick_mode,
            pick_seed=self.pick_seed,
            join_bond_type=self.join_bond_type,
            dedupe_cores=self.dedupe_cores, splice=self.splice,
            dedupe_site_pairs=self.dedupe_site_pairs,
            open_bond_type=self.open_bond_type, opposite_units=self.opposite_units,
            preparation=self.preparation,
        )
