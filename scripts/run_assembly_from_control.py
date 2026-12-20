#!/usr/bin/env python3
"""CLI：从 JSON 控制文件运行组合（业务逻辑在 molassembly.control）。"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from molassembly.control import ControlFileRunner


def main() -> int:
    parser = argparse.ArgumentParser(description="从 JSON 控制文件运行分子组合")
    parser.add_argument("control", help="控制文件路径 (JSON)")
    parser.add_argument("--validate-only", action="store_true", help="只读检查 JSON 参数、路径与 CSV 表头")
    parser.add_argument("--quiet", action="store_true", help="只输出汇总，省略逐个产物列表")
    args = parser.parse_args()
    try:
        runner = ControlFileRunner(args.control)
        if args.validate_only:
            runner.validate()
            print(f"控制文件检查通过（未执行组合） {runner.control_path}")
            return 0
        report = runner.run()
    except (OSError, TypeError, ValueError, KeyError) as exc:
        print(f"控制文件错误 {exc}", file=sys.stderr)
        return 2
    print(f"control: {report.control_path}")
    print(f"run_id(s): {report.run_ids}")
    print(f"db: {runner.target_db_path}")
    print(f"imported fragments: {len(report.imported_fragments)}")
    if report.ingest_summary:
        print(f"ingest: {report.ingest_summary.get('counts')}")
        for row in report.ingest_summary.get("errors", []):
            print(f"  row {row['row']} failed: {row['error']}", file=sys.stderr)
    if report.core_preparation:
        stats = report.core_preparation
        print(f"core preparation: workers={stats['workers']} structures={stats['structures']} variants={stats['variants']} "
              f"accepted={stats['accepted']} rejected={stats['rejected']} "
              f"stereo_truncated={stats['stereo_truncated']} selected={stats['selected']}")
        print(f"open site pairs: raw={stats['raw_site_pairs']} "
              f"equivalent_removed={stats['equivalent_site_pairs_removed']} "
              f"before_limit={stats['site_pairs']} selected={stats['selected']}")
    if report.auto_cores:
        print(f"auto cores: {report.auto_cores}")
    if report.skipped_runs:
        print(f"skipped runs: {len(report.skipped_runs)}")
        for skipped in report.skipped_runs:
            stage = skipped["stage"] if "stage" in skipped else f"layers={skipped.get('layers')}"
            print(f"  skipped core={skipped.get('core_id')} {stage}: {skipped.get('error')}")
    print(f"products: {len(report.products)}  statuses: {report.statuses}")
    print(f"verification: {report.verification_ok}/{len(report.products)} ok")
    if report.redundant_records:
        print(f"verified records: {report.verified_records}, equivalent paths: {report.redundant_records}")
    for summary in report.run_summaries:
        stats = summary["stats"]
        print(f"  {summary['core']['core_id']}  products={stats['final_products']} "
              f"final_workers={stats['final_workers']} final_chunk_size={stats['final_chunk_size']} "
              f"rejected={stats['rejected']} symmetry_dropped={stats.get('symmetry_rejected', 0)} "
              f"3d_dropped={stats.get('symmetry_3d_rejected', 0)} truncated={stats['truncated']}")
    for path in report.exported_files:
        print(f"output: {path}")
    for product in ([] if args.quiet else report.products):
        print(
            f"  #{product.product_id} {product.status} {product.formula} "
            f"MW={product.mw:.2f} bond_type={product.bond_type} "
            f"InChIKey={product.inchi_key}"
        )
    if not report.ok:
        print(f"组合失败：{report.error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
