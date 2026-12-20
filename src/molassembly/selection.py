"""Shared, deterministic final-product selection for both two-arm engines."""
from __future__ import annotations

import json
import math
from collections import defaultdict, deque
from collections.abc import Callable, Iterable, Iterator
from typing import TypeVar

from . import chem, stereo
from .config import AssemblyConfig

T = TypeVar("T")


def interleave(groups: Iterable[Iterable[T]]) -> Iterator[T]:
    """Round robin over lazy iterators. No padding of uneven groups."""
    pending = deque(iter(group) for group in groups)
    while pending:
        it = pending.popleft()
        try:
            yield next(it)
        except StopIteration:
            continue
        pending.append(it)


def balanced(items: Iterable[T], key: Callable[[T], str], strategy: str) -> list[T]:
    if strategy == "ordered":
        return list(items)
    groups = defaultdict(list)
    for item in items:
        groups[key(item)].append(item)
    return list(interleave(groups.values()))


def validate(cfg: AssemblyConfig) -> None:
    if type(cfg.final_workers) is not int or cfg.final_workers < 0:
        raise ValueError("final.workers 必须是非负整数")
    if type(cfg.final_chunk_size) is not int or cfg.final_chunk_size < 1:
        raise ValueError("final.chunk_size 必须是正整数")
    for obj in (cfg, cfg.assess, cfg.splice, cfg.core_splice, cfg.ff_filter, cfg.xtb_filter,
                cfg.core_ff_filter, cfg.core_xtb_filter, cfg.final_ez_ff, cfg.final_ez_xtb):
        for key, value in vars(obj).items():
            default = getattr(type(obj), key, None)
            if isinstance(default, bool) and not isinstance(value, bool):
                raise ValueError(f"{key} 需要布尔值 true 或 false")
            if type(default) is int and type(value) is not int:
                raise ValueError(f"{key} 需要整数")
            if type(default) is float and (type(value) not in (int, float) or not math.isfinite(value)):
                raise ValueError(f"{key} 需要有限数值")
    for stage, splice in (("core", cfg.core_splice), ("assembly", cfg.splice)):
        if splice.torsion_samples < 0 or splice.target_bond_length <= 0:
            raise ValueError(f"{stage}.splice 的 torsion_samples 不能为负，target_bond_length 必须为正")
        if splice.sample_select not in ("energy", "geometry"):
            raise ValueError(f"{stage}.splice.sample_select 应为 geometry 或 energy")
    for stage, ff, xtb in (("core", cfg.core_ff_filter, cfg.core_xtb_filter),
                           ("assembly", cfg.ff_filter, cfg.xtb_filter),
                           ("final", cfg.final_ez_ff, cfg.final_ez_xtb)):
        if ff.enabled and xtb.enabled:
            raise ValueError(f"{stage} 同一步不能同时启用力场和 xTB")
    for name in ("core_max_dihedral_deg", "arm_max_dihedral_deg"):
        value = getattr(cfg, "final_" + name)
        if value is not None and (type(value) not in (int, float) or not 0 <= value <= 180):
            raise ValueError(f"final.{name} 必须为 null 或 0 至 180 度")
    if cfg.layers < 0 or cfg.n_workers < 0:
        raise ValueError("layers、n_workers 均不能为负")
    if cfg.assess.relax and (cfg.assess.relax_max_iters < 1 or cfg.assess.relax_radius < 0):
        raise ValueError("relax_max_iters 至少为 1，relax_radius 不能为负")
    if cfg.splice.bond_type not in (0, 1, 2) or cfg.core.join_bond_type not in (0, 1, 2):
        raise ValueError("splice.bond_type 和 core.join_bond_type 必须是 0、1 或 2")
    if cfg.fragment_ids is not None and not cfg.fragment_ids:
        raise ValueError("fragment_ids 不能是空列表，使用 null 表示全部片段")
    if not 0 <= cfg.assess.min_pi_fraction <= 1 or cfg.assess.min_pi_atoms < 0:
        raise ValueError("min_pi_fraction 要在 0 到 1 之间，min_pi_atoms 不能为负")
    if cfg.core.edges and (cfg.layers != 0 or cfg.symmetric or cfg.layer_rules):
        raise ValueError("显式 core.edges 要求 layers=0, symmetric=false 且不使用 layer_rules")
    if cfg.core.edges and any(f.enabled for f in (
            cfg.xtb_filter, cfg.ff_filter, cfg.core_ff_filter, cfg.core_xtb_filter)):
        raise ValueError("显式 core.edges 统一在整图嵌入后做力场优化，不支持逐步过滤器")
    if cfg.sampling_strategy not in ("stratified", "ordered"):
        raise ValueError("sampling_strategy 应为 stratified 或 ordered")
    if cfg.growth_site_strategy not in ("first", "farthest", "all"):
        raise ValueError("growth_site_strategy 应为 first、farthest 或 all")
    for name in ("max_conformers_per_product", "max_stereoisomers", "chunk_size"):
        if getattr(cfg, name) < 1:
            raise ValueError(f"{name} 必须是正整数")
    for name in ("max_products", "max_states_per_layer", "max_splice_jobs"):
        value = getattr(cfg, name)
        if value is not None and (type(value) is not int or value < 1):
            raise ValueError(f"{name} 必须为正整数或 null")
    if cfg.verify_3d_c2 and (not cfg.symmetric or cfg.c2_3d_tolerance <= 0):
        raise ValueError("verify_3d_c2 需要 symmetric=true 和正的 c2_3d_tolerance")
    if not cfg.store_intermediates and cfg.layers > 0:
        raise ValueError("store_intermediates=False 会破坏装配树与回放")


def check_xtb_programs(cfg: AssemblyConfig, *, prepared: bool) -> None:
    """Check each active stage's own binary, even when several use xTB."""
    from . import prep

    for stage, active, xtb in (
        ("core", not prepared, cfg.core_xtb_filter),
        ("assembly", cfg.layers > 0, cfg.xtb_filter),
        ("final", cfg.enumerate_ez, cfg.final_ez_xtb),
    ):
        if active and xtb.enabled and not prep.xtb_available(xtb.xtb_bin):
            raise ValueError(f"{stage} 启用了 xTB，但 xTB 不可用：{xtb.xtb_bin!r}")


def limit_tasks(tasks, cfg, stats):
    """Apply a run-wide budget before submitting ordinary 3D splice jobs."""
    if cfg.max_splice_jobs is None:
        return tasks
    left = max(0, cfg.max_splice_jobs - stats["splice_jobs"])
    if sum(len(t["jobs"]) for t in tasks) <= left:
        return tasks
    stats["truncated"] = stats["budget_exhausted"] = True
    if not left:
        return []
    # Distribute scarce slots across parents and fragment families.
    by_parent = defaultdict(list)
    for task in tasks:
        by_parent[task["parent_key"]].extend(task["jobs"])
    parents = {t["parent_key"]: t for t in tasks}
    chosen = defaultdict(list)
    def candidate_jobs(key, jobs):
        for job in balanced(jobs, lambda j: j["fragment_id"], cfg.sampling_strategy):
            yield key, job
    if cfg.sampling_strategy == "stratified":
        candidates = interleave(candidate_jobs(k, jobs) for k, jobs in by_parent.items())
    else:
        candidates = ((k, job) for k, jobs in by_parent.items() for job in jobs)
    for k, job in candidates:
        chosen[k].append(job)
        left -= 1
        if not left:
            break
    return [{**parents[k], "jobs": jobs[i:i + cfg.chunk_size]} for k, jobs in chosen.items()
            for i in range(0, len(jobs), cfg.chunk_size)]


def extend_junctions(previous, splice):
    """Hydrogens are removed at every join, so even old indices can move."""
    remap = splice.merged_to_final
    history = [[remap[a], remap[b]] for a, b in previous]
    if splice.junction:
        history.append([splice.junction.parent_atom, splice.junction.fragment_atom])
    return history


def seed_junctions(seed):
    if seed.explicit_junctions:
        return seed.explicit_junctions
    j = seed.join_junction
    return [[j.parent_atom, j.fragment_atom]] if j else []


def identity(state):
    return state["inchi_key"] or state["smiles"]


def stratum(state):
    return (state.get("route") or [""])[0]


def _refine_stereo(mol, cfg, stats):
    """Rotating a geometric isomer invalidates the last optimized coordinates."""
    from .sampling import SampleCandidate, select_best_sample

    ff, xtb = cfg.final_ez_ff, cfg.final_ez_xtb
    if not (ff.enabled or xtb.enabled):
        return mol
    sample = select_best_sample(
        [SampleCandidate(0.0, mol)], ff_filter=ff, xtb_filter=xtb, counters=stats
    )
    if sample is None or stereo.mismatched_bonds(sample.candidate.mol):
        stats["stereo_refine_fail"] = stats.get("stereo_refine_fail", 0) + 1
        return None
    stats["stereo_refined"] = stats.get("stereo_refined", 0) + 1
    return sample.candidate.mol


def final_filters(state, report, cfg, stats):
    """Recheck optional hard dihedral cutoffs after later joins and relaxation."""
    if cfg.final_core_max_dihedral_deg is None and cfg.final_arm_max_dihedral_deg is None:
        return True
    mol = chem.load_molblock(report.relaxed_molblock or state["molblock"])
    checks = []
    for i, (a, b) in enumerate(state.get("junctions", [])):
        is_core = i == 0 and len(cfg.core.units) == 2
        limit = cfg.final_core_max_dihedral_deg if is_core else cfg.final_arm_max_dihedral_deg
        if limit is None:
            continue
        angle, kind = chem.junction_dihedral(mol, a, b)
        checks.append({"atoms": [a, b], "angle": angle, "definition": kind, "max": limit,
                       "stage": "core" if is_core else "arm"})
        if angle is not None and (not math.isfinite(angle) or angle > limit):
            stats["final_dihedral_rejected"] = stats.get("final_dihedral_rejected", 0) + 1
            return False
    report.details["final_filters"] = checks
    return True


def stereo_assignments(state, config, stats):
    """Enumerate per route. Optimizations are scheduled individually afterwards."""
    if not config.enumerate_ez or "=" not in state["smiles"]:
        return [None]
    mol = chem.load_molblock(state["molblock"])
    assignments = []
    for variant in stereo.variants(mol, True, int(config.max_stereoisomers)):
        if not variant.recipe:
            return [None]
        if variant.truncated:
            stats["stereo_truncated"] = stats["truncated"] = True
        stats["stereo_assignments"] = stats.get("stereo_assignments", 0) + 1
        assignments.append(variant)
    return assignments


def refine_assignment(job, config, stats):
    state, variant = job
    if variant is None:
        return state
    refined = _refine_stereo(variant.mol, config, stats)
    if refined is None:
        return None
    props = chem.mol_properties(refined)
    info = json.loads(state.get("seed_json") or "{}")
    info["double_stereo"] = variant.recipe
    return {**state, **props, "molblock": chem.mol_to_molblock(refined),
            "seed_json": json.dumps(info)}


def group_candidates(states, config, stats):
    groups = defaultdict(list)
    for state in states:
        group = groups[identity(state)]
        if group:
            stats["dedupe_in_run"] += 1
        if len(group) < config.max_conformers_per_product:
            group.append(state)
        else:
            stats["conformer_truncated"] = stats.get("conformer_truncated", 0) + 1
    return balanced(groups.values(), lambda g: stratum(g[0]), config.sampling_strategy)


def exclude_existing(db, groups, stats):
    keys = db.existing_inchi_keys((g[0]["inchi_key"] for g in groups), accepted_only=True)
    smiles = db.existing_smiles((g[0]["smiles"] for g in groups if not g[0]["inchi_key"]),
                                accepted_only=True)
    blocked = keys | smiles
    filtered = [g for g in groups if identity(g[0]) not in blocked]
    stats["dedupe_db"] += len(groups) - len(filtered)
    return filtered


def conformer_rank(report):
    """Quality first, then geometric diagnostics. Stable ties keep input order."""
    return ({"pass": 0, "warn": 1, "reject": 2}[report.status],
            -report.scores.get("total", 0.), report.metrics.get("n_severe_clashes", 0),
            report.metrics.get("n_clashes", 0), report.metrics.get("junction_max_dihedral", 0.),
            report.metrics.get("relax_energy_after", float("inf")),
            report.metrics.get("c2_rmsd_A", float("inf")))


def select_conformer(group, assessments, stats):
    ranked = sorted(group, key=lambda s: conformer_rank(assessments[s["key"]]))
    best = ranked[0]
    if best is not group[0]:
        stats["better_conformer_selected"] = stats.get("better_conformer_selected", 0) + 1
    report = assessments[best["key"]]
    report.details["conformers_considered"] = len(group)
    report.details["fragment_sequence"] = best.get("route", [])
    if len(ranked) > 1 or report.relaxed_molblock:
        best["conformers"] = [
            {"molblock": s["molblock"], "status": assessments[s["key"]].status,
             "score": assessments[s["key"]].scores.get("total", 0.),
             "route": {k: s.get(k) for k in (
                 "route", "parent_product_id", "fragment_id", "site_parent_atom", "site_parent_h",
                 "site_fragment_atom", "site_fragment_h", "junctions", "seed_json", "sources_rle",
             )} | {"assessment": assessments[s["key"]].to_dict()}} for s in ranked
        ]
    if report.relaxed_molblock:
        best["molblock"] = report.relaxed_molblock
    return best
