"""Shared, deterministic final-product selection for both two-arm engines."""
from __future__ import annotations

import json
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
    if cfg.splice.sample_select not in ("energy", "geometry"):
        raise ValueError("splice.sample_select 应为 geometry 或 energy")
    for name in ("max_conformers_per_product", "max_stereoisomers", "chunk_size"):
        if getattr(cfg, name) < 1:
            raise ValueError(f"{name} 必须是正整数")
    for name in ("max_products", "max_states_per_layer"):
        value = getattr(cfg, name)
        if value is not None and value < 1:
            raise ValueError(f"{name} 必须为正整数或 null")
    if cfg.verify_3d_c2 and (not cfg.symmetric or cfg.c2_3d_tolerance <= 0):
        raise ValueError("verify_3d_c2 需要 symmetric=true 和正的 c2_3d_tolerance")
    if not cfg.store_intermediates and cfg.layers > 0:
        raise ValueError("store_intermediates=False 会破坏装配树与回放")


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


def stereoisomers(state, config, stats):
    if not config.enumerate_ez or "=" not in state["smiles"]:
        yield state
        return
    mol = chem.load_molblock(state["molblock"])
    for variant in stereo.variants(mol, True, int(config.max_stereoisomers)):
        if not variant.recipe:
            yield state
            continue
        if variant.truncated:
            stats["stereo_truncated"] = stats["truncated"] = True
        stats["stereo_assignments"] = stats.get("stereo_assignments", 0) + 1
        props = chem.mol_properties(variant.mol)
        info = json.loads(state.get("seed_json") or "{}")
        info["double_stereo"] = variant.recipe
        yield {**state, **props, "molblock": chem.mol_to_molblock(variant.mol),
               "seed_json": json.dumps(info)}


def group_candidates(states, config, stats):
    groups = defaultdict(list)
    for base in states:
        for state in stereoisomers(base, config, stats):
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
            report.metrics.get("relax_energy_after", float("inf")))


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
             )}} for s in ranked
        ]
    if report.relaxed_molblock:
        best["molblock"] = report.relaxed_molblock
    return best
