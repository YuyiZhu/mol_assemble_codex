"""Prepare each distinct auto-core stereoisomer before selecting arm sites."""
from __future__ import annotations

import json
import math
import os
from dataclasses import replace

from rdkit import Chem
from rdkit.Chem import rdCIPLabeler, rdDetermineBonds, rdMolTransforms

from . import assess, chem, prep, provenance, sampling, stereo
from .config import (AssessConfig, CoreSpec, ff_filter_config_from_dict, splice_config_from_dict,
                     xtb_filter_config_from_dict)
from .models import OpenSite


def _edges(mol):
    return {tuple(sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))) for b in mol.GetBonds()}


def check_optimization(reference, optimized):
    """xTB returns XYZ, not a graph. Compare the independently perceived adjacency."""
    if [a.GetAtomicNum() for a in reference.GetAtoms()] != [a.GetAtomicNum() for a in optimized.GetAtoms()]:
        raise ValueError("核心优化后原子顺序或数量变化")
    expected = _edges(reference)
    if expected != _edges(optimized):
        raise ValueError("核心优化后分子图连接变化")
    if any(reference.GetBondBetweenAtoms(a, b).GetBondType() != optimized.GetBondBetweenAtoms(a, b).GetBondType()
           for a, b in expected):
        raise ValueError("核心优化后分子图键级变化")
    perceived = Chem.Mol(optimized)
    rdDetermineBonds.DetermineConnectivity(perceived, useVdw=True, covFactor=1.25)
    observed = _edges(perceived)
    if expected != observed:
        raise ValueError(f"核心拓扑变化，断键 {sorted(expected - observed)}，新增键 {sorted(observed - expected)}")
    # Test the coordinates against the labels on the original graph, even when
    # the optimizer returns a molecule with different or missing stereo tags.
    probe = Chem.Mol(reference)
    probe.RemoveAllConformers()
    probe.AddConformer(optimized.GetConformer(), assignId=True)
    bad = stereo.mismatched_bonds(probe)
    if bad:
        raise ValueError(f"核心双键构型翻转 {bad}")
    tetra = {a.GetIdx(): a.GetChiralTag() for a in probe.GetAtoms()
             if a.GetChiralTag() in (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW)}
    if tetra:
        Chem.AssignAtomChiralTagsFromStructure(probe, replaceExistingTags=True)
        if any(probe.GetAtomWithIdx(i).GetChiralTag() != tag for i, tag in tetra.items()):
            raise ValueError("核心已指定的手性中心发生翻转")


def _labels(mol):
    probe = Chem.Mol(mol)
    rdCIPLabeler.AssignCIPLabels(probe)
    return [{"atoms": [b.GetBeginAtomIdx(), b.GetEndAtomIdx()], "label": b.GetProp("_CIPCode")}
            for b in probe.GetBonds() if b.GetBondType() == Chem.BondType.DOUBLE and b.HasProp("_CIPCode")]


def with_open_sites(seed, spec):
    """Share the immutable optimized geometry. Each run owns its site list and seed JSON."""
    chosen = chem.choose_core_open_sites(seed.mol, seed.available_sites, indices=spec.open_sites)
    sites = [OpenSite(atom_idx=s.atom_idx, h_idx=s.h_idx, side=side)
             for s, side in zip(chosen, ("L", "R"))]
    data = json.loads(seed.seed_json)
    data.update(core_id=spec.core_id, open_sites=[[s.atom_idx, s.h_idx, s.side] for s in sites])
    return replace(seed, open_sites=sites, seed_json=json.dumps(data, ensure_ascii=False))


class CorePreparation:
    """Run-level work shared by all site pairs, layer counts and worker processes."""

    def __init__(self, options: dict, stats: dict, skipped: list):
        self.options = options
        requested = options.get("workers", 1)
        self.workers = requested or min(8, os.cpu_count() or 1)
        self.splice = splice_config_from_dict(options.get("splice"))
        self.xtb = xtb_filter_config_from_dict(options.get("xtb_filter"))
        self.ff = ff_filter_config_from_dict(options.get("ff_filter"))
        self.prefer_c2 = options.get("prefer_c2", False)
        self.enabled = options.get("enumerate_ez", True)
        self.limit = options.get("max_stereoisomers", 32)
        self.reset = self.enabled and not options.get("preserve_assigned_stereo", True)
        # A raw splice can contain close contacts which disappear after relaxation.
        self.contacts = AssessConfig(
            vdw_scale_severe=options.get("initial_clash_scale", 0.5),
            include_h_contacts=options.get("include_h_contacts", False),
            max_severe_clashes=options.get("max_severe_clashes", 0),
        )
        self.stats = stats
        self.skipped = skipped
        self.seeds: dict[str, provenance.CoreBuildResult] = {}
        stats.update(requested_workers=requested, workers=self.workers,
                     enumerate_ez=self.enabled, max_stereoisomers=self.limit,
                     preserve_assigned_stereo=options.get("preserve_assigned_stereo", True),
                     initial_clash_scale=self.contacts.vdw_scale_severe,
                     include_h_contacts=self.contacts.include_h_contacts,
                     max_severe_clashes=self.contacts.max_severe_clashes, prefer_c2=self.prefer_c2,
                     dedupe_site_pairs=options.get("dedupe_site_pairs", True),
                     raw_site_pairs=0, equivalent_site_pairs_removed=0,
                     structures=0, variants=0, accepted=0, rejected=0, site_pairs=0, selected=0,
                     stereo_truncated=False, truncated_cores=[], optimizations={})
        if self.xtb.enabled and not prep.xtb_available(self.xtb.xtb_bin):
            raise ValueError(f"xTB 不可用：{self.xtb.xtb_bin}")

    def merge(self, stats, skipped):
        """Merge one isomer's results in enumeration order in the parent."""
        for key in ("accepted", "rejected", "raw_site_pairs", "equivalent_site_pairs_removed"):
            self.stats[key] += stats.get(key, 0)
        totals = self.stats["optimizations"]
        for key, count in stats.get("optimizations", {}).items():
            totals[key] = totals.get(key, 0) + count
        self.skipped.extend(skipped)

    def _samples(self, base, seed, variant, library):
        junction = seed.join_junction
        # Never compare E to Z by energy. Only compare torsions within one assignment.
        if (not junction or self.splice.sample_select != "energy"
                or not (self.xtb.enabled or self.ff.enabled)
                or any({a, b} == {junction.parent_atom, junction.fragment_atom}
                       for _, a, b, _, _ in variant.recipe)):
            yield 0.0, variant.mol
            return
        angles = ([0.0, math.pi] if junction.bond_type == 2
                  else sampling.torsion_angles(self.splice.torsion_samples))
        for angle in angles:
            trial = provenance.build_core(base, library, self.splice, torsion_angle=angle, defer_open_sites=True)
            if trial.ok:
                mol = stereo.clear_alkene_assignments(trial.mol) if self.reset else trial.mol
                yield angle, stereo.set_orientations(mol, variant.recipe)

    def _optimize(self, base, seed, variant, library):
        candidates = []
        errors = []
        for angle, mol in self._samples(base, seed, variant, library):
            clash = assess.contact_analysis(mol, self.contacts)["n_severe_clashes"]
            if clash > self.contacts.max_severe_clashes:
                errors.append(f"初始严重碰撞 {clash} > {self.contacts.max_severe_clashes}")
                continue
            candidates.append(sampling.SampleCandidate(angle, Chem.Mol(mol), seed.join_junction))
        if not candidates:
            raise ValueError(errors[0] if errors else "无法构建初始构象")
        if not (self.ff.enabled or self.xtb.enabled):
            return candidates[0].mol, {}
        selected = sampling.select_best_sample(
            candidates, xtb_filter=self.xtb, ff_filter=self.ff,
            counters=self.stats["optimizations"], errors=errors,
            validate_optimized=lambda mol: check_optimization(variant.mol, mol),
        )
        if selected is None:
            raise ValueError("，".join(dict.fromkeys(errors)) or "核心优化失败")
        return selected.candidate.mol, selected.meta

    def assignments(self, base: CoreSpec, seed):
        self.stats["structures"] += 1
        mol = stereo.clear_alkene_assignments(seed.mol) if self.reset else seed.mol
        for index, variant in enumerate(stereo.variants(mol, self.enabled, self.limit), 1):
            if index == 1 and variant.truncated:
                self.stats["stereo_truncated"] = True
                self.stats["truncated_cores"].append(base.core_id)
            self.stats["variants"] += 1
            name = f"{base.core_id}-ez{index}" if variant.recipe else base.core_id
            yield replace(base, core_id=name), variant

    def prepare(self, spec, seed, variant, library):
        labels = _labels(variant.mol)
        try:
            optimized, details = self._optimize(spec, seed, variant, library)
        except ValueError as exc:
            self.stats["rejected"] += 1
            self.skipped.append({"core_id": spec.core_id, "stage": "core_preparation",
                                 "ez": labels, "error": str(exc)})
            return None
        data = json.loads(seed.seed_json)
        data.update(core_id=spec.core_id, double_stereo=variant.recipe, reset_double_stereo=self.reset,
                    ez=labels, optimization=details, stereo_truncated=variant.truncated)
        junction = seed.join_junction
        if junction:
            a, b = junction.parent_atom, junction.fragment_atom
            left, right = chem._junction_angles(optimized, a, b)
            junction = replace(junction, parent_angle=left, fragment_angle=right,
                               bond_length=rdMolTransforms.GetBondLength(optimized.GetConformer(), a, b))
            data["join_junction"] = provenance._junction_to_dict(junction)
        prepared = replace(seed, join_junction=junction, seed_json=json.dumps(data, ensure_ascii=False))
        sampling.update_geometry(prepared, optimized)
        self.stats["accepted"] += 1
        return prepared
