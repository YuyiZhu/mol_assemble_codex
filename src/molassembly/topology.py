"""Explicit multi-arm, ring-closure and aromatic fusion recipes.

All references are to the immutable starting fragments. The graph is edited
once, sanitized and embedded as a whole. No incremental rotor is used to try to
close a ring. These are connectivity constraints, not synthesis predictions.
"""
from __future__ import annotations

import json
from dataclasses import asdict

from rdkit import Chem

from . import chem, prep
from .config import PrepConfig
from .models import AtomSource

# Each mapped 1 is retained. Each mapped 2 is cut with its whole substituent.
# Matching a motif never asserts that an actual chemical reaction will work.
MOTIFS = {
    "aryl_halide_boronic_acid": ("[c:1]-[Cl,Br,I:2]", "[c:1]-[B:2]([OH])[OH]"),
    "aryl_halide_amine": ("[c:1]-[Cl,Br,I:2]", "[N;X3;+0;!$(N-C=O):1]-[#1:2]"),
}


def _motif_sites(mol, pattern):
    query = Chem.MolFromSmarts(pattern)
    if query is None:
        raise ValueError(f"无效的反应位点 SMARTS {pattern}")
    labels = [atom.GetAtomMapNum() for atom in query.GetAtoms()]
    if labels.count(1) != 1 or labels.count(2) != 1:
        raise ValueError("反应 SMARTS 要求 :1 标注保留原子、:2 标注离去基")
    i, j = labels.index(1), labels.index(2)
    if not query.GetBondBetweenAtoms(i, j):
        raise ValueError("反应模板的保留原子和离去基必须相邻")
    hits = mol.GetSubstructMatches(query, uniquify=False, useChirality=True, maxMatches=100001)
    if len(hits) > 100000:
        raise ValueError("反应 SMARTS 过于宽泛")
    return sorted({(hit[i], hit[j]) for hit in hits})


def _leaving_group(mol, anchor, leaving):
    """The removed component may not include the retained anchor."""
    bond = mol.GetBondBetweenAtoms(anchor, leaving)
    if bond.IsInRing() or bond.GetBondType() != Chem.BondType.SINGLE:
        raise ValueError("反应模板只允许切断非环单键")
    queue = [leaving]
    removed = set()
    while queue:
        i = queue.pop()
        if i not in removed:
            removed.add(i)
            queue.extend(n.GetIdx() for n in mol.GetAtomWithIdx(i).GetNeighbors()
                         if n.GetIdx() != anchor and n.GetIdx() not in removed)
    return removed


class _Graph:
    def __init__(self, fragments):
        self.fragments = fragments
        self.mols = [chem.load_molblock(f.molblock) for f in fragments]
        self.offsets, self.origins = [], []
        merged = Chem.Mol()
        for unit, mol in enumerate(self.mols):
            self.offsets.append(merged.GetNumAtoms())
            self.origins.extend((unit, i) for i in range(mol.GetNumAtoms()))
            merged = Chem.CombineMols(merged, mol)
        self.graph = Chem.RWMol(merged)
        self.graph.RemoveAllConformers()
        self.deleted = set()
        self.used = set()
        self.joins = []
        self.shared = {}

    def _claim(self, atom, removed):
        if atom in self.used or atom in self.deleted or (self.used | self.deleted) & removed:
            raise ValueError("连接原子或离去基被重复使用")
        self.used.add(atom)
        self.deleted.update(removed)
        return atom

    def _unit(self, ref, length=2):
        if not isinstance(ref, list) or len(ref) != length or not all(type(i) is int and i >= 0 for i in ref):
            raise ValueError(f"端点应为 {length} 个从 0 起算的非负整数: {ref}")
        if ref[0] >= len(self.mols):
            raise ValueError(f"片段序号越界: {ref[0]}")
        return ref[0]

    def _site(self, ref):
        unit = self._unit(ref)
        if ref[1] >= len(self.fragments[unit].sites):
            raise ValueError(f"片段位点序号越界: {ref}")
        return self.fragments[unit].sites[ref[1]]

    def _remove_h(self, ref, count):
        site = self._site(ref)
        u = ref[0]
        leaving = {site.h_idx} if count == 1 else set(chem._site_hydrogen_indices(self.mols[u], site.atom_idx))
        if len(leaving) != count:
            raise ValueError("指定键级与可消耗氢数不一致")
        offset = self.offsets[u]
        return self._claim(offset + site.atom_idx, {offset + i for i in leaving})

    def _handle(self, ref, pattern):
        unit = self._unit(ref)
        matches = _motif_sites(self.mols[unit], pattern)
        if ref[1] >= len(matches):
            raise ValueError(f"反应位点不匹配或序号越界: {ref}")
        a, b = matches[ref[1]]
        leaving = _leaving_group(self.mols[unit], a, b)
        offset = self.offsets[unit]
        return self._claim(offset + a, {offset + i for i in leaving})

    def _fuse(self, a, b):
        """Identify B's two aromatic C-H atoms with A's in the specified order."""
        if self._unit(a, 3) == self._unit(b, 3):
            raise ValueError("稠合需要两个不同片段实例")
        edges = []
        for u, i, j in (a, b):
            pair = [self._remove_h([u, k], 1) for k in (i, j)]
            atoms = [self.graph.GetAtomWithIdx(k) for k in pair]
            bond = self.graph.GetBondBetweenAtoms(*pair)
            if (not bond or not bond.GetIsAromatic() or
                    any(x.GetAtomicNum() != 6 or x.GetFormalCharge() or x.GetDegree() != 3 for x in atoms)):
                raise ValueError("稠合只支持相邻的中性芳香 C–H 位点")
            edges.append(pair)
        keep, drop = edges
        for x, y in zip(keep, drop):
            if self.graph.GetAtomWithIdx(x).GetIsotope() != self.graph.GetAtomWithIdx(y).GetIsotope():
                raise ValueError("稠合不能合并不同同位素")
            atom = self.graph.GetAtomWithIdx(y)
            for bond in list(atom.GetBonds()):
                other = bond.GetOtherAtomIdx(y)
                if other in self.deleted or other in drop:
                    continue
                if self.graph.GetBondBetweenAtoms(x, other):
                    raise ValueError("稠合产生重复键")
                self.graph.AddBond(x, other, bond.GetBondType())
            self.deleted.add(y)
            self.shared[x] = y
        self.joins.append(keep)

    def add(self, edge, cfg, motifs):
        if not isinstance(edge, dict) or set(edge) - {"kind", "a", "b", "order", "template"}:
            raise ValueError(f"未知的连接字段: {edge}")
        a, b = edge["a"], edge["b"]
        kind = edge.get("kind", "couple")
        if kind == "fuse":
            if "order" in edge or "template" in edge:
                raise ValueError("fuse 不接受 order 或 template")
            return self._fuse(a, b)
        if kind == "reaction":
            motif = motifs.get(edge.get("template"))
            if not isinstance(motif, (tuple, list)) or len(motif) != 2 or edge.get("order", 1) != 1:
                raise ValueError("reaction 需要左右各一个 SMARTS，仅支持生成单键")
            x, y = self._handle(a, motif[0]), self._handle(b, motif[1])
            order = 1
        elif kind == "couple":
            sa, sb = self._site(a), self._site(b)
            order = chem.resolve_bond_order(self.mols[a[0]], sa, self.mols[b[0]], sb, cfg)
            if edge.get("order", order) != order or "template" in edge:
                raise ValueError("couple 的 order 必须符合有效氢数，不接受 template")
            x, y = self._remove_h(a, order), self._remove_h(b, order)
        else:
            raise ValueError(f"未知连接类型 {kind}")
        if x == y or self.graph.GetBondBetweenAtoms(x, y):
            raise ValueError("不可在同一原子或已有键上再次成键")
        self.graph.AddBond(x, y, chem._bond_type(order))
        self.joins.append([x, y])

    def finish(self):
        keep = [i for i in range(len(self.origins)) if i not in self.deleted]
        remap = {old: new for new, old in enumerate(keep)}
        for i in sorted(self.deleted, reverse=True):
            self.graph.RemoveAtom(i)
        mol = self.graph.GetMol()
        Chem.SanitizeMol(mol)
        if len(Chem.GetMolFrags(mol)) != 1:
            raise ValueError("显式连接后的分子仍有孤立片段")
        origins = [self.origins[i] for i in keep]
        sources = [AtomSource(self.fragments[u].fragment_id, i) for u, i in origins]
        shared = {str(remap[i]): [self.origins[i], self.origins[j]] for i, j in self.shared.items()}
        return mol, sources, [[remap[i], remap[j]] for i, j in self.joins], shared


def build(core, library, splice):
    from .provenance import CoreBuildResult

    if core.joins or core.open_sites is not None or core.join_bond_type:
        raise ValueError("显式 core.edges 不可与 joins、open_sites 或 join_bond_type 混用")
    graph = _Graph([library.get(fid) for fid in core.units])
    for edge in core.edges:
        graph.add(edge, splice, {**MOTIFS, **core.reaction_templates})
    mol, sources, joins, shared = graph.finish()
    mol = chem.ensure_3d(mol, optimize=False)
    ok, ff, energy, error = prep.optimize_with_ff(mol, PrepConfig(ff_max_iters=1500))
    if not ok:
        raise ValueError(f"组合后几何优化失败: {error}")
    recipe = {**asdict(core), "splice": asdict(splice), "junctions": joins,
              "shared_sources": shared, "ff": ff, "energy_kcal": energy}
    return CoreBuildResult(ok=True, mol=mol, atom_sources=sources, explicit_junctions=joins,
                           seed_fragment_ids=core.units, seed_json=json.dumps(recipe, ensure_ascii=False),
                           molblock=chem.mol_to_molblock(mol), **chem.mol_properties(mol))
