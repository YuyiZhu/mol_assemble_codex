"""Enumerate undefined, non-ring double bonds without reordering atoms.

A recipe fixes *relative* cis/trans positions of named neighbours. No assumption
about their CIP priority is needed, including for a substituted =CH2 group.
"""
from __future__ import annotations

import itertools
import json
import math
from dataclasses import dataclass

from rdkit import Chem
from rdkit.Chem import rdMolTransforms

from . import chem


def undefined_bonds(mol: Chem.Mol) -> list[Chem.Bond]:
    if not any(b.GetBondType() == Chem.BondType.DOUBLE for b in mol.GetBonds()):
        return []
    # A crossed V2000 double bond (STEREOANY) can be written even for
    # equivalent substituents. Re-perceive eligibility before enumerating.
    probe = Chem.Mol(mol)
    for b in probe.GetBonds():
        if b.GetStereo() == Chem.BondStereo.STEREOANY:
            b.SetStereo(Chem.BondStereo.STEREONONE)
            b.SetBondDir(Chem.BondDir.NONE)
    return [
        mol.GetBondWithIdx(info.centeredOn)
        for info in Chem.FindPotentialStereo(probe)
        if info.type == Chem.StereoType.Bond_Double
        and info.specified != Chem.StereoSpecified.Specified
    ]


def _neighbors(bond: Chem.Bond) -> list[int]:
    a, b = bond.GetBeginAtom(), bond.GetEndAtom()
    i, j = a.GetIdx(), b.GetIdx()

    def other(atom, excluded):
        return min((n.GetAtomicNum() == 1, n.GetIdx()) for n in atom.GetNeighbors()
                   if n.GetIdx() != excluded)[1]

    return [other(a, j), i, j, other(b, i)]


def set_orientations(mol: Chem.Mol, recipe: list[list[int]]) -> Chem.Mol:
    """Rotate one side of each bridge, preserve all other assigned stereocenters."""
    if not recipe:
        return mol
    out = Chem.Mol(mol)
    eligible = {frozenset((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))
                for b in undefined_bonds(out) if not b.IsInRing()}
    for x, a, b, y, trans in recipe:
        edge = frozenset((a, b))
        if edge not in eligible or trans not in (0, 1):
            raise ValueError(f"无效的双键立体记录 {a}-{b}")
        eligible.remove(edge)
        bond = out.GetBondBetweenAtoms(a, b)
        if bond.GetBeginAtomIdx() != a:
            x, a, b, y = y, b, a, x
        rdMolTransforms.SetDihedralDeg(out.GetConformer(), x, a, b, y, 180.0 if trans else 0.0)
        bond.SetBondDir(Chem.BondDir.NONE)
        bond.SetStereoAtoms(x, y)
        bond.SetStereo(Chem.BondStereo.STEREOTRANS if trans else Chem.BondStereo.STEREOCIS)
    Chem.SetDoubleBondNeighborDirections(out)
    Chem.AssignStereochemistry(out, cleanIt=True, force=True)
    return out


def clear_alkene_assignments(mol: Chem.Mol) -> Chem.Mol:
    """Reopen only non-ring double bonds. Leave chiral atoms and ring stereo intact."""
    out = Chem.Mol(mol)
    for bond in out.GetBonds():
        if bond.GetBondType() == Chem.BondType.DOUBLE and not bond.IsInRing():
            bond.SetStereo(Chem.BondStereo.STEREONONE)
            bond.SetBondDir(Chem.BondDir.NONE)
        elif bond.GetBondDir() in (Chem.BondDir.ENDUPRIGHT, Chem.BondDir.ENDDOWNRIGHT):
            bond.SetBondDir(Chem.BondDir.NONE)
    Chem.SetDoubleBondNeighborDirections(out)
    return out


def replay(mol: Chem.Mol, seed_json: str) -> Chem.Mol:
    seed = json.loads(seed_json or "{}")
    if seed.get("reset_double_stereo"):
        mol = clear_alkene_assignments(mol)
    return set_orientations(mol, seed.get("double_stereo", []))


def mismatched_bonds(mol: Chem.Mol) -> list[list[int]]:
    """Check specified double-bond labels against coordinates after optimization."""
    bad = []
    for bond in mol.GetBonds():
        if bond.GetBondType() != Chem.BondType.DOUBLE or len(bond.GetStereoAtoms()) != 2:
            continue
        tag = bond.GetStereo()
        if tag in (Chem.BondStereo.STEREONONE, Chem.BondStereo.STEREOANY):
            continue
        a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        x, y = bond.GetStereoAtoms()
        angle = rdMolTransforms.GetDihedralDeg(mol.GetConformer(), x, a, b, y)
        trans = tag in (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOTRANS)
        if not math.isfinite(angle) or (abs(angle) > 90.) != trans:
            bad.append([a, b])
    return bad


@dataclass
class Variant:
    mol: Chem.Mol
    recipe: list[list[int]]
    truncated: bool = False

    def __getstate__(self):
        # Preserve coordinates across the enumeration and optimization workers.
        props = Chem.PropertyPickleOptions
        return self.mol.ToBinary(props.AllProps | props.CoordsAsDouble), self.recipe, self.truncated

    def __setstate__(self, state):
        binary, self.recipe, self.truncated = state
        self.mol = Chem.Mol(binary)


def variants(mol: Chem.Mol, enabled: bool, limit: int):
    """Enumerate only valid E/Z centers. Cap raw assignments before search."""
    if not enabled:
        yield Variant(mol, [])
        return
    free = [_neighbors(b) for b in undefined_bonds(mol) if not b.IsInRing()]
    if not free:
        yield Variant(mol, [])
        return
    if limit < 1:
        raise ValueError("max_stereoisomers 必须大于 0")
    seen = set()
    truncated = 2 ** len(free) > limit
    for bits in itertools.islice(itertools.product((1, 0), repeat=len(free)), limit):
        recipe = [edge + [bit] for edge, bit in zip(free, bits)]
        candidate = set_orientations(mol, recipe)
        key = chem.mol_properties(candidate)["smiles"]
        if key not in seen:
            seen.add(key)
            yield Variant(candidate, recipe, truncated)
