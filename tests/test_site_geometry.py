"""Regressions from the 8024742 site, alkene and convergence audit."""
from itertools import combinations
from pathlib import Path

import pytest
from rdkit.Chem import rdMolTransforms

from molassembly import assess, chem, prep, provenance, stereo
from molassembly.config import CoreSpec, PrepConfig, SiteConfig
from molassembly.fragments import FragmentLibrary
from molassembly.models import SiteRef


def test_effective_hydrogen_survives_every_site_path(tmp_path):
    lib = FragmentLibrary()
    f = lib.add_from_smiles("ethylene", "C=C")
    path = tmp_path / "lib.json"
    lib.save_json(path)
    for copy in [lib, FragmentLibrary.from_json(path), FragmentLibrary.from_payload(lib.to_payload())]:
        assert [s.h_count for s in copy.get(f.fragment_id).sites] == [1, 1]
        core = provenance.build_core(CoreSpec(units=[f.fragment_id] * 2, joins=[(0, 0)]), copy)
        assert core.ok and [s.h_count for s in core.available_sites] == [1, 1]
        ranks = chem._canonical_ranks(core.mol)
        assert all(s.symmetry_rank == ranks[s.atom_idx] for s in core.available_sites)
    with pytest.raises(ValueError, match="不饱和"):
        FragmentLibrary.from_json(path, site_config=SiteConfig(allow_unsaturated_2h_as_1h=False))
    assert not provenance.build_core(CoreSpec(units=[f.fragment_id], open_sites=[0, 0]), lib).ok


def test_fluorene_locally_planar_without_minimization():
    lib = FragmentLibrary.from_json(Path(__file__).parents[1] / "examples/fragments.json")
    f = lib.get("9h-25a58e3f")
    mol = chem.load_molblock(f.molblock)
    a = SiteRef(f.sites[0].atom_idx, f.sites[0].h_idx)
    res = chem.splice_molecules(mol, a, mol, a)
    assert res.ok and res.formula == "C26H16"
    assert len(res.deleted_merged) == 4 and res.junction.bond_type == 2
    assert res.junction.bond_length == pytest.approx(1.34)
    for idx in (res.junction.parent_atom, res.junction.fragment_atom):
        neighbors = [n.GetIdx() for n in res.mol.GetAtomWithIdx(idx).GetNeighbors()]
        total = sum(rdMolTransforms.GetAngleDeg(res.mol.GetConformer(), i, idx, j)
                    for i, j in combinations(neighbors, 2))
        assert total == pytest.approx(360., abs=1e-5)
    assert not chem.splice_molecules(mol, a, mol, a, torsion_angle=0.5).ok
    assert not stereo.undefined_bonds(res.mol)


@pytest.mark.parametrize("smiles,count", [
    ("c1ccccc1C=Cc1ccccc1", 2), ("CC=CC=CC", 3), ("FC=CC=CCl", 4),
    ("C1(CCCCC1)=C2CCCCC2", 1), ("C=C", 1), ("F/C=C/F", 1),
])
def test_enumerate_ez_coordinates_and_roundtrip(smiles, count, mol_from_smiles):
    mol = chem.load_molblock(chem.mol_to_molblock(mol_from_smiles(smiles)))
    isomers = list(stereo.variants(mol, True, 16))
    assert len(isomers) == count
    if count > 1:
        assert assess.assess_molecule(mol).metrics["n_undefined_double_stereo"] > 0
        assert list(stereo.variants(mol, True, 1))[0].truncated
    for item in isomers:
        assert not stereo.mismatched_bonds(item.mol)
        assert not stereo.undefined_bonds(item.mol)
        loaded = chem.load_molblock(chem.mol_to_molblock(item.mol))
        assert chem.mol_properties(loaded)["inchi_key"] == chem.mol_properties(item.mol)["inchi_key"]


def test_max_iters_not_success(mol_from_smiles):
    mol = mol_from_smiles("CCCCCCC", optimize=False)
    ok, _, energy, error = prep.optimize_with_ff(mol, PrepConfig(ff_max_iters=1))
    assert not ok and energy is None and "未收敛" in error
