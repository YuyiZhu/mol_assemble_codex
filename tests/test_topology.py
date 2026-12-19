"""Explicit graph recipes use independently checked chemical identities."""

import json

import pytest
from rdkit import Chem

from molassembly import provenance
from molassembly.assembly import run_assembly
from molassembly.config import assembly_config_from_dict
from molassembly.db import Database
from molassembly.fragments import FragmentLibrary


@pytest.fixture(scope="module")
def lib():
    library = FragmentLibrary()
    for fid, smi in (("Ph", "c1ccccc1"), ("Br", "Brc1ccccc1"), ("BA", "OB(O)c1ccccc1"),
                     ("Am", "Nc1ccccc1")):
        library.add_from_smiles(fid, smi, fragment_id=fid)
    return library


@pytest.mark.parametrize("units,edges,expected", [
    (["Ph"] * 4, [{"a": [0, 2 * i], "b": [i + 1, 0]} for i in range(3)],
     "c1c(-c2ccccc2)cc(-c2ccccc2)cc1-c1ccccc1"),
    (["Ph"] * 2, [{"kind": "fuse", "a": [0, 0, 1], "b": [1, 0, 1]}], "c1ccc2ccccc2c1"),
    (["Ph"] * 3, [{"a": [i, 0], "b": [(i + 1) % 3, 1]} for i in range(3)],
     "c1ccc2c(c1)c1ccccc1c1ccccc21"),
    (["Br", "BA"], [{"kind": "reaction", "template": "aryl_halide_boronic_acid",
                     "a": [0, 0], "b": [1, 0]}], "c1ccc(-c2ccccc2)cc1"),
    (["Br", "Am"], [{"kind": "reaction", "template": "aryl_halide_amine",
                     "a": [0, 0], "b": [1, 0]}], "c1ccc(Nc2ccccc2)cc1"),
])
def test_branch_cycle_fusion_and_motifs(lib, units, edges, expected):
    cfg = assembly_config_from_dict({"layers": 0, "core": {"units": units, "edges": edges}, "n_workers": 1})
    with Database(":memory:") as db:
        run = run_assembly(db, lib, cfg)
        assert run.ok, run.error
        pid, = run.final_product_ids
        p = db.get_product(pid)
        assert p.inchi_key == Chem.MolToInchiKey(Chem.MolFromSmiles(expected))
        assert p.assessment.metrics["junction_count"] == len(edges)
        assert p.assessment.details["context"]["n_fragments"] == len(units)
        assert p.assessment.metrics["largest_pi_atoms"] >= 10
        assert provenance.verify_provenance(db, lib, pid)["ok"]
        assert provenance.replay_product(db, lib, pid).ok
        if edges[0].get("kind") == "fuse":
            saved = json.loads(db.get_product(p.parent_id).seed_json)
            assert len(saved["shared_sources"]) == 2


@pytest.mark.parametrize("edges", [
    [{"a": [0, 0], "b": [1, 0]}, {"a": [0, 0], "b": [1, 1]}],
    [{"a": [0, 0], "b": [1, 0], "order": 2}],
    [{"kind": "fuse", "a": [0, 0, 3], "b": [1, 0, 1]}],
    [{"kind": "reaction", "template": "aryl_halide_amine", "a": [0, 0], "b": [1, 0]}],
])
def test_invalid_graph_fails_without_products(lib, edges):
    cfg = assembly_config_from_dict({"layers": 0, "core": {"units": ["Ph", "Ph"], "edges": edges}})
    with Database(":memory:") as db:
        run = run_assembly(db, lib, cfg)
        assert not run.ok
        assert db.count_products() == 0
