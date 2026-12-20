"""Full-junction scoring, stereochemical provenance and run-level identity."""
import json
import sqlite3

import numpy as np
import pytest
from rdkit import Chem

from molassembly import assess, chem, provenance
from molassembly.assembly import run_assembly
from molassembly.config import AssemblyConfig, AssessConfig, CoreSpec
from molassembly.db import Database, SCHEMA_VERSION
from molassembly.fragments import FragmentLibrary
from molassembly.selection import extend_junctions


def example():
    lib = FragmentLibrary()
    for fid, smiles in (("e", "C=C"), ("b", "c1ccccc1"), ("n", "c1ccncc1")):
        lib.add_from_smiles(fid, smiles, fragment_id=fid)
    return lib


def config(**options):
    return AssemblyConfig(core=CoreSpec(units=["b"]), layers=1, n_workers=1,
                          fragment_ids=["b"], **options)


def test_history_handles_hydrogens_before_carbons(mol_from_smiles):
    m = mol_from_smiles("c1ccccc1")
    m = Chem.RenumberAtoms(m, list(reversed(range(m.GetNumAtoms()))))
    a, b = chem.find_coupling_sites(m)[:2]
    splice = chem.splice_molecules(m, a, m, b)
    assert splice.ok
    mapped = extend_junctions([[a.atom_idx, b.atom_idx]], splice)
    assert mapped[0] == [a.atom_idx - 1, b.atom_idx - 1]
    assert len(mapped) == 2
    assert all(splice.mol.GetBondBetweenAtoms(i, j) for i, j in mapped)


def test_bad_early_dihedral_is_not_hidden(mol_from_smiles):
    from rdkit.Chem import rdMolTransforms
    mol = mol_from_smiles("c1ccccc1-c2ccccc2-c3ccccc3")
    conf = mol.GetConformer()
    rdMolTransforms.SetDihedralDeg(conf, 4, 5, 6, 7, 87.)
    rdMolTransforms.SetDihedralDeg(conf, 10, 11, 12, 13, 25.)
    result = assess.assess_molecule(mol, junctions=[[5, 6], [11, 12]])
    assert result.metrics["junction_max_dihedral"] > 75 > result.metrics["junction_dihedral"]
    assert result.metrics["junction_twists"] == 1
    assert result.status != "pass" and "JUNCTION_TWIST" in result.flags
    assert [j["atoms"] for j in result.details["junctions"]] == [[5, 6], [11, 12]]


def test_rejected_record_does_not_block_future_run(tmp_path):
    path = tmp_path / "migration.db"
    with Database(path) as db:
        result = run_assembly(db, example(), config(assess=AssessConfig(reject_sascore=0), store_rejected=True))
        assert result.ok and result.stats["rejected"] == 1 and not result.final_product_ids
    # Recreate the v2 unique index, keeping the original stored review.
    with sqlite3.connect(path) as sql:
        sql.execute("DROP INDEX ux_products_final_inchi")
        sql.execute("CREATE UNIQUE INDEX ux_products_final_inchi ON products(inchi_key) WHERE kind='product'")
        sql.execute("PRAGMA user_version = 2")
    with Database(path) as db:
        assert db._c().execute("PRAGMA user_version").fetchone()[0] == SCHEMA_VERSION
        for dedupe, count in [(True, 1), (True, 0), (False, 1)]:
            result = run_assembly(db, example(), config(dedupe_against_db=dedupe))
            assert result.ok and len(result.final_product_ids) == count
        assert db.count_products(kind="product") == 3
        assert db.count_products(status="reject") == 1
        row = db._c().execute("SELECT n_records, n_runs, accepted_records, rejected_records FROM molecules").fetchone()
        assert tuple(row) == (3, 3, 2, 1)


def test_relax_selected_coordinates_and_failure():
    lib = example()
    with Database(":memory:") as db:
        cfg = config(assess=AssessConfig(relax=True, relax_max_iters=1000))
        result = run_assembly(db, lib, cfg)
        product = db.get_product(result.final_product_ids[0])
        assert product.assessment.relaxed_molblock == product.molblock
        assert product.assessment.details["relax"]["converged"]
        original = chem.load_molblock(db.list_conformers(product.product_id)[0]["molblock"])
        saved = chem.load_molblock(product.molblock)
        assert not np.allclose(original.GetConformer().GetPositions(), saved.GetConformer().GetPositions())
        junctions = [j["atoms"] for j in product.assessment.details["junctions"]]
        again = assess.assess_molecule(saved, junctions=junctions)
        assert again.metrics["junction_max_dihedral"] == product.assessment.metrics["junction_max_dihedral"]
        failed = assess.assess_molecule(original, AssessConfig(relax=True, relax_max_iters=1), junctions=junctions)
        assert failed.relaxed_molblock is None and "RELAX_FAILED" in failed.flags


@pytest.mark.parametrize("symmetric", [False, True])
def test_stilbene_identity_and_provenance(symmetric):
    lib = example()
    cfg = config(symmetric=symmetric)
    cfg.core.units = ["e"]
    with Database(":memory:") as db:
        result = run_assembly(db, lib, cfg)
        assert result.ok, result.error
        products = list(db.list_products(kind="product"))
        assert len(products) == 2 and len({p.inchi_key for p in products}) == 2
        for product in products:
            assert product.assessment.metrics["n_undefined_stereo"] == 0
            assert json.loads(product.seed_json)["double_stereo"]
            assert chem.mol_properties(chem.load_molblock(product.molblock))["inchi_key"] == product.inchi_key
            assert provenance.verify_provenance(db, lib, product.product_id)["ok"]
            assert provenance.replay_product(db, lib, product.product_id).ok
        cfg.enumerate_ez = False
        r = run_assembly(db, lib, cfg)
        assert r.ok and len(r.final_product_ids) == 1
        assert db.get_product(r.final_product_ids[0]).assessment.metrics["n_undefined_double_stereo"] == 1


def test_cap_after_assessment_and_conformer_selection():
    lib = example()
    cfg = config(max_products=1, assess=AssessConfig(allowed_elements=("C", "H")))
    cfg.fragment_ids = ["n", "b"]
    with Database(":memory:") as db:
        result = run_assembly(db, lib, cfg)
        assert result.ok and len(result.final_product_ids) == 1
        assert result.stats["rejected"] > 0
        assert db.get_product(result.final_product_ids[0]).formula == "C18H14"
    cfg.assess = AssessConfig()
    cfg.max_products = None
    with Database(":memory:") as db:
        result = run_assembly(db, lib, cfg)
        assert result.ok and result.stats["assessed_conformers"] > result.stats["assessed"]
        multiple = 0
        for pid in result.final_product_ids:
            records = db.list_conformers(pid)
            if not records:
                continue
            multiple += 1
            assert records[0]["status"] == db.get_product(pid).status
            assert records[0]["molblock"] == db.get_product(pid).molblock
            assert records[0]["route"]["parent_product_id"] == db.get_product(pid).parent_id
        assert multiple > 0


@pytest.mark.parametrize("symmetric", [False, True])
def test_arm_filter_does_not_refine_or_filter_final_isomers(symmetric):
    lib = example()
    cfg = config(symmetric=symmetric)
    cfg.core.units = ["e"]
    cfg.ff_filter.enabled = True
    cfg.ff_filter.max_iters = 1500
    cfg.ff_filter.max_dihedral_deg = 90
    with Database(":memory:") as db:
        result = run_assembly(db, lib, cfg)
        assert result.ok and len(result.final_product_ids) == 2
        assert not result.stats.get("stereo_refined")
        assert all("final_filters" not in db.get_product(pid).assessment.details
                   for pid in result.final_product_ids)


@pytest.mark.parametrize("symmetric", [False, True])
def test_stereo_filter_reoptimizes_and_rechecks(symmetric):
    lib = example()
    cfg = config(symmetric=symmetric)
    cfg.core.units = ["e"]
    cfg.ff_filter.enabled = True
    cfg.ff_filter.max_iters = 1500
    cfg.ff_filter.max_dihedral_deg = 90
    cfg.final_ez_ff.enabled = True
    cfg.final_ez_ff.max_iters = 1500
    cfg.final_arm_max_dihedral_deg = 90
    with Database(":memory:") as db:
        result = run_assembly(db, lib, cfg)
        assert result.ok, result.error
        assert result.stats["stereo_refined"] == len(result.final_product_ids) == 2
        for pid in result.final_product_ids:
            p = db.get_product(pid)
            assert len(p.assessment.details["final_filters"]) == 2
            assert provenance.verify_provenance(db, lib, pid)["ok"]


@pytest.mark.parametrize("symmetric", [False, True])
def test_splice_budget_limits_real_work(symmetric, monkeypatch):
    lib = example()
    cfg = config(symmetric=symmetric, max_splice_jobs=3)
    cfg.fragment_ids = ["b", "n"]
    original = chem.splice_molecules
    calls = []

    def count(*args, **kwargs):
        calls.append(1)
        return original(*args, **kwargs)

    monkeypatch.setattr(chem, "splice_molecules", count)
    with Database(":memory:") as db:
        result = run_assembly(db, lib, cfg)
        assert result.ok, result.error
        assert result.stats["truncated"] and result.stats["budget_exhausted"]
        assert result.stats["splice_jobs"] == len(calls) == (2 if symmetric else 3)


def test_next_order_constrains_growth_before_distance():
    from molassembly.templates import plan_fragment
    lib = example()
    frag = lib.add_from_smiles("bridge", "C1c2ccccc2Cc2ccccc21", fragment_id="bridge")
    cfg = config()
    plans = plan_fragment(frag, cfg, {"bond_order": 2}, False, {"bond_order": 2})
    assert plans
    assert all(p.attach.h_count == p.growth[0].h_count == 2 for p in plans)


@pytest.mark.parametrize("symmetric", [False, True])
def test_final_parallel_matches_serial_across_batches(symmetric):
    lib = example()
    cfg = config(symmetric=symmetric, verify_3d_c2=symmetric, c2_3d_tolerance=5.0,
                 assess=AssessConfig(relax=True, relax_max_iters=1200),
                 final_arm_max_dihedral_deg=90, dedupe_against_db=False, store_rejected=True)
    cfg.fragment_ids = ["b", "n"]
    cfg.core.units = ["e"]
    cfg.final_ez_ff.enabled = True
    cfg.final_ez_ff.max_iters = 1500

    def capture(workers, chunk):
        cfg.final_workers, cfg.final_chunk_size = workers, chunk
        with Database(":memory:") as db:
            result = run_assembly(db, lib, cfg)
            assert result.ok and result.final_product_ids, result.error
            stats = result.stats
            assert stats["final_workers"] == workers and stats["final_chunk_size"] == chunk
            assert stats["stereo_refined"] > 1
            products = list(db.iter_products(kind="product", run_id=result.run_id))
            assert all(provenance.verify_provenance(db, lib, p.product_id)["ok"] for p in products)
            records = [(p.smiles, p.status, p.molblock, p.seed_json, p.assessment.to_dict(),
                        db.list_conformers(p.product_id)) for p in products]
            skip = {"elapsed_sec", "timings", "throughput_ops_per_sec", "final_workers", "final_chunk_size"}
            return records, {k: v for k, v in stats.items() if k not in skip}

    assert capture(1, 16) == capture(2, 1)


def test_final_parallel_truncation_and_db_deduplication():
    cfg = config(final_workers=2, final_chunk_size=16, max_stereoisomers=1, max_products=1)
    cfg.core.units = ["e"]
    lib = example()
    with Database(":memory:") as db:
        first = run_assembly(db, lib, cfg)
        second = run_assembly(db, lib, cfg)
        assert first.ok and second.ok
        assert first.stats["truncated"] is first.stats["stereo_truncated"] is True
        assert len(first.final_product_ids) == 1
        assert not second.final_product_ids and second.stats["dedupe_db"] == 1


def test_relax_cannot_hide_inverted_stereo(monkeypatch, mol_from_smiles):
    from molassembly import stereo
    mol = mol_from_smiles("C/C=C/C")
    monkeypatch.setattr(stereo, "mismatched_bonds", lambda _: [[1, 2]])
    result = assess.assess_molecule(mol, AssessConfig(relax=True), junctions=[[1, 2]])
    assert result.relaxed_molblock is None
    assert "RELAX_FAILED" in result.flags
    assert "inverted" in result.details["relax"]["error"]


def test_molblock_keeps_unassigned_neighbors_of_an_assigned_alkene(mol_from_smiles):
    from molassembly import stereo
    original = mol_from_smiles("ClC=C/C=C/C=CCl")
    restored = chem.load_molblock(chem.mol_to_molblock(original))
    assert len(stereo.undefined_bonds(restored)) == len(stereo.undefined_bonds(original)) == 2
    assert chem.mol_properties(restored)["inchi_key"] == chem.mol_properties(original)["inchi_key"]
    keys = [{chem.mol_properties(v.mol)["inchi_key"] for v in stereo.variants(m, True, 16)}
            for m in (original, restored)]
    assert keys[0] == keys[1] and len(keys[0]) == 3
