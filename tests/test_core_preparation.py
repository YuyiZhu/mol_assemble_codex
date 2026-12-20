"""The same selected E/Z geometry must reach every run and survive provenance replay."""
import json
import os
import pickle
import sys
from pathlib import Path

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import rdMolTransforms

from molassembly import chem, prep, provenance, stereo, templates
from molassembly.control import ControlFileRunner
from molassembly.core_preparation import check_optimization
from molassembly.db import Database
from molassembly.fragments import FragmentLibrary
from molassembly.symmetric import _halfturn_rmsd, find_auto_symmetric_cores


def config(tmp_path, ring="C1COCCO1"):
    path = tmp_path / "input.csv"
    path.write_text(f"id,smiles\nring,{ring}\ncap,O=C1NC(=O)CC(=O)N1\n")
    return {
        "input_csv": str(path), "prod_db": str(tmp_path / "products.db"), "fragments": "input",
        "ingest": {"method": "ff", "id_col": "id", "workers": 1, "strict": True},
        "auto_core": {
            "types": ["double"], "join_bond_type": 2, "open_bond_type": 2, "opposite_units": True,
            "all_sites": True, "max_per_type": "all", "enumerate_ez": True, "max_stereoisomers": 32,
            "preserve_assigned_stereo": True, "xtb_filter": {"enabled": True, "gfn": "2", "max_dihedral_deg": 90},
        },
        "assembly": {
            "symmetric": True, "layers": 1, "fragment_ids": ["cap"], "splice": {"bond_type": 2},
            "n_workers": 1,
        },
        "final": {"enumerate_ez": True, "dedupe_against_db": False},
    }


def run(tmp_path, cfg):
    path = tmp_path / "cfg.json"
    path.write_text(json.dumps(cfg))
    return ControlFileRunner(path).run()


@pytest.fixture
def xtb(monkeypatch):
    calls = []

    def optimize(mol, cfg):
        assert cfg.xtb_gfn == "2"
        calls.append(chem.mol_properties(mol)["smiles"])
        out = Chem.Mol(mol)
        conf = out.GetConformer()
        for i, xyz in enumerate(conf.GetPositions()):
            conf.SetAtomPosition(i, xyz + [10., 0., 0.])
        return out, -100.0 - len(calls), "test", ""

    monkeypatch.setattr(prep, "xtb_available", lambda _: True)
    monkeypatch.setattr(prep, "optimize_with_xtb", optimize)
    return calls


@pytest.mark.parametrize("symmetric, mode", [(True, "energy"), (False, "geometry")])
def test_both_isomers_optimized_once_before_multiple_sites(tmp_path, xtb, symmetric, mode):
    cfg = config(tmp_path)
    cfg["assembly"]["symmetric"] = symmetric
    cfg["auto_core"]["splice"] = {"sample_select": mode}
    cfg["parallel_runs"] = 2 if symmetric else 1
    report = run(tmp_path, cfg)
    assert report.ok, report.error
    assert len(xtb) == len(set(xtb)) == 2
    assert len(report.run_ids) == 6 and report.products
    assert report.core_preparation["structures"] == 1
    assert report.core_preparation["optimizations"] == {"xtb_opt": 2}
    assert {s["core"]["ez"][0]["label"] for s in report.run_summaries} == {"E", "Z"}
    with Database(cfg["prod_db"], create=False) as db:
        library = FragmentLibrary(db.list_fragments(limit=None))
        roots = list(db.list_products(kind="core"))
        assert len({c.inchi_key for c in roots}) == 2
        assert {json.loads(c.seed_json)["ez"][0]["label"] for c in roots} == {"E", "Z"}
        for c in roots:
            seed = json.loads(c.seed_json)
            assert seed["double_stereo"] and seed["optimization"]["xtb_version"] == "test"
            m = chem.load_molblock(c.molblock)
            assert m.GetConformer().GetPositions()[:, 0].mean() > 5
            assert not stereo.mismatched_bonds(m)
            assert provenance.replay_product(db, library, c.product_id).ok
        for product in report.products:
            assert provenance.replay_product(db, library, product.product_id).ok
            assert not json.loads(product.seed_json or "{}").get("double_stereo")


def test_site_pair_reduction_is_local_to_each_isomer(tmp_path, xtb):
    cfg = config(tmp_path, "C1COCO1")
    cfg["auto_core"]["prefer_c2"] = True
    cfg["final"].update(
        verify_3d_c2=True, assess={"relax": True, "relax_radius": 100, "relax_max_iters": 1200},
    )
    reduced = run(tmp_path, cfg)
    assert reduced.ok, reduced.error
    stats = reduced.core_preparation
    assert stats["dedupe_site_pairs"] is True and stats["raw_site_pairs"] == 8
    assert stats["equivalent_site_pairs_removed"] == 3
    assert stats["site_pairs"] == stats["selected"] == len(reduced.run_ids) == 5
    labels = [tuple(b["label"] for b in r["core"]["ez"]) for r in reduced.run_summaries]
    assert labels.count(("E",)) == labels.count(("Z",)) == 2
    assert labels.count(()) == 1
    assert len(xtb) == 4

    cfg["auto_core"]["dedupe_site_pairs"] = False
    exhaustive = run(tmp_path, cfg)
    assert exhaustive.ok, exhaustive.error
    assert exhaustive.core_preparation["equivalent_site_pairs_removed"] == 0
    assert len(exhaustive.run_ids) == 8
    assert len(reduced.products) == 6 and len(exhaustive.products) > 6
    assert {p.inchi_key for p in reduced.products} == {p.inchi_key for p in exhaustive.products}


def test_site_representative_prioritizes_core_c2_fit_without_cutoff(tmp_path):
    cfg = config(tmp_path, "C1CCCCC1")
    cfg["auto_core"].pop("xtb_filter")
    cfg["auto_core"]["prefer_c2"] = True
    cfg["final"].update(verify_3d_c2=False)
    report = run(tmp_path, cfg)
    assert report.ok, report.error
    assert report.core_preparation["raw_site_pairs"] == 9
    assert report.core_preparation["selected"] == 3
    with Database(cfg["prod_db"], create=False) as db:
        library = FragmentLibrary(db.list_fragments(limit=None))
        roots = list(db.list_products(kind="core"))
    raw = find_auto_symmetric_cores(
        library, types=("double",), join_bond_type=2, open_bond_type=2, opposite_units=True,
        all_sites=True, max_per_type=None, dedupe_site_pairs=False,
    )
    best = {}
    for spec in raw:
        seed = provenance.build_core(spec, library)
        a, b = (s.atom_idx for s in seed.open_sites)
        key = templates.labeled_pair_key(seed.mol, a, b)
        rmsd = _halfturn_rmsd(seed.mol, {a}, {b})
        best[key] = min(best.get(key, float("inf")), rmsd)
    assert len(roots) == len(best) == 3
    for root in roots:
        mol = chem.load_molblock(root.molblock)
        a, b = (site[0] for site in json.loads(root.seed_json)["open_sites"])
        key = templates.labeled_pair_key(mol, a, b)
        assert _halfturn_rmsd(mol, {a}, {b}) == pytest.approx(best.pop(key), abs=1e-4)


def test_arm_and_final_tuning_cannot_change_core_selection(tmp_path):
    cfg = config(tmp_path, "C1CCCCC1")
    cfg["auto_core"].pop("xtb_filter")
    cfg["auto_core"].update(splice={"target_bond_length": 1.36}, prefer_c2=False)
    first = run(tmp_path, cfg)
    assert first.ok and len(first.run_ids) == 3
    cfg["assembly"]["splice"].update(bond_type=1, target_bond_length=1.75, sample_select="energy")
    cfg["final"].update(verify_3d_c2=True, assess={"max_severe_clashes": 99, "include_h_contacts": True})
    second = run(tmp_path, cfg)
    assert second.ok, second.error
    assert not second.products  # first-layer bond order no longer matches the selected sites
    assert first.auto_cores == second.auto_cores
    assert first.core_preparation == second.core_preparation
    assert second.core_preparation["max_severe_clashes"] == 0
    assert second.core_preparation["include_h_contacts"] is False
    with Database(cfg["prod_db"], create=False) as db:
        for r1, r2 in zip(first.run_ids, second.run_ids):
            c1, = db.iter_products(run_id=r1, kind="core")
            c2, = db.iter_products(run_id=r2, kind="core")
            assert c1.molblock == c2.molblock
            assert json.loads(c2.seed_json)["splice"]["target_bond_length"] == 1.36


def test_later_substitution_unlocks_ez(tmp_path, xtb):
    cfg = config(tmp_path, "C1CCCC1")
    cfg["auto_core"]["all_sites"] = False
    report = run(tmp_path, cfg)
    assert report.ok and len(xtb) == 1 and len(report.products) == 2
    assert all(json.loads(p.seed_json)["double_stereo"] for p in report.products)
    with Database(cfg["prod_db"], create=False) as db:
        core, = db.list_products(kind="core")
        assert json.loads(core.seed_json)["double_stereo"] == []


@pytest.mark.parametrize("preserve, expected", [(True, 1), (False, 2)])
def test_explicit_alkene_and_replay(tmp_path, preserve, expected):
    cfg = config(tmp_path, "F/C=C/F")
    cfg["fragments"] = ["ring"]
    cfg["auto_core"] = {"types": ["single"], "max_per_type": "all", "preserve_assigned_stereo": preserve}
    cfg["assembly"] = {"layers": 0}
    cfg["final"] = {"enumerate_ez": False}
    report = run(tmp_path, cfg)
    assert report.ok and len(report.products) == expected, report.error
    assert "F/C=C/F" in {p.smiles for p in report.products}
    with Database(cfg["prod_db"], create=False) as db:
        library = FragmentLibrary(db.list_fragments(limit=None))
        assert all(provenance.replay_product(db, library, p.product_id).ok for p in report.products)


def test_core_cap_and_independent_switches(tmp_path, xtb):
    cfg = config(tmp_path)
    cfg["auto_core"].update(max_stereoisomers=1, all_sites=False)
    cfg["final"]["enumerate_ez"] = False
    report = run(tmp_path, cfg)
    assert report.ok and len(xtb) == 1 and len(report.products) == 1
    assert report.core_preparation["stereo_truncated"] and report.core_preparation["truncated_cores"]
    cfg["auto_core"]["enumerate_ez"] = False
    cfg["final"]["enumerate_ez"] = True
    report = run(tmp_path, cfg)
    assert report.ok and len(xtb) == 2 and len(report.products) == 2
    assert not report.core_preparation["stereo_truncated"]


@pytest.fixture
def concurrent_xtb(tmp_path, monkeypatch):
    if os.name == "nt":
        pytest.skip("Uses an executable Python script as xTB")
    # Neither xTB call can succeed until a distinct worker starts the other isomer.
    exe = tmp_path / "fake_xtb"
    exe.write_text(f"""#!{sys.executable}
import os, pathlib, shutil, sys, time
if '--version' in sys.argv:
    print('xtb version 6.7.1')
    sys.exit(0)
root = pathlib.Path(__file__).parent
assert os.environ['OMP_NUM_THREADS'] == '1'
(root / ('started-' + str(os.getppid()))).touch()
deadline = time.monotonic() + 10
while len(list(root.glob('started-*'))) < 2:
    if time.monotonic() > deadline:
        sys.exit('Missing concurrent worker')
    time.sleep(0.02)
shutil.copyfile('input.xyz', 'xtbopt.xyz')
print('GEOMETRY OPTIMIZATION CONVERGED')
""")
    exe.chmod(0o755)
    monkeypatch.setenv("OMP_NUM_THREADS", "3")
    return str(exe)


def test_one_core_runs_both_isomers_concurrently(tmp_path, concurrent_xtb):
    cfg = config(tmp_path)
    cfg["auto_core"]["workers"] = 2
    cfg["auto_core"]["xtb_filter"]["xtb_bin"] = concurrent_xtb
    report = run(tmp_path, cfg)
    assert report.ok, (report.error, report.skipped_runs)
    assert len(list(tmp_path.glob("started-*"))) == 2
    assert os.environ["OMP_NUM_THREADS"] == "3"
    stats = report.core_preparation
    assert stats["workers"] == 2 and stats["structures"] == 1
    assert stats["optimizations"] == {"xtb_opt": 2}
    assert stats["variants"] == stats["accepted"] == 2 and stats["selected"] == 6
    assert {s["core"]["ez"][0]["label"] for s in report.run_summaries} == {"E", "Z"}


def test_final_optimizes_two_isomers_of_one_product_concurrently(tmp_path, concurrent_xtb):
    cfg = config(tmp_path, "C1CCCC1")
    cfg["auto_core"].pop("xtb_filter")
    cfg["auto_core"]["all_sites"] = False
    cfg["final"].update(workers=2, chunk_size=16,
                        ez_xtb={"enabled": True, "xtb_bin": concurrent_xtb, "gfn": "ff"})
    report = run(tmp_path, cfg)
    assert report.ok, report.error
    assert len(list(tmp_path.glob("started-*"))) == 2
    assert os.environ["OMP_NUM_THREADS"] == "3"
    summary, = report.run_summaries
    stats = summary["stats"]
    assert report.core_preparation["workers"] == stats["n_workers"] == 1
    assert stats["final_workers"] == 2 and stats["final_chunk_size"] == 16
    assert stats["stereo_refined"] == stats["xtb_opt"] == len(report.products) == 2
    assert len({p.inchi_key for p in report.products}) == report.verification_ok == 2


@pytest.mark.parametrize("workers,mode", [(2, "best"), (0, "random")])
def test_parallel_core_selection_matches_serial(tmp_path, workers, mode):
    cfg = config(tmp_path, "C1COCO1")
    cfg["auto_core"].pop("xtb_filter")
    cfg["auto_core"].update(prefer_c2=True, pick_mode=mode, pick_seed=123, max_per_type=4)
    cfg["parallel_runs"] = 2
    serial = run(tmp_path, cfg)
    cfg["auto_core"]["workers"] = workers
    parallel = run(tmp_path, cfg)
    assert serial.ok and parallel.ok, (serial.error, parallel.error)
    assert serial.core_preparation["workers"] == 1
    expected = workers or min(8, os.cpu_count() or 1)
    assert parallel.core_preparation == dict(serial.core_preparation, workers=expected, requested_workers=workers)
    assert serial.skipped_runs == parallel.skipped_runs
    assert serial.auto_cores == parallel.auto_cores
    assert [r["core"] for r in serial.run_summaries] == [r["core"] for r in parallel.run_summaries]
    assert serial.products and [p.inchi_key for p in serial.products] == [p.inchi_key for p in parallel.products]
    with Database(cfg["prod_db"], create=False) as db:
        for first, second in zip(serial.run_ids, parallel.run_ids):
            a, = db.iter_products(run_id=first, kind="core")
            b, = db.iter_products(run_id=second, kind="core")
            assert (a.molblock, a.seed_json) == (b.molblock, b.seed_json)


def test_core_transport_preserves_coordinates_and_properties(mol_from_smiles):
    seed = provenance.CoreBuildResult(ok=True, mol=mol_from_smiles("F/C=C/F"))
    seed.mol.GetAtomWithIdx(0).SetProp("marker", "left")
    restored = pickle.loads(pickle.dumps(seed))
    np.testing.assert_array_equal(seed.mol.GetConformer().GetPositions(), restored.mol.GetConformer().GetPositions())
    assert restored.mol.GetAtomWithIdx(0).GetProp("marker") == "left"
    assert Chem.MolToSmiles(seed.mol) == Chem.MolToSmiles(restored.mol)


def test_core_rejections_stay_in_enumeration_order(tmp_path):
    cfg = config(tmp_path)
    cfg["auto_core"].pop("xtb_filter")
    cfg["auto_core"]["initial_clash_scale"] = 1.0
    serial = run(tmp_path, cfg)
    cfg["auto_core"]["workers"] = 2
    parallel = run(tmp_path, cfg)
    assert not serial.ok and not parallel.ok
    assert serial.skipped_runs == parallel.skipped_runs
    assert serial.core_preparation["rejected"] == parallel.core_preparation["rejected"] == 2


def test_clash_before_xtb(tmp_path, xtb):
    cfg = config(tmp_path)
    cfg["auto_core"]["initial_clash_scale"] = 1.0
    report = run(tmp_path, cfg)
    assert not report.ok and not xtb
    assert report.core_preparation["rejected"] == 2
    assert all("严重碰撞" in entry["error"] for entry in report.skipped_runs)


@pytest.mark.parametrize("failure", ["topology", "convergence", "inversion"])
def test_failed_variant_does_not_hide_other_isomer(tmp_path, xtb, monkeypatch, failure):
    cfg = config(tmp_path)
    good = prep.optimize_with_xtb

    def optimized(mol, options):
        trial = good(mol, options)
        if len(xtb) == 1:
            if failure == "convergence":
                return None, None, "", "未收敛"
            if failure == "topology":
                trial[0].GetConformer().SetAtomPosition(0, (40., 20., 30.))
            if failure == "inversion":
                b = next(b for b in trial[0].GetBonds() if b.GetBondType() == Chem.BondType.DOUBLE)
                x, y = b.GetStereoAtoms()
                args = trial[0].GetConformer(), x, b.GetBeginAtomIdx(), b.GetEndAtomIdx(), y
                rdMolTransforms.SetDihedralDeg(*args, 180 + rdMolTransforms.GetDihedralDeg(*args))
        return trial

    monkeypatch.setattr(prep, "optimize_with_xtb", optimized)
    report = run(tmp_path, cfg)
    assert report.ok and len(xtb) == 2 and len(report.run_ids) == 3
    assert report.core_preparation["rejected"] == 1
    assert {"topology": "断键", "convergence": "未收敛", "inversion": "翻转"}[failure] in report.skipped_runs[0]["error"]


def test_detect_new_bond_from_xyz_even_if_original_graph_is_unchanged(mol_from_smiles):
    original = mol_from_smiles("CCCC")
    mol = Chem.Mol(original)
    xyz = np.asarray(mol.GetConformer().GetPositions())
    mol.GetConformer().SetAtomPosition(3, xyz[0] + [0., 1.5, 0.])
    with pytest.raises(ValueError, match="新增键 .+0, 3"):
        check_optimization(original, mol)


def test_reenumeration_preserves_chiral_centers_and_checks_reflections(mol_from_smiles):
    original = mol_from_smiles("F/C=C/[C@H](Cl)C")
    reopened = stereo.clear_alkene_assignments(original)
    variants = list(stereo.variants(reopened, True, 32))
    assert len(variants) == 2
    for variant in variants:
        mol = variant.mol
        assert "@" in chem.mol_properties(mol)["smiles"]
        check_optimization(mol, mol)
        reflected = Chem.Mol(mol)
        for i, xyz in enumerate(reflected.GetConformer().GetPositions()):
            reflected.GetConformer().SetAtomPosition(i, xyz * [-1., 1., 1.])
        with pytest.raises(ValueError, match="手性中心"):
            check_optimization(mol, reflected)


def test_ranking_uses_optimized_geometry(tmp_path, xtb, monkeypatch):
    cfg = config(tmp_path)
    cfg["auto_core"]["max_per_type"] = 1
    from molassembly import symmetric
    before = symmetric._distance
    distances = []

    def record(mol, a, b):
        assert mol.GetConformer().GetPositions()[:, 0].mean() > 5
        distances.append(before(mol, a, b))
        return distances[-1]

    monkeypatch.setattr(symmetric, "_distance", record)
    report = run(tmp_path, cfg)
    assert report.ok and len(xtb) == 2 and len(distances) == 6
    assert len(report.run_ids) == 1 and report.core_preparation["site_pairs"] == 6
    with Database(cfg["prod_db"], create=False) as db:
        root, = db.list_products(kind="core")
        atoms = [s.atom_idx for s in root.open_sites]
        assert before(chem.load_molblock(root.molblock), *atoms) == pytest.approx(max(distances), abs=0.0002)


@pytest.mark.parametrize("field, value", [
    ("workers", -1), ("workers", True), ("workers", 1.5), ("workers", None), ("workers", "2"),
    ("dedupe_site_pairs", 1), ("prefer_c2", "no"), ("include_h_contacts", 0),
    ("max_severe_clashes", -1), ("max_severe_clashes", True), ("splice", {"bond_type": 2}),
    ("splice", {"torsion_samples": -2}), ("symmetric", True),
    ("max_stereoisomers", 0), ("max_stereoisomers", True), ("preserve_assigned_stereo", "true"),
    ("enumerate_ez", 1), ("initial_clash_scale", 0), ("initial_clash_scale", 1.5),
])
def test_invalid_options_preflight(tmp_path, field, value):
    cfg = config(tmp_path)
    cfg["auto_core"][field] = value
    report = run(tmp_path, cfg)
    assert not report.ok and field in report.error and not Path(cfg["prod_db"]).exists()
