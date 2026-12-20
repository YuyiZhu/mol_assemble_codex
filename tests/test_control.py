"""End-to-end checks of JSON control, input isolation and verified exports."""
import csv
import json
from pathlib import Path

import pytest
from rdkit import Chem

from molassembly.control import ControlFileRunner
from molassembly.db import Database


def make_config(folder):
    source = folder / "demo input.csv"
    source.write_text("id,name,smiles\n1,苯,c1ccccc1\n2,吡啶,c1ccncc1\n", encoding="utf-8-sig")
    return {
        "input_csv": str(source),
        "frag_db": str(folder / "frags.db"),
        "prod_db": str(folder / "results.db"),
        "fragments": "input",
        "ingest": {"method": "ff", "workers": 1, "id_col": "id", "strict": True},
        "assembly": {
            "core": {"units": [1], "open_sites": [0, 3]},
            "symmetric": True, "layers": 1, "n_workers": 1, "dedupe_against_db": False,
            "roles": {"ring": [1, 2]},
            "layer_rules": {"both": [{"role": "ring", "bond_order": 1}]},
        },
        "output": {"csv": str(folder / "out.csv"), "sdf": str(folder / "out.sdf"),
                   "summary_json": str(folder / "report.json"), "merge_runs": True, "unique_structures": True},
    }


def runner(folder, cfg):
    file = folder / "control.json"
    file.write_text(json.dumps(cfg), encoding="utf-8")
    return ControlFileRunner(file)


@pytest.mark.parametrize("key,value", [
    ("assembly.symetric", True), ("assembly.symmetric", "false"), ("assembly.n_workers", -1),
    ("assembly.layers", -1), ("assembly.core.open_sites", [0, 0]),
    ("assembly.splice", {"bond_type": 2}), ("assembly.layer_rules", {"L": [{"role": "oops"}]}),
    ("ingest.smiles_col", "missing"), ("ingest.strict", "off"), ("output.merge_runs", "false"),
    ("assembly.max_products", True), ("assembly.fragment_ids", "1"),
])
def test_preflight_before_clean(tmp_path, key, value):
    cfg = make_config(tmp_path)
    cfg["clean"] = True
    target = Path(cfg["prod_db"])
    target.write_text("existing data")
    part = cfg
    *parent, last = key.split(".")
    for name in parent:
        part = part[name]
    part[last] = value
    engine = runner(tmp_path, cfg)
    with pytest.raises(ValueError):
        engine.validate()
    assert not engine.run().ok
    assert target.read_text() == "existing data"
    assert not Path(cfg["frag_db"]).exists()


def test_preflight_paths_and_strict_input(tmp_path):
    cfg = make_config(tmp_path)
    engine = runner(tmp_path, cfg)
    engine.validate()
    assert not Path(cfg["frag_db"]).exists() and not Path(cfg["prod_db"]).exists()
    cfg["output"]["csv"] = cfg["input_csv"]
    with pytest.raises(ValueError, match="同名"):
        runner(tmp_path, cfg).validate()
    cfg["output"].pop("csv")
    with Path(cfg["input_csv"]).open("a") as f:
        f.write("3,bad,bad_smiles\n")
    report = runner(tmp_path, cfg).run()
    assert not report.ok and report.ingest_summary["failed"] == 1
    assert not Path(cfg["prod_db"]).exists()


@pytest.mark.parametrize("symmetric", [False, True])
def test_repeat_id_preserves_run(tmp_path, symmetric):
    cfg = make_config(tmp_path)
    cfg["run_id"] = "fixed"
    cfg["assembly"]["symmetric"] = symmetric
    engine = runner(tmp_path, cfg)
    report = engine.run()
    assert report.ok and report.products, report.error
    with Database(cfg["prod_db"], create=False) as db:
        before = db.get_run("fixed")
    assert not engine.run().ok
    with Database(cfg["prod_db"], create=False) as db:
        assert before == db.get_run("fixed") and before["status"] == "completed"


def test_only_current_input_and_rejected_outputs(tmp_path):
    cfg = make_config(tmp_path)
    engine = runner(tmp_path, cfg)
    first = engine.run()
    assert first.ok and first.imported_fragments == ["1", "2"] and len(first.products) == 4
    Path(cfg["input_csv"]).write_text("id,smiles\n1,c1ccccc1\n")
    assert not engine.run().ok  # the old role still explicitly requests ID 2
    cfg["assembly"].update(roles={"ring": [1]}, store_rejected=True, assess={"reject_sascore": 0})
    rejected = runner(tmp_path, cfg).run()
    assert rejected.ok and not rejected.products and rejected.imported_fragments == ["1"]
    assert rejected.run_summaries[0]["stats"]["rejected"] == 1
    with open(cfg["output"]["csv"]) as f:
        assert not list(csv.DictReader(f))
    with Database(cfg["prod_db"], create=False) as db:
        assert db.count_products(status="reject") == 1
    cfg["assembly"].pop("assess")
    fresh = runner(tmp_path, cfg).run()
    assert fresh.ok and len(fresh.products) == 1


def test_manual_core_settings_are_not_inherited_from_arms(tmp_path):
    data = make_config(tmp_path)
    arm = data["assembly"]
    data["manual_core"] = arm.pop("core")
    data["final"] = {"dedupe_against_db": arm.pop("dedupe_against_db"),
                     "ez_xtb": {"enabled": True, "xtb_bin": "final-xtb"}}
    arm.update(splice={"sample_select": "energy"}, ff_filter={"enabled": True})
    job = runner(tmp_path, data)
    job.validate()
    cfg = job._make_config()
    assert cfg.core_splice.sample_select == "geometry" and cfg.splice.sample_select == "energy"
    assert not cfg.core_ff_filter.enabled and not cfg.core_xtb_filter.enabled
    assert cfg.ff_filter.enabled and not cfg.xtb_filter.enabled
    assert cfg.final_ez_xtb.xtb_bin == "final-xtb" and not cfg.final_ez_ff.enabled
    data["manual_core"].update(xtb_filter={"enabled": True, "xtb_bin": "core-xtb"})
    job = runner(tmp_path, data)
    job.validate()
    assert job._make_config().core_xtb_filter.xtb_bin == "core-xtb"


@pytest.mark.parametrize("bad", [
    {"workers": -1}, {"workers": True}, {"workers": None}, {"workers": "2"}, {"workers": 1.2},
    {"chunk_size": 0}, {"chunk_size": False}, {"chunk_size": None}, {"chunk_size": 1.5},
    {"ez_ff": {"enabled": True}, "ez_xtb": {"enabled": True}},
    {"core_max_dihedral_deg": -1}, {"arm_max_dihedral_deg": True},
    {"ez_ff": {"max_dihedral_deg": 30}}, {"splice": {}}, {"enumerate_ez": "true"},
])
def test_final_section_validation(tmp_path, bad):
    data = make_config(tmp_path)
    data["assembly"].pop("dedupe_against_db")
    data["final"] = bad
    with pytest.raises(ValueError):
        runner(tmp_path, data).validate()


def test_final_parallelism_is_independent(tmp_path):
    from molassembly.config import assembly_config_from_dict, config_to_dict
    from molassembly.finalization import FinalRunner
    data = make_config(tmp_path)
    data["assembly"].update(n_workers=3, chunk_size=7)
    cfg = runner(tmp_path, data)._make_config()
    assert (cfg.final_workers, cfg.final_chunk_size) == (1, 16)
    data["final"] = {"workers": 0, "chunk_size": 9,
                     "dedupe_against_db": data["assembly"].pop("dedupe_against_db")}
    job = runner(tmp_path, data)
    job.validate()
    cfg = assembly_config_from_dict(config_to_dict(job._make_config()))
    assert (cfg.n_workers, cfg.chunk_size) == (3, 7)
    assert (cfg.final_workers, cfg.final_chunk_size) == (0, 9)
    assert 1 <= FinalRunner(cfg, {}).workers <= 8


def test_mixed_control_layouts_are_rejected_before_writing(tmp_path):
    data = make_config(tmp_path)
    data["final"] = {"verify_3d_c2": True}
    with pytest.raises(ValueError, match="dedupe_against_db"):
        runner(tmp_path, data).validate()
    assert not Path(data["prod_db"]).exists()


def test_extra_arm_ids_do_not_expand_automatic_core_pool(tmp_path):
    data = make_config(tmp_path)
    data["fragments"] = ["1"]
    data["auto_core"] = {"types": ["single"], "all_sites": True, "max_per_type": "all"}
    data["assembly"].pop("core")
    data["assembly"]["fragment_ids"] = ["2"]
    report = runner(tmp_path, data).run()
    assert report.ok and report.products, report.error
    assert report.imported_fragments == ["1", "2"]
    assert len(report.auto_cores) == 3
    assert all(r["core"]["units"] == ["1"] for r in report.run_summaries)


def test_multiple_auto_runs_verify_before_merging(tmp_path):
    cfg = make_config(tmp_path)
    # Deliberately keep redundant paths to exercise export-time merging.
    cfg["auto_core"] = {"types": ["single"], "all_sites": True, "pick_mode": "sequential",
                        "dedupe_site_pairs": False, "max_per_type": 5}
    cfg["parallel_runs"] = 2
    cfg["assembly"].pop("core")
    cfg["assembly"]["fragment_ids"] = [1]
    report = runner(tmp_path, cfg).run()
    assert report.ok and len(set(report.run_ids)) == 5, report.error
    summary = json.loads(Path(cfg["output"]["summary_json"]).read_text())
    assert summary["verified_records"] > summary["products"] >= 2
    assert summary["products"] + summary["redundant_records"] == summary["verified_records"]
    assert len(summary["runs"]) == 5
    with open(cfg["output"]["csv"]) as f:
        rows = list(csv.DictReader(f))
    mols = list(Chem.SDMolSupplier(cfg["output"]["sdf"], removeHs=False))
    assert len(rows) == len(mols) == len(report.products) == len({r["inchi_key"] for r in rows})
    for row, mol in zip(rows, mols):
        assert row["arm_exchange"] == "True" and row["junction_orders"] == "1,1"
        assert mol.GetProp("inchi_key") == row["inchi_key"] == Chem.MolToInchiKey(Chem.RemoveHs(mol))
        assert row["product_id"] == mol.GetProp("product_id")
        for join in json.loads(row["junctions_json"]):
            assert mol.GetBondBetweenAtoms(*join["atoms"]).GetBondTypeAsDouble() == 1


def test_full_double_export_and_independent_audit(tmp_path):
    import subprocess
    import sys

    root = Path(__file__).resolve().parents[1]
    cfg = make_config(tmp_path)
    demo = json.loads((root / "controls/double_symmetric_l1.json").read_text())
    cfg["input_csv"] = str(root / demo["input_csv"])
    cfg["fragments"] = ["bridge", "cap"]
    cfg["auto_core"] = demo["auto_core"]
    cfg["assembly"] = {**demo["assembly"], "n_workers": 1, "fragment_ids": ["cap"]}
    cfg["final"] = demo["final"]
    engine = runner(tmp_path, cfg)
    report = engine.run()
    assert report.ok and len(report.products) == 1, report.error
    command = [sys.executable, str(root / "scripts/audit_double_l1.py"), str(engine.control_path)]
    result = subprocess.run(command, text=True, capture_output=True)
    assert result.returncode == 0, result.stdout
    output = json.loads(result.stdout)
    assert output["verified"] == 1 and output["by_core"] == {"bridge": 1}
    assert output["max_rmsd_A"] <= 0.5 and output["undefined_double_stereo"] == 0
    path = Path(cfg["output"]["csv"])
    path.write_text(path.read_text().replace('"2,2,2"', '"2,1,2"'))
    result = subprocess.run(command, text=True, capture_output=True)
    assert result.returncode and json.loads(result.stdout)["verified"] == 0
