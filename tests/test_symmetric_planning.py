"""Independent graph, capacity, role and convergence checks for 3D assembly."""
import pytest
from rdkit import Chem

from molassembly import chem, provenance, templates
from molassembly.assembly import run_assembly
from molassembly.config import AssemblyConfig, AssessConfig, CoreSpec, SiteConfig, SpliceConfig
from molassembly.db import Database
from molassembly.fragments import FragmentLibrary
from molassembly.symmetric import (
    _arms_graph_symmetric, _halfturn_rmsd, find_auto_symmetric_cores,
)


def library():
    lib = FragmentLibrary(site_config=SiteConfig(elements=("C",), include_methyl=False))
    for fid, smiles in (("b", "c1ccccc1"), ("s", "c1ccsc1"), ("p", "c1ccncc1"),
                        ("o", "c1ccoc1"), ("t", "FC(F)F"), ("f", "C1c2ccccc2-c2ccccc21")):
        lib.add_from_smiles(fid, smiles, fragment_id=fid)
    return lib


def sym(**options):
    return AssemblyConfig(core=CoreSpec(units=["b"], open_sites=[0, 3]),
                          symmetric=True, n_workers=2, **options)


def test_benzene_ordered_pairs_and_splice_reuse():
    lib = library()
    with Database(":memory:") as db:
        r = run_assembly(db, lib, sym(layers=2, growth_site_strategy="all", fragment_ids=["b"]))
        assert r.ok and len(r.final_product_ids) == 3
        assert r.stats["splice_jobs"] == 8  # one inner attachment + three terminal pairs
        observed = set()
        for product in db.list_products(kind="product"):
            mol = chem.load_molblock(product.molblock)
            a, b, c, d = [j["atoms"] for j in product.assessment.details["junctions"]]
            spans = [len(Chem.GetShortestPath(mol, x, y)) - 1 for x, y in [(a[1], c[0]), (b[1], d[0])]]
            assert spans[0] == spans[1]
            observed.add(spans[0])
            assert any(g[a[0]] == b[0] and g[b[0]] == a[0]
                       for g in mol.GetSubstructMatches(mol, uniquify=False, useChirality=True))
            assert provenance.verify_provenance(db, lib, product.product_id)["ok"]
        assert observed == {1, 2, 3}


def test_symmetric_limit_counts_actual_jobs(monkeypatch):
    lib = library()
    original = chem.splice_molecules
    calls = []

    def measure(*args, **kwargs):
        calls.append(True)
        return original(*args, **kwargs)

    monkeypatch.setattr(chem, "splice_molecules", measure)
    with Database(":memory:") as db:
        r = run_assembly(db, lib, sym(layers=1, max_products=1, fragment_ids=["b", "p"]))
        assert r.ok and r.stats["final_products"] == 1
        assert r.stats["splice_jobs"] == len(calls) == 2


def test_caps_cover_multiple_families_and_ignore_stored_rejects():
    lib = library()
    with Database(":memory:") as db:
        cfg = sym(layers=2, fragment_ids=["b", "p", "s", "o"], max_states_per_layer=4, max_products=9)
        r = run_assembly(db, lib, cfg)
        assert r.ok and len(r.final_product_ids) == 9
        rows = [db.get_product(p) for p in r.final_product_ids]
        assert {p.assessment.details["fragment_sequence"][0] for p in rows} == set(cfg.fragment_ids)
        assert r.stats["states_by_depth"] == {1: 4, 2: 9}
        cfg.dedupe_against_db = False
        cfg.store_rejected = True
        cfg.assess = AssessConfig(reject_sascore=0)
        cfg.layers = 1
        r = run_assembly(db, lib, cfg)
        assert r.ok and not r.final_product_ids
        assert r.stats["rejected"] == r.stats["inserted"]["product"] > 0
        assert r.stats["final_products"] == 0


def test_roles_and_monotopic_restrictions_apply_to_both_engines():
    lib = library()
    for mode in [True, False]:
        cfg = sym(layers=2, fragment_ids=["b", "p", "s", "o", "t"], assess_intermediates=True,
                  roles={"bridge": ["b"], "cap": ["s", "t"]},
                  layer_rules={"both": [{"role": "bridge", "conjugated": True},
                                        {"role": "cap", "parent_smarts": "[cH:1]", "bond_order": 1}]},
                  allow_terminal_monotopic=False)
        cfg.symmetric = mode
        with Database(":memory:") as db:
            result = run_assembly(db, lib, cfg)
            assert result.ok and result.final_product_ids
            for pid in result.final_product_ids:
                p = db.get_product(pid)
                assert {s.fragment_id for s in p.atom_sources} == {"b", "s"}
                assert p.assessment.metrics["junction_count"] == 4
                assert all(v.assessment for v in db.get_ancestors(pid))
    cfg = sym(layers=1, layer_rules={"L": [{"fragment_ids": ["p"]}]})
    with Database(":memory:") as db:
        assert not run_assembly(db, lib, cfg).ok


def test_equivalent_site_pairs_keep_ortho_meta_para_before_limiting():
    lib = FragmentLibrary()
    lib.add_from_smiles("benzene", "c1ccccc1", fragment_id="b")
    frag = lib.get("b")
    mol = chem.load_molblock(frag.molblock)
    opts = dict(types=("single",), all_sites=True, pick_mode="sequential")
    raw = find_auto_symmetric_cores(lib, **opts, max_per_type=None, dedupe_site_pairs=False)
    reps = find_auto_symmetric_cores(lib, **opts, max_per_type=None)
    assert len(raw) == 15 and len(reps) == 3

    def span(core):
        a, b = (frag.sites[i].atom_idx for i in core.open_sites)
        return len(Chem.GetShortestPath(mol, a, b)) - 1

    assert {span(core) for core in reps} == {1, 2, 3}
    assert find_auto_symmetric_cores(lib, **opts, max_per_type=2) == reps[:2]
    assert reps == find_auto_symmetric_cores(lib, **opts, max_per_type=None, dedupe_cores=False)


def test_auto_core_examines_all_distinct_joins():
    lib = FragmentLibrary()
    lib.add_from_smiles("pyridine", "c1ccncc1", fragment_id="p")
    opts = {"types": ("double",), "max_per_type": 1}
    default, = find_auto_symmetric_cores(lib, **opts)
    exhaustive, = find_auto_symmetric_cores(lib, all_sites=True, **opts)
    assert (default.joins, default.open_sites) == (exhaustive.joins, exhaustive.open_sites)
    cores = find_auto_symmetric_cores(lib, types=("double",), max_per_type=None)
    assert len(cores) > 1


def test_core_and_arm_orders_are_separate():
    lib = library()
    single = find_auto_symmetric_cores(lib, types=("double",), join_bond_type=2, opposite_units=True)
    assert len(single) == 1 and single[0].units == ["f", "f"]
    assert not find_auto_symmetric_cores(lib, types=("double",), join_bond_type=2, open_bond_type=2)
    lib.add_from_smiles("cyclohexane", "C1CCCCC1", fragment_id="cy")
    core, = find_auto_symmetric_cores(lib, types=("double",), join_bond_type=2, open_bond_type=2,
                                      opposite_units=True)
    assert core.units == ["cy", "cy"]
    cfg = AssemblyConfig(core=core, symmetric=True, layers=1, n_workers=1,
                         fragment_ids=["cy"], splice=SpliceConfig(bond_type=2))
    with Database(":memory:") as db:
        result = run_assembly(db, lib, cfg)
        assert result.ok and result.final_product_ids
        p = db.get_product(result.final_product_ids[0])
        assert [j["bond_type"] for j in p.assessment.details["junctions"]] == [2, 2, 2]
        assert all(v.bond_type == 2 for v in db.get_ancestors(p.product_id))


def test_symmetry_preserves_isotope_and_uses_constrained_half_turn(mol_from_smiles):
    mol = mol_from_smiles("CC")
    left = {0} | {n.GetIdx() for n in mol.GetAtomWithIdx(0).GetNeighbors() if n.GetAtomicNum() == 1}
    right = set(range(mol.GetNumAtoms())) - left
    assert _halfturn_rmsd(mol, left, right) < 1e-6
    mol.GetAtomWithIdx(1).SetIsotope(13)
    assert not _arms_graph_symmetric(mol, left, right)
    assert _halfturn_rmsd(mol, left, right) == float("inf")


def test_validating_role_queries():
    cfg = sym(layer_rules={"both": [{"attach_smarts": "[cH:1]"}]})
    templates.validate_rules(cfg, library())
    cfg.layer_rules = {"both": [{"role": "misspelled"}]}
    with pytest.raises(ValueError, match="未定义"):
        templates.validate_rules(cfg, library())
