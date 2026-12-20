#!/usr/bin/env python3
"""Independent audit for a merged, one-layer A=B=B=A control export.

Use the final SDF coordinates and fragment graphs, without calling the assembly
or symmetry engines. Print a machine-readable report to standard output.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import sqlite3
import sys
from collections import Counter
from contextlib import closing
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

MAX_MATCHES = 100_000


def require(test, message):
    if not test:
        raise ValueError(message)


def connectivity(mol):
    copy = Chem.Mol(mol)
    Chem.RemoveStereochemistry(copy)
    for a in copy.GetAtoms():
        a.SetAtomMapNum(0)
    return Chem.MolToSmiles(copy, canonical=True)


def split_units(mol, junctions):
    """Break the three new double bonds, restore implicit H and find the A-B-B-A path."""
    require(len(junctions) == 3, "需要 3 条连接记录")
    heavy_map = {a.GetIdx(): i for i, a in enumerate(a for a in mol.GetAtoms() if a.GetAtomicNum() > 1)}
    heavy = Chem.RemoveHs(mol)
    require(heavy.GetNumAtoms() == len(heavy_map), "仅支持可移除的普通氢")
    edit = Chem.RWMol(heavy)
    # New exocyclic bonds may change the aromaticity of a formerly saturated ring.
    # Restore formal orders before cutting so sanitization can perceive aromaticity afresh.
    Chem.Kekulize(edit, clearAromaticFlags=True)
    pairs = []
    for item in junctions:
        x, y = item["atoms"]
        bond = mol.GetBondBetweenAtoms(x, y)
        require(bond and bond.GetBondType() == Chem.BondType.DOUBLE and not bond.IsInRing(),
                f"{x}-{y} 并非非环双键")
        a, b = heavy_map[x], heavy_map[y]
        pairs.append((a, b))
        edit.RemoveBond(a, b)
        for j in (a, b):
            atom = edit.GetAtomWithIdx(j)
            require(atom.GetAtomicNum() == 6, "连接端点不是碳原子")
            atom.SetNoImplicit(False)
            atom.SetNumExplicitHs(0)
    cut = edit.GetMol()
    Chem.SanitizeMol(cut)
    indices = []
    parts = Chem.GetMolFrags(cut, asMols=True, fragsMolAtomMapping=indices)
    require(len(parts) == 4, "断开连接后应有 4 个片段")
    index = {a: i for i, group in enumerate(indices) for a in group}
    edges = [[index[a], index[b]] for a, b in pairs]
    cores = edges[0]
    require(len(set(cores)) == 2, "中心键不连接两个独立单元")
    outer = {a: b for a, b in edges[1:]}
    require(set(outer) == set(cores) and len(set(cores + list(outer.values()))) == 4,
            "两臂没有分别连接两半核心")
    order = [outer[cores[0]], *cores, outer[cores[1]]]
    groups = [set(indices[i]) for i in order]
    return heavy, groups, [connectivity(parts[i]) for i in order]


def half_turn(mol, groups):
    """Enumerate automorphisms independently and fit an axis to paired midpoints."""
    matches = mol.GetSubstructMatches(mol, uniquify=False, useChirality=True, maxMatches=MAX_MATCHES + 1)
    require(len(matches) <= MAX_MATCHES, "图自同构数量超过独立核验上限")
    xyz = np.array(mol.GetConformer().GetPositions())
    xyz -= xyz.mean(axis=0)
    best = math.inf
    n_swaps = 0
    for g in matches:
        if any(g[g[i]] != i for i in range(len(g))):
            continue
        if any({g[i] for i in group} != groups[3 - j] for j, group in enumerate(groups)):
            continue
        # For a 180-degree rotation, pair midpoints must lie on the axis
        # AND the displacement between paired atoms must be orthogonal to it.
        # Minimize the sum of squared errors in these independent conditions.
        n_swaps += 1
        mid = 0.5 * (xyz + xyz[list(g)])
        delta = 0.5 * (xyz - xyz[list(g)])
        axis = np.linalg.eigh(delta.T @ delta - mid.T @ mid)[1][:, 0]
        radial = mid - np.outer(mid @ axis, axis)
        axial = delta @ axis
        rmsd = 2.0 * math.sqrt(float(np.sum(radial**2) + np.sum(axial**2)) / len(xyz))
        best = min(best, rmsd)
    require(n_swaps > 0, "没有保持核心且交换两臂的二阶映射")
    return best, n_swaps


def audit_entry(row, mol, db, fragments, tolerance):
    pid = int(row["product_id"])
    require(mol is not None and mol.GetConformer().Is3D(), "SDF 缺失三维构象")
    require(len(Chem.GetMolFrags(mol)) == 1, "产物不连通")
    require(row["junction_orders"] == "2,2,2", "CSV 键级不符")
    for key in ("product_id", "run_id", "status", "inchi_key", "smiles", "junction_orders", "junctions_json"):
        require(mol.GetProp(key) == row[key], f"SDF 与 CSV 的 {key} 不同")
    result = db.execute(
        "SELECT run_id, inchi_key, status, molblock, assessment_json, depth_l, depth_r "
        "FROM products WHERE product_id=? AND kind='product'", (pid,)
    ).fetchone()
    require(result is not None and tuple(result[:3]) == (row["run_id"], row["inchi_key"], row["status"]),
            "数据库中的产物身份或状态不匹配")
    require(result[5:] == (1, 1) and row["status"] in ("pass", "warn"), "层数或状态异常")
    stored = Chem.MolFromMolBlock(result[3], removeHs=False)
    require(stored and np.allclose(stored.GetConformer().GetPositions(), mol.GetConformer().GetPositions(),
                                   rtol=0, atol=1e-5), "数据库与 SDF 的坐标不同")
    details = json.loads(result[4])["details"]
    junctions = json.loads(row["junctions_json"])
    require(junctions == details["junctions"], "装配记录与导出连接不一致")
    units = details["core_units"]
    arms = details["fragment_sequence"]
    require(len(units) == 2 and units[0] == units[1] and len(arms) == 1, "核心或臂序列异常")
    require(",".join(units) == row["core_units"] and arms[0] == row["arm_fragments"], "片段 ID 不一致")
    heavy, groups, graphs = split_units(mol, junctions)
    refs = [arms[0], *units, arms[0]]
    require(graphs == [fragments[k] for k in refs], "断键还原后的片段与来源不匹配")
    require(rdMolDescriptors.CalcMolFormula(heavy) == row["formula"], "分子式不一致")
    parsed = Chem.MolFromSmiles(row["smiles"])
    require(parsed and Chem.MolToInchiKey(parsed) == Chem.MolToInchiKey(heavy) == row["inchi_key"],
            "SMILES、SDF 与数据库重新计算的 InChIKey 不同")
    # A crossed SDF bond is not necessarily stereogenic. The independently
    # identity-checked SMILES has no crossed-bond annotation.
    undefined = sum(item.type == Chem.StereoType.Bond_Double and
                    item.specified != Chem.StereoSpecified.Specified for item in Chem.FindPotentialStereo(parsed))
    require(undefined == int(float(row["n_undefined_double_stereo"])), "未指定双键立体数不一致")
    rmsd, n_swaps = half_turn(heavy, groups)
    if tolerance is not None:
        require(rmsd <= tolerance + 1e-6, f"重原子 C2 RMSD 超过 {tolerance} Å")
        require(abs(rmsd - float(row["c2_rmsd_A"])) < 1e-5, "独立 C2 RMSD 与记录不一致")
    return {"product_id": pid, "core": units[0], "arm": arms[0], "status": row["status"],
            "undefined_double_stereo": undefined, "rmsd_A": round(rmsd, 7), "swaps": n_swaps}


def audit(control):
    cfg = json.loads(Path(control).read_text(encoding="utf-8"))
    output = cfg["output"]
    require(output.get("merge_runs") and output.get("unique_structures"), "需要合并、去重导出")
    assembly = cfg["assembly"]
    require(assembly.get("symmetric") and assembly["layers"] == 1, "仅适用一层对称组合")
    final = cfg.get("final", assembly)  # older control files stored these two options in assembly
    tolerance = final.get("c2_3d_tolerance", 0.5) if final.get("verify_3d_c2") else None
    with Path(output["csv"]).expanduser().open(encoding="utf-8-sig", newline="") as handle:
        rows = list(csv.DictReader(handle))
    require(rows and len(rows) == len({r["inchi_key"] for r in rows}), "CSV 为空或有重复结构")
    supplier = Chem.SDMolSupplier(str(Path(output["sdf"]).expanduser()), removeHs=False)
    require(len(supplier) == len(rows), "SDF 与 CSV 数量不一致")
    verified, errors = [], []
    target = Path(cfg.get("prod_db") or cfg["db"]).expanduser().resolve()
    with closing(sqlite3.connect(target.as_uri() + "?mode=ro", uri=True)) as db:
        require(db.execute("PRAGMA integrity_check").fetchone() == ("ok",), "数据库完整性检查失败")
        require(not db.execute("PRAGMA foreign_key_check").fetchone(), "数据库外键检查失败")
        fragments = {fid: connectivity(Chem.MolFromMolBlock(block))
                     for fid, block in db.execute("SELECT fragment_id, molblock FROM fragments")}
        for row, mol in zip(rows, supplier, strict=True):
            try:
                verified.append(audit_entry(row, mol, db, fragments, tolerance))
            except Exception as exc:
                errors.append({"product_id": row["product_id"], "error": str(exc)})
    return {"ok": not errors, "products": len(rows), "verified": len(verified), "errors": errors,
            "status": dict(Counter(v["status"] for v in verified)),
            "by_core": dict(Counter(v["core"] for v in verified)),
            "by_arm": dict(Counter(v["arm"] for v in verified)),
            "max_rmsd_A": max((v["rmsd_A"] for v in verified), default=None),
            "undefined_double_stereo": sum(v["undefined_double_stereo"] for v in verified),
            "records": verified}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="独立复查合并导出的一层全双键对称产物")
    parser.add_argument("control")
    try:
        report = audit(parser.parse_args().control)
    except Exception as error:
        report = {"ok": False, "error": str(error)}
    print(json.dumps(report, ensure_ascii=False, indent=2))
    sys.exit(0 if report["ok"] else 1)
