"""Plan growth on labelled 2D sites before submitting any 3D work."""
from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache

from rdkit import Chem

from . import chem
from .config import AssemblyConfig
from .models import SiteSpec


def labeled_pair_key(mol: Chem.Mol, attach: int, growth: int) -> str:
    """Canonical ordered attachment / continuation roles, without changing isotopes."""
    marked = Chem.Mol(mol)
    for atom in marked.GetAtoms():
        atom.SetAtomMapNum(0)
    marked.GetAtomWithIdx(attach).SetAtomMapNum(1)
    if growth != attach:
        marked.GetAtomWithIdx(growth).SetAtomMapNum(2)
    return Chem.MolToSmiles(marked, isomericSmiles=True, canonical=True)


@dataclass
class Template:
    attach: SiteSpec
    growth: tuple[SiteSpec, ...]
    n_available: int


def rule_at(cfg: AssemblyConfig, side: str, depth: int) -> dict:
    rules = cfg.layer_rules.get(side, cfg.layer_rules.get("both", []))
    return rules[depth - 1] if depth <= len(rules) else {}


@lru_cache(maxsize=256)
def _query(pattern):
    query = Chem.MolFromSmarts(pattern)
    if query is None or not query.GetNumAtoms():
        raise ValueError(f"无效的位点 SMARTS: {pattern}")
    tagged = [a.GetIdx() for a in query.GetAtoms() if a.GetAtomMapNum() == 1]
    if len(tagged) > 1:
        raise ValueError(f"SMARTS 只能有一个 :1 标记: {pattern}")
    return query, tagged[0] if tagged else 0


def match_sites(mol, pattern):
    query, anchor = _query(pattern)
    # One orientation can hide matching anchors on a symmetric substructure.
    hits = mol.GetSubstructMatches(query, uniquify=False, useChirality=True, maxMatches=100_001)
    if len(hits) > 100_000:
        raise ValueError("SMARTS 匹配数过多，请指定更精确的反应位点")
    return {hit[anchor] for hit in hits}


def validate_rules(cfg: AssemblyConfig, library=None):
    if not isinstance(cfg.layer_rules, dict) or not isinstance(cfg.roles, dict):
        raise ValueError("roles 和 layer_rules 应为 JSON 对象")
    for role, ids in cfg.roles.items():
        if not isinstance(ids, list) or not ids:
            raise ValueError(f"角色 {role} 需要非空 fragment_id 列表")
        if library is not None:
            for fid in ids:
                library.get(str(fid))
    for side, rules in cfg.layer_rules.items():
        if side not in ("L", "R", "both") or not isinstance(rules, list) or len(rules) > cfg.layers:
            raise ValueError(f"layer_rules.{side} 需要长度不超过 layers 的列表，支持 L、R、both")
        for depth, rule in enumerate(rules, 1):
            if not isinstance(rule, dict):
                raise ValueError(f"layer_rules.{side}[{depth - 1}] 必须是 JSON 对象")
            unknown = set(rule) - {"role", "fragment_ids", "parent_smarts", "attach_smarts",
                                   "growth_smarts", "bond_order", "conjugated"}
            if unknown:
                raise ValueError(f"不支持的分层规则 {sorted(unknown)}")
            if "role" in rule and (not isinstance(rule["role"], str) or rule["role"] not in cfg.roles):
                raise ValueError(f"未定义片段角色 {rule['role']}")
            if "fragment_ids" in rule:
                if not isinstance(rule["fragment_ids"], list) or not rule["fragment_ids"]:
                    raise ValueError("分层 fragment_ids 需要非空列表")
                if library is not None:
                    for fid in rule["fragment_ids"]:
                        library.get(str(fid))
            order = rule.get("bond_order", 0)
            if type(order) is not int or order not in (0, 1, 2):
                raise ValueError("分层 bond_order 必须是 0、1 或 2")
            if order and cfg.splice.bond_type not in (0, order):
                raise ValueError("分层 bond_order 与 splice.bond_type 冲突")
            if "conjugated" in rule and not isinstance(rule["conjugated"], bool):
                raise ValueError("conjugated 必须是布尔值")
            for name in ("parent_smarts", "attach_smarts", "growth_smarts"):
                if name in rule:
                    if not isinstance(rule[name], str):
                        raise ValueError(f"{name} 必须为 SMARTS 字符串")
                    _query(rule[name])
            if depth == cfg.layers and rule.get("growth_smarts"):
                raise ValueError("末端层没有后续延伸位点，不能设置 growth_smarts")
    if cfg.symmetric and any(rule_at(cfg, "L", d) != rule_at(cfg, "R", d)
                             for d in range(1, cfg.layers + 1)):
        raise ValueError("symmetric=true 要求左右臂 layer_rules 相同")


def _pi(atom):
    return atom.GetIsAromatic() or atom.GetHybridization() in (
        Chem.HybridizationType.SP, Chem.HybridizationType.SP2
    )


def _pi_connected(mol, start, end):
    """Structural pi-path heuristic. Does not predict electronic coupling."""
    seen = {start}
    stack = [start]
    while stack:
        node = stack.pop()
        if node == end:
            return True
        for neighbor in mol.GetAtomWithIdx(node).GetNeighbors():
            i = neighbor.GetIdx()
            if i not in seen and _pi(neighbor):
                seen.add(i)
                stack.append(i)
    return False


def parent_order(mol, index, rule, cfg):
    atom = mol.GetAtomWithIdx(index)
    order = chem.coupling_order(atom, cfg.splice.allow_unsaturated_2h_as_1h)
    if rule.get("bond_order", 0) not in (0, order) or cfg.splice.bond_type not in (0, order):
        return 0
    if rule.get("parent_smarts") and index not in match_sites(mol, rule["parent_smarts"]):
        return 0
    if rule.get("conjugated") and order == 1 and not _pi(atom):
        return 0
    return order


def plan_fragment(fragment, cfg, rule, terminal, next_rule=None):
    """Build distinct oriented pairs, including endpoints restricted by role/SMARTS."""
    fid = fragment.fragment_id
    if "role" in rule and fid not in map(str, cfg.roles[rule["role"]]):
        return []
    if "fragment_ids" in rule and fid not in map(str, rule["fragment_ids"]):
        return []
    mol = chem.load_molblock(fragment.molblock)
    ranks = chem._canonical_ranks(mol)
    sites = []
    for site in fragment.sites:
        atom = mol.GetAtomWithIdx(site.atom_idx)
        order = chem.coupling_order(atom, cfg.splice.allow_unsaturated_2h_as_1h)
        if order:
            sites.append(chem._make_site_spec(mol, site, ranks))
    minimum = (1 if cfg.allow_terminal_monotopic else 2) if terminal else max(2, cfg.min_inner_sites)
    if len(sites) < minimum:
        return []
    attach_allowed = match_sites(mol, rule["attach_smarts"]) if rule.get("attach_smarts") else None
    growth_allowed = match_sites(mol, rule["growth_smarts"]) if rule.get("growth_smarts") else None
    seen = set()
    templates = []
    for site in sites:
        idx = site.atom_idx
        if attach_allowed is not None and idx not in attach_allowed:
            continue
        if rule.get("bond_order", 0) not in (0, site.h_count):
            continue
        if rule.get("conjugated") and site.h_count == 1 and not _pi(mol.GetAtomWithIdx(idx)):
            continue
        if terminal:
            if site.symmetry_rank not in seen:
                templates.append(Template(site, (), len(sites)))
                seen.add(site.symmetry_rank)
            continue
        # Filter by the next layer's valence before choosing the farthest site.
        # A parent SMARTS can span the new junction, so match it only after splicing.
        next_order = (next_rule or {}).get("bond_order") or cfg.splice.bond_type
        growth_sites = [s for s in sites if (growth_allowed is None or s.atom_idx in growth_allowed)
                        and next_order in (0, s.h_count)]
        if rule.get("conjugated"):
            growth_sites = [s for s in growth_sites if _pi_connected(mol, idx, s.atom_idx)]
        options = chem.growth_site_options(mol, growth_sites, site, cfg.growth_site_strategy)
        unique = []
        for option in options:
            key = labeled_pair_key(mol, idx, option.atom_idx)
            if key not in seen:
                seen.add(key)
                unique.append(option)
        if unique:
            templates.append(Template(site, tuple(unique), len(sites)))
    return templates
