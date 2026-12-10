# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Validate data/pediatric_registry/registry.json (the engine reads it through `econ.parameters.pediatric_registry_values`)."""
from __future__ import annotations

import json
import pathlib
import sys

PATH = pathlib.Path(__file__).resolve().parents[1] / "data" / "pediatric_registry" / "registry.json"
CITATIONS = PATH.parent / "citations.json"
STATUSES = ("awaiting_calculation", "received", "modeled", "modelled_not_wired", "validated")
OUTPUTS = ("incremental_cost", "incremental_qaly", "incremental_life_years", "icer")
CONTRACT_ROUTES = ("conditional_candidate", "special_assay_hold", "evidence_only")
PATHWAY_FIELDS = ("eligible_result", "comparator", "incremental_branch", "outcome_states", "cost_ledger",
                  "evidence_anchor", "main_missing_parameter", "crossovers_text")
HEADER = ("perspective", "horizon", "discount_rate", "cost_year", "population", "comparator", "intervention")


def load(path: pathlib.Path = PATH) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def load_citations(path: pathlib.Path = CITATIONS) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def citation_problems(doc: dict, cites: dict) -> list[str]:
    """Audit trail: every published or derived parameter cites resolved sources; every
    assumption states its reason; every cited id resolves to a titled, linked record."""
    out: list[str] = []
    pub, web = cites.get("pubmed", {}), cites.get("web", {})
    for pid, c in pub.items():
        for k in ("title", "first_author", "year", "url"):
            if not c.get(k):
                out.append(f"citation PMID {pid}: {k} missing")
    for wid, w in web.items():
        for k in ("title", "url"):
            if not w.get(k):
                out.append(f"citation {wid}: {k} missing")
    if cites.get("unresolved_pmids"):
        out.append(f"unresolved PMIDs: {cites['unresolved_pmids']}")
    for c in doc["conditions"]:
        calc = c["calculation"]
        if calc.get("status") not in ("modeled", "modelled_not_wired"):
            continue
        params = calc.get("parameters")
        if not params:
            out.append(f"{c['id']}: modeled without a parameter list")
            continue
        for p in params:
            ids = p.get("sources", [])
            for i in ids:
                if i not in pub and i not in web:
                    out.append(f"{c['id']}: parameter {p['name']} cites {i}, which is not in citations.json")
            if p["tier"] in ("published", "derived") and not ids:
                out.append(f"{c['id']}: {p['tier']} parameter {p['name']} has no citation")
            if p["tier"] == "assumption" and not p.get("basis"):
                out.append(f"{c['id']}: assumption {p['name']} states no reason")
        for i in calc.get("context_sources", []):
            if i not in web and i not in pub:
                out.append(f"{c['id']}: context source {i} is not in citations.json")
    return out


def scenario_results(p: dict) -> dict:
    """The reference-case arithmetic of the analyst scenarios (per 100,000 births)."""
    window = max(0.0, min(p["usual_age"], p["event_age"]) - max(p["min_age"], p["report_age"]))
    if window <= 0:
        return {"window": window, "base": None}
    v = p["lam"] * p["qaly_per_event"] + p["cost_avoided"]
    fg = p["yield_per_100k"] * p["sensitivity"]
    fgh = fg * p["p_changed"]
    fixed = -100000 * p["assay_cost"] - fg * p["confirmation_cost"] - fgh * p["action_cost"] - p["harms_cost"]
    return {"window": window, "gross_per_event": v, "base": round(fgh * p["p_avoid"] * v + fixed, 2), "zero_effect": round(fixed, 2),
            "triple": round(fgh * min(1, 3 * p["p_avoid"]) * v + fixed, 2),
            "break_even_assay": round((fgh * p["p_avoid"] * v - fg * p["confirmation_cost"] - fgh * p["action_cost"] - p["harms_cost"]) / 100000, 4),
            # undefined when no child's action changes (p_changed 0: the result changes nothing, so no p_avoid breaks even)
            "required_p_avoid": (round((100000 * p["assay_cost"] + fg * p["confirmation_cost"] + fgh * p["action_cost"] + p["harms_cost"]) / (fgh * v), 4)
                                 if fgh * v else None)}


def problems(doc: dict) -> list[str]:
    out: list[str] = []
    conds = doc.get("conditions", [])
    if [c.get("original_rank") for c in conds] != list(range(1, len(conds) + 1)):
        out.append("original_rank is not 1..N in order")
    ids = [c.get("id") for c in conds]
    if len(set(ids)) != len(ids):
        out.append("duplicate id")
    paths = [c for c in conds if "pathway" in c]
    if paths and sorted(c["pathway"].get("top25_order") for c in paths) != list(range(1, len(paths) + 1)):
        out.append("pathway top25_order is not 1..N without gaps")
    for c in paths:
        pw = c["pathway"]
        for k in PATHWAY_FIELDS:
            if not pw.get(k):
                out.append(f"{c.get('id')}: pathway {k} missing")
        if not pw.get("source_urls"):
            out.append(f"{c.get('id')}: pathway has no source url")
    for c in conds:
        for a in c.get("anchors", []):
            if a.get("is_screening_value") is not False:
                out.append(f"{c.get('id')}: anchor {a.get('name')} must state is_screening_value false")
            if a.get("engine_use") not in ("context", "denominator", "effect"):
                out.append(f"{c.get('id')}: anchor {a.get('name')} has bad engine_use")
            if not a.get("source"):
                out.append(f"{c.get('id')}: anchor {a.get('name')} has no source")
    contracts = [c for c in conds if "engine_contract" in c]
    if contracts and sorted(c["engine_contract"]["ease_rank"] for c in contracts) != list(range(26, 26 + len(contracts))):
        out.append("engine_contract ease_rank is not a gap-free run")
    keys = [c["engine_contract"]["key"] for c in contracts]
    if len(set(keys)) != len(keys):
        out.append("duplicate engine_contract key")
    for c in contracts:
        ec, calc = c["engine_contract"], c["calculation"]
        if ec.get("economic_route") not in CONTRACT_ROUTES:
            out.append(f"{c.get('id')}: bad economic_route {ec.get('economic_route')!r}")
        if ec.get("economic_value") is not None and calc.get("status") not in ("modeled", "validated"):
            out.append(f"{c.get('id')}: economic_value set without a modeled or validated calculation")
        if ec.get("economic_route") != "conditional_candidate" and calc.get("status") in ("modeled", "validated"):
            out.append(f"{c.get('id')}: route {ec.get('economic_route')} may not carry a calculation until its gate is cleared")
        for k in ("assay_gate", "genotype_gate", "blocking_parameter", "source_url"):
            if not ec.get(k):
                out.append(f"{c.get('id')}: engine_contract {k} missing")
    for c in conds:
        sc = c.get("analyst_scenario")
        if not sc:
            continue
        if sc.get("hypothetical") is not True or sc.get("wired") is not False or sc.get("engine_ready") is not False:
            out.append(f"{c.get('id')}: an analyst scenario must be marked hypothetical, unwired and not engine-ready")
        calc = scenario_results(sc["parameters"])
        for k, v in calc.items():
            if sc["results"].get(k) != v and not (isinstance(v, float) and abs(sc["results"].get(k, 1e18) - v) < 0.01):
                out.append(f"{c.get('id')}: scenario result {k} {sc['results'].get(k)} != recomputed {v}")
    for m in doc.get("shared_modules", []):
        if not (m.get("module") and m.get("share_only") and m.get("keep_separate")):
            out.append(f"shared module incomplete: {m.get('module')}")
    for c in conds:
        cid, calc = c.get("id"), c.get("calculation", {})
        if calc.get("status") not in STATUSES:
            out.append(f"{cid}: bad calculation status {calc.get('status')!r}")
            continue
        if calc["status"] == "awaiting_calculation":
            continue
        if not calc.get("source"):
            out.append(f"{cid}: source missing")
        # a modeled slot lists its assumptions: exactly its assumption-tier parameters (an empty list once every one is sourced)
        if calc["status"] == "modeled" and ("assumptions" not in calc or (calc.get("parameters") is not None and
                {a["name"] for a in calc["assumptions"]} != {q["name"] for q in calc["parameters"] if q["tier"] == "assumption"})):
            out.append(f"{cid}: modeled needs its assumptions listed")
        if calc["status"] in ("validated", "modeled"):
            if not isinstance(calc.get("cost_year"), int):
                out.append(f"{cid}: validated needs an integer cost_year")
            if (calc.get("inheritance") or (c.get("pathway") or {}).get("inheritance")) not in ("AD", "AR"):
                out.append(f"{cid}: validated needs inheritance AD or AR (no other state reading exists)")
            for o in ("incremental_qaly", "incremental_cost"):
                if not isinstance(calc.get("outputs", {}).get(o), (int, float)):
                    out.append(f"{cid}: validated needs numeric {o}")
        for h in HEADER:
            if calc.get(h) in (None, ""):
                out.append(f"{cid}: {h} missing")
        for k, v in calc.get("inputs", {}).items():
            if v.get("value") is None and not v.get("note"):
                out.append(f"{cid}: input {k} empty without a note")
            if v.get("value") is not None and not v.get("source"):
                out.append(f"{cid}: input {k} has a value but no source")
        for o in (OUTPUTS if calc["status"] == "received" else ("incremental_cost", "incremental_qaly")):
            if not isinstance(calc.get("outputs", {}).get(o), (int, float)):
                out.append(f"{cid}: output {o} is not numeric")
    return out


if __name__ == "__main__":
    p = problems(load())
    print("\n".join(p) or "registry ok")
    sys.exit(1 if p else 0)
