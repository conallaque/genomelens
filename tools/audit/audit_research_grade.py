# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Flag, for every condition, which inputs are missing for a research-grade calculation. Reads what the registry
already holds (the supplied research and the input research); it researches nothing new.

Core inputs (from the pathway calculation contract): genotype birth yield, penetrance, assay sensitivity, usual-care
detection timing, changed-action probability, absolute outcome difference, utilities, costs."""
from __future__ import annotations
# Restructure Phase 6: `tools.audit_research_grade` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.audit_research_grade"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "audit_research_grade", _sys.modules[__name__])

import json
import pathlib

ROOT = pathlib.Path(__file__).resolve().parents[2]
REG = ROOT / "data" / "pediatric_registry" / "registry.json"
OUT = ROOT / "data" / "pediatric_registry" / "research_grade_audit.json"
CORE = {"genotype birth yield": "birth_prevalence_genotype", "penetrance": "penetrance_by_age", "assay sensitivity": "test_sensitivity_specificity",
        "usual-care detection timing": "usual_care_detection_age", "changed-action probability": "change_in_action",
        "absolute outcome difference": "absolute_outcome_difference", "utilities": "utilities", "costs": "downstream_costs"}


#: which gap-closure rows speak to which core input (matched on the replacement's parameter name)
KEYS = {"genotype birth yield": ("yield", "prevalence"), "penetrance": ("penetrance",), "assay sensitivity": ("assay",),
        "usual-care detection timing": ("years_earlier", "usual", "diagnosed_anyway", "start_age"),
        "changed-action probability": ("adherence", "change", "diagnosed_anyway", "uptake"),
        "absolute outcome difference": ("absolute", "therapy_rrr", "share_prevented", "crc_death", "dka_avoided", "untreated_to_treated", "start_age_late", "efficacy"),
        "utilities": ("utilit", "qaly_per_year", "qaly_loss", "qaly_gain"), "costs": ("cost",)}
RANK = {"published": 4, "derived": 3, "proxy_published": 2, "assumption": 1}


def from_gap_closure(calc: dict, core: str) -> str | None:
    best = None
    for r in (calc.get("gap_closure") or {}).get("replacements", []):
        name = str(r.get("parameter", "")).lower()
        if any(k in name for k in KEYS[core]) and RANK.get(r.get("tier"), 0) > RANK.get(best, 0):
            best = r.get("tier")
    return best


def status_of(entry: dict | None) -> str:
    if not entry:
        return "not researched"
    st = str(entry.get("status") or "")
    if st == "NOT_FOUND":
        return "missing (searched, not found)"
    if st.startswith("PROXY") or "PARTIAL" in st:
        return "partial (proxy or incomplete)"
    if "CONFLICT" in st:
        return "sourced, sources conflict"
    return "sourced"


def audit(doc: dict) -> list[dict]:
    rows = []
    for c in doc["conditions"]:
        calc = c["calculation"]
        research = (calc.get("input_research") or {}).get("inputs") or {}
        sc = c.get("analyst_scenario")
        per = {name: status_of(research.get(key)) for name, key in CORE.items()}
        for name in CORE:
            t = from_gap_closure(calc, name)
            if t in ("published", "derived", "proxy_published") and per[name] in ("not researched", "missing (searched, not found)", "partial (proxy or incomplete)"):
                per[name] = {"published": "sourced", "derived": "derived from printed numbers", "proxy_published": "proxy (analogous condition)"}[t]
        wired = calc.get("status") in ("modeled", "modelled_not_wired")
        basis = ("researched model" if research else "analyst scenario (all numbers assumed)" if sc else "no model")
        missing = [k for k, v in per.items() if v in ("not researched", "missing (searched, not found)")]
        partial = [k for k, v in per.items() if v.startswith("partial") or "conflict" in v]
        # a researched model still ASSUMES whatever its parameter list tags as an assumption
        assumed = [p["name"] for p in calc.get("parameters", []) if p.get("tier") == "assumption"] if research else []
        # PRACTICAL (HEOR) RULE: every core input is sourced, derived or a labeled proxy; what remains assumed is a tagged range in the
        # probabilistic analysis. STRICT RULE: practical, and no assumption-tier parameter at all.
        practical = bool(research) and not missing
        strict = practical and not assumed
        grade = ("research grade (strict)" if strict else "research grade (practical)" if practical else
                 "near: researched, gaps listed" if research and len(missing) <= 3 else "not research grade")
        rows.append({"rank": c["original_rank"], "condition": c["condition"], "basis": basis, "engine": calc.get("status"), "grade": grade,
                     "core_inputs": per, "missing": missing, "partial_or_conflicting": partial, "assumed_in_the_model": assumed})
    return rows


def main():
    doc = json.loads(REG.read_text(encoding="utf-8"))
    rows = audit(doc)
    tally = {}
    for r in rows:
        tally[(r["basis"], r["grade"])] = tally.get((r["basis"], r["grade"]), 0) + 1
    OUT.write_text(json.dumps({"audited": "2026-10-05", "criteria": list(CORE), "rows": rows,
                               "tally": {f"{a} | {b}": n for (a, b), n in tally.items()}}, indent=1, ensure_ascii=False), encoding="utf-8")
    for k, n in sorted(tally.items()):
        print(n, k)


if __name__ == "__main__":
    main()
