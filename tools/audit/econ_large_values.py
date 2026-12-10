# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""§19: a ranked QA table of the largest modeled economic values.

Not a ranking of which pathways are good. It drives a broad synthetic profile
through every producer and lists each visible canonical value by absolute
size, with the facts that decide whether the figure can mean what it says:
its estimand, its state, who it accrues to, and whether it can reach the
headline. The largest figures are where a misread estimand distorts most.

Synthetic inputs only.

    python3 -m tools.econ_large_values          # top 25
    python3 -m tools.econ_large_values --all
"""
from __future__ import annotations
# Restructure Phase 6: `tools.econ_large_values` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.econ_large_values"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "econ_large_values", _sys.modules[__name__])

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


def broad_profile() -> dict:
    """Every producer that accepts a module-shaped input, triggered once."""
    import econ.totals.health_economics as he
    pgx = {g: {"phenotype": ("Positive" if g.startswith("HLA")
                             else "Poor Metabolizer"), "confidence": "high"}
           for g in he.PGX_ECONOMICS}
    prs = {k: {"tier": "Elevated", "percentile": 95} for k in he.PRS_ECONOMICS}
    return dict(
        findings={"pgx_summary": pgx, "prs_summary": prs,
                  "apoe_genotype": "e4/e4"},
        hla_result={"carrier_alleles": list(he.HLA_ECONOMICS)},
        interactions_result={"findings": [{"title": t, "severity": "high"}
                                          for t in he.INTERACTION_ECONOMICS]},
        expanded_pgs_result={"panels": {k: {"result": {"tier": "High"}}
                                        for k in he.EXPANDED_PGS_ECONOMICS}},
        detox_result={"available": True, "findings": [
            {"gene": g, "result": "Slow / reduced / null"}
            for g in he.DETOX_ECONOMICS]},
        immunogenetics_result={"available": True, "findings": [
            {"gene": g, "impact": "protective", "confidence": "high"}
            for g in he.IMMUNOGENETICS_ECONOMICS]},
        mr_result={"findings": [{"status": "computed", "outcome": k,
                                 "exposure": "exposure",
                                 "outcome_relative_risk": 1.4, "n_used": 50}
                                for k in he.MR_OUTCOME_COSTS]},
        phewas_result={"headline": [{"category": k, "trait": k,
                                     "tier": "extreme", "percentile": 99}
                                    for k in he.PHEWAS_CATEGORY_ECONOMICS]},
        wellness_result={"predictions": [
            {"category": k, "trait": k, "result": "reduced"}
            for k in he.WELLNESS_ECONOMICS]},
    )


def ranked(limit: int | None = 25) -> list[dict]:
    import econ.totals.health_economics as he
    from econ.qualification.quantity_contract import contract_for
    from econ.qualification.qualified_surface import collect
    from econ.voi.value_of_information import analyze_value_of_information
    p = broad_profile()
    econ = he.analyze_health_economics(p.pop("findings"), None, **p)
    voi = analyze_value_of_information(economics_result=econ,
                                       person={"sex": "male", "age": 50},
                                       input_type="wgs", seed=1)
    d = collect(economics_result=econ, voi_result=voi).as_dict()
    rows = []
    # Per-finding figures, named by the finding they describe: many
    # producers pass no identity components, so their canonical ids are
    # empty and the ranked table could not otherwise say what they are.
    from econ.pathways.pathway import economic_refusal
    for f in econ.get("findings_with_economics") or []:
        for q, v in (("EXPECTED_COST_OFFSET", f.get("outcome_value")),
                     ("NPV_BENEFIT_MINUS_SPEND", f.get("npv_personal_horizon"))):
            if not isinstance(v, (int, float)) or economic_refusal(f):
                continue
            c = contract_for(q)
            rows.append({
                "value": float(v), "quantity": q,
                "benefit_id": (f.get("canonical_benefit_id")
                               or f.get("economic_pathway_id") or ""),
                "finding": str(f.get("finding") or "")[:60],
                "estimand": f"{c.denominator}; {c.conditioning}",
                "state": "UNRESOLVED", "bookable": bool(f.get("result_bookable")),
                "headline_eligible": False, "additive": False,
                "beneficiary": "individual",
                "basis": str(f.get("registry_basis") or ""),
                "reason": str(f.get("src") or "")[:110]})
    for r in d["results"]:
        if r["unit"] != "USD" or r["value"] is None:
            continue
        if r["quantity"] in ("EXPECTED_COST_OFFSET", "NPV_BENEFIT_MINUS_SPEND"):
            continue  # already listed above, by finding
        c = contract_for(r["quantity"])
        rows.append({
            "value": r["value"], "quantity": r["quantity"],
            "benefit_id": r["benefit_id"],
            "estimand": (f"{c.denominator}; {c.conditioning}" if c
                         else "no registered contract"),
            "state": r["economic_state"], "bookable": r["bookable"],
            "headline_eligible": r["headline_eligible"],
            "additive": r["additive"], "beneficiary": r["beneficiary"],
            "finding": "", "basis": "",
            "reason": (r["reasons"] or [""])[0][:110]})
    rows.sort(key=lambda x: -abs(x["value"]))
    return rows if limit is None else rows[:limit]


def main(argv=None) -> int:
    argv = sys.argv[1:] if argv is None else argv
    rows = ranked(None if "--all" in argv else 25)
    for x in rows:
        print(f"{x['value']:>12,.0f}  {x['state']:12s} "
              f"{'H' if x['headline_eligible'] else '-'}"
              f"{'B' if x['bookable'] else '-'}"
              f"{'A' if x['additive'] else '-'}  {x['quantity'][:12]:12s} "
              f"{(x['finding'] or x['benefit_id'])[:52]:52s} "
              f"{x['basis'][:10]:10s} | {x['reason'][:60]}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
