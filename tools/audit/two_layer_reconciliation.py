# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The 36 rows with BOTH taxonomies printed side by side.

WHY THIS ARTIFACT EXISTS. Two totals that differ are not a
contradiction when they count different things, but they look like one
if only totals are published. Thirteen refused dispositions against nine
refused qualifications read as an inconsistency until the rows are laid
out and it becomes obvious they answer different questions:

    disposition     what the engine DOES with the pathway
    qualification   how strongly the evidence SUPPORTS the result

A row at disposition REFUSED and qualification UNRESOLVED is coherent:
the engine has decided not to book it, and the evidence layer is
separately reporting which dimension is weakest. Neither is wrong.

The table is emitted per row and never collapsed into a single status,
because a collapse is what created the confusion in the first place.
"""
from __future__ import annotations
# Restructure Phase 6: `tools.two_layer_reconciliation` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.two_layer_reconciliation"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "two_layer_reconciliation", _sys.modules[__name__])

import json
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2]))

OUT_JSON = pathlib.Path("docs/evidence/TWO-LAYER-RECONCILIATION.json")
OUT_MD = pathlib.Path("docs/evidence/TWO-LAYER-RECONCILIATION.md")


#: Map a row's economic pathway id onto the gate-profile key.
def _profile_key(benefit_id: str) -> str:
    b = str(benefit_id or "")
    for prefix in ("benefit:pgx:", "benefit:monogenic:"):
        if b.startswith(prefix):
            return b[len(prefix):]
    return ""


def _rows():
    from econ.audit.attribution_decision import decide as attribute
    from econ.audit.finding_disposition import disposition_for
    from econ.research.multi_outcome import completeness_for
    from econ.research.pathway_decisions import decide
    from econ.audit.validation_profile import (PATHWAYS, profile_for,
                                         transportability_for)
    from tools.demo.disposition_fixture import reference_results
    _RESULTS = reference_results()

    out = []
    for i, r in enumerate(_RESULTS, 1):
        q = getattr(r, "qualification", None)
        d = decide(r)
        weakest = ""
        if q is not None:
            un = [x.dimension.value for x in q.dimensions
                  if not x.established]
            weakest = un[0] if un else ""
        out.append({
            "finding_id": f"F{i:02d}",
            "quantity": str(getattr(r, "quantity", "")),
            "economic_pathway_id": d.economic_pathway_id,
            "mechanism": str(getattr(r, "mechanism", "")) or "(unset)",
            "disposition": disposition_for(r).value,
            "qualification_status": (q.status.value if q else "unknown"),
            "qualification_binding_dimension": weakest or "(none)",
            "comparator_decision": d.comparator.value,
            "attribution_decision": d.attribution,
            "disposition_reason": str(getattr(r, "reason", ""))[:160],
            "qualification_reason": d.comparator_reason[:160],
            **_gates(d.economic_pathway_id,
                     disposition_for(r).value),
        })
    return out


#: A non-pharmacogenomic row's terminal status comes from its
#: DISPOSITION, which already answers the question. Defaulting them all
#: to an evidence gap said "more research would fix this" about rows
#: where economics is simply the wrong frame, or where the beneficiary
#: is a different person -- neither of which research closes.
_DISPOSITION_TO_TERMINAL = {
    "valued": "VALIDATED_NUMERIC",
    "conditional": "VALIDATED_CONDITIONAL",
    "scenario_model": "VALIDATED_SCENARIO",
    "reproductive_only": "VALIDATED_REPRODUCTIVE",
    "not_economically_applicable": "VALIDATED_NOT_APPLICABLE",
    "refused_or_error": "VALIDATED_REFUSAL",
    "evidence_gap": "EVIDENCE_GAP",
    "model_gap": "MODEL_GAP",
}


def _gates(benefit_id: str, disposition: str = "") -> dict:
    """The six gate verdicts for one row.

    A row whose pathway has no profile still gets DECISIONS -- the
    fields are never blank -- because a blank is indistinguishable from
    a gate nobody asked about.
    """
    from econ.audit.attribution_decision import decide as attribute
    from econ.research.multi_outcome import completeness_for
    from econ.audit.validation_profile import (PATHWAYS, profile_for,
                                         transportability_for)

    key = _profile_key(benefit_id)
    if key in PATHWAYS:
        p = profile_for(key, benefit_id)
        return {
            "effect": p.effect_status,
            "comparator_admissibility": p.comparator_status,
            "attribution": p.attribution_status,
            "transportability": p.transportability_status,
            "precision": p.precision_status,
            "model_completeness": p.model_completeness_status,
            "gates_passed": p.gates_passed,
            "terminal": p.terminal_status,
        }
    attr = attribute(benefit_id)
    return {
        "effect": "NOT_A_PGX_PATHWAY",
        "comparator_admissibility": "NOT_ASSESSED",
        "attribution": attr.state.value,
        "transportability": transportability_for(key).status.value,
        "precision": "UNCHARACTERIZED",
        "model_completeness": completeness_for(benefit_id).value,
        "gates_passed": 0,
        "terminal": ("VALIDATED_REFUSAL"
                     if attr.state.value == "REFUTED"
                     else _DISPOSITION_TO_TERMINAL.get(
                         disposition, "EVIDENCE_GAP")),
    }


def build() -> dict:
    from collections import Counter

    from econ.research.pathway_decisions import reconcile
    from tools.demo.disposition_fixture import reference_results
    _RESULTS = reference_results()

    rows = _rows()
    rec = reconcile(_RESULTS)
    return {
        "total": len(rows),
        "disposition_layer": rec["disposition_layer"],
        "qualification_layer": rec["qualification_layer"],
        "comparator_decisions": rec["comparator_decisions"],
        "attribution_decisions": rec["attribution_decisions"],
        "gates_passed_distribution": dict(Counter(
            r["gates_passed"] for r in rows)),
        "terminal_statuses": dict(Counter(r["terminal"] for r in rows)),
        "rows_passing_all_six": sum(r["gates_passed"] == 6 for r in rows),
        "binding_dimensions": dict(Counter(
            r["qualification_binding_dimension"] for r in rows)),
        "canonical_identities": sum(
            r["economic_pathway_id"] != "(none)" for r in rows),
        "legacy_identities": sum(
            r["qualification_status"] == "legacy_unqualified"
            for r in rows),
        "reporting_is_consistent": rec["reporting_is_consistent"],
        "rows": rows,
    }


def to_markdown(d: dict) -> str:
    L = ["# Two-layer reconciliation — all 36 rows", "",
         "The two layers answer different questions and are never",
         "collapsed. `disposition` is what the engine DOES with a",
         "pathway; `qualification` is how strongly the evidence SUPPORTS",
         "the result. A row may be refused in one and unresolved in the",
         "other without contradiction.", "",
         "## Totals, side by side", "",
         "| Disposition layer | n | | Qualification layer | n |",
         "|---|---|---|---|---|"]
    dl = sorted(d["disposition_layer"].items(), key=lambda x: -x[1])
    ql = sorted(d["qualification_layer"].items(), key=lambda x: -x[1])
    for i in range(max(len(dl), len(ql))):
        a = f"{dl[i][0]} | {dl[i][1]}" if i < len(dl) else " | "
        b = f"{ql[i][0]} | {ql[i][1]}" if i < len(ql) else " | "
        L.append(f"| {a} | | {b} |")
    L += ["", f"Both total {d['total']}. "
          f"Canonical identities {d['canonical_identities']}/{d['total']}, "
          f"legacy identities {d['legacy_identities']}.", "",
          "## Decisions", "",
          f"- comparator: {d['comparator_decisions']}",
          f"- attribution: {d['attribution_decisions']}",
          f"- binding dimension: {d['binding_dimensions']}", "",
          "## Rows", "",
          "| id | qty | pathway | disposition | qualification | binding "
          "| comparator | attribution | gates | terminal |",
          "|---|---|---|---|---|---|---|---|---|---|"]
    for r in d["rows"]:
        L.append(
            f"| {r['finding_id']} | {r['quantity']} "
            f"| `{r['economic_pathway_id']}` | {r['disposition']} "
            f"| {r['qualification_status']} "
            f"| {r['qualification_binding_dimension']} "
            f"| {r['comparator_decision']} | {r['attribution']} "
            f"| {r['gates_passed']}/6 | {r['terminal']} |")
    return "\n".join(L) + "\n"


def main() -> int:
    d = build()
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(d, indent=2) + "\n")
    OUT_MD.write_text(to_markdown(d))
    print(f"{d['total']} rows | identities {d['canonical_identities']} "
          f"| legacy {d['legacy_identities']} "
          f"| consistent {d['reporting_is_consistent']}")
    print("  disposition:", d["disposition_layer"])
    print("  qualification:", d["qualification_layer"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
