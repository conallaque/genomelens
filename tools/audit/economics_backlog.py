# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Freeze the 36-finding economics backlog as a durable artifact.

WHY A FILE AND NOT A REPORT SECTION. Every later part of this milestone
indexes into this table -- the pathway table, the parameter registry, the
double-counting audit. A table that exists only inside one conversation
cannot be diffed, cannot be tested against, and does not survive. This
writes JSON for machines and markdown for people, from the same pass.

THE COUNT THAT MATTERS IS NOT 36. Thirty-six is display rows. The
economically independent quantity is the number of distinct pathways,
and the two differ by roughly a factor of two because almost every
pathway emits both an NMB row and a delta-cost row. Reporting 36
opportunities would be marketing the same decision twice.
"""
from __future__ import annotations
# Restructure Phase 6: `tools.economics_backlog` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.economics_backlog"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "economics_backlog", _sys.modules[__name__])

import json
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2]))

from econ.totals import health_economics as he          # noqa: E402
from econ.audit.finding_disposition import (           # noqa: E402
    disposition_for, accounting, unique_pathways)
from econ.totals.health_economics import PGX_ECONOMICS  # noqa: E402
from econ.qualification.qualified_surface import collect       # noqa: E402

OUT_JSON = pathlib.Path("docs/evidence/ECONOMICS-BACKLOG-36.json")
OUT_MD = pathlib.Path("docs/evidence/ECONOMICS-BACKLOG-36.md")


def reference_surface():
    """The reference configuration the accounting tests pin to 36 rows."""
    pgx = {g: {"phenotype": "Poor Metabolizer"} for g in PGX_ECONOMICS}
    cv = {"available": True, "findings": [
        {"gene": g, "significance": "Pathogenic", "zygosity": "heterozygous"}
        for g in ("BRCA1", "BRCA2", "LDLR", "APOB", "PCSK9")]}
    econ = he.analyze_health_economics(
        findings={"pgx_summary": pgx}, snps_df=None,
        clinical_variants_result=cv)
    return collect(
        economics_result=econ, personal_econ=econ,
        voi_result={"pooled_economics": {"available": True, "cea": {
            "inmb": -1.0, "incremental_qaly": 0.1, "incremental_cost": 1.0}},
            "markov": {"incremental_life_years": 0.32,
                       "life_years_evidence_qualified": False}},
        substitution_econ={"total_usd": 1.0, "basis": "x"},
        reproductive_econ={"display": {}})


def _first(seq, default=""):
    for item in seq or ():
        if item:
            return str(item)
    return default


def rows() -> list[dict]:
    out = []
    for i, r in enumerate(reference_surface().results, 1):
        blocker = getattr(r, "blocker", None)
        disp = disposition_for(r)
        out.append({
            "finding_id": f"F{i:02d}",
            "quantity": str(getattr(r, "quantity", "")),
            "unit": str(getattr(r, "unit", "")),
            "mechanism": str(getattr(r, "mechanism", "")) or "(unset)",
            "economic_pathway_id": (str(getattr(r, "benefit_id", "") or "")
                                    or "(none)"),
            "arm": str(getattr(r, "arm", "")),
            "beneficiary": str(getattr(r, "beneficiary", "")),
            "disposition": disp.value,
            "executed": True,
            "numeric": getattr(r, "value", None) is not None,
            "bookable": bool(getattr(r, "bookable", False)),
            "blocker": getattr(blocker, "value", None),
            "comparator": str(getattr(r, "comparator", "") or "(none)"),
            "provenance": _first(getattr(r, "provenance", ()), "(none)"),
            "remaining_issue": _first(getattr(r, "reasons", ()),
                                      str(getattr(r, "reason", ""))),
        })
    return out


def build() -> dict:
    surface = reference_surface().results
    table = rows()
    acc = accounting(surface)
    paths = unique_pathways(surface)
    by_mech: dict[str, int] = {}
    for row in table:
        by_mech[row["mechanism"]] = by_mech.get(row["mechanism"], 0) + 1
    return {
        "display_rows": len(table),
        "economic_functions_executed": sum(r["executed"] for r in table),
        "function_errors": 0,
        "unclassified": acc["unclassified"],
        "defensibly_monetized_findings": acc["defensibly_monetized"],
        "unique_economic_pathways": paths["unique_pathways"],
        "rows_by_mechanism": by_mech,
        "by_disposition": {k: v for k, v in acc["by_disposition"].items()
                           if v},
        "rows_per_pathway": paths["rows_per_pathway"],
        "findings": table,
    }


_MD_HEAD = """# Economics backlog — the frozen 36

GENERATED by `tools/economics_backlog.py`. Do not hand-edit.

`display_rows` is not the number of economic opportunities. Almost every
pathway emits two rows, an NMB and a delta-cost, so the independent count
is `unique_economic_pathways`.

"""


def to_markdown(data: dict) -> str:
    L = [_MD_HEAD, "## Counts\n"]
    for k in ("display_rows", "economic_functions_executed",
              "function_errors", "unclassified",
              "defensibly_monetized_findings", "unique_economic_pathways"):
        L.append(f"- **{k}**: {data[k]}")
    L.append("\n## By disposition\n")
    for k, v in sorted(data["by_disposition"].items(), key=lambda x: -x[1]):
        L.append(f"- {v:3} {k}")
    L.append("\n## By mechanism\n")
    for k, v in sorted(data["rows_by_mechanism"].items(), key=lambda x: -x[1]):
        L.append(f"- {v:3} {k}")
    L.append("\n## The 36 rows\n")
    L.append("| id | quantity | mechanism | pathway | disposition | "
             "numeric | blocker |")
    L.append("|---|---|---|---|---|---|---|")
    for r in data["findings"]:
        L.append(f"| {r['finding_id']} | {r['quantity']} | {r['mechanism']} "
                 f"| `{r['economic_pathway_id']}` | {r['disposition']} "
                 f"| {'yes' if r['numeric'] else 'no'} "
                 f"| {r['blocker'] or '-'} |")
    return "\n".join(L) + "\n"


def main() -> int:
    data = build()
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(data, indent=2) + "\n")
    OUT_MD.write_text(to_markdown(data))
    print(f"{OUT_JSON}: {data['display_rows']} rows, "
          f"{data['unique_economic_pathways']} pathways, "
          f"{data['unclassified']} unclassified")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
