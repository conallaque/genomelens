#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Old vs new carrier economics, per finding, with a reason for every delta.

The OLD column was measured before the clinical-state layer was wired, by
driving `analyze_health_economics` with synthetic all-rows carrier fixtures.
Those figures are recorded here as constants because the code that produced
them no longer exists -- keeping them is what makes the delta auditable
rather than asserted.

The NEW column is computed live, through the real production path, on
synthetic genotypes. No personal genome is read.

    python3 tools/reconcile_carrier_economics.py
"""
from __future__ import annotations
# Restructure Phase 6: `tools.reconcile_carrier_economics` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.reconcile_carrier_economics"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "reconcile_carrier_economics", _sys.modules[__name__])

import sys

sys.path.insert(0, __file__.rsplit("/tools/", 1)[0])

import pandas as pd  # noqa: E402

from econ.totals.health_economics import analyze_health_economics  # noqa: E402
from risk.carrier import CARRIER_VARIANTS, analyze_carriers  # noqa: E402

# (label, rsid, copies, old_active_value, delta_class)
CASES: list[tuple[str, str, int, int, str]] = [
    ("HFE C282Y homozygous",  "rs1800562",  2, 1_560, "parameter-fit exclusion"),
    ("HFE duplicate route",   "rs1800562",  2, 1_560, "duplicate removal"),
    ("PTPN22 R620W het",      "rs2476601",  1, 3_705, "false-positive removal"),
    ("PTPN22 R620W hom",      "rs2476601",  2, 3_705, "false-positive removal"),
    ("CHEK2 I157T het",       "rs17879961", 1, 3_900, "identity exclusion"),
    ("CHEK2 I157T hom",       "rs17879961", 2, 3_900, "identity exclusion"),
    ("Factor V Leiden het",   "rs6025",     1, 0,     "no change (kept retired)"),
    ("Prothrombin G20210A",   "rs1799963",  1, 0,     "no change (kept retired)"),
    ("APOB R3500Q het",       "rs5742904",  1, 0,     "owner deduplication"),
    ("BRCA1 founder",         "rs80357906", 1, 0,     "owner deduplication"),
    ("BRCA2 6174delT",        "rs80359550", 1, 0,     "owner deduplication"),
    ("MLH1 Lynch splice",     "rs63750449", 1, 0,     "identity exclusion"),
    ("HLA-B*57:01 tag",       "rs763035",   1, 0,     "owner deduplication"),
    ("G6PD A- deficiency",    "rs1050828",  2, 0,     "owner deduplication"),
    ("CFTR F508del carrier",  "rs113993960", 1, 0,    "newly routed, not newly valued"),
]


def _genotype(rsid: str, copies: int) -> str | None:
    row = next((r for r in CARRIER_VARIANTS if r["rsid"] == rsid), None)
    if row is None:
        return None
    alt = str(row["pathogenic_allele"])
    if len(alt) != 1:
        return None          # indel sentinel: not representable as bases
    other = "ACGT".replace(alt.upper(), "")[0]
    return alt * 2 if copies == 2 else alt + other


def _run(rsid: str, copies: int, *, with_interaction: bool = False):
    gt = _genotype(rsid, copies)
    if gt is None:
        return None, "not detectable as a single-base genotype"
    cr = analyze_carriers(pd.DataFrame({"genotype": [gt]}, index=[rsid]))
    kw = {}
    if with_interaction:
        kw["interactions_result"] = {"findings": [{
            "title": "HFE C282Y Homozygous — Classical Hemochromatosis Risk",
            "severity": "high"}]}
    r = analyze_health_economics({}, None, carrier_result=cr, **kw)
    recs = [f for f in r["findings_with_economics"]
            if f.get("category") in ("Carrier Screening", "Compound Interaction")]
    return recs, ""


def main() -> None:
    print(f"{'finding/state':26s} {'old':>8s} {'new':>8s}  {'status':36s} delta reason")
    print("-" * 118)
    tot_old = tot_new = 0
    removed = {"false-positive removal": 0, "duplicate removal": 0,
               "identity exclusion": 0, "owner deduplication": 0,
               "parameter-fit exclusion": 0}
    for label, rsid, copies, old, klass in CASES:
        dup = label.endswith("duplicate route")
        recs, note = _run(rsid, copies, with_interaction=dup)
        if recs is None:
            print(f"{label:26s} {old:>8,} {'--':>8s}  {'(indel: detection separate)':36s} {note}")
            continue
        if dup:
            # The duplicate's contribution is whatever the collapse withheld.
            withheld = sum(
                (d.get("withheld_outcome_value") or 0)
                for f in recs for d in (f.get("duplicate_routes_collapsed") or []))
            new, status = 0, f"collapsed (withheld ${withheld:,.0f})"
        else:
            new = sum(f.get("outcome_value") or 0 for f in recs)
            statuses = {f.get("econ_status", "?") for f in recs}
            status = ",".join(sorted(statuses))[:36]
        tot_old += old
        tot_new += new
        if old > new and klass in removed:
            removed[klass] += old - new
        print(f"{label:26s} {old:>8,} {new:>8,}  {status:36s} {klass}")

    print("-" * 118)
    print(f"{'TOTAL':26s} {tot_old:>8,} {tot_new:>8,}")
    print()
    print("A. old gross active carrier-associated value : $%s" % f"{tot_old:,}")
    print("B. false-positive value removed              : $%s"
          % f"{removed['false-positive removal']:,}")
    print("C. duplicate value removed                   : $%s"
          % f"{removed['duplicate removal']:,}")
    print("   identity exclusions                       : $%s"
          % f"{removed['identity exclusion']:,}")
    print("   parameter-fit exclusions                  : $%s"
          % f"{removed['parameter-fit exclusion']:,}")
    print("D. previously valid value preserved          : $%s" % f"{tot_new:,}")
    print("E. newly defensible value added              : $0  (no new pathways "
          "built in this phase, by instruction)")


if __name__ == "__main__":
    main()
