#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Classify every carrier clinical context by what it may contribute.

Answers the question the row-counting version could not: not "how many rows
are dominant?" but "which pathways are real, who owns them, and what is
missing?" -- which is what decides whether a dollar may be booked.

BUCKETS

  A   actionable, owned by another production route      add no new value
  B1  guideline-indicated, unowned, no parameter         genuine HEOR work
  B2  conditional-on-context pathway                     report, do not book
  C   value booked today through the wrong route         a live defect
  D   not actionable                                     no value to add

B1 and B2 are separate because `CONDITIONAL_ON_CONTEXT` is real and is not
unconditional present value -- collapsing them would put Factor V Leiden
homozygosity and sickle cell trait's reproductive relevance in the same
column as Wilson disease, and would read as re-opening adjudications that are
deliberately closed.

Reads only tracked modules. Runs no genome.

    python3 tools/classify_carrier_pathways.py [--summary]
"""
from __future__ import annotations
# Restructure Phase 6: `tools.classify_carrier_pathways` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.classify_carrier_pathways"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "classify_carrier_pathways", _sys.modules[__name__])

import collections
import sys

sys.path.insert(0, __file__.rsplit("/tools/", 1)[0])

from core.clinical_state import (Actionability, GenotypeObservation,  # noqa
                                 ParameterFit, PathwayOwner)
from econ.pathways.pathway import EconEligibility  # noqa
from risk.carrier_clinical import CLINICAL_CONTEXTS, resolve  # noqa

# What production books today, measured by driving `analyze_health_economics`
# with synthetic all-rows carrier fixtures (see the module docstring in
# risk/carrier_clinical.py for the defects each represents).
BOOKED_TODAY = {
    "ctx:HFE-HH1": ("$1,560, and again as $1,560 from "
                    "INTERACTION_ECONOMICS = $3,120", "hom"),
    "ctx:PTPN22-autoimmune": ("$3,705 in het AND hom, identically", "both"),
    "ctx:CHEK2-I157T": ("$3,900 in het AND hom, identically", "both"),
}

TITLES = {
    "A": "A. ACTIONABLE, ALREADY OWNED ELSEWHERE  (add no new value)",
    "B1": "B1. GUIDELINE-INDICATED BUT UNMODELED  (genuine future HEOR work)",
    "B2": "B2. CONDITIONAL PATHWAY  (real, reported, not booked as value)",
    "C": "C. VALUE BOOKED TODAY THROUGH THE WRONG ROUTE  (live defect)",
    "D": "D. NOT ACTIONABLE  (no individual-health value to add)",
}


def bucket(f, booked: bool) -> str:
    act, owner, fit = f.assessment.actionability, f.owner, f.parameter_fit
    if booked:
        # Anything still booked is a defect unless it is both owned by the
        # carrier route and backed by a parameter that supports value.
        if owner is PathwayOwner.CARRIER and fit.supports_value_alone:
            return "A"
        return "C"
    if act is Actionability.ALREADY_ASCERTAINED:
        # Real and actionable, and this report is not the ascertaining test:
        # newborn screening already found it.
        return "D"
    if act is Actionability.GUIDELINE_INDICATED:
        if owner not in (PathwayOwner.NONE, PathwayOwner.CARRIER):
            return "A"
        return "B1"
    if act is Actionability.CONDITIONAL_ON_CONTEXT:
        if owner not in (PathwayOwner.NONE, PathwayOwner.CARRIER):
            return "A"
        return "B2"
    return "D"


def rows():
    for c in CLINICAL_CONTEXTS.values():
        for zl, obs in (("het", GenotypeObservation(allele_count=1, ploidy=2)),
                        ("hom", GenotypeObservation(allele_count=2, ploidy=2))):
            f = resolve(c, obs)
            e = EconEligibility(**{**f.eligibility_kwargs(),
                                   "evaluating_route": PathwayOwner.CARRIER})
            cur = BOOKED_TODAY.get(c.context_id)
            booked = bool(cur and cur[1] in (zl, "both"))
            yield (bucket(f, booked), f, zl, e,
                   cur[0] if booked else "$0")


def main(summary_only: bool = False) -> None:
    allrows = list(rows())
    for b in ("A", "B1", "B2", "C", "D"):
        sel = [r for r in allrows if r[0] == b]
        print(f"\n{'=' * 100}\n{TITLES[b]}   [{len(sel)} state-rows]\n{'=' * 100}")
        if summary_only or b == "D":
            agg = collections.Counter(
                (r[1].assessment.actionability.value, r[1].owner.value)
                for r in sel)
            for (a, o), n in sorted(agg.items(), key=lambda x: -x[1]):
                print(f"  {n:>3d}  actionability={a:32s} owner={o}")
            continue
        for _, f, zl, e, booked in sorted(sel, key=lambda r: (r[1].gene, r[2])):
            print(f"  {f.gene:9s} {zl:4s} {f.disease[:44]}")
            print(f"    state={f.clinical_state.value:28s} "
                  f"act={f.assessment.actionability.value:31s} "
                  f"owner={f.owner.value}")
            print(f"    fit={f.parameter_fit.value:26s} "
                  f"identity={f.identity_status:18s} econ={e.status.value}")
            print(f"    booked today: {booked}")
            if f.unmet_requirements:
                print(f"    missing: {'; '.join(f.unmet_requirements)[:88]}")

    print(f"\n{'=' * 100}\nSUMMARY\n{'=' * 100}")
    print("buckets:", dict(collections.Counter(r[0] for r in allrows)))
    print("clinical states:",
          dict(collections.Counter(r[1].clinical_state.value for r in allrows)))
    print("route owners:",
          dict(collections.Counter(r[1].owner.value for r in allrows)))
    print("identity:",
          dict(collections.Counter(r[1].identity_status for r in allrows)))
    print("econ status:",
          dict(collections.Counter(r[3].status.value for r in allrows)))
    elig = [r for r in allrows if r[3].eligible]
    print(f"\npathways passing every gate under the carrier route: {len(elig)}")
    for r in elig:
        print(f"   {r[1].context_id} ({r[2]})")


if __name__ == "__main__":
    main("--summary" in sys.argv)
