# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""What the clonal-hematopoiesis scan means, and, as carefully, what it cannot see. 2026-11-07.

INPUT. A `core.chip_reads.ChipScan`. OUTPUT. A plain dict for the report and the economics.

THE LIMIT COMES FIRST. A 30-35x alignment gives about 30 reads at a base, so a driver must sit in roughly one read in six before five reads support it (`min_detectable_vaf`). Most CHIP is a clone of a few
percent. So "no driver found" is only ever stated for clones ABOVE that fraction, and is never "no CHIP". A finding is a driver variant in blood DNA at the fraction shown: it is not confirmed, not a diagnosis
and not a statement about a blood cancer. No guideline recommends a specific action for CHIP (data/chip/chip_risk.json carries the published risk figures and the guideline statement, each with its source).
"""
from __future__ import annotations

import json
from functools import lru_cache

from core.paths import SCRIPT_DIR

DATA = SCRIPT_DIR / "data" / "chip"
FRAMING = ("Clonal hematopoiesis means a blood-forming cell carries a driver mutation and has grown into a clone. It becomes common with age and is linked to a higher risk of blood cancer and of "
           "coronary heart disease; no guideline yet recommends a specific action for it.")


@lru_cache(maxsize=1)
def _risk() -> dict | None:
    p = DATA / "chip_risk.json"
    return json.loads(p.read_text()) if p.is_file() else None


def interpret(scan) -> dict:
    """The report-ready reading of a ChipScan. `available` is False when the scan did not run, with its reason."""
    if scan is None or not scan.usable:
        return {"available": False, "reason": getattr(scan, "reason", "") or "the clonal-hematopoiesis scan did not run", "findings": []}
    limit = scan.min_detectable_vaf
    findings = [{"gene": f.gene, "change": f.hgvs_p or f.consequence, "consequence": f.consequence, "rule": f.rule, "vaf": f.vaf, "alt_reads": f.alt_reads, "depth": f.depth,
                 "population_af": f.population_af, "text": f"{f.gene} {f.hgvs_p or f.consequence} in {f.alt_reads} of {f.depth} reads ({f.vaf:.0%})"} for f in scan.findings]
    if findings:
        statement = "A driver variant of the kind that defines clonal hematopoiesis was found at the fraction shown."
    elif limit:
        statement = (f"No driver variant was found in the clones this depth can see: those above about {limit:.0%} of blood cells. A smaller clone cannot be ruled out, "
                     "and most clonal hematopoiesis is smaller.")
    else:
        statement = "No driver variant was found, but the depth could not be measured, so no limit on clone size can be stated."
    return {"available": True, "findings": findings, "statement": statement, "median_depth": scan.median_depth, "min_detectable_vaf": limit, "n_genes": scan.n_genes,
            "n_candidates": scan.n_candidates, "n_germline_like": scan.n_germline_like, "framing": FRAMING, "risk": _risk(), "provenance": dict(scan.provenance),
            "caveats": ["This is a driver variant in blood DNA, not a diagnosis, and it is not confirmed.",
                        "A 30-35x alignment sees only large clones; a clinical myeloid panel runs at several hundred x for this reason.",
                        "A variant at about half of the reads is a germline heterozygote and is not counted here."]}
