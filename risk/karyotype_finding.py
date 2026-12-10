# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The finding for a sex-chromosome constitution that is not XX or XY (RC9, 2026-12-04).

Layer: risk. `core.sex_karyotype.classify` reads a karyotype from the X and Y depth. For 47,XXY, 47,XYY, 47,XXX, 45,X (and a ratio that may be a mosaic of those) this module writes the finding: what the depth shows, the
published burden where a published figure exists, and the next step, a blood karyotype, priced from the CMS Clinical Laboratory Fee Schedule (`econ.pathways.testing.test_substitution.confirmation_cost_for("karyotype")`: CPT 88230
plus 88262). The price is a cost of confirming, never a benefit, and it is in no total. A finding that is an estimate says so (provenance label ESTIMATED) and gives its basis.

WHAT IS CITED. Zhao et al., Genet Med 2022 (PMID 35687092), UK Biobank, 207,067 men: 23% of the men with 47,XXY and 0.7% of those with 47,XYY had a diagnosis; type 2 diabetes risk ratio about 3, venous thrombosis 6.4 to 7.4,
pulmonary embolism 3.3 to 3.7 and COPD about 4.5 in men with an extra sex chromosome. Bojesen et al., J Clin Endocrinol Metab 2004 (PMID 15292313): Klinefelter syndrome mortality hazard ratio 1.40, median survival 2.1 years
shorter. Tuke et al., Genet Med 2019 (PMID 30181606): 45,X/46,XX found by chance has low penetrance. No figure is given for 47,XXX or non-mosaic 45,X: none was verified for this program, so those findings state the
constitution and the confirmation only. The figures are population averages of men who were found by being sampled, not a prediction for one person.
"""
from __future__ import annotations

from core.provenance_labels import ESTIMATED

_RISK_XXY_XYY = ("In 207,067 UK Biobank men (Zhao 2022, PMID 35687092), men with an extra X or an extra Y chromosome had about three times the risk of type 2 diabetes, 6.4 to 7.4 times the risk of venous thrombosis, "
                 "3.3 to 3.7 times the risk of pulmonary embolism and about 4.5 times the risk of COPD, and only 23% of the men with 47,XXY (0.7% of those with 47,XYY) had been diagnosed.")
_MORTALITY_XXY = "Klinefelter syndrome carried a mortality hazard ratio of 1.40, with a median survival 2.1 years shorter (Bojesen 2004, PMID 15292313)."
_MOSAIC = "A fractional ratio may be a mosaic (a fraction of cells with the extra or missing chromosome); a mosaic 45,X/46,XX found by chance has low penetrance (Tuke 2019, PMID 30181606)."
_WORDS = {"XXY": "47,XXY (Klinefelter syndrome)", "XYY": "47,XYY", "XXX": "47,XXX", "X0": "45,X (Turner syndrome)", "XXYY": "48,XXYY", "XXXY": "48,XXXY"}


def build(call: dict | None, confirmation: dict | None = None) -> dict | None:
    """The finding for an aneuploid call (or a ratio between whole numbers that may be a mosaic); None for XX, XY and for no call."""
    if not call or not call.get("karyotype"):
        return None
    kar = str(call["karyotype"])
    if not (call.get("aneuploid") or call.get("mosaic_possible")):
        return None
    sentences = [f"The sex chromosomes read as {_WORDS.get(kar, kar)}. {call.get('basis', '')}".strip()]
    if kar in ("XXY", "XYY", "XXYY", "XXXY"):
        sentences.append(_RISK_XXY_XYY)
        if kar == "XXY":
            sentences.append(_MORTALITY_XXY)
    if call.get("mosaic_possible") or kar == "X0":
        sentences.append(_MOSAIC)
    if kar in ("XXX", "X0"):
        sentences.append("No published risk figure for this constitution was verified for this program, so none is applied here.")
    sentences.append("Only a blood karyotype confirms or rules this out; the genome's depth is a screen, not a diagnosis.")
    cost = (confirmation or {}).get("rate_usd")
    if cost is not None:
        sentences.append(f"The confirming karyotype is priced at ${cost:,.2f} (CPT {confirmation['cpt']}, CMS Clinical Laboratory Fee Schedule 2026); that is the cost of the next step, not a benefit, and it is in no total.")
    return {"karyotype": kar, "x_copies": call.get("x_copies"), "y_copies": call.get("y_copies"), "sex": call.get("sex"), "confidence": call.get("confidence"),
            "label": ESTIMATED, "mosaic_possible": bool(call.get("mosaic_possible")),
            "x_ratio": call.get("x_ratio"), "y_ratio": call.get("y_ratio"), "text": " ".join(sentences), "confirmation": confirmation, "call": call,
            "citations": ["PMID 35687092", "PMID 15292313"] + (["PMID 30181606"] if (call.get("mosaic_possible") or kar == "X0") else [])}
