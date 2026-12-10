# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Cards for the whole-gene deletions counted from read depth: CYP2A6 *4, UGT2B17, GSTM1 and GSTT1 (E-850, 2026-12-05).

Layer: L2 interpretation. `build(structural_scan)` takes `pipeline.read_scans.run_structural_scan`'s {gene: StructuralCall} (`core/structural_alleles.py`, owned by the structural-allele lane
and not edited here) and returns {"available": bool, "cards": [...]}, one card per locus the scan returned. Consumers: `risk.read_findings.build` (key "structural") and
`report.pages.read_scans`.

WHAT A CARD SAYS. The reading in the call's own words with its label ("Calculated from read depth") and confidence beside it; a locus that could not be counted says so and is never a normal
copy number; the call counts DELETED COPIES only, so the partner allele and any drug effect stay with the variant-based call and no metabolizer class is named here. Under the reading, the PUBLISHED
association for the deletion state this genome has, each with its citation and labeled Published, and only the association the study measured for that state (a study of two deleted copies says
nothing about one). No recommendation is written: CPIC has none for these loci, and these cards add none.

ECONOMICS. Where a decision exists the card says which and why it is not priced; where none exists it says "no decision changes, not priced". No dollar figure is formed for any of the three, and
nothing here enters a total.
"""
from __future__ import annotations

from typing import Any

from core import provenance_labels as pl

GENES = ("CYP2A6", "UGT2B17", "GSTM1", "GSTT1")

#: per locus: a title, the associations by number of deleted copies (a tuple of statements, each with its citation), and the economics statement
_CARDS: dict[str, dict[str, Any]] = {
    "CYP2A6": {
        "title": "CYP2A6 *4 whole-gene deletion (nicotine metabolism)",
        "associations": {
            1: ("People with reduced CYP2A6 activity smoke slightly fewer cigarettes a day than normal metabolizers (standardized mean difference 0.134, 95% CI 0.049 to 0.219; "
                "no significant difference in tobacco dependence). This is a pooled result for reduced-activity alleles, not for the deletion alone.", "Pan 2015, Drug Alcohol Depend, PMID 25683822"),
            2: ("People with reduced CYP2A6 activity smoke slightly fewer cigarettes a day than normal metabolizers (standardized mean difference 0.134, 95% CI 0.049 to 0.219; "
                "no significant difference in tobacco dependence). This is a pooled result for reduced-activity alleles, not for the deletion alone.", "Pan 2015, Drug Alcohol Depend, PMID 25683822"),
        },
        "treatment": ("For a person who smokes and is quitting, the nicotine metabolite ratio (a blood or saliva measure, not this copy count) predicted response: varenicline beat the nicotine patch in "
                      "normal metabolizers (odds ratio 2.17, 95% CI 1.38 to 3.42) but not in slow metabolizers (1.13, 0.74 to 1.71), who reported more side effects on varenicline.",
                      "Lerman 2015, Lancet Respir Med, PMID 25588294"),
        "economics": {"state": "conditional", "text": ("A decision exists only for a person who smokes and seeks treatment (which medicine to start). When smoking status is recorded as yes, a labeled "
                                                       "Estimated, conditional figure is shown below, in no total; when it is not recorded or is no, it reads not applicable. For everyone else no decision changes, not priced.")},
    },
    "UGT2B17": {
        "title": "UGT2B17 whole-gene deletion (testosterone and drug glucuronidation)",
        "associations": {
            2: ("Men with both copies deleted had no or negligible testosterone in the urine (the deletion/deletion genotype was 66.7% of 74 Korean and 9.3% of 122 Swedish men), which matters for how "
                "a urine testosterone test, such as an anti-doping screen, is read. Serum testosterone was higher in the Swedish men.", "Jakobsson 2006, J Clin Endocrinol Metab, PMID 16332934"),
        },
        "economics": {"state": "not_priced", "text": "No decision changes, not priced: the published association concerns how a urine test is interpreted, and no treatment or screening choice for the person follows from it."},
    },
    "GSTM1": {
        "title": "GSTM1 whole-gene deletion (the GSTM1 null genotype)",
        "associations": {
            2: ("The null genotype (both copies deleted, about half of people of European and Asian ancestry) is associated with a modest increase in the risk of bladder cancer: summary odds ratio "
                "1.44 (95% CI 1.23 to 1.68) over 17 studies, with no multiplicative interaction with smoking.", "Engel 2002, Am J Epidemiol, PMID 12117698"),
        },
        "economics": {"state": "not_priced", "text": "No decision changes, not priced: the association is modest, case-control, and no screening or treatment choice follows from it; avoiding tobacco smoke is advised to everyone."},
    },
    "GSTT1": {
        "title": "GSTT1 whole-gene deletion (the GSTT1 null genotype)",
        "associations": {
            2: ("The null genotype (both copies deleted) is associated with a modest increase in the risk of gastric cancer: summary odds ratio 1.24 (95% CI 1.14 to 1.36) over 42 case-control "
                "studies, in both European and Asian populations.", "Sun 2014, Tumour Biol, PMID 23975364"),
        },
        "economics": {"state": "not_priced", "text": "No decision changes, not priced: the association is modest and case-control, and no screening or treatment choice follows from it."},
    },
}


def _reading(call: dict[str, Any]) -> str:
    st = call.get("status")
    if st == "called":
        return str((call.get("meaning") or {}).get(call.get("deleted_copies")) if isinstance(call.get("meaning"), dict) else call.get("meaning") or "")
    if st == "gain_suspected":
        return "More than two copies of the counted window were suggested; this reading counts deletions and does not call a gain."
    if call.get("gene") == "GSTT1":
        return f"Not assessable on this alignment: {call.get('reason') or 'the copy number could not be counted'}. This is not a normal or a deleted result."
    return f"Not assessed: {call.get('reason') or 'the copy number could not be counted'}. This is not a normal copy number."


def _card(gene: str, call: dict[str, Any]) -> dict[str, Any]:
    spec = _CARDS.get(gene) or {"title": f"{gene} whole-gene deletion", "associations": {}, "economics": {"state": "not_priced", "text": "No decision changes, not priced."}}
    deleted = call.get("deleted_copies") if call.get("status") == "called" else None
    assoc = []
    if deleted is not None and deleted in spec["associations"]:
        text, cite = spec["associations"][deleted]
        assoc.append({"label": pl.PUBLISHED, "text": text, "citation": cite})
    if deleted is not None and deleted >= 1 and spec.get("treatment"):
        text, cite = spec["treatment"]
        assoc.append({"label": pl.PUBLISHED, "text": text, "citation": cite})
    note = ""
    if deleted == 0:
        note = "No deletion was seen, so no association is shown."
    elif deleted == 1 and gene != "CYP2A6":
        note = "One copy keeps the gene; the published association below is for two deleted copies and is not shown for one."
    scale = (call.get("basis") or {}).get("scale")
    return {"gene": gene, "title": spec["title"], "feature": call.get("feature"), "status": call.get("status"), "reading": _reading(call), "label": call.get("label"),
            "confidence": call.get("confidence"), "copies": call.get("copies"), "deleted_copies": call.get("deleted_copies"), "build": call.get("build"),
            "locus_scale": scale if scale not in (None, 1.0) else None, "associations": assoc, "note": note, "economics": spec["economics"],
            "limits": ("A count of deleted copies from read depth, not a measured genotype: it does not name the other copy's allele or any drug effect, which stay with the variant-based call. "
                       "No recommendation is written; none exists for this locus.")}


def build(structural_scan: Any) -> dict[str, Any]:
    """The cards for every locus in the scan; `available` is False when the scan did not run."""
    if not structural_scan:
        return {"available": False, "cards": []}
    cards = []
    for g, c in structural_scan.items():
        d = c.as_dict() if hasattr(c, "as_dict") else dict(c)
        cards.append(_card(g, d))
    return {"available": bool(cards), "cards": cards}


__all__ = ["GENES", "build"]
