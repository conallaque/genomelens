# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A refused curated polygenic panel shows its typed sites and what they give; a computed one shows its audit values (hidden values HV-24 and HV-47; the project's ruling of 2026-11-29). SYNTHETIC genotypes only.

HV-24: with fewer than three typed variants the panel printed only its reason, though it held each typed site's copies and could compute a z-score and percentile from them; on a variants-only callset it held the
recorded sites. HV-47: the ancestry calibration's own regression cross-check, the European model's z and why each untyped locus is untyped were in the result and on no page.
"""
from __future__ import annotations

import re

import pandas as pd

from report.pages.polygenic import build_prs_html
from risk import prs

CAD = "Coronary Artery Disease"


def _text(html: str) -> str:
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", re.sub(r"<style.*?</style>", " ", html, flags=re.S)))


def _two_typed() -> pd.DataFrame:
    vs = prs.PRS_PANELS[CAD]["variants"][:2]
    rows = {v["rsid"]: v["effect_allele"] + ("G" if v["effect_allele"] != "G" else "A") for v in vs}
    return pd.DataFrame({"genotype": list(rows.values())}, index=pd.Index(list(rows), name="rsid"))


def test_a_panel_with_two_typed_variants_holds_their_partial_estimate_flagged_and_has_no_percentile_or_tier():
    r = prs._score_panel(_two_typed(), prs.PRS_PANELS[CAD])
    assert r["status"] == "insufficient_data" and "percentile" not in r and "tier" not in r and r["n_used"] == 2
    pe = r["partial_estimate"]
    assert 0 <= pe["percentile"] <= 100 and isinstance(pe["z"], float) and (pe["n_used"], pe["total"]) == (2, len(prs.PRS_PANELS[CAD]["variants"]))
    assert "Calculated from published data" in pe["flag"] and "tier" not in pe


def test_a_panel_with_no_typed_variant_stays_an_inability():
    r = prs._score_panel(pd.DataFrame({"genotype": []}, index=pd.Index([], name="rsid")), prs.PRS_PANELS[CAD])
    assert r["status"] == "insufficient_data" and r["partial_estimate"] is None and r["used"] == []


def _card(result: dict) -> str:
    panel = {"trait_short": "CAD", "description": "d", "reference": prs.PRS_PANELS[CAD]["reference"], "pmids": ["26343387"], "population_lifetime_risk": "x",
             "high_tier_implication": "y", "result": result}
    return build_prs_html({"panels": {CAD: panel}, "headline_findings": []})


def test_the_refused_card_prints_the_typed_sites_open_and_the_flagged_partial_percentile_with_the_panels_source():
    r = prs._score_panel(_two_typed(), prs.PRS_PANELS[CAD])
    html = _card(r)
    text = _text(html)
    assert "<details" not in html.split('class="prs-card prs-card-na"')[1], "the typed sites are open, not folded"
    for u in r["used"]:
        assert u["rsid"] in text
    assert "Calculated from published data" in text and "Percentile about" in text and "from the panel's own model over the 2 of" in text
    assert "CARDIoGRAMplusC4D Consortium 2015" in text and "(PMID 26343387)" in text and 'class="prs-tier' not in html


def test_a_variants_only_callset_prints_the_recorded_sites_and_says_why_there_is_no_percentile():
    r = {"status": "insufficient_data", "ascertainment_biased": True, "reason": "Technically unresolved: a variant-only callset.", "confidence": "none",
         "used": [{"rsid": "rs10455872", "gene": "LPA", "effect_allele": "G", "genotype": "AG", "dosage": 1, "log_or": 0.4, "af": 0.07}], "missing": []}
    text = _text(_card(r))
    assert "rs10455872" in text and "Only sites carrying an alternate allele are recorded" in text and "Percentile about" not in text


def test_a_computed_card_prints_the_calibration_cross_check_the_european_z_and_why_each_untyped_locus_is_untyped():
    result = {"status": "computed", "tier": "Average", "tier_class": "tier-average", "percentile": 55.0, "z_score": 0.1, "callability": 80.0, "confidence": "high", "n_used": 4, "n_expected": 6,
              "used": [], "missing": [{"rsid": "rs1", "reason": "not covered"}, {"rsid": "rs2", "reason": "cannot be oriented"}], "n_sequencing_gaps": 1, "percentile_eur_hwe": 61.0, "z_eur_hwe": 0.28,
              "calibration": {"applied": True, "neighbors": 100, "neighbor_groups": {"EUR": 100}, "regression_check": {"percentile": 58.0, "z": 0.2, "agrees_within_15_points": True}}}
    text = _text(_card(result))
    assert "Cross-check: a regression on ancestry components gives the 58th percentile (z +0.20); within 15 points of the rank above: yes" in text
    assert "European-model z +0.28" in text and "Of the 2 untyped loci: 1 not sequenced by this genome, 1 read but not scored" in text


# ── HV-25: the curated panel and the PGS Catalog score, compared on both cards ─

def test_the_comparison_rides_on_both_panels_and_both_cards_print_it():
    from report.pages.polygenic import build_expanded_pgs_html
    from risk.pgs_catalog import attach_reconciliation, reconcile_prs_pgs
    computed = {"status": "computed", "tier": "High", "tier_class": "tier-high", "percentile": 96.0, "z_score": 1.8, "callability": 90.0, "confidence": "high", "n_used": 9, "n_expected": 10,
                "used": [], "missing": []}
    prs_result = {"panels": {"Alzheimer's Disease (Late-onset)": {"trait_short": "LOAD", "description": "d", "reference": "IGAP 2019", "population_lifetime_risk": "x", "high_tier_implication": "y",
                                                                   "result": computed}}, "headline_findings": []}
    pgs_result = {"available": True, "headline_findings": [], "panels": {"alzheimers_disease": {"label": "Alzheimer's Disease", "pgs_id": "PGS000334", "population_lifetime_risk": "z",
                  "result": {"status": "computed", "tier": "Below Average", "tier_class": "tier-below", "percentile": 13.0, "z_score": -1.1, "confidence": "moderate", "coverage": {}}}}}
    rows = reconcile_prs_pgs(prs_result, pgs_result)
    assert attach_reconciliation(prs_result, pgs_result, rows) == 2
    for html in (build_prs_html(prs_result), build_expanded_pgs_html(pgs_result)):
        t = _text(html)
        assert "the curated panel (96th percentile, High) and the PGS Catalog score PGS000334 (13th, Below Average) disagree by 83 percentile points" in t
        assert "neither is validated for you" in t and "Calculated from published data" in t
