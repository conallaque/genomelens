# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""What the polygenic section says about the basis of each percentile (`report/pages/polygenic.py`, X1): the ancestry calibration's rank among the nearest reference people, or the reason there is none. SYNTHETIC RESULTS."""
from __future__ import annotations

from report.pages.polygenic import build_prs_html


def _result(**extra):
    base = {"status": "computed", "tier": "Elevated", "tier_class": "tier-elevated", "percentile": 84.0, "z_score": 1.0, "callability": 100.0, "confidence": "high", "confidence_note": "3 of 3",
            "n_used": 3, "n_expected": 3, "used": [], "missing": []}
    base.update(extra)
    return base


def _prs(*results):
    panels = {f"Panel {i}": {"trait_short": "T", "description": "d", "reference": "r", "population_lifetime_risk": "x", "high_tier_implication": "y", "result": r} for i, r in enumerate(results)}
    return {"panels": panels, "headline_findings": []}


CAL = {"applied": True, "neighbors": 100, "neighbor_groups": {"AFR": 90, "AMR": 7, "EUR": 3}, "n_ref": 2575, "n_pcs": 6}


def test_a_calibrated_card_says_who_the_percentile_is_among_and_what_the_european_model_would_say():
    html = build_prs_html(_prs(_result(calibration=CAL, percentile_eur_hwe=12.0, z_eur_hwe=-1.2)))
    assert "Ranked among the 100 people in the reference closest to you in ancestry (90 AFR, 7 AMR, 3 EUR)." in html
    assert "read against a European model would be at the 12th percentile" in html
    assert "ranked among the people in a reference of unrelated 1000 Genomes samples who are closest to you in ancestry" in html
    assert "predicts less well for other ancestries" in html and "Reference distribution is European" not in html and "Hardy-Weinberg" not in html


def test_an_uncalibrated_card_says_why_and_the_section_keeps_its_old_words():
    html = build_prs_html(_prs(_result(calibration={"applied": False, "reason": "the ancestry reference panel is not installed"})))
    assert "Not calibrated for ancestry (the ancestry reference panel is not installed): this percentile is read against a European model." in html
    assert "Hardy-Weinberg distribution (European reference allele frequencies)" in html and "Reference distribution is European" in html and "Ranked among the" not in html


def test_a_result_saved_before_the_calibration_has_no_basis_line_and_the_old_words():
    html = build_prs_html(_prs(_result()))
    assert "Not calibrated" not in html and "Ranked among the" not in html and "Hardy-Weinberg" in html


def test_one_calibrated_panel_makes_the_section_describe_the_ranking_while_each_card_keeps_its_own_line():
    html = build_prs_html(_prs(_result(calibration=CAL, percentile_eur_hwe=50.0), _result(calibration={"applied": False, "reason": "nobody in the reference is close enough"})))
    assert html.count("Ranked among the 100 people") == 1 and html.count("Not calibrated for ancestry (nobody in the reference is close enough)") == 1
    assert "who are closest to you in ancestry" in html
