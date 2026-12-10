# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""D-A-320: the keratoconus baseline is a prevalence, and the page says so.

The model (risk/keratoconus_risk.py) is calibrated to the pooled prevalence of Hashemi 2020 (1.38 per 1,000, PMID 31498247), the
share of people who have keratoconus when surveyed. The page called that figure "average lifetime risk" and built "N times the
average" and "1 in N" on it. The figures stay (the project's rule: estimate, don't refuse); the words name the estimand, and a note says
a lifetime risk would be higher, with the one lifetime figure the sources give.
"""
from __future__ import annotations

import re

from econ.pathways.eye import keratoconus_wgs as KW
from report.pages.polygenic import _absolute_risk_html, build_expanded_pgs_html
from risk import keratoconus_risk as K
from risk import pgs_catalog as P


def _text(html: str) -> str:
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html))


def _epgs(result: dict, **panel) -> dict:
    return {"available": True, "panels": {"keratoconus": {"label": "Keratoconus", "pgs_id": "PGS002292", "result": result, **panel}}}


def test_the_model_note_names_the_estimand_and_the_lifetime_figure():
    note = K.ESTIMAND_NOTE
    assert "prevalence" in note and "1.38 per 1,000" in note and "PMID 31498247" in note
    assert "lifetime risk" in note and "higher" in note and "2.65 per 1,000" in note and "PMID 28039037" in note


def test_the_population_figure_is_printed_as_a_prevalence():
    prior = _epgs({"status": "insufficient_data", "reason": "x", "confidence": "none", "coverage": {"pct_callable": 0.0},
                   "population_prior": P.keratoconus_population_prior()}, min_coverage_pct=90)
    text = _text(build_expanded_pgs_html(prior))
    assert "Population prevalence about 0.14% (1.38 per 1,000; 1 in 725; published range 0.05% to 0.27%; European ancestry only)" in text
    assert "Average lifetime risk" not in text and K.ESTIMAND_NOTE in text
    assert "lifetime" not in P.CONDITIONS["keratoconus"]["population_lifetime_risk"].split(";")[0]
    assert "prevalence" in P.CONDITIONS["keratoconus"]["population_lifetime_risk"]


def test_the_persons_figure_says_what_it_is_calibrated_to():
    html = _absolute_risk_html(P._keratoconus_absolute_risk({"percentile": 97.0}))
    text = _text(html)
    assert "times the population prevalence" in text and "times the average" not in text
    assert "calibrated to the population prevalence" in text and K.ESTIMAND_NOTE in text
    computed = {"status": "computed", "z_score": 1.2, "percentile": 88.6, "n_variants_used": 20, "coverage": {"total": 36, "pct_callable": 55.6}}
    kept = _epgs(P._enforce_min_coverage(computed, P.CONDITIONS["keratoconus"]), min_coverage_pct=90)
    t2 = _text(build_expanded_pgs_html(kept))
    assert "times the population prevalence" in t2 and "times the average" not in t2 and "calibrated to the population prevalence" in t2


def test_the_eye_health_assessment_says_prevalence_not_average():
    pgs = {"panels": {"keratoconus": {"result": {"status": "computed", "percentile": 97.0, "coverage": {"pct_callable": 100.0}}}}}
    m = KW._polygenic(pgs, 30)["meaning"]
    assert "times the population prevalence of 0.14%" in m and "times the average" not in m
    assert "calibrated to the population prevalence" in m and "lifetime risk would be higher" in m


def test_the_eye_health_page_prints_the_note_the_meaning_points_to():
    from report.pages.clinical import build_keratoconus_html
    pgs = {"panels": {"keratoconus": {"result": {"status": "computed", "percentile": 97.0, "coverage": {"pct_callable": 100.0}}}}}
    ka = KW.person_assessment(pgs, {"available": True, "buckets": {}, "assay_scope": "WGS"}, age=30)
    assert K.ESTIMAND_NOTE in _text(build_keratoconus_html(ka))
