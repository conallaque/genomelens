# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""F6 (2026-11-28, review R2): a personal-sheet row whose basis begins with an ASSUMPTIONS label never carries "high" confidence.

The biological-aging row passed "high" while its basis read "ASSUMPTIONS, none sourced: the remaining healthy QALYs, the lifetime-cost multiplier ..., the lifestyle program cost and full reversibility by
lifestyle", and the sheet printed a green "high confidence" beside an UNRESOLVED badge; the prediabetes row beside it did the same with its own named constants. Both are "low" now, and this holds the class: every
item the sheet books, on a fixture that books both, is read for its basis against its label. Synthetic inputs only."""
from __future__ import annotations

import re

import pytest

import econ.health_economics as he
from report.pages.economics import personal_sheet as ps


def _blood(accel: float = 4.0) -> dict:
    return {"clinical": {"advanced": {"indices": [], "biological_age": {
        "inputs": {"glucose": 110}, "accel": accel, "chronological": 50,
        "mortality_10yr_pct": 5.0, "provenance_status": "PHENOAGE_MEASURED"}}, "flags": []}}


@pytest.fixture(scope="module")
def pe() -> dict:
    return he.analyze_personal_economics(he.analyze_health_economics({}, None), bloodwork_result=_blood())


def test_the_fixture_books_both_wellness_rows(pe):
    assert {i["category"] for i in pe["items"]} >= {"Metabolic", "Biological aging"}


def test_no_item_with_an_assumptions_basis_carries_high_confidence(pe):
    flagged = [i for i in pe["items"] if i["basis"].startswith("ASSUMPTION")]
    assert len(flagged) == 2
    assert [i["confidence"] for i in flagged] == ["low", "low"], [(i["category"], i["confidence"]) for i in flagged]


def test_the_check_is_not_vacuous_a_high_label_beside_an_assumptions_basis_is_found(pe):
    planted = [dict(i, confidence="high") if i["category"] == "Biological aging" else i for i in pe["items"]]
    bad = [i["category"] for i in planted if i["basis"].startswith("ASSUMPTION") and i["confidence"] == "high"]
    assert bad == ["Biological aging"]


def test_the_sheet_prints_low_confidence_and_no_green_label_beside_the_assumptions(pe):
    html = ps.render_economic_analysis_html(pe, file_label="synthetic")
    text = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html))
    assert "low confidence" in text and "high confidence" not in text
    for row in re.findall(r"<tr[^>]*>.*?</tr>", html, flags=re.S):
        if "ASSUMPTIONS" in row:
            assert "#1a7f37\">high" not in row                                    # the green "high confidence" span of the sheet
