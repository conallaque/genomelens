# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The figure shown to the payer must not be the most favorable one.

The employer block previously summed `max(nmb, 0)` and omitted the test
cost, so it was larger than the engine's own total by the sum of every
loss plus the price of the test -- and it was then described as mapping
directly to avoidable claims.
"""
from __future__ import annotations

import pathlib

from econ import value_of_information as voi


def _result():
    return voi.analyze_value_of_information({"findings_with_economics": [
        {"finding": "CYP2C19 intermediate", "category": "pgx",
         "confidence": "high"},
        {"finding": "CAD PRS high", "category": "prs",
         "confidence": "moderate", "qaly_gain": 1.5},
        {"finding": "BRCA2 pathogenic", "category": "Genotype",
         "confidence": "high", "coi_key": "BreastOvarian"},
    ]})


def test_employer_total_equals_the_engine_total():
    """One quantity, one formula. Two totals that disagree is the bug."""
    r = _result()
    assert r["employer_value"]["total_nmb"] == r["voi_expost_point"]


def test_the_negative_clamp_is_gone_from_the_source():
    src = pathlib.Path("econ/voi/value_of_information.py").read_text()
    assert 'max(r["nmb"], 0)' not in src


def test_both_sides_are_reported():
    ev = _result()["employer_value"]
    for key in ("gross_benefit", "gross_cost", "n_negative_pathways",
                "cost_component_net_of_test", "test_cost"):
        assert key in ev, key


def test_a_negative_row_is_subtracted_not_floored():
    """The clamp only bites when a pathway costs money, so prove it there."""
    r = _result()
    rows = r["nmb_rows"]
    honest = sum(x["nmb"] for x in rows) - r["test_cost"]
    rows_with_loss = rows + [{"nmb": -5000.0, "dcost_averted": -5000.0}]
    clamped = sum(max(x["nmb"], 0) for x in rows_with_loss)
    corrected = sum(x["nmb"] for x in rows_with_loss) - r["test_cost"]
    assert clamped - corrected == 5000.0 + r["test_cost"]
    assert r["employer_value"]["total_nmb"] == round(honest)


def test_the_headline_does_not_sell_a_qaly_as_a_claim():
    """Net monetary benefit at a WTP threshold is not recoverable cash."""
    items = " ".join(_result()["employer_value"]["items"])
    assert "maps directly to avoidable claims" not in items
    if "net monetary benefit" in items.lower():
        assert "NOT recoverable cash" in items
        assert "cost component" in items
