# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Part B: the carrier-panel decision revalued at a long-run F_ROH (`econ/pathways/reproductive/roh_relatedness_value.py`), values recomputed from their cited inputs.

SYNTHETIC TEST FIXTURE -- NOT A REAL PERSON.
"""
from __future__ import annotations

import pytest

from econ.pathways.reproductive import roh_panel_value as R
from econ.pathways.reproductive import roh_relatedness_value as V
from report.pages import roh as page
from risk.roh import summarize_runs


def test_cited_inputs():
    assert pytest.approx(159.2 / 1e5) == V.A0                                    # Haque 2016
    assert pytest.approx(0.188 + 2 * 0.052) == V.MEAN_CARRIED_MIN                # Lazarin 2013: 24% any, 5.2% several
    assert pytest.approx(0.292) == V.MEAN_CARRIED_MIN and pytest.approx(0.344) == V.MEAN_CARRIED_HIGH
    for key in ("18760389", "21085596", "19805052", "27533158", "22975760"):
        assert any(key in c for c in V.CITATIONS.values())


@pytest.mark.parametrize("f", [0.0, 1 / 64, 1 / 16])
def test_values_recomputed_from_inputs(f):
    v = V.relatedness_value(f)
    m = 1 + f * (0.292 / 2) / (159.2 / 1e5)
    assert v["multiplier"] == pytest.approx(m, abs=1e-3)
    found = (R.EXPANDED_PER_100K - R.GUIDELINE_PER_100K) / 1e5
    averted = m * found * 2.0 * (R.AVERTED_BIRTHS / R.AFFECTED_BIRTHS / R.SCREENING_UPTAKE)
    assert v["expected_averted_births"] == pytest.approx(averted, abs=1e-6)
    assert v["qalys_gained"] == pytest.approx(averted * (78_974 - 69_536) / (2_067 - 84), abs=1e-5)
    assert v["net_usd"] == pytest.approx(v["benefit_usd"] - v["extra_panel_cost_usd"], abs=0.02)
    lo, hi = v["net_usd_range"]
    assert lo <= v["net_usd"] <= hi and v["in_engine_total"] is False and v["in_calculated_total"] is True and v["label"] == R.HYPOTHETICAL_LABEL


def test_zero_f_equals_the_unrelated_row_and_first_cousin_cross_check():
    assert V.relatedness_value(0.0)["net_usd"] == pytest.approx(R.roh_panel_value("none")["panel_net"], abs=0.02)
    assert 5 < V.multiplier(1 / 16) < 8                                          # the ROH-tier row assumes 5 (1 to 20) for a recent tier
    assert V.relatedness_value(1 / 16)["net_added_over_unrelated_usd"] > V.relatedness_value(1 / 64)["net_added_over_unrelated_usd"] > 0


def _r(f_long_mb: float):
    runs = [{"chrom": "1", "start_bp": 1, "end_bp": int(f_long_mb * 1e6), "length_mb": f_long_mb, "n_snps": 500}] if f_long_mb else []
    return {"available": True, **summarize_runs(runs, 2881.0, "t", {}, [])}


def test_page_unchanged_with_no_long_runs_or_not_assessed():
    for r in (_r(0.0), _r(5.0), {**_r(20.0), "context_tier": "unavailable"}, {**_r(20.0), "denominator_complete": False}):
        assert page._roh_relatedness_html(r) == ""
    assert "kinship" not in page.build_roh_html(_r(0.0)) and "kinship" not in page.build_roh_html(_r(5.0))


def test_page_shows_the_conditional_block_only_when_a_family_planning_risk_is_identified(monkeypatch):
    r = _r(180.0)
    plain = page.build_roh_html(r)
    assert "kinship" not in plain                                              # no condition or risk identified: the page is the page it was
    out = page.build_roh_html(r, family_planning=True)
    assert "If a couple's own kinship equals this F_ROH" in out and "Hypothetical" in out and "calculated total" in out and "not modeled" in out
    assert "in no total" not in page._roh_relatedness_html(r)
    assert "PMID 18760389" in out and "PMID 22975760" in out
    block = page._roh_relatedness_html(r)
    assert out.replace(block, "") == plain                                     # the block is the whole difference
