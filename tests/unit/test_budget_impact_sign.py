# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The generic budget-impact analysis says what its sign rests on (HEOR-RWE review 2026-11-18, L4-04).

It printed "becomes cost-saving within the horizon" from a $300 test (half the registry's genome price) and the registry's
unsourced $900 offset, $29 above its own break-even. The test cost now comes from the registry, the result carries the offset at
which the horizon breaks even, the last year is named as the last year, and the page prints one budget-impact analysis."""
from __future__ import annotations

from pathlib import Path

import pytest

from econ.methods import decision as dl
from econ.methods import markov as mk
from econ.parameters import params as ep

ROOT = Path(__file__).resolve().parents[2]


def test_the_test_cost_defaults_to_the_registrys_genome_price():
    r = mk.budget_impact()
    assert r["test_cost"] == pytest.approx(ep.value("cost_wgs"))
    assert r["annual_offset_per_actionable"] == pytest.approx(ep.value("bia_annual_offset_per_actionable"))
    assert "assumption" in r["offset_basis"]


@pytest.mark.parametrize("test_cost", [100.0, 300.0, 599.0])
def test_the_break_even_offset_is_where_the_horizon_nets_to_zero(test_cost):
    be = mk.budget_impact(test_cost=test_cost)["break_even_offset_per_actionable"]
    assert abs(mk.budget_impact(test_cost=test_cost, annual_offset_per_actionable=be)["cumulative_net"]) <= 100   # be is rounded to the cent
    assert mk.budget_impact(test_cost=test_cost, annual_offset_per_actionable=be + 10)["cumulative_net"] < 0
    assert mk.budget_impact(test_cost=test_cost, annual_offset_per_actionable=be - 10)["cumulative_net"] > 0


def test_the_review_figures_reproduce():
    """$300 and the $900 default netted a saving; the registry's $599 does not (break-even about $1,459)."""
    assert mk.budget_impact(test_cost=300.0)["cumulative_net"] == -416_000
    r = mk.budget_impact(test_cost=599.0)
    assert r["cumulative_net"] == 7_956_000 and r["break_even_offset_per_actionable"] == pytest.approx(1458.71, abs=0.01)


@pytest.mark.parametrize("horizon", [3, 5, 10])
def test_the_final_year_is_named_as_the_final_year(horizon):
    r = mk.budget_impact(horizon_years=horizon)
    assert r["final_year"] == horizon == r["rows"][-1]["year"]
    assert r["final_year_net"] == r["rows"][-1]["net_budget_impact"] == r["year5_net"]     # the old key stays as an alias
    assert r["final_year_pmpm"] == r["rows"][-1]["pmpm"] == r["year5_pmpm"]


def test_no_unsourced_absorbability_claim():
    assert "$1.00" not in mk.budget_impact()["note"]


def test_the_decision_layer_reproduces_the_one_analysis_the_page_prints():
    """The decision layer passes the report's test cost and nothing else: no second answer to the affordability question."""
    for tc in (100.0, 599.0):
        a, b = dl.budget_impact(per_person_cost=tc), mk.budget_impact(test_cost=tc)
        assert a["rows"] == b["rows"] and a["cumulative_net"] == b["cumulative_net"]
    src = (ROOT / "econ" / "methods" / "decision.py").read_text()
    assert 'per_person_cost=float(test_cost) + float(base["intervention_cost"])' not in src


def test_the_page_states_the_condition_not_a_verdict():
    from report.pages.economics.pooled import _decision_budget_html
    from report.pages.economics.voi import _budget_sign_line
    src = (ROOT / "report" / "pages" / "economics" / "voi.py").read_text()
    assert "becomes cost-saving within the horizon" not in src
    line = _budget_sign_line(mk.budget_impact(test_cost=599.0))
    assert "only if the cost offset per actionable member exceeds <strong>$1,459</strong> a year" in line
    assert "The $900 used is the registry's default, an assumption with no source; the test costs $599." in line
    assert _budget_sign_line({"available": True}) == ""                           # a stored result without the field
    pointer = _decision_budget_html({"budget_impact": mk.budget_impact()})
    assert "Affordability" in pointer and "$" not in pointer                     # a pointer, with no figure of its own
