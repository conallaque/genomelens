# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A shared genome reading is charged once -- in every figure that nets it.

The allocation loop rebooked each pharmacogenomic row's `intervention_cost`
to its share of one shared reading and recomputed the ROI, but left
`npv_3year` and `payback_months` at the standalone test price. With three
pathways the NPVs netted $250 + $300 + $150 = $700 against a $200 reading:
the $500 double count the allocation exists to remove, now carried by the
one construct (NPV_BENEFIT_MINUS_SPEND) a qualified PGx headline would book.
CYP2C19 alone read -$54.85, its NPV at $250, where $200 gives -$4.85.

Synthetic phenotypes only.
"""
from __future__ import annotations

import pytest

import econ.health_economics as he

THREE = {"CYP2C19": {"phenotype": "Poor Metabolizer", "confidence": "high"},
         "SLCO1B1": {"phenotype": "Poor Function", "confidence": "high"},
         "CYP2C9": {"phenotype": "Poor Metabolizer", "confidence": "high"}}


def _run(pgx):
    return he.analyze_health_economics({"pgx_summary": pgx}, None)


def _live(res):
    return [f for f in res["findings_with_economics"]
            if f.get("standalone_intervention_cost") is not None]


def _spend_in_npv(f):
    """The cost an NPV actually nets: undiscounted benefit minus NPV."""
    return round(he.calculate_npv(0.0, f["outcome_value"]) - f["npv_3year"], 2)


@pytest.fixture(scope="module")
def three():
    return _run(THREE)


def test_there_is_a_shared_cost_to_double_count(three):
    """Anti-vacuity: standalone prices exceed the one shared reading."""
    al = three["pgx_shared_cost_allocation"]
    assert al["naive_per_pathway_total"] == 700.0
    assert al["booked_total"] == 200.0
    assert len(_live(three)) == 3


def test_shared_test_cost_double_count_is_zero(three):
    """SHARED_TEST_COST_DOUBLE_COUNT = 0. The spend the NPVs net, summed,
    is the booked shared cost -- not the sum of standalone prices."""
    live = _live(three)
    netted = round(sum(_spend_in_npv(f) for f in live), 2)
    booked = three["pgx_shared_cost_allocation"]["booked_total"]
    assert abs(netted - booked) < 0.05, (netted, booked)
    for f in live:
        assert abs(_spend_in_npv(f) - f["intervention_cost"]) < 0.02, f["gene"]


def test_every_cost_netting_figure_uses_the_booked_cost(three):
    for f in _live(three):
        annual = f.get("cost_basis") == "annual"
        c, v = f["intervention_cost"], f["outcome_value"]
        assert f["npv_3year"] == he.calculate_npv(c, v, recurring_cost=annual)
        assert f["payback_months"] == he.calculate_payback_months(
            c, v, recurring_cost=annual)
        assert f["roi"] == he.calculate_roi(c, v)
        # and the standalone figure really differs, so equality is not luck
        assert f["npv_3year"] != he.calculate_npv(
            f["standalone_intervention_cost"], v, recurring_cost=annual)


def test_a_single_pathway_nets_the_reading_not_its_list_price():
    (f,) = _live(_run({"CYP2C19": THREE["CYP2C19"]}))
    assert f["standalone_intervention_cost"] == 250
    assert f["intervention_cost"] == 200.0
    # calculate_npv(200, 56): CYP2C19's offset is $56 since its inputs were
    # read from sources on 2026-10-14 (it was $204, an NPV of -4.85)
    # THEN $48 on the lifetime event (2026-10-15), an NPV of -154.08
    # THEN $50 in 2026 dollars (D-038): the 2024-dollar event cost $23,847.18 is restated x1.05095, so the booked offset is $50 and the NPV
    # -200 + 50 x 0.9567 = -152.17 (was -200 + 48 x 0.9567 = -154.08)
    assert f["npv_3year"] == pytest.approx(-152.17, abs=0.01)
    # AND on the personal sheet's 10-year convention (`npv_personal_horizon`, review Q10, 2026-11-23): the benefit is
    # discounted at the 5-year midpoint, not 1.5 years: -200 + 50 / 1.03^5 = -200 + 50 x 0.8626 = -156.87
    assert f["npv_horizon_years"] == 10
    assert f["npv_personal_horizon"] == pytest.approx(-156.87, abs=0.01)


def test_the_canonical_npv_is_the_booked_one(three):
    from econ.qualified_surface import collect
    q = collect(economics_result=three)
    npv = {r.benefit_id: r.value for r in q.results
           if r.quantity == "NPV_BENEFIT_MINUS_SPEND" and r.value is not None}
    # the canonical NPV is the one the table prints, on the personal sheet's convention (review Q10)
    by_gene = {f["gene"]: f["npv_personal_horizon"] for f in _live(three)}
    assert sorted(npv.values()) == sorted(by_gene.values())


def test_a_refused_row_takes_no_share_and_publishes_no_npv(monkeypatch):
    """A row refused on another ground must not absorb part of the shared
    cost it will never book, nor get an NPV of minus that share back."""
    import econ.pathway as pw
    real = pw.economic_refusal
    monkeypatch.setattr(
        pw, "economic_refusal",
        lambda f: ("planted refusal" if f.get("gene") == "SLCO1B1"
                   else real(f)))
    res = _run(THREE)
    live = {f["gene"]: f for f in _live(res)}
    assert "SLCO1B1" not in live
    assert set(live) == {"CYP2C19", "CYP2C9"}
    assert all(f["intervention_cost"] == 100.0 for f in live.values())
    (slco,) = [f for f in res["findings_with_economics"]
               if f.get("gene") == "SLCO1B1"]
    assert slco.get("standalone_intervention_cost") is None
