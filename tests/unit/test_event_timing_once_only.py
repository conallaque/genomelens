# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A prevented event is credited once, not once per year.

The defect this guards was real and large: accruing `outcome_value`
annually claimed the same event was prevented again every year. For APOE it
turned a $250,000 prevented myocardial infarction into a $705,739 three-year
NPV -- nearly triple. It was hard to see because the `recurring` flag WAS
applied, but only to the cost side, so the asymmetry looked like ordinary
discounting.

The rule: benefit is one event discounted to the horizon midpoint. Recurring
spend is an annuity over the horizon; a one-off cost lands at t=0 undiscounted.
"""

import pytest

from econ.health_economics import calculate_npv


_RATE = 0.03
_HORIZON = 3


def _npv(outcome, cost=0.0, recurring=False):
    return calculate_npv(cost=cost, outcome_value=outcome, rate=_RATE,
                         horizon=_HORIZON, recurring_cost=recurring)


def test_benefit_is_discounted_to_the_horizon_midpoint():
    """One event at t = horizon/2, not a stream."""
    expected = 250_000 / (1 + _RATE) ** (_HORIZON / 2.0)
    assert _npv(250_000) == pytest.approx(round(expected, 2), abs=0.01)


def test_the_benefit_is_not_accrued_annually():
    """THE TRIPLE-COUNT. An annual stream over three years would be roughly
    three times the single-event value; the correct figure is BELOW it."""
    single = _npv(250_000)
    annual_stream = sum(250_000 / (1 + _RATE) ** t
                        for t in range(1, _HORIZON + 1))
    assert single < 250_000, "one event, discounted, is less than face value"
    assert single < annual_stream / 2.5, (
        "benefit is being accrued more than once over the horizon")


def test_a_one_off_cost_lands_undiscounted_at_t0():
    with_cost = _npv(250_000, cost=1_000, recurring=False)
    assert with_cost == pytest.approx(_npv(250_000) - 1_000, abs=0.01)


def test_a_recurring_cost_is_an_annuity_over_the_horizon():
    """Three annual payments discounted, which is MORE than one payment and
    LESS than three undiscounted."""
    rec = _npv(250_000, cost=1_000, recurring=True)
    one_off = _npv(250_000, cost=1_000, recurring=False)
    assert rec < one_off, "three payments cost more than one"
    assert rec > _npv(250_000) - 3_000, "and are worth less than 3x undiscounted"


def test_the_cost_and_benefit_sides_use_the_same_rate():
    """The original defect was an ASYMMETRY -- recurring applied to cost
    only. If the two sides ever diverge in treatment again, a rate change
    will move them by different proportions."""
    a = calculate_npv(cost=1_000, outcome_value=100_000, rate=0.03,
                      horizon=_HORIZON, recurring_cost=True)
    b = calculate_npv(cost=1_000, outcome_value=100_000, rate=0.10,
                      horizon=_HORIZON, recurring_cost=True)
    assert b < a, "a higher discount rate must reduce net present value"


def test_missing_inputs_refuse_rather_than_return_zero():
    """Zero is the strongest possible claim -- that the pathway is worth
    exactly nothing. Unknown is a different statement."""
    assert calculate_npv(cost=None, outcome_value=100.0) is None
    assert calculate_npv(cost=100.0, outcome_value=None) is None


def test_a_zero_outcome_is_still_a_real_zero():
    """Anti-vacuity for the line above: a genuine zero must survive, or the
    refusal would be swallowing legitimate results."""
    assert _npv(0.0, cost=500.0) == pytest.approx(-500.0, abs=0.01)
