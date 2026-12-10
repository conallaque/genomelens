# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Cascade uptake is already inside the relatives count, so it is not a factor.

The audit brief listed `cascade_uptake` as the one parameter to source for this
pathway. Sourcing it would have made the model WRONG. `expected_reachable_
relatives` is 1.33 from Kerr 2017, whose abstract reads "For each
mutation-positive index case, 1.33 relatives were tested" -- a denominator of
relatives TESTED, so uptake is already applied in the source's own numerator.
Multiplying by an uptake probability on top of it discounts the arm twice.

The module's prose already said as much ("the observed count of relatives who
present for testing") while its arithmetic multiplied by uptake anyway. These
tests hold the two together.
"""

import pytest

from core.trigger_model import (UNSOURCED, ProbabilityBasis,
                                ProbabilityEstimate)
from econ.cascade_value import APOB_FH_CASCADE, CascadePathway


def _p(value: float) -> ProbabilityEstimate:
    return ProbabilityEstimate(
        value, ProbabilityBasis.PUBLISHED_CUMULATIVE_RISK,
        source="synthetic fixture for this test", population="test",
        year="2026")


def _pathway(**changes) -> CascadePathway:
    base = dict(pathway_id="cascade:test", gene="G", condition="C",
                economic_benefit_id="benefit:test",
                expected_reachable_relatives=2.0,
                probability_actionable_if_carrier=_p(0.4),
                value_per_actionable_relative=10_000.0,
                expected_years_to_cascade=2.0)
    base.update(changes)
    return CascadePathway(**base)


# ── the double count is unconstructable ───────────────────────────────────

def test_an_uptake_inclusive_count_and_an_uptake_probability_cannot_coexist():
    with pytest.raises(ValueError, match="twice"):
        _pathway(relatives_are_uptake_inclusive=True, cascade_uptake=_p(0.5))


def test_the_same_construction_is_fine_when_the_count_excludes_uptake():
    """Positive control. The guard must refuse a genuine double count, not
    every pathway that mentions uptake."""
    ok = _pathway(relatives_are_uptake_inclusive=False, cascade_uptake=_p(0.5))
    assert ok.expected_value is not None


def test_the_fh_pathway_declares_its_count_uptake_inclusive():
    assert APOB_FH_CASCADE.relatives_are_uptake_inclusive is True
    assert APOB_FH_CASCADE.expected_reachable_relatives == 1.33
    assert "tested relatives" in APOB_FH_CASCADE.relatives_source


# ── the blocker list shrinks, and shrinks correctly ───────────────────────

def test_uptake_is_no_longer_a_blocker_but_the_real_ones_remain():
    """Asserted by identity, not by count. "Fewer blockers" could otherwise be
    achieved by dropping the wrong one."""
    links = APOB_FH_CASCADE.unresolved_links
    assert links == ("P(actionable state | relative carries the variant)",
                     "value per actionable relative")
    assert not any("uptake" in link for link in links)
    # Still unbookable -- sourcing uptake was never going to change that, which
    # is the other half of what the brief got wrong.
    assert APOB_FH_CASCADE.expected_value is None


def test_a_pathway_whose_count_excludes_uptake_still_requires_it():
    """The field is not vestigial: it is correct for a relatives figure counting
    ELIGIBLE rather than tested relatives, which is what SETTLE_CONDITIONS
    describes."""
    needs = _pathway(relatives_are_uptake_inclusive=False,
                     cascade_uptake=UNSOURCED)
    assert "cascade-testing uptake" in needs.unresolved_links
    assert needs.expected_value is None


# ── against an independent enumeration ────────────────────────────────────

def test_the_chain_matches_a_brute_force_enumeration():
    from _cascade_chain_oracle import cascade_expected_value

    for n in (1, 2, 3, 4):
        model = _pathway(expected_reachable_relatives=float(n),
                         relatives_are_uptake_inclusive=True)
        expected = cascade_expected_value(
            n, model.kinship_probability.value,
            model.probability_actionable_if_carrier.value,
            model.value_per_actionable_relative, model.discount_rate,
            model.expected_years_to_cascade)
        assert model.expected_value == pytest.approx(round(expected, 2)), (
            f"n={n}: chain disagrees with the enumeration, which is what an "
            "extra multiplicand looks like")


def test_the_enumeration_would_catch_an_uptake_factor_left_in_the_chain():
    """Mutation control for the test above. If uptake were still applied to an
    uptake-inclusive count, the result would be short by exactly that factor --
    so the comparison is capable of failing."""
    from _cascade_chain_oracle import cascade_expected_value

    model = _pathway(expected_reachable_relatives=3.0,
                     relatives_are_uptake_inclusive=True)
    double_counted = cascade_expected_value(
        3, model.kinship_probability.value,
        model.probability_actionable_if_carrier.value,
        model.value_per_actionable_relative, model.discount_rate,
        model.expected_years_to_cascade, uptake=0.5)
    assert model.expected_value != pytest.approx(round(double_counted, 2))
    assert model.expected_value == pytest.approx(round(double_counted * 2, 2))


def test_uptake_is_applied_exactly_once_where_it_does_belong():
    from _cascade_chain_oracle import cascade_expected_value

    model = _pathway(expected_reachable_relatives=3.0,
                     relatives_are_uptake_inclusive=False,
                     cascade_uptake=_p(0.5))
    expected = cascade_expected_value(
        3, model.kinship_probability.value,
        model.probability_actionable_if_carrier.value,
        model.value_per_actionable_relative, model.discount_rate,
        model.expected_years_to_cascade, uptake=0.5)
    assert model.expected_value == pytest.approx(round(expected, 2))


# ── the scenario path carries the same defect, and is guarded too ─────────

def test_the_scenario_range_does_not_reapply_uptake_either():
    """Exercised through synthetic pathways, of necessity.

    `APOB_FH_CASCADE.scenario_range()` returns None today -- it is gated on
    `p_actionable` and `value_per_relative`, both still unresolved -- so the
    real pathway cannot reach this code. The guard is therefore verified on
    fixtures rather than in production, and will start mattering the moment
    either blocker is closed.
    """
    inclusive = _pathway(relatives_are_uptake_inclusive=True)
    exclusive = _pathway(relatives_are_uptake_inclusive=False,
                         cascade_uptake=UNSOURCED)
    lo_i, hi_i = inclusive.scenario_range()
    lo_e, hi_e = exclusive.scenario_range()
    # The exclusive pathway's default band is (0.15, 0.70); the inclusive one
    # must not apply any band at all. Compared by multiplying rather than
    # dividing: both figures are rounded to 2dp, and dividing by 0.15 would
    # amplify that rounding to +-0.03 while multiplying leaves it at +-0.006.
    assert lo_i * 0.15 == pytest.approx(lo_e, abs=0.01)
    assert hi_i * 0.70 == pytest.approx(hi_e, abs=0.01)
    assert lo_i > lo_e and hi_i > hi_e


def test_passing_an_uptake_band_to_an_uptake_inclusive_pathway_is_refused():
    with pytest.raises(ValueError, match="twice"):
        _pathway(relatives_are_uptake_inclusive=True).scenario_range(
            uptake=(0.15, 0.70))


def test_cascade_value_never_reaches_the_individual_arm():
    with pytest.raises(ValueError, match="RELATIVE"):
        _pathway(beneficiary="individual")
