# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The within-cycle convention, and why the sophisticated one lost.

Two distinct defects live in the legacy rule and only one of them is
an outright error. Both are asserted here so a future change to either
is visible.
"""
from __future__ import annotations

import csv

import pytest

from econ.lifetime.integration import (CycleCorrection, integrate,
                                       validate_weights, weights)
from econ.lifetime.mortality import published_ex
from econ.lifetime.survival import life_years, survival_curve


@pytest.mark.parametrize("rule", [CycleCorrection.TRAPEZOIDAL_LIFE_TABLE,
                                  CycleCorrection.SIMPSON_1_3,
                                  CycleCorrection.NONE])
@pytest.mark.parametrize("n", [2, 10, 60])
def test_a_valid_rules_weights_sum_to_the_interval_length(rule, n):
    """The one check that would have caught the legacy defect on the day
    it was written, with no published table needed to compare against."""
    w = weights(n, rule)
    expected = n if rule is not CycleCorrection.NONE else n + 1
    assert sum(w) == pytest.approx(expected)


def test_the_legacy_rule_does_not_sum_to_the_interval_length():
    for n in (10, 20, 60):
        w = weights(n, CycleCorrection.LEGACY_DARTH)
        assert sum(w) == pytest.approx(n - 2.0 / 3.0)


def test_validate_weights_rejects_a_vector_that_does_not_integrate():
    with pytest.raises(ValueError, match="does not integrate over"):
        validate_weights(weights(10, CycleCorrection.LEGACY_DARTH),
                         10)


def test_correcting_the_phase_is_not_enough():
    """The subtler half: Simpson's 1/3 is right for a smooth analytic
    function, and a life table is not one. Its L_x is DEFINED as the
    trapezoid under uniform deaths, so only the trapezoid reproduces a
    published life expectancy.

    The error figures are COMPUTED here rather than asserted against
    stored constants, so the ordering cannot drift away from the data.
    """
    from tools.integration_benchmark import benchmark
    b = benchmark()
    trap = b["TRAPEZOIDAL_LIFE_TABLE"]["mean_abs_error"]
    simp = b["SIMPSON_1_3"]["mean_abs_error"]
    legacy = b["LEGACY_DARTH"]["mean_abs_error"]
    assert trap < simp < legacy, (trap, simp, legacy)
    assert CycleCorrection.TRAPEZOIDAL_LIFE_TABLE.validated_for_life_table
    assert not CycleCorrection.SIMPSON_1_3.validated_for_life_table
    assert not CycleCorrection.LEGACY_DARTH.validated_for_life_table


def test_each_rule_declares_its_metadata():
    """A1: every convention carries its own limitations, so a caller
    reading the enum sees why a rule is or is not admissible."""
    for rule in CycleCorrection:
        m = rule.meta
        assert m.description and m.known_limitations and m.production_allowed
    assert (CycleCorrection.LEGACY_DARTH.integration_validation_status.value
            == "LEGACY_NONVALIDATED_INTEGRATION")
    assert not (CycleCorrection.LEGACY_DARTH.integration_validation_status
                .permits_new_scientific_claim)
    assert (CycleCorrection.TRAPEZOIDAL_LIFE_TABLE
            .integration_validation_status.permits_new_scientific_claim)


def test_legacy_replication_is_stated_as_history_not_as_truth():
    """A7. The legacy rule is reproducible and inadmissible, and those
    are different properties. Its metadata must say both."""
    m = CycleCorrection.LEGACY_DARTH.meta
    assert "legacy compatibility only" == m.production_allowed
    assert any("out of phase" in x for x in m.known_limitations)
    assert any("Reproducibility and" in x or "not admissible" in x.lower()
               for x in m.known_limitations)


def test_simpsons_rule_cannot_integrate_an_odd_interval_count():
    """A life table reaches an odd count at every other start age."""
    with pytest.raises(ValueError, match="even number of intervals"):
        weights(9, CycleCorrection.SIMPSON_1_3)


@pytest.mark.parametrize("sex", ["Male", "Female"])
@pytest.mark.parametrize("age", [20, 40, 60, 80])
def test_the_default_rule_reproduces_the_published_life_expectancy(sex, age):
    ex = published_ex(sex)
    got = life_years(survival_curve(age, sex), 0.0,
                     terminal_ex=ex[max(ex)])
    assert got == pytest.approx(ex[age], abs=0.01)


@pytest.mark.parametrize("age", [40, 60])
def test_the_legacy_rule_misses_the_published_answer_by_a_third_of_a_year(age):
    """Quantified rather than asserted, so the cost of the wrong
    convention is legible."""
    ex = published_ex("Male")
    curve = survival_curve(age, "Male")
    good = life_years(curve, 0.0, terminal_ex=ex[max(ex)])
    legacy = life_years(curve, 0.0, terminal_ex=ex[max(ex)],
                        rule=CycleCorrection.LEGACY_DARTH)
    assert abs(good - ex[age]) < 0.01
    assert (good - legacy) == pytest.approx(0.33, abs=0.03)


def test_the_uncorrected_rule_overstates_because_the_dead_get_a_full_cycle():
    c = survival_curve(60, "Male")
    assert life_years(c, 0.0, rule=CycleCorrection.NONE) > life_years(c, 0.0)


def test_integrating_an_empty_or_single_point_series_is_zero():
    assert integrate([1.0]) == 0.0


def test_a_result_carrying_an_unvalidated_convention_is_not_headline():
    """The gate archetypes will inherit: arithmetic from the wrong rule
    cannot become evidence by being wrapped in a typed result."""
    from econ.lifetime.outputs import (LifeYearsResult, Perspective,
                                       Provenance, ValidationStatus)
    from econ.mortality_semantics import MortalityEffectState

    def mk(rule):
        return LifeYearsResult(
            counterfactual_id="x",
            perspective=Perspective.HEALTHCARE_PAYER,
            time_horizon="lifetime", discount_rate=0.03,
            validation_status=ValidationStatus.VALIDATED_NUMERIC,
            provenance=Provenance(mortality_dataset_id="d",
                                  mortality_measure="QX_ANNUAL_PROBABILITY",
                                  mortality_sha256="abc",
                                  mortality_dataset_year="2023"),
            delta_undiscounted=0.5,
            mortality_effect_state=(
                MortalityEffectState.MORTALITY_EFFECT_ESTABLISHED),
            cycle_correction=rule)

    assert mk(CycleCorrection.TRAPEZOIDAL_LIFE_TABLE).headline_eligible
    assert not mk(CycleCorrection.LEGACY_DARTH).headline_eligible
    assert not mk(CycleCorrection.SIMPSON_1_3).headline_eligible
    assert not mk(CycleCorrection.NONE).headline_eligible


# ── regressions from the adversarial survival review ─────────────────

def test_the_rule_is_honoured_under_discounting_too():
    """REGRESSION. The discounted branch hard-coded the trapezoid and
    ignored `rule`, so a caller asking for a legacy rule got legacy
    weights in the undiscounted field and the trapezoid in the
    discounted one -- inside one frozen result carrying one
    `cycle_correction` label, true of one field and false of the
    other."""
    c = survival_curve(50, "Male")
    for rate in (0.0, 0.03):
        vals = {r: life_years(c, rate, rule=r)
                for r in (CycleCorrection.TRAPEZOIDAL_LIFE_TABLE,
                          CycleCorrection.NONE,
                          CycleCorrection.LEGACY_DARTH)}
        assert len(set(round(v, 9) for v in vals.values())) == 3, (
            f"at rate {rate} the rule made no difference")


def test_discounting_converges_to_the_undiscounted_value():
    """Quadrature of the discounted integrand must reduce exactly to
    the validated undiscounted result as the rate vanishes."""
    c = survival_curve(50, "Male")
    base = life_years(c, 0.0)
    prev = None
    for rate in (1e-3, 1e-6, 1e-9):
        diff = abs(life_years(c, rate) - base)
        if prev is not None:
            assert diff < prev, "convergence is not monotone in the rate"
        prev = diff
    assert abs(life_years(c, 1e-9) - base) < 1e-5


def test_the_terminal_index_means_the_terminal_age():
    """REGRESSION. The curve ran one age past its label, so the tail
    term multiplied e_x at `last` by the survivors at `last + 1` on top
    of an integral that had already consumed L_last."""
    from econ.lifetime.mortality import published_ex, qx_table
    for sex in ("Male", "Female"):
        tbl, ex = qx_table(sex), published_ex(sex)
        last = max(tbl)
        c = survival_curve(last, sex)
        assert c.terminal_age == last
        # at the terminal age the whole answer IS the closure term
        assert life_years(c, 0.0, terminal_ex=ex[last]) == \
            pytest.approx(ex[last], abs=1e-9)


def test_a_negative_terminal_life_expectancy_is_refused():
    c = survival_curve(100, "Male")
    with pytest.raises(ValueError, match="negative terminal"):
        life_years(c, 0.0, terminal_ex=-1.0)


def test_curves_with_different_horizons_cannot_be_differenced():
    """Identical mortality over different horizons returned a non-zero
    'effect' that was purely the truncation gap."""
    from econ.lifetime.survival import delta_life_years
    a = survival_curve(50, "Male")
    b = survival_curve(50, "Male", terminal_age=100)
    with pytest.raises(ValueError, match="different terminal ages"):
        delta_life_years(a, b)


def test_the_fair_comparison_preserves_the_ordering():
    """The three rules were originally scored on different row counts.
    Restricted to the rows Simpson can also score, the conclusion must
    still hold -- otherwise it was an artifact of the mismatch."""
    from tools.integration_benchmark import benchmark
    fair = benchmark(fair=True)
    rows = {v["rows_evaluated"] for v in fair.values()}
    assert len(rows) == 1, f"fair comparison still uneven: {rows}"
    assert (fair["TRAPEZOIDAL_LIFE_TABLE"]["mean_abs_error"]
            < fair["SIMPSON_1_3"]["mean_abs_error"]
            < fair["LEGACY_DARTH"]["mean_abs_error"])


def test_the_tolerance_headroom_is_reported():
    """It passes by under 1% of the tolerance, which is worth stating
    rather than discovering after a table revision."""
    from tools.integration_benchmark import benchmark
    t = benchmark()["TRAPEZOIDAL_LIFE_TABLE"]
    assert t["within_tolerance"]
    assert 0 < t["tolerance_headroom"] < 1e-3
