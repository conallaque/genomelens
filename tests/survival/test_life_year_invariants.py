# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Life-years come from survival, and from nothing else.

The invariants here are the ones that make an economic model
trustworthy rather than merely sophisticated: no cost, utility or
willingness-to-pay figure may move a life-year, and a life-year must
reproduce the publisher's own life expectancy.
"""
from __future__ import annotations

import inspect
import pathlib

import pytest

from econ.lifetime import survival as sv
from econ.lifetime.mortality import published_ex, qx_table
from econ.lifetime.outputs import (IncrementalCostResult, Interval,
                                   LifeYearsResult, NetMonetaryBenefitResult,
                                   Perspective, Provenance, QalyResult,
                                   ValidationStatus, headline_only,
                                   net_monetary_benefit)
from econ.mortality_semantics import MortalityEffectState


def _prov():
    return Provenance(mortality_dataset_id="ssa_period_life_table_2023_TR2026",
                      mortality_measure="QX_ANNUAL_PROBABILITY",
                      mortality_sha256="d8957ba1",
                      mortality_dataset_year="2023")


# ── PHASE 14: survival curve validity ────────────────────────────────

@pytest.mark.parametrize("age", [0, 20, 40, 60, 80, 100])
@pytest.mark.parametrize("sex", ["Male", "Female"])
def test_survival_is_a_valid_non_increasing_curve(age, sex):
    c = sv.survival_curve(age, sex)
    assert c.values[0] == 1.0
    assert all(0.0 <= v <= 1.0 for v in c.values)
    assert all(c.values[i + 1] <= c.values[i] for i in range(c.n_years - 1))


def test_death_is_absorbing_so_a_curve_cannot_recover():
    with pytest.raises(ValueError, match="resurrection"):
        sv.SurvivalCurve(start_age=50, sex="Male",
                         values=(1.0, 0.9, 0.95), terminal_age=52)


@pytest.mark.parametrize("age,expected_tiny", [(20, True), (60, True),
                                              (100, True), (115, True),
                                              (118, False), (119, False)])
def test_survival_falls_but_does_not_reach_zero(age, expected_tiny):
    """The old form asserted < 0.001 at age 20, where the value is
    5.5e-12 -- it passed by nine orders of magnitude and tested
    nothing. The invariant is also FALSE at high start ages: because
    the published terminal q_x is 0.926604 rather than 1.0, survival
    never reaches zero, and at start age 118 the final value is
    0.0086. Parametrized so the boundary is exercised instead of
    assumed."""
    c = sv.survival_curve(age, "Male")
    tail = c.values[-1]
    assert 0.0 <= tail <= 1.0
    assert (tail < 0.001) is expected_tiny
    assert all(c.values[i + 1] <= c.values[i] for i in range(c.n_years - 1))


def test_a_curve_must_begin_at_one():
    with pytest.raises(ValueError, match="begin at exactly 1.0"):
        sv.SurvivalCurve(start_age=50, sex="Male", values=(0.9, 0.8),
                         terminal_age=51)


# ── PHASE 15: the external benchmark ─────────────────────────────────

@pytest.mark.parametrize("sex", ["Male", "Female"])
@pytest.mark.parametrize("age", [0, 20, 40, 50, 60, 65, 80, 100])
def test_reconstructed_life_expectancy_matches_the_publisher(sex, age):
    """THE EXTERNAL VALIDATION. The vendored table carries the source's
    own e_x column, so this compares the engine's survival integration
    against the publisher's answer rather than a remembered figure.
    Tolerance is 0.01 years, above the 2-dp rounding of the published
    column and far below anything decision-relevant."""
    ex = published_ex(sex)
    curve = sv.survival_curve(age, sex)
    got = sv.life_years(curve, 0.0, terminal_ex=ex[max(ex)])
    assert got == pytest.approx(ex[age], abs=0.01)


def test_truncating_the_final_interval_understates_life():
    """Omitting the terminal closure is a choice, so it must be visible
    in the call rather than defaulted."""
    c = sv.survival_curve(100, "Female")
    ex = published_ex("Female")
    assert sv.life_years(c, 0.0) < sv.life_years(c, 0.0,
                                                 terminal_ex=ex[max(ex)])


# ── PHASE 11 / 26 / 27 / 28: nothing economic may create a life-year ─

def test_the_survival_module_cannot_even_see_money():
    """STRUCTURAL, not conventional. `delta_life_years` accepts two
    survival curves -- there is no parameter through which a cost, a
    utility or a threshold could enter, so the guarantee does not rely
    on anyone remembering it."""
    params = set(inspect.signature(sv.delta_life_years).parameters)
    assert params == {"informed", "usual_care", "discount_rate", "rule"}
    money = {"cost", "utility", "wtp", "qaly", "nmb", "price", "currency"}
    assert not (params & money), (
        "a monetary parameter appeared on the life-year path; the guarantee "
        "that economics cannot manufacture survival rests on there being no "
        "argument through which it could arrive")
    src = pathlib.Path("econ/lifetime/survival.py").read_text()
    for forbidden in ("cost", "utility", "wtp", "qaly", "nmb"):
        assert f"import {forbidden}" not in src.lower()


def test_identical_mortality_gives_exactly_zero_added_life_years():
    c = sv.survival_curve(50, "Male")
    assert sv.delta_life_years(c, c) == 0.0


def test_a_mortality_difference_is_the_only_thing_that_moves_life_years():
    """Build a curve with genuinely lower mortality and confirm the
    delta is positive and equals the survival integral difference."""
    base = sv.survival_curve(50, "Male")
    tbl = qx_table("Male")
    s, vals = 1.0, [1.0]
    for age in range(50, max(tbl) + 1):
        s *= (1.0 - tbl[age] * 0.9)      # 10% lower hazard at every age
        vals.append(s)
    better = sv.SurvivalCurve(50, "Male", tuple(vals), max(tbl))
    d = sv.delta_life_years(better, base)
    assert d > 0
    assert d == pytest.approx(sv.life_years(better) - sv.life_years(base))


def test_comparing_across_sexes_is_refused():
    with pytest.raises(ValueError, match="not an intervention effect"):
        sv.delta_life_years(sv.survival_curve(50, "Male"),
                            sv.survival_curve(50, "Female"))


def test_discounting_reweights_life_years_without_changing_survival():
    c = sv.survival_curve(50, "Male")
    undisc, disc = sv.life_years(c, 0.0), sv.life_years(c, 0.03)
    assert disc < undisc
    # the curve itself is untouched
    assert sv.survival_curve(50, "Male").values == c.values


# ── PHASE 23: a zero and an absence are different results ────────────

def test_an_unestablished_mortality_effect_cannot_carry_a_number():
    with pytest.raises(ValueError, match="writing 0.0 would say"):
        LifeYearsResult(
            counterfactual_id="x", perspective=Perspective.HEALTHCARE_PAYER,
            time_horizon="lifetime", discount_rate=0.03,
            validation_status=ValidationStatus.EVIDENCE_GAP,
            provenance=_prov(), delta_undiscounted=0.0,
            mortality_effect_state=(
                MortalityEffectState.MORTALITY_EFFECT_NOT_ESTABLISHED))


def test_an_absent_estimate_is_none_and_is_not_headline_eligible():
    r = LifeYearsResult(
        counterfactual_id="x", perspective=Perspective.HEALTHCARE_PAYER,
        time_horizon="lifetime", discount_rate=0.03,
        validation_status=ValidationStatus.EVIDENCE_GAP, provenance=_prov(),
        mortality_effect_state=(
            MortalityEffectState.MORTALITY_EFFECT_NOT_ESTABLISHED))
    assert r.delta_undiscounted is None
    assert not r.is_estimable
    assert not r.headline_eligible


def test_a_modelled_zero_is_a_real_result_and_must_be_exactly_zero():
    """The pharmacogenomic pattern: a non-fatal averted event."""
    r = LifeYearsResult(
        counterfactual_id="pgx", perspective=Perspective.HEALTHCARE_PAYER,
        time_horizon="lifetime", discount_rate=0.03,
        validation_status=ValidationStatus.VALIDATED_NUMERIC,
        provenance=_prov(), delta_undiscounted=0.0, delta_discounted=0.0,
        mortality_effect_state=(
            MortalityEffectState.MORTALITY_EFFECT_ZERO_BY_MODEL))
    assert r.is_estimable and r.headline_eligible
    with pytest.raises(ValueError, match="must be exactly 0.0"):
        LifeYearsResult(
            counterfactual_id="pgx",
            perspective=Perspective.HEALTHCARE_PAYER,
            time_horizon="lifetime", discount_rate=0.03,
            validation_status=ValidationStatus.VALIDATED_NUMERIC,
            provenance=_prov(), delta_undiscounted=0.4,
            mortality_effect_state=(
                MortalityEffectState.MORTALITY_EFFECT_ZERO_BY_MODEL))


def test_a_composed_effect_yields_a_number_that_is_not_headline():
    r = LifeYearsResult(
        counterfactual_id="dpyd", perspective=Perspective.HEALTHCARE_PAYER,
        time_horizon="lifetime", discount_rate=0.03,
        validation_status=ValidationStatus.VALIDATED_NUMERIC,
        provenance=_prov(), delta_undiscounted=0.015, delta_discounted=0.010,
        mortality_effect_state=(
            MortalityEffectState.MORTALITY_EFFECT_COMPOSED))
    assert r.is_estimable
    assert not r.headline_eligible, (
        "a survival gain assembled from a case-fatality rate and an assumed "
        "dose effect is a scenario result, not a headline")


# ── PHASE 13 / 36: the status gates, and mortality is identified ─────

def test_a_gap_status_never_reaches_a_headline():
    for st in (ValidationStatus.MODEL_GAP, ValidationStatus.EVIDENCE_GAP,
               ValidationStatus.UNVALIDATED,
               ValidationStatus.VALIDATED_CONDITIONAL,
               ValidationStatus.VALIDATED_SCENARIO):
        assert not st.permits_headline


def test_anonymous_background_mortality_cannot_be_headline():
    r = LifeYearsResult(
        counterfactual_id="x", perspective=Perspective.HEALTHCARE_PAYER,
        time_horizon="lifetime", discount_rate=0.03,
        validation_status=ValidationStatus.VALIDATED_NUMERIC,
        provenance=Provenance(), delta_undiscounted=0.5,
        mortality_effect_state=(
            MortalityEffectState.MORTALITY_EFFECT_ESTABLISHED))
    assert not r.headline_eligible


def test_the_aggregator_filters_by_the_gate_not_by_trust():
    good = LifeYearsResult(
        counterfactual_id="a", perspective=Perspective.HEALTHCARE_PAYER,
        time_horizon="lifetime", discount_rate=0.03,
        validation_status=ValidationStatus.VALIDATED_NUMERIC,
        provenance=_prov(), delta_undiscounted=0.5,
        mortality_effect_state=(
            MortalityEffectState.MORTALITY_EFFECT_ESTABLISHED))
    bad = LifeYearsResult(
        counterfactual_id="b", perspective=Perspective.HEALTHCARE_PAYER,
        time_horizon="lifetime", discount_rate=0.03,
        validation_status=ValidationStatus.MODEL_GAP, provenance=_prov(),
        mortality_effect_state=(
            MortalityEffectState.MORTALITY_EFFECT_NOT_ESTABLISHED))
    assert headline_only([good, bad]) == [good]


# ── PHASE 14 / SECTION 14: NMB is derived, never primary ─────────────

def _qaly(total=0.2):
    return QalyResult(
        counterfactual_id="x", perspective=Perspective.HEALTHCARE_PAYER,
        time_horizon="lifetime", discount_rate=0.03,
        validation_status=ValidationStatus.VALIDATED_NUMERIC,
        provenance=_prov(), delta_total=total)


def _cost(delta=1000.0):
    return IncrementalCostResult(
        counterfactual_id="x", perspective=Perspective.HEALTHCARE_PAYER,
        time_horizon="lifetime", discount_rate=0.03,
        validation_status=ValidationStatus.VALIDATED_NUMERIC,
        provenance=_prov(), delta=delta, price_year="2024")


@pytest.mark.parametrize("wtp", [50_000, 100_000, 150_000])
def test_wtp_moves_nmb_and_nothing_else(wtp):
    """PHASE 26. The single most important economic invariant."""
    q, c = _qaly(), _cost()
    nmb = net_monetary_benefit(q, c, wtp)
    assert nmb.value == pytest.approx(wtp * 0.2 - 1000.0)
    assert q.delta_total == 0.2 and c.delta == 1000.0
    curve = sv.survival_curve(50, "Male")
    assert sv.delta_life_years(curve, curve) == 0.0


def test_no_other_construct_may_wear_the_name_nmb():
    with pytest.raises(ValueError, match="wearing the name"):
        NetMonetaryBenefitResult(
            counterfactual_id="x", perspective=Perspective.HEALTHCARE_PAYER,
            time_horizon="lifetime", discount_rate=0.03,
            validation_status=ValidationStatus.VALIDATED_NUMERIC,
            provenance=_prov(), wtp=100_000, delta_qalys=0.2,
            delta_cost=1000.0, value=99_999.0)


def test_an_nmb_without_its_components_is_refused():
    with pytest.raises(ValueError, match="without both components"):
        NetMonetaryBenefitResult(
            counterfactual_id="x", perspective=Perspective.HEALTHCARE_PAYER,
            time_horizon="lifetime", discount_rate=0.03,
            validation_status=ValidationStatus.VALIDATED_NUMERIC,
            provenance=_prov(), wtp=100_000, value=19_000.0)


def test_mixing_perspectives_is_refused():
    q = _qaly()
    c = IncrementalCostResult(
        counterfactual_id="x", perspective=Perspective.SOCIETAL,
        time_horizon="lifetime", discount_rate=0.03,
        validation_status=ValidationStatus.VALIDATED_NUMERIC,
        provenance=_prov(), delta=1000.0, price_year="2024")
    with pytest.raises(ValueError, match="mixing perspectives"):
        net_monetary_benefit(q, c, 100_000)


def test_an_nmb_inherits_the_weaker_validation_of_its_parts():
    weak = QalyResult(
        counterfactual_id="x", perspective=Perspective.HEALTHCARE_PAYER,
        time_horizon="lifetime", discount_rate=0.03,
        validation_status=ValidationStatus.EVIDENCE_GAP, provenance=_prov(),
        delta_total=0.2)
    nmb = net_monetary_benefit(weak, _cost(), 100_000)
    assert nmb.validation_status is ValidationStatus.EVIDENCE_GAP
    assert not nmb.headline_eligible


def test_a_cost_without_a_price_year_cannot_be_headline():
    c = IncrementalCostResult(
        counterfactual_id="x", perspective=Perspective.HEALTHCARE_PAYER,
        time_horizon="lifetime", discount_rate=0.03,
        validation_status=ValidationStatus.VALIDATED_NUMERIC,
        provenance=_prov(), delta=-500.0)
    assert c.is_a_saving
    assert not c.headline_eligible


def test_the_sign_convention_is_one_direction_everywhere():
    assert _cost(-500.0).is_a_saving
    assert not _cost(500.0).is_a_saving


def test_a_qaly_decomposition_must_reconcile():
    with pytest.raises(ValueError, match="does not reconcile|does not sum"):
        QalyResult(
            counterfactual_id="x", perspective=Perspective.HEALTHCARE_PAYER,
            time_horizon="lifetime", discount_rate=0.03,
            validation_status=ValidationStatus.VALIDATED_NUMERIC,
            provenance=_prov(), delta_total=0.5, from_survival=0.2,
            from_morbidity=0.1, from_treatment_harm=-0.05)


def test_the_four_outputs_are_distinct_types():
    """Not aliases. A cost and a life-year must never be summable."""
    types = {LifeYearsResult, QalyResult, IncrementalCostResult,
             NetMonetaryBenefitResult}
    assert len(types) == 4
    assert not issubclass(LifeYearsResult, IncrementalCostResult)
    assert not issubclass(QalyResult, LifeYearsResult)


def test_an_interval_records_what_produced_it():
    i = Interval(low=-0.1, high=0.4, basis="PSA, 10k draws")
    assert i.spans_zero and i.basis
    with pytest.raises(ValueError, match="inverted"):
        Interval(low=1.0, high=0.0, basis="x")
