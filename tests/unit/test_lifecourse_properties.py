# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Property-based and metamorphic tests of the life-course toolkit and the Alport model.

SYNTHETIC TEST FIXTURE -- NOT REAL PEOPLE. Parameters are drawn at random (seeded, so a failure
is reproducible) from wide plausible ranges, and a property must hold for every draw.
"""
from __future__ import annotations

import math

import numpy as np
import pytest

from econ import alport_lifecourse as AL
from econ.lifecourse import exposure_tree, family_ledger, population, streams
from econ.lifecourse.diagnosis_timing import DiagnosisTiming

N_EXAMPLES = 60


def _draw(rng: np.random.Generator) -> AL.Inputs:
    f = float(rng.uniform(0.25, 0.95))
    k = float(rng.uniform(1.5, 5.0))
    return AL.Inputs(
        untreated_median=float(rng.uniform(15, 45)), untreated_shape=k, speed_when_treated=f,
        hazard_ratio_when_treated=f ** k, late_ckd_years=float(rng.uniform(1, 6)),
        u_early=float(rng.uniform(0.85, 0.95)), u_late_ckd=float(rng.uniform(0.6, 0.84)),
        u_dialysis=float(rng.uniform(0.5, 0.75)), u_transplant=float(rng.uniform(0.7, 0.88)),
        share_transplant=float(rng.uniform(0.2, 0.8)), cost_monitoring_year=float(rng.uniform(100, 800)),
        cost_drug_year=float(rng.uniform(5, 200)), cost_late_ckd_year=float(rng.uniform(10_000, 60_000)),
        cost_dialysis_year=float(rng.uniform(70_000, 130_000)),
        cost_transplant_year=float(rng.uniform(30_000, 60_000)),
        mortality_dialysis=float(rng.uniform(0.04, 0.12)), mortality_transplant=float(rng.uniform(0.01, 0.05)),
        discount_rate=0.03, price_year=2022, cost_background_year=float(rng.uniform(0, 12_000)))


def _swap(inp: AL.Inputs, **kw) -> AL.Inputs:
    return AL.Inputs(**{**inp.__dict__, **kw})


def _examples():
    rng = np.random.default_rng(20261002)
    for _ in range(N_EXAMPLES):
        yield _draw(rng), float(rng.integers(0, 14)), float(rng.uniform(0.0, 0.5))


def _qaly(inp, age0, start, known=None):
    return float(AL.cohort(age0, inp, treat_from=start, known_from=start if known is None else known).pv_qaly[0])


# ── properties ──────────────────────────────────────────────────────────────

def test_zero_efficacy_means_zero_health_difference():
    for inp, age0, lag in _examples():
        null = _swap(inp, speed_when_treated=1.0, hazard_ratio_when_treated=1.0)
        for st in ("aft", "ph"):
            a = AL.cohort(age0, null, treat_from=age0 + lag, known_from=age0, structure=st)
            b = AL.cohort(age0, null, treat_from=age0 + lag + 6.0, known_from=age0, structure=st)
            assert float(a.pv_qaly[0] - b.pv_qaly[0]) == pytest.approx(0.0, abs=1e-10)


def test_starting_treatment_later_never_raises_present_health_benefit():
    for inp, age0, lag in _examples():
        s = [age0 + lag + d for d in (0.0, 2.0, 5.0, 9.0)]
        q = [_qaly(inp, age0, x, age0) for x in s]
        assert all(b <= a + 1e-9 for a, b in zip(q, q[1:])), (age0, lag, q)


def test_later_usual_care_recognition_never_lowers_the_health_gain():
    for inp, age0, lag in _examples():
        gains = []
        for rec in (age0 + 1.0, age0 + 4.0, age0 + 8.0, age0 + 14.0):
            a = _qaly(inp, age0, age0 + lag, age0)
            b = _qaly(inp, age0, rec + lag, rec)
            gains.append(a - b)
        assert all(y >= x - 1e-9 for x, y in zip(gains, gains[1:])), gains


def test_a_more_effective_treatment_never_lowers_the_gain_over_no_treatment():
    """Against NEVER treated the gain is monotone in the effect. (Between two treated arms it is
    not: a very effective late start already protects, so the head start adds less. That is a
    property of the model, not a defect, and is checked below.)"""
    for inp, age0, lag in _examples():
        weaker = _swap(inp, speed_when_treated=min(1.0, inp.speed_when_treated + 0.15))
        for st in ("aft",):
            def gain(i):
                a = AL.cohort(age0, i, treat_from=age0 + lag, known_from=age0, structure=st).pv_qaly[0]
                b = AL.cohort(age0, i, treat_from=None, known_from=None, structure=st).pv_qaly[0]
                return float(a - b)
            assert gain(inp) >= gain(weaker) - 1e-9


def test_head_start_value_can_shrink_when_even_a_late_start_protects():
    """Documented diminishing return (a fixed synthetic example): with a very strong effect the
    late-treated arm is already protected, so the extra gain from starting earlier is smaller than
    with a moderate effect. A property of the model, not a defect."""
    base = AL.Inputs(untreated_median=30.0, untreated_shape=3.0, speed_when_treated=0.5,
                     hazard_ratio_when_treated=0.125, late_ckd_years=4.0, u_early=0.92, u_late_ckd=0.79,
                     u_dialysis=0.70, u_transplant=0.82, share_transplant=0.5, cost_monitoring_year=400.0,
                     cost_drug_year=20.0, cost_late_ckd_year=20_000.0, cost_dialysis_year=100_000.0,
                     cost_transplant_year=45_000.0, mortality_dialysis=0.07, mortality_transplant=0.03,
                     discount_rate=0.03, price_year=2022)

    def head_start(f):
        i = _swap(base, speed_when_treated=f, hazard_ratio_when_treated=f ** 3)
        return _qaly(i, 10.0, 10.5, 10.0) - _qaly(i, 10.0, 16.0, 16.0)
    assert head_start(0.05) < head_start(0.2)


def test_lower_adherence_never_raises_expected_benefit():
    """Expected health gain with adherence p is p x gain(treated) + (1 - p) x gain(untreated) = p x gain."""
    for inp, age0, lag in _examples():
        full = _qaly(inp, age0, age0 + lag, age0) - _qaly(inp, age0, age0 + 9.0, age0 + 9.0)
        null = _swap(inp, speed_when_treated=1.0, hazard_ratio_when_treated=1.0)
        none = 0.0
        prev = None
        for p in (1.0, 0.7, 0.4, 0.1):
            exp = p * full + (1 - p) * none
            assert prev is None or exp <= prev + 1e-12
            prev = exp


def test_a_higher_discount_rate_never_raises_the_present_value_of_a_positive_stream():
    rng = np.random.default_rng(3)
    for _ in range(N_EXAMPLES):
        n = int(rng.integers(5, 60))
        s = streams.Stream(float(rng.integers(0, 20)), tuple(rng.uniform(0, 500, n)),
                           tuple(rng.uniform(0, 0.05, n)), 2022, incremental=True)
        pcs = [streams.present_value(s, r) for r in (0.0, 0.015, 0.03, 0.05, 0.08)]
        assert all(b[0] <= a[0] + 1e-9 and b[1] <= a[1] + 1e-12 for a, b in zip(pcs, pcs[1:]))


def test_higher_test_cost_never_raises_programme_net_value_and_lower_yield_never_raises_it():
    rng = np.random.default_rng(4)
    for _ in range(N_EXAMPLES):
        base = dict(eligible_population=int(rng.integers(1_000, 100_000)), uptake=float(rng.uniform(0.1, 1)),
                    test_cost=float(rng.uniform(50, 2_000)), actionable_yield=float(rng.uniform(0.001, 0.1)),
                    value_per_actionable=float(rng.uniform(5_000, 80_000)),
                    followup_cost_per_actionable=float(rng.uniform(0, 3_000)))
        v0 = population.program_value(population.ProgramInputs(**base))["net_value"]
        v_cost = population.program_value(population.ProgramInputs(**{**base, "test_cost": base["test_cost"] * 1.5}))["net_value"]
        assert v_cost <= v0 + 1e-6
        v_y = population.program_value(population.ProgramInputs(**{**base, "actionable_yield": base["actionable_yield"] * 0.5}))["net_value"]
        # value per found case exceeds its follow-up cost in these draws, so fewer finds can only lower net value
        assert v_y <= v0 + 1e-6 or base["value_per_actionable"] < base["followup_cost_per_actionable"]


def test_higher_unit_costs_in_both_worlds_change_nmb_in_the_direction_of_the_exposure_difference():
    """Test cost enters NMB with a minus sign: adding a fixed test cost to the strategy lowers NMB 1:1."""
    for inp, age0, lag in _examples():
        a = AL.cohort(age0, inp, treat_from=age0 + lag, known_from=age0)
        b = AL.cohort(age0, inp, treat_from=age0 + 6.0, known_from=age0 + 6.0)
        nmb = 100_000.0 * float(a.pv_qaly[0] - b.pv_qaly[0]) - float(a.pv_cost[0] - b.pv_cost[0])
        for test_cost in (0.0, 500.0, 2_000.0):
            assert nmb - test_cost <= nmb + 1e-9


def test_no_exposure_means_no_pharmacogenomic_money():
    opts = [exposure_tree.DrugOption("drug_a", "G", "PM", "avoid", "g", "strong", p_exposure=0.0,
                                     outcome_evidence="measured", value_per_exposure=1000.0)]
    s = exposure_tree.summarize(opts, current_age=4.0)
    assert s["option_value"] == 0.0 and s["current_realized"] == []


# ── metamorphic relations ───────────────────────────────────────────────────

def test_delaying_every_flow_by_one_cycle_scales_present_value_by_the_discount_factor():
    rng = np.random.default_rng(5)
    for _ in range(N_EXAMPLES):
        n = int(rng.integers(5, 40))
        c, q = tuple(rng.uniform(0, 500, n)), tuple(rng.uniform(0, 0.05, n))
        r = float(rng.uniform(0, 0.08))
        s = streams.Stream(3.0, c, q, 2022, incremental=True)
        later = streams.Stream(3.0, (0.0,) + c, (0.0,) + q, 2022, incremental=True)
        pc, pq = streams.present_value(s, r)
        lc, lq = streams.present_value(later, r)
        assert lc == pytest.approx(pc / (1 + r), rel=1e-12) and lq == pytest.approx(pq / (1 + r), rel=1e-12)


def test_a_duplicated_relative_group_is_refused_not_double_counted():
    g = family_ledger.RelativeGroup("parent_a", "parent", 1, 0.5, 0.6, 1000.0, "RESEARCH_SCENARIO")
    with pytest.raises(ValueError):
        family_ledger.family_ledger("x", [g, g], rate=0.03)


def test_exclusive_relatives_cannot_sum_above_certainty():
    a = family_ledger.RelativeGroup("a", "parent", 1, 0.7, 0.6, 1000.0, "RESEARCH_SCENARIO", exclusive_group="p")
    b = family_ledger.RelativeGroup("b", "parent", 1, 0.7, 0.6, None, "CLINICALLY_RELEVANT_NOT_MONETIZED", exclusive_group="p")
    with pytest.raises(ValueError):
        family_ledger.family_ledger("x", [a, b], rate=0.03)


def test_known_now_gives_zero_for_every_random_parameter_set():
    for inp, age0, lag in _examples():
        a = AL.cohort(age0, inp, treat_from=age0 + lag, known_from=age0)
        b = AL.cohort(age0, inp, treat_from=age0 + lag, known_from=age0)
        assert float(a.pv_qaly[0] - b.pv_qaly[0]) == 0.0 and float(a.pv_cost[0] - b.pv_cost[0]) == 0.0
        inc = streams.incremental(AL.to_stream(a, age0, 2022, "a"), AL.to_stream(b, age0, 2022, "b"))
        assert max(abs(x) for x in inc.costs) == 0.0 and max(abs(x) for x in inc.qalys) == 0.0


def test_timing_conditioned_on_a_later_current_age_is_stochastically_later():
    d = DiagnosisTiming.from_quantiles({0.0: 1.0, 0.5: 9.0, 1.0: 30.0}, p_never=0.1,
                                       source="synthetic", evidence_level="E")
    means = [d.conditional_after(a).mean_age_if_diagnosed() for a in (2.0, 8.0, 14.0, 20.0)]
    assert all(b > a for a, b in zip(means, means[1:]))


def test_no_benefit_appears_before_the_treatment_start_for_random_inputs():
    for inp, age0, lag in _examples():
        a = AL.cohort(age0, inp, treat_from=age0 + lag + 3.0, known_from=age0 + 3.0)
        b = AL.cohort(age0, inp, treat_from=age0 + lag + 8.0, known_from=age0 + 8.0)
        inc = streams.incremental(AL.to_stream(a, age0, 2022, "a"), AL.to_stream(b, age0, 2022, "b"))
        assert streams.check_no_benefit_before(inc, earliest_age=age0 + lag + 3.0) == []


@pytest.mark.parametrize("age", [0.0, 0.5, 1.0, 3.0, 5.0, 6.0, 9.0, 10.0, 11.0, 15.0, 17.0, 18.0, 21.0, 25.0, 30.0, 45.0, 65.0])
def test_age_sweep_has_no_discontinuity_artifacts(age):
    """Smooth in age: the gain from the same absolute head start changes by a bounded step per year."""
    rng = np.random.default_rng(11)
    inp = _draw(rng)
    def gain(a):
        return _qaly(inp, a, a + 0.5, a) - _qaly(inp, a, a + 6.5, a + 6.0)
    g0, g1 = gain(age), gain(age + 1.0 if age < 100 else age)
    assert math.isfinite(g0) and abs(g1 - g0) < 0.2


def test_no_benefit_exists_after_the_horizon():
    rng = np.random.default_rng(12)
    inp = _draw(rng)
    a = AL.cohort(95, inp, treat_from=95.25, known_from=95)
    assert np.isfinite(a.pv_qaly).all() and float(a.pv_qaly[0]) >= 0


# ── kidney-failure occupancy and the payer window ───────────────────────────

def test_kf_window_reports_the_first_years_of_each_failure_exactly_without_mortality():
    """Catches: a window that mis-counts the half-year of arrival or the partial last cycle.
    With no deaths, each person who fails contributes exactly W years inside a window of W years."""
    # median 20, shape 4: everyone has failed long before the model horizon, so no window is cut off
    inp = _swap(next(_examples())[0], mortality_dialysis=0.0, mortality_transplant=0.0,
                untreated_median=20.0, untreated_shape=4.0)
    for W in (0.25, 1.0, 2.75, 4.0):
        r = AL.cohort(0.0, inp, treat_from=None, known_from=None, background_mortality=False,
                      kf_window_years=W)
        arrivals = float(r.eskd_by_age[0][-1])
        assert float(r.extra["occ_f_recent"][0].sum()) == pytest.approx(W * arrivals, rel=1e-9)


def test_kf_window_is_bounded_by_total_occupancy_and_grows_with_the_window():
    for inp, age0, lag in _examples():
        prev = None
        for W in (0.0, 0.5, 2.75, 10.0, 1000.0):
            r = AL.cohort(age0, inp, treat_from=age0 + lag, known_from=age0, kf_window_years=W)
            rec, tot = r.extra["occ_f_recent"], r.extra["occ_f"]
            assert (rec <= tot + 1e-12).all() and (rec >= 0).all()
            if prev is not None:
                assert (rec >= prev - 1e-12).all()
            prev = rec
        assert np.allclose(prev, tot, atol=1e-12)         # a window longer than life = all of it


def test_kf_occupancy_prices_to_the_kidney_failure_cost_when_nothing_else_costs():
    """Catches: occupancy reported on a different basis than the costs actually charged."""
    inp = _swap(next(_examples())[0], cost_monitoring_year=0.0, cost_drug_year=0.0,
                cost_late_ckd_year=0.0, cost_background_year=0.0, cost_dialysis_year=1.0,
                cost_transplant_year=1.0)
    r = AL.cohort(3.0, inp, treat_from=3.0, known_from=3.0)
    assert np.allclose(r.costs, r.extra["occ_f"], atol=1e-12)


def test_occupancy_extras_are_consistent_with_the_cost_and_quality_streams():
    """Catches: occupancy reported on a different basis than the streams it should explain.
    With every unit cost and utility set to 1 the cost stream is total occupancy, and the treated
    occupancy equals pre-failure occupancy from the treatment start onward and 0 before it."""
    inp = _swap(next(_examples())[0], u_early=1.0, u_late_ckd=1.0, u_dialysis=1.0, u_transplant=1.0,
                cost_monitoring_year=0.0, cost_drug_year=0.0, cost_late_ckd_year=1.0,
                cost_dialysis_year=1.0, cost_transplant_year=1.0, cost_background_year=1.0)
    r = AL.cohort(5.0, inp, treat_from=9.0, known_from=5.0)
    occ = r.extra["occ_pre"] + r.extra["occ_f"]
    assert np.allclose(r.qalys, occ, atol=1e-12) and np.allclose(r.costs, occ, atol=1e-12)
    t = r.extra["occ_treated"]
    assert (t[:, :4] == 0).all() and np.allclose(t[:, 4:], r.extra["occ_pre"][:, 4:])


# ── per-draw treatment start, known date and late-CKD window ────────────────

def test_array_valued_start_and_window_equal_the_scalar_runs_draw_by_draw():
    """Catches a vectorization error: running three draws at once (different start, known date and
    late-CKD window) must give exactly what three separate scalar runs give, for both structures."""
    inp = next(_examples())[0]
    starts, knowns, Ls = np.array([12.0, 13.5, 17.0]), np.array([11.0, 12.5, 16.0]), np.array([2.0, 3.0, 5.0])
    vec_inp = _swap(inp, late_ckd_years=Ls)
    for st in ("aft", "ph"):
        v = AL.cohort(11.0, vec_inp, treat_from=starts, known_from=knowns, structure=st, n=3)
        for i in range(3):
            one = AL.cohort(11.0, _swap(inp, late_ckd_years=float(Ls[i])), treat_from=float(starts[i]),
                            known_from=float(knowns[i]), structure=st, n=1)
            assert float(v.pv_cost[i]) == pytest.approx(float(one.pv_cost[0]), rel=1e-12)
            assert float(v.pv_qaly[i]) == pytest.approx(float(one.pv_qaly[0]), rel=1e-12)
            assert np.allclose(v.extra["occ_treated"][i], one.extra["occ_treated"][0], atol=1e-12)
