# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""econ.alport_lifecourse: invariants and an independent re-implementation.

SYNTHETIC TEST FIXTURE -- NOT A REAL PERSON. The inputs below are invented
round numbers chosen to exercise the engine, not the sourced model values.
"""
from __future__ import annotations

import math

import numpy as np
import pytest

from econ import alport_lifecourse as AL
from econ.lifecourse import streams
from econ.lifecourse.diagnosis_timing import DiagnosisTiming

SYN = AL.Inputs(untreated_median=25.0, untreated_shape=3.0, speed_when_treated=0.6,
                hazard_ratio_when_treated=0.6 ** 3, late_ckd_years=4.0,
                u_early=0.92, u_late_ckd=0.79, u_dialysis=0.70, u_transplant=0.82,
                share_transplant=0.5, cost_monitoring_year=400.0, cost_drug_year=20.0,
                cost_late_ckd_year=20_000.0, cost_dialysis_year=100_000.0,
                cost_transplant_year=45_000.0, mortality_dialysis=0.07,
                mortality_transplant=0.03, discount_rate=0.03, price_year=2022)


def _inp(**kw):
    return AL.Inputs(**{**SYN.__dict__, **kw})


def _pt(age):
    return DiagnosisTiming.point(age, source="synthetic", evidence_level="E")


def test_no_treatment_effect_gives_no_health_difference():
    v = AL.incremental_value(6, _inp(speed_when_treated=1.0, hazard_ratio_when_treated=1.0),
                             _pt(12), lag=0.0)
    assert float(v["dqaly"][0]) == pytest.approx(0.0, abs=1e-12)
    assert float(v["dcost"][0]) > 0          # earlier monitoring and drug only cost money


def test_identical_worlds_give_zero_increment():
    a = AL.cohort(6, SYN, treat_from=6.0, known_from=6.0)
    b = AL.world_b(6, SYN, _pt(6.0), lag=0.0)
    assert float(a.pv_qaly[0] - b.pv_qaly[0]) == pytest.approx(0.0, abs=1e-12)
    assert float(a.pv_cost[0] - b.pv_cost[0]) == pytest.approx(0.0, abs=1e-9)


@pytest.mark.parametrize("structure", ["aft", "ph"])
def test_no_health_difference_before_treatment_diverges(structure):
    a = AL.world_a(5, SYN, lag=1.0, structure=structure)
    b = AL.world_b(5, SYN, _pt(11), lag=1.0, structure=structure)
    inc = streams.incremental(AL.to_stream(a, 5, 2022, "A"), AL.to_stream(b, 5, 2022, "B"))
    # treatment in World A starts at 6: no QALY change in the cycle [5, 6)
    assert abs(inc.qalys[0]) < 1e-12
    assert streams.check_no_benefit_before(inc, earliest_age=6.0) == []


def test_earlier_start_is_worth_more_under_both_structures():
    for structure in ("aft", "ph"):
        vals = [float(AL.incremental_value(5, SYN, _pt(t), lag=0.0, structure=structure)["nmb"][0])
                for t in (7, 10, 14)]
        assert 0 < vals[0] < vals[1] < vals[2]


def test_ph_gain_is_the_hazard_avoided_between_the_two_starts():
    """PH identity: after the later start, the cumulative hazards differ by
    exactly (1 - HR) * (H(s_B) - H(s_A)), so the failure-free probabilities
    differ by that factor at every later age. Neither structure bounds the
    other in general; this checks PH on its own terms."""
    hr = float(SYN.hazard_ratio_when_treated)
    lam = SYN.untreated_median / math.log(2) ** (1 / SYN.untreated_shape)

    def H(t):
        return (t / lam) ** SYN.untreated_shape
    nobg = dict(background_mortality=False)
    a = AL.cohort(5, SYN, treat_from=6.0, known_from=6.0, structure="ph", **nobg)
    b = AL.cohort(5, SYN, treat_from=14.0, known_from=14.0, structure="ph", **nobg)
    # failure-free at age 30 (end of cycle index 24), no deaths before failure
    fa, fb = 1 - a.eskd_by_age[0, 24], 1 - b.eskd_by_age[0, 24]
    assert math.log(fa / fb) == pytest.approx((1 - hr) * (H(14.0) - H(6.0)), rel=1e-9)


def test_harm_gives_negative_value():
    v = AL.incremental_value(5, _inp(speed_when_treated=1.4, hazard_ratio_when_treated=1.4 ** 3),
                             _pt(12), lag=0.0)
    assert float(v["nmb"][0]) < 0


def test_aft_failure_curve_matches_the_analytic_transform():
    s0, age0 = 6.0, 5
    res = AL.cohort(age0, SYN, treat_from=s0, known_from=s0, background_mortality=False)
    k, m, f = 3.0, 25.0, 0.6
    lam = m / math.log(2) ** (1 / k)
    H = lambda t: (max(t, 0) / lam) ** k               # noqa: E731
    Hc = lambda t: H(t) if t <= s0 else H(s0 + (t - s0) * f)  # noqa: E731
    for i, x in enumerate(range(age0 + 1, age0 + 40)):
        expect = 1 - math.exp(-(Hc(x) - Hc(age0)))
        assert float(res.eskd_by_age[0, i]) == pytest.approx(expect, abs=1e-9)


def _reference(age0, treat_from, known_from, p, r=0.03):
    """An independent scalar implementation of the same specification."""
    mx = AL.male_mortality()
    lam = p.untreated_median / math.log(2) ** (1 / p.untreated_shape)

    def H(t):
        return (max(t, 0.0) / lam) ** p.untreated_shape

    def tau(t):
        if treat_from is None or t <= treat_from:
            return t
        return treat_from + (t - treat_from) * p.speed_when_treated

    def Hc(t):
        return H(tau(t))

    w = p.share_transplant
    uf = w * p.u_transplant + (1 - w) * p.u_dialysis
    cf = w * p.cost_transplant_year + (1 - w) * p.cost_dialysis_year
    mf = w * p.mortality_transplant + (1 - w) * p.mortality_dialysis
    pre, post, q, c = 1.0, 0.0, 0.0, 0.0
    for i, a in enumerate(range(int(age0), 100)):
        pf = 1 - math.exp(-(Hc(a + 1) - Hc(a)))
        pl = 1 - math.exp(-(H(tau(a) + p.late_ckd_years) - H(tau(a))))
        mpre = 1 - math.exp(-mx[a])
        mpost = 1 - math.exp(-max(mf, mx[a]))
        npre = pre * (1 - mpre) * (1 - pf)
        npost = post * (1 - mpost) + pre * (1 - mpre) * pf
        op, of = (pre + npre) / 2, (post + npost) / 2
        known = known_from is not None and a + 0.5 >= known_from
        treated = treat_from is not None and a + 0.5 >= treat_from
        cpre = (p.cost_monitoring_year if known else 0) + (p.cost_drug_year if treated else 0) \
            + p.cost_late_ckd_year * pl + p.cost_background_year * (1 - pl)
        upre = p.u_early * (1 - pl) + p.u_late_ckd * pl
        d = (1 + r) ** -(i + 0.5)
        q += d * (op * upre + of * uf)
        c += d * (op * cpre + of * cf)
        pre, post = npre, npost
    return q, c


@pytest.mark.parametrize("age0,start", [(0, 3.0), (3, 3.5), (9, 9.0), (11, 20.0), (17, None)])
def test_engine_matches_the_independent_reference(age0, start):
    res = AL.cohort(age0, SYN, treat_from=start, known_from=start)
    q, c = _reference(age0, start, start, SYN)
    assert float(res.pv_qaly[0]) == pytest.approx(q, rel=1e-10)
    assert float(res.pv_cost[0]) == pytest.approx(c, rel=1e-10)


def test_vectorised_draws_equal_one_at_a_time_runs():
    fs = np.array([0.5, 0.8, 1.0, 1.3])
    many = AL.incremental_value(6, _inp(speed_when_treated=fs, hazard_ratio_when_treated=fs ** 3),
                                _pt(12), lag=0.5)
    for i, f in enumerate(fs):
        one = AL.incremental_value(6, _inp(speed_when_treated=float(f),
                                           hazard_ratio_when_treated=float(f) ** 3),
                                   _pt(12), lag=0.5)
        assert float(many["nmb"][i]) == pytest.approx(float(one["nmb"][0]), rel=1e-12)


def test_diagnosis_before_the_current_age_is_impossible():
    d = DiagnosisTiming((4.0, 9.0), (0.5, 0.5), 0.0, "synthetic", "E")
    v = AL.incremental_value(6, SYN, d, lag=0.0)
    assert v["world_b"].extra["timing_mean_age"] == pytest.approx(9.0)


def test_never_diagnosed_mass_is_untreated_until_failure():
    never = AL.incremental_value(6, SYN, DiagnosisTiming.never(source="s", evidence_level="E"),
                                 lag=0.0)
    late = AL.incremental_value(6, SYN, _pt(30), lag=0.0)
    assert float(never["nmb"][0]) > float(late["nmb"][0]) > 0


@pytest.mark.parametrize("age", [0, 1, 3, 6, 9, 11, 17])
def test_runs_from_infancy_without_negative_ages_or_nan(age):
    v = AL.incremental_value(age, SYN, _pt(age + 6), lag=0.5)
    assert np.isfinite(v["nmb"]).all()


def test_calibration_helpers():
    assert AL.speed_from_progression_hr(0.51, 3.0) == pytest.approx(0.51 ** (1 / 3))
    f = AL.speed_from_registry_medians(22.0, 40.0, 10.0)
    assert 10 + (22 - 10) / f == pytest.approx(40.0)
    with pytest.raises(ValueError):
        AL.speed_from_registry_medians(22.0, 40.0, 25.0)


def test_background_cost_matches_the_reference_and_cancels_without_an_effect():
    p = _inp(cost_background_year=9_000.0)
    res = AL.cohort(11, p, treat_from=13.0, known_from=13.0)
    q, c = _reference(11, 13.0, 13.0, p)
    assert float(res.pv_cost[0]) == pytest.approx(c, rel=1e-10)
    # same survival in both worlds -> the background cost cancels exactly
    null = _inp(cost_background_year=9_000.0, speed_when_treated=1.0,
                hazard_ratio_when_treated=1.0)
    a = AL.cohort(11, null, treat_from=11.0, known_from=11.0)
    b = AL.cohort(11, null, treat_from=15.0, known_from=11.0)
    assert float(a.pv_cost[0] - b.pv_cost[0]) == pytest.approx(
        float(_reference(11, 11.0, 11.0, null)[1] - _reference(11, 15.0, 11.0, null)[1]), abs=1e-6)


def test_background_cost_lowers_the_saving_from_delayed_failure():
    with_bg = AL.incremental_value(11, _inp(cost_background_year=9_000.0), _pt(16), lag=0.5)
    without = AL.incremental_value(11, _inp(), _pt(16), lag=0.5)
    assert float(with_bg["dcost"][0]) > float(without["dcost"][0])
    assert float(with_bg["dqaly"][0]) == pytest.approx(float(without["dqaly"][0]), rel=1e-12)


@pytest.mark.parametrize("age", [0, 1, 2, 5, 7, 8, 12, 17, 18, 25, 45, 65])
def test_age_transitions_finite_and_identical_worlds_zero(age):
    """Across the ages the brief lists: finite results, identical worlds give
    exactly zero, and an earlier start never loses health under AFT."""
    a = AL.cohort(age, SYN, treat_from=age + 0.5, known_from=age)
    b = AL.cohort(age, SYN, treat_from=age + 0.5, known_from=age)
    assert np.isfinite(a.pv_qaly).all() and np.isfinite(a.pv_cost).all()
    assert float(a.pv_qaly[0] - b.pv_qaly[0]) == 0.0 and float(a.pv_cost[0] - b.pv_cost[0]) == 0.0
    later = AL.cohort(age, SYN, treat_from=age + 5.0, known_from=age + 5.0)
    assert float(a.pv_qaly[0]) >= float(later.pv_qaly[0]) - 1e-12


# ── delayed onset (a sensitivity for the childhood tail) ─────────────────────

def _free(**kw):
    """Untreated, no competing deaths: the failure curve itself."""
    return AL.cohort(0, _inp(**kw), treat_from=None, known_from=None, background_mortality=False)


def test_a_delayed_onset_allows_no_failure_before_the_delay_and_keeps_the_median():
    """Catches a delay that leaks failure before its age, or one that moves the median (the sensitivity must change
    only the childhood mass)."""
    plain = _free(untreated_median=24.0, hazard_delay=0.0)
    late = _free(untreated_median=24.0, hazard_delay=8.0)
    assert float(late.eskd_by_age[0, 7]) == 0.0                   # cycle ending at age 8
    assert float(late.eskd_by_age[0, 8]) > 0.0
    assert float(plain.eskd_by_age[0, 7]) > 0.0
    assert float(late.eskd_by_age[0, 23]) == pytest.approx(0.5, abs=1e-9)    # median kept
    assert float(plain.eskd_by_age[0, 23]) == pytest.approx(0.5, abs=1e-9)
    # same median, same shape, mass moved out of childhood: more failure just after the median
    assert float(late.eskd_by_age[0, 28]) > float(plain.eskd_by_age[0, 28])


def test_a_delay_of_zero_is_the_plain_weibull_and_a_delay_at_the_median_is_refused():
    a, b = _free(), _free(hazard_delay=0.0)
    assert np.array_equal(a.eskd_by_age, b.eskd_by_age)
    with pytest.raises(ValueError):
        _free(hazard_delay=25.0)                                   # the synthetic median is 25
    with pytest.raises(ValueError):
        _free(hazard_delay=-1.0)


def test_treatment_before_the_delay_pushes_the_onset_later_under_the_progression_clock():
    """Under AFT the whole progression clock runs slower once treated, so the first possible failure moves
    from the delay d to s + (d - s) / f. Catches a delay that ignores the treatment clock."""
    d, s, f = 10.0, 4.0, 0.5
    inp = _inp(untreated_median=30.0, hazard_delay=d, speed_when_treated=f, hazard_ratio_when_treated=f ** 3)
    r = AL.cohort(0, inp, treat_from=s, known_from=s, background_mortality=False)
    onset = s + (d - s) / f                                          # 16
    assert float(r.eskd_by_age[0, int(onset) - 1]) == 0.0
    assert float(r.eskd_by_age[0, int(onset)]) > 0.0


# ── truncation (the other way to remove the childhood tail) and the late-CKD window ──────────────────────────

def test_truncation_removes_the_early_mass_and_leaves_the_later_hazard_unchanged():
    """Conditioning on no failure before t0: no failure before t0 and, after it, the plain Weibull's hazard exactly, so
    S_cut(x) = S_plain(x) / S_plain(t0). Catches a truncation that behaves like a delay (it would keep the median and raise
    the later hazard) or one that leaves early failure in."""
    t0 = 10.0
    plain = _free(untreated_median=24.0)
    cut = _free(untreated_median=24.0, hazard_truncation=t0)
    assert float(cut.eskd_by_age[0, 9]) == 0.0                         # cycle ending at age 10
    assert float(cut.eskd_by_age[0, 10]) > 0.0
    s_plain = lambda i: 1.0 - float(plain.eskd_by_age[0, i])
    for i in (14, 19, 23, 30, 40):
        assert 1.0 - float(cut.eskd_by_age[0, i]) == pytest.approx(s_plain(i) / s_plain(9), rel=1e-9)
    assert float(cut.eskd_by_age[0, 23]) < 0.5                         # the median moves later (a delay keeps it)


def test_a_truncation_of_zero_is_the_plain_weibull_and_bad_settings_are_refused():
    a, b = _free(), _free(hazard_truncation=0.0)
    assert np.array_equal(a.eskd_by_age, b.eskd_by_age)
    with pytest.raises(ValueError):
        _free(hazard_truncation=25.0)                                  # the synthetic median is 25
    with pytest.raises(ValueError):
        _free(hazard_truncation=-1.0)
    with pytest.raises(ValueError):
        _free(hazard_delay=5.0, hazard_truncation=5.0)                 # alternatives, not a combination


def test_a_truncation_at_or_before_the_start_age_changes_nothing():
    """Everyone modeled is failure-free at the start age and conditioning removes only earlier mass, so a truncation age at or
    below the start age leaves the cohort as it was. Catches a truncation that rescales the later hazard."""
    plain = AL.cohort(11, SYN, treat_from=11.0, known_from=11.0)
    cut = AL.cohort(11, _inp(hazard_truncation=5.0), treat_from=11.0, known_from=11.0)
    assert np.allclose(plain.costs, cut.costs, rtol=1e-12, atol=1e-9)
    assert np.allclose(plain.qalys, cut.qalys, rtol=1e-12, atol=1e-12)
    later = AL.cohort(11, _inp(hazard_truncation=15.0), treat_from=11.0, known_from=11.0)
    assert not np.allclose(plain.costs, later.costs)                    # a truncation after the start age does bite


def test_treatment_before_the_truncation_age_pushes_the_first_failure_later():
    """Same progression-clock rule as the delayed onset: the first possible failure moves from t0 to s + (t0 - s) / f."""
    t0, s, f = 10.0, 4.0, 0.5
    inp = _inp(untreated_median=30.0, hazard_truncation=t0, speed_when_treated=f, hazard_ratio_when_treated=f ** 3)
    r = AL.cohort(0, inp, treat_from=s, known_from=s, background_mortality=False)
    onset = s + (t0 - s) / f                                          # 16
    assert float(r.eskd_by_age[0, int(onset) - 1]) == 0.0
    assert float(r.eskd_by_age[0, int(onset)]) > 0.0


@pytest.mark.parametrize("structure", ["aft", "ph"])
@pytest.mark.parametrize("option", ["hazard_delay", "hazard_truncation"])
def test_nobody_is_in_late_ckd_while_no_failure_can_happen_within_the_window(option, structure):
    """Late CKD is the last L years before failure, so when no failure is possible before age d nobody is in late CKD at an age a
    with a + L <= d. Every cost except late-CKD care is zeroed so this reads that occupancy directly. Catches a late-CKD window that
    ignores the delay or the truncation (the failure curve itself would still be right)."""
    d, L = 10.0, 4.0
    zero = dict(cost_monitoring_year=0.0, cost_drug_year=0.0, cost_dialysis_year=0.0, cost_transplant_year=0.0)
    inp = _inp(untreated_median=25.0, late_ckd_years=L, cost_late_ckd_year=1000.0, **zero, **{option: d})
    r = AL.cohort(0, inp, treat_from=None, known_from=None, structure=structure, background_mortality=False)
    assert np.all(r.costs[0, :int(d - L) + 1] == 0.0)                  # cycles starting at ages 0..6: a + L <= 10
    assert float(r.costs[0, int(d - L) + 1]) > 0.0
    plain = AL.cohort(0, _inp(untreated_median=25.0, late_ckd_years=L, cost_late_ckd_year=1000.0, **zero),
                      treat_from=None, known_from=None, structure=structure, background_mortality=False)
    assert float(plain.costs[0, 0]) > 0.0                               # the plain curve has late CKD from the start


@pytest.mark.parametrize("structure", ["aft", "ph"])
def test_a_very_long_effect_duration_is_the_lifelong_default(structure):
    a = AL.cohort(5, SYN, treat_from=5.5, known_from=5.0, structure=structure)
    b = AL.cohort(5, _inp(effect_years=1e9), treat_from=5.5, known_from=5.0, structure=structure)
    assert np.array_equal(a.eskd_by_age, b.eskd_by_age)
    assert float(a.pv_qaly[0]) == float(b.pv_qaly[0]) and float(a.pv_cost[0]) == float(b.pv_cost[0])


@pytest.mark.parametrize("bad", [0.0, -1.0, float("nan")])
def test_a_non_positive_effect_duration_is_refused(bad):
    with pytest.raises(ValueError):
        AL.cohort(5, _inp(effect_years=bad), treat_from=5.0, known_from=5.0)


@pytest.mark.parametrize("structure", ["aft", "ph"])
def test_a_limited_effect_follows_the_closed_form_cumulative_hazard(structure):
    # without background death the cumulative chance of failure is 1 - exp(-(Hc(t) - Hc(a0))), with Hc written out by hand
    s, D, a0 = 6.0, 6.0, 5
    lam = 25.0 / math.log(2.0) ** (1 / 3.0)
    H = lambda x: (max(x, 0.0) / lam) ** 3.0
    f, hr = 0.6, 0.6 ** 3

    def Hc(t):
        if t <= s:
            return H(t)
        if structure == "aft":
            dt = t - s
            return H(s + f * min(dt, D) + max(dt - D, 0.0))
        e = min(t, s + D)
        return H(s) + hr * (H(e) - H(s)) + (H(t) - H(e))
    r = AL.cohort(a0, _inp(effect_years=D), treat_from=s, known_from=s, structure=structure, background_mortality=False)
    for i in (0, 5, 10, 20, 40):
        expected = 1.0 - math.exp(-(Hc(a0 + i + 1) - Hc(a0)))
        assert float(r.eskd_by_age[0, i]) == pytest.approx(expected, rel=1e-9, abs=1e-12)


@pytest.mark.parametrize("structure", ["aft", "ph"])
def test_after_the_effect_ends_the_hazard_is_historical_again(structure):
    # once both effects have ended the treated cohort's hazard per year is the historical one at the shifted (AFT) or same (PH) age
    D = 4.0
    t = AL.cohort(5, _inp(effect_years=D), treat_from=5.0, known_from=5.0, structure=structure, background_mortality=False)
    u = AL.cohort(5, SYN, treat_from=None, known_from=None, structure=structure, background_mortality=False)
    life = AL.cohort(5, SYN, treat_from=5.0, known_from=5.0, structure=structure, background_mortality=False)
    # with a limited effect, failure is more likely than with a lifelong one, and less likely than with none
    for i in (10, 20, 30):
        assert float(life.eskd_by_age[0, i]) < float(t.eskd_by_age[0, i]) < float(u.eskd_by_age[0, i])


def test_a_shorter_effect_is_worth_less_from_an_earlier_start():
    vals = [float(AL.incremental_value(5, _inp(effect_years=D), _pt(11), lag=0.0)["nmb"][0]) for D in (2.0, 6.0, 15.0, math.inf)]
    assert vals == sorted(vals) and vals[0] < vals[-1]


@pytest.mark.parametrize("structure", ["aft", "ph"])
def test_late_ckd_under_a_limited_effect_follows_the_stated_convention(structure):
    # utility 1 before late CKD and 0 after: a cycle's QALY over its pre-failure occupancy is 1 - P(late CKD) at the cycle start
    s, D, a0, L = 6.0, 6.0, 5, 4.0
    inp = _inp(effect_years=D, u_early=1.0, u_late_ckd=0.0, u_dialysis=0.0, u_transplant=0.0)
    r = AL.cohort(a0, inp, treat_from=s, known_from=s, structure=structure, background_mortality=False)
    lam = 25.0 / math.log(2.0) ** (1 / 3.0)
    H = lambda x: (max(x, 0.0) / lam) ** 3.0
    f, hr = 0.6, 0.6 ** 3
    for i in (0, 2, 5, 8, 10, 20):
        t = a0 + i
        if structure == "aft":            # last L years of the progression clock, which runs at f for D years after s
            dt = max(t - s, 0.0)
            tau = t if t <= s else s + f * min(dt, D) + max(dt - D, 0.0)
            hl = H(tau + L) - H(tau)
        else:                             # the hazard regime in force at t, for the whole window
            hl = H(t + L) - H(t)
            if s <= t < s + D:
                hl *= hr
        p_late = 1.0 - math.exp(-hl)
        got = float(r.qalys[0, i]) / float(r.extra["occ_pre"][0, i])
        assert got == pytest.approx(1.0 - p_late, rel=1e-12, abs=1e-12)
