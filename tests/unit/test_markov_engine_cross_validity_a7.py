# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A7 (2026-11-23): the legacy cohort model against the engine's, on one question, recorded in the ledger as cross validity.

`econ/methods/markov.py` (the legacy structural model) and `econ/methods/engine.py::run_markov` are both Well/Disease/Dead
cohort models. Five of their differences are inputs, and the ledger entry neutralizes them through inputs, never by
changing either model: disease-cost timing (zero disease cost), excess mortality (none), incidence conversion (the engine
given 1 - exp(-rate)), where the cut applies (each engine arm at its own rate's probability) and the horizon (ages 20 to
50 at the same 31 points). Two are not inputs and stay: background mortality (Gompertz against the US 2015 life table),
with the order of competing risks it sets, and the within-cycle weights. These tests pin that each neutralization holds,
that the two kept differences are what the entry says they are, and that the result follows the rule pre-registered in
the A7 note (each gap no larger than the background survival ratio at the horizon, less one). Synthetic inputs only.
"""
from __future__ import annotations

import math

import pytest

from econ.audit import outcome_targets as ot
from econ.methods import engine as eng
from econ.methods import markov as mk
from econ.parameters import params as ep

ENTRY = next(e for e in ot.load() if e["id"] == "legacy_markov_vs_engine_cohort")
ARGS = ENTRY["quantity"]["args"]


def _fresh():
    return ot.recompute(ENTRY)


def test_the_entry_is_a_cross_validity_check_between_two_of_the_projects_models():
    assert ENTRY["kind"] == ot.CROSS_VALIDITY and ENTRY["independent"] is False
    assert ENTRY["count_as"] == "cross_checked_between_two_engine_models"
    assert ARGS == {"start_age": 20, "end_age": 50, "incidence_rate": 0.01, "rrr": 0.3, "intervention_cost": 250.0,
                    "utility_loss": 0.22}
    assert "pre-registered" in ENTRY["tolerance_rule"]


def test_the_stored_result_is_the_recomputation_and_follows_the_rule():
    fresh = _fresh()
    assert fresh == {"observed": ENTRY["observed"], "result": ENTRY["result"]}
    o = fresh["observed"]
    allowed = o["allowed_gap_percent"]
    within = all(abs(v) <= allowed for v in o["gap_percent_with_the_same_weights"].values())
    assert fresh["result"] == (ot.CONSISTENT if within else ot.MISS)
    s = o["background_survival_at_horizon"]
    assert allowed == pytest.approx(abs(s["legacy"] / s["engine"] - 1) * 100, abs=0.01)


def test_with_no_excess_mortality_neither_model_gains_life_years():
    """The neutralization of excess mortality holds: both arms share survival, so the life-year increment is zero."""
    assert ENTRY["observed"]["incremental_life_years"] == {"legacy": 0.0, "engine": 0.0}


def test_with_no_disease_cost_the_usual_care_arm_costs_nothing_in_either_model():
    rate, u = ep.value("discount_rate"), ep.value("utility_healthy")
    legacy = mk.run_markov(strategy="standard_care", start_age=20, cycles=31, incidence_rate=0.01, rrr_intervention=0.3,
                           cost_intervention_annual=250.0, cost_disease_annual=0.0, cost_well_annual=0.0,
                           utility_well=u, utility_disease=u - 0.22, excess_mortality_rate=0.0, discount_rate=rate)
    engine = eng.run_markov(start_age=20, annual_incidence=1 - math.exp(-0.01), coi_cost=0.0, disutility=0.22,
                            excess_mortality_rr=1.0, max_age=50, rate=rate)
    assert legacy["total_cost_exact"] == 0.0 and engine.cost == 0.0


def test_the_engine_is_given_the_probability_the_legacy_model_converts_its_rate_to():
    """In the first cycle the engine's new cases are its input probability times survival (death is applied first), the
    legacy model's are that probability alone (the two exits compete): the conversion is aligned, the order is not."""
    rate = ep.value("discount_rate")
    p = 1 - math.exp(-0.01)
    e = eng.run_markov(start_age=20, annual_incidence=p, coi_cost=0.0, disutility=0.22, excess_mortality_rr=1.0,
                       max_age=50, rate=rate)
    p_die = 1 - math.exp(-eng.life_table()[20])
    assert e.trace[1][1] == pytest.approx(p * (1 - p_die), rel=1e-12)
    assert mk.rate_to_prob(0.01) == pytest.approx(p, rel=1e-15)


def test_the_kept_weights_difference_is_the_engines_simpson_vector():
    n = ARGS["end_age"] - ARGS["start_age"]
    assert sum(eng.simpson_weights(n)) == pytest.approx(n - 2 / 3)
    assert ot._trapezoid([1.0] * (n + 1), 0.0) == pytest.approx(n)
    o = ENTRY["observed"]["incremental_qalys"]
    assert o["engine"] < o["engine_trapezoid"] < o["legacy"]       # weights first, then background survival


def test_a_broken_neutralization_would_show():
    """Give the engine the rate itself instead of its probability and the comparison moves: the check sees conversion."""
    rate, u = ep.value("discount_rate"), ep.value("utility_healthy")
    arms = {r: eng.run_markov(start_age=20, annual_incidence=r, coi_cost=0.0, disutility=0.22, excess_mortality_rr=1.0,
                              max_age=50, rate=rate) for r in (0.01, 0.007)}
    dq_rate = arms[0.007].qaly - arms[0.01].qaly
    assert u > 0 and dq_rate != pytest.approx(ENTRY["observed"]["incremental_qalys"]["engine"], rel=1e-6)
