# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A15 (2026-11-23; route 08): the general cohort solver agrees with closed forms, with both existing three-state models, and refuses
what is not a cohort model.

`econ/methods/cohort_solver.py` moves a cohort through a transition matrix of any size and accrues outcomes under a within-cycle
correction and discounting. A solver that returns plausible numbers proves nothing, so each claim is checked three ways:

  1. against CLOSED FORMS written here, apart from the code under test (a geometric survival curve, an absorbing chain's
     fundamental matrix, a birth-death chain's stationary distribution, discount sums, the arrival cost of a first event);
  2. as a SPECIAL CASE of `engine.run_markov` (Simpson weights, a life table, a one-off cost on incidence) and of
     `markov.run_markov` (half-cycle weights, Gompertz mortality): the same inputs through the solver give the same totals,
     with neither model touched;
  3. by INVARIANTS that hold for any model (rows sum to 1, flows balance, rewards are linear, the parts sum to the whole).

Synthetic chains and the repository's own life table only; no genome is read.
"""
from __future__ import annotations

import ast
import math
import subprocess
import sys
from functools import reduce
from pathlib import Path

import numpy as np
import pytest

from econ.methods import cohort_solver as cs
from econ.methods import engine
from econ.methods import markov as legacy
from econ.parameters import params as ep

ROOT = Path(__file__).resolve().parents[2]


def darth_simpson(n_cycles: int) -> list[float]:
    """`darthtools::gen_wcc("Simpson1/3")` written from its R source, one-indexed: even index 2/3, odd 4/3, the ends 1/3."""
    if n_cycles < 2:
        return [1.0 / 3.0] * (n_cycles + 1) if n_cycles else [1.0]
    v = [(2.0 / 3.0) if i % 2 == 0 else (4.0 / 3.0) for i in range(1, n_cycles + 2)]
    v[0] = v[-1] = 1.0 / 3.0
    return v


# ── 1. closed forms ─────────────────────────────────────────────────────────────────────────────────────────────────────
def two_state(p: float, n: int, **kw) -> cs.Solution:
    c = cs.Cohort(("Alive", "Dead"), [1.0, 0.0], [[p, 1 - p], [0.0, 1.0]], n, absorbing=("Dead",))
    return cs.solve(c, [cs.Outcome("ly", [1.0, 0.0], **kw)])


@pytest.mark.parametrize("p, n", [(0.9, 10), (0.5, 3), (0.999, 60), (0.0, 5), (1.0, 7)])
def test_a_constant_hazard_survival_curve_is_geometric(p, n):
    s = two_state(p, n)
    assert s.trace[:, 0] == pytest.approx([p ** t for t in range(n + 1)], abs=1e-14)
    total = sum(p ** t for t in range(n + 1))
    assert s.totals["ly"] == pytest.approx(total, rel=1e-12)


def test_discounting_a_geometric_survival_curve_is_a_geometric_sum():
    p, n, d = 0.9, 10, 0.03
    v = 1 / (1 + d)
    got = two_state(p, n, discount_rate=d).totals["ly"]
    assert got == pytest.approx((1 - (p * v) ** (n + 1)) / (1 - p * v), rel=1e-12)


def test_the_half_cycle_correction_takes_half_of_the_first_and_last_rows():
    p, n, d = 0.9, 10, 0.03
    v = 1 / (1 + d)
    full = sum((p * v) ** t for t in range(n + 1))
    want = full - 0.5 * 1.0 - 0.5 * (p * v) ** n
    assert two_state(p, n, discount_rate=d, within_cycle="half").totals["ly"] == pytest.approx(want, rel=1e-12)
    assert two_state(p, 0, within_cycle="half").totals["ly"] == pytest.approx(1.0)          # one row: nothing to halve


@pytest.mark.parametrize("n", [0, 1, 2, 3, 4, 9, 10])
def test_simpson_weights_are_the_darth_ones_including_the_odd_phase(n):
    p, d = 0.93, 0.04
    w = darth_simpson(n)
    want = sum(w[t] * (p / (1 + d)) ** t for t in range(n + 1))
    assert two_state(p, n, discount_rate=d, within_cycle="simpson").totals["ly"] == pytest.approx(want, rel=1e-12)
    assert cs.within_cycle_weights(n, "simpson") == pytest.approx(w)
    assert cs.within_cycle_weights(n, "simpson") == pytest.approx(engine.simpson_weights(n))


def test_a_cycle_that_is_not_a_year_discounts_by_years_not_cycles():
    n, rate, length, r = 20, 0.05, 0.5, 2.5
    c = cs.Cohort(("Alive",), [1.0], [[1.0]], n, cycle_length=length)
    got = cs.solve(c, [cs.Outcome("x", [r], discount_rate=rate)]).totals["x"]
    v = (1 + rate) ** -length
    assert got == pytest.approx(r * (1 - v ** (n + 1)) / (1 - v), rel=1e-12)


def absorbing_chain():
    return np.array([[0.90, 0.10, 0.00, 0.00],
                     [0.00, 0.80, 0.15, 0.05],
                     [0.00, 0.00, 0.70, 0.30],
                     [0.00, 0.00, 0.00, 1.00]])


def test_an_absorbing_chain_spends_the_cycles_the_fundamental_matrix_says():
    """N = (I - Q)^-1 holds the expected cycles in each transient state before absorption; the solver's undiscounted time in each
    state, over a horizon long enough to empty the cohort, must equal the row of N for the starting state."""
    P = absorbing_chain()
    q = P[:3, :3]
    N = np.linalg.inv(np.eye(3) - q)
    c = cs.Cohort(("Well", "Mild", "Severe", "Dead"), [1, 0, 0, 0], P, 3000, absorbing=("Dead",))
    s = cs.solve(c, [cs.Outcome(f"in_{n}", np.eye(4)[i]) for i, n in enumerate(c.states)])
    for i, name in enumerate(c.states[:3]):
        assert s.totals[f"in_{name}"] == pytest.approx(N[0, i], rel=1e-9), name
    assert sum(s.totals[f"in_{n}"] for n in c.states[:3]) == pytest.approx(N[0].sum(), rel=1e-9)      # expected cycles to absorption
    # by hand: Well 1/0.1 = 10 cycles; everyone then reaches Mild, 1/0.2 = 5 cycles; 0.15 of Mild's 0.2 exit probability goes to
    # Severe (a share of 0.75), where a stay lasts 1/0.3 cycles: 0.75 / 0.3 = 2.5
    assert N[0] == pytest.approx([10.0, 5.0, 0.75 / 0.3], rel=1e-12)


def test_the_helper_returns_the_same_closed_forms():
    f = cs.fundamental_matrix(absorbing_chain(), [3])
    assert f["transient"] == (0, 1, 2) and f["absorbing"] == (3,)
    assert f["expected_cycles"] == pytest.approx(f["N"].sum(axis=1))
    assert f["B"].shape == (3, 1) and f["B"].ravel() == pytest.approx([1.0, 1.0, 1.0])         # death is certain
    two = np.array([[0.5, 0.2, 0.3], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]])
    assert cs.fundamental_matrix(two, [1, 2])["B"].ravel() == pytest.approx([0.2 / 0.5, 0.3 / 0.5])   # absorbed in 1 or 2, by shares
    with pytest.raises(cs.CohortModelError):
        cs.fundamental_matrix(absorbing_chain(), [2])                                          # state 2 is not absorbing
    with pytest.raises(cs.CohortModelError):
        cs.fundamental_matrix(absorbing_chain(), [])


def test_the_cohort_absorbed_by_cycle_t_is_one_minus_the_transient_mass():
    P = absorbing_chain()
    q = P[:3, :3]
    c = cs.Cohort(("Well", "Mild", "Severe", "Dead"), [1, 0, 0, 0], P, 40, absorbing=("Dead",))
    s = cs.solve(c)
    for t in (1, 5, 17, 40):
        transient = np.array([1.0, 0.0, 0.0]) @ np.linalg.matrix_power(q, t)
        assert s.trace[t, 3] == pytest.approx(1 - transient.sum(), abs=1e-13), t


def birth_death():
    up = [0.30, 0.30, 0.30, 0.30, 0.0]
    down = [0.0, 0.20, 0.25, 0.30, 0.40]
    P = np.zeros((5, 5))
    for i in range(5):
        if i < 4:
            P[i, i + 1] = up[i]
        if i > 0:
            P[i, i - 1] = down[i]
        P[i, i] = 1 - up[i] - down[i]
    pi = [1.0]
    for i in range(4):
        pi.append(pi[-1] * up[i] / down[i + 1])                  # detailed balance: pi_i up_i = pi_{i+1} down_{i+1}
    pi_arr = np.array(pi) / sum(pi)
    return P, pi_arr


def test_an_ergodic_chain_settles_on_the_distribution_detailed_balance_gives():
    P, pi = birth_death()
    c = cs.Cohort(("a", "b", "c", "d", "e"), [1, 0, 0, 0, 0], P, 4000)
    s = cs.solve(c)
    assert s.trace[-1] == pytest.approx(pi, abs=1e-10)
    assert cs.stationary_distribution(P) == pytest.approx(pi, abs=1e-12)
    assert pi @ P == pytest.approx(pi, abs=1e-14)                  # and it is stationary


def test_a_chain_with_two_closed_classes_has_no_unique_stationary_distribution():
    P = np.array([[1.0, 0.0], [0.0, 1.0]])
    with pytest.raises(cs.CohortModelError):
        cs.stationary_distribution(P)


def test_a_first_event_costs_its_price_discounted_to_the_cycle_it_arrives():
    """Well -> Sick is one-way and costs C on arrival. The flow into Sick in cycle t is q (1-q)^t, paid at row t+1: the total is
    C q v sum_{t<n} ((1-q) v)^t, a geometric sum."""
    q, n, d, cost = 0.07, 12, 0.03, 1000.0
    c = cs.Cohort(("Well", "Sick"), [1, 0], [[1 - q, q], [0, 1]], n, absorbing=("Sick",))
    o = cs.Outcome("cost", [0.0, 0.0], transition_rewards=[[0, cost], [0, 0]], discount_rate=d)
    s = cs.solve(c, [o])
    v = 1 / (1 + d)
    want = cost * q * v * (1 - ((1 - q) * v) ** n) / (1 - (1 - q) * v)
    assert s.totals["cost"] == pytest.approx(want, rel=1e-12)
    assert s.arrivals["cost"] == pytest.approx(want, rel=1e-12) and s.by_state["cost"]["Well"] == 0.0
    undiscounted = cs.solve(c, [cs.Outcome("cost", [0.0, 0.0], transition_rewards=[[0, cost], [0, 0]])]).totals["cost"]
    assert undiscounted == pytest.approx(cost * (1 - (1 - q) ** n), rel=1e-12)                 # the share who have had the event


# ── time-dependent matrices ─────────────────────────────────────────────────────────────────────────────────────────────
def aging(t: int) -> list[list[float]]:
    die = min(1.0, 0.01 * 1.15 ** t)
    return [[(1 - die) * 0.95, (1 - die) * 0.05, die], [0.0, 1 - 2 * die, 2 * die], [0.0, 0.0, 1.0]]


def test_time_dependent_matrices_multiply_in_order():
    n = 25
    c = cs.Cohort(("Well", "Sick", "Dead"), [1, 0, 0], aging, n, absorbing=("Dead",))
    s = cs.solve(c)
    row = [1.0, 0.0, 0.0]
    for t in range(n):
        P = aging(t)
        row = [sum(row[i] * P[i][j] for i in range(3)) for j in range(3)]
    assert s.trace[-1] == pytest.approx(row, abs=1e-14)
    product = reduce(np.matmul, [np.array(aging(t)) for t in range(n)])
    assert s.trace[-1] == pytest.approx(np.array([1.0, 0.0, 0.0]) @ product, abs=1e-14)


def test_a_constant_matrix_a_stack_and_a_function_are_the_same_model():
    P, _pi = birth_death()
    states = ("a", "b", "c", "d", "e")
    p0 = [0.2, 0.2, 0.2, 0.2, 0.2]
    o = cs.Outcome("x", [1, 2, 3, 4, 5], discount_rate=0.03, within_cycle="simpson")
    a = cs.solve(cs.Cohort(states, p0, P, 30), [o])
    b = cs.solve(cs.Cohort(states, p0, np.stack([P] * 30), 30), [o])
    c = cs.solve(cs.Cohort(states, p0, lambda t: P, 30), [o])
    assert a.totals == b.totals == c.totals
    assert np.array_equal(a.trace, b.trace) and np.array_equal(a.trace, c.trace)


def test_the_order_of_the_matrices_matters():
    """P0 spreads the cohort, P1 sends everyone to `a`; they do not commute. Cycle 0 uses P0 and cycle 1 uses P1."""
    p0 = [[0.5, 0.5], [0.0, 1.0]]
    p1 = [[1.0, 0.0], [1.0, 0.0]]
    in_order = cs.solve(cs.Cohort(("a", "b"), [1, 0], lambda t: p0 if t == 0 else p1, 2))
    reversed_ = cs.solve(cs.Cohort(("a", "b"), [1, 0], lambda t: p1 if t == 0 else p0, 2))
    assert in_order.trace[-1] == pytest.approx([1.0, 0.0]) and reversed_.trace[-1] == pytest.approx([0.5, 0.5])


def test_a_reward_that_changes_by_cycle_is_read_row_by_row():
    n = 4
    c = cs.Cohort(("Alive",), [1.0], [[1.0]], n)
    rewards = [[1.0], [2.0], [3.0], [4.0], [5.0]]
    assert cs.solve(c, [cs.Outcome("x", rewards)]).totals["x"] == pytest.approx(15.0)
    assert cs.solve(c, [cs.Outcome("x", rewards, discount_rate=0.1)]).totals["x"] == pytest.approx(
        sum(r[0] / 1.1 ** t for t, r in enumerate(rewards)))


# ── 2. the two existing three-state models, as special cases ───────────────────────────────────────────────────────────
def engine_three_state(start_age, incidence, coi, disutility, rrr, intervention, excess):
    """`engine.run_markov` rebuilt through the solver from the same inputs: Well, Sick, Dead; a cost of illness on each case;
    an intervention cost on everyone well; Simpson weights; the repository's life table; the registry's discount rate."""
    lt = engine.life_table("Total")
    a0 = int(max(18, min(float(start_age), 99)))
    n = int(100 - a0)
    u_well = ep.value("utility_healthy")
    u_sick = max(0.0, u_well - disutility)
    inc = max(0.0, min(1.0, incidence * (1.0 - rrr)))

    def matrix(t: int):
        mx = lt.get(a0 + t, 0.02)
        die, die_sick = 1 - math.exp(-mx), 1 - math.exp(-mx * excess)
        return [[(1 - die) * (1 - inc), (1 - die) * inc, die], [0.0, 1 - die_sick, die_sick], [0.0, 0.0, 1.0]]

    rate = ep.value("discount_rate")
    cohort = cs.Cohort(("Well", "Sick", "Dead"), [1, 0, 0], matrix, n, absorbing=("Dead",))
    outcomes = [cs.Outcome("cost", [intervention, 0.0, 0.0], transition_rewards=[[0, coi, 0], [0, 0, 0], [0, 0, 0]],
                           discount_rate=rate, within_cycle="simpson"),
                cs.Outcome("qaly", [u_well, u_sick, 0.0], discount_rate=rate, within_cycle="simpson"),
                cs.Outcome("ly", [1.0, 1.0, 0.0], discount_rate=rate, within_cycle="simpson")]
    return cs.solve(cohort, outcomes)


@pytest.mark.parametrize("start_age, incidence, rrr, intervention, excess", [
    (40, 0.010, 0.0, 0.0, 1.5), (40, 0.010, 0.30, 250.0, 1.5), (60, 0.025, 0.30, 600.0, 2.0), (25, 0.004, 0.45, 90.0, 3.0),
    (50, 0.020, 0.0, 300.0, 1.5)])
def test_the_solver_reproduces_the_engines_three_state_model(start_age, incidence, rrr, intervention, excess):
    ref = engine.run_markov(start_age=start_age, annual_incidence=incidence, coi_cost=12_000.0, disutility=0.2, rrr=rrr,
                            annual_intervention_cost=intervention, excess_mortality_rr=excess)
    got = engine_three_state(start_age, incidence, 12_000.0, 0.2, rrr, intervention, excess)
    assert got.totals["cost"] == pytest.approx(ref.cost, rel=1e-11)
    assert got.totals["qaly"] == pytest.approx(ref.qaly, rel=1e-11)
    assert got.totals["ly"] == pytest.approx(ref.life_years, rel=1e-11)
    np.testing.assert_allclose(got.trace, np.array(ref.trace), rtol=0, atol=1e-13)


def legacy_three_state(guided: bool, start_age=40.0, cycles=45, incidence_rate=0.010, rrr=0.30, cost_int=250.0, cost_dis=12_000.0,
                       cost_well=0.0, u_well=0.90, u_dis=0.68, excess=0.035):
    """`markov.run_markov` rebuilt through the solver: half-cycle weights over the `cycles` rows it values, Gompertz mortality,
    the matrix builder it uses, and its own rate-to-probability conversion."""
    def matrix(t: int):
        inc = incidence_rate * (1.0 - rrr) if guided else incidence_rate
        return legacy.build_transition_matrix(legacy.rate_to_prob(inc), legacy.rate_to_prob(excess),
                                              legacy.rate_to_prob(legacy._gompertz_mortality(start_age + t)))

    cohort = cs.Cohort(("Well", "Disease", "Dead"), [1, 0, 0], matrix, cycles - 1, absorbing=("Dead",))
    r = legacy.DISCOUNT_RATE
    return cs.solve(cohort, [
        cs.Outcome("cost", [cost_well + (cost_int if guided else 0.0), cost_dis, 0.0], discount_rate=r, within_cycle="half"),
        cs.Outcome("qaly", [u_well, u_dis, 0.0], discount_rate=r, within_cycle="half"),
        cs.Outcome("ly", [1.0, 1.0, 0.0], discount_rate=r, within_cycle="half")])


@pytest.mark.parametrize("strategy", ["standard_care", "genomic_guided"])
@pytest.mark.parametrize("cycles", [45, 20, 2])
def test_the_solver_reproduces_the_second_three_state_model(strategy, cycles):
    ref = legacy.run_markov(strategy, cycles=cycles)
    got = legacy_three_state(strategy == "genomic_guided", cycles=cycles)
    assert got.totals["cost"] == pytest.approx(ref["total_cost_exact"], rel=1e-11)
    assert got.totals["qaly"] == pytest.approx(ref["total_qaly_exact"], rel=1e-11)
    assert got.totals["ly"] == pytest.approx(ref["total_life_years_exact"], rel=1e-11)


def test_neither_existing_model_was_changed_to_make_that_hold():
    """The special-case tests above read the models as they are. This pins what they read: the three-state models' signatures and
    the within-cycle convention each declares, so a change that moved the models toward the solver would fail here, loudly."""
    import inspect
    assert list(inspect.signature(engine.run_markov).parameters)[:4] == ["start_age", "annual_incidence", "coi_cost", "disutility"]
    assert legacy.run_markov("standard_care", cycles=3)["half_cycle_correction"] is True
    src = (ROOT / "econ/methods/cohort_solver.py").read_text(encoding="utf-8")
    imports = {n.module for n in ast.walk(ast.parse(src)) if isinstance(n, ast.ImportFrom) and n.module}
    assert "econ.methods.markov" not in imports and "econ.methods.cohort_simulator" not in imports


# ── 3. invariants of any model ──────────────────────────────────────────────────────────────────────────────────────────
def random_chain(seed: int, n: int = 6, absorbing: bool = True):
    rng = np.random.default_rng(seed)
    P = rng.dirichlet(np.ones(n), size=n)
    if absorbing:
        P[-1] = np.eye(n)[-1]
    p0 = rng.dirichlet(np.ones(n))
    return P, p0


@pytest.mark.parametrize("seed", range(12))
def test_every_random_chain_conserves_the_cohort_and_balances_its_flows(seed):
    P, p0 = random_chain(seed)
    n = len(p0)
    c = cs.Cohort(tuple(f"s{i}" for i in range(n)), p0, P, 30, absorbing=(f"s{n - 1}",))
    s = cs.solve(c)
    assert s.conservation_error < 1e-14 and s.trace.min() >= 0.0
    assert s.flows.sum(axis=2) == pytest.approx(s.trace[:-1], abs=1e-14)            # what leaves state i is what was in it
    assert s.flows.sum(axis=1) == pytest.approx(s.trace[1:], abs=1e-14)             # what arrives in j is what is in it next
    assert np.all(np.diff(s.trace[:, -1]) >= -1e-15)                                 # nobody leaves the absorbing state


@pytest.mark.parametrize("seed", range(6))
def test_rewards_are_linear_and_the_parts_sum_to_the_whole(seed):
    P, p0 = random_chain(seed)
    n = len(p0)
    rng = np.random.default_rng(100 + seed)
    r, r2, R = rng.uniform(0, 5, n), rng.uniform(0, 5, n), rng.uniform(0, 9, (n, n))
    c = cs.Cohort(tuple(f"s{i}" for i in range(n)), p0, P, 25)
    kw = {"discount_rate": 0.04, "within_cycle": "simpson"}
    a = cs.solve(c, [cs.Outcome("a", r, transition_rewards=R, **kw)])
    b = cs.solve(c, [cs.Outcome("b", 3.0 * r, transition_rewards=3.0 * R, **kw)])
    both = cs.solve(c, [cs.Outcome("c", r + r2, transition_rewards=R, **kw)])
    only2 = cs.solve(c, [cs.Outcome("d", r2, **kw)])
    assert b.totals["b"] == pytest.approx(3.0 * a.totals["a"], rel=1e-12)
    assert both.totals["c"] == pytest.approx(a.totals["a"] + only2.totals["d"], rel=1e-12)
    assert sum(a.by_state["a"].values()) + a.arrivals["a"] == pytest.approx(a.totals["a"], rel=1e-12)


def test_no_discounting_is_the_plain_weighted_sum_and_discounting_lowers_a_positive_total():
    P, p0 = random_chain(3)
    c = cs.Cohort(tuple(f"s{i}" for i in range(6)), p0, P, 30)
    r = np.arange(1.0, 7.0)
    plain = cs.solve(c, [cs.Outcome("x", r)])
    assert plain.totals["x"] == pytest.approx(float((plain.trace @ r).sum()), rel=1e-12)
    totals = [cs.solve(c, [cs.Outcome("x", r, discount_rate=d)]).totals["x"] for d in (0.0, 0.01, 0.03, 0.08)]
    assert totals == sorted(totals, reverse=True)
    assert cs.solve(c, [cs.Outcome("x", r, discount_rate=-0.5)]).totals["x"] > plain.totals["x"]       # a negative rate inflates


def test_each_outcome_has_its_own_discount_rate_and_correction():
    P, p0 = random_chain(5)
    c = cs.Cohort(tuple(f"s{i}" for i in range(6)), p0, P, 20)
    r = np.ones(6)
    both = cs.solve(c, [cs.Outcome("cost", r, discount_rate=0.06, within_cycle="half"),
                        cs.Outcome("effect", r, discount_rate=0.0, within_cycle="none")])
    assert both.totals["cost"] == cs.solve(c, [cs.Outcome("cost", r, discount_rate=0.06, within_cycle="half")]).totals["cost"]
    assert both.totals["effect"] == pytest.approx(21.0, rel=1e-12)                       # everyone, every row, undiscounted


def test_time_in_state_is_the_weighted_trace():
    P, p0 = random_chain(7)
    c = cs.Cohort(tuple(f"s{i}" for i in range(6)), p0, P, 15)
    s = cs.solve(c, [cs.Outcome("x", np.eye(6)[2], discount_rate=0.03, within_cycle="half")])
    assert s.time_in_state(0.03, "half")["s2"] == pytest.approx(s.totals["x"], rel=1e-12)
    assert sum(s.time_in_state().values()) == pytest.approx(16.0, rel=1e-12)             # 16 rows, each summing to 1


def test_the_conservation_error_is_the_largest_departure_of_a_row_from_one():
    """Rows within tolerance but not exact leak a little each cycle; the solution reports how much by the end, measured here
    independently from the trace."""
    eps = 4e-10
    c = cs.Cohort(("a", "b"), [1, 0], [[0.5, 0.5 + eps], [0.0, 1.0]], 20)
    s = cs.solve(c)
    want = max(abs(float(row.sum()) - 1.0) for row in s.trace)
    assert want > 1e-10 and s.conservation_error == pytest.approx(want, rel=1e-9)
    assert cs.solve(cs.Cohort(("a", "b"), [1, 0], [[0.5, 0.5], [0.0, 1.0]], 20)).conservation_error < 1e-15


def test_a_rate_becomes_a_probability_by_one_minus_exp():
    assert cs.probability_from_rate(0.1) == pytest.approx(1 - math.exp(-0.1), abs=1e-16)
    assert cs.probability_from_rate(0.1, 0.5) == pytest.approx(1 - math.exp(-0.05), abs=1e-16)
    assert cs.probability_from_rate(5.0) < 1.0 < 5.0 * 1.0 and cs.probability_from_rate(50.0) <= 1.0     # r * dt would be 5
    assert cs.probability_from_rate(0.0) == 0.0
    for bad in ((-0.1, 1.0), (0.1, -1.0), (float("nan"), 1.0), (0.1, float("inf"))):
        with pytest.raises(cs.CohortModelError):
            cs.probability_from_rate(*bad)


# ── refusals: what is not a cohort model is not computed ──────────────────────────────────────────────────────────────────
GOOD = [[0.9, 0.1, 0.0], [0.0, 0.8, 0.2], [0.0, 0.0, 1.0]]
S3 = ("a", "b", "c")


def build(**over):
    kw = {"states": S3, "initial": [1, 0, 0], "transitions": GOOD, "n_cycles": 5, "absorbing": ("c",)}
    kw.update(over)
    return cs.Cohort(**kw)


@pytest.mark.parametrize("over", [
    {"states": ()}, {"states": ("a", "a", "c")}, {"states": ("a", "", "c")}, {"n_cycles": -1}, {"n_cycles": 2.5}, {"n_cycles": True},
    {"cycle_length": 0}, {"cycle_length": float("nan")}, {"absorbing": ("zzz",)},
    {"initial": [1, 0]}, {"initial": [0.5, 0.2, 0.2]}, {"initial": [1.2, -0.2, 0.0]}, {"initial": [float("nan"), 0, 1]},
    {"initial": "abc"}])
def test_a_malformed_cohort_is_refused_on_construction(over):
    with pytest.raises(cs.CohortModelError):
        build(**over)


@pytest.mark.parametrize("P", [
    [[0.9, 0.1], [0.0, 1.0]],                                   # wrong size
    [[0.9, 0.2, 0.0], [0.0, 0.8, 0.2], [0.0, 0.0, 1.0]],        # a row sums to 1.1
    [[0.8, 0.1, 0.0], [0.0, 0.8, 0.2], [0.0, 0.0, 1.0]],        # a row sums to 0.9
    [[1.1, -0.1, 0.0], [0.0, 0.8, 0.2], [0.0, 0.0, 1.0]],       # a negative probability
    [[0.9, 0.1, 0.0], [0.0, 0.8, 0.2], [0.0, 0.1, 0.9]],        # the absorbing state leaks
    [[0.9, 0.1, 0.0], [0.0, float("nan"), 0.2], [0.0, 0.0, 1.0]],
    [[0.9, 0.1, 0.0], [0.0, 0.8, 0.2], [0.0, 0.0, "x"]]])
def test_a_matrix_that_is_not_a_transition_matrix_is_refused(P):
    with pytest.raises(cs.CohortModelError):
        cs.solve(build(transitions=P), [cs.Outcome("x", [1, 1, 0])])


def test_a_matrix_that_goes_wrong_in_one_cycle_is_refused_and_says_which():
    def drifting(t: int):
        return GOOD if t < 3 else [[0.9, 0.2, 0.0], [0.0, 0.8, 0.2], [0.0, 0.0, 1.0]]
    with pytest.raises(cs.CohortModelError, match="cycle 3"):
        cs.solve(build(transitions=drifting))
    with pytest.raises(cs.CohortModelError):
        cs.solve(build(transitions=np.stack([GOOD] * 4)))                                  # (4, 3, 3) for 5 cycles


@pytest.mark.parametrize("o", [
    cs.Outcome("x", [1, 1]), cs.Outcome("x", [[1, 1, 1]] * 3), cs.Outcome("x", [1, float("inf"), 0]), cs.Outcome("x", "abc"),
    cs.Outcome("x", [1, 1, 0], transition_rewards=[[0, 1], [0, 0]]), cs.Outcome("x", [1, 1, 0], transition_rewards="no"),
    cs.Outcome("x", [1, 1, 0], within_cycle="trapezoid"), cs.Outcome("x", [1, 1, 0], discount_rate=-1.0),
    cs.Outcome("x", [1, 1, 0], discount_rate=float("nan")), cs.Outcome("", [1, 1, 0])])
def test_a_malformed_outcome_is_refused(o):
    with pytest.raises(cs.CohortModelError):
        cs.solve(build(), [o])


def test_two_outcomes_with_one_name_are_refused():
    with pytest.raises(cs.CohortModelError):
        cs.solve(build(), [cs.Outcome("x", [1, 1, 0]), cs.Outcome("x", [2, 2, 0])])


def test_an_error_is_a_value_error_so_callers_that_catch_one_catch_the_other():
    assert issubclass(cs.CohortModelError, ValueError)


# ── the boundary ────────────────────────────────────────────────────────────────────────────────────────────────────────
ALLOWED_IMPORTS = {"__future__", "math", "collections.abc", "dataclasses", "typing", "numpy", "econ.methods.engine"}


def test_the_solver_imports_nothing_above_the_engine():
    """It stays inside the engine boundary (`tests/structure/test_engine_boundary.py` holds the whole package to it): only the
    standard library, numpy and the engine's own within-cycle and discount weights."""
    src = (ROOT / "econ/methods/cohort_solver.py").read_text(encoding="utf-8")
    seen = set()
    for node in ast.walk(ast.parse(src)):
        if isinstance(node, ast.Import):
            seen |= {a.name for a in node.names}
        elif isinstance(node, ast.ImportFrom) and node.module:
            seen.add(node.module)
    assert seen <= ALLOWED_IMPORTS, sorted(seen - ALLOWED_IMPORTS)


def test_importing_it_loads_no_core_or_risk_module():
    code = ("import sys; sys.path.insert(0, sys.argv[1]); import econ.methods.cohort_solver; "
            "print(sorted(m for m in sys.modules if m.split('.')[0] in ('core', 'risk')))")
    out = subprocess.run([sys.executable, "-I", "-c", code, str(ROOT)], capture_output=True, text=True, cwd=ROOT, timeout=120)
    assert out.returncode == 0, out.stderr[-800:]
    assert out.stdout.strip() == "[]", out.stdout
