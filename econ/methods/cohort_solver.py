# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A general cohort state-transition solver for any number of states (A15, 2026-11-23; route 08).

WHY IT EXISTS. `engine.run_markov` is a hard-wired three-state recursion (Well, Diseased, Dead) and `markov.run_markov` is a
second, independent three-state model with other conventions. A published decision model with four or more states, such as
DARTH's Sick-Sicker (Healthy, Sick, Sicker, Dead, with age-dependent mortality), runs through neither, so none could be
reproduced through this engine's own machinery. This module is the missing piece: it moves a cohort through a transition
matrix, and accrues any number of outcomes (costs, QALYs, life-years) with a within-cycle correction and discounting.

It changes no existing model. `engine.run_markov` and `markov.run_markov` are untouched, and the tests show the solver
reproduces each of them as a special case, to the last digit, from their own inputs.

CONVENTIONS. Each one is stated here because a close-but-wrong model differs from a right one in exactly these places.

  * Row-vector convention. `P[i, j]` is the probability of moving from state `i` to state `j` in one cycle; the cohort is
    a row vector and `trace[t + 1] = trace[t] @ P_t`. Every row of every `P_t` sums to 1.
  * The trace has `n_cycles + 1` rows. Row 0 is the initial distribution; row `t` is the cohort after `t` cycles. A state
    reward is the amount accrued PER CYCLE by the occupancy at row `t`: the caller scales an annual amount to the cycle,
    and the cycle length enters only the discounting. A reward may differ by cycle (an array of `n_cycles + 1` rows).
  * The weight of row `t` is the within-cycle weight times the discount factor `(1 + rate) ** -(t * cycle_length)`. The
    within-cycle weights are "none" (all 1), "half" (the trapezoid: one half at the first and last rows) or "simpson"
    (Simpson's 1/3 as `darthtools::gen_wcc` writes it, including its 1-indexed asymmetry, from `engine.simpson_weights`).
  * A TRANSITION REWARD (a one-off cost or loss on moving from `i` to `j`) is paid on arrival: the reward of row `t + 1`
    gains the sum over `i, j` of the flow `trace[t, i] * P_t[i, j]` times `R[i, j]`, and is then weighted and discounted
    as that row is. This is what `engine.run_markov` does with the cost of illness on incidence.
  * Outcomes are discounted separately, each at its own rate (a published model may discount costs and effects differently).

WHAT IT DOES NOT DO. It samples nothing (a probabilistic analysis draws the inputs and calls it once per draw), builds no
incremental analysis (that is `frontier.cost_effectiveness_frontier`), and knows no condition, gene or finding. It imports
nothing above `econ.methods.engine`, so it stays inside the engine boundary (`tests/structure/test_engine_boundary.py`).

A model that is not a cohort state-transition model is refused, not repaired: a row that does not sum to 1, a probability
outside [0, 1], an "absorbing" state that leaks, a reward of the wrong shape. Nothing is computed from it.
"""
from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass, field
from typing import Any

import numpy as np

from econ.methods.engine import discount_weights, simpson_weights

__all__ = [
    "WITHIN_CYCLE",
    "Cohort",
    "CohortModelError",
    "Outcome",
    "Solution",
    "discount_factors",
    "fundamental_matrix",
    "probability_from_rate",
    "solve",
    "stationary_distribution",
    "within_cycle_weights",
]

WITHIN_CYCLE = ("none", "half", "simpson")
#: How far a row of a transition matrix, or the initial distribution, may sit from summing to 1. The DARTH checker uses R's
#: `all.equal` default, 1.5e-8; a model built from rates and complements lands within 1e-15.
ROW_SUM_TOLERANCE = 1e-9
_ENTRY_SLACK = 1e-12


class CohortModelError(ValueError):
    """What was given is not a cohort state-transition model; nothing was computed."""


def probability_from_rate(rate: float, dt: float = 1.0) -> float:
    """`1 - exp(-rate * dt)`: the probability that an event with this constant rate happens within `dt`. Multiplying
    `rate * dt` instead is accurate only for small rates and can exceed 1."""
    if not (math.isfinite(rate) and math.isfinite(dt)) or rate < 0 or dt < 0:
        raise CohortModelError(f"a rate and a time step must be finite and not negative, got rate={rate!r}, dt={dt!r}")
    return 1.0 - math.exp(-rate * dt)


def within_cycle_weights(n_cycles: int, method: str) -> np.ndarray:
    """The weight of each of the `n_cycles + 1` rows of the trace under a within-cycle correction."""
    if method not in WITHIN_CYCLE:
        raise CohortModelError(f"within_cycle must be one of {WITHIN_CYCLE}, got {method!r}")
    if method == "none":
        return np.ones(n_cycles + 1)
    if method == "half":
        w = np.ones(n_cycles + 1)
        if n_cycles >= 1:
            w[0] = w[n_cycles] = 0.5
        return w
    return np.asarray(simpson_weights(n_cycles), dtype=float)


def discount_factors(n_cycles: int, rate: float, cycle_length: float = 1.0) -> np.ndarray:
    """`(1 + rate) ** -(t * cycle_length)` for each of the `n_cycles + 1` rows."""
    if not math.isfinite(rate) or rate <= -1.0:
        raise CohortModelError(f"a discount rate must be finite and above -1, got {rate!r}")
    return np.asarray(discount_weights(n_cycles, rate, cycle_length), dtype=float)


def _vector(x: Any, n: int, what: str) -> np.ndarray:
    try:
        a = np.asarray(x, dtype=float)
    except (TypeError, ValueError) as e:
        raise CohortModelError(f"{what} is not numeric: {e}") from None
    if a.shape != (n,):
        raise CohortModelError(f"{what} must have one entry per state ({n}), got shape {a.shape}")
    if not np.all(np.isfinite(a)):
        raise CohortModelError(f"{what} has a value that is not finite")
    return a


def _check_matrix(P: Any, n: int, tolerance: float, where: str) -> np.ndarray:
    try:
        m = np.asarray(P, dtype=float)
    except (TypeError, ValueError) as e:
        raise CohortModelError(f"{where} is not numeric: {e}") from None
    if m.shape != (n, n):
        raise CohortModelError(f"{where} must be {n} x {n}, got shape {m.shape}")
    if not np.all(np.isfinite(m)):
        raise CohortModelError(f"{where} has a value that is not finite")
    if m.min() < -_ENTRY_SLACK or m.max() > 1.0 + _ENTRY_SLACK:
        raise CohortModelError(f"{where} has a probability outside [0, 1]: min {m.min():.6g}, max {m.max():.6g}")
    worst = float(np.max(np.abs(m.sum(axis=1) - 1.0)))
    if worst > tolerance:
        raise CohortModelError(f"{where} has a row that sums to {1.0 + worst:.12g} or less: rows must sum to 1 "
                               f"(largest departure {worst:.3g}, tolerance {tolerance:.3g})")
    return m


@dataclass(frozen=True)
class Outcome:
    """One quantity accrued by the cohort: its rewards, its discount rate and its within-cycle correction.

    `state_rewards` is per state (a vector) or per state and cycle row (`n_cycles + 1` rows by `n` states).
    `transition_rewards`, if given, is an `n` by `n` matrix `R`: the one-off reward of moving from `i` to `j`.
    `discount_rate` is annual; with a cycle that is not a year, the cohort's `cycle_length` converts it.
    """

    name: str
    state_rewards: Any
    transition_rewards: Any = None
    discount_rate: float = 0.0
    within_cycle: str = "none"


@dataclass(frozen=True)
class Cohort:
    """The cohort and its transitions.

    `transitions` is one `n` by `n` matrix used every cycle, an array of shape `(n_cycles, n, n)`, or a function of the
    cycle index `t` (0-based) returning the matrix that moves row `t` to row `t + 1`: age-dependent mortality is a function.
    `absorbing` names states that must stay absorbing; the check is made on every matrix, so a leak is refused.
    """

    states: tuple[str, ...]
    initial: Any
    transitions: Any
    n_cycles: int
    cycle_length: float = 1.0
    absorbing: tuple[str, ...] = ()
    row_sum_tolerance: float = ROW_SUM_TOLERANCE
    _initial: Any = field(default=None, init=False, repr=False, compare=False)

    def __post_init__(self) -> None:
        if not self.states or any(not isinstance(s, str) or not s for s in self.states):
            raise CohortModelError("states must be a non-empty tuple of non-empty names")
        if len(set(self.states)) != len(self.states):
            raise CohortModelError(f"state names must be distinct, got {self.states}")
        if isinstance(self.n_cycles, bool) or not isinstance(self.n_cycles, int) or self.n_cycles < 0:
            raise CohortModelError(f"n_cycles must be an integer of at least 0, got {self.n_cycles!r}")
        if not (isinstance(self.cycle_length, int | float) and math.isfinite(self.cycle_length) and self.cycle_length > 0):
            raise CohortModelError(f"cycle_length must be a positive number of years, got {self.cycle_length!r}")
        unknown = [a for a in self.absorbing if a not in self.states]
        if unknown:
            raise CohortModelError(f"absorbing states {unknown} are not states of this cohort")
        n = len(self.states)
        p0 = _vector(self.initial, n, "the initial distribution")
        if p0.min() < -_ENTRY_SLACK or abs(p0.sum() - 1.0) > self.row_sum_tolerance:
            raise CohortModelError(f"the initial distribution must be non-negative and sum to 1, sums to {p0.sum():.12g}")
        object.__setattr__(self, "_initial", p0)

    @property
    def n_states(self) -> int:
        return len(self.states)

    @property
    def initial_distribution(self) -> np.ndarray:
        """The initial distribution as a validated vector of floats."""
        out: np.ndarray = self._initial
        return out

    def matrices(self) -> np.ndarray:
        """The `n_cycles` transition matrices, validated: shape `(n_cycles, n, n)`."""
        n, T = self.n_states, self.n_cycles
        spec = self.transitions
        if callable(spec):
            raw: list[Any] = [spec(t) for t in range(T)]
        else:
            try:
                arr = np.asarray(spec, dtype=float)
            except (TypeError, ValueError) as e:
                raise CohortModelError(f"transitions are not numeric: {e}") from None
            if arr.shape == (n, n):
                raw = [arr] * T
            elif arr.shape == (T, n, n):
                raw = list(arr)
            else:
                raise CohortModelError(f"transitions must be {n} x {n}, or ({T}, {n}, {n}), or a function of the cycle; "
                                       f"got shape {arr.shape}")
        out = np.empty((T, n, n))
        for t, m in enumerate(raw):
            out[t] = _check_matrix(m, n, self.row_sum_tolerance, f"the transition matrix of cycle {t}")
        for name in self.absorbing:
            i = self.states.index(name)
            for t in range(T):
                if abs(out[t, i, i] - 1.0) > _ENTRY_SLACK:
                    raise CohortModelError(f"state {name!r} is declared absorbing but cycle {t} lets "
                                           f"{1.0 - out[t, i, i]:.3g} of it leave")
        return out


@dataclass(frozen=True)
class Solution:
    """The cohort through time, and what it accrued."""

    states: tuple[str, ...]
    n_cycles: int
    cycle_length: float
    trace: np.ndarray          # (n_cycles + 1, n_states); row t is the cohort after t cycles
    flows: np.ndarray          # (n_cycles, n_states, n_states); flows[t, i, j] = trace[t, i] * P_t[i, j]
    totals: dict[str, float]   # outcome -> discounted, weighted total (state rewards and arrival rewards together)
    by_state: dict[str, dict[str, float]]   # outcome -> state -> the part of the total its state rewards account for
    arrivals: dict[str, float]  # outcome -> the part of the total that transition rewards account for
    conservation_error: float   # the largest departure of any trace row from summing to 1

    def time_in_state(self, discount_rate: float = 0.0, within_cycle: str = "none") -> dict[str, float]:
        """Expected weighted cycles spent in each state: the trace summed under the weights and discount factors."""
        w = within_cycle_weights(self.n_cycles, within_cycle) * discount_factors(self.n_cycles, discount_rate, self.cycle_length)
        return {s: float(w @ self.trace[:, i]) for i, s in enumerate(self.states)}


def solve(cohort: Cohort, outcomes: Sequence[Outcome] = ()) -> Solution:
    """Move the cohort through its transitions and accrue each outcome. Refuses a malformed model before computing."""
    n, T = cohort.n_states, cohort.n_cycles
    names = [o.name for o in outcomes]
    if len(set(names)) != len(names) or any(not isinstance(x, str) or not x for x in names):
        raise CohortModelError(f"outcome names must be distinct and non-empty, got {names}")
    P = cohort.matrices()
    p0 = cohort.initial_distribution

    trace = np.empty((T + 1, n))
    trace[0] = p0
    for t in range(T):
        trace[t + 1] = trace[t] @ P[t]
    flows = trace[:-1, :, None] * P if T else np.zeros((0, n, n))
    conservation = float(np.max(np.abs(trace.sum(axis=1) - 1.0)))

    totals: dict[str, float] = {}
    by_state: dict[str, dict[str, float]] = {}
    arrivals: dict[str, float] = {}
    for o in outcomes:
        r = _state_rewards(o, n, T)
        w = within_cycle_weights(T, o.within_cycle) * discount_factors(T, o.discount_rate, cohort.cycle_length)
        per_state = w @ (trace * r)                                         # (n,)
        arrival = np.zeros(T + 1)
        if o.transition_rewards is not None:
            R = _transition_rewards(o, n)
            if T:
                arrival[1:] = np.einsum("tij,ij->t", flows, R)
        by_state[o.name] = {s: float(per_state[i]) for i, s in enumerate(cohort.states)}
        arrivals[o.name] = float(w @ arrival)
        totals[o.name] = float(per_state.sum()) + arrivals[o.name]
    return Solution(cohort.states, T, cohort.cycle_length, trace, flows, totals, by_state, arrivals, conservation)


def _state_rewards(o: Outcome, n: int, n_cycles: int) -> np.ndarray:
    try:
        r = np.asarray(o.state_rewards, dtype=float)
    except (TypeError, ValueError) as e:
        raise CohortModelError(f"outcome {o.name!r}: state rewards are not numeric: {e}") from None
    if r.shape == (n,):
        r = np.broadcast_to(r, (n_cycles + 1, n))
    elif r.shape != (n_cycles + 1, n):
        raise CohortModelError(f"outcome {o.name!r}: state rewards must have one entry per state ({n}) or one row per trace row "
                               f"({n_cycles + 1} x {n}), got shape {r.shape}")
    if not np.all(np.isfinite(r)):
        raise CohortModelError(f"outcome {o.name!r}: a state reward is not finite")
    return r


def _transition_rewards(o: Outcome, n: int) -> np.ndarray:
    try:
        R = np.asarray(o.transition_rewards, dtype=float)
    except (TypeError, ValueError) as e:
        raise CohortModelError(f"outcome {o.name!r}: transition rewards are not numeric: {e}") from None
    if R.shape != (n, n) or not np.all(np.isfinite(R)):
        raise CohortModelError(f"outcome {o.name!r}: transition rewards must be a finite {n} x {n} matrix, got shape {R.shape}")
    return R


# ── closed forms, for checking a model against theory ──────────────────────────────────────────────────────────────────
def fundamental_matrix(P: Any, absorbing: Sequence[int]) -> dict[str, Any]:
    """The absorbing-chain closed forms for a time-homogeneous matrix `P` whose states `absorbing` (indices) are absorbing.

    With the transient states' block `Q` and the block `R` into the absorbing states: `N = (I - Q)^-1` holds, row by row,
    the expected number of cycles spent in each transient state before absorption, starting from each transient state;
    `B = N R` the probabilities of ending in each absorbing state; and `N 1` the expected cycles to absorption.
    """
    m = np.asarray(P, dtype=float)
    idx = sorted(set(absorbing))
    transient = [i for i in range(m.shape[0]) if i not in idx]
    if not idx or not transient:
        raise CohortModelError("an absorbing chain needs at least one absorbing and one transient state")
    for a in idx:
        if abs(m[a, a] - 1.0) > _ENTRY_SLACK:
            raise CohortModelError(f"state {a} is not absorbing")
    Q = m[np.ix_(transient, transient)]
    R = m[np.ix_(transient, idx)]
    N = np.linalg.inv(np.eye(len(transient)) - Q)
    return {"transient": tuple(transient), "absorbing": tuple(idx), "N": N, "B": N @ R, "expected_cycles": N.sum(axis=1)}


def stationary_distribution(P: Any) -> np.ndarray:
    """The distribution `pi` with `pi P = pi` and `sum(pi) = 1`, for an irreducible chain (the least-squares solution of the
    balance equations; a chain with more than one closed class has no unique answer, and this raises)."""
    m = np.asarray(P, dtype=float)
    n = m.shape[0]
    A = np.vstack([m.T - np.eye(n), np.ones((1, n))])
    b = np.zeros(n + 1)
    b[-1] = 1.0
    pi, _res, rank, _sv = np.linalg.lstsq(A, b, rcond=None)
    if rank < n:
        raise CohortModelError("the chain has no unique stationary distribution (more than one closed class)")
    return np.asarray(pi)

