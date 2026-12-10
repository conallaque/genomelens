# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Annual cost and QALY streams by age, and what can be read from them.

Status: used by tools only; not on the production path (`validation/production_reachability.json`).

A STREAM is the undiscounted cost and QALY of one strategy for one person,
one value per annual cycle from `start_age`. Everything a purchaser asks of a
result -- its present value, what a payer captures within 1, 3, 5 or 10
years, when the value arrives, whether any of it arrives before the action
that causes it -- is a function of the stream. So a model reports its streams
and these functions read them, instead of each model computing its own
horizon or timing figures in its own way.

Conventions, stated once:
  * cycle t covers ages [start_age + t, start_age + t + 1);
  * discounting is to `start_age`, at the cycle midpoint: (1 + r) ** -(t + 0.5),
    the half-cycle convention used throughout econ/;
  * money is in `price_year` US dollars, and a stream never mixes price years;
  * a STRATEGY stream holds at most one QALY per year for one person (and no
    less than -1, a state worse than death); an INCREMENTAL stream, the
    difference of two strategies, lies in [-2, 2].
"""
from __future__ import annotations

import math
from dataclasses import dataclass

#: Labels for when value arrives, by the year in which half of the positive
#: discounted incremental value has accrued (see `value_timing`).
TIME_TO_VALUE_CLASSES = (
    (0.0, 1.0, "IMMEDIATE (<1 YEAR)"),
    (1.0, 5.0, "1-5 YEARS"),
    (5.0, 10.0, "5-10 YEARS"),
    (10.0, 20.0, "10-20 YEARS"),
    (20.0, math.inf, "MULTI-DECADE (20+ YEARS)"),
)


@dataclass(frozen=True)
class Stream:
    start_age: float
    costs: tuple[float, ...]
    qalys: tuple[float, ...]
    price_year: int
    label: str = ""
    incremental: bool = False

    def __post_init__(self):
        if len(self.costs) != len(self.qalys):
            raise ValueError("costs and qalys must have one value per cycle")
        if not (0.0 <= float(self.start_age) <= 120.0):
            raise ValueError(f"start_age {self.start_age} is not a human age")
        lo, hi = (-2.0, 2.0) if self.incremental else (-1.0, 1.0)
        for x in self.costs:
            if not math.isfinite(x):
                raise ValueError("a cost is not finite")
        for q in self.qalys:
            if not math.isfinite(q):
                raise ValueError("a QALY is not finite")
            if not (lo - 1e-9 <= q <= hi + 1e-9):
                raise ValueError(
                    f"annual QALY {q} outside [{lo}, {hi}]: one person cannot "
                    f"accrue that in one year")

    @property
    def n(self) -> int:
        return len(self.costs)

    @property
    def end_age(self) -> float:
        return float(self.start_age) + self.n

    @classmethod
    def zeros(cls, start_age: float, n: int, price_year: int, label: str = "",
              incremental: bool = False) -> "Stream":
        return cls(float(start_age), (0.0,) * n, (0.0,) * n, price_year, label,
                   incremental)


def discount_factors(n: int, rate: float, *, mid_cycle: bool = True) -> list[float]:
    if rate <= -1.0:
        raise ValueError("discount rate must exceed -100%")
    off = 0.5 if mid_cycle else 0.0
    return [(1.0 + rate) ** -(t + off) for t in range(n)]


def _weights(n: int, horizon_years: float | None) -> list[float]:
    """1 for whole cycles inside the horizon, the fraction for a partial one."""
    if horizon_years is None:
        return [1.0] * n
    if horizon_years < 0:
        raise ValueError("horizon must be non-negative")
    w = []
    for t in range(n):
        w.append(max(0.0, min(1.0, horizon_years - t)))
    return w


def present_value(s: Stream, rate: float, *, horizon_years: float | None = None,
                  mid_cycle: bool = True) -> tuple[float, float]:
    """(present-value cost, present-value QALYs) to `start_age`."""
    df = discount_factors(s.n, rate, mid_cycle=mid_cycle)
    w = _weights(s.n, horizon_years)
    pc = sum(c * d * k for c, d, k in zip(s.costs, df, w))
    pq = sum(q * d * k for q, d, k in zip(s.qalys, df, w))
    return pc, pq


def nmb(s: Stream, *, wtp: float, rate: float,
        horizon_years: float | None = None) -> float:
    """Net monetary benefit: wtp x PV QALYs - PV cost."""
    pc, pq = present_value(s, rate, horizon_years=horizon_years)
    return wtp * pq - pc


def incremental(a: Stream, b: Stream, label: str = "") -> Stream:
    """a - b, cycle by cycle (the shorter stream is padded with zeros)."""
    if abs(float(a.start_age) - float(b.start_age)) > 1e-9:
        raise ValueError("streams start at different ages; align them first")
    if a.price_year != b.price_year:
        raise ValueError("streams are in different price years; restate first")
    n = max(a.n, b.n)
    ac = list(a.costs) + [0.0] * (n - a.n)
    bc = list(b.costs) + [0.0] * (n - b.n)
    aq = list(a.qalys) + [0.0] * (n - a.n)
    bq = list(b.qalys) + [0.0] * (n - b.n)
    return Stream(a.start_age, tuple(x - y for x, y in zip(ac, bc)),
                  tuple(x - y for x, y in zip(aq, bq)), a.price_year,
                  label or f"{a.label} minus {b.label}", incremental=True)


def shift_start(s: Stream, new_start_age: float) -> Stream:
    """The same flows re-anchored to an EARLIER start age, with zero flows
    before the original start (for comparing a person valued at different
    ages). A later anchor would drop flows and is refused."""
    gap = float(s.start_age) - float(new_start_age)
    if gap < -1e-9:
        raise ValueError("cannot re-anchor to a later age without dropping flows")
    k = int(round(gap))
    if abs(gap - k) > 1e-9:
        raise ValueError("re-anchoring must move by whole cycles")
    return Stream(float(new_start_age), (0.0,) * k + s.costs, (0.0,) * k + s.qalys,
                  s.price_year, s.label, s.incremental)


def horizon_capture(incr: Stream, *, wtp: float, rate: float,
                    horizons: tuple = (1, 3, 5, 10, None)) -> list[dict]:
    """What accrues within each horizon, from the start of the stream.

    `net_financial` is the money side alone (minus the PV cost change): what a
    budget-holder sees within that window. `nmb` adds the QALY side at `wtp`.
    The two are different quantities and are reported separately."""
    out = []
    for h in horizons:
        pc, pq = present_value(incr, rate, horizon_years=h)
        out.append({"horizon": "lifetime" if h is None else f"{h} years",
                    "horizon_years": h,
                    "pv_cost": pc, "pv_qaly": pq,
                    "net_financial": -pc, "nmb": wtp * pq - pc})
    return out


def value_timing(incr: Stream, *, wtp: float, rate: float) -> dict:
    """When the incremental value arrives.

    `half_value_year`: years from the start of the stream by which half of
    the POSITIVE discounted value (wtp x QALY gains and cost savings) has
    accrued; `time_to_value` is its class. `payback_year`: the first year
    after which cumulative discounted NMB stays at or above zero (None if it
    never does within the stream)."""
    df = discount_factors(incr.n, rate)
    per = [(wtp * q - c) * d for q, c, d in zip(incr.qalys, incr.costs, df)]
    pos = [max(0.0, wtp * q * d) + max(0.0, -c * d)
           for q, c, d in zip(incr.qalys, incr.costs, df)]
    total_pos = sum(pos)
    half = None
    if total_pos > 1e-9:
        acc = 0.0
        for t, v in enumerate(pos):
            if acc + v >= 0.5 * total_pos:
                frac = (0.5 * total_pos - acc) / v if v > 0 else 0.0
                half = t + frac
                break
            acc += v
    cls = "NO POSITIVE VALUE"
    if half is not None:
        for lo, hi, name in TIME_TO_VALUE_CLASSES:
            if lo <= half < hi:
                cls = name
                break
    cum, cums = 0.0, []
    for v in per:
        cum += v
        cums.append(cum)
    payback = None
    for t in range(len(cums)):
        if all(x >= -1e-9 for x in cums[t:]):
            payback = t + 1
            break
    return {"half_value_year": half, "time_to_value": cls,
            "payback_year": payback,
            "total_positive_pv_value": total_pos,
            "lifetime_nmb": cums[-1] if cums else 0.0}


def check_temporal_causality(incr: Stream, *, intervention_age: float,
                             tol: float = 1e-9) -> list[str]:
    """Violations: any non-zero incremental cost or QALY in a cycle that ends
    at or before the age of the action that causes it. A cycle that contains
    the intervention age may carry flows (the action happens within it)."""
    out = []
    for t, (c, q) in enumerate(zip(incr.costs, incr.qalys)):
        cycle_end = float(incr.start_age) + t + 1
        if cycle_end <= float(intervention_age) + 1e-9 and (abs(c) > tol or abs(q) > tol):
            out.append(f"cycle starting at age {incr.start_age + t:g} carries "
                       f"cost {c:.4g} / QALY {q:.4g} before the intervention at "
                       f"age {intervention_age:g}")
    return out


def check_no_benefit_before(incr: Stream, *, earliest_age: float,
                            tol: float = 1e-9) -> list[str]:
    """Violations: a QALY gain in a cycle that ends before the earliest age
    at which the condition (or the action it enables) can change health, e.g.
    adult-onset cancer risk reduction appearing in childhood."""
    out = []
    for t, q in enumerate(incr.qalys):
        cycle_end = float(incr.start_age) + t + 1
        if cycle_end <= float(earliest_age) + 1e-9 and q > tol:
            out.append(f"QALY gain {q:.4g} in the cycle starting at age "
                       f"{incr.start_age + t:g}, before age {earliest_age:g}")
    return out
