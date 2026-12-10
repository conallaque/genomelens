# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""X-linked Alport syndrome in a male: earlier RAAS blockade from genomic
identification, against treatment from the age usual care would recognize
the condition. A life-course model over a historical-care baseline (the
`untreated_*` inputs are historical-care curves, not untreated natural history).

Status: used by tools only; not on the production path (`validation/production_reachability.json`).

    historical-care age at kidney failure  E ~ Weibull(shape k, median m)
    treatment from age s changes progression after s:
      AFT (base)   time to kidney failure runs at speed f < 1 once treated:
                   Hc(t) = H(t) for t <= s;  H(s + (t - s) * f) after
      PH           hazard multiplied by HR once treated, no memory:
                   Hc(t) = H(t) for t <= s;  H(s) + HR * (H(t) - H(s)) after
    `effect_years` D (default: for life) limits either effect to the first D
    years after s; afterwards the clock runs at the historical speed (AFT) or
    the hazard is the historical one (PH), and what was gained is kept.
    World A: treatment from identification age a (+ referral lag)
    World B: treatment from the usual-care diagnosis age T, a DISTRIBUTION
             conditional on T > a (mass p_never: not before the horizon)

Under AFT, two people who differ only in when treatment starts differ in
kidney-failure age by (s_B - s_A) * (1/f - 1) when both start before failure:
earlier treatment buys a delay proportional to the head start. Under PH the
gain is the hazard avoided between the two starts, (1 - HR) * (H(s_B) - H(s_A)),
which then lowers the cumulative hazard -- and so the chance of failure -- at
every later age. The two readings are different mechanisms and NEITHER bounds
the other in general: with a strong effect started in early childhood AFT is
usually larger; with a weaker effect over a window where the untreated hazard
is already rising, PH can be larger. Report both; do not label either a bound.

Effect calibration is an INPUT, never hidden: f = HR_progression ** (1/k_p)
when a progression hazard ratio is carried over (a surrogate transfer), or a
registry-derived speed. Neither is a measured effect of earlier-vs-usual-care
treatment on kidney failure.

States: alive before kidney failure (early, or within `late_ckd_years` of
failure), after kidney failure (dialysis/transplant mix), dead. Background
mortality from the US male life table; post-failure mortality replaces it
where higher. Costs: monitoring and drug from the age the condition is known
or treated in each world; late-CKD care; kidney-failure care. Everything is
reported as annual streams (econ.lifecourse.streams) so present value, payer
horizons, timing and temporal causality are read off the same numbers.

Arrays are vectorized over parameter draws (numpy), so the same function runs
the deterministic case (one draw) and the probabilistic analysis.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.alport_lifecourse` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.alport_lifecourse"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "alport_lifecourse", _sys.modules[__name__])

import csv
import math
import pathlib
from dataclasses import dataclass, field

import numpy as np

from econ.lifecourse.diagnosis_timing import DiagnosisTiming
from econ.lifecourse.streams import Stream
from econ.parameters.params import value as _param_value

ROOT = pathlib.Path(__file__).resolve().parents[2]
HORIZON_AGE = 100

_MX: np.ndarray | None = None


def male_mortality() -> np.ndarray:
    """Annual all-cause hazard by single year of age, US males (2015 table)."""
    global _MX
    if _MX is None:
        rows = {}
        with open(ROOT / "data" / "LifeTable_USA_Mx_2015.csv", newline="",
                  encoding="utf-8") as fh:
            for r in csv.DictReader(fh):
                rows[int(r["Age"])] = float(r["Male"])
        top = max(rows)
        _MX = np.array([rows.get(a, rows[top]) for a in range(0, 121)])
    return _MX


@dataclass(frozen=True)
class Inputs:
    """All model inputs. Arrays (one value per draw) or scalars."""
    untreated_median: object          # years
    untreated_shape: object           # Weibull k
    speed_when_treated: object        # AFT f (1 = no effect; > 1 = harm)
    hazard_ratio_when_treated: object  # PH HR (used by the PH structure)
    late_ckd_years: float             # years before failure counted as late CKD
    u_early: object                   # utility before late CKD
    u_late_ckd: object
    u_dialysis: object
    u_transplant: object
    share_transplant: object
    cost_monitoring_year: object      # once the condition is known
    cost_drug_year: object            # while treated
    cost_late_ckd_year: object
    cost_dialysis_year: object
    cost_transplant_year: object
    mortality_dialysis: object        # annual hazard
    mortality_transplant: object
    discount_rate: float = 0.03
    price_year: int = 2022            # callers set the price year of their inputs
    #: all-cause care per year in the EARLY state. Late-CKD and kidney-failure
    #: costs are all-cause figures, so a year spent early must carry the
    #: background all-cause cost too, or delaying failure is credited with
    #: saving care the person would have used anyway. Default 0 keeps the
    #: attributable-cost reading of earlier versions.
    cost_background_year: object = 0.0
    #: age before which no kidney failure can occur: a delayed-onset Weibull whose hazard is zero until
    #: this age and which keeps the stated median and shape. 0 is the plain Weibull of earlier versions.
    #: A sensitivity for the childhood tail, which no cohort measures; it is NOT a fitted curve. Keeping
    #: the median compresses the whole curve into the later ages (the hazard is lower than the plain
    #: curve's for roughly a decade after the delay and higher after that, and the spread of ages at
    #: failure narrows), so it changes the adult course as well as the tail: it is not a clean test of
    #: the tail (see `hazard_truncation`).
    hazard_delay: object = 0.0
    #: the other way to remove the childhood tail: CONDITION on no failure before this age. The plain Weibull with the stated
    #: median and shape, with everyone who would have failed earlier removed and the rest renormalized, so the hazard after this
    #: age is unchanged (it isolates the early tail) and the median of those who remain is later than the stated one. A different
    #: construction from `hazard_delay`, not a bound on it: neither dominates the other. 0 is the plain Weibull.
    #: Alternatives: set one of the two.
    hazard_truncation: object = 0.0
    #: years after the start of treatment for which the effect lasts (AFT slowing or PH hazard ratio); after that the
    #: progression clock runs at the historical speed again (AFT) or the hazard is the historical one (PH), and the time or
    #: hazard already gained is kept. The drug cost is still charged for as long as the person is treated. Infinity (the
    #: default) is a lifelong, non-waning effect: the base assumption, which no trial has followed beyond a few years.
    effect_years: object = math.inf


def _arr(x, n):
    a = np.asarray(x, dtype=float)
    return np.broadcast_to(a, (n,)).astype(float) if a.ndim == 0 else a


@dataclass
class CohortResult:
    """Discounted totals per draw and the undiscounted expected streams of
    draw 0 (the deterministic case when n == 1)."""
    pv_cost: np.ndarray
    pv_qaly: np.ndarray
    costs: np.ndarray          # (n, cycles) undiscounted
    qalys: np.ndarray
    eskd_by_age: np.ndarray    # (n, cycles) cumulative P(failure) by cycle end
    extra: dict = field(default_factory=dict)


def _cum_hazard(t, lam, k):
    t = np.maximum(t, 0.0)
    return (t / lam) ** k


def cohort(age0: float, inp: Inputs, *, treat_from: float | None,
           known_from: float | None, structure: str = "aft",
           n: int | None = None, background_mortality: bool = True,
           kf_window_years: float = 0.0) -> CohortResult:
    """Expected flows for males alive and free of kidney failure at `age0`.

    `treat_from`: age RAAS blockade starts (None: never before failure).
    `known_from`: age from which the condition is known and monitored
    (World A: identification; World B: usual-care diagnosis).

    `kf_window_years`: length of the first part of each person's kidney failure
    whose occupancy is also reported separately (`extra["occ_f_recent"]`), so
    that a payer that carries only the first months of kidney-failure care can
    be separated from the one that carries the rest. Arrivals are mid-cycle;
    0 reports nothing."""
    if structure not in ("aft", "ph"):
        raise ValueError("structure must be 'aft' or 'ph'")
    if treat_from is not None and np.any(np.asarray(treat_from) < age0 - 1e-9):
        raise ValueError("treatment cannot start before the age the model starts")
    sizes = [np.asarray(getattr(inp, f)).size for f in inp.__dataclass_fields__
             if f not in ("discount_rate", "price_year")]
    sizes += [np.asarray(x).size for x in (treat_from, known_from) if x is not None]
    n = n or max(sizes)
    k = _arr(inp.untreated_shape, n)
    m = _arr(inp.untreated_median, n)
    d0 = _arr(inp.hazard_delay, n)
    if np.any(d0 < 0) or np.any(d0 >= m):
        raise ValueError("hazard_delay must be at least 0 and below the untreated median")
    t0 = _arr(inp.hazard_truncation, n)
    if np.any(t0 < 0) or np.any(t0 >= m):
        raise ValueError("hazard_truncation must be at least 0 and below the untreated median")
    if np.any((d0 > 0) & (t0 > 0)):
        raise ValueError("hazard_delay and hazard_truncation are alternatives: set one")
    lam = (m - d0) / (math.log(2.0) ** (1.0 / k))
    h_cut = _cum_hazard(t0, lam, k)       # 0 where there is no truncation

    def H0(x):
        """Cumulative hazard of the untreated curve at (clock) age x."""
        return np.maximum(_cum_hazard(x - d0, lam, k) - h_cut, 0.0)
    f = _arr(inp.speed_when_treated, n)
    hr = _arr(inp.hazard_ratio_when_treated, n)
    if np.any(f <= 0) or np.any(hr <= 0):
        raise ValueError("treatment speed and hazard ratio must be positive")
    dur = _arr(inp.effect_years, n)
    if np.any(~(dur > 0)):
        raise ValueError("effect_years must be positive (infinity: a lifelong effect)")
    # treatment start and the age the condition becomes known may differ by draw (arrays) or be common (scalars)
    s = None if treat_from is None else _arr(treat_from, n)
    known_at = None if known_from is None else _arr(known_from, n)

    def Hc(t):
        t = float(t)
        base = H0(t)
        if s is None:
            return base
        if structure == "aft":
            return np.where(t <= s, base, H0(tau(t)))
        hs = H0(s)
        he = H0(np.minimum(t, s + dur))           # the hazard regime changes back at s + D
        return np.where(t <= s, base, hs + hr * (he - hs) + (base - he))

    def tau(t):
        """Biological (progression) time under AFT: slowed for the first `effect_years` after s."""
        if s is None:
            return np.full(n, t, dtype=float)
        dt = np.maximum(t - s, 0.0)
        return np.where(t <= s, t, s + f * np.minimum(dt, dur) + np.maximum(dt - dur, 0.0))

    def _p_late(t):
        if structure == "aft":
            tt = tau(t)
            hl = H0(tt + L) - H0(tt)
        else:
            hl = H0(t + L) - H0(t)
            if s is not None:
                # the regime in force at t, for the whole window (as for the start of treatment, a later change of regime,
                # here the end of a limited effect, is not anticipated)
                hl = np.where((t >= s) & (t < s + dur), hr * hl, hl)
        return 1.0 - np.exp(-np.maximum(hl, 0.0))

    mx = male_mortality()
    a0 = int(math.floor(age0))
    cycles = HORIZON_AGE - a0
    L = _arr(inp.late_ckd_years, n)
    u_e, u_l = _arr(inp.u_early, n), _arr(inp.u_late_ckd, n)
    w = _arr(inp.share_transplant, n)
    u_f = w * _arr(inp.u_transplant, n) + (1 - w) * _arr(inp.u_dialysis, n)
    c_f = w * _arr(inp.cost_transplant_year, n) + (1 - w) * _arr(inp.cost_dialysis_year, n)
    m_f = w * _arr(inp.mortality_transplant, n) + (1 - w) * _arr(inp.mortality_dialysis, n)
    c_mon, c_drug = _arr(inp.cost_monitoring_year, n), _arr(inp.cost_drug_year, n)
    c_late = _arr(inp.cost_late_ckd_year, n)
    c_bg = _arr(inp.cost_background_year, n)
    r = float(inp.discount_rate)

    h0 = Hc(float(a0))
    alive_pre = np.ones(n)
    alive_f = np.zeros(n)
    eskd_cum = np.zeros(n)
    costs = np.zeros((n, cycles))
    qalys = np.zeros((n, cycles))
    eskd_by = np.zeros((n, cycles))
    pvc = np.zeros(n)
    pvq = np.zeros(n)
    occ_f_all = np.zeros((n, cycles))
    occ_pre_all = np.zeros((n, cycles))
    occ_treated = np.zeros((n, cycles))
    occ_recent = np.zeros((n, cycles))
    W = float(kf_window_years)
    arrivals: list[list] = []     # [survivors at the start of the cycle, cycles since arrival]
    for i in range(cycles):
        a = a0 + i
        h1, h2 = Hc(float(a)), Hc(float(a + 1))
        p_fail = 1.0 - np.exp(-np.maximum(h2 - h1, 0.0))
        # P(late CKD | not failed by a), WITHOUT anticipating a future change
        # of regime (a treatment that starts later cannot change today's
        # kidney state). AFT: late CKD is the last L years of the progression
        # clock tau (biological time, continuous at the start of treatment),
        # so a treated person spends L / f calendar years there. PH: the
        # hazard regime in force at age a.
        p_late = _p_late(float(a))
        bg = mx[min(a, 120)] if background_mortality else 0.0
        m_pre = 1.0 - math.exp(-bg)
        m_post = 1.0 - np.exp(-np.maximum(m_f, bg))
        pre_end = alive_pre * (1 - m_pre) * (1 - p_fail)
        to_f = alive_pre * (1 - m_pre) * p_fail
        f_end = alive_f * (1 - m_post) + to_f
        occ_pre = 0.5 * (alive_pre + pre_end)
        occ_f = 0.5 * (alive_f + f_end)
        occ_f_all[:, i] = occ_f
        if W > 0.0:
            # share of each arrival cohort's occupancy that falls inside the first W
            # years of its kidney failure: cohort arrives mid-cycle (cycle j = 0 covers
            # durations 0 to 0.5, cycle j >= 1 covers j - 0.5 to j + 0.5)
            rec = np.zeros(n)
            for c in arrivals:
                j = c[1]
                surv_end = c[0] * (1 - m_post)
                frac = min(max(W - (j - 0.5), 0.0), 1.0)
                rec = rec + frac * 0.5 * (c[0] + surv_end)
                c[0], c[1] = surv_end, j + 1
            rec = rec + min(W / 0.5, 1.0) * 0.5 * to_f
            occ_recent[:, i] = rec
            arrivals.append([to_f.copy(), 1])
            arrivals = [c for c in arrivals if c[1] - 0.5 < W]
        known = np.zeros(n, bool) if known_at is None else (a + 0.5 >= known_at)
        treated = np.zeros(n, bool) if s is None else (a + 0.5 >= s)
        occ_pre_all[:, i] = occ_pre
        occ_treated[:, i] = occ_pre * treated
        c_pre = (c_mon * known + c_drug * treated
                 + c_late * p_late + c_bg * (1 - p_late))
        u_pre = u_e * (1 - p_late) + u_l * p_late
        qa = occ_pre * u_pre + occ_f * u_f
        co = occ_pre * c_pre + occ_f * c_f
        qalys[:, i], costs[:, i] = qa, co
        d = (1.0 + r) ** -(i + 0.5)
        pvq += qa * d
        pvc += co * d
        eskd_cum = eskd_cum + to_f
        eskd_by[:, i] = eskd_cum
        alive_pre, alive_f = pre_end, f_end
    return CohortResult(pvc, pvq, costs, qalys, eskd_by,
                        {"p_failure_free_at_start": np.exp(-h0), "occ_f": occ_f_all,
                         "occ_f_recent": occ_recent, "occ_pre": occ_pre_all,
                         "occ_treated": occ_treated})


def world_b(age0: float, inp: Inputs, timing: DiagnosisTiming, *, lag: float,
            structure: str = "aft", n: int | None = None) -> CohortResult:
    """Usual care: the expectation over the diagnosis-age distribution,
    conditioned on the person being undiagnosed at `age0`."""
    d = timing.conditional_after(age0)
    parts = []
    for t, p in zip(d.ages, d.probs):
        if p <= 0:
            continue
        start = max(float(t) + lag, age0)
        parts.append((p, cohort(age0, inp, treat_from=start, known_from=start,
                                structure=structure, n=n)))
    if d.p_never > 0:
        parts.append((d.p_never, cohort(age0, inp, treat_from=None, known_from=None,
                                         structure=structure, n=n)))
    tot = sum(p for p, _ in parts)
    pv_c = sum(p * c.pv_cost for p, c in parts) / tot
    pv_q = sum(p * c.pv_qaly for p, c in parts) / tot
    costs = sum(p * c.costs for p, c in parts) / tot
    qalys = sum(p * c.qalys for p, c in parts) / tot
    eskd = sum(p * c.eskd_by_age for p, c in parts) / tot
    return CohortResult(pv_c, pv_q, costs, qalys, eskd,
                        {"timing_mean_age": d.mean_age_if_diagnosed(),
                         "p_never": d.p_never})


def world_a(age0: float, inp: Inputs, *, lag: float, structure: str = "aft",
            n: int | None = None) -> CohortResult:
    start = age0 + lag
    return cohort(age0, inp, treat_from=start, known_from=age0,
                  structure=structure, n=n)


def to_stream(res: CohortResult, age0: float, price_year: int, label: str,
              draw: int = 0) -> Stream:
    q = tuple(float(x) for x in res.qalys[draw])
    c = tuple(float(x) for x in res.costs[draw])
    return Stream(float(int(math.floor(age0))), c, q, price_year, label)


def incremental_value(age0: float, inp: Inputs, timing: DiagnosisTiming, *,
                      lag: float, structure: str = "aft", wtp: float = _param_value("wtp_per_qaly"),
                      n: int | None = None) -> dict:
    a = world_a(age0, inp, lag=lag, structure=structure, n=n)
    b = world_b(age0, inp, timing, lag=lag, structure=structure, n=n)
    dq, dc = a.pv_qaly - b.pv_qaly, a.pv_cost - b.pv_cost
    return {"dqaly": dq, "dcost": dc, "nmb": wtp * dq - dc, "world_a": a, "world_b": b}


def speed_from_progression_hr(hr: float, shape: float) -> float:
    """AFT speed implied by a hazard ratio on a Weibull(shape) progression
    process: HR = f ** shape  =>  f = HR ** (1 / shape)."""
    if hr <= 0 or shape <= 0:
        raise ValueError("hr and shape must be positive")
    return hr ** (1.0 / shape)


def speed_from_registry_medians(untreated_median: float, treated_median: float,
                                start_age: float) -> float:
    """AFT speed that turns an untreated median failure age into a treated one
    when treatment starts at `start_age`: m_t = s + (m_u - s) / f."""
    if not (start_age < untreated_median < treated_median):
        raise ValueError("need start age < untreated median < treated median")
    return (untreated_median - start_age) / (treated_median - start_age)
