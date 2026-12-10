# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Probabilistic sensitivity analysis, restricted to parameters that have a
published interval.

The rule that makes this worth running: a distribution may only be sampled
where the SOURCE gives a range. `econ/params.py` records `low` and `high` for
its derived and published parameters, and those are the only intervals used
here. Inventing a plus-or-minus-20% band around an unsourced point estimate
would produce a confidence interval on a guess, which is worse than no
interval at all because it looks like evidence.

Where a parameter has no published interval the pathway gets SCENARIO BOUNDS
instead -- stipulated, labeled, and not presented as a distribution.

PSA never changes the deterministic answer. It is run alongside the point
estimate, not in place of it, and `deterministic` is carried through the
result so the two can be compared directly.
"""

from __future__ import annotations
# Restructure Phase 5: `econ.psa` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.psa"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "psa", _sys.modules[__name__])

import random
import statistics
from dataclasses import dataclass, field


@dataclass(frozen=True)
class SampledParameter:
    """One parameter with a published interval."""

    name: str
    point: float
    low: float
    high: float
    source: str
    dist: str = "uniform"

    def draw(self, rng: random.Random) -> float:
        if self.dist == "triangular":
            return rng.triangular(self.low, self.high, self.point)
        return rng.uniform(self.low, self.high)


@dataclass(frozen=True)
class PsaResult:
    deterministic: float | None
    mean: float | None
    median: float | None
    p2_5: float | None
    p97_5: float | None
    p_positive: float | None
    n_iterations: int
    sampled: tuple[str, ...] = ()
    refused: tuple[str, ...] = ()
    note: str = ""

    @property
    def is_runnable(self) -> bool:
        return self.mean is not None

    def as_dict(self) -> dict:
        return {
            "deterministic": self.deterministic,
            "mean": self.mean, "median": self.median,
            "interval_95": (None if self.p2_5 is None
                            else [self.p2_5, self.p97_5]),
            "p_nmb_positive": self.p_positive,
            "n_iterations": self.n_iterations,
            "sampled_parameters": list(self.sampled),
            "refused_parameters": list(self.refused),
            "note": self.note,
        }


def run_psa(fn, parameters: list[SampledParameter], *,
            refused: tuple[str, ...] = (), deterministic: float | None = None,
            n: int = 10_000, seed: int = 20260910) -> PsaResult:
    """Sample the parameters that have intervals and evaluate `fn`.

    `fn` receives a dict of parameter name -> drawn value and returns an NMB.
    `refused` names the parameters deliberately NOT sampled because no
    published interval exists; they are reported so the interval cannot be
    mistaken for a full uncertainty characterization.
    """
    if not parameters:
        return PsaResult(deterministic, None, None, None, None, None, 0,
                         refused=refused,
                         note="no parameter carries a published interval, so "
                              "no distribution may be sampled")
    rng = random.Random(seed)
    draws = []
    for _ in range(n):
        vals = {p.name: p.draw(rng) for p in parameters}
        draws.append(fn(vals))
    draws.sort()
    lo = draws[int(0.025 * len(draws))]
    hi = draws[int(0.975 * len(draws)) - 1]
    return PsaResult(
        deterministic=deterministic,
        mean=round(statistics.fmean(draws), 2),
        median=round(statistics.median(draws), 2),
        p2_5=round(lo, 2), p97_5=round(hi, 2),
        p_positive=round(sum(1 for d in draws if d > 0) / len(draws), 4),
        n_iterations=n,
        sampled=tuple(p.name for p in parameters), refused=refused,
        note="only parameters with a published interval are sampled; see "
             "refused_parameters for what is not characterized")


# ── HFE: the one pathway whose sourced parameters all carry intervals ─────
def hfe_psa(n: int = 10_000) -> PsaResult:
    """PSA over the HFE iron pathway's three sourced parameters.

    The two PENETRANCES are refused, not sampled. That is the whole point:
    the intervals below characterize uncertainty in the treatment effect,
    the complication cost and the QALY loss, and they say nothing about the
    two probabilities that actually dominate the result. An interval that
    excluded the dominant uncertainty would be misleading precision.
    """
    from econ.pathways.iron.hfe_iron_pathways import HFE_MODEL
    m = HFE_MODEL
    params = [
        SampledParameter("rrr", m.rrr, m.rrr_low, m.rrr_high,
                         m.rrr_source, dist="triangular"),
        SampledParameter("complication_cost", m.complication_cost,
                         m.complication_cost_low, m.complication_cost_high,
                         m.complication_cost_source, dist="triangular"),
        SampledParameter("qaly_loss", m.qaly_loss, m.qaly_loss_low,
                         m.qaly_loss_high, m.qaly_loss_source,
                         dist="triangular"),
    ]

    def nmb(v: dict) -> float:
        # Biochemical penetrance is held at the 0.25 lower bound of the
        # blended range, and clinical penetrance at 1.0 -- i.e. the
        # observed-expression arm. Held FIXED rather than sampled.
        return m._nmb(0.25, v["rrr"], v["complication_cost"], v["qaly_loss"])

    return run_psa(nmb, params,
                   refused=("biochemical penetrance (unsourced)",
                            "clinical penetrance given biochemical "
                            "expression (unsourced)",
                            "therapeutic phlebotomy cost (unsourced)"),
                   deterministic=None, n=n)


def cyp2c19_sensitivity(payoff: float | None = None) -> dict:
    """One-way sensitivity on the CYP2C19 trigger, NOT a PSA.

    Named honestly. `action_given_event = 1.0` is a guideline-certainty
    judgment declared as an upper bound, and the CDC event count has no
    published interval available here, so there is no distribution to
    sample. What can be shown is how the expected present value moves as the
    conditional link falls below its upper bound -- which is a sensitivity
    analysis, and calling it a PSA would overstate it.
    """
    from econ.research.pgx_triggers import CLOPIDOGREL_TRIGGER as t
    if payoff is None:
        # The pathway's own payoff, not a retyped copy of it.
        from econ.audit.attribution_model import ATTRIBUTIONS
        payoff = ATTRIBUTIONS["cyp2c19_clopidogrel"].payoff_if_triggered
    out = {}
    for frac in (1.0, 0.75, 0.50, 0.25):
        p = t.event_probability.value * frac
        out[f"action_given_event={frac:.2f}"] = round(
            p * payoff * t.discount_factor, 2)
    return {
        "deterministic": t.expected_present_value(payoff),
        "one_way": out,
        "note": "a one-way sensitivity, not a probabilistic analysis: no "
                "published interval exists for either link, so no "
                "distribution is sampled",
    }
