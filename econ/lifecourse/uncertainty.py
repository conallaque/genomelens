# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Distributions for probabilistic sensitivity analysis, seeded and checked.

Status: used by tests only; not on the production path (`validation/production_reachability.json`).

The distribution families follow standard practice: beta for probabilities
and utilities, gamma (or lognormal) for positive costs, lognormal for ratios.
Each constructor is parameterized from what a source reports (a mean and
standard error, or a point estimate and a 95% interval), and the draws are
checked so an impossible value -- a probability above 1, a negative cost, a
utility above 1 -- fails loudly instead of flowing into a result.

`convergence` re-runs a vectorized model at increasing draw counts with one
seed so the stability of the mean, median, probability positive and the
95% interval can be inspected rather than assumed.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

Z95 = 1.959963984540054


def beta_from_mean_se(mean: float, se: float) -> tuple[float, float]:
    if not (0.0 < mean < 1.0) or se <= 0:
        raise ValueError("beta needs 0 < mean < 1 and se > 0")
    var = se * se
    if var >= mean * (1.0 - mean):
        raise ValueError("se too large for a beta distribution with this mean")
    k = mean * (1.0 - mean) / var - 1.0
    return mean * k, (1.0 - mean) * k


def gamma_from_mean_se(mean: float, se: float) -> tuple[float, float]:
    """(shape, scale)."""
    if mean <= 0 or se <= 0:
        raise ValueError("gamma needs mean > 0 and se > 0")
    shape = (mean / se) ** 2
    return shape, mean / shape


def lognormal_from_ci(point: float, lo: float, hi: float) -> tuple[float, float]:
    """(mu, sigma) on the log scale from a point estimate and 95% interval."""
    if not (0 < lo <= point <= hi):
        raise ValueError("lognormal needs 0 < lo <= point <= hi")
    return math.log(point), (math.log(hi) - math.log(lo)) / (2.0 * Z95)


@dataclass(frozen=True)
class Dist:
    name: str
    family: str            # beta | gamma | lognormal | uniform | fixed
    params: tuple
    kind: str              # probability | utility | cost | ratio | years | other
    source: str = ""

    def draw(self, rng: np.random.Generator, n: int) -> np.ndarray:
        f, p = self.family, self.params
        if f == "beta":
            x = rng.beta(p[0], p[1], n)
        elif f == "gamma":
            x = rng.gamma(p[0], p[1], n)
        elif f == "lognormal":
            x = rng.lognormal(p[0], p[1], n)
        elif f == "uniform":
            x = rng.uniform(p[0], p[1], n)
        elif f == "fixed":
            x = np.full(n, float(p[0]))
        else:
            raise ValueError(f"unknown family {f}")
        _check(self, x)
        return x


def _check(d: Dist, x: np.ndarray):
    if not np.all(np.isfinite(x)):
        raise ValueError(f"{d.name}: non-finite draw")
    if d.kind in ("probability",) and (x.min() < 0 or x.max() > 1):
        raise ValueError(f"{d.name}: probability draw outside [0, 1]")
    if d.kind == "utility" and x.max() > 1.0:
        raise ValueError(f"{d.name}: utility draw above 1")
    if d.kind in ("cost", "years", "ratio") and x.min() < 0:
        raise ValueError(f"{d.name}: negative {d.kind} draw")


@dataclass
class PsaSummary:
    n: int
    seed: int
    mean: float
    median: float
    p_positive: float
    p025: float
    p975: float
    extra: dict = field(default_factory=dict)


def summarize(values: np.ndarray, *, n: int, seed: int) -> PsaSummary:
    v = np.asarray(values, dtype=float)
    return PsaSummary(n, seed, float(v.mean()), float(np.median(v)),
                      float((v > 0).mean()), float(np.quantile(v, 0.025)),
                      float(np.quantile(v, 0.975)))


def draw_all(dists: list[Dist], n: int, seed: int) -> dict[str, np.ndarray]:
    """One generator per call, consumed in the given order: identical inputs
    and seed reproduce identical draws."""
    rng = np.random.default_rng(seed)
    return {d.name: d.draw(rng, n) for d in dists}


def convergence(model, dists: list[Dist], *, seed: int,
                ns: tuple[int, ...] = (1_000, 10_000, 50_000)) -> list[PsaSummary]:
    """`model(draws: dict[str, ndarray]) -> ndarray of NMB per draw`."""
    out = []
    for n in ns:
        draws = draw_all(dists, n, seed)
        out.append(summarize(model(draws), n=n, seed=seed))
    return out


def ceac(nmb_at_wtp: dict[float, np.ndarray]) -> list[tuple[float, float]]:
    """Probability that the strategy is cost-effective (NMB > 0) at each WTP."""
    return [(w, float((np.asarray(v) > 0).mean())) for w, v in sorted(nmb_at_wtp.items())]
