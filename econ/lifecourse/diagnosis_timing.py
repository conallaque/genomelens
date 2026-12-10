# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""When usual care would have found the condition, as a distribution.

Status: used by tools only; not on the production path (`validation/production_reachability.json`).

Early identification is valued against the age at which the condition would
otherwise have been recognized. A single invented diagnosis age makes the
answer an artifact of that age; a distribution built from sourced quantiles
(or stated as a labeled point for a structural scenario) carries the
uncertainty into the result.

A distribution may also hold mass that usual care never reaches within the
horizon (`p_never`), and it can be conditioned on the person being
undiagnosed at their current age -- someone found at 8 cannot have been
diagnosed at 5 in the world without the result, or there would be nothing to
find early.
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Callable


@dataclass(frozen=True)
class DiagnosisTiming:
    ages: tuple[float, ...]
    probs: tuple[float, ...]
    p_never: float = 0.0
    source: str = ""
    evidence_level: str = ""

    def __post_init__(self):
        if len(self.ages) != len(self.probs):
            raise ValueError("one probability per age")
        if any(b <= a for a, b in zip(self.ages, self.ages[1:])):
            raise ValueError("ages must be strictly increasing")
        if any(p < -1e-12 for p in self.probs) or self.p_never < -1e-12:
            raise ValueError("probabilities must be non-negative")
        tot = sum(self.probs) + self.p_never
        if abs(tot - 1.0) > 1e-9:
            raise ValueError(f"probabilities sum to {tot}, not 1")
        if any(a < 0 or a > 120 for a in self.ages):
            raise ValueError("diagnosis ages must be human ages")

    @classmethod
    def point(cls, age: float, *, source: str, evidence_level: str) -> "DiagnosisTiming":
        """A degenerate distribution: for a stated structural scenario only."""
        return cls((float(age),), (1.0,), 0.0, source, evidence_level)

    @classmethod
    def never(cls, *, source: str, evidence_level: str) -> "DiagnosisTiming":
        return cls((), (), 1.0, source, evidence_level)

    @classmethod
    def from_quantiles(cls, quantiles: dict[float, float], *, grid: float = 1.0,
                       p_never: float = 0.0, source: str,
                       evidence_level: str) -> "DiagnosisTiming":
        """Piecewise-linear CDF through sourced (cumulative probability -> age)
        points, discretized to `grid`-wide bins (mass placed at bin midpoints).
        Must include cumulative 0 (youngest age) and 1 (oldest age) of the
        DIAGNOSED part; `p_never` is held apart."""
        pts = sorted((float(p), float(a)) for p, a in quantiles.items())
        if pts[0][0] != 0.0 or pts[-1][0] != 1.0:
            raise ValueError("quantiles must include 0 and 1")
        if any(b[1] < a[1] for a, b in zip(pts, pts[1:])):
            raise ValueError("ages must not decrease with cumulative probability")

        def cdf(age):
            if age <= pts[0][1]:
                return 0.0
            if age >= pts[-1][1]:
                return 1.0
            for (p0, a0), (p1, a1) in zip(pts, pts[1:]):
                if a0 <= age <= a1:
                    return p0 if a1 == a0 else p0 + (p1 - p0) * (age - a0) / (a1 - a0)
            return 1.0

        lo, hi = pts[0][1], pts[-1][1]
        n = max(1, int(math.ceil((hi - lo) / grid - 1e-12)))
        ages, probs = [], []
        for i in range(n):
            a0, a1 = lo + i * grid, min(hi, lo + (i + 1) * grid)
            m = (cdf(a1) - cdf(a0)) * (1.0 - p_never)
            if m > 0:
                ages.append(round((a0 + a1) / 2.0, 10))
                probs.append(m)
        s = sum(probs)
        probs = [p * (1.0 - p_never) / s for p in probs] if s > 0 else probs
        return cls(tuple(ages), tuple(probs), p_never, source, evidence_level)

    def conditional_after(self, age: float) -> "DiagnosisTiming":
        """Given the person is undiagnosed at `age`: mass below `age` is
        removed and the rest renormalized.

        If the distribution puts no mass at or after `age` (and none on
        'never'), being undiagnosed at `age` is impossible under it. That is
        an input contradiction -- for example a 'known already' scenario
        passed as a diagnosis at age 0 -- and it raises: silently reading it
        as 'never diagnosed' would hand the comparator the latest possible
        diagnosis and the early result its largest value."""
        keep = [(a, p) for a, p in zip(self.ages, self.probs) if a >= age]
        tot = sum(p for _, p in keep) + self.p_never
        if tot <= 0:
            raise ValueError(
                f"undiagnosed at age {age:g} is impossible under this distribution "
                "(all diagnosed mass lies earlier and p_never is 0); state the "
                "scenario explicitly instead of conditioning")
        return DiagnosisTiming(tuple(a for a, _ in keep),
                               tuple(p / tot for _, p in keep),
                               self.p_never / tot, self.source, self.evidence_level)

    def expect(self, fn: Callable[[float | None], float]) -> float:
        """E[fn(T)], with T = None for 'never within the horizon'."""
        v = sum(p * fn(a) for a, p in zip(self.ages, self.probs))
        if self.p_never > 0:
            v += self.p_never * fn(None)
        return v

    def mean_age_if_diagnosed(self) -> float | None:
        s = sum(self.probs)
        return None if s <= 0 else sum(a * p for a, p in zip(self.ages, self.probs)) / s

    def quantile(self, q: float) -> float | None:
        """Age by which a fraction q of the DIAGNOSED mass is diagnosed."""
        s = sum(self.probs)
        if s <= 0:
            return None
        acc = 0.0
        for a, p in zip(self.ages, self.probs):
            acc += p / s
            if acc >= q - 1e-12:
                return a
        return self.ages[-1]
