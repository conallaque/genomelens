# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""World A (the genomic result is known) against World B (it is not).

Status: used by tests only; not on the production path (`validation/production_reachability.json`).

The quantity of interest is never the cost of a disease. It is what CHANGES
because a result is available: the same person, two worlds, the difference.
A comparison here carries the decisions taken in each world (what is done,
and at what age) beside the outcome streams, so two checks become possible:

  * if both worlds take the same actions at the same ages, the increment must
    be zero -- any value left over is a modeling error, not information value;
  * no incremental cost or QALY may appear before the first age at which the
    worlds' decisions diverge (a benefit cannot precede its cause).
"""
from __future__ import annotations

from dataclasses import dataclass

from .streams import Stream, check_temporal_causality, incremental


@dataclass(frozen=True)
class Action:
    """A decision taken in one world. `age` None: never, within the horizon."""
    name: str
    age: float | None


@dataclass(frozen=True)
class World:
    label: str
    actions: tuple[Action, ...]
    stream: Stream


@dataclass(frozen=True)
class Counterfactual:
    with_information: World
    without_information: World

    def __post_init__(self):
        a, b = self.with_information.stream, self.without_information.stream
        if abs(a.start_age - b.start_age) > 1e-9 or a.price_year != b.price_year:
            raise ValueError("both worlds must start at the same age, in one price year")
        for w in (self.with_information, self.without_information):
            names = [x.name for x in w.actions]
            if len(names) != len(set(names)):
                raise ValueError(f"{w.label}: an action appears twice")

    def divergence_age(self) -> float | None:
        """The earliest age at which the two worlds' decisions differ (None if
        they take the same actions at the same ages)."""
        a = {x.name: x.age for x in self.with_information.actions}
        b = {x.name: x.age for x in self.without_information.actions}
        ages = []
        for name in set(a) | set(b):
            x, y = a.get(name), b.get(name)
            if x == y:
                continue
            ages += [v for v in (x, y) if v is not None]
        if not ages:
            # a name present in one world only with age None in the other is
            # still the same decision ("never"), so no divergence
            return None
        return min(ages)

    def incremental(self) -> Stream:
        return incremental(self.with_information.stream,
                           self.without_information.stream,
                           label=f"{self.with_information.label} vs "
                                 f"{self.without_information.label}")

    def validate(self, tol: float = 1e-9) -> list[str]:
        problems = []
        inc = self.incremental()
        d = self.divergence_age()
        if d is None:
            if any(abs(c) > tol for c in inc.costs) or any(abs(q) > tol for q in inc.qalys):
                problems.append("the two worlds take the same actions at the same "
                                "ages but their outcomes differ: incremental value "
                                "must be zero")
        else:
            problems += check_temporal_causality(inc, intervention_age=d, tol=tol)
        return problems
