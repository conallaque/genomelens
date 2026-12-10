# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Published is not precise, and a point estimate can hide its interval.

WHAT THIS CATCHES. A dramatic point estimate resting on ten events is
not the same object as a tight estimate from thousands, and nothing in
the qualification layer could tell them apart. Both arrived as a single
number with a citation.

THREE QUESTIONS, ASKED SEPARATELY.

    Does the interval cross the null? Then no point estimate follows
    from it, however favorable the center.

    Can plausible uncertainty reverse the economic direction? A result
    that can be positive or negative under its own interval is not
    robust, whatever its central value says.

    How many events is it built on? Two against eight is a real
    comparison and a fragile one, and the fragility does not show in
    the ratio.

WHY THE SIGN TEST MATTERS MOST HERE. Several inputs to this engine carry
intervals spanning an order of magnitude or more -- the reconstructed
exposure brackets run 7.5 to 38-fold. An expected value weighted by a
probability known that loosely can land on either side of zero, and
publishing its midpoint as though the sign were settled is the specific
overclaim this gate exists to stop.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.precision_gate` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.precision_gate"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "precision_gate", _sys.modules[__name__])

import math
from dataclasses import dataclass
from enum import Enum

#: Below this, a comparison is fragile however dramatic its ratio.
SPARSE_EVENT_THRESHOLD = 20


class Precision(str, Enum):
    TIGHT = "TIGHT"
    WIDE_BUT_DIRECTIONAL = "WIDE_BUT_DIRECTIONAL"
    CROSSES_NULL = "CROSSES_NULL"
    SPARSE_EVENT_EVIDENCE = "SPARSE_EVENT_EVIDENCE"
    SIGN_CHANGING = "SIGN_CHANGING"
    UNCHARACTERIZED = "UNCHARACTERIZED"

    @property
    def supports_a_robust_claim(self) -> bool:
        return self is Precision.TIGHT

    @property
    def supports_a_direction(self) -> bool:
        """A wide interval that still excludes the null tells you the
        direction and not the magnitude. That is worth saying."""
        return self in (Precision.TIGHT,
                        Precision.WIDE_BUT_DIRECTIONAL)


@dataclass(frozen=True)
class PrecisionAssessment:
    parameter: str
    point: float | None
    ci: tuple[float, float] | None
    null_value: float
    events_intervention: int | None
    events_comparator: int | None
    note: str

    @property
    def total_events(self) -> int | None:
        if self.events_intervention is None or self.events_comparator is None:
            return None
        return self.events_intervention + self.events_comparator

    @property
    def crosses_null(self) -> bool:
        if self.ci is None:
            return False
        return self.ci[0] < self.null_value < self.ci[1]

    @property
    def is_sparse(self) -> bool:
        t = self.total_events
        return t is not None and t < SPARSE_EVENT_THRESHOLD

    @property
    def spans_an_order_of_magnitude(self) -> bool:
        if self.ci is None or self.ci[0] <= 0:
            return False
        return self.ci[1] / self.ci[0] >= 10.0

    def classify(self) -> Precision:
        if self.ci is None:
            return Precision.UNCHARACTERIZED
        if self.crosses_null:
            return Precision.CROSSES_NULL
        if self.is_sparse:
            return Precision.SPARSE_EVENT_EVIDENCE
        if self.spans_an_order_of_magnitude:
            return Precision.WIDE_BUT_DIRECTIONAL
        return Precision.TIGHT


ASSESSMENTS: dict[str, PrecisionAssessment] = {
    "clopidogrel_effect": PrecisionAssessment(
        "TAILOR-PCI composite hazard ratio", 0.66, (0.43, 1.02), 1.0,
        None, None,
        "Crosses one. The center favors the intervention and the "
        "interval does not exclude no effect, so no point estimate "
        "follows from it."),
    "warfarin_bleeding": PrecisionAssessment(
        "GIFT major bleeding relative risk", 0.24, (0.05, 1.15), 1.0,
        2, 8,
        "TWO EVENTS AGAINST EIGHT. The ratio looks decisive and rests on "
        "ten events in total; it also crosses one. Either fact alone "
        "would block a robust claim."),
    "thiopurine_carrier_effect": PrecisionAssessment(
        "TOPIC per-carrier relative risk", 0.11, (0.01, 0.85), 1.0,
        None, None,
        "Excludes one, so the direction holds. The interval spans "
        "eighty-fold, so the magnitude does not."),
    "abacavir_effect": PrecisionAssessment(
        "PREDICT-1 immunologically confirmed hypersensitivity",
        0.0, (0.0, 0.0), 0.027, None, None,
        "Zero events against 2.7%, P<0.001, with a negative predictive "
        "value of 100%. The tightest evidence in the portfolio."),
    "exposure_clopidogrel": PrecisionAssessment(
        "reconstructed lifetime exposure", None, (0.0137, 0.4241), 0.0,
        None, None,
        "A thirty-onefold bracket. An expected value weighted by a "
        "probability known this loosely cannot have a settled sign."),
}


def assess(parameter: str) -> Precision:
    a = ASSESSMENTS.get(str(parameter))
    return Precision.UNCHARACTERIZED if a is None else a.classify()


def sign_can_change(nmb_low: float, nmb_high: float) -> bool:
    """True when the plausible range spans zero. A result that can be
    positive or negative is not robust whatever its center says."""
    return nmb_low < 0.0 < nmb_high or nmb_high < 0.0 < nmb_low


def nmb_range(wtp: float, qaly_ci: tuple[float, float],
              cost_ci: tuple[float, float]) -> tuple[float, float]:
    """Extreme corners of net benefit under both intervals.

    Deliberately the corners rather than a simulation: the question is
    whether the sign CAN change, and the corners answer it exactly.
    """
    corners = [wtp * q - c for q in qaly_ci for c in cost_ci]
    return min(corners), max(corners)


def audit() -> dict:
    from collections import Counter
    return {
        "parameters_assessed": len(ASSESSMENTS),
        "by_precision": dict(Counter(a.classify().value
                                     for a in ASSESSMENTS.values())),
        "supporting_a_robust_claim": sorted(
            k for k, a in ASSESSMENTS.items()
            if a.classify().supports_a_robust_claim),
        "sparse": sorted(k for k, a in ASSESSMENTS.items() if a.is_sparse),
        "crossing_null": sorted(k for k, a in ASSESSMENTS.items()
                                if a.crosses_null),
    }
