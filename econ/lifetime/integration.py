# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""How a survival curve becomes life-years, and which rule is right.

THE SOPHISTICATED RULE WAS THE WRONG ONE, and the only reason anyone
found out is that the vendored table ships the publisher's own life
expectancy to check against. Measured across all 240 sex/age rows of
the SSA 2023 table -- reconstructing e_x from q_x and comparing to the
published column -- see `tools/integration_benchmark.py` for the live
figures, which are generated rather than transcribed.

TWO SEPARATE PROBLEMS SIT IN THE LEGACY RULE and only one is an
outright error. First, its weight vector is one position out of phase,
so it sums to n - 2/3 rather than n; a weight vector that does not sum
to the interval length is not a quadrature rule for that interval.
Correcting the phase removes almost all of the resulting error.

Second, and it survives the correction: Simpson's 1/3 is the better
rule for integrating a smooth analytic function, and a life table is
not one. A life table DEFINES person-years lived as
L_x = (l_x + l_{x+1}) / 2 under deaths distributed uniformly across
the year of age -- which is the trapezoid, exactly. So the trapezoidal
rule here is not "the numerically best approximation" that happened to
win a bake-off. It is the convention the published e_x was constructed
with, and agreement with it is the thing being validated. Simpson's
also cannot integrate an odd number of intervals at all, and a life
table hits an odd count at every other start age.

WHY THE LEGACY RULE IS NOT CALLED "WRONG" HERE. Historical results and
an external replication cross-check depend on reproducing it exactly.
It is `LEGACY_NONVALIDATED_INTEGRATION`: reproducible, useful for that
purpose, and not admissible for a new scientific claim. Those are
different judgments and collapsing them would either break
reproducibility or launder a defect into evidence.
"""
from __future__ import annotations

from dataclasses import dataclass
from enum import Enum


class IntegrationValidationStatus(str, Enum):
    """What an integration convention has earned."""

    VALIDATED_FOR_LIFE_TABLE = "VALIDATED_FOR_LIFE_TABLE"
    #: Mathematically sound quadrature, not the life-table convention.
    #: Sound and unvalidated are different claims.
    NUMERICAL_COMPARISON_ONLY = "NUMERICAL_COMPARISON_ONLY"
    #: Reproduces historical output. Not admissible for new claims.
    LEGACY_NONVALIDATED_INTEGRATION = "LEGACY_NONVALIDATED_INTEGRATION"

    @property
    def permits_new_scientific_claim(self) -> bool:
        return self is IntegrationValidationStatus.VALIDATED_FOR_LIFE_TABLE


@dataclass(frozen=True)
class _RuleMeta:
    validated_for_life_table: bool
    production_allowed: str
    status: IntegrationValidationStatus
    description: str
    known_limitations: tuple[str, ...]


class CycleCorrection(str, Enum):
    """Which within-cycle convention produced a life-year figure."""

    #: L_x = (l_x + l_{x+1})/2 under uniform deaths within the year of
    #: age. The life-table construction itself.
    TRAPEZOIDAL_LIFE_TABLE = "TRAPEZOIDAL_LIFE_TABLE"
    #: Composite Simpson's 1/3, phase-correct, weights summing to n.
    SIMPSON_1_3 = "SIMPSON_1_3"
    #: The transcription in `econ/engine.py::simpson_weights`.
    LEGACY_DARTH = "LEGACY_DARTH"
    #: No correction at all. Charges a full cycle of reward to people
    #: who died partway through it.
    NONE = "NONE"

    @property
    def meta(self) -> _RuleMeta:
        return _RULE_META[self]

    @property
    def validated_for_life_table(self) -> bool:
        return self.meta.validated_for_life_table

    @property
    def production_allowed(self) -> str:
        return self.meta.production_allowed

    @property
    def integration_validation_status(self) -> IntegrationValidationStatus:
        return self.meta.status

    @property
    def is_validated(self) -> bool:
        """Retained name; delegates so there is one source of truth."""
        return self.validated_for_life_table


_RULE_META: dict[CycleCorrection, _RuleMeta] = {
    CycleCorrection.TRAPEZOIDAL_LIFE_TABLE: _RuleMeta(
        validated_for_life_table=True,
        production_allowed="yes, for validated lifetime output",
        status=IntegrationValidationStatus.VALIDATED_FOR_LIFE_TABLE,
        description=(
            "Trapezoidal within each year of age, which is the life-table "
            "L_x = (l_x + l_{x+1})/2 under deaths uniformly distributed "
            "across the year. This is the convention the published e_x "
            "column was constructed with, not an approximation to it."),
        known_limitations=(
            "Assumes deaths are uniform within each year of age. That holds "
            "poorly in infancy, where mortality is concentrated in the first "
            "days and weeks, so age 0 is the weakest point of the "
            "reconstruction.",
            "Cannot reconstruct the open-ended final interval from q_x "
            "alone -- see the tail-closure marker on every result.",
        )),
    CycleCorrection.SIMPSON_1_3: _RuleMeta(
        validated_for_life_table=False,
        production_allowed="scenario and numerical comparison only",
        status=IntegrationValidationStatus.NUMERICAL_COMPARISON_ONLY,
        description=(
            "Composite Simpson's 1/3 with h=1, phase-correct, weights "
            "summing to the interval length. Mathematically sound "
            "quadrature and a better rule than the trapezoid for a smooth "
            "analytic integrand."),
        known_limitations=(
            "A life table is not a smooth analytic integrand: its L_x is "
            "DEFINED as the trapezoid, so a better quadrature rule moves "
            "AWAY from the published answer rather than toward it.",
            "Undefined for an odd number of intervals, which a "
            "single-year-of-age life table reaches at every other start age.",
        )),
    CycleCorrection.LEGACY_DARTH: _RuleMeta(
        validated_for_life_table=False,
        production_allowed="legacy compatibility only",
        status=IntegrationValidationStatus.LEGACY_NONVALIDATED_INTEGRATION,
        description=(
            "The weight vector produced by `econ/engine.py::simpson_weights`, "
            "transcribed from `darthtools::gen_wcc`. Retained because "
            "historical output and an external replication cross-check "
            "depend on reproducing it exactly."),
        known_limitations=(
            "Its interior weights are one position out of phase, so the "
            "vector sums to n - 2/3 instead of n. A weight vector that does "
            "not sum to the interval length does not integrate over that "
            "interval, so every total it produces is scaled.",
            "Measured against the published e_x column it is roughly two "
            "orders of magnitude further away than the trapezoidal rule.",
            "NOT admissible for a new scientific claim. Reproducibility and "
            "validity are different properties.",
        )),
    CycleCorrection.NONE: _RuleMeta(
        validated_for_life_table=False,
        production_allowed="no",
        status=IntegrationValidationStatus.NUMERICAL_COMPARISON_ONLY,
        description="No within-cycle correction.",
        known_limitations=(
            "Charges a full cycle of reward to people who transitioned "
            "partway through it, biasing every total upward.",
        )),
}


class TailTreatment(str, Enum):
    """How the open-ended final interval was handled.

    Kept on the result because the two options are not interchangeable
    and the difference is a borrowed published value.
    """

    #: The source's own e_x at the terminal age was used to close the
    #: final interval. Exact, and it imports one published number.
    TAIL_CLOSED_USING_PUBLISHED_EX = "TAIL_CLOSED_USING_PUBLISHED_EX"
    #: Truncated at the last tabulated age using q_x alone. Borrows
    #: nothing and understates, materially only near the terminal age.
    OPEN_INTERVAL_APPROXIMATION = "OPEN_INTERVAL_APPROXIMATION"


def weights(n_cycles: int, rule: CycleCorrection) -> list[float]:
    """Within-cycle weights over ``n_cycles + 1`` points."""
    if n_cycles < 1:
        raise ValueError(f"n_cycles must be >= 1, got {n_cycles}")

    if rule is CycleCorrection.TRAPEZOIDAL_LIFE_TABLE:
        return [0.5] + [1.0] * (n_cycles - 1) + [0.5]

    if rule is CycleCorrection.NONE:
        return [1.0] * (n_cycles + 1)

    if rule is CycleCorrection.SIMPSON_1_3:
        if n_cycles % 2:
            raise ValueError(
                f"Simpson's 1/3 needs an even number of intervals, got "
                f"{n_cycles}. A single-year life table reaches an odd count "
                f"at every other start age, which is one reason it is not "
                f"the convention used for validated output.")
        w = [0.0] * (n_cycles + 1)
        w[0] = w[n_cycles] = 1.0 / 3.0
        for i in range(1, n_cycles):
            w[i] = 4.0 / 3.0 if i % 2 == 1 else 2.0 / 3.0
        return w

    if rule is CycleCorrection.LEGACY_DARTH:
        from econ.methods.engine import simpson_weights
        return list(simpson_weights(n_cycles))

    raise ValueError(f"unhandled rule {rule}")


def weight_mass(n_cycles: int, rule: CycleCorrection) -> float:
    return sum(weights(n_cycles, rule))


def validate_weights(w: list[float], n_cycles: int) -> None:
    """A quadrature rule's weights must sum to the interval length.

    The single check that would have caught the legacy defect the day
    it was written, with no published table needed to compare against.
    """
    total = sum(w)
    if abs(total - n_cycles) > 1e-9:
        raise ValueError(
            f"weights sum to {total:.6f} over {n_cycles} cycles. A weight "
            f"vector that does not sum to the interval length does not "
            f"integrate over that interval, so every total it produces is "
            f"scaled by {total / n_cycles:.6f}.")


def integrate(values: list[float],
              rule: CycleCorrection = CycleCorrection.TRAPEZOIDAL_LIFE_TABLE
              ) -> float:
    """Integrate a per-cycle series under an explicit convention.

    The rule is a named argument with the VALIDATED default, so nothing
    downstream can acquire an unvalidated convention by omission.
    """
    n = len(values) - 1
    if n < 1:
        return 0.0
    w = weights(n, rule)
    if rule.validated_for_life_table:
        validate_weights(w, n)
    return sum(v * wi for v, wi in zip(values, w))
