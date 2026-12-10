# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Age-banded BRCA1 penetrance, and the conditioning that makes it usable.

THE PAYWALL BLOCKER IS RESOLVED, by finding a different source rather
than by reconstructing the inaccessible one. The primary age-banded
curves sit behind a publisher paywall with no PMC deposit; a pooled
analysis (PMID 32676552, PMC7353955) publishes age-banded cumulative
penetrance WITH intervals in retrievable full text.

AND THE THREE CANDIDATE SOURCES ARE NOT INTERCHANGEABLE, which is the
finding that actually matters. They differ in how they handle
risk-reducing surgery, and that decides whether a model may multiply
the curve by a surgery effect at all:

  PMID 32676552  follow-up CENSORED at age of risk-reducing
                 oophorectomy. Approximates natural history, so a
                 surgery effect MAY be applied on top.
  PMID 42530926  NOT censored -- observed incidence already net of
                 whatever surgery the cohort had. Applying a surgery
                 effect to this DOUBLE-COUNTS the surgery. Usable as a
                 comparator-arm observation, never as penetrance.
  PMID 38333895  best ascertainment of the three (88% population or
                 hospital series) but an East Asian population whose
                 own authors say risks must be recalibrated to local
                 incidence. Not transportable to the US untouched.

So the choice of source is not a quality ranking. Picking the
best-ascertained curve and multiplying it by a surgery effect would be
a category error.

A VALIDITY FLAG INSIDE THE CHOSEN SOURCE. Its own study table
classifies the largest contributing cohort as a population-based
prospective cohort, while that cohort's own abstract reports
ascertainment through family clinics for 94% of participants and
population-based studies for 6%. Family ascertainment inflates
penetrance. The pooled estimate is therefore weighted by a study whose
ascertainment the pooling misdescribes, and the direction of that
error is upward. Recorded, not corrected.

PAST RISK MUST NOT RE-ENTER. A carrier starting the model at 50 has
already survived the 20-to-49 risk. Published penetrance is cumulative
FROM AGE 20, so using it directly at an index age of 50 would charge
her again for cancers she did not get. `conditional_remaining_risk`
does the conditioning, and it is NOT a subtraction of percentages:

    P(event in (a, b] | event-free at a) = (F(b) - F(a)) / (1 - F(a))

The denominator is the whole point. Subtracting cumulative
percentages understates remaining risk, and the error grows with index
age -- exactly where a lifetime model is most often run.
"""
from __future__ import annotations

from dataclasses import dataclass
from enum import Enum


class SurgeryHandling(str, Enum):
    """Whether a penetrance curve already contains surgery effects."""

    #: Follow-up censored at risk-reducing surgery. Natural-history-like.
    CENSORED_AT_SURGERY = "CENSORED_AT_SURGERY"
    #: Observed incidence net of surgery actually performed.
    NET_OF_OBSERVED_SURGERY = "NET_OF_OBSERVED_SURGERY"
    UNSTATED = "UNSTATED"

    @property
    def permits_applying_a_surgery_effect(self) -> bool:
        """Only a censored curve may be multiplied by a surgery effect.

        Applying one to a curve already net of surgery counts the
        surgery twice, and the result looks entirely plausible.
        """
        return self is SurgeryHandling.CENSORED_AT_SURGERY


class Ascertainment(str, Enum):
    POPULATION_BASED = "POPULATION_BASED"
    MIXED = "MIXED"
    FAMILY_CLINIC_DOMINANT = "FAMILY_CLINIC_DOMINANT"
    UNSTATED = "UNSTATED"

    @property
    def inflates_penetrance(self) -> bool:
        return self in (Ascertainment.FAMILY_CLINIC_DOMINANT,
                        Ascertainment.MIXED)


@dataclass(frozen=True)
class CumulativeRiskPoint:
    """Cumulative incidence to an exact age, with its interval."""

    age: int
    value: float
    ci_low: float
    ci_high: float

    def __post_init__(self) -> None:
        if not 0.0 <= self.value <= 1.0:
            raise ValueError(f"cumulative risk outside [0,1]: {self.value}")
        if not self.ci_low <= self.value <= self.ci_high:
            raise ValueError(
                f"point estimate {self.value} lies outside its own interval "
                f"[{self.ci_low}, {self.ci_high}] at age {self.age}. One "
                f"candidate source prints exactly this defect; it is "
                f"refused rather than silently corrected.")


@dataclass(frozen=True)
class PenetranceCurve:
    """One cancer, one source, with everything needed to use it safely."""

    cancer: str
    source_pmid: str
    source_note: str
    start_age: int
    surgery_handling: SurgeryHandling
    ascertainment: Ascertainment
    points: tuple[CumulativeRiskPoint, ...]
    limitations: tuple[str, ...] = ()

    def __post_init__(self) -> None:
        ages = [p.age for p in self.points]
        if ages != sorted(ages):
            raise ValueError(f"{self.cancer}: anchor ages are not ordered")
        vals = [p.value for p in self.points]
        if vals != sorted(vals):
            raise ValueError(
                f"{self.cancer}: cumulative incidence must be "
                f"non-decreasing in age; got {vals}")

    @property
    def may_be_multiplied_by_a_surgery_effect(self) -> bool:
        return self.surgery_handling.permits_applying_a_surgery_effect

    def cumulative_to(self, age: int) -> float:
        """F(age), linearly interpolated between published anchors.

        Interpolation is on the CUMULATIVE scale between anchors rather
        than an assumed hazard shape, because the published anchors are
        what the source actually validates. The approximation is
        declared in `limitations` rather than hidden.
        """
        if age <= self.start_age:
            return 0.0
        pts = self.points
        if age >= pts[-1].age:
            return pts[-1].value
        prev_age, prev_val = self.start_age, 0.0
        for p in pts:
            if age <= p.age:
                span = p.age - prev_age
                frac = (age - prev_age) / span if span else 0.0
                return prev_val + frac * (p.value - prev_val)
            prev_age, prev_val = p.age, p.value
        return pts[-1].value

    def conditional_remaining_risk(self, index_age: int,
                                   to_age: int | None = None) -> float:
        """P(event in (index_age, to_age] | event-free at index_age).

        NOT a subtraction of cumulative percentages. The denominator
        removes the cohort that already had the event, and omitting it
        understates remaining risk by a factor that grows with index
        age.
        """
        if to_age is None:
            to_age = self.points[-1].age
        if to_age < index_age:
            raise ValueError(f"to_age {to_age} precedes index age {index_age}")
        f_a = self.cumulative_to(index_age)
        f_b = self.cumulative_to(to_age)
        if f_a >= 1.0:
            raise ValueError(
                f"cumulative risk reaches 1 by age {index_age}; no one is "
                f"event-free to condition on")
        return (f_b - f_a) / (1.0 - f_a)

    def annual_hazard(self, age: int) -> float:
        """Hazard over [age, age+1), derived from the conditional risk.

        h = -ln(1 - q) where q is the one-year conditional probability.
        Returned as a HAZARD because that is what the state machine
        accepts, and the conversion belongs here, once.
        """
        import math
        q = self.conditional_remaining_risk(age, age + 1)
        q = min(max(q, 0.0), 1.0 - 1e-12)
        return -math.log(1.0 - q)


_JNCI_NOTE = (
    "Pooled analysis of 7 studies, DerSimonian-Laird random effects, "
    "implemented in BRCAPRO. Follow-up censored at age of risk-reducing "
    "oophorectomy, which is why this is the curve a surgery effect may "
    "be applied to.")

_JNCI_LIMITATIONS = (
    "Its own study table classifies the largest contributing cohort as "
    "population-based, while that cohort reports 94% family-clinic and "
    "6% population-based ascertainment. Family ascertainment inflates "
    "penetrance, so the pooled estimate is weighted by a study whose "
    "ascertainment the pooling misdescribes, biasing upward.",
    "Cumulative values are interpolated linearly between published "
    "anchor ages. The anchors are validated; the interpolation between "
    "them is an approximation this model declares rather than hides.",
    "Pooled across ancestries. A separate source reports a significant "
    "birth-cohort effect, so a single curve is a simplification.",
)

BREAST = PenetranceCurve(
    cancer="breast", source_pmid="32676552", source_note=_JNCI_NOTE,
    start_age=20,
    surgery_handling=SurgeryHandling.CENSORED_AT_SURGERY,
    ascertainment=Ascertainment.MIXED,
    points=(
        CumulativeRiskPoint(30, 0.029, 0.018, 0.047),
        CumulativeRiskPoint(40, 0.192, 0.143, 0.253),
        CumulativeRiskPoint(50, 0.395, 0.349, 0.442),
        CumulativeRiskPoint(60, 0.525, 0.462, 0.568),
        CumulativeRiskPoint(70, 0.646, 0.595, 0.694),
        CumulativeRiskPoint(80, 0.692, 0.588, 0.781),
    ),
    limitations=_JNCI_LIMITATIONS)

OVARIAN = PenetranceCurve(
    cancer="ovarian", source_pmid="32676552", source_note=_JNCI_NOTE,
    start_age=30,
    surgery_handling=SurgeryHandling.CENSORED_AT_SURGERY,
    ascertainment=Ascertainment.MIXED,
    points=(
        CumulativeRiskPoint(40, 0.025, 0.019, 0.034),
        CumulativeRiskPoint(50, 0.131, 0.078, 0.212),
        CumulativeRiskPoint(60, 0.304, 0.212, 0.415),
        CumulativeRiskPoint(70, 0.483, 0.388, 0.579),
        CumulativeRiskPoint(80, 0.544, 0.440, 0.645),
    ),
    limitations=_JNCI_LIMITATIONS)

CURVES = {"breast": BREAST, "ovarian": OVARIAN}

#: Rejected as penetrance inputs, with the reason. Kept so the
#: rejection is auditable and cannot be quietly revisited.
REJECTED_AS_PENETRANCE = {
    "42530926": (
        "Age-banded incidence and cumulative risk with intervals, from "
        "near-population-based administrative linkage -- better "
        "ascertainment than the chosen source. REJECTED ANYWAY because "
        "follow-up is not censored at risk-reducing surgery, so the "
        "curve is already net of the surgery the cohort received. "
        "Multiplying it by a surgery effect would count that effect "
        "twice. Admissible only as a comparator-arm observation. It "
        "also prints a cumulative value outside its own interval in one "
        "band."),
    "38333895": (
        "Best ascertainment of the candidates (88% population or "
        "hospital case series, ascertainment-adjusted) and it reports "
        "breast and ovarian relative risks moving in OPPOSITE "
        "directions with age. REJECTED as a base-case input because it "
        "is an East Asian population whose authors state risks must be "
        "recalibrated to local incidence; not transportable to a US "
        "model untouched. Retain as an external validation target for "
        "the age GRADIENT."),
    "28632866": (
        "The primary source for age-specific curves. "
        "SOURCE_IDENTIFIED_BUT_NOT_ACCESSIBLE: the age-banded figure "
        "and supplementary tables are behind a publisher paywall with "
        "no PMC deposit. Its cumulative-to-80 figures and the shape "
        "description are retrievable from the abstract; the per-band "
        "intervals are not."),
}


def audit() -> dict:
    return {
        "curves": {k: {"pmid": c.source_pmid,
                       "anchors": len(c.points),
                       "surgery_handling": c.surgery_handling.value,
                       "may_apply_surgery_effect":
                           c.may_be_multiplied_by_a_surgery_effect,
                       "ascertainment": c.ascertainment.value,
                       "inflates": c.ascertainment.inflates_penetrance}
                   for k, c in CURVES.items()},
        "rejected_as_penetrance": sorted(REJECTED_AS_PENETRANCE),
    }
