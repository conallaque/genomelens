# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Therapeutic phlebotomy burden in C282Y homozygotes, as a distribution.

THE ORIGINAL REFUSAL CONFUSED VARIANCE WITH UNMODELLABILITY. The course
length was judged too variable to model. Variance is a parameter, not an
obstacle; the question is whether a genotype-confirmed cohort publishes a
central estimate WITH dispersion. One does -- 196 confirmed C282Y
homozygotes, mean and standard deviation and range across seven strata.
So the quantity is modellable and the refusal was wrong.

THE FUNCTIONAL FORM IS GIVEN, NOT GUESSED. The source states the counts
are not normally distributed and analyses them on the log scale. That
matters concretely: a normal fit to the highest-burden stratum, mean
39.1 with standard deviation 22.2, puts real probability mass below
zero, and the observed range there runs 14 to 94 -- plainly
right-skewed. Sampling normal would have been visibly wrong in a way
that only shows up in the tail.

MOST OF THE VARIANCE IS EXPLAINED, WHICH INVERTS THE OBJECTION. Log
count regresses on log ferritin, baseline hemoglobin and age with R
squared 0.636 in men and 0.528 in women. The dispersion that looked
like noise is mostly signal from measurable inputs.

THESE COUNTS ARE AN UPPER BOUND, and the reason is a quiet endpoint
mismatch. The cohort de-ironed to a ferritin below 50, while the current
guideline targets 50 to 100. Treating the published counts as
guideline-conformant overstates induction burden.

THE ECONOMICS WILL NOT TURN ON THIS NUMBER. Induction burden varies
about threefold across strata. Clinical penetrance differs from
biochemical penetrance by about 2.6 times in men and about 42 times in
women, so conflating those two estimands swamps any precision gained
here. That is the guard-rail that matters.

WHAT REMAINS GENUINELY UNMODELLED is the comparator, not the
intervention: the rate of incidental ferritin testing in people never
identified as homozygotes is unpublished, so the usual-care arm cannot
be parameterized. The module that lacked an evidence base was never
this one.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.hfe_induction_course` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.hfe_induction_course"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "hfe_induction_course", _sys.modules[__name__])

import math
from dataclasses import dataclass

SOURCE = ("Mousavi SA et al., Biomed Res Int 2015. PMID 26380265. "
          "196 C282Y homozygotes, 124 male and 72 female.")
GUIDELINE = ("American College of Gastroenterology clinical guideline, "
             "Kowdley et al., Am J Gastroenterol 2019;114:1202-1218.")

#: The cohort de-ironed below this; the guideline targets 50 to 100.
COHORT_FERRITIN_ENDPOINT = 50.0
GUIDELINE_FERRITIN_TARGET = (50.0, 100.0)

#: Roughly 480 mL per unit, carrying about 240 mg of iron.
IRON_MG_PER_UNIT = 240.0

#: Ferritin-based prediction OVERSTATES iron burden: men averaged 5.2 g
#: removed against 7.5 g predicted from baseline ferritin.
FERRITIN_PREDICTION_OVERSTATEMENT = 7.5 / 5.2


@dataclass(frozen=True)
class Stratum:
    """One published sex and baseline-ferritin stratum."""

    label: str
    sex: str
    high_ferritin: bool
    mean: float
    sd: float
    observed_range: tuple[int, int] | None

    @property
    def is_right_skewed(self) -> bool:
        """A normal fit would put mass below zero."""
        return self.mean - 2.0 * self.sd < 0.0

    def lognormal_parameters(self) -> tuple[float, float]:
        """Method of moments from the published mean and SD.

        The source analyzed these on the log scale, so the shape is the
        source's, not this module's choice.
        """
        var = self.sd ** 2
        sigma_sq = math.log(1.0 + var / (self.mean ** 2))
        mu = math.log(self.mean) - sigma_sq / 2.0
        return mu, math.sqrt(sigma_sq)

    def median(self) -> float:
        """Log-normal median. DERIVED, and the source publishes none."""
        mu, _ = self.lognormal_parameters()
        return math.exp(mu)


STRATA: dict[str, Stratum] = {
    "male_all": Stratum("male, all", "male", False, 21.7, 14.8, None),
    "male_low_ferritin_high_hb": Stratum(
        "male, ferritin under 1000, hemoglobin at or above 150",
        "male", False, 14.3, 5.2, (6, 35)),
    "male_low_ferritin_low_hb": Stratum(
        "male, ferritin under 1000, hemoglobin under 150",
        "male", False, 18.8, 8.1, (8, 35)),
    "male_high_ferritin_high_hb": Stratum(
        "male, ferritin over 1000, hemoglobin at or above 150",
        "male", True, 26.7, 11.3, (7, 52)),
    "male_high_ferritin_low_hb": Stratum(
        "male, ferritin over 1000, hemoglobin under 150",
        "male", True, 39.1, 22.2, (14, 94)),
    "female_high_ferritin_high_hb": Stratum(
        "female, ferritin over 1000, hemoglobin at or above 138",
        "female", True, 20.7, 10.3, (12, 32)),
    "female_high_ferritin_low_hb": Stratum(
        "female, ferritin over 1000, hemoglobin under 138",
        "female", True, 37.3, 13.9, (23, 68)),
}

#: Published marginal effects. One extra unit per this much ferritin.
FERRITIN_PER_EXTRA_UNIT = {"male": 42.0, "female": 33.0}
REGRESSION_R_SQUARED = {"male": 0.636, "female": 0.528}

#: Maintenance, from the guideline and corroborated by a trial arm
#: reporting 3.3 per year -- an independent figure inside the range.
MAINTENANCE_PER_YEAR = (3, 4)


@dataclass(frozen=True)
class PenetranceEstimand:
    """Biochemical and clinical penetrance are different questions."""

    label: str
    male: float
    female: float
    source: str
    means: str


BIOCHEMICAL_PENETRANCE = PenetranceEstimand(
    "raised transferrin saturation with or without raised ferritin",
    0.75, 0.50, GUIDELINE,
    means="a laboratory state, which is NOT a treatable clinical event")
CLINICAL_PENETRANCE = PenetranceEstimand(
    "documented iron-overload-related disease", 0.284, 0.012,
    "Allen KJ et al., N Engl J Med 2008;358:221-230. PMID 18199861",
    means="the estimand an economic model needs for disease events")

#: Manifestations that phlebotomy does NOT reverse, so their utility
#: decrement persists after treatment and must not be credited back.
IRREVERSIBLE_MANIFESTATIONS = ("cirrhosis", "arthropathy", "diabetes",
                               "hypogonadism")

UNMODELLED = {
    "median_and_iqr": "not published; only mean, SD and range",
    "time_to_target": "not published; derivable only as arithmetic on a "
                      "guideline cadence, which is an assumption",
    "monitoring_interval_normal_ferritin": "the guideline names the "
                                           "tests but no frequency",
    "incidental_ferritin_testing_rate": "THE REAL GAP. Without it the "
                                        "usual-care comparator cannot "
                                        "be parameterized at all",
    "utility_weights": "none found for iron overload or treated disease",
}


def conflation_factor(sex: str) -> float:
    """How far biochemical penetrance overstates clinical disease."""
    b = getattr(BIOCHEMICAL_PENETRANCE, sex)
    c = getattr(CLINICAL_PENETRANCE, sex)
    return b / c


def expected_units(stratum_key: str) -> float:
    return STRATA[stratum_key].mean


def guideline_adjusted_units(stratum_key: str) -> float:
    """Counts scaled toward the guideline endpoint.

    The cohort drove ferritin below 50 and the guideline stops in the 50
    to 100 band, so fewer units are needed. Scaled by the ratio of
    endpoints and labeled DERIVED -- the source publishes no
    guideline-conformant count.
    """
    lo, hi = GUIDELINE_FERRITIN_TARGET
    midpoint = (lo + hi) / 2.0
    return STRATA[stratum_key].mean * (COHORT_FERRITIN_ENDPOINT / midpoint)


def audit() -> dict:
    return {
        "strata": len(STRATA),
        "right_skewed_strata": sum(s.is_right_skewed
                                   for s in STRATA.values()),
        "is_modellable": True,
        "distribution": "log-normal, as the source's own analysis",
        "conflation_factor_male": round(conflation_factor("male"), 1),
        "conflation_factor_female": round(conflation_factor("female"), 1),
        "counts_are_an_upper_bound": True,
        "unmodelled": sorted(UNMODELLED),
    }
