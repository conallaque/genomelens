# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""What a mortality number MEANS, so two conventions cannot be confused.

THIS REPOSITORY HOLDS TWO AUTHORITATIVE MORTALITY RECORDS WITH OPPOSITE
CONVERSION RULES, and that is the defect this module exists to make
impossible to trip over.

    data/LifeTable_USA_Mx_2015.csv      m_x, a central death RATE.
                                        Needs p = 1 - exp(-m_x).

    cost_utility_registry.MORTALITY_*   Arias/NVSR period life table,
                                        whose second column is q_x, an
                                        annual PROBABILITY. Needs NO
                                        conversion, and that record
                                        correctly says so.

Neither is wrong. Applying one's rule to the other's numbers would be,
and it would be SILENT: converting a q_x as though it were a rate
understates mortality and inflates life-years, while using an m_x
directly as a probability does the reverse. Both produce plausible
numbers. A bare `float` cannot tell you which mistake you are making,
which is why nothing here traffics in bare floats.

THE OTHER DISTINCTION THIS MODULE ENFORCES is between a modeled zero
and an absent estimate. A pharmacogenomic pathway that averts a
non-fatal toxicity has a genuine, defensible added-life-years of
exactly zero. A pathway whose mortality effect nobody has measured has
NO added-life-years -- not zero. Writing the second as `0.0` is the
fake-zero defect in its most consequential form, because zero survival
gain reads as "we modeled it and there is no benefit" when the truth
is "we cannot model it at all."
"""
from __future__ import annotations
# Restructure Phase 5: `econ.mortality_semantics` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.mortality_semantics"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "mortality_semantics", _sys.modules[__name__])

from dataclasses import dataclass
from enum import Enum


class MeasureType(str, Enum):
    """Which mortality quantity a number is. Not interchangeable."""

    #: Deaths per person-year of exposure. A RATE; unbounded above.
    MX_CENTRAL_RATE = "MX_CENTRAL_RATE"
    #: Probability of death between exact ages x and x+1. Bounded [0,1].
    QX_ANNUAL_PROBABILITY = "QX_ANNUAL_PROBABILITY"
    #: Instantaneous force of mortality. A RATE.
    HAZARD_RATE = "HAZARD_RATE"
    #: Probability of being alive. Bounded [0,1], non-increasing in age.
    SURVIVAL_PROBABILITY = "SURVIVAL_PROBABILITY"

    @property
    def is_a_rate(self) -> bool:
        return self in (MeasureType.MX_CENTRAL_RATE, MeasureType.HAZARD_RATE)

    @property
    def is_a_probability(self) -> bool:
        return not self.is_a_rate

    @property
    def needs_rate_conversion(self) -> bool:
        """Whether `to_annual_probability` must transform it.

        The whole point: this is a property OF THE MEASURE, not a
        setting a caller chooses.
        """
        return self.is_a_rate


class MortalityRole(str, Enum):
    """What a dataset is FOR. Assigned, never inferred.

    Two tables can both be authoritative while only one drives output.
    Leaving the roles unassigned is how a validation reference quietly
    becomes a production input.
    """

    PRODUCTION = "PRODUCTION"
    VALIDATION_REFERENCE = "VALIDATION_REFERENCE"
    CITATION_ONLY = "CITATION_ONLY"
    SYNTHETIC_FIXTURE = "SYNTHETIC_FIXTURE"


class ProvenanceStatus(str, Enum):
    COMPLETE = "COMPLETE"
    #: Values usable, origin not provable. May serve production only
    #: with the limitation disclosed on every result.
    PROVENANCE_INCOMPLETE = "PROVENANCE_INCOMPLETE"
    MISSING = "MISSING"


class MortalityEffectState(str, Enum):
    """Whether an intervention's effect ON DEATH is known.

    The middle state is the only one that may produce a zero.
    """

    #: Observed directly: a genotype-guided-versus-usual-care contrast
    #: reported an effect on death.
    MORTALITY_EFFECT_ESTABLISHED = "MORTALITY_EFFECT_ESTABLISHED"
    #: The modeled mechanism genuinely cannot change death -- e.g. a
    #: reversible non-fatal drug toxicity. A real, defensible zero.
    MORTALITY_EFFECT_ZERO_BY_MODEL = "MORTALITY_EFFECT_ZERO_BY_MODEL"
    #: ASSEMBLED FROM PARTS, NOT MEASURED. A case-fatality rate for the
    #: averted event multiplied by an assumed effect of the management
    #: change on that event. This state exists because the evidence
    #: review found a pathway that fits nothing else: fluoropyrimidine
    #: toxicity in DPYD carriers has a quantified per-carrier treatment-
    #: related mortality of 2.3% (95% CI 1.3-3.9%), and the published US
    #: lifetime model turns that into life-years using a 10:1 ratio
    #: between standard and reduced dosing -- an assumed 90% mortality
    #: reduction that no concurrent comparison has ever observed. The
    #: single observed contrast is historically controlled with no
    #: interval, and its zero-death arm of 22 patients is compatible
    #: with a true rate up to 15.4%.
    #:
    #: It therefore PERMITS a number and FORBIDS a headline: presenting
    #: a composed survival gain as an empirical one would manufacture
    #: the field's only pharmacogenomic mortality benefit.
    MORTALITY_EFFECT_COMPOSED = "MORTALITY_EFFECT_COMPOSED"
    #: Nobody has estimated it. NOT zero.
    MORTALITY_EFFECT_NOT_ESTABLISHED = "MORTALITY_EFFECT_NOT_ESTABLISHED"

    @property
    def permits_a_numeric_delta_ly(self) -> bool:
        return self in (MortalityEffectState.MORTALITY_EFFECT_ESTABLISHED,
                        MortalityEffectState.MORTALITY_EFFECT_ZERO_BY_MODEL,
                        MortalityEffectState.MORTALITY_EFFECT_COMPOSED)

    @property
    def permits_a_headline_delta_ly(self) -> bool:
        """Narrower than producing a number.

        A composed estimate is a legitimate scenario result and an
        illegitimate headline, because a headline drops the assumption
        that produced it.
        """
        return self in (MortalityEffectState.MORTALITY_EFFECT_ESTABLISHED,
                        MortalityEffectState.MORTALITY_EFFECT_ZERO_BY_MODEL)

    @property
    def requires_exactly_zero(self) -> bool:
        return self is MortalityEffectState.MORTALITY_EFFECT_ZERO_BY_MODEL


class MortalityDataUnavailable(RuntimeError):
    """Production mortality data could not be loaded.

    RAISED, NOT RETURNED AS AN EMPTY TABLE. An empty table let callers
    substitute a flat hazard and carry on, which is a survival claim
    resting on no data -- and the measured cost of that substitution
    was 17.84 life-years against 19.12, a 6.7% swing that no consumer
    of the number could see.
    """


class AgeOutsideTable(LookupError):
    """An age has no row, and no default may stand in for one.

    A per-age fallback is more dangerous than a missing table because
    it corrupts part of a curve that otherwise looks authoritative.
    """


@dataclass(frozen=True)
class MortalityDataset:
    """A mortality table, described in the terms that decide its use."""

    dataset_id: str
    measure_type: MeasureType
    unit: str
    age_interval: str
    sex_categories: tuple[str, ...]
    age_min: int
    age_max: int
    row_count: int
    data_year: str
    table_type: str
    source: str
    source_url: str
    retrieval_date: str
    licence: str
    sha256: str
    role: MortalityRole
    provenance: ProvenanceStatus
    limitations: tuple[str, ...] = ()

    @property
    def may_drive_production(self) -> bool:
        """Production needs a role AND a checksum. Provenance may be
        incomplete if the limitation travels with every result, but an
        unchecksummed file could change underneath a model silently."""
        return self.role is MortalityRole.PRODUCTION and bool(self.sha256)

    @property
    def needs_rate_conversion(self) -> bool:
        return self.measure_type.needs_rate_conversion

    def as_dict(self) -> dict:
        return {
            "dataset_id": self.dataset_id,
            "measure_type": self.measure_type.value,
            "unit": self.unit,
            "data_year": self.data_year,
            "table_type": self.table_type,
            "sha256": self.sha256,
            "role": self.role.value,
            "provenance": self.provenance.value,
            "needs_rate_conversion": self.needs_rate_conversion,
        }


# ── conversions, each one-directional and named for what it does ──────

def mx_to_annual_probability(mx: float, years: float = 1.0) -> float:
    """m_x -> q. Constant-hazard approximation within the interval.

    Justified for this use because the vendored table is single-year of
    age, so the interval over which the hazard is assumed flat is one
    year. Over a five-year band the same formula would be a materially
    stronger assumption.
    """
    if mx < 0:
        raise ValueError(f"negative mortality rate: {mx}")
    if years <= 0:
        raise ValueError(f"non-positive interval: {years}")
    import math
    return 1.0 - math.exp(-mx * years)


def qx_to_annual_probability(qx: float) -> float:
    """q_x -> q. THE IDENTITY, and it exists to be called.

    A no-op function is the point: it gives the q_x path the same shape
    as the m_x path, so a caller reaches for a named conversion in both
    cases instead of converting one and forgetting the other. The
    common error is applying `1 - exp(-q)` here, which silently shrinks
    the probability and lengthens life.
    """
    if not 0.0 <= qx <= 1.0:
        raise ValueError(f"q_x outside [0,1]: {qx}")
    return qx


def to_annual_probability(value: float, measure: MeasureType,
                          years: float = 1.0) -> float:
    """Dispatch on the MEASURE, so the conversion cannot be chosen wrong."""
    if measure is MeasureType.MX_CENTRAL_RATE:
        return mx_to_annual_probability(value, years)
    if measure is MeasureType.HAZARD_RATE:
        return mx_to_annual_probability(value, years)
    if measure is MeasureType.QX_ANNUAL_PROBABILITY:
        if years != 1.0:
            raise ValueError(
                "q_x is defined over exactly one year of age; it cannot be "
                "rescaled to a different interval without a survival model")
        return qx_to_annual_probability(value)
    raise ValueError(f"{measure} is not a per-interval mortality measure")
