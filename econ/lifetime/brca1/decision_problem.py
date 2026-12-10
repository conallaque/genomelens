# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The BRCA1 decision problem, typed so it cannot drift.

WHAT THIS MODEL DOES NOT ASK. It does not compare a BRCA1 carrier with
a non-carrier. That contrast values HAVING THE VARIANT, which is not
an intervention anyone chooses, and whose apparent benefit would be
the whole burden of hereditary cancer rather than anything GenomeLens
changes. It is an epidemiological question wearing an economic answer.

WHAT IT ASKS INSTEAD. For a person who carries a BRCA1 pathogenic
variant, what changes because that status is KNOWN NOW and acted upon,
against what would otherwise have happened to THE SAME PERSON?

So both arms are the same carrier and the contrast is the TIMING OF
INFORMATION. Three consequences follow, and the type system here
enforces all three:

  1. The comparator is not "no management". It is what usual care
     would deliver, INCLUDING the real chance that carrier status is
     discovered later by a conventional route -- family history, a
     relative's cascade test, or the person's own cancer diagnosis.

  2. Benefit usual care would have captured anyway, before the
     relevant event, is not attributable to earlier information.
     Earlier knowledge earns only what earlier ACTION earns.

  3. Value is bounded above by the value of the management, and
     normally sits well below it.

THE LARGEST AVAILABLE OVERSTATEMENT in this pathway is modeling the
comparator as "never discovered". That credits GenomeLens with every
benefit of BRCA1 management for the rest of the person's life. The
comparator is therefore a MIXTURE over ascertainment, and
`UsualCareArm` refuses to be constructed without one.
"""
from __future__ import annotations

from dataclasses import dataclass
from enum import Enum

from econ.parameters.params import wtp_grid


class Sex(str, Enum):
    FEMALE = "FEMALE"
    MALE = "MALE"


class EligibilityRefusal(ValueError):
    """The model was asked about someone it does not cover."""


class InformationTiming(str, Enum):
    """When, if ever, carrier status becomes known."""

    #: The intervention: status available at the index age.
    KNOWN_NOW = "KNOWN_NOW"
    #: Ascertained later by a conventional route. Part of usual care.
    DISCOVERED_LATER = "DISCOVERED_LATER"
    #: Never ascertained in this lifetime. Part of usual care.
    NEVER_DISCOVERED = "NEVER_DISCOVERED"

    @property
    def belongs_to_usual_care(self) -> bool:
        return self is not InformationTiming.KNOWN_NOW


class Perspective(str, Enum):
    HEALTHCARE_SECTOR = "HEALTHCARE_SECTOR"
    SOCIETAL = "SOCIETAL"


class ArrowStatus(str, Enum):
    """What stands behind one link of the causal chain."""

    SUPPORTED = "SUPPORTED"
    #: Sourced, but from a contrast that is not quite the one needed.
    SUPPORTED_DIFFERENT_CONTRAST = "SUPPORTED_DIFFERENT_CONTRAST"
    ASSUMED = "ASSUMED"
    UNSUPPORTED = "UNSUPPORTED"

    @property
    def permits_validated_numeric(self) -> bool:
        return self is ArrowStatus.SUPPORTED


class MortalityStructure(str, Enum):
    """How management reaches mortality. Pick ONE.

    Applying both double-counts the same benefit: a model that
    simulates cancer incidence and cancer death, and THEN multiplies
    survival by an all-cause hazard ratio estimated from the same
    mechanism, counts the averted deaths twice.
    """

    #: management -> incidence down -> cancer survival -> mortality.
    #: Base case: every link is separately sourceable and therefore
    #: separately falsifiable.
    INCIDENCE_MEDIATED = "INCIDENCE_MEDIATED"
    #: management -> an estimated all-cause mortality hazard ratio.
    #: Declared structural alternative only, never combined with the above.
    DIRECT_MORTALITY_HR = "DIRECT_MORTALITY_HR"


@dataclass(frozen=True)
class CausalArrow:
    arrow_id: str
    description: str
    status: ArrowStatus
    source: str = ""
    uncertainty: str = ""
    note: str = ""

    def __post_init__(self) -> None:
        if self.status is not ArrowStatus.UNSUPPORTED and not self.source:
            raise ValueError(
                f"{self.arrow_id}: a supported or assumed arrow must name "
                f"what supports it. An arrow whose status is asserted "
                f"without a source is the same as an unsupported one, "
                f"except harder to notice.")


@dataclass(frozen=True)
class CausalChain:
    """The arrows, and what they jointly permit."""

    arrows: tuple[CausalArrow, ...]

    @property
    def weakest(self) -> CausalArrow:
        order = {ArrowStatus.UNSUPPORTED: 0, ArrowStatus.ASSUMED: 1,
                 ArrowStatus.SUPPORTED_DIFFERENT_CONTRAST: 2,
                 ArrowStatus.SUPPORTED: 3}
        return min(self.arrows, key=lambda a: order[a.status])

    @property
    def unsupported(self) -> tuple[CausalArrow, ...]:
        return tuple(a for a in self.arrows
                     if a.status is ArrowStatus.UNSUPPORTED)

    @property
    def permits_validated_numeric(self) -> bool:
        """Every arrow, not most of them.

        A chain is exactly as strong as its weakest link, and averaging
        link strength is how a broken chain looks serviceable.
        """
        return all(a.status.permits_validated_numeric for a in self.arrows)

    def blocking(self) -> tuple[str, ...]:
        return tuple(f"{a.arrow_id}: {a.status.value}" for a in self.arrows
                     if not a.status.permits_validated_numeric)


@dataclass(frozen=True)
class AscertainmentMixture:
    """How usual care eventually learns -- or does not learn -- the variant.

    REQUIRED, not optional. Constructing a usual-care arm without one
    would silently mean "never discovered", which is the single
    largest overstatement available here.
    """

    p_discovered_later: float
    #: Mean age of conventional ascertainment, given it happens.
    mean_age_at_discovery: float | None
    source: str
    note: str = ""

    def __post_init__(self) -> None:
        if not 0.0 <= self.p_discovered_later <= 1.0:
            raise ValueError(
                f"p_discovered_later outside [0,1]: "
                f"{self.p_discovered_later}")
        if self.p_discovered_later > 0 and self.mean_age_at_discovery is None:
            raise ValueError(
                "a non-zero probability of later discovery needs an age: "
                "WHEN usual care learns the variant decides how much of "
                "the benefit it captures on its own")
        if not self.source:
            raise ValueError(
                "the ascertainment mixture is the attribution assumption; "
                "it may not be unsourced")

    @property
    def p_never_discovered(self) -> float:
        return 1.0 - self.p_discovered_later


@dataclass(frozen=True)
class Subject:
    """Who the model is being asked about."""

    index_age: int
    sex: Sex
    unaffected_at_index: bool = True

    def __post_init__(self) -> None:
        if self.sex is not Sex.FEMALE:
            # Refused BY TYPE rather than merely undocumented. A male
            # BRCA1 carrier has a materially different risk profile and
            # management pathway; running a female breast/ovarian model
            # on one would be a category error that produced a
            # confident, wrong number.
            raise EligibilityRefusal(
                f"this archetype covers female BRCA1 carriers only; got "
                f"{self.sex.value}. Male carriers need their own model, "
                f"not this one applied silently.")
        if not isinstance(self.index_age, int) or isinstance(
                self.index_age, bool):
            raise EligibilityRefusal(
                f"index_age must be an int, got {self.index_age!r}")
        if not 18 <= self.index_age <= 90:
            raise EligibilityRefusal(
                f"index age {self.index_age} outside the modeled range "
                f"18-90. Pediatric carriers have no risk-reducing "
                f"management pathway, and beyond 90 the remaining "
                f"preventable risk is not what this model was built on.")
        if not self.unaffected_at_index:
            raise EligibilityRefusal(
                "this model starts from an unaffected carrier. A carrier "
                "already diagnosed with breast or ovarian cancer faces a "
                "different decision problem -- treatment and contralateral "
                "risk -- and their genotype is already known clinically.")


@dataclass(frozen=True)
class DecisionProblem:
    """The whole specification, in one object that travels with results."""

    subject: Subject
    perspective: Perspective
    horizon: str
    cycle_length_years: float
    discount_rate: float
    mortality_structure: MortalityStructure
    ascertainment: AscertainmentMixture
    chain: CausalChain
    wtp_thresholds: tuple[float, ...] = wtp_grid((0.5, 1.0, 1.5), as_float=True)

    def __post_init__(self) -> None:
        if self.cycle_length_years <= 0:
            raise ValueError("cycle length must be positive")
        if not self.wtp_thresholds:
            raise ValueError(
                "no willingness-to-pay threshold is not the same as a "
                "default one; state the thresholds")

    @property
    def comparator_description(self) -> str:
        a = self.ascertainment
        return (f"usual care at index age {self.subject.index_age}: "
                f"{a.p_never_discovered:.0%} never ascertained, "
                f"{a.p_discovered_later:.0%} ascertained conventionally "
                f"around age {a.mean_age_at_discovery}")

    @property
    def permits_validated_numeric(self) -> bool:
        return self.chain.permits_validated_numeric

    def blocking(self) -> tuple[str, ...]:
        return self.chain.blocking()
