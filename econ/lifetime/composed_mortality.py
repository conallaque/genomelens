# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A mortality effect assembled from parts, with the parts on show.

WHY THIS EXISTS. The evidence review found a pathway that fits neither
"the effect is established" nor "nothing is known": fluoropyrimidine
toxicity in DPYD carriers has a quantified per-carrier treatment-
related mortality, and the published US lifetime model turns that into
life-years by multiplying it by a dose-effect ratio no concurrent
comparison has ever observed. The product is a number. It is not a
measurement.

THE RULE: a composed mortality effect may execute and may never headline.
Not because composition is illegitimate -- preventive economics
routinely has no direct mortality trial and could not ethically obtain
one -- but because the number is only true alongside the assumption
that produced it, and a headline is exactly where the assumption gets
dropped.

SO THE EQUATION IS PART OF THE RESULT. A composed delta with no
visible decomposition is indistinguishable from a measured one, which
is the whole problem. Every component carries its own source and
interval, and any component marked as an assumption caps the result at
scenario tier no matter how well-sourced its siblings are. One
assumption in a product makes the product an assumption.
"""
from __future__ import annotations

from dataclasses import dataclass
from enum import Enum

from econ.research.mortality_semantics import MortalityEffectState


class ComponentEvidence(str, Enum):
    """What stands behind one factor of the product."""

    #: Estimated from data, with an interval.
    MEASURED = "MEASURED"
    #: Derived from measured quantities by a stated transformation.
    DERIVED = "DERIVED"
    #: Asserted. Legitimate in a transparent model; caps the result.
    ASSUMPTION = "ASSUMPTION"

    @property
    def permits_validated_numeric(self) -> bool:
        return self is not ComponentEvidence.ASSUMPTION


@dataclass(frozen=True)
class MortalityComponent:
    """One factor, with everything needed to argue with it."""

    name: str
    value: float
    unit: str
    evidence: ComponentEvidence
    source: str
    denominator: str
    ci_low: float | None = None
    ci_high: float | None = None
    note: str = ""

    @property
    def has_interval(self) -> bool:
        return self.ci_low is not None and self.ci_high is not None

    def as_dict(self) -> dict:
        return {"name": self.name, "value": self.value, "unit": self.unit,
                "evidence": self.evidence.value, "source": self.source,
                "denominator": self.denominator,
                "ci": [self.ci_low, self.ci_high] if self.has_interval
                else None, "note": self.note}


@dataclass(frozen=True)
class ComposedMortalityEffect:
    """A product of components, and what it is therefore allowed to be."""

    pathway: str
    #: Human-readable equation, e.g. "case_fatality x dose_effect".
    equation: str
    components: tuple[MortalityComponent, ...]
    outcome: str
    note: str = ""

    def __post_init__(self) -> None:
        if len(self.components) < 2:
            raise ValueError(
                f"{self.pathway}: a COMPOSED effect needs at least two "
                f"components. One component is not a composition, and "
                f"labeling it as one would hide that it is a direct "
                f"estimate or an assumption standing alone.")
        if not self.equation.strip():
            raise ValueError(
                f"{self.pathway}: a composed effect with no stated equation "
                f"is indistinguishable from a measured one")

    @property
    def point_estimate(self) -> float:
        v = 1.0
        for c in self.components:
            v *= c.value
        return v

    @property
    def assumption_components(self) -> tuple[MortalityComponent, ...]:
        return tuple(c for c in self.components
                     if c.evidence is ComponentEvidence.ASSUMPTION)

    @property
    def components_without_intervals(self) -> tuple[MortalityComponent, ...]:
        return tuple(c for c in self.components if not c.has_interval)

    @property
    def state(self) -> MortalityEffectState:
        return MortalityEffectState.MORTALITY_EFFECT_COMPOSED

    @property
    def permits_validated_numeric(self) -> bool:
        """Never, while any component is an assumption.

        A24: propagating uncertainty through a product does not upgrade
        an assumed factor. If one factor is asserted, the interval
        around the product describes the sampling of the others and
        says nothing about whether the assumption holds.
        """
        return not self.assumption_components

    @property
    def psa_ready(self) -> bool:
        """Whether a probabilistic analysis can use every component.

        A point-estimate product is not a probabilistic result. A
        component with no interval cannot be sampled, so the product
        cannot be either.
        """
        return not self.components_without_intervals

    def decomposition(self) -> dict:
        """The equation, the parts, and why the tier is capped."""
        return {
            "pathway": self.pathway,
            "equation": self.equation,
            "outcome": self.outcome,
            "point_estimate": self.point_estimate,
            "components": [c.as_dict() for c in self.components],
            "state": self.state.value,
            "permits_validated_numeric": self.permits_validated_numeric,
            "psa_ready": self.psa_ready,
            "assumption_components": [c.name
                                      for c in self.assumption_components],
            "components_without_intervals": [
                c.name for c in self.components_without_intervals],
            "note": self.note,
        }


#: The one candidate the evidence review produced. Registered so the
#: composition is auditable before any model consumes it.
DPYD_TREATMENT_RELATED_DEATH = ComposedMortalityEffect(
    pathway="dpyd_fluoropyrimidine",
    # deaths AVERTED: the case fatality times the relative reduction (0.023 x 0.90 = 0.0207, the product `point_estimate`
    # computes); the text read "x (1 - dose_reduction_effect)", the deaths NOT averted, until Phase 9 printed it (2026-11-16)
    equation="per_carrier_case_fatality x dose_reduction_effect",
    outcome="treatment-related death averted, per carrier",
    components=(
        MortalityComponent(
            name="per_carrier_case_fatality",
            value=0.023, unit="probability per carrier per exposure",
            evidence=ComponentEvidence.MEASURED,
            source="Sharma et al., Oncologist 2021, PMID 34506675 — "
                   "13 deaths / 566 carriers on standard dose across 35 "
                   "studies, 13,929 patients",
            denominator="per carrier, per exposed, standard dose",
            ci_low=0.013, ci_high=0.039,
            note="Observational and from UNSCREENED populations, so it is a "
                 "genotype-risk quantity rather than a strategy effect."),
        MortalityComponent(
            name="dose_reduction_effect",
            value=0.90, unit="relative reduction in treatment-related death",
            evidence=ComponentEvidence.ASSUMPTION,
            source="Implied by the 10:1 ratio between variant standard-dose "
                   "and variant reduced-dose monthly mortality in the US "
                   "payer model, PMID 41902937",
            denominator="per carrier",
            note="THE ENGINE OF THE ENTIRE RESULT AND IT IS ASSERTED. No "
                 "concurrent guided-versus-usual-care comparison has "
                 "observed it. The single observed contrast is historically "
                 "controlled with no interval, and its zero-death arm of 22 "
                 "patients is compatible with a true rate up to 15.4%."),
    ),
    note="Caps at scenario tier on the dose-effect component alone. The "
         "case fatality is the strongest mortality quantity in the whole "
         "pharmacogenomic portfolio and it is not the binding constraint.")


def audit() -> dict:
    e = DPYD_TREATMENT_RELATED_DEATH
    return {"registered": 1, "dpyd": e.decomposition()}
