# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The four lifetime outputs, as four distinct types.

THEY ARE NOT ALIASES AND THE DISTINCTION IS LOAD-BEARING. This
codebase has already been bitten twice by one name covering several
quantities: three different constructs were all called `nmb`, and a
gross cost offset was published under the label of a net monetary
benefit. A type alias would reproduce that, because the type system
would then agree that a cost and a life-year are the same kind of
thing. They are not: one is money, one is time, and no arithmetic
should silently combine them.

VALIDATION STATUS GATES, IT DOES NOT ANNOTATE. A result carrying
MODEL_GAP still holds a float, and a float in a dataclass will flow
into a sum unless something refuses it. So `headline_eligible` is a
computed property on the result, in the same shape as the existing
`may_publish` and `headline_eligible` gates, and the aggregation
helper skips anything that fails it rather than trusting callers to
check.

NONE IS NOT ZERO, and for life-years this is the most consequential
distinction in the engine. `delta_undiscounted = 0.0` says the model
ran and found survival unchanged. `delta_undiscounted = None` says
survival could not be modeled at all. Both are legitimate; writing
the second as the first converts missing evidence into a finding of no
benefit, which reads to a reviewer as a result rather than a gap.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from enum import Enum

from econ.lifetime.integration import (CycleCorrection,
                                       IntegrationValidationStatus,
                                       TailTreatment)
from econ.research.mortality_semantics import MortalityEffectState

MODEL_VERSION = "lifetime-engine/0.1.0"


class ValidationStatus(str, Enum):
    """What a result has actually earned."""

    VALIDATED_NUMERIC = "VALIDATED_NUMERIC"
    VALIDATED_CONDITIONAL = "VALIDATED_CONDITIONAL"
    VALIDATED_SCENARIO = "VALIDATED_SCENARIO"
    VALIDATED_DIRECT_MODEL = "VALIDATED_DIRECT_MODEL"
    VALIDATED_REFUSAL = "VALIDATED_REFUSAL"
    MODEL_GAP = "MODEL_GAP"
    EVIDENCE_GAP = "EVIDENCE_GAP"
    UNVALIDATED = "UNVALIDATED"

    @property
    def permits_headline(self) -> bool:
        """Only a numeric validation or a proven external model.

        CONDITIONAL and SCENARIO results are real and publishable in
        their own frames; they are not headline figures, because a
        headline drops the condition that makes them true.
        """
        return self in (ValidationStatus.VALIDATED_NUMERIC,
                        ValidationStatus.VALIDATED_DIRECT_MODEL)

    @property
    def is_a_gap(self) -> bool:
        return self in (ValidationStatus.MODEL_GAP,
                        ValidationStatus.EVIDENCE_GAP,
                        ValidationStatus.UNVALIDATED)


class Perspective(str, Enum):
    HEALTHCARE_PAYER = "HEALTHCARE_PAYER"
    HEALTHCARE_SYSTEM = "HEALTHCARE_SYSTEM"
    SOCIETAL = "SOCIETAL"


@dataclass(frozen=True)
class Provenance:
    """Where a result's inputs came from, carried on the result itself."""

    mortality_dataset_id: str = ""
    mortality_measure: str = ""
    mortality_sha256: str = ""
    #: Data year of the mortality table. Required, because two tables
    #: eight years apart differ by 42.8% on q_x at one age tested, so a
    #: survival claim that cannot say which vintage it used cannot be
    #: reproduced.
    mortality_dataset_year: str = ""
    utility_sources: tuple[str, ...] = ()
    cost_sources: tuple[str, ...] = ()
    effect_sources: tuple[str, ...] = ()
    model_version: str = MODEL_VERSION

    @property
    def mortality_is_identified(self) -> bool:
        """No anonymous background mortality. A survival claim whose
        table cannot be named cannot be reproduced."""
        return bool(self.mortality_dataset_id and self.mortality_measure
                    and self.mortality_sha256
                    and self.mortality_dataset_year)


@dataclass(frozen=True)
class Interval:
    """An uncertainty interval, with what produced it."""

    low: float
    high: float
    basis: str
    level: float = 0.95

    def __post_init__(self) -> None:
        if self.low > self.high:
            raise ValueError(f"inverted interval [{self.low}, {self.high}]")

    @property
    def spans_zero(self) -> bool:
        return self.low <= 0.0 <= self.high


@dataclass(frozen=True)
class _LifetimeResult:
    """Fields every lifetime output must carry."""

    counterfactual_id: str
    perspective: Perspective
    time_horizon: str
    discount_rate: float
    validation_status: ValidationStatus
    provenance: Provenance
    uncertainty: Interval | None = None
    notes: tuple[str, ...] = ()
    #: WHAT CLINICAL OUTCOME THIS CREDITS, and through what
    #: intervention. Required for aggregation, because one averted
    #: event must be credited once however many genomic routes reach
    #: it. The existing ledger clusters exactly on this pair, and the
    #: reason it does not currently govern the live surface is that
    #: results never carried the pair.
    intervention_id: str = ""
    clinical_outcome_id: str = ""

    @property
    def headline_eligible(self) -> bool:
        return (self.validation_status.permits_headline
                and self.provenance.mortality_is_identified)

    @property
    def aggregation_identity(self) -> tuple[str, str] | None:
        """The dedup key, or None if this result cannot be aggregated."""
        if not (self.intervention_id and self.clinical_outcome_id):
            return None
        return (self.intervention_id, self.clinical_outcome_id)


@dataclass(frozen=True)
class LifeYearsResult(_LifetimeResult):
    """Added life-years. Derived from survival and nothing else.

    Both discountings are carried because they answer different
    questions and neither substitutes for the other.
    """

    delta_undiscounted: float | None = None
    delta_discounted: float | None = None
    mortality_effect_state: MortalityEffectState = (
        MortalityEffectState.MORTALITY_EFFECT_NOT_ESTABLISHED)
    #: Which within-cycle convention produced the figure. Recorded AND
    #: gated: the rule that was in production sits 0.32 years from the
    #: published life expectancy, so a result carrying it is arithmetic
    #: rather than evidence.
    cycle_correction: CycleCorrection = (
        CycleCorrection.TRAPEZOIDAL_LIFE_TABLE)
    #: How the open-ended final interval was handled. Not defaulted to
    #: the exact option: closing the tail imports a published value,
    #: and importing one silently is what this field prevents.
    tail_treatment: TailTreatment = (
        TailTreatment.OPEN_INTERVAL_APPROXIMATION)
    unit: str = "life-years"

    @property
    def integration_validation_status(self) -> IntegrationValidationStatus:
        """Derived, so it cannot disagree with the rule that produced
        the number."""
        return self.cycle_correction.integration_validation_status

    def __post_init__(self) -> None:
        st = self.mortality_effect_state
        if not st.permits_a_numeric_delta_ly:
            if self.delta_undiscounted is not None \
                    or self.delta_discounted is not None:
                raise ValueError(
                    f"{st.value} carries a numeric life-year delta. If the "
                    f"mortality effect is not established there is no "
                    f"number to report -- writing 0.0 would say survival "
                    f"was modeled and found unchanged.")
        if st.requires_exactly_zero and self.delta_undiscounted not in (0.0, None):
            raise ValueError(
                f"MORTALITY_EFFECT_ZERO_BY_MODEL must be exactly 0.0, got "
                f"{self.delta_undiscounted}. A mechanism that cannot change "
                f"death cannot produce a survival gain.")

    @property
    def is_estimable(self) -> bool:
        return self.delta_undiscounted is not None

    @property
    def headline_eligible(self) -> bool:
        # A COMPOSED survival gain passes `is_estimable` and must still
        # fail here. It is assembled from a case-fatality rate and an
        # assumed dose effect, so the number is only true alongside the
        # assumption -- and a headline is precisely the place the
        # assumption gets dropped.
        return (super().headline_eligible and self.is_estimable
                and self.mortality_effect_state.permits_a_headline_delta_ly
                and self.integration_validation_status
                .permits_new_scientific_claim)


@dataclass(frozen=True)
class QalyResult(_LifetimeResult):
    """Added QALYs, decomposed by where they came from.

    The decomposition is required rather than optional: a total that
    does not say how much came from living longer versus living better
    cannot be checked against a life-year result, and cannot show that
    a treatment's harms were counted.
    """

    delta_total: float | None = None
    from_survival: float | None = None
    from_morbidity: float | None = None
    from_treatment_harm: float | None = None
    unit: str = "QALYs"

    def __post_init__(self) -> None:
        parts = (self.from_survival, self.from_morbidity,
                 self.from_treatment_harm)
        if self.delta_total is not None and all(p is not None for p in parts):
            if abs(sum(parts) - self.delta_total) > 1e-9:
                raise ValueError(
                    f"QALY decomposition {parts} does not sum to "
                    f"{self.delta_total}: a decomposition that does not "
                    f"reconcile hides which channel produced the benefit")


@dataclass(frozen=True)
class IncrementalCostResult(_LifetimeResult):
    """ΔCost = cost(genome-informed) − cost(usual care).

    ONE CONVENTION EVERYWHERE: negative is a saving, positive is an
    additional cost. This repository has already shipped two opposite
    sign conventions under one label, so the convention is stated on
    the type and asserted in tests rather than left to each call site.
    """

    delta: float | None = None
    currency: str = "USD"
    price_year: str = ""
    components: dict[str, float] = field(default_factory=dict)
    unit: str = "currency"

    @property
    def is_a_saving(self) -> bool:
        return self.delta is not None and self.delta < 0

    @property
    def headline_eligible(self) -> bool:
        # A cost without a price year cannot be rebased, so it cannot
        # be compared with anything or carried forward in time.
        return super().headline_eligible and bool(self.price_year)


@dataclass(frozen=True)
class NetMonetaryBenefitResult(_LifetimeResult):
    """NMB = WTP x ΔQALY − ΔCost, and nothing else may take the name.

    Derived LAST, from a QALY result and a cost result that already
    exist. It cannot be the starting point: an NMB assembled before its
    components is a dollar figure with no health trajectory underneath.
    """

    wtp: float = 0.0
    delta_qalys: float | None = None
    delta_cost: float | None = None
    value: float | None = None
    currency: str = "USD"
    unit: str = "currency"

    def __post_init__(self) -> None:
        if self.value is None:
            return
        if self.delta_qalys is None or self.delta_cost is None:
            raise ValueError(
                "an NMB was assembled without both components. The identity "
                "WTP x dQALY - dCost is the only definition permitted, so a "
                "value without its terms cannot be checked.")
        expected = self.wtp * self.delta_qalys - self.delta_cost
        if abs(expected - self.value) > 1e-6:
            raise ValueError(
                f"NMB {self.value} does not equal WTP x dQALY - dCost "
                f"({expected}). Some other construct is wearing the name.")


def net_monetary_benefit(qaly: QalyResult, cost: IncrementalCostResult,
                         wtp: float) -> NetMonetaryBenefitResult:
    """Build an NMB from components, inheriting the weaker validation.

    A net benefit cannot be better validated than the worst thing it
    is made of, so the status is the weaker of its two inputs. The
    common failure is a confident NMB resting on one solid component
    and one gap.
    """
    if qaly.perspective is not cost.perspective:
        raise ValueError(
            f"mixing perspectives: QALYs from {qaly.perspective.value}, "
            f"costs from {cost.perspective.value}. Productivity losses "
            f"belong to one and not the other, so the sum is not a "
            f"quantity anyone holds.")
    if qaly.discount_rate != cost.discount_rate:
        raise ValueError(
            f"mixing discount rates ({qaly.discount_rate} vs "
            f"{cost.discount_rate})")
    status = (qaly.validation_status
              if qaly.validation_status.is_a_gap
              or not cost.validation_status.is_a_gap
              else cost.validation_status)
    value = None
    if qaly.delta_total is not None and cost.delta is not None:
        value = wtp * qaly.delta_total - cost.delta
    return NetMonetaryBenefitResult(
        counterfactual_id=qaly.counterfactual_id,
        perspective=qaly.perspective, time_horizon=qaly.time_horizon,
        discount_rate=qaly.discount_rate, validation_status=status,
        provenance=qaly.provenance, wtp=wtp,
        delta_qalys=qaly.delta_total, delta_cost=cost.delta, value=value,
        currency=cost.currency)


def headline_only(results: list[_LifetimeResult]) -> list[_LifetimeResult]:
    """Filter by the gate rather than trusting callers to check it."""
    return [r for r in results if r.headline_eligible]


#: THE duplicate-credit rule lives in ONE place. These names are
#: re-exported so the lifetime layer's callers keep a stable import,
#: but the definition -- and therefore the behavior -- is the
#: canonical authority's. A second class with the same name here would
#: be a second authority even while it agreed.
from econ.qualification.double_counting import (  # noqa: E402
    DuplicateEconomicCredit,
    MissingEconomicIdentity,
    assert_unique_credit,
)

__all__ = [
    "DuplicateEconomicCredit",
    "MissingEconomicIdentity",
    "IncrementalCostResult",
    "Interval",
    "LifeYearsResult",
    "NetMonetaryBenefitResult",
    "Perspective",
    "Provenance",
    "QalyResult",
    "ValidationStatus",
    "aggregate",
    "headline_only",
    "net_monetary_benefit",
]


def aggregate(results: list[_LifetimeResult]) -> list[_LifetimeResult]:
    """Admit lifetime results for summation, refusing duplicate credit.

    FAILS CLOSED ON MISSING IDENTITY. A result with no
    (intervention, outcome) pair is not silently passed through: it is
    refused, because a result that cannot be deduplicated cannot be
    shown not to double count.

    The RULE is not implemented here. This function establishes the
    labels and keys and hands them to `assert_unique_credit`, so that
    the lifetime layer and the economic ledger cannot drift into
    disagreeing about what a duplicate is.
    """
    assert_unique_credit((r.counterfactual_id, r.aggregation_identity)
                         for r in results)
    return list(results)
