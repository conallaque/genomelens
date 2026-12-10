# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Result-level qualification: one object, carried on every economic result.

WHAT WAS MISSING. This repository already had four kinds of provenance --
parameter tiers (`econ/params.py`), identity qualification
(`econ/benefit_identity.py`), evidence gates (`econ/survival_evidence.py`)
and per-link chain status (`econ/prevent_chain.py`) -- and no canonical
result-level statement. Measured before this module existed: the live
economics payload carried `identity_qualification` per row and NOTHING at
the result level. `[k for k in result if "qualif" in k]` returned `[]`.

So a consumer could see that a row's IDENTITY was sound and still have no way
to ask "how defensible is this dollar figure?".

THE DIMENSIONS. A dollar figure rests on eight separable claims, and they
fail independently. Collapsing them loses the actionable part -- which claim
to go fix:

    identity          is this one benefit, or two spellings of one?
    clinical_state    is the genotype's clinical meaning resolved?
    decision          is there an action this changes?
    comparator        changed RELATIVE TO WHAT? usual care must be modeled.
    health_effect     does the action change events, QALYs or survival?
    attribution       is the change attributable to the GENOME, or would
                      ordinary care have got there anyway?
    provenance        are the parameters sourced?
    survival_evidence for anything claiming life-years: is the mortality
                      chain complete? (`econ/survival_evidence.py`)

THE DERIVATION RULE. The result is the WEAKEST dimension. Never the presence
of a value, never a caller's assertion. `EconomicResultQualification` has no
constructor that accepts a status: `derive()` computes it, and
`__post_init__` recomputes and rejects any mismatch, so even
`dataclasses.replace` cannot forge one. A caller who could set it would set
it -- every defect in `result_qualification.py`'s docstring is an instance of
a number wearing a label nothing computed.

WHY A GATEWAY. `report/payload.py`, `report/findings_first.py`,
`report/renderers.py` and `chat.py` each decided independently whether a
number was worth showing, and inferred evidence status from field names and
label strings. `EconomicResultGateway.build()` is the one constructor. A
renderer receives an already-qualified result and displays it; it does not
get to conclude "published" from the fact that a key is called `cost`.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.economic_result` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.economic_result"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "economic_result", _sys.modules[__name__])

import enum
from typing import TYPE_CHECKING
from dataclasses import dataclass, field

from core.unestablished import Unestablished  # defined in core (vocabulary below econ); re-exported here, the same class
from econ.qualification.result_qualification import (QualifiedInput, ResultQualification,
                                       TIER_CEILING)


class Dimension(enum.Enum):
    """The eight claims a booked economic figure rests on."""

    IDENTITY = "identity"
    CLINICAL_STATE = "clinical_state"
    DECISION = "decision"
    COMPARATOR = "comparator"
    HEALTH_EFFECT = "health_effect"
    ATTRIBUTION = "attribution"
    PROVENANCE = "provenance"
    SURVIVAL_EVIDENCE = "survival_evidence"


#: Dimensions every economic result must state. `survival_evidence` is
#: excluded: it applies only to results claiming life-years, and demanding it
#: of a cost-only result would report a false gap.
ALWAYS_REQUIRED: tuple[Dimension, ...] = tuple(
    d for d in Dimension if d is not Dimension.SURVIVAL_EVIDENCE)

#: Quantities whose claim is about survival, so the mortality chain applies.
SURVIVAL_QUANTITIES = frozenset({"ΔLY", "dLY", "delta_life_years",
                                 "life_years", "incremental_life_years"})


class UnqualifiedResult(RuntimeError):
    """Raised when a result would reach a user without qualification."""


class QualificationForged(RuntimeError):
    """Raised when a caller's asserted status disagrees with the derivation."""


@dataclass(frozen=True)
class DimensionStatus:
    """One dimension's state, and what it can support.

    `established=False` is not the same as a bad tier. An unestablished
    comparator means nobody modeled usual care; a `tier="assumption"`
    comparator means somebody did and guessed. The first is UNRESOLVED, the
    second ASSUMPTION_DRIVEN, and telling a reader to go collect data they
    already have is the error this separation prevents.
    """

    dimension: Dimension
    established: bool
    tier: str = "missing"
    detail: str = ""
    blocked_reason: str = ""
    unestablished_reason: Unestablished | None = None
    """Typed. Required whenever `established` is False, so a consumer can
    branch on the reason without parsing `detail`."""

    offending_field: str = ""
    offending_value: str = ""
    """Which input, and what it was. §7 requires the refusal to name them."""

    def __post_init__(self) -> None:
        if not self.established and self.unestablished_reason is None:
            raise ValueError(
                f"{self.dimension.value}: established=False needs a typed "
                f"unestablished_reason; free text in `detail` is not "
                f"machine-readable")
        if self.established and self.unestablished_reason is not None:
            raise ValueError(
                f"{self.dimension.value}: established=True cannot carry "
                f"{self.unestablished_reason.value!r}")

    @property
    def ceiling(self) -> ResultQualification:
        if self.blocked_reason:
            return ResultQualification.REFUSED
        if not self.established:
            if self.unestablished_reason is Unestablished.POLICY_REFUSAL:
                return ResultQualification.REFUSED
            return ResultQualification.UNRESOLVED
        return TIER_CEILING.get(self.tier.lower(),
                                ResultQualification.UNRESOLVED)

    def as_dict(self) -> dict:
        return {"dimension": self.dimension.value,
                "established": self.established, "tier": self.tier,
                "status": self.ceiling.value, "detail": self.detail,
                "blocked_reason": self.blocked_reason,
                "unestablished_reason":
                    self.unestablished_reason.value
                    if self.unestablished_reason else None,
                "is_a_data_gap":
                    self.unestablished_reason.is_a_data_gap
                    if self.unestablished_reason else False,
                "offending_field": self.offending_field,
                "offending_value": self.offending_value}


@dataclass(frozen=True)
class EconomicResultQualification:
    """How defensible one economic number is. Derived, never asserted.

    Construct with `derive()`. The `status` field is present so the object
    serializes cleanly and so `__post_init__` can verify it, NOT so a caller
    can choose it.
    """

    status: ResultQualification
    dimensions: tuple[DimensionStatus, ...]
    synthetic: bool = False
    reasons: tuple[str, ...] = field(default_factory=tuple)
    unresolved_inputs: tuple[str, ...] = field(default_factory=tuple)
    blocked_by: tuple[str, ...] = field(default_factory=tuple)

    def __post_init__(self) -> None:
        # THE FORGERY GUARD. Recomputed here rather than trusted, so that
        # neither a direct constructor call nor `dataclasses.replace` can
        # install a status the dimensions do not support.
        expected = _weakest(self.dimensions, self.synthetic)
        if self.status is not expected:
            raise QualificationForged(
                f"status={self.status.value!r} was asserted but the "
                f"dimensions derive {expected.value!r}. Qualification is "
                f"computed from the weakest dimension; it is not a field a "
                f"caller sets. Weakest: "
                f"{[d.dimension.value for d in self.dimensions if d.ceiling is expected]}")

    # ── the dimensional accessors §1 asks for ────────────────────────────
    def _of(self, d: Dimension) -> ResultQualification:
        for s in self.dimensions:
            if s.dimension is d:
                return s.ceiling
        return ResultQualification.UNRESOLVED

    @property
    def identity_status(self): return self._of(Dimension.IDENTITY)

    @property
    def clinical_state_status(self): return self._of(Dimension.CLINICAL_STATE)

    @property
    def decision_status(self): return self._of(Dimension.DECISION)

    @property
    def comparator_status(self): return self._of(Dimension.COMPARATOR)

    @property
    def health_effect_status(self): return self._of(Dimension.HEALTH_EFFECT)

    @property
    def attribution_status(self): return self._of(Dimension.ATTRIBUTION)

    @property
    def provenance_status(self): return self._of(Dimension.PROVENANCE)

    @property
    def survival_evidence_status(self):
        return self._of(Dimension.SURVIVAL_EVIDENCE)

    @property
    def assumption_driven(self) -> bool:
        return self.status is ResultQualification.ASSUMPTION_DRIVEN

    @property
    def bookable(self) -> bool:
        return self.status.is_bookable

    @property
    def weakest_dimensions(self) -> tuple[str, ...]:
        return tuple(d.dimension.value for d in self.dimensions
                     if d.ceiling is self.status)

    def as_dict(self) -> dict:
        return {"status": self.status.value, "bookable": self.bookable,
                "synthetic": self.synthetic,
                "assumption_driven": self.assumption_driven,
                "weakest_dimensions": list(self.weakest_dimensions),
                "reasons": list(self.reasons),
                "unresolved_inputs": list(self.unresolved_inputs),
                "blocked_by": list(self.blocked_by),
                "identity_status": self.identity_status.value,
                "clinical_state_status": self.clinical_state_status.value,
                "decision_status": self.decision_status.value,
                "comparator_status": self.comparator_status.value,
                "health_effect_status": self.health_effect_status.value,
                "attribution_status": self.attribution_status.value,
                "provenance_status": self.provenance_status.value,
                "survival_evidence_status":
                    self.survival_evidence_status.value,
                "dimensions": [d.as_dict() for d in self.dimensions],
                "rule": ("Derived from the weakest dimension. A result does "
                         "not become evidence-qualified because its value "
                         "is non-null.")}


def _weakest(dims: tuple[DimensionStatus, ...],
             synthetic: bool) -> ResultQualification:
    """The derivation. Kept module-level so `__post_init__` can call it."""
    if not dims:
        # Nothing declared. Not "fine by default" -- nobody said what this
        # rests on, so it cannot be qualified by inspecting it.
        return ResultQualification.UNRESOLVED
    worst = min(dims, key=lambda d: d.ceiling.rank).ceiling
    if synthetic and worst.rank > ResultQualification.SYNTHETIC.rank:
        return ResultQualification.SYNTHETIC
    return worst


def derive(dimensions, *, synthetic: bool = False,
           reasons: tuple[str, ...] = ()) -> EconomicResultQualification:
    """Build a qualification from dimension statuses. The only way in."""
    dims = tuple(dimensions)
    seen = [d.dimension for d in dims]
    if len(seen) != len(set(seen)):
        raise ValueError(f"duplicate dimension: {seen}")
    status = _weakest(dims, synthetic)
    unresolved = tuple(f"{d.dimension.value}:"
                       f"{d.unestablished_reason.value}"
                       for d in dims
                       if not d.established and not d.blocked_reason)
    blocked = tuple(f"{d.dimension.value}: {d.blocked_reason}"
                    for d in dims if d.blocked_reason)
    auto = tuple(f"{d.dimension.value} is {d.ceiling.value}"
                 f"{(' — ' + d.detail) if d.detail else ''}"
                 for d in dims if d.ceiling is status)
    return EconomicResultQualification(
        status=status, dimensions=dims, synthetic=synthetic,
        reasons=tuple(reasons) + auto, unresolved_inputs=unresolved,
        blocked_by=blocked)


if TYPE_CHECKING:                        # pragma: no cover
    from econ.qualification.double_counting import EconomicIdentity, IdentitySource


#: The arm and the beneficiary of the personal medical headline. Each is
#: defined ONCE for every producer path that decides what may enter it --
#: `EconomicResult.headline_eligible` and the summation paths in
#: `econ/qualified_surface.py` -- so the headline and its buckets cannot drift
#: apart on either. `report/validate.py` restates both independently.
PERSONAL_MEDICAL_ARMS = ("", "individual_health")
INDIVIDUAL_BENEFICIARIES = ("", "individual")


def on_personal_medical_arm(arm) -> bool:
    """Whether an arm is the individual-health arm (or unstated)."""
    return arm in PERSONAL_MEDICAL_ARMS


def accrues_to_the_individual(beneficiary) -> bool:
    """Whether a beneficiary is the sequenced individual (or unstated).

    THE HEADLINE HAD NO BENEFICIARY TEST. Both admission checks read the
    arm only, so a qualified figure on the individual-health arm whose
    value accrues to a payer or to relatives entered the personal medical
    total, and only the reconciliation's own counter noticed afterwards.
    A beneficiary outside this vocabulary -- "patient" included -- fails
    closed, matching `economic_state` and `n_cross_beneficiary`.
    """
    return beneficiary in INDIVIDUAL_BENEFICIARIES


@dataclass(frozen=True)
class EconomicResult:
    """One user-visible economic figure, with everything §13 requires.

    `value=None` is legitimate and must still carry a qualification. An
    unresolved result is a statement, not an omission:

        {"value": null, "qualification": "unresolved",
         "reason": "intervention effect on mortality not established"}
    """

    quantity: str
    value: float | None
    unit: str
    qualification: EconomicResultQualification
    benefit_id: str = ""
    mechanism: str = ""
    arm: str = ""
    beneficiary: str = ""
    comparator: str = ""
    provenance: tuple[str, ...] = field(default_factory=tuple)
    uncertainty: str = ""
    notes: tuple[str, ...] = field(default_factory=tuple)

    #: THE CANONICAL CAUSAL-ECONOMIC IDENTITY, AUTHORED BY THE PRODUCER.
    #
    # ONE typed field rather than five loose strings, because five
    # strings can be partially filled and a partially-filled identity
    # reads as an identity at every call site that checks one of them.
    # `EconomicIdentity` refuses construction unless all three id
    # fields are non-empty, so a result either has a whole identity or
    # has none.
    #
    # DEFAULTS TO None, AND THAT IS THE FAIL-CLOSED CHOICE. Every
    # producer that has not been migrated yields a result that is
    # `aggregation_eligible = False`. The alternative -- defaulting to
    # a synthesized identity so old code keeps working -- is exactly
    # the defect this closes: a missing identity became a unique
    # identity, and a unique identity is guaranteed never to collide.
    #
    # `benefit_id`, `mechanism`, `gene`, `condition` and the display
    # label are NOT substitutes and must never be used to populate
    # this downstream. Contract: §7 of
    # docs/evidence/D15-AGGREGATION-SPEC.md.
    economic_identity: "EconomicIdentity | None" = None
    #: Where that identity came from. §7.5.
    identity_source: "IdentitySource" = None  # set in __post_init__
    #: THE DECOMPOSITION RELATION. §7.8.
    #
    # A COMPONENT shares its parent's whole identity by design -- it is
    # a named part of the same credit -- so without a component name
    # two parts of one parent are indistinguishable from duplicate
    # credit. Represented now, before any model produces components,
    # because the alternative is that the first such model gets built
    # to whatever the aggregator happens to accept.
    component_id: str = ""
    parent_result_id: str = ""
    #: THE FIGURES A RENDERER PRINTS BESIDE THIS ONE, as (quantity, value).
    #: A net benefit is displayed with its cost averted, its QALY value and
    #: its intervention cost; those are parts of THIS result, carrying its
    #: state, not results of their own -- so they can be checked against
    #: the rendered page without being countable, bookable or additive.
    components: tuple[tuple[str, float], ...] = ()
    #: The finding this result values, as the producer named it, so the
    #: ledger can say what a row is about without parsing its benefit id.
    source_finding: str = ""
    #: THE STUDY FRAME, carried when the producer states it (2026-09-27):
    #: the payload hardcoded price year, perspective and horizon to None for
    #: every result, so a lifetime carrier value inherited the report's
    #: ten-year label. `context` holds the source's population, intervention,
    #: setting, horizon, discounting, currency, price year and decision
    #: stage; `conditions` the statements the value holds only under (a
    #: stated age, a context); `interval` a (p05, p95) where one was drawn.
    price_year: int | None = None
    currency: str = ""
    perspective: str = ""
    time_horizon: str = ""
    context: dict | None = None
    conditions: tuple[str, ...] = ()
    interval: tuple[float, float] | None = None

    def __post_init__(self) -> None:
        # A frozen dataclass needs object.__setattr__ for a derived
        # default; the alternative is a mutable default that lies about
        # provenance when a caller passes an identity but no source.
        from econ.qualification.double_counting import IdentitySource as _IS
        if self.identity_source is None:
            object.__setattr__(
                self, "identity_source",
                _IS.MISSING if self.economic_identity is None
                else _IS.UNSTATED)

    @property
    def aggregation_eligible(self) -> bool:
        """Whether the canonical ledger may consider this result.

        SEPARATE FROM `bookable` AND FROM `headline_eligible`, and all
        three are needed. `bookable` asks whether the QUANTITY is
        admissible. `headline_eligible` asks whether it belongs in THE
        number. This asks whether the result can be shown not to
        double count -- which is a question about identity, and a
        result can pass the other two and fail this one.
        """
        return (self.economic_identity is not None
                and self.identity_source.admissible_for_aggregation)

    @property
    def identity_exclusion_reason(self):
        """Why the ledger refuses this result, or None if it does not."""
        from econ.qualification.double_counting import (ExclusionReason as _ER,
                                          IdentitySource as _IS)
        # PROVISIONAL IS REPORTED BEFORE MISSING, even though a
        # provisional row also has no usable identity. Both statements
        # are true; only one is actionable. "A label exists and is
        # refused" points at authoring an identity for a KNOWN decision;
        # "nothing exists" points at finding the decision first. Ordering
        # them the other way round is true and uninformative -- the same
        # reason the ledger reports an external reference as an external
        # reference rather than as not-headline-eligible.
        if self.identity_source is _IS.PROVISIONAL_LABEL_BASED:
            return _ER.PROVISIONAL_IDENTITY_SOURCE
        if self.economic_identity is None:
            return _ER.MISSING_ECONOMIC_IDENTITY
        if not self.identity_source.admissible_for_aggregation:
            return _ER.PROVISIONAL_IDENTITY_SOURCE
        return None

    @property
    def bookable(self) -> bool:
        """A figure may enter a headline total only if BOTH hold."""
        return self.value is not None and self.qualification.bookable

    @property
    def headline_eligible(self) -> bool:
        """Whether this may appear in THE authoritative headline total.

        Stricter than `bookable`, deliberately. `bookable` admits
        PARTIALLY_SUPPORTED, which is right for "may be summed into a
        category"; the headline is the number a reader treats as the
        answer, so it admits EVIDENCE_QUALIFIED only.

        Also refuses a result whose arm is not the individual-health arm:
        reproductive and family-cascade value accrue to a different
        beneficiary and must not be added to a personal medical total. And a
        result on that arm whose beneficiary is not the individual, for the
        same reason: a payer's saving is not the person's medical value.

        And refuses a quantity the contract does not admit to a currency
        headline. A cost offset, a QALY value or an intervention cost is a
        part of a net benefit; marked eligible, a qualified cost offset read
        as a candidate for the total beside the NPV that already contains
        it. The aggregation pre-filters on the same contract, so this moves
        no headline: it makes the flag say what the total does.
        """
        from econ.qualification.quantity_contract import is_headline_admissible
        from econ.qualification.result_qualification import ResultQualification
        if self.value is None:
            return False
        if self.qualification.status is not \
                ResultQualification.EVIDENCE_QUALIFIED:
            return False
        if not is_headline_admissible(self.quantity):
            return False
        return (on_personal_medical_arm(self.arm)
                and accrues_to_the_individual(self.beneficiary))

    # ── §2 accessors, so a renderer need not reach through the
    # qualification object to answer an obvious question ────────────────
    @property
    def qualification_dimensions(self) -> dict:
        return {d.dimension.value: d.ceiling.value
                for d in self.qualification.dimensions}

    @property
    def blocked_by(self) -> tuple[str, ...]:
        return self.qualification.blocked_by

    @property
    def reasons(self) -> tuple[str, ...]:
        return self.qualification.reasons

    @property
    def health_effect(self):
        return self.qualification.health_effect_status

    @property
    def attribution(self):
        return self.qualification.attribution_status

    @property
    def reason(self) -> str:
        """The one-line 'why not' a payload and a renderer both need."""
        q = self.qualification
        if q.blocked_by:
            return q.blocked_by[0]
        # A caller-supplied reason comes first in `reasons` (derive() appends
        # the auto-generated ones after), and it is more useful than listing
        # all eight dimensions back at the reader.
        if q.reasons:
            return q.reasons[0]
        if q.unresolved_inputs:
            return f"{', '.join(q.unresolved_inputs)} not established"
        return ""

    @property
    def blocker(self):
        """Typed reason this result is not a booked number, or None.

        Derived from the prose reason rather than asserted alongside it,
        so the two cannot drift apart -- a type set by hand beside a
        sentence written later is how a label stops describing its result.
        """
        from econ.qualification.qualification_reasons import classify
        if self.bookable:
            return None
        return classify(self.reason or "")

    def as_dict(self) -> dict:
        return {"quantity": self.quantity, "value": self.value,
                "unit": self.unit, "bookable": self.bookable,
                "headline_eligible": self.headline_eligible,
                "qualification_dimensions": self.qualification_dimensions,
                "blocked_by": list(self.blocked_by),
                "reasons": list(self.reasons),
                "qualification": self.qualification.status.value,
                "reason": self.reason,
                # TYPED, so "why is this not a number?" is answered by a
                # count rather than by reading nine sentences and grouping
                # them by eye. None when no rule matches -- an
                # unclassified result is visible in the count and a
                # misclassified one is not.
                "blocker": (_b.value if (_b := self.blocker) else None),
                "blocker_is_closable": (
                    self.blocker.is_closable if self.blocker else None),
                "benefit_id": self.benefit_id, "mechanism": self.mechanism,
                "arm": self.arm, "beneficiary": self.beneficiary,
                "comparator": self.comparator,
                "provenance": list(self.provenance),
                "uncertainty": self.uncertainty,
                "notes": list(self.notes),
                "components": [{"quantity": q, "value": v}
                               for q, v in self.components],
                "source_finding": self.source_finding,
                "context": self.context,
                "conditions": list(self.conditions),
                "interval": (list(self.interval) if self.interval else None),
                "qualification_detail": self.qualification.as_dict()}


class EconomicResultGateway:
    """The canonical constructor. Renderers consume; they do not decide.

    `build()` refuses a result that omits a required dimension, so "we
    forgot to state the comparator" cannot present as "the comparator is
    fine". That refusal is the whole mechanism: a producer that has not
    thought about attribution gets an exception, not a default.
    """

    @staticmethod
    def required_dimensions(quantity: str) -> tuple[Dimension, ...]:
        req = list(ALWAYS_REQUIRED)
        if quantity in SURVIVAL_QUANTITIES:
            req.append(Dimension.SURVIVAL_EVIDENCE)
        return tuple(req)

    @classmethod
    def build(cls, quantity: str, value: float | None, unit: str, *,
              dimensions, synthetic: bool = False,
              benefit_id: str = "", mechanism: str = "", arm: str = "",
              beneficiary: str = "", comparator: str = "",
              provenance: tuple[str, ...] = (), uncertainty: str = "",
              reasons: tuple[str, ...] = (),
              notes: tuple[str, ...] = (),
              economic_identity=None, identity_source=None,
              component_id: str = "",
              parent_result_id: str = "",
              components: tuple[tuple[str, float], ...] = (),
              source_finding: str = "",
              price_year: int | None = None, currency: str = "",
              perspective: str = "", time_horizon: str = "",
              context: dict | None = None,
              conditions: tuple[str, ...] = (),
              interval: tuple[float, float] | None = None,
              ) -> EconomicResult:
        dims = tuple(dimensions)
        have = {d.dimension for d in dims}
        missing = [d.value for d in cls.required_dimensions(quantity)
                   if d not in have]
        if missing:
            raise UnqualifiedResult(
                f"{quantity}: no status declared for {missing}. Every "
                f"required dimension must be stated -- an omitted dimension "
                f"would otherwise read as a satisfied one.")
        return EconomicResult(
            quantity=quantity, value=value, unit=unit,
            qualification=derive(dims, synthetic=synthetic, reasons=reasons),
            benefit_id=benefit_id, mechanism=mechanism, arm=arm,
            beneficiary=beneficiary, comparator=comparator,
            provenance=tuple(provenance), uncertainty=uncertainty,
            notes=tuple(notes),
            economic_identity=economic_identity,
            identity_source=identity_source,
            component_id=component_id, parent_result_id=parent_result_id,
            components=tuple(components), source_finding=source_finding,
            price_year=price_year, currency=currency, perspective=perspective,
            time_horizon=time_horizon, context=context,
            conditions=tuple(conditions), interval=interval)

    @classmethod
    def unresolved(cls, quantity: str, unit: str, *, missing: str,
                   reason: Unestablished = Unestablished.MISSING,
                   **kw) -> EconomicResult:
        """A result nobody could compute. Still carries a qualification."""
        dims = [DimensionStatus(d, established=False, detail=missing,
                                unestablished_reason=reason)
                for d in cls.required_dimensions(quantity)]
        return cls.build(quantity, None, unit, dimensions=dims,
                         reasons=(missing,), **kw)

    @classmethod
    def refused(cls, quantity: str, unit: str, *, reason: str,
                **kw) -> EconomicResult:
        """A policy refusal, distinct from a data gap."""
        if not reason.strip():
            raise ValueError("a refusal must state its reason")
        dims = [DimensionStatus(
            d, established=False, blocked_reason=reason,
            unestablished_reason=Unestablished.POLICY_REFUSAL)
            for d in cls.required_dimensions(quantity)]
        return cls.build(quantity, None, unit, dimensions=dims,
                         reasons=(reason,), **kw)


#: Display labels §19 requires. The renderer looks the phrase up; it does not
#: infer one from a field name or the presence of a value.
DISPLAY_LABEL = {
    ResultQualification.EVIDENCE_QUALIFIED: "EVIDENCE-QUALIFIED ESTIMATE",
    ResultQualification.PARTIALLY_SUPPORTED: "PARTIALLY SUPPORTED ESTIMATE",
    ResultQualification.SYNTHETIC: "SYNTHETIC MODEL DEMO",
    ResultQualification.ASSUMPTION_DRIVEN: "ASSUMPTION-DRIVEN SCENARIO",
    ResultQualification.UNVERIFIED_IMPLEMENTATION:
        "UNVERIFIED IMPLEMENTATION",
    ResultQualification.LEGACY_UNQUALIFIED: "LEGACY, IDENTITY UNQUALIFIED",
    ResultQualification.UNRESOLVED: "UNRESOLVED",
    ResultQualification.REFUSED: "REFUSED",
}


def display_label(q) -> str:
    """The user-facing phrase for a qualification or a result."""
    status = getattr(getattr(q, "qualification", q), "status", q)
    if isinstance(status, EconomicResultQualification):
        status = status.status
    return DISPLAY_LABEL[status]
