# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Carrier finding -> reproductive context -> which decision is live today.

WHY THIS IS A STATE MACHINE AND NOT A PRICE. `econ/reproductive_canonical.py`
already holds the economics, and its docstring records what happened the last
time this repo tried to put one number on an averted affected birth: three
overlapping tables priced the same cystic-fibrosis outcome at $300,000,
$300,000 and $7,718,929. Collapsing them was the fix. Adding a fourth table
here would undo it, so this module prices nothing. It answers the prior
question, which the engine could not answer at all:

    given the SAME carrier finding, what decision is on the table RIGHT NOW,
    and what changed when the clinical record changed?

WHAT WAS ACTUALLY BROKEN. `core/clinical_state_context.py` finally made
`PartnerTestingStatus` representable -- the field whose absence, in its own
words, "made carrier results uninterpretable" -- and nothing consumed it. A
CFTR carrier result therefore rendered identically for three people whose
situations have nothing in common:

    no reproductive context recorded   a finding to revisit, someday
    planning, partner untested         a decision due before conception
    partner negative on a panel        a materially smaller residual risk

The first is worth reporting and not booking. The second is the single most
time-sensitive thing a consumer genome can surface. The third is the one the
engine most needs to be able to reach, because it is the case where MORE
information makes the pathway worth LESS, and a value model that cannot go
down is a sales sheet.

THE INVARIANT THIS LAYER PROTECTS. Unknown is not negative, twice over.
`ReproductivePlanning.NOT_RECORDED` is not `NOT_PLANNING`: nobody asked, and
an unasked question may not support a reassuring conclusion. And
`PartnerTestingStatus.NEGATIVE_ON_PANEL` is not "partner is not a carrier":
a panel tests variants, not a gene, so residual risk is reduced and never
eliminated -- which is why the enum member is spelled the way it is. An
unnamed panel is weaker still and supports no residual-risk claim at all.

THE STATES BELOW ARE MUTUALLY EXCLUSIVE POSITIONS ON ONE PATHWAY sharing ONE
benefit id, exactly as in `econ/expression_state.py`. A longitudinal model
moves between them. Nothing ever sums them, and there is deliberately no
aggregate here that could be summed by accident.

NO QALY AND NO LIFE-YEAR IS EMITTED FROM THIS MODULE, structurally --
`ReproductiveValueStatement` raises if you try. Averted-affected-birth QALYs
are a contested construct, the only QALY figure registered for this pathway
(`CFTR_RECORD.health["qaly_loss"]`) is `EvidenceTier.ASSUMPTION` and says so
about itself, and the life-year component is an explicit KNOWN GAP. The state
transitions are required to work anyway, and they do: not one dollar figure
moves across the three states, and all three are still distinguishable,
actionable and differently valued.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.reproductive_state` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.reproductive_state"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "reproductive_state", _sys.modules[__name__])

from dataclasses import dataclass, field, replace
from enum import Enum

from core.clinical_state_context import (
    EMPTY_REPRODUCTIVE,
    ClinicalStateContext,
    PartnerTestingStatus,
    ReproductiveContext,
    ReproductivePlanning,
    TemporalContext,
)
from econ.pathways.reproductive.reproductive_canonical import CANONICAL_RECORDS, ReproductiveRecord
from econ.qualification.value_mechanism import ValueMechanism, ValueRealizationState
from econ.research.value_of_knowing_earlier import (
    MODELED,
    Quantity,
    modeled,
    not_applicable,
    refused,
    unsupported,
)

# ── the arm and its beneficiary, both borrowed rather than re-declared ──
#
# `econ/cross_modal.py` deduplicates on exact string equality over the tuple
# `(economic_benefit_id, analysis_arm, beneficiary)`. A second spelling of
# any of the three shares no bucket with the first, so both claims survive
# and both book. The reproductive arm already has a spelling in production:
# `econ/reproductive_value.py:379` returns `beneficiary="prospective_child"`,
# and that is the value the ledger rows carrying THIS benefit id use
# (`tools/coverage_frontier_v4.py:179`, `tools/coverage_frontier_v5.py:166`).
# So this module reuses it verbatim instead of introducing a competing one.
REPRODUCTIVE_ARM = "reproductive"
REPRODUCTIVE_BENEFICIARY = "prospective_child"
"""NOT the sequenced individual. That is the entire reason this is a
separate arm -- see `econ/value_mechanism.py::ValueMechanism.beneficiary`."""


class Inheritance(Enum):
    """Which inheritance pattern the pathway follows.

    Load-bearing, not decorative: it decides whether partner testing is the
    lever at all. For an autosomal recessive condition the partner's carrier
    status is half the risk equation. For an X-linked condition a female
    carrier's sons are at risk whatever the partner carries, so offering
    partner carrier testing as THE reproductive decision would be wrong --
    generically wrong, in every X-linked pathway, not a special case.
    """

    AUTOSOMAL_RECESSIVE = "autosomal_recessive"
    X_LINKED = "x_linked"

    @property
    def partner_status_determines_risk(self) -> bool:
        return self is Inheritance.AUTOSOMAL_RECESSIVE


class ReproductiveDecisionState(Enum):
    """Where on the one reproductive pathway this person currently stands."""

    NOT_APPLICABLE = "not_applicable"
    """No carrier finding on this pathway, so there is nothing to decide."""

    FUTURE_CONDITIONAL = "future_conditional"
    """Carrier finding, and nobody recorded whether a pregnancy is planned.

    The default for a consumer genome, and the state that must NOT decay into
    "worth nothing". The finding keeps indefinitely and re-triggers the day
    plans change, which is why the realization state is
    CONDITIONAL_ON_FAMILY_PLANNING rather than a zero."""

    NO_LIVE_DECISION = "no_live_decision"
    """Recorded as not planning, or childbearing complete. The ONLY state
    that may support a negative conclusion, and it earns that by being a
    recorded answer rather than an unasked question."""

    PARTNER_TESTING_INDICATED = "partner_testing_indicated"
    """A decision is live and the partner has not been tested. The most
    time-sensitive thing a carrier result can mean."""

    PARTNER_TESTING_IN_PROGRESS = "partner_testing_in_progress"
    """The test is ordered and the result is not back. Distinct from
    INDICATED because the action is following up, not offering: telling a
    couple who are already waiting to go and get tested is a defect."""

    PARTNER_TESTING_DECLINED = "partner_testing_declined"
    """Offered and refused. Distinct again, because the partner-testing route
    is closed by the couple's own choice while the reproductive decision is
    still live -- prenatal diagnosis and donor options do not require it, and
    re-offering the declined test is not the next action."""

    PARTNER_STATUS_NOT_DETERMINATIVE = "partner_status_not_determinative"
    """A live decision on a pathway where partner carrier status is not the
    lever (X-linked). The reproductive decision exists; partner testing is
    not how it is resolved."""

    RESIDUAL_RISK_AFTER_NEGATIVE_PANEL = "residual_risk_after_negative_panel"
    """Partner screened negative ON A PANEL. Risk reduced, never eliminated,
    by an amount nobody in this repo has registered."""

    AT_RISK_COUPLE = "at_risk_couple"
    """Both partners carry. The resolved state with the highest stakes and
    the one place the couple's own reproductive options -- not more testing
    -- are the decision."""

    @property
    def supports_negative_conclusion(self) -> bool:
        """Whether this state may be reported as "nothing here".

        Deliberately true for exactly two states. FUTURE_CONDITIONAL is not
        one of them: silence about reproductive plans is not a decision not
        to have children, and reporting it as one is how an unasked question
        becomes a reassurance nobody gave.
        """
        return self in (ReproductiveDecisionState.NOT_APPLICABLE,
                        ReproductiveDecisionState.NO_LIVE_DECISION)

    @property
    def partner_status_resolved(self) -> bool:
        return self in (
            ReproductiveDecisionState.RESIDUAL_RISK_AFTER_NEGATIVE_PANEL,
            ReproductiveDecisionState.AT_RISK_COUPLE)


class DecisionOpportunity(Enum):
    """The action that is actually available, named rather than implied."""

    NONE = "none"
    REVISIT_IF_PLANS_CHANGE = "revisit_if_plans_change"
    OFFER_PARTNER_CARRIER_TESTING = "offer_partner_carrier_testing"
    AWAIT_PENDING_PARTNER_RESULT = "await_pending_partner_result"
    REVISIT_DECLINED_PARTNER_TESTING = "revisit_declined_partner_testing"
    IDENTIFY_PARTNER_PANEL = "identify_partner_panel"
    WEIGH_RESIDUAL_RISK_AFTER_NEGATIVE_PANEL = "weigh_residual_risk"
    REPRODUCTIVE_OPTIONS_COUNSELLING = "reproductive_options_counselling"

    @property
    def is_current(self) -> bool:
        """Whether something is decidable now.

        `REVISIT_IF_PLANS_CHANGE` is deliberately NOT current. It is a real
        opportunity and it is not a live one, and flattening the difference
        is what made a conditional finding read as an actionable one.
        """
        return self not in (DecisionOpportunity.NONE,
                            DecisionOpportunity.REVISIT_IF_PLANS_CHANGE)


class ValueStanding(Enum):
    """An ORDINAL standing for the pathway, and emphatically not a dollar.

    It exists so the mandatory property -- more information must be able to
    make a pathway worth LESS -- is testable while every dollar figure stays
    refused. Ranks are comparable WITHIN one pathway across states. They are
    not comparable across pathways, not convertible to money, and not
    addable; `rank` is an order, so summing two of them means nothing.
    """

    NONE = "none"
    DORMANT = "dormant"
    LATENT_FUTURE = "latent_future"
    REDUCED_AFTER_PARTNER_NEGATIVE = "reduced_after_partner_negative"
    CURRENT_DECISION = "current_decision"
    CONFIRMED_AT_RISK = "confirmed_at_risk"

    @property
    def rank(self) -> int:
        return _STANDING_RANK[self]


#: NONE is the only zero, and it is reserved for "the finding is absent".
#: DORMANT outranks it because a recorded "not planning today" is a statement
#: about today; the genome does not expire and plans change.
_STANDING_RANK: dict[ValueStanding, int] = {
    ValueStanding.NONE: 0,
    ValueStanding.DORMANT: 1,
    ValueStanding.LATENT_FUTURE: 2,
    ValueStanding.REDUCED_AFTER_PARTNER_NEGATIVE: 3,
    ValueStanding.CURRENT_DECISION: 4,
    ValueStanding.CONFIRMED_AT_RISK: 5,
}


class RiskDirection(Enum):
    """What the partner information did to the couple's risk."""

    NOT_ASSESSED = "not_assessed"
    """No partner information bears on this pathway."""

    UNCHANGED = "unchanged"
    """Partner untested, pending or declined. The prior stands. Declining a
    test does not lower a risk, and a pending test has not lowered one yet."""

    REDUCED_NOT_ELIMINATED = "reduced_not_eliminated"
    """Negative on a NAMED panel. Direction known, magnitude refused."""

    NOT_ASSESSABLE = "not_assessable"
    """Negative on an unnamed panel. Not even the direction can be claimed:
    a negative is only as good as its panel, and without the panel's identity
    there is no coverage and no detection rate to reason about. The empty
    `partner_panel` is itself the finding."""

    CONFIRMED_AT_RISK = "confirmed_at_risk"


# ══════════════════════════════════════════════════════════════════════════
# The pathway spec — generic, with CFTR as the first instance
# ══════════════════════════════════════════════════════════════════════════

@dataclass(frozen=True)
class ReproductivePathwaySpec:
    """One recessive or X-linked carrier pathway and its single benefit id."""

    pathway_id: str
    benefit_id: str
    """The ACTION being valued, stable across every state below. Two
    spellings would share no dedup bucket in `econ/cross_modal.py` and both
    would survive -- the exact defect that booked one HFE genotype twice."""

    gene: str
    condition: str
    inheritance: Inheritance = Inheritance.AUTOSOMAL_RECESSIVE
    carrier_genotype_label: str = ""
    canonical_record_key: str = ""
    """Key into `econ.reproductive_canonical.CANONICAL_RECORDS`. Empty means
    no registered economics, which is a reportable state and not an excuse to
    substitute a generic one."""

    partner_test_label: str = ""
    """What the partner would actually be screened on, as registered."""

    @property
    def record(self) -> ReproductiveRecord | None:
        return CANONICAL_RECORDS.get(self.canonical_record_key) \
            if self.canonical_record_key else None


def _registered_partner_test(gene: str) -> str:
    """The partner test already registered for this gene, read not restated.

    `risk/family_planning.py::_RECESSIVE_CARRIER_FREQ` is the same table the
    canonical record's carrier frequency is sourced to, so reading the label
    from it keeps one gene's screening description in one place.
    """
    try:
        from risk.family_planning import _RECESSIVE_CARRIER_FREQ as FREQ
    except ImportError:                                    # pragma: no cover
        return ""
    return str((FREQ.get(gene) or {}).get("partner_test", ""))


CFTR_REPRODUCTIVE_SPEC = ReproductivePathwaySpec(
    pathway_id="pathway:cftr:reproductive_carrier",
    # The spelling already booked by `tools/coverage_frontier_v4.py:179` and
    # `tools/coverage_frontier_v5.py:166`. Matched exactly, on purpose.
    benefit_id="benefit:reproductive:cftr_partner_screening",
    gene="CFTR",
    condition="Cystic fibrosis",
    inheritance=Inheritance.AUTOSOMAL_RECESSIVE,
    carrier_genotype_label="CFTR recessive carrier, one pathogenic allele",
    canonical_record_key="CFTR",
    partner_test_label=_registered_partner_test("CFTR"),
)


# ══════════════════════════════════════════════════════════════════════════
# Residual risk, represented without inventing a detection rate
# ══════════════════════════════════════════════════════════════════════════

@dataclass(frozen=True)
class ResidualRisk:
    """What is left after the partner information, stated honestly.

    THE NUMBER THAT DOES NOT EXIST. A post-negative residual carrier
    probability is `prior x (1 - detection_rate)`, and no panel detection
    rate is registered anywhere in this repository -- a repo-wide search for
    one returns nothing but this module and the enum member that warns about
    it. So the posterior is REFUSED.

    What survives refusal is the DIRECTION, and it survives as arithmetic
    rather than as an opinion: a negative result cannot raise a carrier
    probability, so the posterior is bounded above by the prior, and strictly
    below it for any panel with a non-zero detection rate. That is enough to
    make the value go down without anybody guessing by how much.
    """

    direction: RiskDirection
    prior_partner_carrier: Quantity
    posterior_partner_carrier: Quantity
    posterior_upper_bound: Quantity
    panel: str = ""
    panel_detection_rate: Quantity = field(
        default_factory=lambda: unsupported(
            "no panel detection rate is registered in this repository"))
    statement: str = ""

    @property
    def panel_named(self) -> bool:
        return bool(self.panel.strip())

    @property
    def bound_is_strict(self) -> bool:
        """Whether a genuine REDUCTION may be claimed, as opposed to merely a
        non-increase. True only for a negative on a NAMED panel."""
        return self.direction is RiskDirection.REDUCED_NOT_ELIMINATED

    @property
    def eliminated(self) -> bool:
        """Always False, and a property rather than a field so that no caller
        and no future edit can set it True. A panel screens variants, not a
        gene; sequencing screens a gene, not a genome. There is no partner
        result in this model that takes residual risk to zero."""
        return False

    def as_dict(self) -> dict:
        return {"direction": self.direction.value,
                "prior_partner_carrier": self.prior_partner_carrier.as_dict(),
                "posterior_partner_carrier":
                    self.posterior_partner_carrier.as_dict(),
                "posterior_upper_bound": self.posterior_upper_bound.as_dict(),
                "bound_is_strict": self.bound_is_strict,
                "panel": self.panel, "panel_named": self.panel_named,
                "panel_detection_rate": self.panel_detection_rate.as_dict(),
                "eliminated": self.eliminated,
                "statement": self.statement}


# ══════════════════════════════════════════════════════════════════════════
# The value statement — refusals with reasons, and one real cost
# ══════════════════════════════════════════════════════════════════════════

@dataclass(frozen=True)
class DecisionCostComponent:
    """One cost of TAKING the decision, with its own evidence tier.

    Components are carried separately and never summed, which is the house
    style `econ/reproductive_canonical.py::scenarios()` sets: a conservative
    figure is expressed by naming what it counts, not by scaling an
    aggregate. It matters here because the registered partner-screening cost
    is a published cost-of-illness figure and the counseling cost beside it
    is uncited by its own admission; adding them would launder the second
    into the tier of the first.

    This is a cost of the DECISION and never the value of the pathway. The
    field names say so, because $386.75 appearing in a reproductive record
    would otherwise be read as what the pathway is worth.
    """

    label: str
    amount: Quantity
    tier: str = ""
    price_basis: str = ""
    currency_year: int | None = None
    jurisdiction: str = ""
    source_ids: tuple[str, ...] = ()
    note: str = ""

    def as_dict(self) -> dict:
        return {"label": self.label, "amount": self.amount.as_dict(),
                "tier": self.tier, "price_basis": self.price_basis,
                "currency_year": self.currency_year,
                "jurisdiction": self.jurisdiction,
                "source_ids": list(self.source_ids), "note": self.note}


@dataclass(frozen=True)
class ReproductiveValueStatement:
    """What this pathway is worth, in the only terms the evidence supports.

    Every monetary and health quantity here is a refusal with a reason. The
    type ENFORCES that rather than trusting it: a MODELED QALY, life-year or
    expected present value raises on construction. A convention can be
    forgotten by the next person adding a state; a constructor cannot.
    """

    benefit_id: str
    standing: ValueStanding
    realization: ValueRealizationState
    expected_present_value: Quantity
    qalys: Quantity
    life_years: Quantity
    decision_cost_components: tuple[DecisionCostComponent, ...] = ()
    analysis_arm: str = REPRODUCTIVE_ARM
    beneficiary: str = REPRODUCTIVE_BENEFICIARY
    note: str = ""

    def __post_init__(self) -> None:
        for name in ("expected_present_value", "qalys", "life_years"):
            q: Quantity = getattr(self, name)
            if q.status == MODELED:
                raise ValueError(
                    f"{name} may not be MODELED in econ.reproductive_state: "
                    f"averted-affected-birth value is exactly the construct "
                    f"econ/reproductive_canonical.py exists to keep auditable, "
                    f"and this module resolves STATE, not price")
        if self.beneficiary == "individual":
            raise ValueError(
                "reproductive value does not accrue to the sequenced "
                "individual; that is the premise of the separate arm")

    @property
    def additive_to_reference_case(self) -> bool:
        """Derived from the typed mechanism, never re-declared.

        `ValueMechanism.REPRODUCTIVE.aggregates_into_individual_health` is
        False (`econ/qualification/value_mechanism.py`) because the beneficiary is
        someone else, and `pipeline/stages/economic_outputs.py` serializes the same fact as
        `"additive_to_reference_case": False`. Reading the enum means an edit
        to the enum cannot leave this field silently stale.
        """
        return ValueMechanism.REPRODUCTIVE.aggregates_into_individual_health

    @property
    def dedup_key(self) -> tuple[str, str, str]:
        """The `econ/cross_modal.py::BenefitClaim.dedup_key` shape, so a
        claim built from this statement lands in the existing bucket."""
        return (self.benefit_id, self.analysis_arm, self.beneficiary)

    @property
    def bookable(self) -> bool:
        """Nothing here is ever bookable, and it is false for two independent
        reasons, so removing either one does not silently start booking."""
        return (self.realization.bookable_as_present_value
                and self.expected_present_value.established)

    def as_dict(self) -> dict:
        return {
            "benefit_id": self.benefit_id,
            "analysis_arm": self.analysis_arm,
            "beneficiary": self.beneficiary,
            "additive_to_reference_case": self.additive_to_reference_case,
            "standing": self.standing.value, "standing_rank":
                self.standing.rank,
            "realization": self.realization.value,
            "bookable": self.bookable,
            "expected_present_value": self.expected_present_value.as_dict(),
            "qalys": self.qalys.as_dict(),
            "life_years": self.life_years.as_dict(),
            "decision_cost_components":
                [c.as_dict() for c in self.decision_cost_components],
            "note": self.note,
        }


# ══════════════════════════════════════════════════════════════════════════
# The resolution
# ══════════════════════════════════════════════════════════════════════════

@dataclass(frozen=True)
class ReproductiveResolution:
    """One state, with every column a reader needs to check it.

    finding / context / canonical state / decision opportunity / usual-care
    comparator / value status, all six of them present in every state --
    because the states are only distinguishable if the distinguishing
    columns are always populated.
    """

    state: ReproductiveDecisionState
    spec: ReproductivePathwaySpec
    context: ReproductiveContext
    decision: DecisionOpportunity
    usual_care_comparator: str
    value: ReproductiveValueStatement
    residual_risk: ResidualRisk
    clinical_context: ClinicalStateContext | None = None
    carrier_finding_present: bool = True
    reason: str = ""
    findings: tuple[str, ...] = ()
    """Things wrong with the CONTEXT rather than with the person -- an
    unnamed partner panel, an unrecorded planning status. They are findings
    because each one is a question somebody can go and answer."""

    modality_changed: tuple[str, ...] = ()
    """Which modalities moved since the previous state in a transition, from
    `ClinicalStateContext.modality_diff`. Populated by `transition_demo` so
    the claim "the finding never changed" is derived, not asserted."""

    @property
    def benefit_id(self) -> str:
        """ONE id across every state. The states are positions on one
        pathway, not several benefits, and must never both book."""
        return self.spec.benefit_id

    @property
    def finding_label(self) -> str:
        return (self.spec.carrier_genotype_label
                or f"{self.spec.gene} carrier")

    def as_dict(self) -> dict:
        return {
            "finding": {"gene": self.spec.gene,
                        "condition": self.spec.condition,
                        "label": self.finding_label,
                        "inheritance": self.spec.inheritance.value,
                        "present": self.carrier_finding_present,
                        "pathway_id": self.spec.pathway_id},
            "context": self.context.as_dict(),
            "state": self.state.value,
            "supports_negative_conclusion":
                self.state.supports_negative_conclusion,
            "decision": {"opportunity": self.decision.value,
                         "is_current": self.decision.is_current},
            "usual_care_comparator": self.usual_care_comparator,
            "value": self.value.as_dict(),
            "residual_risk": self.residual_risk.as_dict(),
            "benefit_id": self.benefit_id,
            "additive_to_reference_case":
                self.value.additive_to_reference_case,
            "reason": self.reason,
            "findings": list(self.findings),
            "modality_changed": list(self.modality_changed),
        }


# ── usual-care comparators ───────────────────────────────────────────────
# Every one of these is a counterfactual, not a slogan, and the base claim is
# the one already registered against this benefit id in
# `tools/coverage_frontier_v4.py:189-191`: expanded carrier screening is
# offered in routine preconception care, so much of this pathway would occur
# without a prior genome. The genomic contribution is therefore timing and
# panel breadth -- and neither is sourced here, which is why no attribution
# figure appears anywhere in this module.
_USUAL_CARE = "ACOG-style expanded carrier screening offered in routine " \
              "preconception or early-prenatal care"

_COMPARATORS: dict[ReproductiveDecisionState, str] = {
    ReproductiveDecisionState.NOT_APPLICABLE:
        "no comparator: with no carrier finding there is no pathway to "
        "compare against usual care",
    ReproductiveDecisionState.FUTURE_CONDITIONAL:
        _USUAL_CARE + ", at whatever future visit first raises the subject. "
        "The genomic contribution is that the question is already answered "
        "when that visit happens; how much earlier is not sourced here",
    ReproductiveDecisionState.NO_LIVE_DECISION:
        _USUAL_CARE + " would not be offered to someone not planning a "
        "pregnancy either, so the two arms currently do the same thing",
    ReproductiveDecisionState.PARTNER_TESTING_INDICATED:
        _USUAL_CARE + " would offer the SAME partner screening at the "
        "preconception visit. The genomic increment is timing and panel "
        "breadth, and this module prices neither",
    ReproductiveDecisionState.PARTNER_TESTING_IN_PROGRESS:
        "usual care has already ordered the same test; the arms have "
        "converged and only the result is outstanding",
    ReproductiveDecisionState.PARTNER_TESTING_DECLINED:
        "usual care would also have had the offer declined. What remains in "
        "both arms is counseling on options that do not require the "
        "partner's genotype",
    ReproductiveDecisionState.PARTNER_STATUS_NOT_DETERMINATIVE:
        _USUAL_CARE + ", which for an X-linked pathway routes to prenatal "
        "diagnosis and reproductive options rather than to partner testing",
    ReproductiveDecisionState.RESIDUAL_RISK_AFTER_NEGATIVE_PANEL:
        "usual care already holds the same negative partner result, so the "
        "arms are identical on testing. What differs is whether the residual "
        "risk is stated at all",
    ReproductiveDecisionState.AT_RISK_COUPLE:
        "usual care would have identified the same at-risk couple through "
        "routine carrier screening; the genomic increment is how early",
}


# ── the two refusals that never vary ─────────────────────────────────────
def _qaly_refusal() -> Quantity:
    return refused(
        "averted-affected-birth QALYs are not emitted from this module. The "
        "only QALY figure registered for this pathway is "
        "CFTR_RECORD.health['qaly_loss'], which is EvidenceTier.ASSUMPTION "
        "and describes itself as the weakest component in the record; and "
        "the construct itself -- health lost by a person who is never born "
        "-- is contested. econ/reproductive_canonical.py exists because "
        "three tables priced this outcome at $300,000, $300,000 and "
        "$7,718,929")


def _life_year_refusal() -> Quantity:
    return unsupported(
        "no life-year figure is established for this pathway: "
        "CFTR_RECORD.health['life_year_loss'] is EvidenceTier.MISSING, a "
        "declared KNOWN GAP that would also partly overlap the QALY term")


def _value_refusal(spec: ReproductivePathwaySpec) -> Quantity:
    if spec.record is None:
        return unsupported(
            f"no canonical reproductive record is registered for "
            f"{spec.gene}, so no component of an averted-birth value exists "
            f"to assemble; a generic substitute is exactly what "
            f"econ/reproductive_canonical.py was written to stop")
    return refused(
        "the components exist in econ/reproductive_canonical.py and this "
        "module declines to collapse them into one figure. Its own scenario "
        "range spans a 37x structural spread with reference_case=None, and "
        "asserting a point estimate here would restore the precision that "
        "range denies")


# ── decision costs, per state, tiers intact ──────────────────────────────
def _decision_costs(spec: ReproductivePathwaySpec
                    ) -> tuple[DecisionCostComponent, ...]:
    """The registered costs of OFFERING partner screening.

    Read straight off `ReproductiveRecord.decision_costs` so the tiers, the
    currency years, the jurisdictions and the known gaps all come across. The
    IVF/PGT gap used to be one of them, the one gap that ran OPPOSITE to the
    others. It is closed (2026-11-24): the cost of acting is a sourced upper
    bound charged per averting episode in `ReproductiveRecord.acting_costs`,
    which is not a cost of offering the screen and so is not listed here.
    """
    rec = spec.record
    if rec is None:
        return ()
    out: list[DecisionCostComponent] = []
    for c in rec.decision_costs:
        pv = c.present_value(rec.discount_rate_costs)
        amount = (modeled(pv, provenance=f"{c.tier.value}; "
                                          f"{', '.join(c.source_ids) or 'no source id'}")
                  if pv is not None else
                  unsupported(f"{c.label} is a declared KNOWN GAP in "
                              f"econ/reproductive_canonical.py: {c.notes}"))
        out.append(DecisionCostComponent(
            label=c.label, amount=amount, tier=c.tier.value,
            price_basis=c.price_basis.value, currency_year=c.currency_year,
            jurisdiction=c.jurisdiction, source_ids=tuple(c.source_ids),
            note=c.notes))
    return tuple(out)


# ── residual risk, per partner status ────────────────────────────────────
def _prior(spec: ReproductivePathwaySpec) -> Quantity:
    """P(partner carrier) before any partner information.

    Read from the canonical record, which sources it to the ancestry-specific
    table in `risk.family_planning` and warns in the same breath that it is
    NOT a population average. No number is restated here.
    """
    rec = spec.record
    if rec is None or rec.probability.partner_carrier is None:
        return unsupported(
            f"no registered partner carrier frequency for {spec.gene}; "
            f"frequency varies more than tenfold across populations, so a "
            f"population average would be wrong for almost everyone")
    return modeled(rec.probability.partner_carrier,
                    provenance=rec.probability.partner_carrier_basis)


def _residual_risk(spec: ReproductivePathwaySpec, rc: ReproductiveContext,
                   state: ReproductiveDecisionState) -> ResidualRisk:
    prior = _prior(spec)
    no_rate = unsupported(
        "no panel detection rate is registered in this repository for any "
        "carrier panel, so the residual cannot be computed; a detection rate "
        "invented here would be indistinguishable from evidence downstream")

    if state is ReproductiveDecisionState.AT_RISK_COUPLE:
        return ResidualRisk(
            RiskDirection.CONFIRMED_AT_RISK, prior,
            refused("the partner's carrier status is resolved POSITIVE, so a "
                    "population carrier probability no longer applies; what "
                    "follows is the Mendelian 0.25 already registered in "
                    "ReproductiveRecord.probability.inheritance"),
            refused("superseded: the partner is a known carrier"),
            panel=rc.partner_panel, panel_detection_rate=no_rate,
            statement="both partners carry; this is the at-risk-couple state "
                      "and the decision is reproductive options, not testing")

    if state is ReproductiveDecisionState.RESIDUAL_RISK_AFTER_NEGATIVE_PANEL:
        if not rc.partner_panel.strip():
            # THE UNNAMED-PANEL FINDING. Not merely a weaker claim -- no
            # claim. Without the panel's identity there is no variant list,
            # no coverage and no detection rate, so not even the DIRECTION
            # is supportable: "negative" on an unknown panel could mean a
            # two-variant assay.
            return ResidualRisk(
                RiskDirection.NOT_ASSESSABLE, prior,
                refused("the partner screened negative on an UNNAMED panel. "
                        "A negative is only as good as its panel and no panel "
                        "was recorded, so neither the magnitude nor the "
                        "direction of any risk reduction can be supported"),
                refused("no bound either: an unnamed assay could have tested "
                        "two variants or two thousand"),
                panel="", panel_detection_rate=no_rate,
                statement="partner_panel is empty, which is itself the "
                          "finding: obtain the report before any residual "
                          "risk is quoted")
        return ResidualRisk(
            RiskDirection.REDUCED_NOT_ELIMINATED, prior,
            refused(f"residual = prior x (1 - detection rate) and no "
                    f"detection rate is registered for {rc.partner_panel!r}; "
                    f"the reduction is real and its size is not established"),
            # The one thing that IS establishable, and it is arithmetic: a
            # negative result cannot raise a carrier probability. So the
            # prior is a hard upper bound, and strict for any panel whose
            # detection rate is above zero -- which every real panel's is.
            (modeled(prior.value,
                      provenance="a negative result cannot raise a carrier "
                                 "probability, so the prior bounds the "
                                 "posterior above; strict for any panel with "
                                 "a non-zero detection rate")
             if prior.established else
             unsupported("no prior to bound the posterior with")),
            panel=rc.partner_panel, panel_detection_rate=no_rate,
            statement=f"reduced by screening on {rc.partner_panel}, and NOT "
                      f"eliminated: a panel tests variants, not a gene")

    # NOT_ASSESSED is reserved for the two cases where partner information
    # could never bear on this pathway at all, which is a different claim
    # from UNCHANGED below -- there the prior genuinely stands and is
    # waiting to be moved.
    if not spec.inheritance.partner_status_determines_risk:
        return ResidualRisk(
            RiskDirection.NOT_ASSESSED, prior,
            not_applicable("partner carrier status does not determine risk "
                           "on an X-linked pathway"),
            not_applicable("nothing to bound: the partner's genotype is not "
                           "the quantity at issue"),
            panel=rc.partner_panel, panel_detection_rate=no_rate,
            statement="an X-linked carrier's sons are at risk whatever the "
                      "partner carries, so partner status is not the lever")
    if state is ReproductiveDecisionState.NOT_APPLICABLE:
        return ResidualRisk(
            RiskDirection.NOT_ASSESSED, prior,
            not_applicable("no carrier finding, so there is no couple risk "
                           "to assess"),
            not_applicable("no carrier finding"),
            panel=rc.partner_panel, panel_detection_rate=no_rate,
            statement="no carrier finding on this pathway")

    return ResidualRisk(
        RiskDirection.UNCHANGED, prior,
        refused("no partner result is available, so the prior still stands; "
                "reporting it as a posterior would imply testing happened"),
        unsupported("nothing has bounded the prior"),
        panel=rc.partner_panel, panel_detection_rate=no_rate,
        statement="the prior stands unchanged. A declined test and a pending "
                  "test lower no risk, and neither does an untested partner")


# ── the state machine ────────────────────────────────────────────────────
def _classify(spec: ReproductivePathwaySpec, rc: ReproductiveContext
              ) -> tuple[ReproductiveDecisionState, str]:
    """Place a carrier on the pathway. Precedence, and why it is this way.

    A RESOLVED partner result outranks the planning field, because it is a
    fact about the couple's risk whatever their current intentions, and
    discarding a lab result because an intake form was blank would be the
    worse error. Everything else is governed by planning, because an
    unresolved partner status is a fact about a workflow rather than about
    risk, and a workflow has no bearing on a decision that is not live.
    """
    if not spec.inheritance.partner_status_determines_risk:
        if rc.planning is ReproductivePlanning.NOT_RECORDED:
            return (ReproductiveDecisionState.FUTURE_CONDITIONAL,
                    "carrier finding on an X-linked pathway and no "
                    "reproductive plans recorded")
        if not rc.planning.decision_is_live:
            return (ReproductiveDecisionState.NO_LIVE_DECISION,
                    f"planning recorded as {rc.planning.value}")
        return (ReproductiveDecisionState.PARTNER_STATUS_NOT_DETERMINATIVE,
                "a reproductive decision is live, but partner carrier status "
                "does not determine risk on an X-linked pathway")

    if rc.partner_testing is PartnerTestingStatus.POSITIVE:
        return (ReproductiveDecisionState.AT_RISK_COUPLE,
                "partner carrier status is resolved POSITIVE")
    if rc.partner_testing is PartnerTestingStatus.NEGATIVE_ON_PANEL:
        return (ReproductiveDecisionState.RESIDUAL_RISK_AFTER_NEGATIVE_PANEL,
                "partner screened negative on a panel, which reduces residual "
                "risk and does not eliminate it")

    if rc.planning is ReproductivePlanning.NOT_RECORDED:
        return (ReproductiveDecisionState.FUTURE_CONDITIONAL,
                "carrier finding with no reproductive plans recorded; unknown "
                "is not the same as not planning, so no negative conclusion "
                "is available from this state")
    if not rc.planning.decision_is_live:
        return (ReproductiveDecisionState.NO_LIVE_DECISION,
                f"planning recorded as {rc.planning.value}, which is a "
                f"recorded answer and may support a negative conclusion")

    if rc.partner_testing is PartnerTestingStatus.PENDING:
        return (ReproductiveDecisionState.PARTNER_TESTING_IN_PROGRESS,
                "partner testing is ordered and the result is outstanding")
    if rc.partner_testing is PartnerTestingStatus.DECLINED:
        return (ReproductiveDecisionState.PARTNER_TESTING_DECLINED,
                "partner testing was offered and declined, so the route is "
                "closed by choice while the reproductive decision stays live")
    return (ReproductiveDecisionState.PARTNER_TESTING_INDICATED,
            "a reproductive decision is live and the partner is untested: "
            "partner carrier screening is the current decision")


def _decision(state: ReproductiveDecisionState, rc: ReproductiveContext
              ) -> DecisionOpportunity:
    live = rc.planning.decision_is_live
    if state is ReproductiveDecisionState.NOT_APPLICABLE:
        return DecisionOpportunity.NONE
    if state in (ReproductiveDecisionState.FUTURE_CONDITIONAL,
                 ReproductiveDecisionState.NO_LIVE_DECISION):
        return DecisionOpportunity.REVISIT_IF_PLANS_CHANGE
    if state is ReproductiveDecisionState.PARTNER_TESTING_INDICATED:
        return DecisionOpportunity.OFFER_PARTNER_CARRIER_TESTING
    if state is ReproductiveDecisionState.PARTNER_TESTING_IN_PROGRESS:
        return DecisionOpportunity.AWAIT_PENDING_PARTNER_RESULT
    if state is ReproductiveDecisionState.PARTNER_TESTING_DECLINED:
        return DecisionOpportunity.REVISIT_DECLINED_PARTNER_TESTING
    if state is ReproductiveDecisionState.RESIDUAL_RISK_AFTER_NEGATIVE_PANEL:
        if not live:
            return DecisionOpportunity.REVISIT_IF_PLANS_CHANGE
        return (DecisionOpportunity.WEIGH_RESIDUAL_RISK_AFTER_NEGATIVE_PANEL
                if rc.partner_panel.strip()
                else DecisionOpportunity.IDENTIFY_PARTNER_PANEL)
    # AT_RISK_COUPLE and PARTNER_STATUS_NOT_DETERMINATIVE
    return (DecisionOpportunity.REPRODUCTIVE_OPTIONS_COUNSELLING if live
            else DecisionOpportunity.REVISIT_IF_PLANS_CHANGE)


def _standing(state: ReproductiveDecisionState,
              rc: ReproductiveContext) -> ValueStanding:
    """The ordinal, and the one comparison the mandate turns on.

    A negative on a NAMED panel ranks BELOW an untested partner. That is the
    whole point: the couple learned something, the pathway became worth less,
    and the engine has to be able to say so. A negative on an UNNAMED panel
    does not earn the reduction -- it stays at CURRENT_DECISION, because what
    is live is finding out what the panel was.
    """
    if state is ReproductiveDecisionState.NOT_APPLICABLE:
        return ValueStanding.NONE
    if state is ReproductiveDecisionState.NO_LIVE_DECISION:
        return ValueStanding.DORMANT
    if state is ReproductiveDecisionState.FUTURE_CONDITIONAL:
        return ValueStanding.LATENT_FUTURE
    if state is ReproductiveDecisionState.AT_RISK_COUPLE:
        return ValueStanding.CONFIRMED_AT_RISK
    if state is ReproductiveDecisionState.RESIDUAL_RISK_AFTER_NEGATIVE_PANEL:
        return (ValueStanding.REDUCED_AFTER_PARTNER_NEGATIVE
                if rc.partner_panel.strip() else ValueStanding.CURRENT_DECISION)
    return ValueStanding.CURRENT_DECISION


def _realization(state: ReproductiveDecisionState,
                 rc: ReproductiveContext) -> ValueRealizationState:
    if state is ReproductiveDecisionState.NOT_APPLICABLE:
        return ValueRealizationState.UNMODELED
    if state in (ReproductiveDecisionState.FUTURE_CONDITIONAL,
                 ReproductiveDecisionState.NO_LIVE_DECISION):
        return ValueRealizationState.CONDITIONAL_ON_FAMILY_PLANNING
    # A live planning status IS the trigger this realization state waits on,
    # so the pathway is currently actionable. It still books nothing, because
    # `bookable` also requires an established present value and there is
    # none -- two independent reasons, so neither can fail open.
    return (ValueRealizationState.CURRENTLY_ACTIONABLE
            if rc.planning.decision_is_live
            else ValueRealizationState.CONDITIONAL_ON_FAMILY_PLANNING)


def _context_findings(state: ReproductiveDecisionState,
                      rc: ReproductiveContext) -> tuple[str, ...]:
    out: list[str] = []
    if rc.planning is ReproductivePlanning.NOT_RECORDED:
        out.append("reproductive planning status is not recorded; this is an "
                   "unasked question, not a recorded no")
    if (state is ReproductiveDecisionState.RESIDUAL_RISK_AFTER_NEGATIVE_PANEL
            and not rc.partner_panel.strip()):
        out.append("the partner panel is not named, so the negative result "
                   "cannot support any residual-risk figure; obtaining the "
                   "panel name is the current decision")
    if (rc.partner_testing is not PartnerTestingStatus.NOT_RECORDED
            and not rc.source.strip()):
        out.append("a partner testing status is recorded with no source")
    return tuple(out)


def resolve_reproductive_state(spec: ReproductivePathwaySpec,
                               ctx: ClinicalStateContext, *,
                               carrier_finding_present: bool = True
                               ) -> ReproductiveResolution:
    """Place one carrier finding on one pathway, using the actual record.

    Reads `ClinicalStateContext.reproductive` -- the canonical modality --
    rather than a caller-supplied side channel, so a demonstration and a
    production run walk the same code path and the demonstration cannot drift
    into claiming behavior production does not have.
    """
    rc = ctx.reproductive if ctx is not None else EMPTY_REPRODUCTIVE

    if not carrier_finding_present:
        state, reason = (ReproductiveDecisionState.NOT_APPLICABLE,
                         "no carrier finding on this pathway, so the "
                         "reproductive ladder does not apply")
    else:
        state, reason = _classify(spec, rc)

    decision = _decision(state, rc)
    rr = _residual_risk(spec, rc, state)
    is_na = state is ReproductiveDecisionState.NOT_APPLICABLE
    value = ReproductiveValueStatement(
        benefit_id=spec.benefit_id,
        standing=_standing(state, rc),
        realization=_realization(state, rc),
        expected_present_value=(
            not_applicable("no carrier finding, so there is no reproductive "
                           "pathway to value") if is_na
            else _value_refusal(spec)),
        qalys=(not_applicable("no pathway") if is_na else _qaly_refusal()),
        life_years=(not_applicable("no pathway") if is_na
                    else _life_year_refusal()),
        decision_cost_components=(
            _decision_costs(spec)
            if decision is DecisionOpportunity.OFFER_PARTNER_CARRIER_TESTING
            else ()),
        note=("decision costs are listed only where offering the test is the "
              "current decision; they are costs of acting, never the value "
              "of the pathway"),
    )
    return ReproductiveResolution(
        state=state, spec=spec, context=rc, decision=decision,
        usual_care_comparator=_COMPARATORS[state], value=value,
        residual_risk=rr, clinical_context=ctx,
        carrier_finding_present=carrier_finding_present, reason=reason,
        findings=_context_findings(state, rc))


# ══════════════════════════════════════════════════════════════════════════
# The three transitions, from ONE finding
# ══════════════════════════════════════════════════════════════════════════

_DEMO_PANEL = "CFTR expanded panel (ACMG-23 minimum)"
"""A NAMED panel, which is the only reason the third state can claim a
reduction at all. Synthetic fixture: it names the screen registered in
`risk/family_planning.py` for CFTR and asserts nothing about its coverage."""


def transition_demo(spec: ReproductivePathwaySpec = CFTR_REPRODUCTIVE_SPEC
                    ) -> tuple[ReproductiveResolution, ...]:
    """Same carrier finding, three reproductive contexts, three answers.

    The person, the genome and the pathway are held fixed and ONLY the
    reproductive modality moves -- `modality_changed` is computed from
    `ClinicalStateContext.modality_diff`, so that claim is derived rather
    than asserted. Contexts are synthetic and flagged `is_scenario`.
    """
    base = ClinicalStateContext(
        sample_id="SYN-REPRO", age_years=31.0, sex="F", is_scenario=True,
        temporal=TemporalContext(analysis_date="2026-09-11"),
        context_source="synthetic fixture for the reproductive transitions")

    contexts = [
        base,
        base.with_modality(reproductive=ReproductiveContext(
            planning=ReproductivePlanning.ACTIVELY_PLANNING,
            partner_testing=PartnerTestingStatus.NOT_TESTED,
            source="synthetic fixture")),
        base.with_modality(reproductive=ReproductiveContext(
            planning=ReproductivePlanning.ACTIVELY_PLANNING,
            partner_testing=PartnerTestingStatus.NEGATIVE_ON_PANEL,
            partner_panel=_DEMO_PANEL, source="synthetic fixture")),
    ]

    out: list[ReproductiveResolution] = []
    for i, c in enumerate(contexts):
        r = resolve_reproductive_state(spec, c)
        if i:
            r = replace(r, modality_changed=contexts[i - 1].modality_diff(c))
        out.append(r)
    return tuple(out)


def transition_table(spec: ReproductivePathwaySpec = CFTR_REPRODUCTIVE_SPEC
                     ) -> list[dict]:
    """The three states as rows, one column per thing that must differ."""
    return [{
        "finding": r.finding_label,
        "context": (f"planning={r.context.planning.value}, "
                    f"partner={r.context.partner_testing.value}"
                    + (f", panel={r.context.partner_panel!r}"
                       if r.context.partner_testing.is_resolved else "")),
        "state": r.state.value,
        "decision": r.decision.value,
        "decision_is_current": r.decision.is_current,
        "comparator": r.usual_care_comparator,
        "value_standing": r.value.standing.value,
        "value_rank": r.value.standing.rank,
        "value_status": r.value.expected_present_value.status,
        "risk_direction": r.residual_risk.direction.value,
        "benefit_id": r.benefit_id,
        "additive_to_reference_case": r.value.additive_to_reference_case,
    } for r in transition_demo(spec)]
