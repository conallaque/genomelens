# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""One clinical outcome receives one economic credit.

THE FAILURE MODE THIS PREVENTS IS SPECIFIC AND SEDUCTIVE: every finding
added to a report makes the total value go up, and each addition looks
individually justified. A coronary polygenic score, three familial
hypercholesterolemia genes, an ischemic-stroke polygenic score and a
Mendelian-randomization result for LDL-C are six different FINDINGS.
They are not six economic opportunities. Substantially they are one
intervention -- lower this person's LDL cholesterol -- preventing one
class of outcome -- an atherosclerotic event -- in one person who has
only one cardiovascular system.

Booking each independently sums to over a million dollars of prevented
disease for someone who can have that heart attack once.

THE DISCRIMINATOR IS THE PAIR (intervention, outcome), NOT THE GENE.
Two findings may share a gene and be economically distinct, and two
findings in unrelated genes may collide completely. What decides it is
whether acting on the second finding changes anything a person would
not already be doing because of the first. If the answer is no, the
second finding is informative and worth reporting, and its incremental
economic value is zero.

THIS DOES NOT MAKE THE EXTRA FINDINGS WORTHLESS. A polygenic score that
confirms what a monogenic variant already indicated raises confidence
and may change intensity or timing. That is a real contribution and it
is reported. What it is not is a second prevented heart attack.

WHY A LEDGER RATHER THAN A RULE. The overlaps are not guessable from
gene names -- the ischemic-stroke polygenic pathway collides with the
coronary one through statin intensification AND with the hypertension
one through blood-pressure control, so it belongs to two clusters at
once. A ledger keyed on (intervention, outcome) finds that; a
per-gene deduplication does not.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.double_counting` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.double_counting"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "double_counting", _sys.modules[__name__])

from collections import defaultdict
from dataclasses import dataclass, field
from enum import Enum

from econ.qualification.perspective import Perspective


class Outcome(str, Enum):
    """Outcome classes that can each be prevented once."""

    ATHEROSCLEROTIC_EVENT = "atherosclerotic_cardiovascular_event"
    HYPERTENSIVE_END_ORGAN = "hypertensive_end_organ_damage"
    BREAST_CANCER = "breast_cancer"
    COLORECTAL_CANCER = "colorectal_cancer"
    ADVERSE_DRUG_REACTION = "adverse_drug_reaction"


class Intervention(str, Enum):
    LIPID_LOWERING = "lipid_lowering_therapy"
    BLOOD_PRESSURE_CONTROL = "blood_pressure_control"
    ANTIPLATELET = "antiplatelet_therapy"
    ENHANCED_SCREENING = "enhanced_screening"
    RISK_REDUCING_SURGERY = "risk_reducing_surgery"
    DRUG_SELECTION_OR_DOSE = "drug_selection_or_dose"


@dataclass(frozen=True)
class EconomicCredit:
    """One finding's claim on one (intervention, outcome) pair."""

    finding_id: str
    source_table: str
    intervention: Intervention
    outcome: Outcome
    claimed_value: float
    claimed_qaly: float
    evidence_rank: int
    """Higher wins a collision. Monogenic beats polygenic beats
    Mendelian randomization, because a pathogenic variant changes
    management on its own and a score usually modifies intensity."""

    @property
    def collision_key(self) -> tuple[str, str]:
        return (self.intervention.value, self.outcome.value)


#: The live claims in this engine, read off its own registries.
LEDGER: tuple[EconomicCredit, ...] = (
    EconomicCredit("prs:coronary_artery_disease", "PRS_ECONOMICS",
                   Intervention.LIPID_LOWERING,
                   Outcome.ATHEROSCLEROTIC_EVENT, 250_000.0, 1.50, 2),
    EconomicCredit("monogenic:LDLR", "GENE_ANCHORS",
                   Intervention.LIPID_LOWERING,
                   Outcome.ATHEROSCLEROTIC_EVENT, 200_000.0, 0.0, 3),
    EconomicCredit("monogenic:APOB", "GENE_ANCHORS",
                   Intervention.LIPID_LOWERING,
                   Outcome.ATHEROSCLEROTIC_EVENT, 180_000.0, 0.0, 3),
    EconomicCredit("monogenic:PCSK9", "GENE_ANCHORS",
                   Intervention.LIPID_LOWERING,
                   Outcome.ATHEROSCLEROTIC_EVENT, 200_000.0, 0.0, 3),
    EconomicCredit("prs:ischemic_stroke", "EXPANDED_PGS_ECONOMICS",
                   Intervention.LIPID_LOWERING,
                   Outcome.ATHEROSCLEROTIC_EVENT, 180_000.0, 2.00, 2),
    EconomicCredit("prs:hypertension", "EXPANDED_PGS_ECONOMICS",
                   Intervention.BLOOD_PRESSURE_CONTROL,
                   Outcome.HYPERTENSIVE_END_ORGAN, 60_000.0, 0.80, 2),
    EconomicCredit("prs:ischemic_stroke_bp", "EXPANDED_PGS_ECONOMICS",
                   Intervention.BLOOD_PRESSURE_CONTROL,
                   Outcome.HYPERTENSIVE_END_ORGAN, 0.0, 0.0, 2),
    EconomicCredit("prs:breast_cancer", "PRS_ECONOMICS",
                   Intervention.ENHANCED_SCREENING, Outcome.BREAST_CANCER,
                   120_000.0, 1.80, 2),
    EconomicCredit("monogenic:PALB2", "GENE_ANCHORS",
                   Intervention.ENHANCED_SCREENING, Outcome.BREAST_CANCER,
                   0.0, 0.0, 3),
)


def clusters(ledger=LEDGER) -> dict[tuple[str, str], list[EconomicCredit]]:
    out: dict[tuple[str, str], list[EconomicCredit]] = defaultdict(list)
    for c in ledger:
        out[c.collision_key].append(c)
    return dict(out)


def collisions(ledger=LEDGER) -> dict[tuple[str, str], list[EconomicCredit]]:
    """Pairs claimed by more than one finding."""
    return {k: v for k, v in clusters(ledger).items() if len(v) > 1}


def naive_total(ledger=LEDGER) -> float:
    """What the report would show if every finding booked its own value."""
    return sum(c.claimed_value for c in ledger)


def credited(ledger=LEDGER) -> list[EconomicCredit]:
    """One winner per (intervention, outcome), by evidence rank.

    Ties break on claimed value so the result is deterministic; a tie
    means two findings of equal standing claim the same prevention, and
    which one is credited matters less than that only one is.
    """
    out = []
    for _, group in sorted(clusters(ledger).items()):
        out.append(max(group, key=lambda c: (c.evidence_rank,
                                             c.claimed_value)))
    return out


def cluster_value(group: list[EconomicCredit]) -> float | None:
    """The value a cluster may book, or None when it is unresolved.

    A SUBTLETY THAT COST A CORRECTION. The winner sets which management
    pathway applies, but it does not always carry a registered value.
    PALB2 outranks the breast-cancer polygenic score -- correctly, since
    a pathogenic variant drives surveillance on its own -- and has no
    registered value, so taking the winner's number credits zero and
    silently loses the cluster.

    Falling back to the runner-up's value is worse, not better: it would
    attribute polygenic-score economics to a monogenic pathway, which is
    the source-substitution this project refuses everywhere else. So the
    honest answer is UNRESOLVED. The pathway is real, the management is
    real, and the number is missing -- which is a research target, not a
    zero.
    """
    winner = max(group, key=lambda c: (c.evidence_rank, c.claimed_value))
    return winner.claimed_value if winner.claimed_value > 0 else None


def unresolved_clusters(ledger=LEDGER) -> list[tuple[str, str]]:
    """Clusters whose best-evidenced claim carries no registered value."""
    return sorted(k for k, g in clusters(ledger).items()
                  if cluster_value(g) is None)


def deduplicated_total(ledger=LEDGER) -> float:
    """Only clusters that resolve to a value. Unresolved ones are not
    zero -- they are excluded and counted separately."""
    return sum(v for v in (cluster_value(g)
                           for g in clusters(ledger).values())
               if v is not None)


def suppressed(ledger=LEDGER) -> list[EconomicCredit]:
    """Findings that remain REPORTABLE but contribute no extra value."""
    winners = {c.finding_id for c in credited(ledger)}
    return [c for c in ledger if c.finding_id not in winners]


def audit(ledger=LEDGER) -> dict:
    naive = naive_total(ledger)
    deduped = deduplicated_total(ledger)
    return {
        "credits_claimed": len(ledger),
        "distinct_intervention_outcome_pairs": len(clusters(ledger)),
        "colliding_pairs": len(collisions(ledger)),
        "findings_suppressed_from_value": len(suppressed(ledger)),
        "naive_total": naive,
        "deduplicated_total": deduped,
        "double_counted_avoided": round(naive - deduped, 2),
        "largest_cluster": max(
            (len(v) for v in clusters(ledger).values()), default=0),
        "clusters_unresolved": len(unresolved_clusters(ledger)),
        "unresolved": ["->".join(k) for k in unresolved_clusters(ledger)],
    }


# ══════════════════════════════════════════════════════════════════════════
# THE CANONICAL CREDIT-ATTRIBUTION AUTHORITY
#
# Everything above this line is the historical ledger: nine literal credits
# clustering on (intervention, outcome), reached by one developer tool. It
# is retained because its SEMANTICS were right -- the discriminator is the
# pair, not the gene -- and because deleting it would delete the reasoning
# in `cluster_value`.
#
# Its DATA is a different matter. Those nine values are round figures
# (250,000; 200,000; 180,000; 120,000; 60,000) keyed to internal registry
# names rather than citations. `audit()` returns a naive total of
# $1,190,000 and a deduplicated total of $260,000. Promoting the machinery
# below WITHOUT quarantining that data would make one of those invented
# figures the portfolio headline -- and the $260,000 is the more dangerous
# of the two, because it arrives wearing the word "deduplicated" and so
# looks like it already survived a correctness check. The legacy rows
# therefore enter the new authority
# carrying a role that structurally cannot aggregate, and a comment is not
# what enforces it. See `LEGACY_CREDIT_RECORDS`.
#
# Contract: docs/evidence/D15-AGGREGATION-SPEC.md
# ══════════════════════════════════════════════════════════════════════════


class EconomicConstruct(str, Enum):
    """What KIND of quantity a record holds.

    THE RULE THIS ENUM EXISTS TO ENFORCE: quantities of different
    constructs may not be added. Three different things in this
    codebase have been called `nmb`. A cost offset is not a net
    monetary benefit; a cost-consequence arm has no NMB at all; an
    ex-post value-of-information NMB answers a different question from
    a lifetime NMB. Adding them produces a number with no
    interpretation, and nothing about the arithmetic complains.

    Because the qualifying set generally spans constructs, there is no
    single portfolio total. That is a consequence of this rule, not a
    limitation to be worked around.
    """

    #: Averted resource use only. No health gain monetized.
    COST_OFFSET_ONLY = "COST_OFFSET_ONLY"
    #: Incremental cost of a strategy. A cost, not a benefit.
    INCREMENTAL_COST_ONLY = "INCREMENTAL_COST_ONLY"
    #: WTP x QALY - cost. The conventional NMB.
    NET_MONETARY_BENEFIT_QALY_BASED = "NET_MONETARY_BENEFIT_QALY_BASED"
    #: WTP x life-years - cost. Not interchangeable with the above: it
    #: omits quality weighting, so it is systematically larger.
    NET_MONETARY_BENEFIT_LIFE_YEAR_BASED = \
        "NET_MONETARY_BENEFIT_LIFE_YEAR_BASED"
    #: Cost and consequence reported side by side, deliberately NOT
    #: combined because the consequence has no defensible utility.
    COST_CONSEQUENCE_UNCOMBINED = "COST_CONSEQUENCE_UNCOMBINED"
    #: Ex-post value of information: what the testing decision was
    #: worth given what was found. A different decision problem.
    VALUE_OF_INFORMATION_EX_POST = "VALUE_OF_INFORMATION_EX_POST"
    #: A health quantity reported WITHOUT monetization -- QALYs or
    #: life-years standing alone. Not money, and `is_monetary` says so,
    #: so it can never be added into a currency subtotal by accident.
    HEALTH_QUANTITY_NOT_MONETISED = "HEALTH_QUANTITY_NOT_MONETISED"
    #: Benefit minus spend over a stated horizon, with NO health term
    #: and the opposite sign convention to an incremental cost
    #: (positive means a saving).
    #
    # ADDED RATHER THAN FORCED INTO AN EXISTING MEMBER, because both
    # available members would have authorized a wrong addition.
    # `NET_MONETARY_BENEFIT_QALY_BASED` is wrong -- the producing row's
    # own comment says "There is no dQALY term here at all".
    # `COST_OFFSET_ONLY` is wrong in the other direction -- this is a
    # NET figure with the benefit already inside it, so adding it to a
    # cost offset would book the benefit twice. Mapping it to either
    # would have made a real double-count type-check.
    NET_CASH_FLOW_NO_HEALTH_TERM = "NET_CASH_FLOW_NO_HEALTH_TERM"

    #: What perfect information would be worth BEFORE looking, as
    #: distinct from what the findings in hand turned out to be worth.
    #: These answer different questions and must not land in one sum:
    #: EVPI is bounded by the loss from decision error, not by the
    #: health gain, and for anyone whose management would not change it
    #: is zero while the ex-post net benefit is not. Adding them books
    #: the same averted event twice for every non-flipping decision.
    VALUE_OF_INFORMATION_EX_ANTE = "VALUE_OF_INFORMATION_EX_ANTE"

    #: Population-level, undiscounted, short-horizon plan cash. NOT
    #: `NET_CASH_FLOW_NO_HEALTH_TERM`, which is per-person lifetime net
    #: cash with a benefit inside it. Budget impact answers
    #: affordability; cost-effectiveness answers efficiency. Merging
    #: them would make a five-year plan-level figure additive with a
    #: per-person lifetime one.
    BUDGET_IMPACT_NET_CASH = "BUDGET_IMPACT_NET_CASH"

    def additive_with(self, other: "EconomicConstruct") -> bool:
        """Two quantities may be added only within one construct."""
        return self is other

    @property
    def is_monetary(self) -> bool:
        """Whether a subtotal in this construct is denominated in money.

        COST_CONSEQUENCE_UNCOMBINED is monetary on its cost side only;
        its consequence side is by construction not monetized, which is
        why it cannot be presented as a benefit figure.
        """
        return self not in (
            EconomicConstruct.COST_CONSEQUENCE_UNCOMBINED,
            EconomicConstruct.HEALTH_QUANTITY_NOT_MONETISED)


class AggregationRole(str, Enum):
    """What a record is PERMITTED to do. Authored, never inferred.

    WHY THIS IS AUTHORED. The historical ledger picks a cluster winner
    by `evidence_rank`. If the new layer also picked winners by rank,
    there would be two role-pickers -- which is this very defect
    reappearing inside its own fix. So rank may inform which record an
    author designates PRIMARY, and rank is never read at aggregation
    time.

    The live counter-example is PALB2. It outranks the breast-cancer
    polygenic score, correctly, because a pathogenic variant drives
    surveillance on its own. It also carries no registered value. A
    rank-based aggregator credits zero and silently loses the cluster;
    the authored answer is UNRESOLVED.
    """

    #: The one estimate this pathway contributes for this identity.
    PRIMARY = "PRIMARY"
    #: A named part of a PRIMARY, published for transparency. Never in
    #: the same subtotal as its parent.
    COMPONENT = "COMPONENT"
    #: A second model of the SAME identity, retained for comparison.
    #: Not a duplicate-credit violation -- refusing to represent this
    #: would reject a legitimate sensitivity comparison as double
    #: counting.
    BENCHMARK_ALTERNATE = "BENCHMARK_ALTERNATE"
    #: A number reported by a cited source, not produced by this
    #: engine. The highest-risk leakage path in the portfolio, because
    #: the number is real and the citation is real -- only the
    #: attribution would be wrong.
    EXTERNAL_REFERENCE = "EXTERNAL_REFERENCE"
    #: A refusal, or a record excluded for a stated reason.
    NON_AGGREGATABLE = "NON_AGGREGATABLE"
    #: Retained for output stability, structurally quarantined from any
    #: headline. Where unsourced historical figures live.
    LEGACY_COMPATIBILITY = "LEGACY_COMPATIBILITY"

    @property
    def enters_subtotal(self) -> bool:
        """Only two roles can ever contribute, and COMPONENT is
        conditional on the subtotal's declared decomposition mode."""
        return self in (AggregationRole.PRIMARY, AggregationRole.COMPONENT)

    @property
    def is_displayable(self) -> bool:
        """Displayable but not addable is the common case, not an edge."""
        return self is not AggregationRole.NON_AGGREGATABLE


class DecompositionMode(str, Enum):
    """Which side of a parent/component pair a subtotal credits.

    Declared by the CALLER, not inferred from what happens to be in the
    list. Inferring it would make the answer depend on whether a
    component was registered yet.
    """

    #: Parents aggregate; components display. The default reading.
    PARENTS_AGGREGATE = "PARENTS_AGGREGATE"
    #: Components aggregate; the parent is the displayed sum.
    COMPONENTS_AGGREGATE = "COMPONENTS_AGGREGATE"


class ExclusionReason(str, Enum):
    """Why a record did not enter a subtotal. Closed set, no generic
    option -- a count of exclusions with no reasons is not an audit."""

    NOT_HEADLINE_ELIGIBLE = "NOT_HEADLINE_ELIGIBLE"
    ROLE_IS_BENCHMARK_ALTERNATE = "ROLE_IS_BENCHMARK_ALTERNATE"
    ROLE_IS_EXTERNAL_REFERENCE = "ROLE_IS_EXTERNAL_REFERENCE"
    ROLE_IS_LEGACY_COMPATIBILITY = "ROLE_IS_LEGACY_COMPATIBILITY"
    ROLE_IS_NON_AGGREGATABLE = "ROLE_IS_NON_AGGREGATABLE"
    COMPONENT_WHILE_PARENTS_AGGREGATE = "COMPONENT_WHILE_PARENTS_AGGREGATE"
    PARENT_WHILE_COMPONENTS_AGGREGATE = "PARENT_WHILE_COMPONENTS_AGGREGATE"
    VALUE_NOT_REGISTERED = "VALUE_NOT_REGISTERED"
    #: The result carries no canonical identity at all.
    MISSING_ECONOMIC_IDENTITY = "MISSING_ECONOMIC_IDENTITY"
    #: It carries one, built from a label or a gene symbol.
    PROVISIONAL_IDENTITY_SOURCE = "PROVISIONAL_IDENTITY_SOURCE"



class IdentitySource(str, Enum):
    """WHERE a result's canonical identity came from.

    Identity provenance, not a second identity. The distinction that
    matters is the middle of this list: deriving an identity from a
    TYPED clinical object reads a field whose meaning is declared;
    deriving it from a LABEL parses prose whose meaning is incidental.
    The two look identical at the call site and differ entirely in
    whether they survive someone editing a string for readability.

    Contract: §7.5 of docs/evidence/D15-AGGREGATION-SPEC.md
    """

    #: Looked up in a registry whose job is to hold this mapping.
    AUTHORITATIVE_REGISTRY = "AUTHORITATIVE_REGISTRY"
    #: Declared by the disease/decision model's own specification.
    AUTHORITATIVE_MODEL_SPEC = "AUTHORITATIVE_MODEL_SPEC"
    #: A constant in the model that produces this one result.
    DIRECT_MODEL_CONSTANT = "DIRECT_MODEL_CONSTANT"
    #: Read off a typed clinical object's declared field.
    DERIVED_FROM_TYPED_CLINICAL_OBJECT = \
        "DERIVED_FROM_TYPED_CLINICAL_OBJECT"
    #: Built from a gene symbol, a display string, or a condition
    #: label. NOT admissible: over-splits, under-splits, and drifts
    #: silently when the label is edited.
    PROVISIONAL_LABEL_BASED = "PROVISIONAL_LABEL_BASED"
    #: No identity at all.
    MISSING = "MISSING"
    #: An identity was supplied and its provenance was NOT stated.
    #
    # FOUND BY A HOSTILE REVIEW, AND IT WAS A FAIL-OPEN I WROTE. The
    # absence of an identity failed closed correctly; the absence of a
    # SOURCE for a present identity was silently upgraded to
    # AUTHORITATIVE_MODEL_SPEC, so a label-derived identity whose
    # author forgot the source argument was credited. An omitted
    # dimension must never read as a satisfied one -- which is the rule
    # `EconomicResultGateway.build` already enforces for qualification
    # dimensions, applied here to provenance.
    UNSTATED = "UNSTATED"

    @property
    def admissible_for_aggregation(self) -> bool:
        return self in (IdentitySource.AUTHORITATIVE_REGISTRY,
                        IdentitySource.AUTHORITATIVE_MODEL_SPEC,
                        IdentitySource.DIRECT_MODEL_CONSTANT,
                        IdentitySource.DERIVED_FROM_TYPED_CLINICAL_OBJECT)


class MissingEconomicIdentity(ValueError):
    """A record cannot be checked for duplicate credit.

    Refused rather than skipped: a record that cannot be deduplicated
    cannot be SHOWN not to double count, and an unverifiable
    contribution in a total is indistinguishable from a verified one.
    """



# ══════════════════════════════════════════════════════════════════════════
# REFUSAL SENTINELS
#
# A pathway whose causal chain was rejected has no intervention and no
# outcome to name. §7.6 forbids inventing a pair to satisfy the schema,
# because naming one asserts the very causal claim the evidence review
# refused. These reserved values say "explicitly not applicable", which
# is a different fact from "" (missing) with a different fix.
#
# TWO CORRECTIONS FROM A HOSTILE ONTOLOGY REVIEW, both real:
#
# 1. THE SENTINEL IS SCOPED TO ITS PATHWAY. A single shared sentinel gave
#    two genuinely different quantities -- a life-year refusal and a QALY
#    refusal from the pooled analysis -- one identical dedup key. Nothing
#    broke, because refusals never contribute and uniqueness is checked
#    only over contributing records. But that is safety by ordering, not
#    by construction, and the natural "fix" for the resulting false
#    positive would be loosening the uniqueness rule itself.
#
#    The pathway id is appended HERE rather than added to `cluster_key`,
#    and the distinction matters: adding it to the credit key would let
#    two different pathways credit the SAME (intervention, outcome) pair
#    -- a monogenic and a polygenic route to one averted event -- which
#    is precisely the duplicate credit the key exists to catch.
#
# 2. THE GROUND OF REFUSAL IS PART OF THE SENTINEL. One sentinel was
#    applied by WHICH CONVERTER built the row rather than by WHY it was
#    refused, so `REFUSED_NO_CAUSAL_CHAIN` sat on rows refused for
#    non-transportability -- whose causal chain exists and is published.
# ══════════════════════════════════════════════════════════════════════════


class RefusalGround(str, Enum):
    """Why no causal pair can be named."""

    #: The chain from finding to outcome was rejected outright.
    NO_CAUSAL_CHAIN = "REFUSED_NO_CAUSAL_CHAIN"
    #: A trial looked for the effect and did not establish it.
    EFFECT_NOT_ESTABLISHED = "REFUSED_EFFECT_NOT_ESTABLISHED"
    #: The effect exists and its published form is not transferable.
    NOT_TRANSPORTABLE = "REFUSED_NOT_TRANSPORTABLE"
    #: No health effect is modeled by construction (e.g. a price
    #: substitution that makes no claim about anyone's health).
    NO_HEALTH_EFFECT_MODELLED = "REFUSED_NO_HEALTH_EFFECT_MODELLED"
    #: No adjudication says this decision may be credited. Distinct
    #: from the grounds above: those are findings, this is an absence.
    #: Naming it separately keeps "nobody has looked" distinguishable
    #: from "someone looked and it failed".
    NO_CREDITABLE_ADJUDICATION = "REFUSED_NO_CREDITABLE_ADJUDICATION"


def refusal_sentinel(ground: RefusalGround, pathway_id: str) -> str:
    """A reserved, pathway-scoped id meaning 'explicitly not applicable'."""
    if not (pathway_id or "").strip():
        raise MissingEconomicIdentity(
            "a refusal sentinel still needs its pathway id: 'explicitly "
            "not applicable' has to say what it is not applicable to")
    return f"{ground.value}::{pathway_id}"


def is_refusal_sentinel(value: str) -> bool:
    head = str(value or "").split("::", 1)[0]
    return head in {g.value for g in RefusalGround}


def refusal_ground_of(value: str) -> "RefusalGround | None":
    head = str(value or "").split("::", 1)[0]
    for g in RefusalGround:
        if g.value == head:
            return g
    return None


@dataclass(frozen=True)
class EconomicIdentity:
    """The six fields that make a record aggregation-eligible.

    A GENE SYMBOL IS NOT AN IDENTITY. Three familial-hypercholesterolemia
    genes carry one intervention and one outcome. Two cytochrome genes
    affecting one tricyclic-antidepressant dose carry one intervention.

    A DISPLAY NAME IS NOT AN IDENTITY. Any key built by string
    formatting or a human-readable label drifts the moment the label is
    edited for readability, and the drift is silent.
    """

    economic_pathway_id: str
    intervention_id: str
    clinical_outcome_id: str
    economic_construct: EconomicConstruct
    aggregation_role: AggregationRole
    #: WHOSE MONEY THIS IS (A17, 2026-11-23; MISSING-CONSTRUCTS R2). The sixth field, and a dimension rather than a construct: two
    #: records identical in everything else but perspective are different quantities (a societal figure CONTAINS the
    #: healthcare-sector one; a person's own costs are a transfer from the payer's side), so they may share a pathway without
    #: being duplicate credit, and may never share a subtotal. NO DEFAULT, on purpose: a default is the unchecked default `Money`
    #: carries on its perspective, and every site that builds an identity has to say which it means, `UNSTATED` included.
    perspective: Perspective = field(kw_only=True)

    def __post_init__(self) -> None:
        if not isinstance(self.perspective, Perspective):
            raise MissingEconomicIdentity(
                f"perspective must be a Perspective member (UNSTATED is one), got {self.perspective!r}: a string that only "
                f"looks like one is how a spelling drifts, so it is refused")
        for name in ("economic_pathway_id", "intervention_id",
                     "clinical_outcome_id"):
            if not (getattr(self, name) or "").strip():
                raise MissingEconomicIdentity(
                    f"{name} is empty, so this record cannot be checked "
                    f"for duplicate credit. Aggregation refuses it rather "
                    f"than admitting an unverifiable contribution.")
        # THE SENTINEL AND THE ROLE ARE COUPLED AT CONSTRUCTION.
        #
        # Authoring them independently is how a refusal acquires a
        # causal pair: the pair is written once, the role changes years
        # later when an adjudication reopens, and the engine then
        # credits a consequence its own evidence review refused --
        # silently, because nothing ever rechecked the pair.
        iv = is_refusal_sentinel(self.intervention_id)
        oc = is_refusal_sentinel(self.clinical_outcome_id)
        if iv != oc:
            raise MissingEconomicIdentity(
                f"half a refusal is not a statement: intervention "
                f"{'is' if iv else 'is not'} a refusal sentinel while "
                f"outcome {'is' if oc else 'is not'}. Either the causal "
                f"pair is nameable or it is not.")
        if iv and self.aggregation_role is not \
                AggregationRole.NON_AGGREGATABLE:
            raise MissingEconomicIdentity(
                f"{self.economic_pathway_id!r} carries a refusal sentinel "
                f"and role {self.aggregation_role.value}. A pathway with no "
                f"nameable intervention or outcome cannot contribute, "
                f"decompose or benchmark anything.")

    @property
    def credit_key(self) -> tuple[str, str]:
        """What duplicate credit is defined on: the pair, not the gene."""
        return (self.intervention_id, self.clinical_outcome_id)

    @property
    def cluster_key(self) -> tuple[str, str, str, str]:
        """Credit key plus construct plus perspective.

        Two records may share a credit key and still be non-competing
        if they are different constructs -- a cost offset and an NMB
        for the same averted event are two views, not two claims.
        They are non-competing, too, when they are different
        perspectives: the same net monetary benefit counted from the
        health-care sector and from society is two quantities, so a
        pair of them is not duplicate credit (and is not additive
        either: `MixedPerspectiveSubtotal`).
        """
        return (self.intervention_id, self.clinical_outcome_id,
                self.economic_construct.value, self.perspective.value)


@dataclass(frozen=True)
class CreditRecord:
    """One record's claim, with everything aggregation needs to judge it.

    `value` is `None` when no value is registered. That is UNRESOLVED,
    not zero. Zero asserts a measured consequence worth nothing;
    `None` asserts nothing at all, and the difference has to survive
    all the way to the renderer.
    """

    identity: EconomicIdentity
    value: float | None
    headline_eligible: bool
    source_note: str = ""
    #: THE QUANTITY NAME AND ITS UNIT, carried because the authority
    #: cannot check what it cannot see. The adapter used to drop both,
    #: so `fsum` added values with no unit guard and no access to the
    #: sign convention -- which is keyed on the quantity name. Two
    #: quantities inside one construct can differ in unit (life-years
    #: and QALYs both sit in HEALTH_QUANTITY_NOT_MONETISED) and in sign
    #: convention (positive-is-a-saving vs positive-is-costlier).
    quantity: str = ""
    unit: str = ""
    #: WHICH PARENT THIS COMPONENT BELONGS TO. Dropped by the adapter
    #: before, which made components-do-not-sum-to-parent not merely
    #: undetected but UNDETECTABLE: nothing knew which parent to
    #: reconcile against.
    parent_result_id: str = ""
    #: Required when the role is COMPONENT: which part of the parent
    #: this is. Two components of one parent legitimately share the
    #: parent's credit key, so the component name is what keeps them
    #: distinguishable without loosening the duplicate-credit test.
    component_id: str = ""

    def __post_init__(self) -> None:
        if (self.identity.aggregation_role is AggregationRole.COMPONENT
                and not self.component_id.strip()):
            raise MissingEconomicIdentity(
                f"{self.identity.economic_pathway_id!r} is a COMPONENT with "
                f"no component_id. Two components of one parent share the "
                f"parent's credit key, so without a component name they are "
                f"indistinguishable from duplicate credit.")

    @property
    def dedup_key(self) -> tuple[str, ...]:
        """What must be unique among records entering one subtotal."""
        base = self.identity.cluster_key
        if self.identity.aggregation_role is AggregationRole.COMPONENT:
            return base + (self.component_id,)
        return base

    @property
    def sort_key(self) -> tuple[str, ...]:
        """Canonical order. Deterministic and independent of input order (the perspective last, so two records that differ
        only in perspective have a fixed order too)."""
        i = self.identity
        return (i.economic_construct.value, i.economic_pathway_id,
                i.intervention_id, i.clinical_outcome_id, self.component_id,
                i.perspective.value)


class DuplicateEconomicCredit(ValueError):
    """Two records claim the same consequence through the same
    intervention, in the same construct, and both would contribute.

    One averted event is credited once, however many genomic routes
    reach it. This is NOT raised for an alternate model -- an alternate
    carries BENCHMARK_ALTERNATE and never enters a subtotal, so it
    cannot collide.
    """


def assert_unique_credit(pairs) -> None:
    """THE duplicate-credit rule, implemented once.

    `pairs` is an iterable of `(label, key)` where `key` is the tuple
    that must be unique, or `None` when the record carries no usable
    identity. Both failure modes raise, and they raise DIFFERENT
    exceptions, because a missing identity and a repeated identity are
    different defects with different fixes -- conflating them under one
    exception was itself a small piece of the confusion D15 closes.

    Every duplicate-credit check in the repository calls this. A second
    copy of this loop somewhere else would be a second authority even
    if it agreed today; agreement is not sourcing.
    """
    seen: dict[tuple, str] = {}
    for label, key in pairs:
        if key is None:
            raise MissingEconomicIdentity(
                f"{label!r} carries no (intervention, outcome) identity, so "
                f"it cannot be checked for duplicate credit. It is refused "
                f"rather than admitted as an unverifiable contribution.")
        if key in seen:
            raise DuplicateEconomicCredit(
                f"{label!r} and {seen[key]!r} both claim {key!r}. One "
                f"averted event is credited once, however many genomic "
                f"routes reach it. If these are two models of the same "
                f"consequence, exactly one is PRIMARY and the rest are "
                f"BENCHMARK_ALTERNATE.")
        seen[key] = label


#: Serialized stand-in for an absent subtotal. Never `0`, never `"$0"`.
NOT_AVAILABLE = "NOT_AVAILABLE"


@dataclass(frozen=True)
class EconomicAggregationResult:
    """The result of aggregation. Deliberately NOT a scalar.

    THERE IS NO FIELD NAMED `total`, AND THAT IS THE POINT. Quantities
    of different constructs may not be added, and the qualifying set
    generally spans constructs, so a single number does not exist. A
    scalar plus a construct label would invite the first caller to
    render one construct as "the number" -- which is how a
    cost-consequence cost side becomes a headline benefit.

    Idempotence is asserted on `subtotals`. Re-aggregating
    `contributing` yields identical subtotals; it does not reproduce
    `excluded`, because the excluded records were, correctly, not
    carried forward.
    """

    subtotals: tuple[tuple[EconomicConstruct, float | None], ...]
    contributing: tuple[CreditRecord, ...]
    excluded: tuple[tuple[str, ExclusionReason], ...]
    unresolved: tuple[tuple[str, str], ...]
    decomposition: DecompositionMode
    headline_filtered: bool

    def subtotal(self, construct: EconomicConstruct) -> float | None:
        for c, v in self.subtotals:
            if c is construct:
                return v
        return None

    @property
    def qualifying_constructs(self) -> tuple[EconomicConstruct, ...]:
        return tuple(c for c, v in self.subtotals if v is not None)

    @property
    def is_available(self) -> bool:
        """Whether ANY subtotal qualified. False is a legitimate,
        reportable answer, and it is not zero."""
        return bool(self.qualifying_constructs)

    @property
    def sole_subtotal(self) -> tuple[EconomicConstruct, float] | None:
        """The one subtotal, only when exactly one construct qualifies.

        Returns `None` when nothing qualifies AND when more than one
        construct qualifies. The second case is not an error -- it
        means the honest answer is several numbers, and a caller
        wanting one is asking the wrong question.
        """
        q = self.qualifying_constructs
        if len(q) != 1:
            return None
        v = self.subtotal(q[0])
        return None if v is None else (q[0], v)

    def to_dict(self) -> dict:
        return {
            "subtotals": {c.value: (NOT_AVAILABLE if v is None
                                    else round(v, 2))
                          for c, v in self.subtotals},
            "qualifying_constructs": [c.value
                                      for c in self.qualifying_constructs],
            "is_available": self.is_available,
            "contributing": [
                {"pathway": r.identity.economic_pathway_id,
                 "intervention": r.identity.intervention_id,
                 "outcome": r.identity.clinical_outcome_id,
                 "construct": r.identity.economic_construct.value,
                 "perspective": r.identity.perspective.value,
                 "role": r.identity.aggregation_role.value,
                 "component": r.component_id,
                 "value": r.value}
                for r in self.contributing],
            "excluded": [{"record": k, "reason": r.value}
                         for k, r in self.excluded],
            "unresolved": [{"record": k, "reason": r}
                           for k, r in self.unresolved],
            "decomposition": self.decomposition.value,
            "headline_filtered": self.headline_filtered,
        }


def _role_mode_exclusion(rec: CreditRecord,
                         decomposition: DecompositionMode):
    """Exclusions that depend only on role and decomposition mode.

    Separated so the duplicate-credit check can use exactly this set:
    role and mode decide whether a record CLAIMS a credit at all, while
    headline eligibility and value registration decide only whether
    that claim currently carries a number.
    """
    role = rec.identity.aggregation_role
    if role is AggregationRole.EXTERNAL_REFERENCE:
        return ExclusionReason.ROLE_IS_EXTERNAL_REFERENCE
    if role is AggregationRole.LEGACY_COMPATIBILITY:
        return ExclusionReason.ROLE_IS_LEGACY_COMPATIBILITY
    if role is AggregationRole.BENCHMARK_ALTERNATE:
        return ExclusionReason.ROLE_IS_BENCHMARK_ALTERNATE
    if role is AggregationRole.NON_AGGREGATABLE:
        return ExclusionReason.ROLE_IS_NON_AGGREGATABLE
    if (role is AggregationRole.COMPONENT
            and decomposition is DecompositionMode.PARENTS_AGGREGATE):
        return ExclusionReason.COMPONENT_WHILE_PARENTS_AGGREGATE
    if (role is AggregationRole.PRIMARY
            and decomposition is DecompositionMode.COMPONENTS_AGGREGATE):
        return ExclusionReason.PARENT_WHILE_COMPONENTS_AGGREGATE
    return None


class MixedUnitSubtotal(ValueError):
    """Two units inside one construct subtotal."""


class MixedPerspectiveSubtotal(ValueError):
    """Two declared perspectives inside one construct subtotal (A17; MISSING-CONSTRUCTS R2).

    Beside `MixedUnitSubtotal`, and by the same rule: a record that does not state a perspective is not counted as one (it is
    disclosed, never a conflict), and two that do, and differ, cannot be added. A societal figure contains the health-care-sector
    one and a person's own costs are a transfer from the payer's side, so each addition would count something twice or count a
    transfer as a cost. Use `aggregate_by_perspective` to get one subtotal for each.
    """


def _exclusion_for(rec: CreditRecord,
                   decomposition: DecompositionMode,
                   headline_filtered: bool) -> ExclusionReason | None:
    """Why this record does not contribute, or None if it does.

    Order matters for the REASON reported, not for the outcome: role is
    checked before headline eligibility so that an external reference
    is reported as an external reference rather than as
    not-headline-eligible, which would be true but uninformative.
    """
    role_reason = _role_mode_exclusion(rec, decomposition)
    if role_reason is not None:
        return role_reason
    # VALUE BEFORE HEADLINE ELIGIBILITY. Both are true of an unvalued
    # row, and only one is informative: "no value is registered" points
    # at a research target, while "not headline-eligible" is the
    # downstream consequence of that same absence. Ordering them the
    # other way round made VALUE_NOT_REGISTERED unreachable.
    if rec.value is None:
        return ExclusionReason.VALUE_NOT_REGISTERED
    if headline_filtered and not rec.headline_eligible:
        return ExclusionReason.NOT_HEADLINE_ELIGIBLE
    return None


def aggregate_credits(
    records,
    *,
    headline_only: bool = True,
    decomposition: DecompositionMode = DecompositionMode.PARENTS_AGGREGATE,
) -> EconomicAggregationResult:
    """THE credit-attribution authority. One function, one answer.

    `headline_only` DEFAULTS TO TRUE because the dangerous mistake is
    the permissive one: a caller who forgets the flag gets the strict
    answer, not a headline containing conditional-frame results whose
    condition has been dropped.

    Summation uses `math.fsum` over the canonically ordered values.
    That is not decoration -- a plain left-to-right `sum` over two
    permutations of the same floats can differ in the last bits, which
    would break the permutation-invariance guarantee for exactly the
    reason that is hardest to notice.
    """
    import math

    recs = sorted(records, key=lambda r: r.sort_key)

    def _label(rec: CreditRecord) -> str:
        return (f"{rec.identity.economic_pathway_id}"
                f"{':' + rec.component_id if rec.component_id else ''}")

    # THE DUPLICATE CHECK IS INDEPENDENT OF THE CALLER'S FLAGS.
    #
    # It used to run on the final contributing set, which made it
    # contingent on `headline_only` and on whether a value happened to
    # be registered. Two consequences, both real:
    #
    #   - A duplicate HID behind an unrelated exclusion. Two PRIMARY
    #     records on one identity, one of them not yet valued, passed
    #     silently. Registering that value later -- a pure parameter
    #     change, made by someone who has never read this module --
    #     turned a passing aggregation into a raise.
    #   - `total()` and `bucket()` pass different flags, so the same
    #     input could return a headline from one and raise from the
    #     other. A duplicate-credit guard surfacing as a report crash
    #     is not a guard.
    #
    # Two PRIMARY records on one identity is an AUTHORING error. It is
    # wrong whoever asks and whatever they ask for, so the check runs
    # over the role- and mode-admitted set only.
    _claiming = [r for r in recs
                 if r.identity.aggregation_role.enters_subtotal
                 and _role_mode_exclusion(r, decomposition) is None]
    assert_unique_credit((_label(r), r.dedup_key) for r in _claiming)
    # A RECORD THAT STATES NO PERSPECTIVE CANNOT BE SHOWN TO BE A DIFFERENT QUANTITY from a record of the same consequence that
    # states one. The key above tells declared perspectives apart (that is its job: the same net benefit counted from the health-care
    # sector and from society is two quantities), so without this an unstated record would pass beside a declared one for one
    # averted event, the double count the key exists to catch. It collides with every record of its consequence, whatever
    # perspective that one states (A17).
    _blind: dict[tuple[str, ...], list[CreditRecord]] = defaultdict(list)
    for r in _claiming:
        _blind[(*r.dedup_key[:3], *r.dedup_key[4:])].append(r)
    for _group in _blind.values():
        _unstated = [g for g in _group if not g.identity.perspective.is_declared]
        if len(_group) > 1 and _unstated:
            raise DuplicateEconomicCredit(
                f"{[_label(g) for g in _group]!r} all claim {_group[0].dedup_key[:3]!r}, and {_label(_unstated[0])!r} states no "
                f"perspective, so it cannot be shown to be a different quantity from the others. One averted event is credited "
                f"once: give each record the perspective it is in, or make all but one a BENCHMARK_ALTERNATE.")

    contributing: list[CreditRecord] = []
    excluded: list[tuple[str, ExclusionReason]] = []
    unresolved: list[tuple[str, str]] = []
    considered: set[EconomicConstruct] = set()

    for rec in recs:
        considered.add(rec.identity.economic_construct)
        label = _label(rec)
        reason = _exclusion_for(rec, decomposition, headline_only)
        if reason is ExclusionReason.VALUE_NOT_REGISTERED:
            unresolved.append((
                label,
                "best-authored record for this identity carries no "
                "registered value; excluded rather than credited zero, "
                "because zero would assert a measured consequence worth "
                "nothing and substituting a lower-ranked record's value "
                "would attribute one pathway's economics to another"))
            excluded.append((label, reason))
            continue
        if reason is not None:
            excluded.append((label, reason))
            continue
        contributing.append(rec)

    subtotals: list[tuple[EconomicConstruct, float | None]] = []
    for construct in sorted(considered, key=lambda c: c.value):
        rows = [r for r in contributing
                if r.identity.economic_construct is construct
                and r.value is not None]
        # ONE UNIT PER CONSTRUCT SUBTOTAL. Life-years and QALYs both sit
        # in HEALTH_QUANTITY_NOT_MONETISED, so the construct alone does
        # not determine the unit. The callers happen to pre-filter on
        # unit today; a guard that lives only in the callers is not a
        # guard on the authority.
        units = {r.unit for r in rows if r.unit}
        if len(units) > 1:
            raise MixedUnitSubtotal(
                f"construct {construct.value} received values in units "
                f"{sorted(units)}. A construct does not determine a unit, "
                f"so the addition would be dimensionally meaningless.")
        # ONE PERSPECTIVE PER CONSTRUCT SUBTOTAL, the same guard for the same
        # reason: the construct does not determine whose money it is. A record
        # that states none (`UNSTATED`) is disclosed and never counted as a
        # conflict, as an empty unit is not.
        perspectives = {r.identity.perspective for r in rows
                        if r.identity.perspective.is_declared}
        if len(perspectives) > 1:
            nested = any(a.nests_with(b) for a in perspectives
                         for b in perspectives)
            raise MixedPerspectiveSubtotal(
                f"construct {construct.value} received values from "
                f"perspectives {sorted(p.value for p in perspectives)}. "
                + ("One of them contains the other, so adding them counts the "
                   "inner one twice. " if nested else
                   "What one counts as a cost the other counts as a transfer. ")
                + "Aggregate each perspective apart (aggregate_by_perspective).")
        subtotals.append(
            (construct, math.fsum(r.value for r in rows) if rows else None))

    # SORTED, because the reason a record is excluded depends on fields
    # that are not in `sort_key` -- so two records with equal sort keys
    # could receive different reasons in an input-order-dependent
    # sequence, and `to_dict()` would then differ between permutations.
    excluded.sort(key=lambda x: (x[0], x[1].value))
    unresolved.sort()

    return EconomicAggregationResult(
        subtotals=tuple(subtotals),
        contributing=tuple(contributing),
        excluded=tuple(excluded),
        unresolved=tuple(unresolved),
        decomposition=decomposition,
        headline_filtered=headline_only)


def aggregate_by_perspective(records, **kwargs) -> dict:
    """One aggregation per declared perspective: {Perspective: EconomicAggregationResult}.

    The honest answer when records of several perspectives are present is several subtotals, never one mixed one
    (`aggregate_credits` raises `MixedPerspectiveSubtotal`). Records that state no perspective (`UNSTATED`) are aggregated
    on their own, under `Perspective.UNSTATED`, and are never folded into a declared one. Each result is the ordinary
    `aggregate_credits` result for its group, with the same flags, so a record's duplicate-credit check and exclusions are
    exactly what they would be if the group were the whole input.
    """
    groups: dict = {}
    for r in records:
        groups.setdefault(r.identity.perspective, []).append(r)
    return {p: aggregate_credits(groups[p], **kwargs)
            for p in sorted(groups, key=lambda p: p.value)}


def _legacy_credit_records() -> tuple[CreditRecord, ...]:
    """The nine historical credits, expressed in the canonical form and
    STRUCTURALLY BARRED from any subtotal.

    This function is the enforcement of the quarantine. The role is not
    a description of these rows -- it is what stops them contributing,
    and it is asserted by a test rather than by this docstring. The
    values are round figures keyed to internal registry names
    (`PRS_ECONOMICS`, `GENE_ANCHORS`, `EXPANDED_PGS_ECONOMICS`) rather
    than to citations, so admitting them would put roughly $610,000 of
    unsourced money into the portfolio headline.

    WHAT THIS QUARANTINE DOES NOT DO, stated because the comment above
    could be read as claiming more than it delivers. These nine rows
    are a DESCRIPTION of live production tables, not the tables. The
    figures themselves still sit in `PRS_ECONOMICS`
    ("Coronary Artery Disease" outcome_value 250,000; "Breast Cancer"
    120,000), `EXPANDED_PGS_ECONOMICS` ("Ischemic Stroke" 180,000;
    "Hypertension / Systolic BP" 60,000) and `GENE_ANCHORS`
    (LDLR/APOB/PCSK9) -- and those tables are the inputs to the
    personal sheet, the clinic and payer scaling, and the
    value-of-information total. Quarantining the ledger's copy keeps
    them out of the CANONICAL headline. It does not keep them out of
    the report.

    Their SEMANTICS remain useful and are why the ledger above is kept:
    the clustering it demonstrates -- one lipid-lowering intervention
    reached by a coronary polygenic score, three monogenic genes and a
    stroke polygenic score -- is the exact shape the canonical
    authority must handle.
    """
    return tuple(
        CreditRecord(
            identity=EconomicIdentity(
                economic_pathway_id=f"legacy:{c.finding_id}",
                intervention_id=c.intervention.value,
                clinical_outcome_id=c.outcome.value,
                economic_construct=EconomicConstruct.COST_OFFSET_ONLY,
                aggregation_role=AggregationRole.LEGACY_COMPATIBILITY,
                # unsourced round figures that state no perspective, and are barred from every subtotal anyway
                perspective=Perspective.UNSTATED),
            value=c.claimed_value if c.claimed_value > 0 else None,
            headline_eligible=False,
            source_note=(f"registry {c.source_table}; unsourced round "
                         f"figure, retained for output stability only"))
        for c in LEDGER)


#: Canonical-form view of the historical ledger. Every entry carries
#: LEGACY_COMPATIBILITY, so `aggregate_credits` excludes all nine.
LEGACY_CREDIT_RECORDS: tuple[CreditRecord, ...] = _legacy_credit_records()


# ══════════════════════════════════════════════════════════════════════════
# THE ONE ADAPTER: EconomicResult -> CreditRecord
#
# This is the only permitted bridge from the qualification layer into the
# credit ledger, and its restrictions are the point of it. It READS the
# identity the producer authored. It does not build one.
#
# What it must never do, each because it has been done somewhere before:
#   - invent a missing identity
#   - parse a display label
#   - consult a gene symbol as a fallback
#   - generate an `anon:` or object-id key
#   - select a winner between competing claims
#
# Contract: §7.2 of docs/evidence/D15-AGGREGATION-SPEC.md
# ══════════════════════════════════════════════════════════════════════════


def credit_record_from_result(result) -> CreditRecord:
    """One result to one credit record, or a typed refusal.

    RAISES rather than returning a degraded record. A caller that wants
    exclude-and-report behavior uses `credit_records_from_results`,
    which is explicit about which results it dropped and why. Making
    the strict form the default means the permissive path has to be
    asked for by name.
    """
    reason = result.identity_exclusion_reason
    if reason is not None:
        raise MissingEconomicIdentity(
            f"result {getattr(result, 'quantity', '?')!r} cannot be "
            f"credited: {reason.value}. The canonical identity is authored "
            f"by the producer; this adapter reads it and does not "
            f"construct one, because an identity built here would be built "
            f"from a label.")
    return CreditRecord(
        identity=result.economic_identity,
        value=result.value,
        headline_eligible=result.headline_eligible,
        source_note="; ".join(x for x in (result.provenance or ()) if x),
        component_id=getattr(result, "component_id", "") or "",
        quantity=getattr(result, "quantity", "") or "",
        unit=getattr(result, "unit", "") or "",
        parent_result_id=getattr(result, "parent_result_id", "") or "")


def credit_records_from_results(results):
    """Convert what can be credited; report what cannot.

    Returns `(records, exclusions)`. The exclusions are NOT an error
    path -- an unmigrated producer is expected to appear here, and the
    count is how migration progress is measured rather than asserted.
    """
    records: list[CreditRecord] = []
    exclusions: list[tuple[str, ExclusionReason]] = []
    for r in results:
        reason = r.identity_exclusion_reason
        if reason is not None:
            label = (getattr(r, "benefit_id", "")
                     or getattr(r, "quantity", "") or "unlabelled")
            exclusions.append((str(label), reason))
            continue
        records.append(credit_record_from_result(r))
    return records, tuple(exclusions)


def aggregate_results(
    results,
    *,
    headline_only: bool = True,
    decomposition: DecompositionMode = DecompositionMode.PARENTS_AGGREGATE,
) -> EconomicAggregationResult:
    """THE production entry point for totaling EconomicResults.

    A thin wrapper, deliberately: its ONLY aggregation implementation is
    `aggregate_credits`. It exists so that a production surface has one
    function to call, not so that there is a second place where credit
    decisions can accumulate. If logic that decides what may be credited
    ever appears in this function, it is in the wrong place.
    """
    records, identity_exclusions = credit_records_from_results(results)
    out = aggregate_credits(records, headline_only=headline_only,
                            decomposition=decomposition)
    from dataclasses import replace
    return replace(out, excluded=tuple(out.excluded) + identity_exclusions)
