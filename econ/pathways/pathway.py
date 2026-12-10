# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""One canonical representation of an economically modeled pathway.

WHY THIS EXISTS. Economic value in this codebase could be produced by several
independent code paths reading different inputs -- curated per-finding tables,
value-of-information logic, and the renderer -- so the same finding could carry
different numbers depending on which path a reader happened to look at. This
module defines the single object a pathway resolves to, and the single set of
equations that compute it. Report rendering consumes it; nothing recomputes.

THE HARD RULE THIS ENFORCES. A genomic finding whose identity is not verified
must not produce economic value. The identity work in
docs/history/ALLELE-RECONCILIATION.md found what happens otherwise: one rsID standing for
two BRCA1 founder mutations 66,965 bp apart, Factor V Leiden stored in
transcript orientation so real carriers read as negative, two DPYD 5-FU
toxicity variants with their labels exchanged. Attaching a dollar figure to any
of those is worse than reporting nothing, because a number invites action.

So :class:`EconStatus` distinguishes the reasons a pathway carries no value,
and NONE of them is $0. "Not modeled" and "modeled as zero" are different
claims about the world, and collapsing them is how an absent analysis comes to
look like a finished one.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.pathway` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.pathway"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "pathway", _sys.modules[__name__])

from core.clinical_state import (Actionability, ClinicalState, ParameterFit,
                                 PathwayOwner, PathwaySpecificity)

from dataclasses import dataclass, field
from enum import Enum
from econ.parameters.params import value as _param_value

# US healthcare-sector convention unless a pathway overrides it explicitly.
DEFAULT_WTP_PER_QALY = _param_value("wtp_per_qaly")
DEFAULT_DISCOUNT_RATE = _param_value("discount_rate")  # the registry's discount_rate (3%)
DEFAULT_CURRENCY = "USD"


class SourceVariantClass(Enum):
    """Which genomic modality produced the finding behind a pathway.

    Recorded because the economic layer must be able to say what kind of
    evidence created a value without becoming a second genomic database. A
    pathway holds a stable REFERENCE to a canonical finding plus this class;
    the finding itself stays in the genomic layer.

    The distinction matters for deduplication rather than for arithmetic: a
    pathogenic SNV and a pathogenic deletion in the same gene are different
    genomic evidence that may imply the SAME surveillance intervention, and
    that benefit must be counted once. Nothing here changes how NMB is
    computed -- a structural variant is not economically special because it
    is large.
    """

    SMALL_VARIANT = "small_variant"
    STRUCTURAL_VARIANT = "structural_variant"
    CNV = "cnv"
    HAPLOTYPE = "haplotype"
    """Star alleles and HLA types, which are phased combinations rather than
    single events."""
    POLYGENIC = "polygenic"
    AGGREGATE = "aggregate"
    """A pathway whose evidence is a set of findings rather than one event."""
    UNKNOWN = "unknown"


class EconArm(Enum):
    """Conceptually distinct kinds of value that must not be silently summed.

    Aggregating these into one headline would tell a reader that a
    reproductive benefit contingent on an unknown partner genotype and a
    future reproductive decision is the same kind of thing as a realized
    personal health gain. It is not, and the report must make that
    impossible to misread.
    """

    INDIVIDUAL_HEALTH = "individual_health"
    """Value accruing through the sequenced person's own health outcomes."""

    REPRODUCTIVE = "reproductive"
    """Value contingent on reproductive decisions and, usually, on a partner
    genotype that has not been measured. Never added to individual health."""

    REPLACEMENT_TESTING = "replacement_testing"
    """Information value: clinical tests this analysis substitutes for, or
    future testing avoided. Not a health benefit and never part of health
    NMB."""

    FAMILY_CASCADE = "family_cascade"
    """Value accruing to relatives through cascade testing. Separate from the
    proband's own value, and never the proband's value multiplied by family
    size."""

    @property
    def additive_to_individual_health(self) -> bool:
        return self is EconArm.INDIVIDUAL_HEALTH


class EconStatus(Enum):
    """Why a pathway does or does not carry a value.

    Every non-modeled state is distinct from zero. A $0 estimate is a claim
    that acting here is worth nothing; these states are claims that we do not
    know, or must not say.
    """

    ECON_MODELED = "econ_modeled"

    ECON_IDENTITY_NOT_VERIFIED = "econ_identity_not_verified"
    """The genomic identity is not established. The hard rule: no value."""

    ECON_NOT_ACTIONABLE = "econ_not_actionable"
    """Identity is fine and the biology is real, but no intervention changes
    an outcome, so there is nothing to value."""

    ECON_NOT_ACTIONABLE_AT_THIS_GENOTYPE = "econ_not_actionable_at_this_genotype"
    """The GENE is actionable and THIS GENOTYPE is not.

    Distinct from ECON_NOT_ACTIONABLE, which is a statement about a gene or a
    condition. CHEK2 I157T is the case that forced the distinction: a
    moderate-penetrance missense whose relative risk sits below the threshold
    at which surveillance guidance changes, in a gene where truncating
    variants clearly are actionable. Retiring "CHEK2" wholesale would have
    been a false negative on those; retaining I157T's value was a false
    positive. Only a per-genotype status can express both.
    """

    ECON_NO_ACTIONABLE_PATHWAY = "econ_no_actionable_pathway"
    """A disease association exists and no intervention pathway follows from
    it.

    For susceptibility alleles, where the temptation is to inherit the
    associated disease's cost-of-illness because a disease name is present.
    An association is not a treatment effect: PTPN22 R620W raises autoimmune
    risk and implies no management change, so the broad-autoimmunity anchor it
    was drawing $3,705 from was never its to claim.
    """

    ECON_NEEDS_STATE_SPECIFIC_PATHWAY = "econ_needs_state_specific_pathway"
    """Clinically actionable, and the only parameters available describe a
    different population than the genotype being valued.

    This draws the distinction the whole project turns on: a cost-of-illness
    figure measured in people who HAVE a disease is not the benefit of
    identifying someone who has the genotype. HFE C282Y homozygosity is the
    worked example -- $1,560 came from 0.20 x 0.30 x 0.65 x $40,000, where
    only the $40,000 carries any hemochromatosis content and the 0.20 is a
    generic event probability standing in for C282Y penetrance, which
    pgx/interactions.py puts at 25-60% in its own prose.

    NOT a claim that the condition has no value. It says GenomeLens has no
    state-specific model yet, and names what to build.
    """

    ECON_UNMODELED_PENDING_EVIDENCE = "econ_unmodeled_pending_evidence"
    """A conditional pathway that is real and is not present value.

    Factor V Leiden homozygosity: management changes around surgery,
    pregnancy and estrogen exposure, and no VTE parameter exists in the
    closed vocabulary. The previous behavior borrowed an arterial CAD/MACE
    anchor, which models a different disease.
    """

    ECON_INSUFFICIENT_EVIDENCE = "econ_insufficient_evidence"
    """An intervention exists but the effect size, uptake or outcome link is
    not supported well enough to model."""

    ECON_MISSING_PARAMETER = "econ_missing_parameter"
    """A specific required input is absent. Distinguished from insufficient
    evidence because it is fixable by sourcing one number, and the missing
    key is named."""

    ECON_CONDITIONAL = "econ_conditional"
    """Value exists only conditional on an unmeasured fact -- a partner
    genotype, a reproductive intention, a future drug exposure. Reported as
    scenarios, never as a point estimate presented as certain."""

    ECON_DUPLICATE_PATHWAY = "econ_duplicate_pathway"
    """The benefit is already counted by another pathway. Suppressed here to
    prevent double counting, with the winning pathway named."""

    ECON_EVIDENCE_NOT_ADEQUATE = "econ_evidence_not_adequate"
    """Identity is fine, but the SEQUENCE evidence behind the call does not
    support acting on it -- insufficient depth, a low-quality call, or an
    unresolved locus. Kept separate from identity because they fail for
    different reasons and are fixed in different ways: identity by curation,
    evidence by sequencing."""

    ECON_NO_FINDING_TO_VALUE = "econ_no_finding_to_value"
    """The target was assessed and nothing was found. There is no pathway to
    value, which is NOT the same as a pathway worth zero -- and not a weakness
    in the evidence either. A negative result is a successful measurement."""

    ECON_UNSUPPORTED_SV_TYPE = "econ_unsupported_sv_type"
    """The structural event class cannot yet be interpreted -- a complex or
    unclassified rearrangement, or a breakend whose partner is unresolved.
    Distinct from insufficient evidence: the limitation is this software's,
    not the literature's, and saying so is what keeps the capability
    accounting honest."""

    ECON_EXCLUDED_BY_POLICY = "econ_excluded_by_policy"
    """Deliberately not monetized as a project decision (e.g. reproductive
    outcomes reported clinically without a dollar figure)."""

    @property
    def carries_value(self) -> bool:
        return self is EconStatus.ECON_MODELED

    @property
    def is_zero_estimate(self) -> bool:
        """No status means "the value is zero". Only a modeled pathway can
        assert zero, and then it does so through its numbers."""
        return False


class EvidenceQuality(Enum):
    """Exposed alongside an estimate, never multiplied into it.

    Discounting a point estimate by an "evidence quality factor" would bury a
    statement about confidence inside a statement about magnitude, and the
    reader could not recover either. Quality travels beside the number.
    """

    HIGH = "high"
    MODERATE = "moderate"
    LOW = "low"
    EXPLORATORY = "exploratory"


@dataclass(frozen=True)
class ConfidenceProfile:
    """Four independent questions, deliberately not collapsed into one label.

    A finding can be a rock-solid genomic call of a well-characterized variant
    with a guideline-backed intervention, priced from an uncited assumption --
    and that is materially different from all four being strong. The audit
    found the collapsed version in production: five findings sourced from
    `"generic actionable PGx flag"` all carried
    `evidence_confidence: "high"`, so the highest-confidence labels sat on the
    weakest provenance.

    The axes answer different questions and are fixed by different work:

      genomic_call     -- did the sequencer and caller get this right?
                          (depth, allele balance, quality; fixed by sequencing)
      identity         -- do we know WHICH biological event this is?
                          (fixed by curation)
      clinical_evidence-- does this genotype change a clinical decision?
                          (fixed by literature and guidelines)
      economic_evidence-- are the cost and QALY parameters right for THIS
                          population? (fixed by health-economic sourcing)

    A report may summarize them. The model must not blur them.
    """

    genomic_call: EvidenceQuality = EvidenceQuality.EXPLORATORY
    identity: EvidenceQuality = EvidenceQuality.EXPLORATORY
    clinical_evidence: EvidenceQuality = EvidenceQuality.EXPLORATORY
    economic_evidence: EvidenceQuality = EvidenceQuality.EXPLORATORY

    @property
    def weakest(self) -> EvidenceQuality:
        """The binding constraint on how much a reader should trust the value.

        Reported rather than multiplied into the estimate: a quality haircut
        buries a statement about confidence inside a statement about
        magnitude, and the reader can then recover neither.
        """
        order = [EvidenceQuality.HIGH, EvidenceQuality.MODERATE,
                 EvidenceQuality.LOW, EvidenceQuality.EXPLORATORY]
        for q in reversed(order):
            if q in (self.genomic_call, self.identity,
                     self.clinical_evidence, self.economic_evidence):
                return q
        return EvidenceQuality.EXPLORATORY

    def as_dict(self) -> dict:
        return {"genomic_call": self.genomic_call.value,
                "identity": self.identity.value,
                "clinical_evidence": self.clinical_evidence.value,
                "economic_evidence": self.economic_evidence.value,
                "weakest": self.weakest.value}


@dataclass(frozen=True)
class EvidenceRef:
    """A REFERENCE to the sequence evidence behind a finding.

    Carried for audit, not for re-judgment. `risk.carrier._attach_evidence`
    already writes eleven fields onto every carrier record -- evidence state,
    DP, AD, AF, GQ, FILTER, MinDP, caller, variant class -- and
    `_carrier_findings` referenced exactly one of them, so ten were discarded
    at the economic boundary.

    The economic layer must not reinterpret read evidence. It asks one
    question: does the upstream verdict permit acting on this finding? The
    numbers travel so a reader can check that verdict, never so economics can
    form its own.
    """

    evidence_state: str = ""
    evidence_reason: str = ""
    depth: int | None = None
    allele_depths: tuple[int, ...] | None = None
    allele_fraction: float | None = None
    genotype_quality: int | None = None
    filter_status: str | None = None
    min_block_depth: int | None = None
    caller: str = ""
    variant_class: str = ""

    @classmethod
    def from_carrier_record(cls, rec: dict) -> "EvidenceRef":
        """Build from a record already annotated by `_attach_evidence`."""
        ev = rec.get("evidence") or {}
        ev = ev if isinstance(ev, dict) else {}
        ad = ev.get("allele_depths")
        return cls(
            evidence_state=str(rec.get("evidence_state") or ""),
            evidence_reason=str(rec.get("evidence_reason") or ""),
            depth=rec.get("depth"),
            allele_depths=tuple(ad) if ad else None,
            allele_fraction=rec.get("allele_fraction"),
            genotype_quality=rec.get("genotype_quality"),
            filter_status=ev.get("filter_status"),
            min_block_depth=rec.get("min_block_depth"),
            caller=str(rec.get("caller") or ""),
            variant_class=str(rec.get("variant_class") or ""))

    def as_dict(self) -> dict:
        return {"evidence_state": self.evidence_state,
                "evidence_reason": self.evidence_reason,
                "depth": self.depth,
                "allele_depths": list(self.allele_depths) if self.allele_depths else None,
                "allele_fraction": self.allele_fraction,
                "genotype_quality": self.genotype_quality,
                "filter_status": self.filter_status,
                "min_block_depth": self.min_block_depth,
                "caller": self.caller,
                "variant_class": self.variant_class}


@dataclass(frozen=True)
class Uncertainty:
    """PSA output. Absent rather than fabricated when no PSA was run."""

    n_simulations: int = 0
    random_seed: int | None = None
    mean_nmb: float | None = None
    median_nmb: float | None = None
    p2_5: float | None = None
    p97_5: float | None = None
    probability_cost_effective: float | None = None
    probability_cost_saving: float | None = None
    correlations_modeled: bool = False
    independence_assumed: bool = True

    @property
    def available(self) -> bool:
        return self.n_simulations > 0


@dataclass(frozen=True)
class Money:
    """A monetary amount with its base year, so two are never added blind.

    Mixing nominal dollars from different years is a silent error: it looks
    like arithmetic and is actually a category mistake. Keeping the source
    value and its year together makes normalization auditable.
    """

    amount: float
    base_year: int
    currency: str = DEFAULT_CURRENCY
    perspective: str = "healthcare_sector"
    source_amount: float | None = None
    source_base_year: int | None = None

    def __post_init__(self):
        if self.source_amount is None:
            object.__setattr__(self, "source_amount", self.amount)
        if self.source_base_year is None:
            object.__setattr__(self, "source_base_year", self.base_year)


# ── canonical equations ─────────────────────────────────────────────────────
#
# One definition each. Every consumer calls these rather than restating the
# arithmetic, because a restated formula is a formula that can drift.

def incremental_cost(cost_intervention: float, cost_comparator: float) -> float:
    """Cost_intervention - Cost_comparator.

    Costs AVOIDED belong inside `cost_comparator` (the comparator incurs them),
    never as a separate positive term added afterwards. Adding them twice is
    the commonest way an incremental cost is overstated in the favorable
    direction.
    """
    return float(cost_intervention) - float(cost_comparator)


def incremental_qaly(qaly_intervention: float, qaly_comparator: float) -> float:
    return float(qaly_intervention) - float(qaly_comparator)


def net_monetary_benefit(inc_qaly: float, inc_cost: float,
                         wtp: float = DEFAULT_WTP_PER_QALY) -> float:
    """NMB = lambda * incremental QALY - incremental cost.

    NMB is not money received. It is a decision statistic that monetizes
    health at a stated threshold, and the threshold must always be reported
    with it.
    """
    return float(wtp) * float(inc_qaly) - float(inc_cost)


class Dominance(Enum):
    DOMINANT = "dominant"
    DOMINATED = "dominated"
    TRADEOFF = "tradeoff"
    NO_DIFFERENCE = "no_difference"


def dominance(inc_cost: float, inc_qaly: float,
              qaly_tol: float = 1e-9, cost_tol: float = 1e-9) -> Dominance:
    """Which quadrant the comparison falls in.

    Needed because an ICER is only interpretable in the trade-off quadrants.
    In the dominant quadrant (cheaper and better) the ratio is negative and
    reads like a poor value; in the dominated quadrant it is also negative and
    reads the same. Reporting either as "cost per QALY" is actively
    misleading, so :func:`icer` refuses.
    """
    better = inc_qaly > qaly_tol
    worse = inc_qaly < -qaly_tol
    cheaper = inc_cost < -cost_tol
    costlier = inc_cost > cost_tol
    if better and cheaper:
        return Dominance.DOMINANT
    if worse and costlier:
        return Dominance.DOMINATED
    if not better and not worse and not cheaper and not costlier:
        return Dominance.NO_DIFFERENCE
    return Dominance.TRADEOFF


def icer(inc_cost: float, inc_qaly: float) -> tuple[float | None, Dominance]:
    """Incremental cost-effectiveness ratio, or None where it is meaningless.

    Returns None in the dominant and dominated quadrants and when the QALY
    difference is zero. A caller must report the :class:`Dominance` verdict
    instead of printing a ratio the quadrant cannot support.
    """
    d = dominance(inc_cost, inc_qaly)
    if d in (Dominance.DOMINANT, Dominance.DOMINATED, Dominance.NO_DIFFERENCE):
        return (None, d)
    if abs(inc_qaly) < 1e-12:
        return (None, d)
    return (float(inc_cost) / float(inc_qaly), d)


def present_value(cash_flows: list[float], rate: float = DEFAULT_DISCOUNT_RATE,
                  first_period_discounted: bool = False) -> float:
    """Discount a stream, with the first-period convention made explicit.

    `cash_flows[0]` is period 0. By convention period 0 is NOT discounted
    (a cost incurred today), which is why the flag defaults False. The
    alternative convention shifts every term by one period and changes the
    answer, so it is a parameter rather than an assumption.
    """
    out = 0.0
    for i, cf in enumerate(cash_flows):
        n = i + 1 if first_period_discounted else i
        out += float(cf) / ((1.0 + float(rate)) ** n)
    return out


def expected_value(probability: float, magnitude: float) -> float:
    """P x magnitude, with the probability range enforced.

    A "probability" outside [0, 1] silently rescales a result, and a
    percentage passed where a fraction was expected inflates it 100-fold.
    """
    p = float(probability)
    if not 0.0 <= p <= 1.0:
        raise ValueError(f"probability {p} outside [0, 1]")
    return p * float(magnitude)


@dataclass(frozen=True)
class EconPathway:
    """One economically modeled pathway, from verified finding to reported value."""

    # ── identity and provenance of the finding ──
    finding_id: str
    """Stable reference to a canonical genomic finding. The economic layer
    consumes verified findings; it does not restate their genomic detail."""
    variant_identity: object | None = None          # core.variant_identity.VariantIdentity
    identity_status: str = "identity_unknown"
    source_variant_class: SourceVariantClass = SourceVariantClass.UNKNOWN
    source_callset: str = ""
    """Which callset the finding came from, e.g. "provider_small_variant_vcf"
    or "provider_sv_vcf". One specimen may have several, and a value must be
    traceable to the file that produced its evidence."""
    clinical_pathway_id: str = ""
    """The clinical consequence/action this finding maps to. Separate from
    `pathway_id`, which identifies the ECONOMIC benefit: several clinical
    routes can share one economic benefit, and that is exactly the overlap
    deduplication has to catch."""
    arm: EconArm = EconArm.INDIVIDUAL_HEALTH

    # ── the clinical claim ──
    disease: str = ""
    condition_id: str = ""
    intervention: str = ""
    comparator: str = ""
    target_population: str = ""
    eligibility: str = ""
    age_assumption: str = ""
    sex_assumption: str = ""

    # ── the model ──
    baseline_event_probability: float | None = None
    relative_effect: float | None = None
    absolute_risk_reduction: float | None = None
    uptake: float | None = None
    adherence: float | None = None
    cost_intervention: Money | None = None
    cost_comparator: Money | None = None
    downstream_costs: Money | None = None
    costs_avoided: Money | None = None
    qaly_intervention: float | None = None
    qaly_comparator: float | None = None
    life_years: float | None = None
    time_horizon_years: float | None = None
    discount_rate: float = DEFAULT_DISCOUNT_RATE
    wtp_per_qaly: float = DEFAULT_WTP_PER_QALY

    # ── results ──
    expected_incremental_cost: float | None = None
    expected_incremental_qaly: float | None = None
    expected_nmb: float | None = None
    dominance_verdict: Dominance | None = None
    uncertainty: Uncertainty = field(default_factory=Uncertainty)

    # ── audit trail ──
    evidence_quality: EvidenceQuality = EvidenceQuality.EXPLORATORY
    """Retained for compatibility. New code should read `confidence`, which
    keeps the four axes apart instead of collapsing them."""
    confidence: ConfidenceProfile = field(default_factory=ConfidenceProfile)
    evidence: EvidenceRef | None = None
    """Reference to the upstream sequence evidence. None means the caller has
    not opted into evidence gating, so the gate does not apply -- migration is
    opt-in, exactly as `declared_coi_key` is."""
    source_ids: tuple[str, ...] = field(default_factory=tuple)
    assumptions: tuple[str, ...] = field(default_factory=tuple)
    model_version: str = ""
    pathway_id: str = ""
    """Canonical intervention/benefit identifier. Two pathways sharing one
    pathway_id are counting the same benefit, which is what makes overlap
    detectable rather than a matter of opinion."""
    status: EconStatus = EconStatus.ECON_MISSING_PARAMETER
    exclusion_reason: str = ""
    duplicate_of: str = ""

    @property
    def carries_value(self) -> bool:
        return self.status.carries_value and self.expected_nmb is not None

    def as_dict(self) -> dict:
        def _m(m):
            if m is None:
                return None
            return {"amount": m.amount, "base_year": m.base_year,
                    "currency": m.currency, "perspective": m.perspective,
                    "source_amount": m.source_amount,
                    "source_base_year": m.source_base_year}
        u = self.uncertainty
        return {
            "finding_id": self.finding_id,
            "identity_status": self.identity_status,
            "source_variant_class": self.source_variant_class.value,
            "source_callset": self.source_callset,
            "clinical_pathway_id": self.clinical_pathway_id,
            "arm": self.arm.value,
            "disease": self.disease, "condition_id": self.condition_id,
            "intervention": self.intervention, "comparator": self.comparator,
            "target_population": self.target_population,
            "eligibility": self.eligibility,
            "age_assumption": self.age_assumption,
            "sex_assumption": self.sex_assumption,
            "baseline_event_probability": self.baseline_event_probability,
            "relative_effect": self.relative_effect,
            "absolute_risk_reduction": self.absolute_risk_reduction,
            "uptake": self.uptake, "adherence": self.adherence,
            "cost_intervention": _m(self.cost_intervention),
            "cost_comparator": _m(self.cost_comparator),
            "downstream_costs": _m(self.downstream_costs),
            "costs_avoided": _m(self.costs_avoided),
            "expected_incremental_cost": self.expected_incremental_cost,
            "expected_incremental_qaly": self.expected_incremental_qaly,
            "expected_nmb": self.expected_nmb,
            "dominance": self.dominance_verdict.value if self.dominance_verdict else None,
            "life_years": self.life_years,
            "time_horizon_years": self.time_horizon_years,
            "discount_rate": self.discount_rate,
            "willingness_to_pay": self.wtp_per_qaly,
            "uncertainty": ({
                "n_simulations": u.n_simulations, "random_seed": u.random_seed,
                "mean_nmb": u.mean_nmb, "median_nmb": u.median_nmb,
                "ci_low": u.p2_5, "ci_high": u.p97_5,
                "probability_cost_effective": u.probability_cost_effective,
                "probability_cost_saving": u.probability_cost_saving,
                "independence_assumed": u.independence_assumed,
            } if u.available else None),
            "evidence_quality": self.evidence_quality.value,
            "confidence": self.confidence.as_dict(),
            "genomic_evidence": self.evidence.as_dict() if self.evidence else None,
            "source_ids": list(self.source_ids),
            "assumptions": list(self.assumptions),
            "model_version": self.model_version,
            "pathway_id": self.pathway_id,
            "model_status": self.status.value,
            "exclusion_reason": self.exclusion_reason,
            "duplicate_of": self.duplicate_of,
        }


# ── the identity gate ───────────────────────────────────────────────────────

# Only a fully verified genomic identity may carry economic value. These are
# the statuses from core.variant_identity.IdentityStatus that do NOT qualify.
_NON_VERIFIED_IDENTITY = frozenset({
    "identity_partial", "identity_unknown", "identity_conflict",
    "identity_retired",
})

_IDENTITY_REFUSAL = {
    "identity_partial":
        "the specific intended ALT is not established at this multiallelic "
        "site, so the value could belong to a different substitution",
    "identity_unknown":
        "no authoritative record establishes this variant's identity",
    "identity_conflict":
        "sources disagree on this variant's identity, or the stored tuple "
        "contradicts the assembly",
    "identity_retired":
        "this record was deliberately retired; no pathogenic allele exists at "
        "the locus or the named variant lives elsewhere",
}


#: The only identity state that may carry value. An ALLOWLIST, because the
#: denylist this replaces failed open on every shape it did not anticipate.
IDENTITY_PERMITS_VALUE = frozenset({"identity_verified"})


def normalise_identity_status(identity_status) -> str:
    """Fold an identity status to its canonical string, or "" if it is not
    one.

    The denylist took `str(x or "").lower()` and tested membership. Three
    shapes defeated it, all of them producing a modeled $99,000 NMB on a
    pathway that should have been refused:

      * `"identity_unknown "` -- a trailing space, never stripped;
      * any `IdentityStatus` member, because `str(enum)` is
        `"IdentityStatus.IDENTITY_CONFLICT"`, not the value. `EconPathway`
        is TYPED to hold that object, so the realistic input defeated the
        gate;
      * `None`, `""`, and any second vocabulary -- `"unknown"`,
        `"conflict"`, `"unverified"` -- none of which the four literals
        covered.

    Returning "" for anything unrecognized is what makes the allowlist
    fail closed: an unknown shape cannot accidentally name a permitted
    state.
    """
    if identity_status is None:
        return ""
    value = getattr(identity_status, "value", identity_status)
    if not isinstance(value, str):
        return ""
    return value.strip().lower()


def identity_permits_value(identity_status) -> bool:
    """The hard rule, in one place.

    Economics may be built and validated independently of genomics, but an
    unverified finding must not generate value. A pathway that cannot name
    which biological event it is pricing is not a conservative estimate of
    something -- it is a number about nothing.

    Affirmative: value requires a recognized, verified identity. Anything
    else -- unrecognized, malformed, absent, or a status this code has
    never heard of -- refuses.
    """
    return normalise_identity_status(identity_status) in IDENTITY_PERMITS_VALUE


def gate_on_identity(pathway: EconPathway) -> EconPathway:
    """Return the pathway, or a value-free copy explaining the refusal.

    Applied before any arithmetic runs, so an ineligible pathway never
    acquires numbers that a later stage might surface.
    """
    import dataclasses
    # Normalize the same way the gate does, so the refusal message names
    # the actual state rather than falling through to a generic string for
    # an enum or a whitespace-padded value.
    st = normalise_identity_status(pathway.identity_status)
    if identity_permits_value(st):
        return pathway
    return dataclasses.replace(
        pathway,
        expected_incremental_cost=None,
        expected_incremental_qaly=None,
        expected_nmb=None,
        dominance_verdict=None,
        uncertainty=Uncertainty(),
        status=EconStatus.ECON_IDENTITY_NOT_VERIFIED,
        exclusion_reason=(
            f"identity {st}: "
            f"{_IDENTITY_REFUSAL.get(st, 'identity not verified')}"),
    )


# ── the evidence gate ───────────────────────────────────────────────────────
#
# Economics asks ONE question of the sequence evidence: does the upstream
# verdict permit acting on this finding? It does not re-derive that verdict
# from depth and allele balance. `core.findings.assign_state` already reasons
# about caller capability, variant class and reference-block depth, and a
# second opinion computed in the economic layer would be a second source of
# truth about the genome.

_EVIDENCE_PERMITS_VALUE = frozenset({"positive"})

_EVIDENCE_REFUSAL = {
    "negative_with_adequate_evidence": (
        EconStatus.ECON_NO_FINDING_TO_VALUE,
        "the target was assessed and no alternate allele was found; there is "
        "no pathway to value, which is not the same as a pathway worth zero"),
    "insufficient_coverage": (
        EconStatus.ECON_EVIDENCE_NOT_ADEQUATE,
        "sequence depth at this target is below the threshold for a confident "
        "call"),
    "low_quality": (
        EconStatus.ECON_EVIDENCE_NOT_ADEQUATE,
        "the call exists but falls below the genotype-quality or FILTER "
        "threshold"),
    "unresolved": (
        EconStatus.ECON_EVIDENCE_NOT_ADEQUATE,
        "the locus was sequenced but this caller and variant class cannot "
        "support a confident result"),
    "unsupported_by_short_read": (
        EconStatus.ECON_EVIDENCE_NOT_ADEQUATE,
        "this biological question is not reliably resolvable from short-read "
        "data"),
    "not_tested": (
        EconStatus.ECON_EVIDENCE_NOT_ADEQUATE,
        "no sufficient evidence was available to assess this target; unknown, "
        "not zero"),
}


def evidence_permits_value(evidence_state: str) -> bool:
    """Whether an upstream evidence verdict supports an economic pathway."""
    return str(evidence_state or "").lower() in _EVIDENCE_PERMITS_VALUE


def gate_on_evidence(pathway: EconPathway) -> EconPathway:
    """Return the pathway, or a value-free copy naming the evidence refusal.

    Opt-in: a pathway with no `evidence` reference is returned untouched, so
    unmigrated routes keep working while migrated ones are gated.
    """
    import dataclasses
    ref = pathway.evidence
    if ref is None or not ref.evidence_state:
        return pathway
    st = ref.evidence_state.lower()
    if evidence_permits_value(st):
        return pathway
    status, why = _EVIDENCE_REFUSAL.get(
        st, (EconStatus.ECON_EVIDENCE_NOT_ADEQUATE,
             f"unrecognized evidence state {st!r}"))
    detail = f"evidence {st}: {why}"
    if ref.evidence_reason:
        detail += f" (upstream: {ref.evidence_reason[:160]})"
    return dataclasses.replace(
        pathway, expected_incremental_cost=None,
        expected_incremental_qaly=None, expected_nmb=None,
        dominance_verdict=None, uncertainty=Uncertainty(),
        status=status, exclusion_reason=detail)


def compute(pathway: EconPathway) -> EconPathway:
    """Fill in the canonical results, or say precisely what is missing.

    Fails closed on a missing input rather than substituting zero. A zero
    incremental cost and an unknown incremental cost produce the same NMB
    arithmetic and mean entirely different things, so the difference has to
    survive into the output.
    """
    import dataclasses
    gated = gate_on_identity(pathway)
    if gated.status is EconStatus.ECON_IDENTITY_NOT_VERIFIED:
        return gated

    # Identity first, then evidence. Knowing WHICH variant this is precedes
    # asking whether the read data supports it: an unidentified variant's
    # depth tells you nothing useful.
    gated = gate_on_evidence(gated)
    if gated.status in (EconStatus.ECON_EVIDENCE_NOT_ADEQUATE,
                        EconStatus.ECON_NO_FINDING_TO_VALUE):
        return gated

    missing = [n for n, v in (
        ("cost_intervention", gated.cost_intervention),
        ("cost_comparator", gated.cost_comparator),
        ("qaly_intervention", gated.qaly_intervention),
        ("qaly_comparator", gated.qaly_comparator),
    ) if v is None]
    if missing:
        return dataclasses.replace(
            gated, status=EconStatus.ECON_MISSING_PARAMETER,
            expected_incremental_cost=None, expected_incremental_qaly=None,
            expected_nmb=None,
            exclusion_reason=(
                "required input(s) absent: " + ", ".join(missing)
                + " -- not substituted with zero, because an unknown cost and "
                  "a zero cost imply different decisions"))

    ic = incremental_cost(gated.cost_intervention.amount,
                          gated.cost_comparator.amount)
    iq = incremental_qaly(gated.qaly_intervention, gated.qaly_comparator)
    nmb = net_monetary_benefit(iq, ic, gated.wtp_per_qaly)
    return dataclasses.replace(
        gated, expected_incremental_cost=ic, expected_incremental_qaly=iq,
        expected_nmb=nmb, dominance_verdict=dominance(ic, iq),
        status=EconStatus.ECON_MODELED)


# ══════════════════════════════════════════════════════════════════════════
# ECONOMIC ELIGIBILITY — resolved BEFORE any arithmetic
# ══════════════════════════════════════════════════════════════════════════
#
# The engine used to decide eligibility incidentally, as a side effect of
# where a record lived and what its display string happened to contain. Three
# measured consequences, all from the same cause:
#
#   * `_is_carrier_state()` excludes non-carrier states by matching a disease
#     string PREFIX against a hand-maintained tuple. That tuple has one entry.
#     Celiac is on it; PTPN22 R620W -- equally not a carrier state -- is not,
#     so it kept a carrier anchor and $3,705.
#   * a policy refusal was reversed by a substring scan of a display label.
#   * heterozygous and homozygous states produced byte-identical dollar
#     figures, because the cost anchor never consulted the genotype.
#
# Eligibility is now one object, resolved first, carrying its own reason. A
# caller cannot reach the arithmetic without one.

_IDENTITY_BLOCKS_VALUE = frozenset({
    "identity_partial", "identity_unknown", "identity_conflict",
    "identity_retired"})


@dataclass(frozen=True)
class EconEligibility:
    """Whether this finding may produce economic value, and if not, why not.

    Every gate is a declared field. Nothing is inferred from a module name, a
    table's membership, or a display string.
    """

    finding_id: str
    identity_status: str = "identity_unknown"
    evidence_state: str = ""
    clinical_state: ClinicalState = ClinicalState.UNCERTAIN
    actionability: Actionability = Actionability.NOT_ASSESSED
    parameter_fit: ParameterFit = ParameterFit.NOT_APPLICABLE
    specificity: PathwaySpecificity = PathwaySpecificity.UNSUPPORTED
    arm: EconArm = EconArm.INDIVIDUAL_HEALTH
    clinical_pathway_id: str = ""
    economic_pathway_id: str = ""
    coi_key: str | None = None
    parameter_set: str = ""
    zygosity: str = ""
    policy_exclusion: str = ""
    owner: PathwayOwner = PathwayOwner.NONE
    """Which route owns this pathway's economics."""
    evaluating_route: PathwayOwner = PathwayOwner.NONE
    """Which route is asking. When these disagree, the asking route may
    report the finding and may not value it -- that is the whole mechanism
    preventing one clinical decision from being counted twice."""
    clinically_actionable: bool = False
    methodology_authorized: bool = False
    """Explicit authorization to value a pathway from a disease-population or
    generic proxy parameter. Defaults False, so a proxy cannot be used by
    omission -- it has to be a decision somebody made and can be asked
    about."""
    canonical_benefit_id: str = ""
    """Identity of the clinical BENEFIT, used as the deduplication key. Built
    from declared identifiers so two detection routes describing one benefit
    collide even when they spell the genotype differently."""
    """Real clinical actionability, retained independently of eligibility so
    a finding owned elsewhere is still reported as actionable rather than
    disappearing into a not-eligible bucket."""

    def resolve(self) -> tuple[bool, EconStatus, str]:
        """(eligible, status, reason) -- the FIRST failing gate, in order.

        Ordered identity -> clinical state -> actionability -> parameters,
        which is the order in which a failure makes the later questions
        meaningless. An unidentified variant has no clinical state to assess;
        a state with no intervention has no parameters worth fitting.
        """
        if self.policy_exclusion:
            return (False, EconStatus.ECON_EXCLUDED_BY_POLICY,
                    self.policy_exclusion)

        # THE ALLOWLIST, ON THE PATH THAT ACTUALLY RUNS.
        #
        # `gate_on_identity` below was converted from a denylist to
        # `IDENTITY_PERMITS_VALUE` and its mutation is killed by tests. A
        # production trace then showed `gate_on_identity` is never called:
        # `econ.gateway.resolve_economic_pathway` and `pathway.compute` do
        # not execute on a real `analyze.py` run, and THIS method is the
        # identity gate production reaches. It was still a denylist, with
        # the identical defect the other fix was written for.
        #
        # Measured against `_IDENTITY_BLOCKS_VALUE`, eleven statuses booked
        # full value: `identity_unverified`, `identity_failed`,
        # `identity_ambiguous`, `identity_provisional`, `not_verified`,
        # `verified`, the empty string, two typos -- and
        # `'identity_conflict '`, the denied value with one trailing space,
        # which is the same whitespace hole by the same mechanism.
        #
        # Safe to flip, and that was measured too rather than assumed: a
        # real run calls this once and the only status it supplies is
        # `identity_conflict`, already refused. The default is
        # `identity_unknown`, also already refused. Nothing legitimate
        # changes answer; the unenumerated spellings stop passing.
        if not identity_permits_value(self.identity_status):
            st = normalise_identity_status(self.identity_status) or "unstated"
            return (False, EconStatus.ECON_IDENTITY_NOT_VERIFIED,
                    f"identity is {st}: the biological event this would value "
                    f"is not established")
        if self.clinical_state is ClinicalState.IDENTITY_BLOCKED:
            return (False, EconStatus.ECON_IDENTITY_NOT_VERIFIED,
                    "variant identity is unresolved, so no clinical state can "
                    "be assigned")

        if self.evidence_state and self.evidence_state not in _EVIDENCE_PERMITS_VALUE:
            return (False, EconStatus.ECON_EVIDENCE_NOT_ADEQUATE,
                    f"sequence evidence state {self.evidence_state!r} does not "
                    f"establish the genotype")

        if (self.evaluating_route is not PathwayOwner.NONE
                and self.owner is not PathwayOwner.NONE
                and self.owner is not self.evaluating_route):
            return (False, EconStatus.ECON_DUPLICATE_PATHWAY,
                    f"pathway is owned by the {self.owner.value!r} route; the "
                    f"{self.evaluating_route.value!r} route may report this "
                    f"finding but must not value it a second time")
        # NOTE ON ORDERING. An earlier version answered "no owner and no
        # parameter" HERE, before actionability. That preempted the more
        # specific reason: Factor V Leiden heterozygosity reported
        # ECON_MISSING_PARAMETER when the actual finding is that a guideline
        # recommends AGAINST intervening, and MEFV het and hom both reported
        # ECON_MISSING_PARAMETER, collapsing the very distinction this layer
        # exists to draw. The parameter question is now asked last, after
        # actionability has had its say.

        cs = self.clinical_state
        if self.arm is EconArm.INDIVIDUAL_HEALTH:
            if not cs.may_carry_individual_health_value:
                if cs is ClinicalState.SUSCEPTIBILITY_ALLELE:
                    return (False, EconStatus.ECON_NO_ACTIONABLE_PATHWAY,
                            "susceptibility allele: an association with a "
                            "disease is not a treatment effect, so the "
                            "disease's cost-of-illness may not be inherited "
                            "from it")
                if cs is ClinicalState.RECESSIVE_CARRIER:
                    return (False, EconStatus.ECON_NOT_ACTIONABLE,
                            "recessive carrier: the sequenced person is not "
                            "the patient, so affected-disease individual-"
                            "health economics do not apply; any value here is "
                            "reproductive and belongs to that arm")
                if cs is ClinicalState.COMPOUND_HET_CANDIDATE:
                    return (False, EconStatus.ECON_CONDITIONAL,
                            "two heterozygous findings in one gene with phase "
                            "unknown: neither an affected state nor two "
                            "independent carrier states")
                if cs is ClinicalState.MODIFIER_ALLELE:
                    return (False, EconStatus.ECON_NO_ACTIONABLE_PATHWAY,
                            "modifier allele: alters expression of another "
                            "finding rather than carrying its own pathway")
                return (False, EconStatus.ECON_NO_FINDING_TO_VALUE,
                        f"clinical state {cs.value} supports no "
                        f"individual-health pathway")
        elif self.arm is EconArm.REPRODUCTIVE:
            if not cs.may_carry_reproductive_value:
                return (False, EconStatus.ECON_NO_FINDING_TO_VALUE,
                        f"clinical state {cs.value} supports no reproductive "
                        f"pathway")

        act = self.actionability
        if not act.supports_value:
            if act is Actionability.GUIDELINE_RECOMMENDS_AGAINST:
                return (False, EconStatus.ECON_NOT_ACTIONABLE_AT_THIS_GENOTYPE,
                        "a guideline recommends AGAINST intervening on this "
                        "genotype; booking a benefit here inverts the "
                        "direction of the evidence")
            if act is Actionability.BELOW_ACTIONABILITY_THRESHOLD:
                return (False, EconStatus.ECON_NOT_ACTIONABLE_AT_THIS_GENOTYPE,
                        "the effect size at this genotype does not reach the "
                        "threshold at which management guidance changes, "
                        "though other genotypes in this gene may")
            if act is Actionability.CONDITIONAL_ON_CONTEXT:
                if self.parameter_fit in (ParameterFit.MISSING,
                                          ParameterFit.NOT_APPLICABLE):
                    return (False,
                            EconStatus.ECON_UNMODELED_PENDING_EVIDENCE,
                            "management changes only under a specific "
                            "trigger, and no applicable parameter exists for "
                            "that conditional pathway")
                return (False, EconStatus.ECON_CONDITIONAL,
                        "management changes only under a specific trigger, so "
                        "this is a conditional pathway rather than present "
                        "value")
            if act is Actionability.NO_KNOWN_INTERVENTION:
                return (False, EconStatus.ECON_NO_ACTIONABLE_PATHWAY,
                        "no intervention is known to change an outcome at "
                        "this genotype")
            return (False, EconStatus.ECON_NOT_ACTIONABLE,
                    f"actionability not established ({act.value})")

        fit = self.parameter_fit
        if not fit.supports_value_alone:
            if fit in (ParameterFit.DISEASE_POPULATION_PROXY,
                       ParameterFit.GENERIC_PROXY):
                if self.methodology_authorized:
                    return (True, EconStatus.ECON_CONDITIONAL,
                            "valued from a " + fit.value + " under explicit "
                            "methodology authorization")
                which = ("measured in people who already have the disease"
                         if fit is ParameterFit.DISEASE_POPULATION_PROXY
                         else "a generic constant carrying none of this "
                              "variant's biology")
                return (False, EconStatus.ECON_NEEDS_STATE_SPECIFIC_PATHWAY,
                        "the only available parameter is " + which
                        + "; valuing this genotype from it skips penetrance, "
                          "uptake and intervention effect in one step, and no "
                          "methodology authorization was given")
            if fit is ParameterFit.NOT_APPLICABLE:
                return (False, EconStatus.ECON_MISSING_PARAMETER,
                        "no economic parameter applies on this route")
            return (False, EconStatus.ECON_MISSING_PARAMETER,
                    "actionable and unmodeled: no applicable economic "
                    "parameter exists for this state")

        return (True, EconStatus.ECON_MODELED, "")

    @property
    def eligible(self) -> bool:
        return self.resolve()[0]

    @property
    def status(self) -> EconStatus:
        return self.resolve()[1]

    @property
    def reason(self) -> str:
        return self.resolve()[2]

    def as_dict(self) -> dict:
        ok, status, reason = self.resolve()
        return {"finding_id": self.finding_id,
                "eligible": ok,
                "econ_status": status.value,
                "exclusion_reason": reason,
                "identity_status": self.identity_status,
                "evidence_state": self.evidence_state,
                "clinical_state": self.clinical_state.value,
                "actionability": self.actionability.value,
                "parameter_fit": self.parameter_fit.value,
                "specificity": self.specificity.name,
                "arm": self.arm.value,
                "clinical_pathway_id": self.clinical_pathway_id,
                "economic_pathway_id": self.economic_pathway_id,
                "coi_key": self.coi_key,
                "parameter_set": self.parameter_set,
                "zygosity": self.zygosity,
                "owner": self.owner.value,
                "evaluating_route": self.evaluating_route.value,
                "clinically_actionable": self.clinically_actionable,
                "methodology_authorized": self.methodology_authorized,
                "canonical_benefit_id": self.canonical_benefit_id}


def gate_on_eligibility(pathway: EconPathway,
                        elig: EconEligibility) -> EconPathway:
    """Apply a resolved eligibility to a pathway before its arithmetic runs."""
    import dataclasses
    ok, status, reason = elig.resolve()
    if ok:
        return pathway
    return dataclasses.replace(
        pathway, status=status, exclusion_reason=reason,
        expected_incremental_cost=None, expected_incremental_qaly=None,
        expected_nmb=None, dominance_verdict=None)


def total_for_arm(pathways: list[EconPathway], arm: EconArm) -> dict:
    """Sum one arm, and only one arm.

    Deduplicates on `pathway_id` first: two pathways sharing an id are
    counting the same benefit, so the second is reported as a duplicate
    rather than added. Cross-arm totals are deliberately not offered by this
    function -- an aggregate spanning arms needs a stated methodology, not a
    convenience helper.
    """
    seen: dict[str, str] = {}
    counted, duplicates = [], []
    for p in pathways:
        if p.arm is not arm or not p.carries_value:
            continue
        key = p.pathway_id or p.finding_id
        if key in seen:
            duplicates.append((p.finding_id, seen[key]))
            continue
        seen[key] = p.finding_id
        counted.append(p)
    return {
        "arm": arm.value,
        "n_pathways": len(counted),
        "n_duplicates_suppressed": len(duplicates),
        "duplicates": duplicates,
        "total_nmb": sum(p.expected_nmb for p in counted),
        "total_incremental_qaly": sum(p.expected_incremental_qaly for p in counted),
        "total_incremental_cost": sum(p.expected_incremental_cost for p in counted),
        "wtp_per_qaly": counted[0].wtp_per_qaly if counted else DEFAULT_WTP_PER_QALY,
    }


# ─── Canonical economic eligibility ──────────────────────────────────────
#
# ONE predicate, consulted by every consumer that turns a finding into money.
#
# The defect this replaces: the extractor expressed "do not price this" by
# writing one of five `registry_basis` strings and zeroing `outcome_value`
# and `qaly_gain`. The value-of-information consumer tested exactly one of
# those five strings, and it never read the zeroed fields at all -- it
# recomputes averted cost from a cost-of-illness anchor and a relative-risk
# fallback. So four refusals silently contributed net monetary benefit built
# on parameters their own producer had declined to stand behind.
#
# Patching the fifth string would have left the sixth. The rule is that a
# refusal is a SEMANTIC STATE, and the set of states lives here, next to the
# enum that already says "every non-modeled state is distinct from zero".

#: ``registry_basis`` values that mean "this finding is not priced", mapped
#: to the ``EconStatus`` each one means. Adding a basis without adding it
#: here is now the visible mistake, because the round-trip test below
#: enumerates the extractor's own assignments.
NOT_PRICED_BASES: dict[str, EconStatus] = {
    "hypothetical": EconStatus.ECON_UNMODELED_PENDING_EVIDENCE,
    "signal-only": EconStatus.ECON_NOT_ACTIONABLE,
    "eligibility-refused": EconStatus.ECON_EXCLUDED_BY_POLICY,
    "not-valued-by-policy": EconStatus.ECON_EXCLUDED_BY_POLICY,
    "no-declared-anchor": EconStatus.ECON_MISSING_PARAMETER,
    "source-genre-mismatch": EconStatus.ECON_EVIDENCE_NOT_ADEQUATE,
    # A guideline says care does not change for this gene (the modeled
    # total's no-change table; audit round 9, P6).
    "guideline-no-change": EconStatus.ECON_EXCLUDED_BY_POLICY,
    # Distinct from source-genre-mismatch, and the distinction is the point.
    # There, the cited document is the wrong KIND of study to supply the
    # parameter. Here the audit demonstrated a defect in the quantity itself,
    # in one of two ways: tacrolimus was measured on its own mechanism and
    # found null (p=0.79), and CYP2D6's single registered value spans two
    # clinical decisions with different outcomes, so it denotes neither.
    # Both refute; "nobody has measured it" does NOT, and does not land here.
    "cea-refuted": EconStatus.ECON_EVIDENCE_NOT_ADEQUATE,
    # Declared by the producer, not assigned by the registry loop: the
    # action is guideline-directed and the inputs that would price it are
    # unsourced. A data gap, so MISSING_PARAMETER rather than a refusal on
    # evidence -- sourcing the named inputs would change it.
    "actionable-unvalued": EconStatus.ECON_MISSING_PARAMETER,
}

#: Human-readable reason per basis, for the unvalued ledger.
NOT_PRICED_REASONS: dict[str, str] = {
    "guideline-no-change": ("a guideline says care does not change for this "
                            "gene, so the finding is valued at no change in "
                            "care ($0)"),
    "hypothetical": ("hypothetical source panel: surfaced for visibility, "
                     "deliberately not priced"),
    "signal-only": ("signal-only finding: the producing module recommends no "
                    "clinical action, so no benefit is claimed"),
    "cea-refuted": ("a demonstrated evidence defect -- an effect measured "
                    "and not found, or a registered quantity that does not "
                    "denote one estimable thing -- so the value is withheld: "
                    "the finding, its genotype and its dosing guidance are "
                    "still reported"),
    "eligibility-refused": ("failed the economic-eligibility check for its "
                            "category"),
    "not-valued-by-policy": "not valued by policy",
    "no-declared-anchor": ("no declared cost-of-illness anchor for this "
                           "finding"),
    "actionable-unvalued": (
        "clinically actionable and not valued: the inputs that would price "
        "it are not sourced, so no figure is published -- which is not a "
        "figure of zero"),
    "source-genre-mismatch": (
        "the cited source does not estimate the quantity being spent: it "
        "reports no clinical outcome, or reports one for a different "
        "population or intervention, so it cannot carry an outcome value "
        "or a QALY gain"),
}

#: The only status that may carry a value.
ACTIVE_ECON_STATUSES: frozenset = frozenset({EconStatus.ECON_MODELED})

#: Refusal has TWO axes and collapsing them loses a real distinction.
#:
#:   1. may it carry value?      -- no, for every basis above
#:   2. may it appear at all?    -- depends, and deliberately so
#:
#: "hypothetical" says the whole source panel is not evidence, so a priced
#: row for it is misleading even at zero: it must not appear. "signal-only"
#: says the finding is real and worth reporting to the reader, and merely
#: carries no economic value -- suppressing it would hide a true finding.
#:
#: Bases listed here are withheld from the priced list entirely. Everything
#: else stays visible and is made economically INERT: its relative-risk
#: reduction, QALY gain and intervention cost are all forced to zero, so it
#: contributes no cost saving, no QALY, no life-year and no NMB while
#: remaining on the report.
SUPPRESSED_FROM_PRICED_LIST: frozenset = frozenset({"hypothetical"})


def refusal_is_suppressing(finding: dict) -> bool:
    """True when this refusal removes the row, not merely its value."""
    if not isinstance(finding, dict):
        return False
    return finding.get("registry_basis") in SUPPRESSED_FROM_PRICED_LIST


def economic_refusal(finding: dict) -> str | None:
    """The reason this finding must not be priced, or None if it may be.

    Reads SEMANTIC STATE, never display prose. Consulted before any consumer
    contributes cost savings, QALYs, life-years, NMB, cascade value or
    information value for a finding.
    """
    if not isinstance(finding, dict):
        return None
    existing = finding.get("not_valued_reason")
    if existing:
        return str(existing)
    basis = finding.get("registry_basis")
    if isinstance(basis, str) and basis in NOT_PRICED_BASES:
        return NOT_PRICED_REASONS[basis]
    # IDENTITY, WHERE THE ROW DECLARES ONE.
    #
    # This predicate is the gate the whole live economic path consults, and
    # it did not read identity at all: `economic_refusal({"identity_status":
    # "identity_conflict"})` returned None. The only reason that was not
    # already a leak is that the one producer emitting `identity_status`
    # also emits a non-modeled `econ_status`, which the clause below
    # catches. A producer emitting the first without the second would have
    # booked value on a conflicted identity.
    #
    # ABSENT IS NOT REFUSED, deliberately. Twenty of the twenty-one finding
    # producers in `health_economics` emit no identity field, and refusing
    # them here would zero essentially all booked value -- measured at 100%
    # of $2,850 and 1.50 QALYs on a PGx/APOE profile. That gap is real and
    # is reported as a count rather than closed by destroying the output;
    # see `identity_assertion_coverage` in the economics result. What this
    # clause fixes is narrower and free: a DECLARED non-permitted identity
    # can no longer be ignored. Measured before the change: 17 rows carried
    # one, 0 of them would newly refuse.
    declared_identity = finding.get("identity_status")
    if declared_identity not in (None, ""):
        if not identity_permits_value(declared_identity):
            st = normalise_identity_status(declared_identity) or "unstated"
            return (f"identity {st}: "
                    f"{_IDENTITY_REFUSAL.get(st, 'identity not verified')}")
    status = finding.get("econ_status")
    if status:
        value = getattr(status, "value", status)
        if value != EconStatus.ECON_MODELED.value:
            try:
                return f"economic status {EconStatus(value).value}"
            except ValueError:
                return f"economic status {value}"
    return None


def is_economically_eligible(finding: dict) -> bool:
    """True when this finding may contribute value. The inverse predicate."""
    return economic_refusal(finding) is None
