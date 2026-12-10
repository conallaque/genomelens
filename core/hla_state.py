# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""HLA as a first-class modality, not an SNP with an unusual name.

WHY. An HLA result is an allele name at a locus -- `HLA-B*57:01` -- and the
things that decide whether it can be trusted are the typing METHOD and the
resolution, neither of which a SNP representation has anywhere to put. Two
consequences were live in this repository:

  * `risk/carrier.py` tags HLA-B*57:01 with `rs763035`, while `pgx/hla.py`
    tags the SAME allele with `rs2395029` (HCP5 G2735C, described there as a
    perfect tag). Two routes, two proxies, one allele -- and nothing recorded
    that either was a proxy at all, so a tag inherited the confidence of a
    direct type.
  * two HLA alleles in the panel (`A*31:01`, `B*15:02`) have NO tag SNP, so
    they are untypeable here. Without an explicit state for that, "not found"
    was indistinguishable from "not looked for".

THE VALUE RULE. Disease susceptibility does not create economic value.
HLA-B*27 raises ankylosing spondylitis risk and changes nothing about the care
of an asymptomatic person; HLA-B*57:01 contraindicates a specific drug. Those
are different kinds of finding and only the second monetizes.
"""
from __future__ import annotations

from dataclasses import dataclass
from enum import Enum

from core.capabilities import CapabilityState as Support
from core.genomic_finding import (EvidenceStatus, HlaPayload, Modality,
                                  Provenance, ResolvedGenomicFinding)


class HlaTypingMethod(Enum):
    """How the allele call was obtained. Confidence follows from this."""

    DIRECT = "direct"
    """Sequence-based typing of the HLA locus itself."""

    IMPUTED = "imputed"
    """Statistically inferred from a SNP panel with a reference panel. Better
    than a single tag and still an inference."""

    TAG_PROXY = "tag_proxy"
    """A single linked SNP standing in for the allele. Depends on population
    LD, so it can be near-perfect in one ancestry and poor in another."""

    UNTYPEABLE = "untypeable"
    """No mechanism available. Distinct from a negative result."""

    @property
    def supports_allele_level_claim(self) -> bool:
        return self in (HlaTypingMethod.DIRECT, HlaTypingMethod.IMPUTED)

    @property
    def identity_status(self) -> str:
        if self is HlaTypingMethod.DIRECT:
            return "identity_verified"
        if self is HlaTypingMethod.IMPUTED:
            return "identity_partial"
        if self is HlaTypingMethod.TAG_PROXY:
            return "identity_partial"
        return "identity_unknown"


class HlaCallState(Enum):
    """What is known about ONE allele question, kept apart from HOW it was asked.

    `HlaTypingMethod` records the method; this records the outcome. They are
    orthogonal and collapsing them loses the case that matters most: a
    DIRECT caller that ran and could not decide is not the same as a direct
    caller that ran and found nothing, and neither is the same as no caller.

    THE ASYMMETRY THIS ENCODES. A positive call is self-supporting -- finding
    B*57:01 means it is there. A NEGATIVE is not. "The caller did not report
    B*57:01" is only a clinical negative if the caller ran, had coverage,
    resolved to the field the question needs, and did not hit an ambiguity.
    Absent any one of those, the honest answer is "not established", and the
    FDA label for abacavir requires screening rather than an inference.
    """

    CALLED_PRESENT = "called_present"
    """A typing method reported the allele. Self-supporting."""

    CALLED_ABSENT_WITH_SUFFICIENT_EVIDENCE = "called_absent_sufficient"
    """A typing method ran, had adequate coverage and resolution, resolved
    the locus without ambiguity, and the allele is not among the calls. The
    ONLY state that may be reported as a clinical negative."""

    AMBIGUOUS = "ambiguous"
    """The locus resolved to a set of alleles that cannot be separated by
    the evidence -- a G-group or P-group, or two candidates the read data
    does not distinguish. Not a negative even when the allele in question is
    outside the set at one field and inside it at another."""

    INSUFFICIENT_COVERAGE = "insufficient_coverage"
    """The caller ran but the locus was under-covered. Silence here is a
    property of the data, not of the specimen."""

    CALLER_FAILURE = "caller_failure"
    """The caller was invoked and did not complete. Distinct from
    insufficient coverage, because the fix is different and because a
    failure that reads as a negative is the worst outcome in this enum."""

    PROXY_POSITIVE = "proxy_positive"
    """A tag SNP consistent with the allele. Carries the proxy's linkage
    disequilibrium, which is population-dependent -- this is evidence for
    the allele, not the allele."""

    PROXY_NEGATIVE = "proxy_negative"
    """A tag SNP not consistent with the allele. The WEAKEST state that
    looks like a negative, and the one most likely to be misread: LD decays
    across populations, so a proxy-negative in an ancestry where the tag was
    never validated carries almost nothing."""

    NOT_TESTED = "not_tested"
    """No mechanism was applied. Says nothing about the specimen."""

    @property
    def is_clinically_negative(self) -> bool:
        """Whether this state may be reported as "the allele is absent".

        Exactly one state qualifies. PROXY_NEGATIVE deliberately does not:
        a tag that has not been validated in the person's population is
        evidence about linkage, not about the allele, and the abacavir label
        asks for typing rather than inference.
        """
        return self is HlaCallState.CALLED_ABSENT_WITH_SUFFICIENT_EVIDENCE

    @property
    def is_positive_evidence(self) -> bool:
        """Whether this state is evidence the allele IS present. Both the
        direct call and the proxy qualify, at different strengths -- which
        is why `HlaTypingMethod` is carried alongside and not replaced."""
        return self in (HlaCallState.CALLED_PRESENT,
                        HlaCallState.PROXY_POSITIVE)

    @property
    def requires_confirmatory_typing(self) -> bool:
        """Whether acting clinically on this state needs a real HLA type
        first. Everything that is not a completed direct call does."""
        return self is not HlaCallState.CALLED_PRESENT


#: States a DIRECT caller can produce. A proxy cannot reach these, and a
#: direct caller cannot produce the proxy states -- enforced by
#: `state_is_consistent_with_method` rather than by convention.
_DIRECT_ONLY = frozenset({
    HlaCallState.CALLED_PRESENT,
    HlaCallState.CALLED_ABSENT_WITH_SUFFICIENT_EVIDENCE,
    HlaCallState.AMBIGUOUS,
    HlaCallState.INSUFFICIENT_COVERAGE,
    HlaCallState.CALLER_FAILURE,
})
_PROXY_ONLY = frozenset({
    HlaCallState.PROXY_POSITIVE, HlaCallState.PROXY_NEGATIVE,
})


def state_is_consistent_with_method(state: "HlaCallState",
                                    method: "HlaTypingMethod") -> bool:
    """Reject a state its method could not have produced.

    The failure this prevents is a direct call being SUPERSEDED by a proxy,
    or a proxy being recorded with a state that implies typing ran. When a
    direct call and a proxy both exist for the same allele, the direct call
    wins and the proxy is retained for provenance -- it is not a second,
    independent finding.
    """
    if state is HlaCallState.NOT_TESTED:
        return method is HlaTypingMethod.UNTYPEABLE or True
    if method is HlaTypingMethod.TAG_PROXY:
        return state in _PROXY_ONLY
    if method is HlaTypingMethod.DIRECT:
        return state in _DIRECT_ONLY
    if method is HlaTypingMethod.IMPUTED:
        # Imputation is an inference over a panel: it can be ambiguous or
        # uninformative, but it never "fails to cover" a locus the way a
        # read-based caller does.
        return state in (_DIRECT_ONLY - {HlaCallState.INSUFFICIENT_COVERAGE})
    return state is HlaCallState.NOT_TESTED


class HlaConsequence(Enum):
    """What the allele means clinically -- and whether that can be valued."""

    DRUG_CONTRAINDICATION = "drug_contraindication"
    """A positive result changes prescribing. The only category that reaches
    economics on its own."""

    DISEASE_SUSCEPTIBILITY = "disease_susceptibility"
    DISEASE_RULE_OUT = "disease_rule_out"
    """The NEGATIVE is the useful direction -- absence of DQ2.5/DQ8 makes
    celiac disease very unlikely. Which means it needs a typing method that
    may report absence."""

    TRANSPLANT_MATCHING = "transplant_matching"
    UNCERTAIN = "uncertain"

    @property
    def may_carry_individual_health_value(self) -> bool:
        return self is HlaConsequence.DRUG_CONTRAINDICATION


@dataclass(frozen=True)
class HlaAlleleCapability:
    allele: str
    consequence: HlaConsequence
    typing_method: HlaTypingMethod
    tag_rsids: tuple[str, ...] = ()
    ld_quality: str = ""
    ancestry_caveat: str = ""
    drug: str = ""
    owner_route: str = "hla"
    detection: Support = Support.PARTIAL
    notes: str = ""
    source: str = ""

    @property
    def may_report_absence(self) -> bool:
        """A tag may not assert the allele is absent unless LD is essentially
        complete in the tested population -- and even then not in an ancestry
        the tag was not validated in."""
        return self.typing_method.supports_allele_level_claim


HLA_CAPABILITY: dict[str, HlaAlleleCapability] = {
    "HLA-B*57:01": HlaAlleleCapability(
        "HLA-B*57:01", HlaConsequence.DRUG_CONTRAINDICATION,
        HlaTypingMethod.TAG_PROXY,
        tag_rsids=("rs2395029", "rs763035"),
        ld_quality="very high (r2>0.95) for rs2395029 in European ancestry",
        ancestry_caveat="tag LD is weaker outside European ancestry; a "
                        "negative tag is not a negative type",
        drug="abacavir", owner_route="pgx", detection=Support.PARTIAL,
        notes="TWO ROUTES TAG THIS ALLELE DIFFERENTLY. `pgx/hla.py` uses "
              "rs2395029 (HCP5), `risk/carrier.py` uses rs763035. Both are "
              "proxies for one allele, so they must resolve to ONE benefit "
              "and one of them is the better tag. Recorded here so the "
              "discrepancy is visible rather than latent.",
        source="FDA abacavir label; CPIC HLA-B*57:01 guideline"),
    "HLA-B*58:01": HlaAlleleCapability(
        "HLA-B*58:01", HlaConsequence.DRUG_CONTRAINDICATION,
        HlaTypingMethod.UNTYPEABLE, tag_rsids=(),
        drug="allopurinol", owner_route="pgx",
        detection=Support.UNSUPPORTED,
        notes="NO VALID TAG (2026-09-26). rs9263726 was stored as T, not "
              "an allele at the site, so it never fired; its real tag "
              "allele A is ~12.6% in Europeans against ~1% B*58:01, so it "
              "is an East Asian tag only. Reported as untypeable, never as "
              "absent: an allopurinol SCAR risk we did not look for must "
              "not read as one we excluded.",
        source="CPIC allopurinol guideline"),
    "HLA-A*31:01": HlaAlleleCapability(
        "HLA-A*31:01", HlaConsequence.DRUG_CONTRAINDICATION,
        HlaTypingMethod.UNTYPEABLE, tag_rsids=(),
        drug="carbamazepine", owner_route="pgx",
        detection=Support.UNSUPPORTED,
        notes="NO TAG AVAILABLE in this panel, so the allele cannot be "
              "called at all. Reported as untypeable, never as absent -- a "
              "carbamazepine DRESS risk that we did not look for must not "
              "read as one we excluded.",
        source="CPIC carbamazepine guideline"),
    "HLA-B*15:02": HlaAlleleCapability(
        "HLA-B*15:02", HlaConsequence.DRUG_CONTRAINDICATION,
        HlaTypingMethod.UNTYPEABLE, tag_rsids=(),
        drug="carbamazepine, oxcarbazepine", owner_route="pgx",
        detection=Support.UNSUPPORTED,
        notes="No tag in this panel. Carries the highest stakes of any "
              "untypeable entry here: B*15:02 with carbamazepine is "
              "associated with Stevens-Johnson syndrome / TEN, and the allele "
              "reaches 5-20% frequency in Han Chinese and Thai/Malay "
              "populations against <0.1% in European.",
        source="CPIC carbamazepine guideline; FDA label"),
    "HLA-B*27": HlaAlleleCapability(
        "HLA-B*27", HlaConsequence.DISEASE_SUSCEPTIBILITY,
        HlaTypingMethod.TAG_PROXY, tag_rsids=("rs4349859",),
        ld_quality="very high (r2>0.9) in European ancestry",
        owner_route="hla",
        notes="Susceptibility only. Axial spondyloarthritis is diagnosed "
              "clinically and radiographically; a positive tag in an "
              "asymptomatic person starts no treatment, so no "
              "individual-health value.",
        source="ASAS/EULAR axSpA recommendations"),
    "HLA-DQ2.5": HlaAlleleCapability(
        "HLA-DQ2.5", HlaConsequence.DISEASE_RULE_OUT,
        HlaTypingMethod.TAG_PROXY, tag_rsids=("rs2187668",),
        ld_quality="very high (described as a perfect tag)",
        owner_route="gut",
        notes="The clinically useful direction is the NEGATIVE, and a tag "
              "proxy may not report absence -- so the rule-out use is "
              "constrained by the typing method, not by the biology. Owned by "
              "`wellness/gut_health.py`.",
        source="Celiac disease guidance"),
    "HLA-DQ8": HlaAlleleCapability(
        "HLA-DQ8", HlaConsequence.DISEASE_RULE_OUT,
        HlaTypingMethod.TAG_PROXY, tag_rsids=("rs7454108",),
        ld_quality="very high", owner_route="gut",
        source="Celiac disease guidance"),
    "HLA-DRB1*15:01": HlaAlleleCapability(
        "HLA-DRB1*15:01", HlaConsequence.DISEASE_SUSCEPTIBILITY,
        HlaTypingMethod.TAG_PROXY, tag_rsids=("rs3135388",),
        ld_quality="very high (r2>0.95)", owner_route="hla",
        notes="Multiple sclerosis susceptibility; no management change "
              "follows in an asymptomatic person.",
        source="MS genetics literature"),
    "HLA-DQB1*06:02": HlaAlleleCapability(
        "HLA-DQB1*06:02", HlaConsequence.DISEASE_SUSCEPTIBILITY,
        HlaTypingMethod.TAG_PROXY, tag_rsids=("rs3104373",),
        ld_quality="moderate", owner_route="hla",
        notes="Narcolepsy type 1 is near-universally DQB1*06:02 positive, so "
              "the allele's diagnostic use is a rule-OUT in a symptomatic "
              "person -- not a prospective finding.",
        source="Narcolepsy diagnostic literature"),
    "HLA-C*06:02": HlaAlleleCapability(
        "HLA-C*06:02", HlaConsequence.DISEASE_SUSCEPTIBILITY,
        HlaTypingMethod.TAG_PROXY, tag_rsids=("rs10484554",),
        ld_quality="very high (r2>0.9)", owner_route="hla",
        source="Psoriasis genetics literature"),
    "HLA-B*51": HlaAlleleCapability(
        "HLA-B*51", HlaConsequence.DISEASE_SUSCEPTIBILITY,
        HlaTypingMethod.TAG_PROXY, tag_rsids=("rs116799036",),
        ld_quality="moderate", owner_route="hla",
        notes="Moderate LD only, so even the positive call is weak.",
        source="Behcet disease genetics literature"),
}


def canonical_hla_benefit_id(allele: str, drug: str = "") -> str:
    """One benefit id per (allele, drug), independent of typing method.

    THE CROSS-MODAL DEDUPLICATION POINT. A tag-SNP result and a direct type
    for HLA-B*57:01 both mean "do not prescribe abacavir" -- one clinical
    decision, one benefit. Keying on the typing method, the rsID or the
    module name would let the same avoided reaction be counted twice.
    """
    base = f"benefit:hla:{allele}"
    if not drug:
        return base
    # SLUGIFY THE DRUG, NOT THE ALLELE. `cap.drug` is a free-text label and
    # was interpolated raw, so a two-drug caption produced
    # `benefit:hla:HLA-B*15:02:carbamazepine, oxcarbazepine` -- an identifier
    # containing a comma and a space. Unparseable by anything that splits on
    # a delimiter, and worse, it moves if anyone rewords the caption, which
    # silently creates a second bucket for one clinical decision.
    #
    # The allele is deliberately left alone: `HLA-B*57:01` is a canonical
    # nomenclature string, not free text, and normalizing it would break the
    # id that `interpret/batching.py` and the transport layer already use.
    # Single-word drugs are unchanged by this, so `...:abacavir` is stable.
    return f"{base}:{_slug_drug(drug)}"


def _slug_drug(s: str) -> str:
    """Lowercase alphanumeric runs joined by underscores.

    Local rather than imported from `econ/pgx_pathways.py`: `core/` must not
    depend on `econ/`, and the rule is three lines.
    """
    out = "".join(c if c.isalnum() else "_" for c in s.lower())
    return "_".join(part for part in out.split("_") if part)


def resolve_hla_state(allele: str, *, present: bool | None = None,
                      typing_method: HlaTypingMethod | None = None,
                      second_allele: str = "", confidence: float | None = None,
                      resolution_fields: int | None = None,
                      caller: str = "", callset: str = "") -> dict:
    """Resolve one HLA allele call into the common finding representation."""
    cap = HLA_CAPABILITY.get(allele)
    if cap is None:
        return {"allele": allele, "finding": None, "capability": None,
                "reason": f"no HLA capability declaration for {allele!r}"}
    method = typing_method or cap.typing_method

    if method is HlaTypingMethod.UNTYPEABLE:
        evidence = EvidenceStatus.CALLER_CANNOT_ASSESS
    elif present is True:
        evidence = EvidenceStatus.POSITIVE
    elif present is False:
        # A tag may not assert absence; a direct type may.
        evidence = (EvidenceStatus.REFERENCE_ADEQUATE_DEPTH
                    if method.supports_allele_level_claim
                    else EvidenceStatus.CALLER_CANNOT_ASSESS)
    else:
        evidence = EvidenceStatus.NOT_ASSESSED

    finding = ResolvedGenomicFinding(
        finding_id=f"hla:{allele}",
        modality=Modality.HLA,
        gene=allele.split("*")[0].replace("HLA-", "HLA-"),
        locus=allele,
        identity_status=method.identity_status,
        evidence_status=evidence,
        provenance=Provenance(source_callset=callset, caller=caller,
                              curated_source="pgx.hla.HLA_TAGS",
                              identity_evidence=cap.source, notes=cap.notes),
        payload=HlaPayload(
            locus=allele.split("*")[0], allele=allele,
            second_allele=second_allele, typing_method=method.value,
            tag_rsids=cap.tag_rsids, confidence=confidence,
            resolution_fields=resolution_fields))

    return {"allele": allele, "finding": finding, "capability": cap,
            "typing_method": method.value,
            "consequence": cap.consequence.value,
            "owner_route": cap.owner_route,
            "drug": cap.drug,
            "canonical_benefit_id": canonical_hla_benefit_id(allele, cap.drug),
            "may_carry_value": cap.consequence.may_carry_individual_health_value,
            "may_report_absence": (evidence.permits_negative_claim),
            "ancestry_caveat": cap.ancestry_caveat,
            "reason": ""}


def capability_table() -> list[dict]:
    return [{
        "allele": c.allele,
        "consequence": c.consequence.value,
        "typing_method": c.typing_method.value,
        "detection": c.detection.value,
        "n_tags": len(c.tag_rsids),
        "drug": c.drug,
        "owner_route": c.owner_route,
        "may_report_absence": c.may_report_absence,
        "may_carry_value": c.consequence.may_carry_individual_health_value,
        "source": c.source,
    } for c in HLA_CAPABILITY.values()]
