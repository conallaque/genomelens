# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Resolvers for the modalities that are not small variants.

Status: used by tests only; not on the production path (`validation/production_reachability.json`).

Each one exists because the small-variant model gives a WRONG answer here,
not merely an incomplete one:

  * MITOCHONDRIAL -- heteroplasmy is a fraction. Reading 0.62 as
    "heterozygous" discards the only number with clinical meaning, because
    most mtDNA disorders have a threshold effect and the tissue sampled is
    usually not the tissue affected.
  * REPEAT_EXPANSION -- the finding is a COUNT with a confidence interval,
    against a threshold. Short-read small-variant callers do not measure it,
    so the honest state is "not assessed", and a report must never say "no
    repeat expansion detected" on the strength of a VCF that could not have
    detected one.
  * POLYGENIC -- a percentile is not a finding. It becomes one only when an
    absolute risk crosses a threshold at which guidance changes. This is the
    easiest place in the whole system to manufacture value, so the gate is
    strict by construction.
  * NONCODING_REGULATORY -- a prediction is not evidence. Defaults assume
    prediction.

THE INVARIANT ALL FOUR SHARE: unsupported is not negative.
"""
from __future__ import annotations

from dataclasses import dataclass

from core.capabilities import CapabilityState as Support
from core.genomic_finding import (EvidenceStatus, MitochondrialPayload,
                                  Modality, NoncodingPayload,
                                  PolygenicPayload, Provenance,
                                  RepeatExpansionPayload,
                                  ResolvedGenomicFinding)


# ══════════════════════════════════════════════════════════════════════════
# MITOCHONDRIAL
# ══════════════════════════════════════════════════════════════════════════

@dataclass(frozen=True)
class MitoResolution:
    finding: ResolvedGenomicFinding | None
    heteroplasmy_fraction: float | None
    above_threshold: bool | None
    may_carry_value: bool
    reason: str
    tissue_caveat: str


def resolve_mito_variant(*, position: int | None, ref: str, alt: str,
                         heteroplasmy_fraction: float | None = None,
                         depth: int | None = None, tissue: str = "",
                         threshold_fraction: float | None = None,
                         actionable_management: str = "",
                         caller: str = "", callset: str = "",
                         detection: Support = Support.UNSUPPORTED
                         ) -> MitoResolution:
    """Resolve one mtDNA variant, keeping heteroplasmy a fraction throughout.

    `detection` defaults UNSUPPORTED because this pipeline has no validated
    mtDNA calling chain: `core/capabilities.py` already lists mitochondrial
    variants as UNSUPPORTED, and a resolver that quietly assumed otherwise
    would contradict it.
    """
    hf = heteroplasmy_fraction
    homoplasmic = None if hf is None else hf >= 0.95

    tissue_caveat = ""
    if hf is not None:
        tissue_caveat = (
            f"heteroplasmy measured in {tissue or 'an unspecified tissue'}; "
            f"mtDNA heteroplasmy varies between tissues and blood commonly "
            f"understates the level in muscle and brain, so this fraction "
            f"bounds neither the affected tissue nor the clinical severity")

    if detection is Support.UNSUPPORTED:
        evidence = EvidenceStatus.CALLER_CANNOT_ASSESS
        reason = ("no validated mitochondrial calling chain: heteroplasmy "
                  "quantification needs mtDNA-aware calling with NUMT "
                  "filtering, which this pipeline does not have")
    elif hf is None:
        evidence = EvidenceStatus.NOT_ASSESSED
        reason = ("no heteroplasmy fraction; an mtDNA variant without one is "
                  "not interpretable, and it must not be read as a diploid "
                  "dosage")
    elif depth is not None and depth < 1000:
        # mtDNA is high-copy, so a confident low-level heteroplasmy call needs
        # depth far beyond nuclear standards.
        evidence = EvidenceStatus.LOW_DEPTH
        reason = (f"depth {depth} is too low to quantify heteroplasmy "
                  f"reliably; low-level heteroplasmy needs deep mtDNA "
                  f"coverage")
    else:
        evidence = EvidenceStatus.POSITIVE
        reason = ""

    above = None
    if hf is not None and threshold_fraction is not None:
        above = hf >= threshold_fraction

    may_value = bool(
        evidence.permits_positive_claim and above and actionable_management)
    if not may_value and not reason:
        if not actionable_management:
            reason = ("no management change is declared for this variant, so "
                      "it is clinical information without economic value")
        elif above is False:
            reason = (f"heteroplasmy {hf} is below the stated threshold "
                      f"{threshold_fraction}, so the phenotype is not "
                      f"expected to be expressed")
        elif above is None:
            reason = ("no threshold declared for this variant; mtDNA "
                      "phenotypes are threshold effects and cannot be graded "
                      "without one")

    finding = ResolvedGenomicFinding(
        finding_id=f"mt:m.{position}{ref}>{alt}",
        modality=Modality.MITOCHONDRIAL, locus="chrM",
        identity_status=("identity_verified"
                         if detection is not Support.UNSUPPORTED
                         else "identity_unknown"),
        evidence_status=evidence,
        provenance=Provenance(source_callset=callset, caller=caller,
                              notes=tissue_caveat),
        payload=MitochondrialPayload(
            position=position, ref=ref, alt=alt, heteroplasmy_fraction=hf,
            depth=depth, homoplasmic=homoplasmic, tissue=tissue,
            threshold_fraction=threshold_fraction))
    return MitoResolution(finding, hf, above, may_value, reason, tissue_caveat)


# ══════════════════════════════════════════════════════════════════════════
# REPEAT EXPANSIONS
# ══════════════════════════════════════════════════════════════════════════

REPEAT_LOCI: dict[str, dict] = {
    # Thresholds are the widely cited clinical cut-offs; they are recorded so
    # the architecture is testable. Detection is UNSUPPORTED throughout,
    # because no repeat-expansion caller is wired in.
    "HTT": {"gene": "HTT", "motif": "CAG", "pathogenic": 40,
            "premutation": 36, "condition": "Huntington disease"},
    "FMR1": {"gene": "FMR1", "motif": "CGG", "pathogenic": 200,
             "premutation": 55, "condition": "Fragile X syndrome"},
    "DMPK": {"gene": "DMPK", "motif": "CTG", "pathogenic": 50,
             "premutation": 38, "condition": "Myotonic dystrophy type 1"},
    "FXN": {"gene": "FXN", "motif": "GAA", "pathogenic": 66,
            "premutation": None, "condition": "Friedreich ataxia"},
    "C9orf72": {"gene": "C9orf72", "motif": "GGGGCC", "pathogenic": 30,
                "premutation": None, "condition": "ALS / FTD"},
    "ATXN1": {"gene": "ATXN1", "motif": "CAG", "pathogenic": 39,
              "premutation": None, "condition": "Spinocerebellar ataxia 1"},
}


@dataclass(frozen=True)
class RepeatResolution:
    finding: ResolvedGenomicFinding | None
    may_report_absence: bool
    may_carry_value: bool
    reason: str


def resolve_repeat_locus(locus: str, *, repeat_count: int | None = None,
                         repeat_count_ci: tuple[int, int] | None = None,
                         caller: str = "", callset: str = "",
                         detection: Support = Support.UNSUPPORTED
                         ) -> RepeatResolution:
    """Resolve one repeat locus, and refuse to report an absence without a caller.

    `detection` defaults UNSUPPORTED. The consequence is the important part:
    `may_report_absence` is False, so a report cannot say "no expansion
    detected at HTT" when nothing capable of detecting one was ever run. A
    short-read small-variant VCF is silent at these loci by construction, and
    silence is not a negative.
    """
    spec = REPEAT_LOCI.get(locus)
    if spec is None:
        return RepeatResolution(
            None, False, False,
            f"no repeat-locus declaration for {locus!r}")

    if detection is Support.UNSUPPORTED:
        evidence = EvidenceStatus.CALLER_CANNOT_ASSESS
        reason = (f"no repeat-expansion caller is wired in, so the {locus} "
                  f"{spec['motif']} tract was not assessed. This is NOT a "
                  f"negative result: a short-read small-variant callset is "
                  f"silent at this locus whether or not an expansion is "
                  f"present")
    elif repeat_count is None:
        evidence = EvidenceStatus.NOT_ASSESSED
        reason = "no repeat count reported"
    else:
        evidence = EvidenceStatus.POSITIVE
        reason = ""

    expanded = None
    if repeat_count is not None and spec["pathogenic"] is not None:
        expanded = repeat_count >= spec["pathogenic"]
        if repeat_count_ci is not None and expanded:
            # A count whose interval straddles the threshold has not
            # established an expansion.
            lo, _hi = repeat_count_ci
            if lo < spec["pathogenic"]:
                expanded = None
                reason = (f"the estimated count {repeat_count} exceeds the "
                          f"threshold {spec['pathogenic']} and its confidence "
                          f"interval {repeat_count_ci} straddles it, so the "
                          f"expansion is not established")

    finding = ResolvedGenomicFinding(
        finding_id=f"repeat:{locus}",
        modality=Modality.REPEAT_EXPANSION, gene=spec["gene"], locus=locus,
        identity_status=("identity_verified"
                         if detection is not Support.UNSUPPORTED
                         else "identity_unknown"),
        evidence_status=evidence,
        provenance=Provenance(source_callset=callset, caller=caller,
                              notes=f"condition: {spec['condition']}"),
        payload=RepeatExpansionPayload(
            locus=locus, gene=spec["gene"], motif=spec["motif"],
            repeat_count=repeat_count, repeat_count_ci=repeat_count_ci,
            pathogenic_threshold=spec["pathogenic"],
            premutation_threshold=spec["premutation"], caller=caller))
    return RepeatResolution(
        finding, finding.may_report_absence, bool(expanded), reason)


# ══════════════════════════════════════════════════════════════════════════
# POLYGENIC
# ══════════════════════════════════════════════════════════════════════════

@dataclass(frozen=True)
class PrsResolution:
    finding: ResolvedGenomicFinding | None
    crosses_threshold: bool | None
    may_carry_value: bool
    reason: str


def resolve_prs(*, score_id: str, trait: str,
                percentile: float | None = None,
                raw_score: float | None = None,
                n_variants: int | None = None,
                n_variants_observed: int | None = None,
                absolute_risk: float | None = None,
                absolute_risk_horizon_years: int | None = None,
                decision_threshold: float | None = None,
                threshold_name: str = "",
                changed_intervention: str = "",
                ancestry_calibrated_for: str = "",
                sample_ancestry: str = "",
                validated: bool = False,
                callset: str = "") -> PrsResolution:
    """Resolve a polygenic score, and refuse value for a percentile alone.

    The rule, in order:

        elevated percentile alone                     -> $0
        + validated score                             -> still $0
        + ancestry-appropriate calibration            -> still $0
        + ABSOLUTE risk                               -> still $0
        + crosses a named clinical threshold          -> still $0
        + a changed intervention at that threshold    -> eligible

    Each step is a real requirement. A relative risk cannot be compared to a
    guideline threshold, and a score calibrated in one ancestry does not
    produce a valid absolute risk in another -- so the ancestry check is not
    box-ticking, it is what makes the absolute number mean anything.
    """
    reasons: list[str] = []
    if not validated:
        reasons.append("the score is not marked as externally validated")
    if not ancestry_calibrated_for:
        reasons.append("no ancestry calibration is declared")
    elif (sample_ancestry
          and sample_ancestry.lower() not in ancestry_calibrated_for.lower()):
        reasons.append(
            f"the score is calibrated for {ancestry_calibrated_for!r} and "
            f"this sample is {sample_ancestry!r}; a percentile from a "
            f"mismatched reference is not an absolute risk")
    if absolute_risk is None:
        reasons.append(
            "no absolute risk: a percentile or odds ratio cannot be compared "
            "to a clinical threshold")
    if decision_threshold is None or not threshold_name:
        reasons.append(
            "no named clinical decision threshold to test the risk against")
    if (n_variants and n_variants_observed is not None
            and n_variants_observed < 0.9 * n_variants):
        reasons.append(
            f"only {n_variants_observed} of {n_variants} score variants were "
            f"observed, so the score is incompletely computed")

    crosses = None
    if absolute_risk is not None and decision_threshold is not None:
        crosses = absolute_risk >= decision_threshold
        if not crosses:
            reasons.append(
                f"absolute risk {absolute_risk:.3f} does not reach the "
                f"{threshold_name} threshold {decision_threshold:.3f}")
    if not changed_intervention:
        reasons.append(
            "no intervention changes at this threshold; a risk estimate that "
            "changes no decision has no economic value however high it is")

    may_value = not reasons and bool(crosses)
    finding = ResolvedGenomicFinding(
        finding_id=f"prs:{score_id}",
        modality=Modality.POLYGENIC, locus=trait,
        identity_status="identity_verified" if validated else "identity_partial",
        evidence_status=(EvidenceStatus.POSITIVE if may_value
                         else EvidenceStatus.NOT_ASSESSED),
        provenance=Provenance(source_callset=callset,
                              curated_source=score_id,
                              notes="; ".join(reasons)),
        payload=PolygenicPayload(
            score_id=score_id, trait=trait, n_variants=n_variants,
            n_variants_observed=n_variants_observed, raw_score=raw_score,
            percentile=percentile,
            ancestry_calibrated_for=ancestry_calibrated_for,
            sample_ancestry=sample_ancestry, absolute_risk=absolute_risk,
            absolute_risk_horizon_years=absolute_risk_horizon_years,
            decision_threshold=decision_threshold,
            threshold_name=threshold_name, crosses_threshold=crosses))
    return PrsResolution(finding, crosses, may_value, "; ".join(reasons))


# ══════════════════════════════════════════════════════════════════════════
# NONCODING / REGULATORY
# ══════════════════════════════════════════════════════════════════════════

@dataclass(frozen=True)
class NoncodingResolution:
    finding: ResolvedGenomicFinding | None
    may_carry_value: bool
    reason: str


_ACCEPTED_SIGNIFICANCE = ("pathogenic", "likely pathogenic")


def resolve_noncoding(*, chrom: str, pos: int | None, ref: str, alt: str,
                      gene: str = "", consequence: str = "",
                      regulatory_element: str = "",
                      functional_evidence: str = "",
                      clinvar_significance: str = "",
                      predicted_only: bool = True,
                      callset: str = "") -> NoncodingResolution:
    """Resolve a noncoding variant, requiring variant-specific evidence.

    A predicted splice or regulatory consequence is not evidence. Spliceogenic
    predictions have high false-positive rates, and a regulatory annotation
    describes a genomic REGION rather than an effect in this person. So value
    requires either an authoritative pathogenic classification or stated
    experimental support -- never a prediction.
    """
    sig = (clinvar_significance or "").strip().lower()
    authoritative = any(s in sig for s in _ACCEPTED_SIGNIFICANCE) and (
        "conflicting" not in sig)
    experimental = bool(functional_evidence) and not predicted_only

    reasons: list[str] = []
    if not authoritative and not experimental:
        reasons.append(
            "no authoritative pathogenic classification and no experimental "
            "functional support; a predicted regulatory or splice consequence "
            "is not evidence of an effect in this person")
    if predicted_only and not authoritative:
        reasons.append("the only support is computational prediction")

    may_value = not reasons
    finding = ResolvedGenomicFinding(
        finding_id=f"nc:{chrom}:{pos}{ref}>{alt}",
        modality=Modality.NONCODING_REGULATORY, gene=gene,
        locus=f"{chrom}:{pos}",
        identity_status=("identity_verified" if authoritative
                         else "identity_partial"),
        evidence_status=(EvidenceStatus.POSITIVE if may_value
                         else EvidenceStatus.NOT_ASSESSED),
        provenance=Provenance(source_callset=callset,
                              identity_evidence=clinvar_significance,
                              notes="; ".join(reasons)),
        payload=NoncodingPayload(
            chrom=chrom, pos=pos, ref=ref, alt=alt, consequence=consequence,
            regulatory_element=regulatory_element,
            functional_evidence=functional_evidence,
            clinvar_significance=clinvar_significance,
            predicted_only=predicted_only))
    return NoncodingResolution(finding, may_value, "; ".join(reasons))
