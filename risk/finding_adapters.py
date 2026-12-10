# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Production routes -> `ResolvedGenomicFinding`.

Status: used by tools only; not on the production path (`validation/production_reachability.json`).

Layer: risk. Moved from `core/` on 2026-11-15 because it reads `risk.carrier_clinical`; `core.finding_adapters` is an alias.

Once a finding has passed through here, nothing downstream needs to know
whether the signal came from `carrier.py`, `pgx`, `hla`, `clinical_variants`
or `gut`. That is the point: the economic gateway sees one shape, so it can
apply one set of rules, and a modality cannot acquire its own loopholes by
arriving in its own format.

Source-route provenance is PRESERVED, in `Provenance.curated_source`. Losing
it would be its own defect -- the reconciliation work depended on knowing
which table an assertion came from, and "two tables give two answers, and
which runs depends on the code path" is a defect class this repository has
already paid for.

WHAT AN ADAPTER MAY NOT DO. It may not upgrade identity or evidence. An
adapter that quietly wrote `identity_verified` because its own table looked
tidy would defeat the gate it feeds.
"""
from __future__ import annotations

from core.genomic_finding import (CompoundGeneStatePayload, EvidenceStatus,
                                  Modality, Provenance,
                                  ResolvedGenomicFinding, SmallVariantPayload)

# How the carrier route's evidence states map onto the canonical vocabulary.
# `positive` is the only one that permits a positive claim, and the mapping is
# explicit so a new upstream state cannot silently become POSITIVE.
_EVIDENCE_MAP = {
    "positive": EvidenceStatus.POSITIVE,
    "reference_adequate_depth": EvidenceStatus.REFERENCE_ADEQUATE_DEPTH,
    "reference_low_depth": EvidenceStatus.LOW_DEPTH,
    "low_depth": EvidenceStatus.LOW_DEPTH,
    "not_in_callset": EvidenceStatus.NOT_IN_CALLSET,
    "caller_capability": EvidenceStatus.CALLER_CANNOT_ASSESS,
    "caller_cannot_assess": EvidenceStatus.CALLER_CANNOT_ASSESS,
}


def _evidence_for(record: dict) -> EvidenceStatus:
    """Derive an evidence state, defaulting on the side of not claiming.

    A carrier record with a dosage but no evidence reader is a genotype from
    the input file: POSITIVE for the purpose of "this allele was seen", which
    is what the dosage means. Anything unrecognized becomes NOT_ASSESSED
    rather than POSITIVE.
    """
    raw = str(record.get("evidence_state") or "").strip().lower()
    if raw:
        return _EVIDENCE_MAP.get(raw, EvidenceStatus.NOT_ASSESSED)
    dose = record.get("dosage")
    if dose is None:
        return EvidenceStatus.NOT_ASSESSED
    if dose >= 1:
        return EvidenceStatus.POSITIVE
    return EvidenceStatus.REFERENCE_ADEQUATE_DEPTH


def from_carrier_record(record: dict, *, context_index: int = 0
                        ) -> ResolvedGenomicFinding:
    """One carrier record and one of its clinical contexts.

    `context_index` selects among the contexts a dual-role variant carries:
    GBA N370S produces a Gaucher finding and a Parkinson's finding from one
    observation, and they must not be merged.
    """
    ctxs = record.get("clinical_contexts") or []
    ctx = ctxs[context_index] if context_index < len(ctxs) else {}
    rsid = str(record.get("rsid") or "")
    canonical = ctx.get("canonical_variant_id") or rsid
    return ResolvedGenomicFinding(
        finding_id=f"sv:{canonical}" if False else f"small:{canonical}",
        modality=Modality.SMALL_VARIANT,
        gene=str(record.get("gene") or ""),
        locus=canonical,
        identity_status=str(ctx.get("identity_status")
                            or record.get("identity_status")
                            or "identity_unknown"),
        evidence_status=_evidence_for(record),
        clinical_contexts=tuple(
            c.get("context_id", "") for c in ctxs if c.get("context_id")),
        superseded_by=str(ctx.get("superseded_by")
                          or record.get("superseded_by") or ""),
        provenance=Provenance(
            source_callset=str(record.get("source_callset") or ""),
            caller=str(record.get("caller") or ""),
            curated_source="risk.carrier.CARRIER_VARIANTS",
            identity_evidence="risk.carrier_clinical declaration",
            notes=str(record.get("reason") or "")),
        payload=SmallVariantPayload(
            rsid=rsid, genotype=str(record.get("genotype") or ""),
            allele_count=record.get("dosage"),
            ploidy=record.get("ploidy")))


def from_compound_state(compound: dict) -> ResolvedGenomicFinding:
    """A gene-level compound genotype as a finding in its own right.

    Identity is the WEAKEST of its contributors, not the strongest: a compound
    state built partly on an unverified allele is not verified. Taking the
    best would let one good allele launder a bad one.
    """
    from risk.carrier_clinical import BIOLOGICAL_VARIANTS
    rank = {"identity_verified": 0, "identity_partial": 1,
            "identity_conflict": 2, "identity_unknown": 3}
    statuses = [BIOLOGICAL_VARIANTS[c].identity_status
                for c in compound.get("canonical_variant_ids", ())
                if c in BIOLOGICAL_VARIANTS]
    weakest = max(statuses, key=lambda s: rank.get(s, 9)) if statuses \
        else "identity_unknown"
    return ResolvedGenomicFinding(
        finding_id=f"compound:{compound.get('gene')}:"
                   + "+".join(compound.get("canonical_variant_ids", ())),
        modality=Modality.COMPOUND_GENE_STATE,
        gene=str(compound.get("gene") or ""),
        locus=str(compound.get("gene") or ""),
        identity_status=weakest,
        evidence_status=EvidenceStatus.POSITIVE,
        clinical_contexts=tuple(compound.get("contributing_context_ids", ())),
        provenance=Provenance(
            curated_source="risk.carrier_clinical.resolve_sample",
            identity_evidence=f"weakest contributing identity: {weakest}",
            notes=str(compound.get("basis") or "")),
        payload=CompoundGeneStatePayload(
            gene=str(compound.get("gene") or ""),
            label=str(compound.get("label") or ""),
            contributing_finding_ids=tuple(
                compound.get("contributing_context_ids", ())),
            contributing_canonical_ids=tuple(
                compound.get("canonical_variant_ids", ())),
            total_pathogenic_alleles=compound.get("total_pathogenic_alleles"),
            phase_known=bool(compound.get("phase_known"))))


def from_carrier_result(carrier_result: dict) -> list[ResolvedGenomicFinding]:
    """Every canonical finding a carrier analysis produces.

    One finding per (record, clinical context), plus one per compound state.
    """
    out: list[ResolvedGenomicFinding] = []
    for bucket in ("affected", "carriers"):
        for rec in (carrier_result.get(bucket) or []):
            ctxs = rec.get("clinical_contexts") or []
            for i in range(max(1, len(ctxs))):
                out.append(from_carrier_record(rec, context_index=i))
    for comp in (carrier_result.get("compound_states") or []):
        out.append(from_compound_state(comp))
    return out
