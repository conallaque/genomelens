# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The single structured payload behind both the JSON and the HTML.

Status: used by validation scripts only; not on the production path (`validation/production_reachability.json`).

PARITY IS STRUCTURAL, NOT TESTED-FOR. The HTML renderer takes this payload
as its only argument, so it cannot introduce a finding the JSON lacks: it
has no other source to invent one from. Suppression is the remaining
risk, and every suppression must be declared in ``SUPPRESSED_IN_HTML``
with a reason, which the parity test reads.

WHAT PARTIALLY_CONCORDANT MEANS, AND DOES NOT. It means only: the observed
phenotype does not contradict the verified expected direction under the
reconciliation rule. It does NOT mean a genetic effect was demonstrated in
this person. A variant worth tens of ng/dL against a reference interval
hundreds of ng/dL wide cannot be shown to have moved an individual value,
and a single measurement cannot say where that person would have sat
without the allele. The distinction is carried in the payload as
``interpretation_limit`` so neither renderer can drop it.
"""
from __future__ import annotations

STATE_MEANING = {
    "CONCORDANT": ("The measured value lies on the side of the reference "
                   "interval the genotype predicts. Consistency, not "
                   "causation."),
    "PARTIALLY_CONCORDANT": (
        "The observed phenotype does not contradict the expected direction. "
        "This is NOT evidence that the genotype produced this person's "
        "value: a single measurement cannot say where the value would have "
        "sat without the allele, and these effect sizes are small relative "
        "to the width of the reference interval."),
    "DISCORDANT": ("The measured value lies opposite to the predicted "
                   "direction. The measurement is the fact; the genotype is "
                   "at most an explanation."),
    "UNRESOLVED": ("The phenotype this genotype acts on was not measured. "
                   "Nothing follows either way."),
    "INSUFFICIENT_EVIDENCE": (
        "The genotype could not be established, or the person carries zero "
        "copies of the effect allele, so the variant makes no prediction "
        "for this genome."),
}

#: Payload keys the HTML deliberately does not render, each with a reason.
#: The parity test treats anything NOT listed here as a parity failure.
SUPPRESSED_IN_HTML: dict[str, str] = {
    "source_file": "provenance detail; shown in the JSON, not the report",
    "source_page": "provenance detail; shown in the JSON, not the report",
    "parser_confidence": "internal parser diagnostic",
    "sample_id": "rendered in the report header, not in the finding rows",
}


def build_payload(*, sample_id, markers, genotypes, reconciliation,
                  phenoage, subject_sex=None, limitations=()) -> dict:
    """The one structure both renderers read."""
    return {
        "sample_id": sample_id,
        "subject_sex": subject_sex or "not recorded",
        "measured_markers": [
            {"canonical_id": cid, "original_label": m.original_label,
             "value": m.value, "unit": m.unit,
             "reference_low": m.reference_low,
             "reference_high": m.reference_high,
             "provenance": m.provenance.value,
             "abnormal": _abnormal(m),
             "source_file": m.source_file, "source_page": m.source_page,
             "parser_confidence": m.parser_confidence}
            for cid, m in sorted(markers.items())],
        "genotypes": [
            {"rsid": rsid,
             "build": g.get("build", ""),
             "coordinate": g.get("coordinate", ""),
             "ref": g.get("ref", ""), "alt": g.get("alt", ""),
             "zygosity": g.get("zygosity", g.get("status", "")),
             "effect_allele_dose": g.get("effect_allele_dose"),
             "evidence": g.get("evidence", ""),
             "dosage_ambiguous": bool(g.get("dosage_ambiguous")),
             "refusal_reason": g.get("reason", "")}
            for rsid, g in sorted(genotypes.items())],
        "reconciliation": [
            {"rsid": r["rsid"], "trait": r["trait"], "state": r["state"],
             "reason": r.get("reason", ""),
             "effect_allele": r.get("effect_allele", ""),
             "expected_direction": r.get("expected_direction", ""),
             "evidence_tier": r.get("tier", ""),
             "sex_applicability": r.get("sex", r.get("studied_sex", "")),
             "state_meaning": STATE_MEANING.get(r["state"], ""),
             "interpretation_limit": _limit(r["state"])}
            for r in reconciliation],
        "phenoage": {
            "status": phenoage.get("status"),
            "missing_inputs": list(phenoage.get("missing_inputs") or []),
            "phenotypic_age": phenoage.get("phenotypic_age"),
            "age_acceleration": phenoage.get("age_acceleration"),
            "synthetic_inputs": list(phenoage.get("synthetic_inputs") or []),
        },
        "missing_measurements": sorted(
            {r["trait"] for r in reconciliation if r["state"] == "UNRESOLVED"}),
        "refusals": [
            {"rsid": r["rsid"], "trait": r["trait"], "reason": r.get("reason", "")}
            for r in reconciliation if r["state"] == "INSUFFICIENT_EVIDENCE"],
        "limitations": list(limitations),
    }


def _abnormal(m) -> str:
    if m.value is None or m.reference_low is None or m.reference_high is None:
        return "unknown"
    if m.value < m.reference_low:
        return "below_reference"
    if m.value > m.reference_high:
        return "above_reference"
    return "within_reference"


def _limit(state: str) -> str:
    if state in ("CONCORDANT", "PARTIALLY_CONCORDANT"):
        return ("consistency with a direction, NOT a demonstrated genetic "
                "effect in this person")
    return ""
