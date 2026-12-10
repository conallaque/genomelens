"""Eligibility contract for public paired WGS + bloodwork validation samples.

A sample earns a place in this cohort only if the genome and the laboratory
results demonstrably belong to the SAME PERSON, and the source itself makes
both public. Nothing here infers a pairing: the identity link must come from
the publisher's own record, because the failure mode being guarded against is
assembling a fictional multimodal person out of unrelated public datasets.

That assembly is tempting and it is always wrong. A 1000 Genomes genome plus
NHANES bloodwork would exercise every code path in this repository and would
validate nothing, because no reconciliation between a genotype and a
phenotype means anything when they came from two different bodies. GIAB
HG002-4 are superb genomic benchmarks and are NOT eligible here for exactly
this reason -- there is no bloodwork from those individuals.

This module decides eligibility. It does not record expectations: no hormone
value, no genetic finding, and no "should" of any kind belongs in a manifest
produced from these rules. Provenance only.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from enum import Enum


class Eligibility(str, Enum):
    ELIGIBLE = "ELIGIBLE"
    INELIGIBLE_NOT_PUBLIC = "INELIGIBLE_NOT_PUBLIC"
    INELIGIBLE_PAIRING_UNVERIFIED = "INELIGIBLE_PAIRING_UNVERIFIED"
    INELIGIBLE_GENOME_TYPE = "INELIGIBLE_GENOME_TYPE"
    INELIGIBLE_LAB_PROVENANCE = "INELIGIBLE_LAB_PROVENANCE"
    INELIGIBLE_CONTROLLED_ACCESS = "INELIGIBLE_CONTROLLED_ACCESS"


#: Genome types this stage accepts. A SNP array is not a genome: it is a
#: few hundred thousand pre-selected sites, and a pathway that reports "no
#: variant found" from an array is reporting the array's design, not the
#: person. Low-pass/imputed callsets are excluded for the same reason.
ACCEPTED_GENOME_TYPES = frozenset({"WGS_VCF", "WGS_GVCF", "WGS_DERIVED_VCF"})

REJECTED_GENOME_TYPES = frozenset({
    "SNP_ARRAY", "23ANDME", "ANCESTRYDNA", "FTDNA", "MYHERITAGE",
    "IMPUTED", "LOW_PASS", "EXOME", "UNKNOWN",
})

#: Laboratory provenance. Only genuinely measured values validate a parser
#: against reality; a self-reported or derived number tests nothing the
#: synthetic fixtures do not already test.
ACCEPTED_LAB_PROVENANCE = frozenset({"measured"})


@dataclass(frozen=True)
class PublicPair:
    """One candidate public participant. Provenance fields only."""

    sample_id: str
    source: str
    participant_public_id: str = ""
    genome_type: str = "UNKNOWN"
    genome_build: str = ""
    genome_url: str = ""
    genome_filename: str = ""
    genome_sha256: str = ""
    genome_date: str = ""
    sequencing_type: str = ""
    lab_url: str = ""
    lab_filename: str = ""
    lab_format: str = ""
    lab_sha256: str = ""
    lab_date: str = ""
    lab_provenance: str = "unknown"
    measured_markers: tuple[str, ...] = field(default_factory=tuple)
    reference_intervals_available: bool = False
    units_available: bool = False
    public_access: bool = False
    controlled_access: bool = False
    license_statement: str = ""
    #: How the publisher links these two files to one person. Free text, but
    #: it must name the mechanism -- an account id, a participant id -- not a
    #: guess by whoever built the manifest.
    pairing_evidence: str = ""

    def evaluate(self) -> tuple[Eligibility, str]:
        """(verdict, reason). The FIRST failing gate, in declaration order."""
        if self.controlled_access:
            return (Eligibility.INELIGIBLE_CONTROLLED_ACCESS,
                    "requires formal research approval; document as a future "
                    "opportunity, it does not satisfy a reproducible stage")
        if not self.public_access:
            return (Eligibility.INELIGIBLE_NOT_PUBLIC,
                    "source does not explicitly make these files public")
        if not self.pairing_evidence:
            return (Eligibility.INELIGIBLE_PAIRING_UNVERIFIED,
                    "no explicit same-person link from the source")
        if self.genome_type not in ACCEPTED_GENOME_TYPES:
            return (Eligibility.INELIGIBLE_GENOME_TYPE,
                    f"genome type {self.genome_type!r} is not whole-genome "
                    f"sequencing")
        if self.lab_provenance not in ACCEPTED_LAB_PROVENANCE:
            return (Eligibility.INELIGIBLE_LAB_PROVENANCE,
                    f"lab provenance {self.lab_provenance!r} is not measured")
        if not self.measured_markers:
            return (Eligibility.INELIGIBLE_LAB_PROVENANCE,
                    "no measured laboratory markers found in the lab file")
        return (Eligibility.ELIGIBLE, "")

    @property
    def eligible(self) -> bool:
        return self.evaluate()[0] is Eligibility.ELIGIBLE


def manifest_entry(pair: PublicPair) -> dict:
    """Provenance record. Deliberately carries no expected results."""
    verdict, reason = pair.evaluate()
    return {
        "sample_id": pair.sample_id,
        "source": pair.source,
        "participant_public_id": pair.participant_public_id,
        "genome": {
            "type": pair.genome_type,
            "build": pair.genome_build,
            "filename": pair.genome_filename,
            "sha256": pair.genome_sha256,
            "source_url": pair.genome_url,
            "sequencing_type": pair.sequencing_type,
            "date": pair.genome_date,
        },
        "bloodwork": {
            "format": pair.lab_format,
            "filename": pair.lab_filename,
            "sha256": pair.lab_sha256,
            "source_url": pair.lab_url,
            "provenance": pair.lab_provenance,
            "measured_markers": list(pair.measured_markers),
            "reference_intervals_available": pair.reference_intervals_available,
            "units_available": pair.units_available,
            "date": pair.lab_date,
        },
        "same_person_pair_verified": bool(pair.pairing_evidence),
        "pairing_evidence": pair.pairing_evidence,
        "public_access": pair.public_access,
        "license_statement": pair.license_statement,
        "eligibility": verdict.value,
        "eligibility_reason": reason,
    }
