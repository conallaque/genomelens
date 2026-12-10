# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""What a panel ASKED for, versus what the genome could answer.

THE BUG THIS EXISTS TO FIX. A 30x WGS run reported "QC: Excellent,
callability 100%" while Y-DNA resolution degraded, mtDNA collapsed toward the
reference haplogroup, ABO went inconclusive and whole exploratory panels said
"Not tested on this chip". Every one of those is the same arithmetic mistake:

    callable_fraction = rows_found / rows_found   ==   100%

The denominator was what the file happened to contain, not what the panel
asked for. In a block-compressed WGS VCF the explicit rows are mostly the
NON-REFERENCE subset, so scoring only those is an ascertainment filter wearing
a coverage statistic's clothes.

THE DENOMINATOR IS THE REQUESTED LOCUS SET. Always. A locus the panel wanted
and could not resolve is a gap, and it must be counted as one whether the
reason is no coverage, low quality, a missing coordinate, or a panel that
never defined a variant in the first place.

THOSE REASONS ARE NOT INTERCHANGEABLE, which is why `Unresolved` is typed:

  NO_COORDINATE        this repository has no chrom/pos for the rsID, so a
                       reference block cannot be addressed at all. Measured:
                       348 of 486 requested rsIDs. NOT a sequencing failure
                       and NOT fixable in code -- it needs a coordinate
                       table.
  PANEL_DEFINES_NO_LOCUS  the panel row names a gene and no variant. Not a
                       coverage failure either; it is a panel-definition gap.
  NO_COVERAGE          addressed, and the genome has nothing there.
  LOW_QUALITY          covered below the depth/quality floor.
  BUILD_MISMATCH / REF_MISMATCH / UNSUPPORTED_MULTIALLELIC -- the locus was
                       addressed and the evidence disagreed with the request.

Reporting all of those as one number is how "100% callable" and "not tested"
coexisted in the same report.
"""
from __future__ import annotations

import enum
from dataclasses import dataclass, field


class Resolution(enum.Enum):
    """How one requested locus was answered."""

    EXPLICIT_VARIANT = "explicit_variant"
    EXPLICIT_HOM_REF = "explicit_hom_ref"
    REFERENCE_BLOCK_HOM_REF = "reference_block_hom_ref"
    #: hom-reference established by an attached callable-region mask (`--callable-regions`), the producer's own confident regions, kept apart from a block because the
    #: evidence has a different author (core.locus_resolution.MASK_CONFIDENT_HOM_REF). Counted as answered: the readers type a genotype from it, so a locus they print a
    #: genotype for must not be counted as missing (Lane C's rc26 audit, 2026-12-02: HG006, NA12877 and NA12878 printed ABO genotypes the coverage tile counted missing).
    MASK_CONFIDENT_HOM_REF = "mask_confident_hom_ref"
    NO_COVERAGE = "no_coverage"
    LOW_QUALITY = "low_quality"
    AMBIGUOUS = "ambiguous"
    BUILD_MISMATCH = "build_mismatch"
    REF_MISMATCH = "ref_mismatch"
    UNSUPPORTED_MULTIALLELIC = "unsupported_multiallelic"
    NO_COORDINATE = "no_coordinate"
    PANEL_DEFINES_NO_LOCUS = "panel_defines_no_locus"

    @property
    def is_called(self) -> bool:
        """A genotype was established. Hom-ref counts — that is the whole
        point of block resolution."""
        return self in (Resolution.EXPLICIT_VARIANT,
                        Resolution.EXPLICIT_HOM_REF,
                        Resolution.REFERENCE_BLOCK_HOM_REF,
                        Resolution.MASK_CONFIDENT_HOM_REF)

    @property
    def is_sequencing_gap(self) -> bool:
        """True only when the genome failed to answer an addressable
        question. A missing coordinate or an undefined panel locus is OUR
        gap, not the sequencing's, and calling it a coverage failure
        misdirects the reader."""
        return self in (Resolution.NO_COVERAGE, Resolution.LOW_QUALITY,
                        Resolution.AMBIGUOUS)

    @property
    def is_our_gap(self) -> bool:
        return self in (Resolution.NO_COORDINATE,
                        Resolution.PANEL_DEFINES_NO_LOCUS)


#: Source-aware phrasing. "Not tested on this chip" is TRUE for an array and
#: FALSE for WGS, and saying it of a 30x genome tells the reader the opposite
#: of what happened.
_PHRASE = {
    ("array", Resolution.EXPLICIT_VARIANT): "Typed on this array",
    ("array", Resolution.EXPLICIT_HOM_REF): "Typed on this array",
    ("array", Resolution.NO_COVERAGE): "Not tested on this chip",
    ("array", Resolution.NO_COORDINATE): "Not tested on this chip",
    ("wgs", Resolution.EXPLICIT_VARIANT): "Resolved by explicit WGS record",
    ("wgs", Resolution.EXPLICIT_HOM_REF):
        "Resolved homozygous-reference by explicit WGS record",
    ("wgs", Resolution.REFERENCE_BLOCK_HOM_REF):
        "Resolved homozygous-reference by reference block",
    ("wgs", Resolution.MASK_CONFIDENT_HOM_REF):
        "Resolved homozygous-reference inside the callset's confident regions",
    ("wgs", Resolution.NO_COVERAGE): "Not callable in this WGS dataset",
    ("wgs", Resolution.LOW_QUALITY):
        "Covered below the quality floor in this WGS dataset",
    ("wgs", Resolution.AMBIGUOUS): "Unresolved in this WGS dataset",
    ("wgs", Resolution.NO_COORDINATE):
        "No coordinate available for this marker, so no reference block "
        "could be addressed — a reference-data gap, not a sequencing gap",
    ("wgs", Resolution.PANEL_DEFINES_NO_LOCUS):
        "No specific variant defined for this panel",
    ("wgs", Resolution.BUILD_MISMATCH): "Genome build mismatch at this locus",
    ("wgs", Resolution.REF_MISMATCH):
        "Reference allele disagrees with the expected base",
    ("wgs", Resolution.UNSUPPORTED_MULTIALLELIC):
        "Multiallelic site not representable in this panel's format",
}


def phrase(resolution: Resolution, source_type: str) -> str:
    """The user-visible sentence for one resolution, source-aware."""
    st = "array" if str(source_type).lower().startswith(
        ("array", "chip", "23andme", "ancestry")) else "wgs"
    key = (st, resolution)
    if key in _PHRASE:
        return _PHRASE[key]
    generic = _PHRASE.get(("wgs", resolution))
    if generic and st == "array":
        # Never fall back to chip wording for a state an array cannot be in.
        return generic
    return generic or resolution.value.replace("_", " ")


@dataclass(frozen=True)
class LocusOutcome:
    locus_id: str
    resolution: Resolution
    genotype: str | None = None
    source_record_type: str = ""
    detail: str = ""

    def as_dict(self, source_type: str = "wgs") -> dict:
        return {"locus": self.locus_id,
                "resolution": self.resolution.value,
                "genotype": self.genotype,
                "called": self.resolution.is_called,
                "source_record_type": self.source_record_type,
                "status": phrase(self.resolution, source_type),
                "detail": self.detail}


@dataclass(frozen=True)
class PanelCoverage:
    """One panel's requested-versus-answered accounting."""

    panel_name: str
    source_type: str = "wgs"
    outcomes: tuple[LocusOutcome, ...] = field(default_factory=tuple)

    def _count(self, r: Resolution) -> int:
        return sum(1 for o in self.outcomes if o.resolution is r)

    @property
    def requested_loci(self) -> int:
        return len(self.outcomes)

    @property
    def called(self) -> int:
        return sum(1 for o in self.outcomes if o.resolution.is_called)

    @property
    def callable_fraction(self) -> float:
        """Denominator is REQUESTED loci. Never rows-found.

        Zero requested returns 0.0, not 1.0: an empty panel has not achieved
        complete coverage, and returning 1.0 is how a panel that asked
        nothing reported perfect callability.
        """
        if not self.outcomes:
            return 0.0
        return round(self.called / len(self.outcomes), 4)

    @property
    def sequencing_gaps(self) -> int:
        return sum(1 for o in self.outcomes
                   if o.resolution.is_sequencing_gap)

    @property
    def our_gaps(self) -> int:
        return sum(1 for o in self.outcomes if o.resolution.is_our_gap)

    def as_dict(self) -> dict:
        return {
            "panel_name": self.panel_name,
            "source_type": self.source_type,
            "requested_loci": self.requested_loci,
            "explicit_variant_calls": self._count(Resolution.EXPLICIT_VARIANT),
            "explicit_hom_ref_calls": self._count(Resolution.EXPLICIT_HOM_REF),
            "reference_block_hom_ref_calls": self._count(
                Resolution.REFERENCE_BLOCK_HOM_REF),
            "low_quality": self._count(Resolution.LOW_QUALITY),
            "no_coverage": self._count(Resolution.NO_COVERAGE),
            "no_coordinate": self._count(Resolution.NO_COORDINATE),
            "panel_defines_no_locus": self._count(
                Resolution.PANEL_DEFINES_NO_LOCUS),
            "unresolved_loci": self.requested_loci - self.called,
            "sequencing_gaps": self.sequencing_gaps,
            "reference_data_gaps": self.our_gaps,
            "callable_fraction": self.callable_fraction,
            "loci": [o.as_dict(self.source_type) for o in self.outcomes],
            "denominator_rule": (
                "callable_fraction counts REQUESTED loci, not rows found in "
                "the file. In a block-compressed WGS VCF the explicit rows "
                "are mostly the non-reference subset, so scoring only those "
                "measures ascertainment, not coverage."),
        }


def high_confidence_permitted(cov: PanelCoverage, *,
                              floor: float = 0.80) -> tuple[bool, str]:
    """Whether a panel may claim high confidence.

    Guards the exact failure the WGS run produced: "15 of 15 variants
    present -> high confidence", where the 15 were simply the non-reference
    rows the VCF surfaced. Confidence is about the fraction of the INTENDED
    panel that was answered.
    """
    if not cov.outcomes:
        return False, "no loci were requested, so there is nothing to be "\
                      "confident about"
    if cov.callable_fraction < floor:
        return False, (
            f"{cov.called}/{cov.requested_loci} requested loci resolved "
            f"({cov.callable_fraction:.0%}), below the {floor:.0%} floor")
    return True, (f"{cov.called}/{cov.requested_loci} requested loci "
                  f"resolved ({cov.callable_fraction:.0%})")
