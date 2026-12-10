# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Canonical evidence for one clinically relevant locus, and its evidence state.

WHAT THIS REPLACES. Interpretation ran on a five-column frame -- rsID index
plus ``chrom, pos, genotype, source, alt_dosage``. A two-character genotype
string cannot express depth, quality, which alleles were even considered, or
the difference between "not covered" and "covered and nothing called". So a
locus had two possible fates: a genotype, or "untested". None of the seven
evidence states below could be assigned, because the evidence needed to assign
them was read out of the VCF and discarded.

The input already carried it. On the 30x genome, FORMAT ``DP`` and
``GQ`` are present on 100% of variant records, ``AD`` is per-allele, every
gVCF reference block carries ``MinDP``, and the caller plus its exact command
line sit in the header. This module is where that evidence lands.

WHY CAPABILITY LIVES ON THIS OBJECT. The SNV-versus-indel distinction is not a
carrier-module concern. Whether a reference block excludes a variant depends on
the caller that produced the block and on the class of variant asked about, so
both travel with the evidence and the state is derived from them here. Putting
that logic downstream is how it ends up implemented once per consumer, and
differently each time.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from enum import Enum

from core.caller_profile import UNKNOWN, CallerCapability

# Minimum depth at which a hom-reference observation is treated as adequate
# evidence for a substitution. Reported alongside every negative rather than
# applied invisibly, because it decides which loci are negative: on the public
# genome N1303K sits at MinDP 10 and G542X at 15.
MIN_DP_NEGATIVE = 10
# Genotype quality below which a call is reported as low quality rather than
# positive. 4.0% of variant records on the public genome fall below this.
MIN_GQ_CONFIDENT = 20


class EvidenceState(Enum):
    """What the sequence evidence supports for one locus.

    No member means "absent". ``NEGATIVE_WITH_ADEQUATE_EVIDENCE`` is the
    strongest available negative and is deliberately not called a plain
    negative: it is a claim conditioned on a depth threshold, a caller, and a
    variant class, all of which are recorded next to it.
    """

    POSITIVE = "positive"
    NEGATIVE_WITH_ADEQUATE_EVIDENCE = "negative_with_adequate_evidence"
    INSUFFICIENT_COVERAGE = "insufficient_coverage"
    LOW_QUALITY = "low_quality"
    UNRESOLVED = "unresolved"
    UNSUPPORTED_BY_SHORT_READ = "unsupported_by_short_read"
    NOT_TESTED = "not_tested"

    @property
    def is_negative_claim(self) -> bool:
        """True only for the one state that asserts absence.

        Consumers gate negative wording on this. Every other state, including
        the three that arise from missing evidence, must not read as a
        screened negative.
        """
        return self is EvidenceState.NEGATIVE_WITH_ADEQUATE_EVIDENCE

    @property
    def is_observation(self) -> bool:
        return self in (EvidenceState.POSITIVE, EvidenceState.LOW_QUALITY)


def variant_class_of(ref: str, alt: str) -> str:
    """Classify from the alleles. Length change is what matters downstream."""
    r, a = (ref or "").upper(), (alt or "").upper()
    if not r or not a:
        return "unknown"
    if len(r) == 1 and len(a) == 1:
        return "snv"
    if len(r) == len(a):
        return "mnv"
    if len(a) > len(r):
        return "ins"
    return "del"


def is_length_changing(variant_class: str) -> bool:
    """Whether the class is one a pileup caller may under-call."""
    return variant_class in ("ins", "del", "indel")


@dataclass(frozen=True)
class LocusEvidence:
    """Everything known about one target locus from one callset.

    ``target_*`` is the variant that was ASKED about. The observation may be a
    variant record, a reference block, or nothing at all -- which is why the
    asked-about allele has to be recorded separately from what was seen.
    """

    # ── what was asked ──
    assembly: str
    chrom: str
    pos: int
    ref: str
    alt: str
    variant_class: str
    # ── what was observed ──
    evidence_source: str            # variant_record | reference_block | absent | reads | array
    genotype: str | None = None     # e.g. "0/1"
    zygosity: str | None = None     # het | hom_alt | hom_ref | hemizygous
    alt_dosage: int | None = None   # copies of the asked-about ALT
    depth: int | None = None        # FORMAT/DP
    allele_depths: tuple[int, ...] | None = None   # FORMAT/AD, ref first
    alt_depth: int | None = None
    allele_fraction: float | None = None
    genotype_quality: int | None = None
    filter_status: str | None = None
    min_block_depth: int | None = None             # gVCF MinDP
    block_span: tuple[int, int] | None = None
    observed_alleles: tuple[str, ...] = ()
    # ── who produced it, and what that supports ──
    capability: CallerCapability = field(default=UNKNOWN)
    # ── the conclusion ──
    state: EvidenceState = EvidenceState.NOT_TESTED
    reason: str = ""

    @property
    def caller(self) -> str:
        return self.capability.name

    def as_dict(self) -> dict:
        """Flat form for the payload. Enum and dataclass become primitives."""
        return {
            "assembly": self.assembly, "chrom": self.chrom, "pos": self.pos,
            "ref": self.ref, "alt": self.alt,
            "variant_class": self.variant_class,
            "evidence_source": self.evidence_source,
            "genotype": self.genotype, "zygosity": self.zygosity,
            "alt_dosage": self.alt_dosage,
            "depth": self.depth,
            "allele_depths": list(self.allele_depths) if self.allele_depths else None,
            "alt_depth": self.alt_depth,
            "allele_fraction": (round(self.allele_fraction, 4)
                                if self.allele_fraction is not None else None),
            "genotype_quality": self.genotype_quality,
            "filter_status": self.filter_status,
            "min_block_depth": self.min_block_depth,
            "block_span": list(self.block_span) if self.block_span else None,
            "caller": self.capability.name,
            "caller_version": self.capability.version,
            "caller_local_assembly": self.capability.local_assembly,
            "caller_basis": self.capability.basis,
            "evidence_state": self.state.value,
            "evidence_reason": self.reason,
            "min_dp_negative_threshold": MIN_DP_NEGATIVE,
        }


def assign_state(ev: LocusEvidence,
                 min_dp_negative: int = MIN_DP_NEGATIVE,
                 min_gq: int = MIN_GQ_CONFIDENT) -> tuple[EvidenceState, str]:
    """Derive the evidence state from the observation and the caller.

    The rules are deliberately explicit about the three ways evidence can be
    missing, because all three used to collapse into "untested" and only one of
    them means the locus was absent from the file.
    """
    cap = ev.capability

    # ── nothing spans the locus ──
    if ev.evidence_source == "absent":
        return (EvidenceState.NOT_TESTED,
                "no record in the callset spans this position")

    # ── an actual call at the locus ──
    if ev.evidence_source in ("variant_record", "reads"):
        if ev.alt_dosage in (1, 2):
            gq = ev.genotype_quality
            filt = (ev.filter_status or "").upper()
            bad_filter = bool(filt) and filt not in ("PASS", ".")
            if bad_filter or (gq is not None and gq < min_gq):
                return (EvidenceState.LOW_QUALITY,
                        f"called but low confidence: GQ={gq}, FILTER="
                        f"{ev.filter_status}, caller={cap.name}")
            if gq is None and ev.depth is None:
                return (EvidenceState.LOW_QUALITY,
                        f"called but the callset carries no depth or quality "
                        f"evidence for it; caller={cap.name}")
            return (EvidenceState.POSITIVE,
                    f"observed: {ev.genotype}, DP={ev.depth}, "
                    f"AD={list(ev.allele_depths) if ev.allele_depths else None}, "
                    f"AF={round(ev.allele_fraction, 3) if ev.allele_fraction is not None else None}, "
                    f"GQ={gq}, caller={cap.name}")
        # A record exists here but not for the allele asked about.
        if ev.alt_dosage == 0:
            if not cap.refblock_excludes_snvs and not cap.local_assembly:
                return (EvidenceState.NOT_TESTED,
                        f"a record exists at this position but caller "
                        f"{cap.name} supports no negative claim")
            return (EvidenceState.NEGATIVE_WITH_ADEQUATE_EVIDENCE,
                    f"position called; asked-about ALT {ev.alt} absent from "
                    f"{list(ev.observed_alleles)}; DP={ev.depth}, "
                    f"GQ={ev.genotype_quality}, caller={cap.name}")
        return (EvidenceState.UNRESOLVED,
                f"a record spans this position but the asked-about allele "
                f"could not be resolved from it; caller={cap.name}")

    # ── a gVCF reference block ──
    if ev.evidence_source == "reference_block":
        depth = ev.min_block_depth if ev.min_block_depth is not None else ev.depth
        span = (f" over {ev.block_span[0]}-{ev.block_span[1]}"
                if ev.block_span else "")
        if depth is None:
            return (EvidenceState.NOT_TESTED,
                    f"reference block{span} carries no depth evidence, so it "
                    f"establishes nothing; caller={cap.name}")
        if is_length_changing(ev.variant_class):
            if not cap.refblock_excludes_indels:
                return (EvidenceState.UNRESOLVED,
                        f"caller_capability: {cap.name} performs no local "
                        f"reassembly, so a reference block{span} at MinDP="
                        f"{depth} does not establish absence of a "
                        f"{ev.variant_class} in repeat context ({cap.basis})")
            if depth < min_dp_negative:
                return (EvidenceState.INSUFFICIENT_COVERAGE,
                        f"reference block{span} at MinDP={depth}, below the "
                        f"threshold of {min_dp_negative}; caller={cap.name}")
            return (EvidenceState.NEGATIVE_WITH_ADEQUATE_EVIDENCE,
                    f"hom-reference in a reference block{span} at MinDP="
                    f"{depth} (>= {min_dp_negative}); class="
                    f"{ev.variant_class}; caller={cap.name} performs local "
                    f"reassembly")
        # substitution
        if not cap.refblock_excludes_snvs:
            return (EvidenceState.NOT_TESTED,
                    f"caller {cap.name} supports no negative claim from a "
                    f"reference block ({cap.basis})")
        if depth < min_dp_negative:
            return (EvidenceState.INSUFFICIENT_COVERAGE,
                    f"reference block{span} at MinDP={depth}, below the "
                    f"threshold of {min_dp_negative}; caller={cap.name}")
        return (EvidenceState.NEGATIVE_WITH_ADEQUATE_EVIDENCE,
                f"hom-reference in a reference block{span} at MinDP={depth} "
                f"(>= {min_dp_negative}); class={ev.variant_class}; caller="
                f"{cap.name}")

    return (EvidenceState.NOT_TESTED,
            f"unrecognized evidence source {ev.evidence_source!r}")
