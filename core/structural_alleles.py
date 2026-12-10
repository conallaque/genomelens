# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Whole-gene deletions and other copy-number star alleles counted from read depth (ledger E-836, 2026-12-05; PGX-EXCEED-PHARMCAT plan item 1).

A small-variant file cannot see a gene that is not there: CYP2A6 *4 (whole-gene deletion), UGT2B17 and GSTM1 deletions and the like leave NO variant record, so a person who carries one reads as
"normal" to any tool that looks only at variants. An alignment shows it as missing reads. For each locus this module counts read starts in the unique stretch that the deletion removes (the "inside" window) and
in matched control windows on the same chromosome that no common deletion touches, in the SAME sample:

    copies = 2 x (inside density / `scale`) / (median control density)

The control windows come from the person's own alignment, never from a reference panel or from other people, so a different library, depth or GC profile moves inside and controls together. `scale` is the locus's
measured mappability factor for its inside window (1.0 where reads there map as well as in the controls); it is printed with the result.

WHAT IS CALLED. The integer copy number of the inside window (0, 1 or 2), and from it how many copies carry the deletion (2 minus copies). More than two copies is reported as "more than two", not as a number:
these windows are chosen for deletions, and a duplication needs its own breakpoints. The other copy's allele is NOT read here, so "one deletion copy" is `*4` once, with the partner allele left to the variant-based call.

CONFIDENCE (thresholds fixed before any sample was measured; printed with the call). High: the estimate within `HIGH_ROUND` of a whole number, the control windows within `HIGH_SPREAD` of their median and an expected
`HIGH_READS` reads inside at two copies (the power to see a loss, not the observed count, which a homozygous deletion drives to zero). Moderate: within `MOD_ROUND`, `MOD_SPREAD`, `MOD_READS`. Otherwise Low. Too few control reads is "not assessed", never a normal copy number.

LABEL. "Calculated from read depth": an estimate with its basis, never a measured genotype. Public truth on 1000 Genomes (phase 3 structural-variant release) is the check, not the source.
"""
from __future__ import annotations

import logging
import statistics
from dataclasses import dataclass, field

from core.variant_norm import bare_chrom

logger = logging.getLogger(__name__)

MIN_MAPQ = 20
LABEL = "Calculated from read depth"
MIN_CONTROL_READS = 500            # fewer reads than this across the control windows: depth is too thin to say anything
HIGH_ROUND, HIGH_SPREAD, HIGH_READS = 0.20, 0.15, 400
MOD_ROUND, MOD_SPREAD, MOD_READS = 0.35, 0.30, 100

#: contig length of chromosome 1 tells the assembly apart without reading a header's free text
_BUILDS = {248_956_422: "GRCh38", 249_250_621: "GRCh37"}

# Windows are (chrom, start, end), half-open, 0-based starts as pysam reads them. GRCh37 windows were chosen on the deleted stretch from the 1000 Genomes phase 3 structural-variant calls and the
# gene coordinates (Ensembl), the GRCh38 ones lifted with Ensembl's assembly map.
LOCI: dict[str, dict] = {
    "CYP2A6": {
        "feature": "*4 whole-gene deletion",
        "scale": 1.0,
        "GRCh37": {"inside": [("19", 41358000, 41378000)],
                   "control": [("19", 41270000, 41300000), ("19", 41420000, 41450000), ("19", 41560000, 41590000)]},
        "GRCh38": {"inside": [("19", 40852095, 40872095)],
                   "control": [("19", 40764095, 40794095), ("19", 40914095, 40944095), ("19", 41054095, 41084095)]},
        "meaning": {0: "no copy of the CYP2A6 deletion (*4) seen",
                    1: "one copy carries the CYP2A6 whole-gene deletion (*4 once); the other copy's allele comes from the variant-based call",
                    2: "both copies carry the CYP2A6 whole-gene deletion (*4/*4)"},
    },
    "UGT2B17": {
        "feature": "whole-gene deletion",
        "scale": 1.0,
        "GRCh37": {"inside": [("4", 69405000, 69432000)],
                   "control": [("4", 69200000, 69300000), ("4", 69600000, 69700000), ("4", 69800000, 69900000)]},
        "GRCh38": {"inside": [("4", 68539282, 68566282)],
                   "control": [("4", 68334282, 68434282), ("4", 68734282, 68834282), ("4", 68934282, 69034282)]},
        "meaning": {0: "no copy of the UGT2B17 whole-gene deletion seen",
                    1: "one copy carries the UGT2B17 whole-gene deletion; the other copy keeps the gene",
                    2: "both copies carry the UGT2B17 whole-gene deletion (no UGT2B17 gene)"},
    },
    "GSTM1": {
        "feature": "whole-gene deletion (null)",
        # DISCLOSED SCALE. Reads in this window count less often than in the controls (the cause is not established here), so a two-copy genome reads about 0.8 of the control density,
        # not 1.0. 0.8 was set from 17 genomes with a known copy number BEFORE the 106-genome check (two-copy genomes read about 1.6 unscaled, one copy about 0.85, none about 0.07); the check is the measurement.
        "scale": 0.8,
        "GRCh37": {"inside": [("1", 110232000, 110244000)],
                   "control": [("1", 110150000, 110170000), ("1", 110180000, 110200000), ("1", 110290000, 110310000), ("1", 110320000, 110340000)]},
        "GRCh38": {"inside": [("1", 109689378, 109701378)],
                   "control": [("1", 109607378, 109627378), ("1", 109637378, 109657378), ("1", 109747378, 109767378), ("1", 109777378, 109797378)]},
        "meaning": {0: "no copy of the GSTM1 whole-gene deletion (null) seen",
                    1: "one copy carries the GSTM1 whole-gene deletion; the other copy keeps the gene",
                    2: "both copies carry the GSTM1 whole-gene deletion (GSTM1 null: no GSTM1 gene)"},
    },
    "GSTT1": {
        "feature": "whole-gene deletion (null)",
        "scale": 1.0,
        # GSTT1 sits between two near-identical 18 kb repeat arms (the deletion's own breakpoints) and next to its paralog GSTT2, so only stretches whose every 24-base word is unique on chromosome 22
        # are counted (hs37d5): the six stretches of GSTT1's own sequence inside the deleted segment, and four control stretches 200 kb either side, away from the other common structural variants there.
        "GRCh37": {"inside": [("22", 24375970, 24377066), ("22", 24377752, 24378326), ("22", 24378984, 24379599), ("22", 24380115, 24382401), ("22", 24382473, 24383031), ("22", 24384535, 24385171)],
                   "control": [("22", 24105027, 24108652), ("22", 24217079, 24221339), ("22", 24425999, 24428538), ("22", 24434408, 24438441), ("22", 24490795, 24497844), ("22", 24499470, 24505197)]},
        # In GRCh38 the gene is on an alternate contig (HSCHR22_1_CTG7) and the primary chromosome 22 carries the deleted form, so a primary-only alignment has no GSTT1 reads to count and a missing gene there
        # would read as a deletion. It is never called on GRCh38.
        "GRCh38": {"unassessable": "in GRCh38 the GSTT1 gene sits on an alternate contig, so a GRCh38 alignment cannot show whether the gene is present: not assessable on this alignment (use a GRCh37 alignment)"},
        "meaning": {0: "no copy of the GSTT1 whole-gene deletion (null) seen",
                    1: "one copy carries the GSTT1 whole-gene deletion; the other copy keeps the gene",
                    2: "both copies carry the GSTT1 whole-gene deletion (GSTT1 null: no GSTT1 gene)"},
    },
}


@dataclass(frozen=True)
class StructuralCall:
    gene: str
    feature: str
    status: str                        # "called" | "gain_suspected" | "not_assessed"
    build: str | None = None
    copies: int | None = None          # copies of the inside window
    deleted_copies: int | None = None  # 2 - copies, for 0..2 copies
    estimate: float | None = None      # the unrounded copy number
    confidence: str | None = None      # "High" | "Moderate" | "Low"
    reason: str = ""
    detail: dict = field(default_factory=dict)

    def as_dict(self) -> dict:
        return {"gene": self.gene, "feature": self.feature, "status": self.status, "build": self.build, "copies": self.copies, "deleted_copies": self.deleted_copies,
                "estimate": None if self.estimate is None else round(self.estimate, 2), "confidence": self.confidence, "reason": self.reason, "label": LABEL,
                "meaning": self.detail.get("meaning"), "basis": {k: v for k, v in self.detail.items() if k != "meaning"}}


def detect_build(af) -> str | None:
    for name in ("chr1", "1"):
        try:
            return _BUILDS.get(af.get_reference_length(name))
        except (KeyError, ValueError):
            continue
    return None


def _contig(af, chrom: str) -> str | None:
    names = set(af.references)
    for cand in (chrom, "chr" + bare_chrom(chrom), bare_chrom(chrom)):
        if cand in names:
            return cand
    return None


def _count(af, chrom: str, start: int, end: int) -> int:
    n = 0
    for r in af.fetch(chrom, start, end):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_qcfail or r.mapping_quality < MIN_MAPQ:
            continue
        if start <= r.reference_start < end:
            n += 1
    return n


def _confidence(estimate: float, spread: float, expected_reads: float) -> str:
    d = abs(estimate - round(estimate))
    if d <= HIGH_ROUND and spread <= HIGH_SPREAD and expected_reads >= HIGH_READS:
        return "High"
    if d <= MOD_ROUND and spread <= MOD_SPREAD and expected_reads >= MOD_READS:
        return "Moderate"
    return "Low"


def call_locus(af, gene: str, build: str | None = None) -> StructuralCall:
    """One locus's copy number from an open pysam AlignmentFile. `build` is detected from the contig lengths when not given."""
    spec = LOCI[gene]
    base = {"feature": spec["feature"]}
    build = build or detect_build(af)
    if build not in spec:
        return StructuralCall(gene, spec["feature"], "not_assessed", build, reason="the assembly of this alignment is not GRCh37 or GRCh38, so the windows do not apply")
    wins = spec[build]
    if wins.get("unassessable"):
        return StructuralCall(gene, spec["feature"], "not_assessed", build, reason=wins["unassessable"])
    try:
        inside = [(_contig(af, c), a, b) for c, a, b in wins["inside"]]
        control = [(_contig(af, c), a, b) for c, a, b in wins["control"]]
        if any(c is None for c, _, _ in inside + control):
            return StructuralCall(gene, spec["feature"], "not_assessed", build, reason="a window's contig is missing from the alignment")
        n_in = [_count(af, c, a, b) for c, a, b in inside]
        n_ct = [_count(af, c, a, b) for c, a, b in control]
    except (ValueError, OSError) as exc:                       # an unreadable region is "not assessed", never a copy number
        logger.warning("structural copy number for %s: %s", gene, type(exc).__name__)
        return StructuralCall(gene, spec["feature"], "not_assessed", build, reason=f"could not read the windows ({type(exc).__name__})")
    len_in = sum(b - a for _, a, b in inside)
    dens_ct = [n / (b - a) for n, (_, a, b) in zip(n_ct, control, strict=True)]
    med = statistics.median(dens_ct)
    if sum(n_ct) < MIN_CONTROL_READS or med <= 0:
        return StructuralCall(gene, spec["feature"], "not_assessed", build, reason=f"only {sum(n_ct)} reads in the control windows; depth is too thin to count copies")
    est = 2.0 * (sum(n_in) / len_in) / spec["scale"] / med
    spread = max(abs(d / med - 1.0) for d in dens_ct)
    expected = med * len_in * spec["scale"]            # reads the window would hold at two copies: the power to see a loss, which a homozygous deletion's own near-zero count cannot show
    conf = _confidence(est, spread, expected)
    copies = round(est)
    detail = {**base, "inside_reads": sum(n_in), "expected_inside_reads_at_two_copies": round(expected), "control_reads": sum(n_ct), "control_spread": round(spread, 3), "scale": spec["scale"], "min_mapq": MIN_MAPQ,
              "thresholds": {"high": [HIGH_ROUND, HIGH_SPREAD, HIGH_READS], "moderate": [MOD_ROUND, MOD_SPREAD, MOD_READS]}}
    if copies > 2:
        return StructuralCall(gene, spec["feature"], "gain_suspected", build, copies, None, est, conf, "more than two copies of this window; a duplication needs its own breakpoints", detail)
    detail["meaning"] = spec["meaning"][2 - copies]
    return StructuralCall(gene, spec["feature"], "called", build, copies, 2 - copies, est, conf, "", detail)


def call_structural(alignment: str, reference: str | None = None, genes: tuple[str, ...] | None = None) -> dict[str, StructuralCall]:
    """Every configured locus (or `genes`) from an alignment path. An alignment that cannot be opened gives each locus `not_assessed`."""
    import pysam
    pysam.set_verbosity(0)
    kw = {"reference_filename": reference} if reference else {}
    out: dict[str, StructuralCall] = {}
    try:
        af = pysam.AlignmentFile(alignment, "rc" if str(alignment).endswith(".cram") else "rb", **kw)
    except (ValueError, OSError) as exc:
        logger.warning("structural copy number: alignment not opened (%s)", type(exc).__name__)
        return {g: StructuralCall(g, LOCI[g]["feature"], "not_assessed", reason="the alignment could not be opened") for g in (genes or LOCI)}
    try:
        build = detect_build(af)
        for g in genes or LOCI:
            out[g] = call_locus(af, g, build)
    finally:
        af.close()
    return out
