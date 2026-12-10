# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Read-level access to an aligned BAM/CRAM.

A VCF says *which* variants were called. It cannot say how well the reads
supported them, how deep a locus was covered, or whether the aligner could
tell two paralogs apart. Copy number, short-tandem repeats, HLA typing and
mitochondrial heteroplasmy all need the reads themselves.

So a BAM is an *additional* input alongside the VCF, never a replacement:

    analyze.py genome.vcf.gz --bam genome.bam

The VCF supplies the variant calls; the BAM supplies the read-level evidence.
Calling variants from scratch is a different program -- it needs GATK/DRAGEN, a
reference bundle and hours of compute -- and sequencing providers ship both
files anyway.

Nothing here streams a whole genome. Every caller downstream touches a handful
of loci, and a 601 GB BAM answers a targeted query off its index in about a
second. Only genome-wide structural variation needs the full file.

## The mappability gate

Near a paralog the aligner cannot always tell which copy a read came from, and
a depth number computed from ambiguous reads is not evidence of anything. The
gate is therefore a *precondition* for inference at those loci, not a
diagnostic printed beside it -- which is why `depth_profile` returns the number
and the gate inputs welded into one object. A caller cannot obtain the depth
without also holding the evidence about whether it means anything.

Measured on GIAB HG002 (NIST novoalign, 300x, GRCh38):

    locus     reads   mean MQ   MQ0F    %MQ>=50   raw depth
    CYP2D6    6,843   66.9      0.000   92.9%     221.8
    SMN1      9,948   42.4      0.000   32.2%      50.5

Two conclusions are built into the code below. First, **MQ0F is useless as the
discriminator**: it is 0.000 at SMN1 too, because this aligner does not dump
ambiguous reads at MQ 0 -- it assigns them intermediate MQ. A gate keyed on
MQ0F passes SMN1, which is the opposite of its purpose. The fraction of reads
at MQ>=50 separates cleanly (32% vs 93%) where MQ0F separates not at all.

Second, **raw depth overstates what is usable**. SMN1's 50.5x looks adequate
until it is restricted to confidently-placed reads, and copy number inferred
from the raw figure would be inferred from reads that may belong to SMN2.

Both numbers are aligner-specific. BWA-MEM emits MQ 0 for multi-mappers far
more readily than novoalign, and DRAGEN differs again, so thresholds tuned on
one aligner silently mis-gate another. The gate is calibrated against control
windows drawn from the *same* file instead, and it reports its inputs rather
than a bare pass/fail, because a mis-calibration on an aligner we have not seen
only becomes visible if the numbers are printed.
"""

from __future__ import annotations

import os
import re
import zlib
from collections.abc import Iterator
from dataclasses import dataclass
from typing import Any

from core.variant_norm import bare_chrom

# Confidently-placed reads only. 50 sits above BWA-MEM's and novoalign's
# multi-mapper output while retaining essentially all unique alignments.
MIN_MQ_CONFIDENT = 50

# Base-quality floor for depth. pysam's own default is 15; stated here because
# `quality_threshold` filters BASE quality and reads are filtered separately by
# MQ, and conflating the two is an easy mistake to make.
MIN_BQ = 15

# Fewest evaluable sites on which the sample-identity check will give a verdict.
MIN_IDENTITY_SITES = 100

#: Most reference blocks the identity scan reads past. A gVCF is mostly blocks (GATK writes about one per 6 bases, so a whole genome
#: is over 500 million records), and a block carries no genotype to check, so blocks do not count toward `max_scan`; this cap only
#: bounds the time spent reading them when the alignment and the calls share too few sites.
MAX_IDENTITY_BLOCKS = 20_000_000

_AUTOSOMES = tuple(str(i) for i in range(1, 23))


def _is_symbolic_allele(allele: str | None) -> bool:
    """True for an ALT that is not a sequence: `<NON_REF>` (GATK), `<*>` (DeepVariant), `<DEL>`, a breakend, or the spanning-deletion `*`.

    A real gVCF writes every variant record with such an allele after the real one (`T,<NON_REF>`), and a reference block with it alone."""
    return not allele or allele[0] == "<" or allele == "*" or "[" in allele or "]" in allele


# ── Build identification ──────────────────────────────────────────────────────
# Per-contig lengths are the only build evidence in a BAM header that cannot be
# renamed away: `chr1` and `1` are the same chromosome, but 248,956,422 and
# 249,250,621 are different assemblies. Mirrors `genome_input._CONTIG_BUILD_LEN`,
# keyed the same way, so the two detectors agree by construction.
_CONTIG_BUILD_LEN: dict[str, tuple[int, int]] = {
    "1": (249250621, 248956422),
    "2": (243199373, 242193529),
    "3": (198022430, 198295559),
    "7": (159138663, 159345973),
    "X": (155270560, 156040895),
}


class ReadSourceError(RuntimeError):
    """Refusal to read an alignment we cannot use safely."""


_bare = bare_chrom  # one chromosome normalizer: `core.variant_norm.bare_chrom` (chr7 -> 7, chrM -> MT)


def looks_like_bam(path: str) -> bool:
    """True for a BAM/CRAM, by magic bytes rather than extension.

    BAM is BGZF-framed (so it starts `1f 8b`, like any gzip) with `BAM\\1`
    inside the compressed block; CRAM starts with the plain `CRAM` magic.
    Extension alone would misfile a `.gz` VCF.
    """
    p = str(path)
    try:
        with open(p, "rb") as fh:
            head = fh.read(4)
    except OSError:
        return False
    if head == b"CRAM":
        return True
    if head[:2] != b"\x1f\x8b":
        return False
    # BGZF: decompress just the first block and look for the BAM magic.
    try:
        import gzip
        with gzip.open(p, "rb") as gz:
            return gz.read(4) == b"BAM\x01"
    except (OSError, EOFError, zlib.error):
        return False


def _index_path(path: str) -> str | None:
    p = str(path)
    for cand in (p + ".bai", p + ".csi", p + ".crai",
                 re.sub(r"\.bam$", ".bai", p), re.sub(r"\.cram$", ".crai", p)):
        if cand != p and os.path.exists(cand):
            return cand
    return None


@dataclass(frozen=True)
class Mappability:
    """The gate's INPUTS, not its verdict.

    Every field is a measurement. `verdict()` interprets them, but the
    measurements travel with it so a caller (or a reader of the report) can
    disagree with the interpretation on an aligner we have not calibrated.
    """
    chrom: str
    start: int
    end: int
    n_reads: int
    mean_mq: float
    mq50_frac: float
    mq0_frac: float
    raw_depth: float
    effective_depth: float
    baseline_depth: float | None = None
    expected_ratio: float = 1.0

    @property
    def depth_ratio(self) -> float | None:
        """Effective depth as a fraction of this file's own autosomal median.

        The cross-aligner comparable number: absolute depth depends on how much
        the lab sequenced, but a locus at 0.25x its own genome's median is
        mappability-impaired in any file.
        """
        if not self.baseline_depth:
            return None
        return round(self.effective_depth / self.baseline_depth, 4)

    @property
    def relative_depth(self) -> float | None:
        """Effective depth against what this locus should carry in THIS genome.

        `depth_ratio` measures against the autosomal median, which is the wrong
        denominator for a haploid contig: every X-linked gene in a male genome
        sits near 0.5 and reads as impaired. Measured on a real male
        alignment that mis-called 6 of 6 X-linked genes -- DMD, OTC, GLA, G6PD,
        F8, F9 -- each carrying 96-100% of reads at MQ>=50, i.e. not impaired at
        all. `expected_ratio` carries the ploidy expectation so the comparison
        is like for like.
        """
        r = self.depth_ratio
        if r is None or not self.expected_ratio:
            return None
        return round(r / self.expected_ratio, 4)

    def verdict(self) -> str:
        """`clean` | `degraded` | `unusable`.

        `unusable` means no read-level inference should be attempted here --
        not that the locus is absent.

        MAPPABILITY IS THE MQ FRACTION; DEPTH IS A SEPARATE STATEMENT. The two
        fail differently. Where the aligner cannot decide which copy a read
        came from, the locus is unusable at any depth. Where reads are placed
        confidently but thinly, the locus is usable at lower confidence. An
        earlier version let depth veto either way, so GC-driven variation
        condemned genes measuring 100% MQ>=50 -- RET, GAA and MEN1 all sat at
        0.74-0.80 of the autosomal median with perfectly placed reads.
        """
        if self.n_reads == 0:
            return "unusable"
        # The one condition that makes read-level inference impossible.
        if self.mq50_frac < 0.50:
            return "unusable"
        d = self.relative_depth
        if self.effective_depth < 10 or self.mq50_frac < 0.90 \
                or (d is not None and d < 0.60):
            return "degraded"
        return "clean"

    def as_dict(self) -> dict:
        return {
            "region": f"{self.chrom}:{self.start:,}-{self.end:,}",
            "n_reads": self.n_reads,
            "mean_mq": round(self.mean_mq, 1),
            "mq50_frac": round(self.mq50_frac, 4),
            "mq0_frac": round(self.mq0_frac, 4),
            "raw_depth": round(self.raw_depth, 1),
            "effective_depth": round(self.effective_depth, 1),
            "baseline_depth": (round(self.baseline_depth, 1)
                               if self.baseline_depth else None),
            "depth_ratio": self.depth_ratio,
            "expected_ratio": self.expected_ratio,
            "relative_depth": self.relative_depth,
            "verdict": self.verdict(),
        }


@dataclass(frozen=True)
class AlleleCounts:
    """Per-base counts at one position, welded to the gate that qualifies them.

    The pairing is the point: an allele fraction of 0.5 means a heterozygote at
    a clean locus and means nothing at all at a paralog-collapsed one.
    """
    chrom: str
    pos: int
    counts: dict[str, int]
    mappability: Mappability

    @property
    def total(self) -> int:
        return sum(self.counts.values())

    def fraction(self, base: str) -> float | None:
        t = self.total
        return None if not t else self.counts.get(base.upper(), 0) / t


@dataclass(frozen=True)
class SampleConcordance:
    """Evidence that the alignment and the VCF describe the same person.

    Only NON-REFERENCE genotypes are scored. Any two humans agree at the
    overwhelming majority of hom-ref positions, so including those drives the
    statistic toward 1.0 whoever the reads belong to, which is the trap this
    check exists to avoid.
    """
    n_evaluable: int
    n_supported: int
    n_skipped_low_depth: int
    mean_effective_depth: float
    threshold_match: float
    threshold_mismatch: float
    #: How the sites were chosen: "spread" (short windows on every autosome the
    #: alignment holds reads for), "contiguous" (the first usable sites of each
    #: contig, which is all a region-restricted alignment can offer) or "given"
    #: (the caller named the regions).
    sampling: str = "contiguous"
    #: How many contigs the evaluable sites came from.
    n_contigs: int = 0

    @property
    def concordance(self) -> float | None:
        if not self.n_evaluable:
            return None
        return round(self.n_supported / self.n_evaluable, 4)

    def verdict(self) -> str:
        """`match` | `mismatch` | `inconclusive`.

        `inconclusive` is a real outcome, not a soft pass: a region-restricted
        or shallow alignment may simply not overlap enough called sites to
        support a judgment either way.
        """
        c = self.concordance
        if c is None or self.n_evaluable < MIN_IDENTITY_SITES:
            return "inconclusive"
        if c >= self.threshold_match:
            return "match"
        if c < self.threshold_mismatch:
            return "mismatch"
        return "inconclusive"

    def as_dict(self) -> dict:
        return {
            "n_evaluable": self.n_evaluable,
            "n_supported": self.n_supported,
            "n_skipped_low_depth": self.n_skipped_low_depth,
            "mean_effective_depth": round(self.mean_effective_depth, 1),
            "concordance": self.concordance,
            "verdict": self.verdict(),
            "sampling": self.sampling,
            "n_contigs": self.n_contigs,
        }


class ReadSource:
    """An indexed BAM/CRAM opened for targeted queries.

    Refuses rather than guesses: no index, an unreadable header, a CRAM with no
    reference, or a build that conflicts with the companion VCF all raise
    `ReadSourceError`. A `chr`-prefix difference is not a conflict -- it is
    recorded as a translation and applied on every query.
    """

    def __init__(self, path: str, reference_fasta: str | None = None,
                 expect_build: str | None = None):
        self.path = str(path)
        self.reference_fasta = reference_fasta
        self._baseline: float | None = None
        self._sex_ploidy: dict[str, float] = {}
        self._sex_ratio: dict[str, dict] = {}      # the measured X and Y depth ratios, unrounded, with the windows behind them (core.sex_karyotype)

        if not os.path.exists(self.path):
            raise ReadSourceError(f"alignment not found: {self.path}")
        if not looks_like_bam(self.path):
            raise ReadSourceError(
                f"not a BAM/CRAM (magic bytes say otherwise): {self.path}")

        self.index = _index_path(self.path)
        if self.index is None:
            raise ReadSourceError(
                f"no index beside {os.path.basename(self.path)} -- targeted "
                f"queries need one. Build it with:  samtools index "
                f"{os.path.basename(self.path)}")

        try:
            import pysam
        except ImportError as exc:                       # pragma: no cover
            raise ReadSourceError("pysam is required to read alignments") from exc

        self.is_cram = self.path.lower().endswith(".cram")
        if self.is_cram and not reference_fasta:
            raise ReadSourceError(
                "CRAM is reference-compressed: it cannot be decoded without the "
                "exact reference FASTA it was written against. Pass "
                "--reference, or ask the provider for a BAM.")

        pysam.set_verbosity(0)                 # suppress htslib chatter
        kw = {"index_filename": self.index}
        if reference_fasta:
            kw["reference_filename"] = reference_fasta
        try:
            self._af = pysam.AlignmentFile(self.path, "rb", **kw)
        except Exception as exc:
            raise ReadSourceError(f"cannot open {self.path}: {exc}") from exc

        self.contig_len: dict[str, int] = dict(
            zip(self._af.references, self._af.lengths, strict=False))
        if not self.contig_len:
            raise ReadSourceError(f"no @SQ contigs in the header of {self.path}")

        # bare name -> the header's own spelling, e.g. "1" -> "chr1".
        self._alias: dict[str, str] = {_bare(k): k for k in self.contig_len}
        self.uses_chr_prefix = any(
            k.lower().startswith("chr") for k in self.contig_len)

        self.build = self._detect_build()
        if expect_build and expect_build != "unknown" and self.build != "unknown":
            if expect_build != self.build:
                raise ReadSourceError(
                    f"build conflict: the alignment is {self.build} but the "
                    f"companion VCF is {expect_build}. The same coordinate means "
                    f"different loci in the two assemblies, so every read-level "
                    f"result would be silently wrong. Use matched files.")

    # ── header / build ────────────────────────────────────────────────────────
    def _detect_build(self) -> str:
        """Vote on the build from `@SQ` lengths.

        Length, not name: a renamed contig is still the same assembly, and a
        same-named contig of a different length is not.
        """
        votes = {"grch37": 0, "grch38": 0}
        for name, length in self.contig_len.items():
            pair = _CONTIG_BUILD_LEN.get(_bare(name))
            if not pair:
                continue
            if length == pair[0]:
                votes["grch37"] += 1
            elif length == pair[1]:
                votes["grch38"] += 1
        if not (votes["grch37"] or votes["grch38"]):
            return "unknown"
        return "grch37" if votes["grch37"] > votes["grch38"] else "grch38"

    def resolve_contig(self, chrom: str) -> str:
        """Translate a caller's contig name into this header's spelling.

        Accepts either convention in either direction, so `1`, `chr1`, `MT` and
        `chrM` all resolve against whichever the file uses.
        """
        c = str(chrom)
        if c in self.contig_len:
            return c
        hit = self._alias.get(_bare(c))
        if hit is None:
            raise ReadSourceError(
                f"contig {chrom!r} is not in {os.path.basename(self.path)} "
                f"({len(self.contig_len)} contigs; e.g. "
                f"{', '.join(list(self.contig_len)[:3])})")
        return hit

    def header_summary(self) -> dict:
        """Provenance for the report: what we opened and how we read it."""
        return {
            "path": os.path.basename(self.path),
            "bytes": os.path.getsize(self.path),
            "format": "cram" if self.is_cram else "bam",
            "index": os.path.basename(self.index) if self.index else None,
            "n_contigs": len(self.contig_len),
            "build": self.build,
            "contig_naming": "chr-prefixed" if self.uses_chr_prefix else "bare",
            "mito_contig": self._alias.get("MT"),
            "baseline_depth": (round(self._baseline, 1)
                               if self._baseline else None),
        }

    # ── targeted access ───────────────────────────────────────────────────────
    def reads(self, chrom: str, start: int, end: int,
              min_mq: int = 0):
        """Reads overlapping a half-open interval, unmapped ones dropped."""
        c = self.resolve_contig(chrom)
        for r in self._af.fetch(c, max(0, start), end):
            if r.is_unmapped or r.mapping_quality < min_mq:
                continue
            yield r

    def reads_over(self, chrom: str, start: int, end: int) -> Iterator[Any]:
        """The individual alignment records overlapping the 0-based half-open window (for estimators that need a read's other bases, such as `core.gba_l444p_reads`); the caller filters."""
        return iter(self._af.fetch(self.resolve_contig(chrom), max(0, start), end))

    def read_count(self, chrom: str, start: int, end: int, min_mq: int = 30) -> int:
        """Primary, non-duplicate reads with mapping quality of at least `min_mq` overlapping the half-open interval: the counting rule of a read-depth screen (`core.gene_depth`)."""
        c = self.resolve_contig(chrom)
        return int(self._af.count(c, max(0, start), end, read_callback=lambda r: (not r.is_unmapped and not r.is_secondary and not r.is_supplementary
                                                                                 and not r.is_duplicate and not r.is_qcfail and r.mapping_quality >= min_mq)))

    def fragment_sizes(self, chrom: str, left: int, right: int, min_mq: int = 30, *, proper: bool = True, max_tlen: int | None = None) -> list[int]:
        """Fragment lengths (the alignment's template length) of properly paired, primary, non-duplicate pairs whose fragment spans 1-based [left, right], read off the leftmost mate (core/repeat_insert_size.py)."""
        c = self.resolve_contig(chrom)
        out: list[int] = []
        for r in self._af.fetch(c, max(0, left - 1500), left):
            if (r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_qcfail or (proper and not r.is_proper_pair) or r.mapping_quality < min_mq
                    or r.template_length <= 0 or r.reference_start + 1 > left or (max_tlen is not None and r.template_length > max_tlen)):
                continue
            if r.reference_start + r.template_length >= right:
                out.append(int(r.template_length))
        return out

    def control_fragment_sizes(self, chrom: str, width: int, min_mq: int = 30, *, near: int = 0, n_windows: int = 60, proper: bool = True, max_tlen: int | None = None) -> list[int]:
        """Fragment lengths of pairs spanning `n_windows` windows of the same `width`, placed 20 to 200 kilobases either side of `near` (the same selection of long fragments as `fragment_sizes`, so the same bias)."""
        out: list[int] = []
        for i in range(n_windows // 2):
            for sign in (-1, 1):
                left = near + sign * (20_000 + i * 6_000)
                if left > 0:
                    out += self.fragment_sizes(chrom, left, left + width, min_mq, proper=proper, max_tlen=max_tlen)
        return out

    def _depth(self, chrom: str, start: int, end: int, min_mq: int) -> float:
        """Mean per-base depth over the interval.

        `read_callback` filters on MQ; `quality_threshold` on base quality.
        Two different filters, and the distinction is load-bearing -- raw depth
        computed without the MQ filter is what makes SMN1 look adequate.
        """
        c = self.resolve_contig(chrom)
        span = max(1, end - start)
        cols = self._af.count_coverage(
            c, max(0, start), end,
            quality_threshold=MIN_BQ,
            read_callback=(lambda r: (not r.is_unmapped)
                           and r.mapping_quality >= min_mq),
        )
        return sum(sum(col) for col in cols) / span

    def mappability(self, chrom: str, start: int, end: int) -> Mappability:
        """Measure how trustworthy alignments are across an interval."""
        mqs = [r.mapping_quality for r in self.reads(chrom, start, end)]
        n = len(mqs)
        return Mappability(
            chrom=self.resolve_contig(chrom), start=start, end=end,
            n_reads=n,
            mean_mq=(sum(mqs) / n) if n else 0.0,
            mq50_frac=(sum(1 for m in mqs if m >= MIN_MQ_CONFIDENT) / n) if n else 0.0,
            mq0_frac=(sum(1 for m in mqs if m == 0) / n) if n else 0.0,
            raw_depth=self._depth(chrom, start, end, 0),
            effective_depth=self._depth(chrom, start, end, MIN_MQ_CONFIDENT),
            baseline_depth=self._baseline,
            expected_ratio=self._sex_ploidy.get(_bare(chrom), 1.0),
        )

    def depth_profile(self, chrom: str, start: int, end: int) -> Mappability:
        """The only depth accessor exposed to inference.

        Returns depth *with* its mappability evidence rather than a bare float,
        so no caller can act on a number without the means to know it is
        meaningless. SMN1 at 32% MQ>=50 is precisely where a well-meaning
        caller ignores a comment telling it to check.
        """
        return self.mappability(chrom, start, end)

    def allele_counts(self, chrom: str, pos: int,
                      flank: int = 150) -> AlleleCounts:
        """A/C/G/T counts at a 1-based position, gated.

        `flank` widens only the mappability window: one base is too small a
        sample to judge alignment quality, so the gate is measured over the
        surrounding read-length context.
        """
        c = self.resolve_contig(chrom)
        cols = self._af.count_coverage(
            c, pos - 1, pos,
            quality_threshold=MIN_BQ,
            read_callback=(lambda r: (not r.is_unmapped)
                           and r.mapping_quality >= MIN_MQ_CONFIDENT),
        )
        return AlleleCounts(
            chrom=c, pos=pos,
            counts={b: int(cols[i][0]) for i, b in enumerate("ACGT")},
            mappability=self.mappability(c, max(0, pos - 1 - flank), pos + flank),
        )

    def reference_bases(self, chrom: str, start0: int, end0: int) -> str | None:
        """The reference sequence over a 0-based half-open span, upper-cased, or None when no reference matching this alignment is
        at hand: the FASTA given with --reference, else the setup home's reference/genome/GRCh38.fa (hs37d5.fa for a GRCh37 alignment). A FASTA
        whose length for this contig differs from the header's is never used (a different assembly)."""
        if not hasattr(self, "_ref_fa"):
            self._ref_fa = None
            path = getattr(self, "reference_fasta", None)
            if not path and getattr(self, "build", "") in ("grch38", "grch37"):          # the setup home's FASTA of the alignment's own build (E-865)
                from core.paths import reference_fasta
                path = str(reference_fasta(self.build))
            if path and os.path.exists(path) and os.path.exists(str(path) + ".fai"):
                try:
                    import pysam
                    self._ref_fa = pysam.FastaFile(str(path))
                except Exception:                                 # no reference is a stated gap, not a failure
                    self._ref_fa = None
        fa = self._ref_fa
        if fa is None:
            return None
        names = {_bare(n): n for n in fa.references}
        name = names.get(_bare(chrom))
        if name is None or fa.get_reference_length(name) != self.contig_len.get(self.resolve_contig(chrom)):
            return None
        return fa.fetch(name, max(0, start0), end0).upper()

    def indel_support(self, chrom: str, pos: int, ref_len: int = 1, flank: int = 3, *,
                      expect_delta: int | None = None, expect_insert: str = "", del_start0: int | None = None) -> dict:
        """Reads with an insertion or a deletion in the span of an indel allele at a 1-based position, with the depth there.

        `allele_counts` sees A/C/G/T at one base and is blind to an indel. An indel can be placed a few bases off by the aligner, so
        the window is the allele's span plus `flank` bases each side. Counts distinct reads, confidently mapped only.

        `expect_delta` (inserted bases positive, deleted bases negative) counts only reads carrying THAT event: a different
        insertion or deletion nearby is a different variant. Measured on GIAB HG002 (2026-11-10): a ClinVar 13-base insertion in
        TBR1 read as present because HG002 carries a 6-base insertion one base away. With `expect_insert`, an insertion must also
        carry those bases, or a rotation of them, since an aligner may place an insertion anywhere along a repeat.

        A DELETION, given `del_start0` (the 0-based first base the allele deletes), must delete the same sequence: a read's deletion
        that starts there, or one that leaves the same haplotype once applied to the reference (an aligner may place a deletion
        anywhere along a repeat). Measured on NA12878 (2026-12-02): the common one-base change in length of MSH2's 20-base A run
        (chr2:47,414,421) read as two ClinVar deletions of a G and a T one and three bases before it, on deletion length alone. A read
        deletion of the right length elsewhere in the window that no reference is at hand to compare is counted in `unverified_reads`,
        never as the allele."""
        c = self.resolve_contig(chrom)
        names: set[str] = set()
        unverified: set[str] = set()
        depth = 0
        same_hap: dict[int, bool | None] = {}

        def deletes_the_same(start0: int, length: int) -> bool | None:
            if start0 == del_start0:
                return True
            if start0 not in same_hap:
                lo, hi = min(start0, del_start0) - 1, max(start0, del_start0) + length + 1
                w = self.reference_bases(chrom, lo, hi)
                if not w or len(w) != hi - lo:
                    same_hap[start0] = None
                else:
                    a, b = start0 - lo, del_start0 - lo
                    same_hap[start0] = (w[:a] + w[a + length:]) == (w[:b] + w[b + length:])
            return same_hap[start0]
        for col in self._af.pileup(c, max(0, pos - 1 - flank), pos - 1 + max(1, int(ref_len)) + flank, truncate=True,
                                   min_mapping_quality=MIN_MQ_CONFIDENT, min_base_quality=0, ignore_overlaps=False,
                                   max_depth=1_000_000):
            depth = max(depth, col.nsegments)
            for pr in col.pileups:
                if expect_delta is None:
                    if pr.is_del or pr.indel != 0:
                        names.add(pr.alignment.query_name)
                    continue
                if pr.is_del or pr.indel != expect_delta:
                    continue
                if expect_delta < 0 and del_start0 is not None:
                    same = deletes_the_same(col.reference_pos + 1, -expect_delta)
                    if same is None:
                        unverified.add(pr.alignment.query_name)
                    if not same:
                        continue
                if expect_delta > 0 and expect_insert:
                    seq = pr.alignment.query_sequence or ""
                    q = pr.query_position
                    got = seq[q + 1:q + 1 + expect_delta].upper() if q is not None else ""
                    if len(got) != expect_delta or got not in (expect_insert.upper() * 2):
                        continue
                names.add(pr.alignment.query_name)
        out = {"indel_reads": len(names), "depth": depth}
        if del_start0 is not None:
            out["unverified_reads"] = len(unverified - names)
        return out

    def extract_region(self, chrom: str, start: int, end: int,
                       out_path: str) -> str:
        """Write one region to its own indexed BAM, for external callers.

        Repeat sizing and HLA typing are done by dedicated tools that want a
        file. A few MB beats handing them 601 GB.
        """
        import pysam
        c = self.resolve_contig(chrom)
        with pysam.AlignmentFile(out_path, "wb", template=self._af) as out:
            for r in self._af.fetch(c, max(0, start), end):
                out.write(r)
        pysam.index(out_path)
        return out_path

    # ── per-file calibration ──────────────────────────────────────────────────
    def calibrate(self, n_windows: int = 300, window: int = 10_000) -> float:
        """This file's own median autosomal depth, from control windows.

        Absolute depth is a property of the lab; what identifies a
        mappability-impaired locus is its depth *relative to the rest of the
        same genome*. Windows are spaced deterministically across the autosomes
        so GC and batch effects average out and the number is reproducible.

        No segmental-duplication mask is applied -- the repo ships none. Two
        things stand in for it: windows whose own `mq50_frac` is under 0.9 are
        dropped (segdups fail that empirically, as SMN1's 0.32 shows), and the
        statistic is a median, so any that slip through cannot move it. This is
        an empirical proxy for a segdup mask, not a mask.
        """
        if self._baseline is not None:
            return self._baseline
        present = [(self._alias[a], self.contig_len[self._alias[a]])
                   for a in _AUTOSOMES if a in self._alias]
        if not present:
            raise ReadSourceError(
                "no autosomes in the header; cannot calibrate a baseline")
        total = sum(L for _, L in present)
        depths: list[float] = []
        for name, L in present:
            share = max(1, round(n_windows * L / total))
            # Inset from the telomeres, then evenly spaced -- avoids the
            # unmappable assembly ends without needing a mask.
            lo, hi = int(L * 0.05), int(L * 0.95) - window
            if hi <= lo:
                continue
            for k in range(share):
                s = lo + (hi - lo) * k // max(1, share)
                m = self.mappability(name, s, s + window)
                if m.n_reads == 0 or m.mq50_frac < 0.90:
                    continue                    # centromere, gap, or segdup
                depths.append(m.effective_depth)
        if not depths:
            raise ReadSourceError(
                "every control window was unmappable or empty; the alignment "
                "may be truncated or region-restricted")
        depths.sort()
        n = len(depths)
        self._baseline = (depths[n // 2] if n % 2
                          else (depths[n // 2 - 1] + depths[n // 2]) / 2)
        self._infer_sex_ploidy(window)
        return self._baseline

    def _infer_sex_ploidy(self, window: int = 10_000,
                          n_windows: int = 20) -> None:
        """Measure X and Y depth against the autosomal median.

        Without this, `depth_ratio` compares a haploid contig to a diploid
        denominator, so every X-linked gene in a male genome lands near 0.5 and
        reads as mappability-impaired. On a real male alignment that condemned
        all six X-linked genes checked -- DMD, OTC, GLA, G6PD, F8, F9 -- each of
        which carried 96-100% of reads at MQ>=50 and was not impaired at all.
        Refusing read-level inference there would forfeit the hemophilia, Fabry,
        OTC and G6PD loci in half of all genomes.

        Measured, not assumed from a sample name: a ratio near 0.5 is one copy,
        near 1.0 is two. Ambiguous values are left at 1.0, which is the
        conservative direction -- it can only under-call `clean`, never
        manufacture it.
        """
        if not self._baseline:
            return
        for name in ("X", "Y"):
            hdr = self._alias.get(name)
            if hdr is None:
                continue
            L = self.contig_len[hdr]
            lo, hi = int(L * 0.05), int(L * 0.95) - window
            if hi <= lo:
                continue
            obs: list[float] = []
            measured = 0
            for k in range(n_windows):
                s0 = lo + (hi - lo) * k // n_windows
                m = self.mappability(hdr, s0, s0 + window)
                measured += 1
                if m.n_reads and m.mq50_frac >= 0.90:
                    obs.append(m.effective_depth)
            if not obs:
                # no confidently mapped read in any window: said as a measurement (a Y in a person with none shows exactly this), not dropped
                self._sex_ratio[name] = {"ratio": None, "windows": 0, "measured": measured, "no_reads": measured > 0}
                continue
            obs.sort()
            med = obs[len(obs) // 2]
            r = med / self._baseline
            self._sex_ratio[name] = {"ratio": r, "windows": len(obs), "measured": measured, "no_reads": False}
            # One copy, two copies, or don't guess.
            if 0.30 <= r <= 0.70:
                self._sex_ploidy[name] = 0.5
            elif 0.80 <= r <= 1.25:
                self._sex_ploidy[name] = 1.0

    @property
    def sex_ratios(self) -> dict[str, dict]:
        """The X and Y depth ratios `calibrate()` measured, unrounded, each with the windows behind it (`{"ratio", "windows", "measured", "no_reads"}`); empty before calibration."""
        return {k: dict(v) for k, v in self._sex_ratio.items()}

    def karyotype(self, x_het_fraction: float | None = None, x_het_called: int = 0) -> dict:
        """The sex-chromosome copy number read from those ratios (`core.sex_karyotype.classify`); a dict with `karyotype` None and the reason when the depth was not measured."""
        from core.sex_karyotype import classify
        x, y = self._sex_ratio.get("X") or {}, self._sex_ratio.get("Y") or {}
        return classify(x.get("ratio"), y.get("ratio"), x_windows=int(x.get("windows") or 0), y_windows=int(y.get("windows") or 0),
                        y_no_reads=bool(y.get("no_reads")), x_het_fraction=x_het_fraction, x_het_called=x_het_called)

    @property
    def sex_ploidy(self) -> dict[str, float]:
        """Measured copy number of X and Y relative to the autosomes, once
        `calibrate()` has run. Empty when it has not, in which case
        `baseline_depth` is also None and depth cannot veto a verdict at all."""
        return dict(self._sex_ploidy)

    @property
    def baseline_depth(self) -> float | None:
        """The calibrated baseline, if `calibrate()` has run. Never computes it
        implicitly -- calibration reads a few hundred windows, and a property
        access should not do that silently."""
        return self._baseline

    # ── sample identity ───────────────────────────────────────────────────────
    def verify_sample_identity(
        self, vcf_path: str, *,
        regions: list[tuple[str, int, int]] | None = None,
        max_sites: int = 400, max_scan: int = 200_000,
        min_depth: int = 10,
        threshold_match: float = 0.93,
        threshold_mismatch: float = 0.88,
        max_blocks: int = MAX_IDENTITY_BLOCKS,
    ) -> SampleConcordance:
        """Check that the reads and the calls come from the same individual.

        Two matched-build files from different people pass every other check in
        this module: same assembly, same contigs, same coordinates. Nothing but
        the genotypes distinguishes them, and if the pair is wrong then every
        read-level result is evidence about somebody else.

        At a heterozygous call the reads should carry both alleles; at a
        homozygous-alternate call they should carry almost only the alternate.
        An unrelated genome corroborates such a site only when it happens to
        share the genotype, which for common variants is frequent but far from
        universal -- hence a threshold well below 1.0 rather than at it.

        The defaults are measured, not assumed. Over the same four windows of
        the GIAB HG002 300x alignment:

            HG002 reads vs HG002 benchmark calls (same person)  0.9573
            HG002 reads vs PGP calls (unrelated)                0.8000

        0.80 for strangers is high because common variants are shared, which is
        exactly why a threshold picked by intuition near 1.0 would call every
        pair a mismatch and one picked at 0.5 would call every pair a match.
        Those windows deliberately include SMN1/SMN2, where only a third of
        reads are confidently placed, so the same-person figure is depressed
        relative to a genome-wide check -- making these bounds conservative
        elsewhere rather than optimistic. The 0.80 for strangers was measured on
        those four windows and has not been re-measured on spread sites.

        WHICH SITES (2026-10-20). With no `regions` the sites are spread over
        the genome: short windows at six positions on every autosome the
        alignment holds reads for, a few sites from each (`_spread_regions`).
        The first version scanned the contigs in header order and stopped at
        `max_sites`, which on a whole-genome file means the first 400 usable
        sites at the START OF CHR1, telomeric sequence where aligners disagree.
        A real 30x BWA-MEM alignment checked against the provider's own DRAGEN
        calls scored 0.868 there (refused as a mismatch) and 0.984 over 2,886
        sites spread across the autosomes. A region-restricted alignment (a
        slice, an exome) has no reads in most of those windows; when they yield
        fewer than MIN_IDENTITY_SITES sites the contiguous scan of the contigs
        it does hold is used instead, as before. Explicit `regions` are scanned
        exactly as given.
        """
        import pysam
        pysam.set_verbosity(0)
        vf = pysam.VariantFile(str(vcf_path))
        if not list(vf.header.samples):
            vf.close()
            raise ReadSourceError(
                f"{os.path.basename(str(vcf_path))} carries no genotypes, so "
                f"sample identity cannot be checked against the alignment")

        limits = dict(max_sites=max_sites, max_scan=max_scan, min_depth=min_depth, max_blocks=max_blocks)
        scan = None
        sampling = "given"
        try:
            if regions is None:
                windows = self._spread_regions()
                if windows:
                    # an even share per window, so no one stretch can fill the quota
                    spread = self._scan_identity(
                        vf, windows, per_region=max(1, max_sites // len(windows)),
                        **limits)
                    if spread["evaluable"] >= MIN_IDENTITY_SITES:
                        scan, sampling = spread, "spread"
                if scan is None:
                    # Restrict to contigs the alignment actually holds reads for;
                    # scanning a whole-genome VCF against a region-restricted BAM
                    # is otherwise almost entirely wasted work.
                    sampling = "contiguous"
                    try:
                        stats = [st for st in self._af.get_index_statistics()
                                 if st.mapped > 0]
                        regions = [(st.contig, 0, self.contig_len[st.contig])
                                   for st in stats]
                    except (AttributeError, ValueError):
                        regions = [(c, 0, L) for c, L in self.contig_len.items()]
            if scan is None:
                scan = self._scan_identity(vf, regions, **limits)
        finally:
            vf.close()
        depths = scan["depths"]
        return SampleConcordance(
            n_evaluable=scan["evaluable"], n_supported=scan["supported"],
            n_skipped_low_depth=scan["low_depth"],
            mean_effective_depth=(sum(depths) / len(depths)) if depths else 0.0,
            threshold_match=threshold_match,
            threshold_mismatch=threshold_mismatch,
            sampling=sampling, n_contigs=len(scan["contigs"]),
        )

    def _spread_regions(self, window: int = 40_000,
                        fractions: tuple[float, ...] = (0.15, 0.30, 0.45,
                                                        0.60, 0.75, 0.90),
                        ) -> list[tuple[str, int, int]]:
        """Short windows spread over every autosome the alignment holds reads for.

        Interleaved -- the same fraction of every chromosome, then the next
        fraction -- so a site quota that is reached early still leaves every
        chromosome sampled. Sex chromosomes, the mitochondrion and unplaced
        contigs are left out: hemizygous and heteroplasmic genotypes do not
        follow the het/hom-alt rule the check scores.
        """
        try:
            held = {st.contig for st in self._af.get_index_statistics()
                    if st.mapped > 0}
        except (AttributeError, ValueError):
            held = set(self.contig_len)
        autosomes = [(c, L) for c, L in self.contig_len.items()
                     if c in held and _bare(c) in _AUTOSOMES]
        return [(c, int(L * f), min(L, int(L * f) + window))
                for f in fractions for c, L in autosomes]

    def _scan_identity(self, vf, regions, *, max_sites: int, max_scan: int,
                       min_depth: int, per_region: int | None = None,
                       max_blocks: int = MAX_IDENTITY_BLOCKS) -> dict:
        """Score the non-reference SNV genotypes of `vf` inside `regions`.

        At a heterozygous call the reads must carry both alleles (each at 15%
        or more); at a homozygous-alternate call almost only the alternate (85%
        or more). `per_region`, when given, caps the evaluable sites taken from
        any one window. Returns the counts and the contigs the sites came from.

        A GVCF IS READ BY ITS REAL ALLELES (E-949). Every variant record of a GATK gVCF is `T,<NON_REF>` and of a DeepVariant gVCF
        `T,<*>`, so a record is a biallelic SNV when it holds exactly one non-symbolic ALT, and its genotype is read against that
        allele (the symbolic one is never called). The first version skipped every record with two ALTs, so a real gVCF yielded no
        evaluable site and the pair read `inconclusive` whoever the reads belonged to. A reference block (symbolic ALT alone) carries
        no genotype; it is skipped without using the `max_scan` budget (a whole-genome gVCF is mostly blocks), and `max_blocks` bounds
        the time spent reading them.
        """
        evaluable = supported = low_depth = scanned = blocks = 0
        depths: list[float] = []
        contigs: set[str] = set()
        for chrom, start, end in regions:
            if evaluable >= max_sites or scanned >= max_scan:
                break
            # The VCF may name contigs either way; ask it in its own spelling.
            vcf_chrom = None
            for cand in (chrom, _bare(chrom), "chr" + _bare(chrom)):
                if cand in vf.header.contigs:
                    vcf_chrom = cand
                    break
            if vcf_chrom is None:
                continue
            try:
                it = vf.fetch(vcf_chrom, start, end)
            except (ValueError, OSError):
                continue
            taken = 0
            for rec in it:
                if per_region is not None and taken >= per_region:
                    break
                alts = rec.alts or ()
                real = [i for i, a in enumerate(alts, start=1) if not _is_symbolic_allele(a)]
                if not real:
                    # A reference block (a gVCF's only ALT is <NON_REF> or <*>): no genotype to corroborate, and a real
                    # gVCF is mostly blocks (one per few bases), so it must not use up the budget of records examined.
                    blocks += 1
                    if blocks >= max_blocks:
                        break
                    continue
                scanned += 1
                if evaluable >= max_sites or scanned >= max_scan:
                    break
                if len(real) != 1:
                    continue                      # multiallelic
                alt = alts[real[0] - 1]
                if len(rec.ref) != 1 or len(alt) != 1:
                    continue                      # indel
                if rec.filter.keys() and "PASS" not in rec.filter.keys():
                    continue
                gt = rec.samples[0].get("GT")
                if gt is None or None in gt:
                    continue
                if any(a not in (0, real[0]) for a in gt):
                    continue                      # a call that names the symbolic allele (or any other)
                if all(a == 0 for a in gt):
                    continue                      # uninformative: all humans agree
                g = tuple(sorted(1 if a else 0 for a in gt))
                ac = self.allele_counts(rec.chrom if rec.chrom in self.contig_len
                                        else chrom, rec.pos)
                if ac.total < min_depth:
                    low_depth += 1
                    continue
                ref_f = ac.fraction(rec.ref) or 0.0
                alt_f = ac.fraction(alt) or 0.0
                evaluable += 1
                taken += 1
                contigs.add(chrom)
                depths.append(ac.total)
                if g == (0, 1):
                    if ref_f >= 0.15 and alt_f >= 0.15:
                        supported += 1
                elif alt_f >= 0.85:
                    supported += 1
            if blocks >= max_blocks:
                break
        return {"evaluable": evaluable, "supported": supported,
                "low_depth": low_depth, "depths": depths, "contigs": contigs}

    def close(self) -> None:
        try:
            self._af.close()
        except OSError:
            pass

    def __enter__(self) -> ReadSource:
        return self

    def __exit__(self, *_exc) -> None:
        self.close()


# ── Carrier-panel callability ─────────────────────────────────────────────────

#: reads showing the alternate allele before a covered site is no longer called a negative: at least this many reads AND this share
#: of the usable depth (a heterozygote at 10x or more clears both; a stray error read does not)
MIN_ALT_READS = 3
MIN_ALT_FRACTION = 0.15


def _alternate_evidence(source, chrom: str, pos: int, rec, is_indel: bool, *,
                        match_indel: bool = False) -> tuple[str, str]:
    """The state of a covered, confidently mapped site once the reads are asked about the ALTERNATE allele.

    This is the check the callability docstring always promised and the code never made: depth and mapping quality say a base can
    be read, not that the variant is absent. A single-base site is judged on the A/C/G/T counts; an indel on reads carrying an
    insertion or deletion in the allele's span. A check that cannot run leaves the site `not_assessable`, never `screened_negative`.
    """
    try:
        if is_indel and match_indel:
            ref = str(getattr(rec, "ref", "") or "").upper()
            alt_seq = str(getattr(rec, "alt", "") or "").upper()
            if not ref or not alt_seq or not (alt_seq.startswith(ref) or ref.startswith(alt_seq)):
                # A COMPLEX INSERTION-DELETION cannot be matched read by read, but it changes the length, so a site where
                # no read carries any insertion or deletion at all is a real negative; one where some read does is not.
                ev = source.indel_support(chrom, pos, len(ref))
                if int(ev["depth"]) > 0 and int(ev["indel_reads"]) == 0:
                    return ("screened_negative", f"covered at usable depth; none of {int(ev['depth'])} reads carries any "
                                                 f"insertion or deletion here, so this insertion-deletion is absent")
                return "not_assessable", "reads carry an insertion or deletion here, but this complex insertion-deletion " \
                                         "cannot be matched read by read"
            delta = len(alt_seq) - len(ref)
            ev = source.indel_support(chrom, pos, len(ref), expect_delta=delta,
                                      expect_insert=(alt_seq[len(ref):] if delta > 0 else ""),
                                      **({"del_start0": pos - 1 + len(alt_seq)} if delta < 0 else {}))
            alt, total = int(ev["indel_reads"]), int(ev["depth"])
            what = f"the {abs(delta)}-base {'insertion' if delta > 0 else 'deletion'} this record names"
            unv = int(ev.get("unverified_reads") or 0)
            if total > 0 and unv and not (alt >= MIN_ALT_READS and alt / total >= MIN_ALT_FRACTION) \
                    and (alt + unv) >= MIN_ALT_READS and (alt + unv) / total >= MIN_ALT_FRACTION:
                return ("not_assessable", f"{unv} of {total} usable reads carry a {abs(delta)}-base deletion nearby that, with no "
                                          "reference genome at hand to compare, the reads cannot tell from the one this record names")
            if total > 0 and alt > 0 and not (alt >= MIN_ALT_READS and alt / total >= MIN_ALT_FRACTION):
                # SOME READS CARRY THIS VERY EVENT, TOO FEW TO CALL IT (2026-12-02). A long insertion or deletion is often soft-clipped
                # rather than aligned, so a heterozygote can show it in only a few reads: on NA12878 five Platinum indels read 3 or 4
                # of 27-35 reads (10-14%), one a homozygous 25-base deletion. An exact event in any read is not an absence. A
                # substitution keeps the plain rule: a stray sequencing-error read there is common, an exact stray indel is not
                # (4 of 32,869 known pathogenic indel alleles in the ACMG genes on the same genome).
                return ("not_assessable", f"{alt} of {total} usable reads carry {what}: too few to call it present, too many to call it "
                                          "absent")
        elif is_indel:
            ev = source.indel_support(chrom, pos, len(getattr(rec, "ref", "") or "N"))
            alt, total, what = int(ev["indel_reads"]), int(ev["depth"]), "an insertion or deletion in the allele's span"
        else:
            ac = source.allele_counts(chrom, pos)
            counts = ac.counts
            total = int(sum(counts.values()))
            alt_base = str(getattr(rec, "alt", "") or "").upper()
            if alt_base not in counts:
                return "not_assessable", "the panel record names no single-base alternate allele to look for"
            alt, what = int(counts[alt_base]), f"the alternate allele {alt_base}"
    except Exception as exc:
        return "not_assessable", f"the alternate-allele check could not run ({type(exc).__name__})"
    return _alt_verdict(alt, total, what)


def assess_site(source: ReadSource, chrom: str, pos: int, rec, *, is_indel: bool, min_depth: int = 10,
                match_indel: bool = False) -> dict:
    """The state the reads support at one 1-based position: `screened_negative`, `alternate_observed`, `not_assessable`
    or `not_covered`, with the reason and the depth evidence.

    `rec` names the allele to look for (`alt`, and `ref` for an indel's span). The gates, in order: reads present, mapping
    quality usable, `min_depth` of usable depth, twice that for an indel, then the alternate-allele check
    (`_alternate_evidence`). Shared by the carrier panel and any other read-level site screen, so every screen means the
    same thing by each state. `match_indel` counts only reads carrying the record's own insertion or deletion (type,
    length and, for an insertion, its bases); the carrier panel still counts any insertion or deletion in the span.
    """
    try:
        m = source.depth_profile(chrom, max(0, int(pos) - 1), int(pos))
    except ReadSourceError:                                   # `resolve_contig`: the alignment has no such contig
        return {"state": "not_covered", "reason": "contig absent from the alignment"}
    except Exception as exc:                                  # a check that cannot run is never a negative, nor a gap it cannot name
        return {"state": "not_assessable", "reason": f"the read-depth check could not run ({type(exc).__name__})"}
    verdict = m.verdict()
    if m.n_reads == 0 or m.effective_depth < 1.0:
        state, why = "not_covered", "no confidently placed reads"
    elif verdict == "unusable":
        state, why = ("not_assessable",
                      f"mapping quality cannot support a call here "
                      f"({m.mq50_frac:.0%} of reads at MQ>=50)")
    elif m.effective_depth < min_depth:
        state, why = ("not_assessable",
                      f"{m.effective_depth:.1f}x usable depth, below the "
                      f"{min_depth}x floor")
    elif is_indel and m.effective_depth < min_depth * 2:
        # An indel needs more depth than a substitution: it has to be seen
        # in enough independent reads to separate it from alignment noise.
        kind = getattr(rec, "vclass", "") or "indel"
        state, why = ("not_assessable",
                      f"{m.effective_depth:.1f}x is thin for {'an' if kind[0] in 'aeiou' else 'a'} {kind}")
    else:
        state, why = _alternate_evidence(source, chrom, int(pos), rec, is_indel, match_indel=match_indel)
    return {"state": state, "reason": why, "effective_depth": round(m.effective_depth, 1),
            "mq50_frac": round(m.mq50_frac, 3)}


#: what pysam's pileup stepper "all" drops (`indel_support` reads through it): unmapped, secondary, failed QC, duplicate
_PILEUP_DROPS = 0x4 | 0x100 | 0x200 | 0x400
_INDEL_FLANK = 3                                             # `indel_support`'s default window, each side of the allele's span


def _is_indel_record(rec) -> bool:
    return len(str(getattr(rec, "ref", "") or "")) != len(str(getattr(rec, "alt", "") or ""))


def assess_sites(source: ReadSource, sites, *, min_depth: int = 10, match_indel: bool = True, max_gap: int = 2_000,
                 max_span: int = 100_000) -> dict:
    """`assess_site` for many positions at once, from one indexed fetch per cluster of nearby positions (ACMG coverage, 2026-12-02).

    `sites` is an iterable of (chrom, pos, records), 1-based, each record naming `ref` and `alt` as `assess_site` takes them; a
    record is an indel when its two alleles differ in length. Returns {(chrom, pos): [one `assess_site` result per record]}.

    THE SAME STATES, NOT A SECOND RULE. Per position this computes exactly what `assess_site` computes: the reads over the base and
    their share at MQ>=50 (`depth_profile`), the usable depth and the A/C/G/T counts at MQ>=50 and base quality >= 15
    (`allele_counts`), then the same gates in the same order and the same alternate-allele thresholds (`MIN_ALT_READS`,
    `MIN_ALT_FRACTION`). An indel record is answered here only when no confidently mapped read carries any insertion or deletion
    in `indel_support`'s window (then no read can carry the record's own), and is otherwise passed to `indel_support` itself, so a
    matched or nearby indel is judged by the one function every read-level screen uses. A test holds the two equal on public reads.

    Per-site `assess_site` reads each position up to five times (two depth passes over the base, the A/C/G/T counts and a
    300-base mappability window it then ignores); on the ~45,000 known pathogenic positions of the ACMG genes that is too slow.
    """
    import numpy as np

    by_chrom: dict[str, list[tuple[int, list]]] = {}
    for chrom, pos, recs in sites:
        by_chrom.setdefault(str(chrom), []).append((int(pos), list(recs)))
    out: dict[tuple[str, int], list[dict]] = {}
    for chrom, items in by_chrom.items():
        items.sort(key=lambda x: x[0])
        try:
            contig = source.resolve_contig(chrom)
        except ReadSourceError:
            for pos, recs in items:
                out[(chrom, pos)] = [{"state": "not_covered", "reason": "contig absent from the alignment"} for _ in recs]
            continue
        clusters: list[list[tuple[int, list]]] = []
        for it in items:
            if clusters and it[0] - clusters[-1][-1][0] <= max_gap and it[0] - clusters[-1][0][0] <= max_span:
                clusters[-1].append(it)
            else:
                clusters.append([it])
        for cl in clusters:
            try:
                _assess_cluster(source, contig, chrom, cl, out, min_depth=min_depth, match_indel=match_indel, np=np)
            except Exception as exc:                          # a check that cannot run is never a negative
                for pos, recs in cl:
                    out[(chrom, pos)] = [{"state": "not_assessable", "reason": f"the read-depth check could not run ({type(exc).__name__})"}
                                         for _ in recs]
    return out


def _assess_cluster(source, contig, chrom, cl, out, *, min_depth, match_indel, np):
    span_end = max(p - 1 + max(1, len(str(getattr(r, "ref", "") or "N"))) for p, recs in cl for r in (recs or [None]))
    cs, ce = max(0, cl[0][0] - 1 - _INDEL_FLANK - 1), span_end + _INDEL_FLANK + 1
    starts, ends, mq_ok, eligible = [], [], [], []
    events: list[tuple[int, int]] = []                       # (first, last) 0-based columns where a read at MQ>=50 shows an indel
    for r in source._af.fetch(contig, cs, ce):
        if r.is_unmapped:
            continue
        a = r.reference_start
        b = r.reference_end if r.reference_end is not None else a + 1
        starts.append(a)
        ends.append(b)
        ok = r.mapping_quality >= MIN_MQ_CONFIDENT
        mq_ok.append(ok)
        eligible.append(ok and not (r.flag & _PILEUP_DROPS) and not (r.is_paired and not r.is_proper_pair))
        if ok:
            cig = r.cigartuples or ()
            if len(cig) > 1:
                x = a
                for op, ln in cig:
                    if op in (0, 7, 8):                       # M, =, X
                        x += ln
                    elif op == 1:                             # I: shown at the base before it (and the next, to be safe)
                        events.append((x - 1, x))
                    elif op in (2, 3):                        # D, N: the base before it and every skipped base
                        events.append((x - 1, x + ln - 1))
                        x += ln
    st = np.asarray(starts, dtype=np.int64)
    en = np.sort(np.asarray(ends, dtype=np.int64))
    mq = np.asarray(mq_ok, dtype=bool)
    st50, en50 = st[mq], np.sort(np.asarray(ends, dtype=np.int64)[mq])
    el = np.asarray(eligible, dtype=bool)
    st_el, en_el = st[el], np.sort(np.asarray(ends, dtype=np.int64)[el])
    ev = sorted(events)
    ev_first = np.asarray([e[0] for e in ev], dtype=np.int64)
    ev_last_max = np.maximum.accumulate(np.asarray([e[1] for e in ev], dtype=np.int64)) if ev else np.zeros(0, dtype=np.int64)
    cov = source._af.count_coverage(contig, cs, ce, quality_threshold=MIN_BQ,
                                    read_callback=(lambda r: (not r.is_unmapped) and r.mapping_quality >= MIN_MQ_CONFIDENT))
    cov = [np.asarray(c, dtype=np.int64) for c in cov]

    def covering(s_arr, e_arr, x):                            # reads whose aligned span covers 0-based column x
        return int(np.searchsorted(s_arr, x, side="right") - np.searchsorted(e_arr, x, side="right"))

    for pos, recs in cl:
        p0 = pos - 1
        n_reads, n50 = covering(st, en, p0), covering(st50, en50, p0)
        counts = {b: int(cov[i][p0 - cs]) for i, b in enumerate("ACGT")}
        eff = float(sum(counts.values()))
        mq50_frac = (n50 / n_reads) if n_reads else 0.0
        res = []
        for rec in recs:
            is_indel = _is_indel_record(rec)
            if n_reads == 0 or eff < 1.0:
                state, why = "not_covered", "no confidently placed reads"
            elif mq50_frac < 0.50:
                state, why = "not_assessable", f"mapping quality cannot support a call here ({mq50_frac:.0%} of reads at MQ>=50)"
            elif eff < min_depth:
                state, why = "not_assessable", f"{eff:.1f}x usable depth, below the {min_depth}x floor"
            elif is_indel and eff < min_depth * 2:
                kind = getattr(rec, "vclass", "") or "indel"
                state, why = "not_assessable", f"{eff:.1f}x is thin for {'an' if kind[0] in 'aeiou' else 'a'} {kind}"
            elif not is_indel:
                alt_base = str(getattr(rec, "alt", "") or "").upper()
                if alt_base not in counts:
                    state, why = "not_assessable", "the panel record names no single-base alternate allele to look for"
                else:
                    state, why = _alt_verdict(int(counts[alt_base]), int(eff), f"the alternate allele {alt_base}")
            else:
                ref_len = max(1, len(str(getattr(rec, "ref", "") or "N")))
                w0, w1 = max(0, p0 - _INDEL_FLANK), p0 + ref_len + _INDEL_FLANK       # indel_support's pileup columns [w0, w1)
                i = int(np.searchsorted(ev_first, w1, side="left"))                    # events starting before the window ends
                touches = bool(i and ev_last_max[i - 1] >= w0)
                depth = max(covering(st_el, en_el, x) for x in range(w0, w1))
                if touches or depth <= 0:
                    state, why = _alternate_evidence(source, chrom, pos, rec, True, match_indel=match_indel)
                elif match_indel and not _simple_indel(rec):
                    state, why = ("screened_negative", f"covered at usable depth; none of {depth} reads carries any insertion or deletion "
                                                       f"here, so this insertion-deletion is absent")
                else:
                    state, why = _alt_verdict(0, depth, _indel_what(rec, match_indel))
            res.append({"state": state, "reason": why, "effective_depth": round(eff, 1), "mq50_frac": round(mq50_frac, 3)})
        out[(chrom, pos)] = res


def _simple_indel(rec) -> bool:
    ref = str(getattr(rec, "ref", "") or "").upper()
    alt = str(getattr(rec, "alt", "") or "").upper()
    return bool(ref and alt and (alt.startswith(ref) or ref.startswith(alt)))


def _indel_what(rec, match_indel: bool) -> str:
    if not match_indel:
        return "an insertion or deletion in the allele's span"
    delta = len(str(getattr(rec, "alt", ""))) - len(str(getattr(rec, "ref", "")))
    return f"the {abs(delta)}-base {'insertion' if delta > 0 else 'deletion'} this record names"


def _alt_verdict(alt: int, total: int, what: str) -> tuple[str, str]:
    """The alternate-allele thresholds, shared by `_alternate_evidence` and `assess_sites`."""
    if total <= 0:
        return "not_covered", "no usable reads at the site for the alternate-allele check"
    if alt >= MIN_ALT_READS and alt / total >= MIN_ALT_FRACTION:
        return ("alternate_observed",
                f"{alt} of {total} usable reads carry {what}: the reads show the variant, whatever the callset says")
    return "screened_negative", f"covered at usable depth; {alt} of {total} reads carry {what}"


#: panel sites the generic read cannot call on ANY build because the gene has a near-identical paralog (E-716, 2026-12-04): rsID -> estimator over the reads placed in the gene by a distinguishing site (`core/gba_l444p_reads.py`)
PARALOG_ESTIMATED = {"rs421016": "core.gba_l444p_reads"}


def _lifted_position_map(coords: dict) -> dict:
    """The carrier panel's {(chrom, GRCh38 position): record} at the records' GRCh37 positions (core/grch37_positions.py); a record that does not map is left out, never read at its GRCh38 position."""
    from core import grch37_positions as G37
    out = {}
    for (chrom, _pos), rec in coords.items():
        rsid = getattr(rec, "rsid", None)
        lifted = G37.indel(rsid) if str(getattr(rec, "vclass", "snv")) not in ("snv", "") else G37.snv(rsid)
        if lifted and lifted[0] == chrom:
            out[(chrom, int(lifted[1]))] = rec
    return out


def assess_carrier_callability(source: ReadSource,
                               min_depth: int = 10, *,
                               whole_panel: bool = False) -> dict:
    """Resolve every carrier-panel position into a state the reads support.

    A variant callset cannot distinguish "this position is reference" from
    "this position was never sequenced" -- both look like an absent row, and
    the panel reports both as `untested`. On a 30x genome that was 39 of
    47 positions, which reads as a screen that found nothing when it is really
    a screen that mostly did not run.

    A BAM answers it directly, and the three states are genuinely different
    clinically:

      * `screened_negative` -- covered at usable depth with confidently placed
        reads, and no alternate allele (checked: `_alternate_evidence`). This is
        a real negative result.
      * `alternate_observed` -- the same coverage, and the reads DO carry the
        alternate allele. Not a negative: a variant the callset may have missed.
      * `not_assessable`    -- covered, but the reads cannot support a call:
        paralog-collapsed mapping, or an indel at a depth that will not
        distinguish it. Not a negative.
      * `not_covered`       -- no usable reads. Not a negative either.

    The distinction has economic consequence, not just clinical: the
    reproductive arm's value scales with how many panel genes were actually
    assessed, and a false `untested` suppresses a finding worth thousands
    while a false `screened_negative` would assert a clean result nobody
    measured. Only the reads can tell them apart.

    SCOPE (open_blockers: ASSESS_CARRIER_CALLABILITY_IS_LOGGED_ONLY). The states are returned; the pipeline logs them
    and, since 2026-11-24, puts them on the carrier result (`read_callability`) and shows them on the carrier page in a
    block of their own. They reach no economic consumer: `reproductive_econ` is computed from the callset's positives
    alone, and the value rule chosen for an assessed negative is nothing (absence of a variant is a result, not a
    dollar). The paragraph above states the consequence a priced version would have, not one that exists. Only
    `screened_negative` is a negative; the page says so beside each state.

    `whole_panel=False` visits the positions `_carrier_position_map()` holds (indels and entries the rsID registry could
    not place: 31 of the 49 panel entries). `whole_panel=True` also visits the registry-placed SNVs -- HFE C282Y, factor
    V Leiden, HbS, SERPINA1 Z, PAH R408W among them -- and is what the pipeline asks for. The default is kept so the
    fixture-pinned behavior of the narrow scan is unchanged.
    """
    from core.genome_input import _carrier_panel_position_map, _carrier_position_map
    from core.read_build import source_refusal
    coords = _carrier_panel_position_map() if whole_panel else _carrier_position_map()
    if getattr(source, "build", "grch38") == "grch37":
        panel = coords
        coords = _lifted_position_map(panel)
        for key, rec in panel.items():          # a paralog-estimated site is read by its estimator with its own coordinates, whether or not the table lifts it
            if rec.rsid in PARALOG_ESTIMATED and all(r.rsid != rec.rsid for r in coords.values()):
                coords[key] = rec
    out: dict[str, dict] = {}
    counts = {"screened_negative": 0, "alternate_observed": 0, "not_assessable": 0, "not_covered": 0}      # an `estimated` count is added only when a site is estimated
    wrong_build = source_refusal(source, ("grch37", "grch38"), "the carrier panel has no positions for that build (ledger E-790)")
    for (chrom, pos), rec in sorted(coords.items(), key=lambda kv: kv[1].rsid):
        is_indel = getattr(rec, "vclass", "") not in ("snv", "")
        if rec.rsid in PARALOG_ESTIMATED:                  # the estimator carries both builds' coordinates and refuses a build it does not cover, so the panel's GRCh38-only refusal does not apply to it
            import importlib
            site = importlib.import_module(PARALOG_ESTIMATED[rec.rsid]).estimate(source)
        elif wrong_build:
            site = {"state": "not_assessable", "reason": wrong_build}
        else:
            site = assess_site(source, chrom, int(pos), rec, is_indel=is_indel, min_depth=min_depth)
        if "effective_depth" in site:
            site["variant_class"] = getattr(rec, "vclass", "")
        out[rec.rsid] = {"gene": getattr(rec, "gene", ""), **site}
        counts[site["state"]] = counts.get(site["state"], 0) + 1
    return {
        "n_positions": len(out),
        "counts": counts,
        "positions": out,
        "note": ("`screened_negative` requires reads; it is never inferred "
                 "from an absent row in a callset. `not_assessable` and "
                 "`not_covered` are not negative results and must not be "
                 "reported as ones."),
    }
