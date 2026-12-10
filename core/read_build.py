# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The genome build of an alignment, and the refusal a read-level caller returns when it does not match the build the caller is configured for (RC9, 2026-12-04, ledger E-712).

Layer: core. Every read-level caller (ExpansionHunter, the mitochondrial caller, CHIP, SMN, Cyrius, T1K) is configured for one assembly: its catalog, regions, FASTA and `--genome` option are GRCh38 coordinates. Run on a GRCh37 alignment it reads
the wrong bases at those coordinates and prints a call from the wrong place. The GBA1, HBA and PMS2 readers already checked the build and came back `not_assessed`; this is the same check, one function, for the others.

THE DETECTION is `core.reads.ReadSource._detect_build`'s: a vote of the header's `@SQ` lengths against the two assemblies' (`_CONTIG_BUILD_LEN`), by length and not by name, so a renamed contig is still the same assembly. Only the header is read. A header the vote cannot decide (no recognized
contig) is not guessed: the caller is not run, with that said.

THE REFUSAL is a reason string; each adapter returns its own `not_assessed` result with it, so a report says "not assessed" and why, never a call and never a normal result. A caller that supports more than one build lists them in its own module (`BUILDS`); the
refusal names the build the alignment has and the builds the caller supports.
"""
from __future__ import annotations

from pathlib import Path

#: build-name -> the label the refusal uses
_WORDS = {"grch37": "GRCh37", "grch38": "GRCh38"}


def bam_build(path: str | Path, reference: str | None = None) -> str:
    """'grch37', 'grch38' or 'unknown' for the alignment at `path` (a local BAM or CRAM, or a URL pysam can open), from the header's contig lengths alone."""
    from core.reads import _CONTIG_BUILD_LEN, _bare
    try:
        import pysam
        pysam.set_verbosity(0)
        kw = {"reference_filename": reference} if reference else {}
        with pysam.AlignmentFile(str(path), "rb", check_sq=False, **kw) as af:
            lengths = dict(zip(af.references, af.lengths, strict=True))
    except (ImportError, OSError, ValueError):               # an unreadable header is "unknown", which the callers refuse; the caller's own error handling reports the file
        return "unknown"
    votes = {"grch37": 0, "grch38": 0}
    for name, length in lengths.items():
        pair = _CONTIG_BUILD_LEN.get(_bare(name))
        if pair and length == pair[0]:
            votes["grch37"] += 1
        elif pair and length == pair[1]:
            votes["grch38"] += 1
    if not (votes["grch37"] or votes["grch38"]):
        return "unknown"
    return "grch37" if votes["grch37"] > votes["grch38"] else "grch38"


def build_refusal(path: str | Path, builds: tuple[str, ...] = ("grch38",), reference: str | None = None) -> str | None:
    """None when the alignment's build is one the caller supports; else the reason the caller must come back `not_assessed` with."""
    have = bam_build(path, reference)
    if have in builds:
        return None
    configured = " or ".join(_WORDS[b] for b in builds)
    if have == "unknown":
        return f"the BAM's genome build could not be read from its header; this caller is configured for {configured}"
    return f"BAM is {_WORDS[have]}; this caller is configured for {configured}"


def source_refusal(source, builds: tuple[str, ...] = ("grch38",), what: str = "these positions are GRCh38") -> str | None:
    """None when the open alignment `source` (a `core.reads.ReadSource`) is of a build the consumer's coordinates are written for; else the reason the consumer must read nothing and say so.

    The consumers of an open alignment (the tier-1 no-call reads, the whole-gene depth screen, the carrier-panel callability, the ancient-DNA marker and Y reads, the allergy indel loci) ask it for positions taken from a
    GRCh38 table; on a GRCh37 alignment those are other loci, and a count there is printed as if read at the named variant (ledger E-790). `ReadSource.build` is the header vote; a source that states no build at all
    (a test's stand-in object) is not judged here."""
    have = getattr(source, "build", None)
    if have is None or have in builds:
        return None
    if have == "unknown":
        return f"the alignment's genome build could not be read from its header and {what}"
    return f"the alignment is {_WORDS.get(have, have)} and {what}"

def contig_style(path: str | Path, reference: str | None = None) -> str:
    """'chr' when the alignment's contigs are chr-prefixed (UCSC style), else 'bare' (Ensembl and 1000 Genomes style); read from the header only."""
    try:
        import pysam
        pysam.set_verbosity(0)
        kw = {"reference_filename": reference} if reference else {}
        with pysam.AlignmentFile(str(path), "rb", check_sq=False, **kw) as af:
            names = list(af.references)
    except (ImportError, OSError, ValueError):
        return "bare"
    return "chr" if any(n.lower().startswith("chr") for n in names) else "bare"


def tool_genome(path: str | Path, reference: str | None = None) -> tuple[str, str]:
    """(the `--genome` option, the contig naming to slice with) for the pinned Cyrius and SMNCopyNumberCaller, which carry region and variant tables for three references: 38 (chr-prefixed GRCh38), 37 (GRCh37 without the
    prefix, as Ensembl and the 1000 Genomes name it) and 19 (hg19, chr-prefixed). Raises ValueError for a build neither tool covers; callers check `build_refusal` first."""
    build = bam_build(path, reference)
    if build == "grch38":
        return "38", "ucsc"
    if build == "grch37":
        return ("19", "ucsc") if contig_style(path, reference) == "chr" else ("37", "ensembl")
    raise ValueError(f"no tool genome for a {build} alignment")


def contig_length(path: str | Path, names: tuple[str, ...], reference: str | None = None) -> int | None:
    """The header length of the first of `names` the alignment has (any spelling in `names`), or None when it has none or the header cannot be read."""
    try:
        import pysam
        pysam.set_verbosity(0)
        kw = {"reference_filename": reference} if reference else {}
        with pysam.AlignmentFile(str(path), "rb", check_sq=False, **kw) as af:
            lens = dict(zip(af.references, af.lengths, strict=True))
    except (ImportError, OSError, ValueError):
        return None
    return next((int(lens[n]) for n in names if n in lens), None)
