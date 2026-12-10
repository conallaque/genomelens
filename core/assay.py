# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""What kind of assay produced a genome frame, and the vocabulary that follows.

WHY THIS EXISTS. GenomeLens grew up on 23andMe exports, so its user-visible
prose says "chip" everywhere: "Chip gap", "Not tested on this chip", "not on
your chip". On an array those sentences are TRUE and worth keeping. On a 30x
whole-genome callset every one of them is a false statement about the data --
the locus was sequenced, often to full depth, and the reason GenomeLens has
nothing to say about it is usually GenomeLens's own: no validated coordinate,
no panel definition, or a variant class the caller was never asked to emit.

Telling someone their genome "wasn't on the chip" when it was sequenced 30
times over inverts the blame for the gap.

DETECTION IS STAMPED, NOT INFERRED. `pipeline.py` already knows the answer --
it calls `looks_like_vcf(args.dna_file)` twelve separate times -- but never
passes it to the modules, which only ever receive `snps_df`. So the assay is
stamped onto the frame once, at load, and read from there.

The tempting shortcut is to infer it downstream from the presence of
`source == "wgs_refblock"` rows. That fails silently in the case that matters:
a WGS callset whose panel loci are all explicit ALT calls carries no reference
blocks at all, so the inference says "array" and the report says "chip gap"
on a whole genome. Inference is kept only as a last-resort fallback for
frames built by older code paths that never stamped anything.
"""
from __future__ import annotations

import contextlib
from typing import Any

ARRAY = "array"
"""Genotyping array / SNP chip export (23andMe, AncestryDNA, ...)."""

WGS = "wgs"
"""Whole-genome or whole-exome callset (VCF/gVCF)."""

UNKNOWN = "unknown"
"""Not stamped and not inferable. Phrasing must not claim either way."""

ATTR = "genomelens_assay"
ATTR_BASIS = "genomelens_assay_basis"

#: Which noun names the thing that did (or did not) look at a position.
_NOUN = {ARRAY: "chip", WGS: "sequencing", UNKNOWN: "input data"}

#: A locus the assay genuinely never interrogated.
_NOT_COVERED = {
    ARRAY: "Not tested on this chip",
    WGS: "Not covered by this sequencing",
    UNKNOWN: "Not covered by this input",
}

#: A locus the assay DID interrogate and GenomeLens cannot interpret. This is
#: the distinction the whole module exists for: a knowledge-base gap is not a
#: sequencing gap, and saying "not tested" about a sequenced position is a
#: false statement about the genome.
_NOT_INTERPRETABLE = {
    ARRAY: "Tested, but GenomeLens cannot interpret it",
    WGS: "Sequenced, but GenomeLens cannot interpret it",
    UNKNOWN: "Present in the input, but GenomeLens cannot interpret it",
}

#: Section heading for the collection of unevaluated loci.
_GAP_HEADING = {
    ARRAY: "Chip gaps",
    WGS: "Loci not evaluated",
    UNKNOWN: "Loci not evaluated",
}

_GAP_CATEGORY = {
    ARRAY: "Chip gap",
    WGS: "Not evaluated",
    UNKNOWN: "Not evaluated",
}


def normalize(value: Any) -> str:
    """Map assorted spellings onto the three canonical values."""
    s = str(value or "").strip().lower()
    if s in (WGS, "vcf", "gvcf", "wes", "exome", "genome", "sequencing"):
        return WGS
    if s in (ARRAY, "chip", "23andme", "ancestrydna", "microarray", "snp_array"):
        return ARRAY
    return UNKNOWN


def stamp(df, assay: Any):
    """Record the assay on a frame. Returns the frame for chaining."""
    try:
        df.attrs[ATTR] = normalize(assay)
    except (AttributeError, TypeError):
        pass
    return df


#: Words in a VCF header that say the records are a genotyping array's genotypes, not a sequencing callset: the tools that write array calls as VCF
#: (Illumina's `gtc2vcf`, GenomeStudio, Infinium and Axiom exports, `bcftools convert --tsv2vcf` for a consumer chip's text file) and the consumer chip vendors.
#: Deliberately NOT here: "plink" and "illumina" alone, which write sequencing-derived files too, so a name that does not decide is not evidence.
ARRAY_HEADER_TOKENS = ("gtc2vcf", "genomestudio", "genome studio", "illumina array analysis", "infinium", "axiom", "affymetrix", "tsv2vcf",
                       "23andme", "ancestrydna", "familytreedna", "myheritage", "genotyping array", "snp array", "microarray")
#: FORMAT keys only an array's intensity data carries (Illumina's B allele frequency and log R ratio); a sequencing callset has neither.
ARRAY_FORMAT_KEYS = frozenset({"BAF", "LRR"})
#: INFO tags `gtc2vcf` declares for the array's own allele labels.
ARRAY_INFO_IDS = frozenset({"ALLELE_A", "ALLELE_B"})
#: What a person may declare (`--assay-scope`): ARRAY says the VCF is a genotyping array's; the others say it is sequence-derived.
DECLARED_SEQUENCE_SCOPES = frozenset({"WGS", "WES", "PANEL", "VCF_EXCERPT"})


def vcf_array_evidence(path: str, max_header_lines: int = 5000, max_records: int = 200) -> tuple[bool, str]:
    """(is_array, why): whether a VCF's own header or FORMAT keys say its records came from a genotyping array.

    ONLY EVIDENCE THAT DECIDES COUNTS: a header that names an array tool or vendor, a FORMAT with the array's intensity keys, or INFO tags declaring
    the array's allele labels. A file that merely has no depth, or rsIDs everywhere, or few records, is NOT called an array here: a genotype-only
    panel or a phased reference extract looks like that and is sequence-derived, and the safe reading of a file nobody has declared is the one
    that does not claim a chip. Never raises: an unreadable file is (False, "unreadable")."""
    import gzip
    import zlib
    p = str(path)
    opener = gzip.open if p.lower().endswith((".gz", ".bgz")) else open
    try:
        with opener(p, "rt", errors="ignore") as fh:
            seen = 0
            for line in fh:
                if line.startswith("##"):
                    seen += 1
                    low = line.lower()
                    for tok in ARRAY_HEADER_TOKENS:
                        if tok in low:
                            return True, f"the header names {tok!r}"
                    if low.startswith("##info=<id="):
                        tag = low[len("##info=<id="):].split(",", 1)[0].upper()
                        if tag in ARRAY_INFO_IDS:
                            return True, f"INFO declares {tag}"
                    if seen > max_header_lines:
                        break
                    continue
                if line.startswith("#"):
                    continue
                cols = line.rstrip("\n").split("\t")
                if len(cols) > 8:
                    keys = set(cols[8].split(":"))
                    if keys >= ARRAY_FORMAT_KEYS:
                        return True, "FORMAT carries BAF and LRR"
                max_records -= 1
                if max_records <= 0:
                    break
    except (OSError, EOFError, zlib.error, ValueError, TypeError):      # a missing file, a truncated or corrupt gzip, a bad path: not shown to be an array
        return False, "unreadable"
    return False, "no array evidence in the header or the first records"


def stamp_from_path(df, path: str, declared: Any = None):
    """Stamp the assay behind a frame from the input file and, when given, the declared scope (`--assay-scope`).

    A text file is a chip export. A VCF is sequence-derived UNLESS its header or FORMAT keys say it is an array's (`vcf_array_evidence`) or the person
    declares it ARRAY: an array exported as VCF was stamped whole-genome here, so a chip positive read as sequence and the report said "not covered by
    this sequencing" about loci that were never probed (open defect S1, lane B phase 3). A declaration of a sequence scope beats the header (whoever
    produced the file knows), and a conflict with array evidence is recorded in `attrs` and logged by the caller.
    The basis travels with the stamp (`attrs["genomelens_assay_basis"]`)."""
    try:
        from core.genome_input import looks_like_vcf
        is_vcf = looks_like_vcf(str(path))
    except ImportError:
        return stamp(df, UNKNOWN)
    scope = str(declared or "").strip().upper()
    if not is_vcf:
        kind, basis = ARRAY, "a text export: the file format of a genotyping array"
    elif scope == "ARRAY":
        kind, basis = ARRAY, "declared ARRAY (--assay-scope)"
    else:
        evidence, why = vcf_array_evidence(str(path))
        if scope in DECLARED_SEQUENCE_SCOPES:
            kind, basis = WGS, f"declared {scope} (--assay-scope)"
            if evidence:
                with contextlib.suppress(AttributeError, TypeError):
                    df.attrs["genomelens_assay_conflict"] = f"declared {scope}, but {why}"
        elif evidence:
            kind, basis = ARRAY, why
        else:
            kind, basis = WGS, "a VCF with no array evidence in its header"
    stamp(df, kind)
    with contextlib.suppress(AttributeError, TypeError):
        df.attrs[ATTR_BASIS] = basis
        if kind == ARRAY and is_vcf:
            # an array's rows are genotypes at the probed sites: a position that is absent was not probed, which is "not assayed", never "the genotype is reference"
            df.attrs["variant_only_callset"] = False
    return df


def assay_of(df) -> str:
    """The assay behind a frame: stamp first, weak inference second."""
    try:
        stamped = normalize(df.attrs.get(ATTR))
        if stamped != UNKNOWN:
            return stamped
    except AttributeError:
        pass
    # Fallback for frames built before stamping existed. One-way only: a
    # reference block proves WGS, but its absence proves nothing.
    try:
        if "source" in getattr(df, "columns", ()):
            src = df["source"].astype(str)
            if src.str.contains("refblock", case=False, na=False).any():
                return WGS
    except (AttributeError, KeyError, TypeError):
        pass
    return UNKNOWN


def noun(df_or_assay: Any) -> str:
    """"chip" / "sequencing" / "input data"."""
    return _NOUN[_resolve(df_or_assay)]


def not_covered(df_or_assay: Any) -> str:
    """Phrase for a locus the assay never interrogated."""
    return _NOT_COVERED[_resolve(df_or_assay)]


def not_interpretable(df_or_assay: Any) -> str:
    """Phrase for a locus the assay covered and GenomeLens cannot read."""
    return _NOT_INTERPRETABLE[_resolve(df_or_assay)]


def gap_heading(df_or_assay: Any) -> str:
    return _GAP_HEADING[_resolve(df_or_assay)]


def gap_category(df_or_assay: Any) -> str:
    return _GAP_CATEGORY[_resolve(df_or_assay)]


def _resolve(value: Any) -> str:
    if isinstance(value, str):
        return normalize(value)
    if value is None:
        return UNKNOWN
    return assay_of(value)
