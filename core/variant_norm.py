# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Reference-aware variant normalization, and a match confidence with teeth.

An indel has many valid spellings. The same three-base deletion can be written
at different positions with different REF/ALT strings, and two callers
legitimately disagree. Matching on the strings therefore misses; matching on a
fuzzy "same length change, nearby" rule is worse, because it can silently
assign the WRONG variant.

That distinction matters more here than in a pure genetics tool. A misassigned
variant does not just produce a wrong gene name -- it produces a wrong dollar
figure and a wrong life-years estimate. So the rule this module enforces is:

    miss an uncertain finding rather than monetize the wrong one.

## What normalization does

The algorithm is the standard left-alignment used by ``bcftools norm`` and
``vt normalize`` (Tan, Abecasis & Kang, Bioinformatics 2015):

1. Verify REF against the reference assembly. A disagreement means the record
   is on another build or is malformed, and it is refused rather than fixed.
2. While both alleles end in the same base: right-trim if both are longer than
   one base, otherwise extend one base to the left. This walks an indel to its
   leftmost equivalent position through any repeat context.
3. Left-trim any remaining shared prefix, advancing the position.

Worked example, F508del. dbSNP spells it ``7:117559591 TCTT>T``; a caller may
spell the same event ``7:117559590 ATCT>A``. Both delete a different set of
three bases and both leave ``ATTG``, so both canonicalize to
``117559590 ATCT>A``. A third spelling, ``117559592 CTTT>C``, leaves ``ATCG``
-- a genuinely different variant, and normalization keeps it apart. An earlier
event-signature matcher here conflated the first and third, which is exactly
the failure this replaces.

## The three confidence levels

``EXACT``      canonical (chrom, pos, ref, alt) agreement after normalization
               against the same assembly. Safe to price.
``IDENTIFIER`` the same trusted rsID, with alleles and assembly validated.
               Also safe to price.
``AMBIGUOUS``  a nearby indel looks equivalent but does not normalize onto the
               target. Reported for resolution and NOT priced.

Symbolic and structural alleles (``<DEL>``, ``<DUP>``, breakends) bypass this
module entirely: they are not sequence alleles and left-alignment is undefined
for them.
"""

from __future__ import annotations

import os
import re
from dataclasses import dataclass
from enum import Enum


def _default_fasta() -> str:
    """The GRCh38 reference under the setup home (`GENOMELENS_HOME`, else this checkout), resolved when asked so a home set after import is honored (E-865)."""
    from core.paths import reference_fasta
    return str(reference_fasta("grch38"))


_DEFAULT_FASTA = _default_fasta()          # kept for callers that read the path at import (a test's skip condition); the class below asks again when it is built

# Bases we will left-align through. Anything else (N, IUPAC codes, symbolic
# alleles) is refused rather than guessed at.
_ACGT = re.compile(r"^[ACGT]+$")
_SYMBOLIC = re.compile(r"^(<.*>|\[|\]|\.)")

# How far a candidate may sit from the target and still be considered for
# ambiguity reporting. It is NOT a matching tolerance -- nothing inside this
# window is priced unless it normalizes exactly.
AMBIGUITY_WINDOW_BP = 50


class MatchLevel(str, Enum):
    EXACT = "exact_canonical"
    IDENTIFIER = "identifier_backed"
    AMBIGUOUS = "ambiguous_repeat_context"
    NONE = "no_match"

    @property
    def priceable(self) -> bool:
        """Whether a finding at this level may carry a dollar figure."""
        return self in (MatchLevel.EXACT, MatchLevel.IDENTIFIER)


class NormalizationError(ValueError):
    """The record cannot be normalized, and guessing is not an option."""


@dataclass(frozen=True)
class Canonical:
    chrom: str
    pos: int
    ref: str
    alt: str

    @property
    def key(self) -> tuple[str, int, str, str]:
        return (self.chrom, self.pos, self.ref, self.alt)

    @property
    def is_indel(self) -> bool:
        return len(self.ref) != len(self.alt)

    @property
    def length_change(self) -> int:
        return len(self.alt) - len(self.ref)


def is_symbolic(alt: str) -> bool:
    """Symbolic or breakend ALT, for which left-alignment is undefined."""
    a = (alt or "").strip()
    return bool(a) and bool(_SYMBOLIC.match(a))


def bare_chrom(chrom: str) -> str:
    """`chr7` and `7` are the same contig; `chrM` and `MT` are too."""
    c = str(chrom).strip()
    c = re.sub(r"^chr", "", c, flags=re.IGNORECASE)
    return "MT" if c.upper() in ("M", "MT", "MITO") else c


class Reference:
    """The assembly, opened once. Contig naming is resolved on demand."""

    def __init__(self, fasta_path: str | None = None):
        self.path = fasta_path or _default_fasta()
        if not os.path.exists(self.path):
            raise NormalizationError(
                f"reference FASTA not found at {self.path}; reference-aware "
                f"normalization cannot run without it, and the fallbacks that "
                f"do not need it are not safe to price on")
        import pysam
        pysam.set_verbosity(0)
        self._fa = pysam.FastaFile(self.path)
        self._alias = {bare_chrom(c): c for c in self._fa.references}

    def contig(self, chrom: str) -> str:
        hit = self._alias.get(bare_chrom(chrom))
        if hit is None:
            raise NormalizationError(
                f"contig {chrom!r} is not in {os.path.basename(self.path)}")
        return hit

    def fetch(self, chrom: str, start0: int, end0: int) -> str:
        """Half-open, 0-based, upper-cased."""
        if end0 <= start0 or start0 < 0:
            return ""
        return self._fa.fetch(self.contig(chrom), start0, end0).upper()

    def close(self) -> None:
        try:
            self._fa.close()
        except OSError:
            pass

    def __enter__(self) -> "Reference":
        return self

    def __exit__(self, *_e) -> None:
        self.close()


def normalize(ref_obj: Reference, chrom: str, pos: int, ref: str,
              alt: str, *, verify_ref: bool = True) -> Canonical:
    """Left-align and minimally represent one variant. 1-based ``pos``.

    Raises NormalizationError rather than returning something approximate:
    a silently mis-normalized variant is a wrong dollar figure.
    """
    r, a = (ref or "").strip().upper(), (alt or "").strip().upper()
    if is_symbolic(a) or is_symbolic(r):
        raise NormalizationError(
            f"symbolic or breakend allele {alt!r}: left-alignment is undefined "
            f"for alleles that are not sequence")
    if not _ACGT.match(r) or not _ACGT.match(a):
        raise NormalizationError(
            f"non-ACGT allele (ref={ref!r}, alt={alt!r}); ambiguity codes and "
            f"empty alleles are refused rather than interpreted")
    if r == a:
        raise NormalizationError("ref and alt are identical; not a variant")
    if pos < 1:
        raise NormalizationError(f"position {pos} is not 1-based")

    if verify_ref:
        actual = ref_obj.fetch(chrom, pos - 1, pos - 1 + len(r))
        if actual != r:
            raise NormalizationError(
                f"REF disagrees with the assembly at {chrom}:{pos} -- record "
                f"says {r!r}, reference says {actual!r}. Usually a build "
                f"mismatch; normalizing it anyway would produce a confident "
                f"wrong answer")

    # Standard left-alignment: walk to the leftmost equivalent representation.
    guard = 0
    while True:
        guard += 1
        if guard > 10_000:                      # pathological repeat
            raise NormalizationError(
                f"left-alignment did not converge at {chrom}:{pos}")
        if r and a and r[-1] == a[-1]:
            if len(r) > 1 and len(a) > 1:
                r, a = r[:-1], a[:-1]           # right-trim
                continue
            if pos > 1:                          # extend one base left
                prev = ref_obj.fetch(chrom, pos - 2, pos - 1)
                if not prev or prev not in "ACGT":
                    break
                r, a, pos = prev + r[:-1], prev + a[:-1], pos - 1
                continue
        break

    while len(r) > 1 and len(a) > 1 and r[0] == a[0]:
        r, a, pos = r[1:], a[1:], pos + 1       # left-trim

    return Canonical(bare_chrom(chrom), pos, r, a)


def classify_match(ref_obj: Reference, target: Canonical, chrom: str,
                   pos: int, ref: str, alt: str, *,
                   target_rsid: str = "", record_rsid: str = "") -> tuple:
    """How confidently a VCF record is the target variant.

    Returns (MatchLevel, detail). Only EXACT and IDENTIFIER are priceable;
    AMBIGUOUS is reported so a human can resolve it, never monetized.
    """
    if record_rsid and target_rsid and record_rsid == target_rsid:
        try:
            cand = normalize(ref_obj, chrom, pos, ref, alt)
        except NormalizationError as exc:
            return (MatchLevel.AMBIGUOUS,
                    f"rsID {record_rsid} agrees but the alleles do not "
                    f"validate: {exc}")
        if cand.key == target.key:
            return (MatchLevel.EXACT, "canonical agreement, rsID also agrees")
        return (MatchLevel.IDENTIFIER,
                f"rsID {record_rsid} agrees; canonical forms differ "
                f"({cand.key} vs {target.key})")

    try:
        cand = normalize(ref_obj, chrom, pos, ref, alt)
    except NormalizationError as exc:
        return (MatchLevel.NONE, str(exc))

    if cand.key == target.key:
        return (MatchLevel.EXACT, "canonical agreement")

    # Not the same variant. Say so loudly when it LOOKS like it might be,
    # because that is the case a fuzzy matcher would have priced wrongly.
    if (cand.chrom == target.chrom
            and cand.is_indel and target.is_indel
            and cand.length_change == target.length_change
            and abs(cand.pos - target.pos) <= AMBIGUITY_WINDOW_BP):
        return (MatchLevel.AMBIGUOUS,
                f"a {cand.length_change:+d} bp indel {abs(cand.pos - target.pos)} "
                f"bp away that does NOT normalize onto the target "
                f"({cand.key} vs {target.key}). Reported for resolution and "
                f"not priced: within a repeat, two distinct variants can look "
                f"equivalent, and assigning the wrong one would produce a "
                f"wrong dollar figure")
    return (MatchLevel.NONE, "different variant")
