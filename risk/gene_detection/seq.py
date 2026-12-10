# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Sequence primitives for gene-level variant naming. Pure functions, no I/O.

Everything here works on GRCh38 PLUS-strand coordinates unless a function says it takes a transcript-oriented sequence. A gene on the
minus strand (BRCA1) is described by HGVS on the TRANSCRIPT strand, so a VCF allele and its HGVS allele are reverse complements of each
other; the oriented helpers in `transcript.py` do that conversion in exactly one place.

Two normalizations are used and they are not the same thing:

* `plus_left` is the canonical form for MATCHING. It is the minimal allele (shared prefix and suffix trimmed) shifted as far left as the
  sequence allows. Two callers that describe one indel differently (a left-aligned and a right-aligned representation of a deletion in
  a repeat) collapse to the same key, which is what lets a user's VCF match a ClinVar record.
* HGVS requires the 3' rule: shift as far toward the 3' end of the TRANSCRIPT as the sequence allows. For a minus-strand gene that is
  the leftmost genomic position, for a plus-strand gene the rightmost. `shift` takes the direction as an argument so neither case is
  assumed.
"""
from __future__ import annotations

import re

_COMP = str.maketrans("ACGTN", "TGCAN")
_ACGT = re.compile(r"[ACGT]+")

AA3 = {"A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys", "Q": "Gln", "E": "Glu", "G": "Gly", "H": "His", "I": "Ile",
       "L": "Leu", "K": "Lys", "M": "Met", "F": "Phe", "P": "Pro", "S": "Ser", "T": "Thr", "W": "Trp", "Y": "Tyr", "V": "Val",
       "*": "Ter"}

_BASES = "TCAG"
_AAS = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON = {a + b + c: _AAS[16 * i + 4 * j + k]
         for i, a in enumerate(_BASES) for j, b in enumerate(_BASES) for k, c in enumerate(_BASES)}


def revcomp(s: str) -> str:
    return s.upper().translate(_COMP)[::-1]


def comp(b: str) -> str:
    return b.upper().translate(_COMP)


def is_acgt(s: str) -> bool:
    return bool(_ACGT.fullmatch(s or ""))


def translate(dna: str, to_stop: bool = False) -> str:
    """Standard-code translation. A trailing partial codon is dropped. `to_stop` keeps the stop ('*') and ends there."""
    out = []
    for i in range(0, len(dna) - len(dna) % 3, 3):
        aa = CODON.get(dna[i:i + 3], "X")
        out.append(aa)
        if to_stop and aa == "*":
            break
    return "".join(out)


def trim_allele(pos: int, ref: str, alt: str) -> tuple[int, str, str]:
    """Minimal allele: strip the shared SUFFIX, then the shared PREFIX (advancing pos).

    Returns (pos, ref, alt) where pos is the coordinate of the first base of `ref`. A pure insertion has ref == '' and pos is the base
    immediately AFTER the insertion point (the inserted sequence goes before pos). A pure deletion has alt == ''.
    """
    ref, alt = ref.upper(), alt.upper()
    while ref and alt and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    while ref and alt and ref[0] == alt[0]:
        ref, alt, pos = ref[1:], alt[1:], pos + 1
    return pos, ref, alt


def shift(pos: int, ref: str, alt: str, base, direction: int) -> tuple[int, str, str, bool]:
    """Shift a minimal pure deletion or pure insertion as far as the sequence allows.

    `base(i)` returns the base at coordinate i of whatever coordinate system the allele is in, or None where the sequence is unknown.
    direction = +1 shifts toward higher coordinates, -1 toward lower. Substitutions and delins are returned unchanged.
    The last element is False when the walk stopped because the sequence ran out, not because the allele was fully shifted.
    """
    if bool(ref) == bool(alt):
        return pos, ref, alt, True
    if ref:                                                   # deletion of ref at [pos, pos+len(ref))
        while True:
            if direction > 0:
                nxt = base(pos + len(ref))
                if nxt is None:
                    return pos, ref, alt, False
                if nxt != ref[0]:
                    return pos, ref, alt, True
                ref, pos = ref[1:] + nxt, pos + 1
            else:
                prv = base(pos - 1)
                if prv is None:
                    return pos, ref, alt, False
                if prv != ref[-1]:
                    return pos, ref, alt, True
                ref, pos = prv + ref[:-1], pos - 1
    while True:                                               # insertion of alt before pos
        if direction > 0:
            nxt = base(pos)
            if nxt is None:
                return pos, ref, alt, False
            if nxt != alt[0]:
                return pos, ref, alt, True
            alt, pos = alt[1:] + nxt, pos + 1
        else:
            prv = base(pos - 1)
            if prv is None:
                return pos, ref, alt, False
            if prv != alt[-1]:
                return pos, ref, alt, True
            alt, pos = prv + alt[:-1], pos - 1


def plus_left(pos: int, ref: str, alt: str, base) -> tuple[int, str, str]:
    """Canonical plus-strand matching form: minimal allele, shifted left when the sequence is known."""
    p, r, a = trim_allele(pos, ref, alt)
    p, r, a, _ = shift(p, r, a, base, -1)
    return p, r, a


def vcf_anchor(pos: int, ref: str, alt: str, base) -> tuple[int, str, str]:
    """Minimal allele back to VCF style (an indel carries one anchor base to its left). Needs `base` only for indels."""
    if ref and alt:
        return pos, ref, alt
    anchor = base(pos - 1)
    if anchor is None:
        raise ValueError("no sequence to anchor an indel")
    return pos - 1, anchor + ref, anchor + alt


def aa3(aa: str) -> str:
    return AA3.get(aa, "Xaa")
