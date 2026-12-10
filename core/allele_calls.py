# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""One answer to "is this string a genotype?", for every caller that asks.

WHY THIS EXISTS. The question is asked in at least thirteen places and was
answered thirteen ways. Eight modules spelled some version of an ACGT
allowlist -- `set(gt) - set("ACGT")`, `any(c not in "ACGT")`,
`re.match(r"^[ACGT]+$")` -- and five wrote a DENYLIST instead, excluding
`""`, `"NAN"` and `"--"` and then checking `len(gt) == 2`.

A denylist plus a length check is not a weaker version of an allowlist. It
is a different predicate, and these no-call spellings satisfy it:

    NN  00  II  DD  ??  NA  AN

Measured on the five denylist sites -- `ancestry/local._dose`,
`ancestry/pca._dosage`, `risk/pgs_catalog._dosage`,
`risk/carrier._dose_and_reason` and `pgx/interactions._dose` -- every one
of those spellings returned a DOSE. Most returned 0, which reads as a
measured homozygous-reference call rather than as silence. `NA` and `AN`
returned **1**, because `"NA".count("A") == 1`: a no-call spelling that
fabricates a risk allele out of the letter used to mark its absence.
`risk/carrier` additionally returned the state string `"called"` for all
of them.

The length check is what made the denylist look sufficient. Every sentinel
above is exactly two characters, because a no-call is conventionally
written in the shape of the genotype it replaces.

So: an allowlist, in one place. A caller may not opt out of it by
forgetting a spelling nobody has met yet.

WHEN NOT TO USE THIS. `core.locus_resolution.allele_dose` is the richer
accessor and is preferred WHENEVER THE CALLER HAS A FRAME. It resolves
observations this module cannot see: `core/genome_input.py` deliberately
writes `genotype=None, alt_dosage=0` for a reference-block hom-ref, and
`allele_dose` orients that against the canonical GRCh38 reference base to
return a real dose of 0 or 2. Handed the same locus, this module sees no
allele string and correctly says "no call" -- which is right about the
string and wrong about the person.

This module exists for the call sites that hold a genotype STRING and no
frame -- the PGS scoring loops in `ancestry/local`, `ancestry/pca` and
`risk/pgs_catalog`, which iterate rows they have already extracted. It is
a narrower predicate for a narrower caller, not a second opinion. If you
are about to add a call to `dose()` from somewhere that has a DataFrame in
scope, use `allele_dose` instead.
"""
from __future__ import annotations

#: The only characters a called diploid genotype may contain. Ambiguity
#: codes (R, Y, S, W, K, M) are deliberately excluded: they encode "one of
#: two bases", which is a statement about uncertainty and not a call.
BASES: frozenset[str] = frozenset("ACGT")


def normalize(genotype: object) -> str | None:
    """A called allele string, or None when there is no call.

    Returns None rather than "" so that the absence has one representation
    and `if gt:` and `if gt is not None:` cannot disagree about it.
    """
    if genotype is None:
        return None
    # Exactly the normalization the call sites already did -- space and
    # dash -- and no more. Stripping `/` as well was tempting and wrong:
    # it would make this change ACCEPT inputs the old code refused, when
    # the whole point is to refuse inputs the old code accepted. It also
    # split `A/G` from `A|G`, treating an unphased call as readable and a
    # phased one as silence, which is backwards. Separators are a parsing
    # question and belong wherever genotype strings are produced.
    s = str(genotype).upper().replace(" ", "").replace("-", "")
    if not s or not set(s) <= BASES:
        return None
    return s


def is_call(genotype: object) -> bool:
    """True when this string is a genotype rather than a placeholder."""
    return normalize(genotype) is not None


def dose(genotype: object, allele: str, *, expect_diploid: bool = True
         ) -> int | None:
    """Copies of `allele`, or None when there is nothing to count.

    NONE IS NOT ZERO, and conflating them is the error this module exists
    to end. Zero is a measurement -- "this person carries no copy" -- and
    returning it for an unreadable genotype turns silence into a reassuring
    result. Every caller must decide for itself what an untyped locus does
    to its score; none of them may be handed a number that looks like an
    answer.

    `expect_diploid` keeps the length check the denylist sites already
    had, because it catches a real class of malformed input. It is now an
    addition to the allowlist rather than a substitute for it.
    """
    gt = normalize(genotype)
    if gt is None:
        return None
    if expect_diploid and len(gt) != 2:
        return None
    a = str(allele).upper()
    if len(a) != 1 or a not in BASES:
        # An indel or a multi-base allele is not countable by letter
        # frequency, and pretending otherwise is how a deletion came to be
        # scored against a SNV's alphabet.
        return None
    return gt.count(a)
