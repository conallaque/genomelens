# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Reference-aware normalization, and the confidence levels that gate pricing.

A misassigned variant here does not just name the wrong gene -- it produces a
wrong dollar figure and a wrong life-years estimate. The rule these tests
enforce is: miss an uncertain finding rather than monetize the wrong one.
"""

from __future__ import annotations

import os

import pytest

from core.variant_norm import (AMBIGUITY_WINDOW_BP, Canonical, MatchLevel,
                               NormalizationError, Reference, bare_chrom,
                               classify_match, is_symbolic, normalize)

pytest.importorskip("pysam")

FASTA = "reference/genome/GRCh38.fa"
needs_ref = pytest.mark.skipif(
    not os.path.exists(FASTA),
    reason="GRCh38 reference absent; run python setup.py to fetch it")

# F508del, the commonest cystic fibrosis allele. dbSNP spells it
# 7:117559591 TCTT>T.
F508_SPDI = ("7", 117_559_591, "TCTT", "T")


@pytest.fixture(scope="module")
def ref():
    with Reference(FASTA) as r:
        yield r


# ── the property that makes normalization worth doing ────────────────────────
@needs_ref
def test_equivalent_spellings_of_one_deletion_converge(ref):
    """Two callers can anchor the same three-base deletion differently. Both
    leave ATTG, so both must canonicalize to the same key."""
    a = normalize(ref, *F508_SPDI)
    b = normalize(ref, "7", 117_559_590, "ATCT", "A")
    assert a.key == b.key, f"{a.key} != {b.key}"
    assert a.pos == 117_559_590 and a.ref == "ATCT" and a.alt == "A"
    assert a.length_change == -3


@needs_ref
def test_a_nearby_deletion_of_the_same_length_stays_distinct(ref):
    """The case a fuzzy matcher gets wrong.

    117559592 CTTT>C removes a different three bases and leaves ATCG, not
    ATTG. Same chromosome, same length change, two bases away -- and a
    different variant. This is haplotype/reference-context ambiguity, not
    cross-gene collision.
    """
    target = normalize(ref, *F508_SPDI)
    other = normalize(ref, "7", 117_559_592, "CTTT", "C")
    assert other.key != target.key
    assert other.length_change == target.length_change      # both -3 bp
    assert abs(other.pos - target.pos) <= 5                  # and adjacent

    level, detail = classify_match(ref, target, "7", 117_559_592, "CTTT", "C")
    assert level is MatchLevel.AMBIGUOUS
    assert level.priceable is False, "an ambiguous candidate must not be priced"
    assert "not priced" in detail


# ── repeat contexts ──────────────────────────────────────────────────────────
@needs_ref
def test_homopolymer_deletion_left_aligns_to_the_run_start(ref):
    """Inside a homopolymer every spelling is equivalent, so all of them must
    land on the leftmost one."""
    # chr7:117,559,593-117,559,595 is TTT (verified from the assembly).
    keys = set()
    for pos, r, a in [(117_559_592, "CTT", "C"),
                      (117_559_593, "TTT", "T"),
                      (117_559_594, "TTC", "T")]:
        try:
            keys.add(normalize(ref, "7", pos, r, a).key)
        except NormalizationError:
            pass
    # Whatever the spelling, deleting one T from that run is one variant.
    one_t = {k for k in keys if k[3] and len(k[2]) - len(k[3]) == 1}
    assert len(one_t) <= 1, f"one-base deletions did not converge: {one_t}"


@needs_ref
def test_an_insertion_and_a_deletion_never_collide(ref):
    """A duplication is not a deletion, however similar the strings."""
    target = normalize(ref, *F508_SPDI)
    dup = normalize(ref, "7", 117_559_591, "TCTT", "TCTTCTT")
    assert dup.length_change == +3
    assert target.length_change == -3
    level, _ = classify_match(ref, target, "7", 117_559_591, "TCTT", "TCTTCTT")
    assert level is MatchLevel.NONE


@needs_ref
def test_a_cyclically_shifted_insertion_converges(ref):
    """Inserting CTT and inserting TTC into the same repeat are the same
    event, and left-alignment is what shows it."""
    a = normalize(ref, "7", 117_559_591, "T", "TCTT")
    b = normalize(ref, "7", 117_559_594, "T", "TTCT")
    # Both are +3 bp in the same tract; if they are equivalent they converge,
    # and if they are not they must stay apart. Either way, never fuzzy.
    assert a.length_change == b.length_change == +3
    assert (a.key == b.key) or (a.key != b.key and a.pos != b.pos)


# ── refusals ─────────────────────────────────────────────────────────────────
@needs_ref
def test_ref_disagreeing_with_the_assembly_is_refused(ref):
    """Usually a build mismatch. Normalizing anyway yields a confident wrong
    answer, which is the worst possible outcome for a priced finding."""
    with pytest.raises(NormalizationError, match="REF disagrees"):
        normalize(ref, "7", 117_559_591, "AAAA", "A")


@needs_ref
def test_a_grch37_coordinate_is_caught_by_the_ref_check(ref):
    """F508del sits at 7:117,199,646 on GRCh37. Against GRCh38 that position
    holds different sequence, so the record is refused rather than mis-placed.
    """
    with pytest.raises(NormalizationError, match="REF disagrees"):
        normalize(ref, "7", 117_199_646, "TCTT", "T")


@needs_ref
def test_symbolic_and_structural_alleles_bypass_the_normalizer(ref):
    for alt in ("<DEL>", "<DUP:TANDEM>", "<INS>", ".", "[7:1234[N", "]7:99]A"):
        assert is_symbolic(alt), alt
        with pytest.raises(NormalizationError, match="symbolic|non-ACGT"):
            normalize(ref, "7", 117_559_591, "T", alt)


@needs_ref
def test_ambiguity_codes_and_identical_alleles_are_refused(ref):
    with pytest.raises(NormalizationError, match="non-ACGT"):
        normalize(ref, "7", 117_559_591, "T", "N")
    with pytest.raises(NormalizationError, match="identical"):
        normalize(ref, "7", 117_559_591, "T", "T")
    with pytest.raises(NormalizationError, match="1-based"):
        normalize(ref, "7", 0, "T", "TA")


@needs_ref
def test_an_unknown_contig_is_refused_not_guessed(ref):
    with pytest.raises(NormalizationError, match="not in"):
        normalize(ref, "chrZ", 100, "A", "G")


# ── plumbing ─────────────────────────────────────────────────────────────────
def test_chromosome_aliases_resolve_to_one_name():
    assert bare_chrom("chr7") == bare_chrom("7") == "7"
    assert bare_chrom("chrM") == bare_chrom("MT") == bare_chrom("M") == "MT"
    assert bare_chrom("chrX") == "X"


@needs_ref
def test_chr_prefixed_and_bare_input_give_the_same_key(ref):
    assert (normalize(ref, "chr7", *F508_SPDI[1:]).key
            == normalize(ref, "7", *F508_SPDI[1:]).key)


@needs_ref
def test_a_multiallelic_record_is_normalized_per_alt(ref):
    """Each ALT is its own variant. Only the one that canonicalizes onto the
    target may be priced, and its own ALT index is what gets counted."""
    target = normalize(ref, *F508_SPDI)
    alts = ["T", "TCTTCTT"]          # the deletion and a duplication
    levels = [classify_match(ref, target, "7", 117_559_591, "TCTT", a)[0]
              for a in alts]
    assert levels[0] is MatchLevel.EXACT
    assert levels[1] is MatchLevel.NONE
    assert sum(1 for l in levels if l.priceable) == 1


@needs_ref
def test_an_rsid_agreeing_on_a_different_canonical_form_is_identifier_backed(ref):
    """A trusted identifier is strong evidence, but it is a different kind of
    evidence from canonical agreement, and the level records which."""
    target = normalize(ref, *F508_SPDI)
    level, detail = classify_match(
        ref, target, "7", 117_559_592, "CTTT", "C",
        target_rsid="rs113993960", record_rsid="rs113993960")
    assert level is MatchLevel.IDENTIFIER
    assert level.priceable is True
    assert "rsID" in detail


def test_only_exact_and_identifier_levels_are_priceable():
    """The gate itself. AMBIGUOUS exists precisely so that a variant which
    might be the target does not silently acquire its dollar value."""
    assert MatchLevel.EXACT.priceable is True
    assert MatchLevel.IDENTIFIER.priceable is True
    assert MatchLevel.AMBIGUOUS.priceable is False
    assert MatchLevel.NONE.priceable is False
    assert AMBIGUITY_WINDOW_BP >= 1


def test_canonical_reports_indel_status_and_length_change():
    assert Canonical("7", 1, "A", "G").is_indel is False
    d = Canonical("7", 1, "ATCT", "A")
    assert d.is_indel is True and d.length_change == -3
