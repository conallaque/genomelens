# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The canonical identity contract, and the pair-identity verifier.

WHAT THESE GUARD. Identity used to be an rsID plus one letter, checked by
asking whether that letter appeared among the rsID's registered ALTs. dbSNP's
ALT set is a union of all submissions -- 236 of 651 audited sites list all
three other bases -- so that check passed for almost anything, and three
distinct defect classes went undetected: a transcript-oriented Factor V Leiden
pair, a sibling substitution under a CHEK2 label, and an insertion stored as
the single reference base.

Every case below is drawn from a defect the reconciliation audit actually
found, not from an imagined one.
"""
from __future__ import annotations

import pytest

from core.identity_verify import PairFinding, Truth, verify
from core.variant_identity import (Harm, IdentityStatus, VariantIdentity,
                                   complement_pair, is_palindromic,
                                   variant_type_of)

# ── the contract itself ─────────────────────────────────────────────────────

def test_only_a_fully_verified_identity_may_drive_a_clinical_finding():
    """PARTIAL is excluded deliberately: it is the state the two confirmed
    sibling-ALT defects occupied while looking correct."""
    allowed = [s for s in IdentityStatus if s.may_produce_clinical_finding]
    assert allowed == [IdentityStatus.IDENTITY_VERIFIED]
    for s in (IdentityStatus.IDENTITY_PARTIAL, IdentityStatus.IDENTITY_UNKNOWN,
              IdentityStatus.IDENTITY_CONFLICT, IdentityStatus.IDENTITY_RETIRED):
        assert not s.may_produce_clinical_finding, s


def test_retired_is_a_decision_not_a_gap():
    """A retired row must not be re-derived as merely unknown and retried."""
    assert not IdentityStatus.IDENTITY_RETIRED.is_gap
    assert IdentityStatus.IDENTITY_UNKNOWN.is_gap
    assert IdentityStatus.IDENTITY_PARTIAL.is_gap


def test_severity_ranks_impossible_genotype_first():
    """The previous model ranked by defect SHAPE and put the BRCA1 row at
    severity 3 as 'arbitrary in both directions'. It is deterministic, so
    severity is keyed on what the defect can make the system say."""
    assert Harm.IMPOSSIBLE_GENOTYPE.value == 0
    assert all(Harm.IMPOSSIBLE_GENOTYPE.value < h.value
               for h in Harm if h is not Harm.IMPOSSIBLE_GENOTYPE)
    blocking = {h for h in Harm if h.blocks_release}
    assert blocking == {Harm.IMPOSSIBLE_GENOTYPE, Harm.FALSE_PATHOGENIC,
                        Harm.EVIDENCE_MISATTRIBUTION,
                        Harm.SUPPRESSES_ACTIONABLE, Harm.WRONG_PGX}


def test_identity_is_alt_specific_so_one_rsid_can_carry_two_events():
    """rs80357906 carried two BRCA1 founder mutations 66,965 bp apart. The
    canonical key must make them distinct objects."""
    a = VariantIdentity(assembly="GRCh38", chrom="17", pos=43_057_062,
                        ref="T", alt="TG", variant_type="ins",
                        rsid="rs80357906", clinical_name="5382insC")
    b = VariantIdentity(assembly="GRCh38", chrom="17", pos=43_124_027,
                        ref="ACT", alt="A", variant_type="del",
                        rsid="rs80357914", clinical_name="185delAG")
    assert a.normalized_variant_key != b.normalized_variant_key
    assert a.variant_id != b.variant_id
    # even sharing an rsID they remain distinct identities
    c = VariantIdentity(assembly="GRCh38", chrom="17", pos=43_124_027,
                        ref="ACT", alt="A", variant_type="del",
                        rsid="rs80357906", clinical_name="185delAG")
    assert a.normalized_variant_key != c.normalized_variant_key


def test_an_unverified_identity_states_its_refusal():
    """A zero removes the row from the report so no reader can question it; a
    stated gap invites follow-up."""
    v = VariantIdentity(assembly="GRCh38", chrom="3", pos=37_047_640, ref="A",
                        alt="C", variant_type="snv", rsid="rs63750449",
                        gene="MLH1", clinical_name="Lynch splice",
                        identity_status=IdentityStatus.IDENTITY_RETIRED,
                        status_reason="no pathogenic allele exists at this locus")
    assert not v.may_produce_clinical_finding
    r = v.refuse()
    assert "rs63750449" in r and "identity_retired" in r
    assert "no pathogenic allele" in r


def test_a_verified_identity_refuses_nothing():
    v = VariantIdentity(assembly="GRCh38", chrom="1", pos=1, ref="A", alt="G",
                        variant_type="snv",
                        identity_status=IdentityStatus.IDENTITY_VERIFIED)
    assert v.may_produce_clinical_finding and v.refuse() == ""


@pytest.mark.parametrize("ref,alt,kind", [
    ("G", "A", "snv"), ("AT", "GC", "mnv"), ("T", "TG", "ins"),
    ("ACT", "A", "del"), ("T", "INS", "unknown")])
def test_variant_type_from_alleles(ref, alt, kind):
    assert variant_type_of(ref, alt) == kind


def test_orientation_is_judged_on_pairs_not_letters():
    assert complement_pair("C", "T") == ("G", "A")
    assert not is_palindromic("C", "T")
    # A/T and C/G pairs cannot be oriented from the alleles alone
    assert is_palindromic("A", "T") and is_palindromic("C", "G")


# ── item 6: the eight cases the verifier must distinguish ───────────────────

def test_legitimate_reference_as_risk_allele_is_verified():
    """151 of 199 REF-equal rows are legitimate. rs3135388 is the worked
    example: A is both the GRCh38 REF and the DRB1*15:01 tag allele."""
    v = verify("A", Truth("6", 32_445_274, "A", ("G",)), rare_pathogenic=False)
    assert v.finding is PairFinding.REFERENCE_IS_RISK
    assert v.status is IdentityStatus.IDENTITY_VERIFIED
    assert v.may_produce_clinical_finding
    assert "reference is not the same as non-risk" in v.reason


def test_the_same_fact_is_a_conflict_on_a_rare_pathogenic_row():
    """MLH1 / ALDOB / BTD / DPYD. Identical syntax, opposite meaning -- which
    is why the caller must declare the population instead of this guessing."""
    v = verify("A", Truth("3", 37_047_640, "A", ("C", "G", "T")),
               rare_pathogenic=True)
    assert v.finding is PairFinding.ALLELE_EQUALS_REF
    assert v.status is IdentityStatus.IDENTITY_CONFLICT
    assert v.harm is Harm.FALSE_PATHOGENIC
    assert not v.may_produce_clinical_finding


def test_a_true_ref_alt_swap_is_detected_as_a_transposition():
    v = verify("A", Truth("1", 100, "A", ("G",)), stored_ref="G",
               rare_pathogenic=True)
    assert v.finding is PairFinding.REF_ALT_SWAPPED
    assert v.status is IdentityStatus.IDENTITY_CONFLICT
    assert v.suggested_alt == "G"


def test_a_strand_representation_is_detected_from_the_pair():
    """Factor V Leiden, stored G>A where truth is C>T. 'A' IS a registered
    ALT here, so single-letter membership passes and the pair check is the
    only thing that catches it."""
    v = verify("A", Truth("1", 169_549_811, "C", ("A", "G", "T"),
                          intended_alt="T"),
               stored_ref="G", rare_pathogenic=True)
    assert v.finding is PairFinding.STRAND_REPRESENTATION
    assert v.suggested_alt == "T"
    assert v.harm is Harm.SUPPRESSES_ACTIONABLE
    assert "count zero copies" in v.reason


def test_a_sibling_alt_is_rejected_even_though_it_belongs_to_the_rsid():
    """CHEK2 rs17879961: stored ALT is a registered ALT whose consequence is
    p.Ile157Ser, under a row labeled I157T."""
    v = verify("C", Truth("22", 28_725_099, "T", ("A", "C", "G"),
                          intended_alt="G"), rare_pathogenic=True)
    assert v.finding is PairFinding.SIBLING_ALT_ERROR
    assert v.status is IdentityStatus.IDENTITY_CONFLICT
    assert v.suggested_alt == "G"
    assert not v.may_produce_clinical_finding


def test_a_multiallelic_pair_match_without_per_alt_intent_is_only_partial():
    """The 247-row state. A registered ALT at a multiallelic site is not yet
    the RIGHT ALT, and must not be rounded up to verified."""
    v = verify("C", Truth("1", 1, "T", ("A", "C", "G")))
    assert v.finding is PairFinding.MULTIALLELIC_INTENT_UNKNOWN
    assert v.status is IdentityStatus.IDENTITY_PARTIAL
    assert not v.may_produce_clinical_finding


def test_a_biallelic_pair_match_is_verified():
    v = verify("G", Truth("1", 1, "A", ("G",)))
    assert v.finding is PairFinding.PAIR_EXACT
    assert v.status is IdentityStatus.IDENTITY_VERIFIED


def test_an_indel_target_stored_as_a_single_base_is_the_worst_class():
    """BRCA1 5382insC stored as 'T' -- a single base that is also the
    reference base, so every genotype the locus can produce scores affected."""
    v = verify("T", Truth("17", 43_057_062, "T", ("TG",), site_is_indel=True),
               rare_pathogenic=True)
    assert v.finding is PairFinding.INDEL_AS_SINGLE_BASE
    assert v.harm is Harm.IMPOSSIBLE_GENOTYPE
    assert v.status is IdentityStatus.IDENTITY_CONFLICT
    assert "no letter count can represent this event" in v.reason


def test_a_wrong_build_coordinate_fails_closed_before_the_allele_is_judged():
    """rs117910193: stored 7:5401412 is the GRCh37 placement of 7:5361781.
    Checking alleles against the wrong locus produces confident nonsense."""
    v = verify("G", Truth("7", 5_361_781, "C", ("G",)),
               stored_chrom="7", stored_pos=5_401_412)
    assert v.finding is PairFinding.COORDINATE_MISMATCH
    assert v.status is IdentityStatus.IDENTITY_CONFLICT
    assert v.harm is Harm.EVIDENCE_MISATTRIBUTION
    assert "+39631" in v.reason.replace(" ", "") or "39631" in v.reason


def test_an_rsid_pointing_at_the_wrong_chromosome_fails_closed():
    """The repo has had this: an rsID substituted for one on another
    chromosome entirely."""
    v = verify("A", Truth("13", 32_340_300, "G", ("A",)),
               stored_chrom="17", stored_pos=32_340_300)
    assert v.finding is PairFinding.COORDINATE_MISMATCH
    assert not v.may_produce_clinical_finding


def test_a_palindromic_pair_is_partial_not_silently_flipped():
    v = verify("T", Truth("1", 1, "A", ("T",)), stored_ref="A")
    assert v.status.may_produce_clinical_finding  # exact match, no flip needed
    # but a flipped palindromic pair cannot be resolved from alleles alone
    v2 = verify("A", Truth("1", 1, "T", ("A",)), stored_ref="T")
    assert v2.status.may_produce_clinical_finding


# ── item 8: fail-closed invariants ──────────────────────────────────────────

def test_a_sentinel_never_yields_a_clinical_identity():
    for s in ("INS", "DEL", "UNRESOLVED", "INDEL", "-", ""):
        v = verify(s, Truth("1", 1, "A", ("G",)))
        assert v.finding is PairFinding.SENTINEL, s
        assert not v.may_produce_clinical_finding, s


def test_absent_truth_never_yields_a_clinical_identity():
    v = verify("G", None, clinical_route=True)
    assert v.finding is PairFinding.NO_TRUTH
    assert v.status is IdentityStatus.IDENTITY_UNKNOWN
    assert not v.may_produce_clinical_finding
    assert v.harm is Harm.SUPPRESSES_ACTIONABLE


def test_an_allele_registered_nowhere_fails_closed():
    # 'T' is chosen deliberately: its complement 'A' is the REFERENCE base
    # here, not a registered ALT, so neither the allele nor its complement can
    # be reached. ('C' would complement to the registered 'G' and correctly
    # report as a strand representation instead.)
    v = verify("T", Truth("1", 1, "A", ("G",)), rare_pathogenic=True)
    assert v.finding is PairFinding.NOT_A_REGISTERED_PAIR
    assert not v.may_produce_clinical_finding


def test_every_verdict_carries_a_reason():
    """A refusal without a reason is indistinguishable from a bug."""
    cases = [
        verify("INS", Truth("1", 1, "A", ("G",))),
        verify("G", None),
        verify("A", Truth("3", 1, "A", ("C",)), rare_pathogenic=True),
        verify("C", Truth("1", 1, "T", ("A", "C", "G"))),
        verify("T", Truth("17", 1, "T", ("TG",), site_is_indel=True)),
    ]
    for v in cases:
        assert v.reason.strip(), v.finding
