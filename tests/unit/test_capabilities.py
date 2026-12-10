# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Capability accounting: unsupported must never read as absent.

WHY. The most dangerous thing a genomic report can do is let an unexamined
locus look like a negative result. The small-variant version of that failure
was already found and fixed -- "Not on chip (cannot determine)" was printed for
positions that had in fact been sequenced -- by making the evidence state a
computed value instead of a fixed sentence.

This module is the same discipline one level up, for whole variant CLASSES. A
class this software does not interpret must be reported as unexamined, and the
wording is stored next to the state so it cannot drift into implying absence.
"""
from __future__ import annotations

import pytest

from core.capabilities import (BY_NAME, CAPABILITIES, Capability,
                               CapabilityState, may_report_absence, summary)


def test_only_full_support_permits_a_negative_claim():
    """PARTIAL is excluded deliberately: partial detection is what produces a
    confident-looking negative about something never examined."""
    assert CapabilityState.SUPPORTED.supports_negative_claim
    assert not CapabilityState.PARTIAL.supports_negative_claim
    assert not CapabilityState.UNSUPPORTED.supports_negative_claim


def test_every_class_declares_the_whole_chain():
    """Detection alone is not capability. A class is only supported when
    identity, clinical mapping and the economic route all exist."""
    assert len(CAPABILITIES) >= 9
    for c in CAPABILITIES:
        assert c.detection.strip(), c.name
        assert c.identity.strip(), c.name
        assert c.clinical.strip(), c.name
        assert c.economic.strip(), c.name


def test_unsupported_classes_state_that_absence_is_not_implied():
    for c in CAPABILITIES:
        if c.state is CapabilityState.UNSUPPORTED:
            w = c.negative_claim_wording.lower()
            assert "not assessed" in w or "not examined" in w, c.name
            assert "says nothing about whether" in w, (
                f"{c.name}: unsupported wording must explicitly disclaim "
                f"absence, not merely omit a claim")


def test_partial_classes_name_their_gap():
    """A gap that is not named gets averaged away in a reader's head."""
    for c in CAPABILITIES:
        if c.state is CapabilityState.PARTIAL:
            assert len(c.limitation) > 40, c.name


@pytest.mark.parametrize("name,expected", [
    ("SNVs", True),
    ("Small indels", False),
    ("Structural variants", False),
    ("CNVs", False),
    ("PGx haplotypes", False),
    ("Repeat expansions", False),
])
def test_absence_may_only_be_reported_where_earned(name, expected):
    assert may_report_absence(name) is expected


def test_small_indels_cannot_report_absence():
    """The measured reason: a reference block from a pileup caller does not
    exclude a repeat-context indel, which is why such targets resolve
    UNRESOLVED in the report rather than negative."""
    c = BY_NAME["Small indels"]
    assert c.state is CapabilityState.PARTIAL
    assert not c.supports_negative_claim
    assert "reference block" in c.limitation


def test_structural_variants_and_cnvs_are_honestly_unsupported():
    for n in ("Structural variants", "CNVs"):
        c = BY_NAME[n]
        assert c.state is CapabilityState.UNSUPPORTED
        assert not c.supports_negative_claim


def test_generic_cnv_support_is_not_claimed_as_a_star_allele_caller():
    """Guards a specific overclaim: copy-number detection at a locus is not
    the same as calling a diplotype that needs phase and copy number together.
    """
    c = BY_NAME["CNVs"]
    assert "star-allele" in c.limitation.lower()
    assert "CYP2D6" in c.limitation


def test_pgx_records_that_a_star_allele_is_a_haplotype():
    c = BY_NAME["PGx haplotypes"]
    assert c.state is CapabilityState.PARTIAL
    assert "haplotype" in c.limitation.lower()
    assert "phase" in c.limitation.lower() or "copy number" in c.limitation.lower()


def test_hla_distinguishes_a_tag_from_a_typed_result():
    c = BY_NAME["HLA types"]
    assert "tag" in c.detection.lower()
    assert "not" in c.limitation.lower() and "typing" in c.limitation.lower()
    assert "not HLA typing" in c.negative_claim_wording


def test_summary_partitions_every_class_exactly_once():
    s = summary()
    total = sum(len(v) for v in s.values())
    assert total == len(CAPABILITIES)
    assert len({n for v in s.values() for n in v}) == len(CAPABILITIES)


def test_a_new_class_defaults_to_no_negative_claim():
    """Adding a capability must not accidentally grant it the right to report
    an absence."""
    c = Capability("Made-up class", CapabilityState.UNSUPPORTED,
                   detection="x", identity="x", clinical="x", economic="x")
    assert not c.supports_negative_claim
    assert not may_report_absence("Made-up class")   # not registered at all
