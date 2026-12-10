# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Requested-locus accounting, and the arithmetic that produced "100% callable".

THE MEASURED DEFECT. A 30x WGS run reported "QC: Excellent, callability 100%"
while Y-DNA degraded, mtDNA collapsed toward the reference haplogroup, ABO
went inconclusive, and exploratory panels said "Not tested on this chip". All
one mistake:

    callable_fraction = rows_found / rows_found  ==  100%

In a block-compressed WGS VCF the explicit rows are mostly the NON-REFERENCE
subset, so scoring only those measures ascertainment, not coverage.
"""
from __future__ import annotations

import pytest

from core.panel_coverage import (LocusOutcome, PanelCoverage, Resolution,
                                 high_confidence_permitted, phrase)


def _cov(*pairs, source="wgs", name="demo"):
    return PanelCoverage(name, source, tuple(
        LocusOutcome(f"rs{i}", r) for i, r in enumerate(pairs)))


# ── the denominator ──────────────────────────────────────────────────────

def test_the_denominator_is_requested_loci_not_rows_found() -> None:
    """The whole bug in one assertion. Two of five answered is 40%, not
    100%, however many rows the file happened to contain."""
    c = _cov(Resolution.EXPLICIT_VARIANT,
             Resolution.REFERENCE_BLOCK_HOM_REF,
             Resolution.NO_COVERAGE, Resolution.NO_COORDINATE,
             Resolution.PANEL_DEFINES_NO_LOCUS)
    assert c.requested_loci == 5
    assert c.called == 2
    assert c.callable_fraction == 0.4


def test_an_empty_panel_is_not_fully_covered() -> None:
    """Returning 1.0 for zero requested loci is how a panel that asked
    nothing reported perfect callability."""
    assert PanelCoverage("empty").callable_fraction == 0.0


def test_a_block_resolved_hom_ref_counts_as_called() -> None:
    """The point of block resolution: a hom-ref IS a result."""
    assert Resolution.REFERENCE_BLOCK_HOM_REF.is_called
    assert _cov(Resolution.REFERENCE_BLOCK_HOM_REF).callable_fraction == 1.0


def test_only_explicit_rows_would_have_scored_one_hundred_percent() -> None:
    """Negative control reproducing the old arithmetic, so the fix is shown
    to differ from it rather than merely asserted."""
    outcomes = (Resolution.EXPLICIT_VARIANT, Resolution.EXPLICIT_VARIANT,
                Resolution.NO_COVERAGE, Resolution.NO_COVERAGE,
                Resolution.NO_COORDINATE)
    c = _cov(*outcomes)
    explicit_only = [o for o in c.outcomes
                     if o.resolution is Resolution.EXPLICIT_VARIANT]
    old_way = len(explicit_only) / len(explicit_only)
    assert old_way == 1.0, "the old denominator"
    assert c.callable_fraction == 0.4, "the correct one"


# ── the gap taxonomy ─────────────────────────────────────────────────────

def test_a_missing_coordinate_is_not_a_sequencing_failure() -> None:
    """348 of 486 requested rsIDs have no coordinate in this repository. A
    reference block is addressed BY POSITION, so those cannot be resolved
    at all — and blaming the sequencing misdirects the reader."""
    assert Resolution.NO_COORDINATE.is_our_gap
    assert not Resolution.NO_COORDINATE.is_sequencing_gap


def test_a_gene_only_panel_row_is_not_a_coverage_failure() -> None:
    assert Resolution.PANEL_DEFINES_NO_LOCUS.is_our_gap
    assert not Resolution.PANEL_DEFINES_NO_LOCUS.is_sequencing_gap


def test_real_coverage_failures_are_still_counted_as_such() -> None:
    for r in (Resolution.NO_COVERAGE, Resolution.LOW_QUALITY,
              Resolution.AMBIGUOUS):
        assert r.is_sequencing_gap and not r.is_our_gap, r


def test_the_two_gap_kinds_are_reported_separately() -> None:
    d = _cov(Resolution.NO_COVERAGE, Resolution.NO_COORDINATE,
             Resolution.PANEL_DEFINES_NO_LOCUS).as_dict()
    assert d["sequencing_gaps"] == 1
    assert d["reference_data_gaps"] == 2
    assert d["unresolved_loci"] == 3


@pytest.mark.parametrize("r", list(Resolution))
def test_every_resolution_is_exactly_one_of_called_gap_or_neither(r) -> None:
    assert not (r.is_called and r.is_sequencing_gap)
    assert not (r.is_called and r.is_our_gap)
    assert not (r.is_sequencing_gap and r.is_our_gap)


# ── source-aware wording ─────────────────────────────────────────────────

def test_wgs_never_says_not_tested_on_this_chip() -> None:
    """True for an array, FALSE for a 30x genome, and it told the reader
    the opposite of what happened."""
    for r in Resolution:
        assert "chip" not in phrase(r, "wgs").lower(), r


def test_an_array_may_still_say_not_tested_on_this_chip() -> None:
    assert phrase(Resolution.NO_COVERAGE, "array") == \
        "Not tested on this chip"


@pytest.mark.parametrize("src", ["array", "chip", "23andMe", "AncestryDNA"])
def test_array_sources_are_recognised(src) -> None:
    assert phrase(Resolution.NO_COVERAGE, src) == "Not tested on this chip"


def test_block_resolution_says_so_explicitly() -> None:
    s = phrase(Resolution.REFERENCE_BLOCK_HOM_REF, "wgs")
    assert "homozygous-reference" in s and "reference block" in s


def test_a_missing_coordinate_says_it_is_a_reference_data_gap() -> None:
    s = phrase(Resolution.NO_COORDINATE, "wgs")
    assert "not a sequencing gap" in s


def test_every_resolution_has_a_phrase_in_both_modes() -> None:
    """A distinction only a machine can see is not a disclosure."""
    for r in Resolution:
        for src in ("wgs", "array"):
            assert phrase(r, src).strip(), (r, src)


# ── the high-confidence guard ────────────────────────────────────────────

def test_fifteen_of_fifteen_explicit_rows_is_not_high_confidence() -> None:
    """The exact PRS failure: 15 non-reference rows surfaced by the VCF
    were read as a complete panel."""
    outcomes = [LocusOutcome(f"rs{i}", Resolution.EXPLICIT_VARIANT)
                for i in range(15)]
    outcomes += [LocusOutcome(f"rsx{i}", Resolution.NO_COORDINATE)
                 for i in range(85)]
    ok, why = high_confidence_permitted(PanelCoverage("prs", "wgs",
                                                      tuple(outcomes)))
    assert ok is False
    assert "15/100" in why and "below" in why


def test_high_confidence_is_permitted_when_the_panel_really_is_covered(
) -> None:
    """Negative control: the guard is not simply refusing everything."""
    outcomes = [LocusOutcome(f"rs{i}",
                             Resolution.REFERENCE_BLOCK_HOM_REF)
                for i in range(90)]
    outcomes += [LocusOutcome(f"rsx{i}", Resolution.NO_COVERAGE)
                 for i in range(10)]
    ok, why = high_confidence_permitted(PanelCoverage("prs", "wgs",
                                                      tuple(outcomes)))
    assert ok is True and "90/100" in why


def test_an_empty_panel_cannot_claim_high_confidence() -> None:
    ok, why = high_confidence_permitted(PanelCoverage("empty"))
    assert ok is False and "nothing to be confident about" in why


def test_the_denominator_rule_travels_with_the_payload() -> None:
    rule = _cov(Resolution.EXPLICIT_VARIANT).as_dict()["denominator_rule"]
    assert "not rows found" in rule
    assert "ascertainment" in rule
