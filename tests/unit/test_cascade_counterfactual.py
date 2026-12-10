# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The FH cascade arm must not acquire a value by flattening its structure.

Two published findings make a naive cascade valuation wrong in the same
direction -- too high -- and both are easy to lose:

  PMID:34485965  cascade genetic testing is cost-effective for FIRST-degree
                 relatives under 40 and SECOND-degree under 10, and is "not
                 beneficial or cost-effective" in more distant relatives.
                 The 1.33 reachable-relatives count carries no degree or age
                 structure, so multiplying it by a flat per-relative value
                 prices relatives the literature says are worth nothing.

  PMID:39327612  cascade screening is $49,630/QALY against NO screening, but
                 genetic ascertainment against the standard-of-care LIPID
                 cascade is $519,813/QALY. This engine measures the genomic
                 increment, so the second number is the relevant one and it
                 is an order of magnitude worse.
"""
import pytest

from econ.cascade_value import CASCADE_PATHWAYS

FH = CASCADE_PATHWAYS["cascade:apob:familial_hypercholesterolemia"]


def test_the_per_relative_value_is_still_refused():
    """An ICER is not a value. Converting one needs a willingness-to-pay
    threshold, and this engine does not assert a WTP on the reader's
    behalf."""
    assert FH.value_per_actionable_relative is None
    assert FH.expected_value is None
    assert "value per actionable relative" in FH.unresolved_links


def test_the_relatedness_and_age_structure_is_recorded():
    """A flat per-relative value applied to 1.33 reachable relatives would
    price second-cousins the source says are worth nothing."""
    notes = FH.notes or ""
    assert "PMID:34485965" in notes
    for token in ("first-degree", "second-degree", "more distant"):
        assert token.lower() in notes.lower(), f"missing {token!r}"
    assert "must not be multiplied by a flat per-relative value" in notes


def test_the_lipid_cascade_counterfactual_is_recorded():
    """THE ONE MOST LIKELY TO BE LOST. $49,630/QALY is the citable,
    attractive number and it answers the wrong question: it compares cascade
    screening to NO screening. Standard care is a lipid panel."""
    notes = FH.notes or ""
    assert "PMID:39327612" in notes
    assert "519,813" in notes, (
        "the genetic-vs-lipid ICER is the figure this engine needs")
    assert "49,630" in notes, (
        "the contrasting no-screening figure should be present so a reader "
        "sees why it is not the one used")


def test_the_reachable_relative_count_stays_uptake_inclusive():
    """Kerr's denominator is relatives TESTED, so applying a separate uptake
    would discount the arm twice."""
    assert FH.relatives_are_uptake_inclusive is True
    assert FH.expected_reachable_relatives == pytest.approx(1.33)
    assert "28387827" in (FH.relatives_source or "")
