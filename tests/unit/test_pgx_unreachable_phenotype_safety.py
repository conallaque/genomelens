# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A dosing instruction the data cannot support must be withheld.

CYP2D6's activity score has a ceiling of 2.0 against an ultrarapid threshold
of 2.25, so UM is unreachable from SNV/indel data. The module disclosed that
and then served the normal-metabolizer row unchanged: "Standard dosing." for
codeine, beside its own UM row reading "AVOID ... Lethal in children
post-tonsillectomy". A true ultrarapid metabolizer was labeled NM and told to
proceed. The disclosure sat next to the instruction and did not change it.
"""

import pytest

from pgx.core import _guard_unreachable_recommendations as guard


CODEINE = {"drug": "Codeine, Tramadol",
           "NM": "Standard dosing.",
           "UM": "AVOID — dangerously high morphine levels."}
SSRI = {"drug": "Paroxetine, Fluoxetine, Venlafaxine (SSRIs/SNRIs)",
        "NM": "Standard dosing.",
        "UM": "May need higher dose."}


def test_a_prodrug_opioid_instruction_is_withheld_at_the_ceiling():
    out = guard([CODEINE], "NM", ["UM"])[0]
    assert "Standard dosing" not in out["NM"]
    assert "No dosing recommendation" in out["NM"]


def test_the_withheld_instruction_explains_the_reversal():
    """Not a generic caveat: the reader must learn WHY this drug differs."""
    out = guard([CODEINE], "NM", ["UM"])[0]
    assert "copy-number" in out["NM"]
    assert "reverses" in out["NM"] or "reverse" in out["NM"]


def test_a_drug_whose_advice_merely_refines_is_left_alone():
    """Over-suppression is its own harm. For an SSRI the UM action refines the
    dose rather than reversing it, so the NM instruction remains useful."""
    assert guard([SSRI], "NM", ["UM"])[0]["NM"] == "Standard dosing."


def test_nothing_is_withheld_when_every_band_is_reachable():
    """Anti-vacuity: with no unreachable band the guard must not fire."""
    assert guard([CODEINE], "NM", [])[0]["NM"] == "Standard dosing."
    assert guard([CODEINE], "NM", None)[0]["NM"] == "Standard dosing."


def test_a_reached_poor_metabolizer_row_is_untouched():
    """A PM call carries no ceiling ambiguity; its AVOID must survive."""
    rec = {"drug": "Codeine, Tramadol", "PM": "AVOID. Pro-drugs require CYP2D6.",
           "NM": "Standard dosing."}
    # at_ceiling=False: a PM call sits at the opposite end of the activity
    # scale from UM, so the unreachable top band casts no doubt on it.
    assert "AVOID" in guard([rec], "PM", ["UM"], at_ceiling=False)[0]["PM"]


def test_the_guard_does_not_mutate_the_shared_definition():
    """The recommendation tables are module-level and shared across runs."""
    original = dict(CODEINE)
    guard([CODEINE], "NM", ["UM"])
    assert CODEINE == original, "the gene definition was mutated in place"
