# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""RC7c3: the OXTR empathy row keeps its sentences and gains a labeled meta-analysis note. (The neurochemistry intro is as it was: the project's 12-04 rule leaves the cognitive panel untouched.)"""
from __future__ import annotations

from report.pages.polygenic import build_traits_html
from risk import traits
from tests.unit.test_neurochemistry import _df


def _row(gt):
    return traits._trait_empathy(_df({"rs53576": gt}))


def test_the_row_sentences_are_unchanged_and_the_note_is_added():
    gg, ag, aa = _row("GG"), _row("AG"), _row("AA")
    assert gg["result"] == "Higher empathic accuracy tendency" and gg["detail"] == "Modest effect; lived experience dominates." and gg["evidence"] == "OXTR: GG"
    assert ag["result"] == "Intermediate empathy tendency" and aa["result"] == "Lower empathy tendency (modest effect)"
    for r in (gg, ag, aa):
        assert r["note"].startswith("Published research note:") and "48-effect meta-analysis (N 17,559)" in r["note"] and "PMID 23921259" in r["note"]


def test_a_row_that_was_not_called_has_no_note():
    assert "note" not in traits._trait_empathy(_df({"rs4680": "GA"}))


def test_the_note_is_printed_beside_the_row():
    html = build_traits_html({"predictions": [_row("GG")]})
    assert "Higher empathic accuracy tendency" in html and "found no overall OXTR rs53576 association" in html
