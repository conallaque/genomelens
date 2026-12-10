# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Engine phrases a page prints cut short or with an escaped apostrophe still reach the reader in words (full public run, 2026-11-17).

The model audit's table of unclassified reasons prints each reason up to its first colon, and its renderer escapes the apostrophe
("panel&#x27;s"). Neither form matched the full NAT2 sentence in `report/reader_text.py`, so only the shorter phrases applied and
left half a sentence on 19 public genomes' main reports and public pages: "... without phase; the three-marker panel's
three-marker (*5/*6/*7), phase-unaware inference does not route a drug decision. Missing input". A research reason also printed the
constant "NOT_FOUND".
"""
from report.reader_text import reader_text

CUT = ("NAT2 is not called by the PGx module; the detox panel's three-marker (*5/*6/*7), phase-unaware inference does not route a "
       "drug decision. Missing input")
READER = ("NAT2 is inferred here from three markers (*5/*6/*7) without phase, which is not a prescribing-grade genotype, so no "
          "drug decision is valued. Missing input")


def test_the_reason_cut_at_its_colon_reads_as_one_sentence():
    for q in ("'", "&#x27;", "&#39;"):
        out = reader_text(f"<td>{CUT.replace(chr(39), q)}</td>")
        assert out == f"<td>{READER}</td>", (q, out)
        assert "does not route" not in out and "three-marker panel" not in out


def test_the_full_sentence_with_an_escaped_apostrophe_reads_as_one_sentence():
    full = CUT + ": a PGx-grade NAT2 genotype"
    out = reader_text(f"<p>{full.replace(chr(39), '&#x27;')}</p>")
    assert out == f"<p>{READER}: a prescribing-grade NAT2 genotype</p>"


def test_a_search_that_found_nothing_is_said_in_words():
    out = reader_text("<li>no source publishes abacavir&#x27;s share; a verified NOT_FOUND rather than an unexamined gap</li>")
    assert out == "<li>no source publishes abacavir&#x27;s share; searched for and not found, rather than left unexamined</li>"


def test_still_idempotent():
    once = reader_text(f"<td>{CUT}</td><td>{CUT.replace(chr(39), '&#x27;')}</td>")
    assert reader_text(once) == once
