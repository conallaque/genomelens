# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The mitochondrial section says what the scan can find at the depth of THIS run (D24b, ledger E-040).

WHAT THE REPORT SAID. "Detection floor 1%" at every depth, and, below 100x only, "a variant at a few percent cannot be told from noise". The first
is true only far above 1,000x and the second understates the problem: measured on six public samples (D24, `docs/evidence/MT-READ-DEPTH.md`), at
about 200x a variant at 10% to 50% of reads was found again in 75% of reduced-depth scans, at 100x in 75% and at 50x in 54%, and a variant of 15%
was missed in every scan at 100x and 200x. The sentence said the scan could not tell a variant from noise; the truth is that it misses real variants.
The contamination check printed "ND" and nothing else, at a depth (20x and below) where it says so 89% to 100% of the time.

THE WORDING FOLLOWS THE MEASURED TABLE, which is kept in `risk/mito_interpret.DEPTH_RELIABILITY` and tied to the evidence file by the first test, so a
change to either one shows. The depth of a run picks the deepest tested depth at or below it.
"""
from __future__ import annotations

import html as _html
import json
import re
from pathlib import Path

import pytest

from core.mito_reads import MitoScan, MtVariant
from report.pages.read_scans import render_read_scans_section
from risk import mito_interpret as M
from risk import read_findings

EVIDENCE = Path(__file__).resolve().parents[2] / "docs" / "evidence" / "MT-READ-DEPTH.json"


def _visible(h: str) -> str:
    return re.sub(r"\s+", " ", _html.unescape(re.sub(r"<[^>]+>", " ", re.sub(r"<(style|script)[^>]*>.*?</\1>", " ", h, flags=re.S))))


def _page(depth, *, variants=(), contamination="NO") -> str:
    scan = MitoScan("called", tuple(variants), haplogroup="H2a2a", haplogroup_quality=1.0, contamination=contamination, mean_depth=depth)
    return _visible(render_read_scans_section(read_findings.build(None, scan, None)))


def test_the_table_the_report_reads_is_the_one_the_evidence_gives():
    evidence = json.loads(EVIDENCE.read_text())
    assert M.reliability_from_evidence(evidence) == M.DEPTH_RELIABILITY
    assert [r["depth"] for r in M.DEPTH_RELIABILITY] == evidence["depths"] == sorted(evidence["depths"], reverse=True)


@pytest.mark.parametrize("depth,floor", [(9000, 0.01), (5000, 0.01), (2500, 0.01), (1200, 0.02), (600, 0.02), (300, 0.5), (150, 0.5), (40, 0.5), (5, 0.5)])
def test_the_detection_floor_follows_the_depth_of_the_run(depth, floor):
    assert M.interpret(MitoScan("called", (), mean_depth=float(depth)))["detection_floor"] == floor


def test_a_scan_with_no_measured_depth_states_no_floor_and_no_note():
    reading = M.interpret(MitoScan("called", ()))
    assert reading["detection_floor"] is None and reading["depth_note"] is None
    assert "no depth was measured" in _page(None)


def test_below_the_depth_where_variants_are_found_the_note_gives_the_measured_numbers_and_the_old_sentence_is_gone():
    t = _page(150.0)
    assert "cannot be told from noise" not in t
    # the 100x row: 75% of the variants at 10% to 50% and 17% of those at 2% to 5% were found again, the level error at the 95th percentile 7 points
    assert "At about 150x" in t and "10% to 50% of reads was found again in 75%" in t and "2% to 5% in 17%" in t
    assert "off by 7 percentage points or more" in t and "reliably found again at this depth" in t


def test_a_deep_run_gets_no_note_and_the_floor_it_earned():
    t = _page(9000.0)
    assert "reduced-depth test scans" not in t and "reliably found again at this depth" in t and "about 1.0%" in t


def test_a_run_below_the_shallowest_depth_tested_says_so():
    note = M.interpret(MitoScan("called", (), mean_depth=6.0))["depth_note"]
    assert "below the lowest depth tested" in note


def test_a_variant_below_the_level_found_reliably_is_marked_to_confirm_and_one_above_it_is_not():
    v = (MtVariant(3243, "A", "G", 0.30, 150, False),)
    shallow = M.interpret(MitoScan("called", v, mean_depth=150.0))
    deep = M.interpret(MitoScan("called", v, mean_depth=9000.0))
    assert shallow["findings"][0]["near_floor"] is True and deep["findings"][0]["near_floor"] is False
    assert "Below the level this scan reliably finds at this depth" in _page(150.0, variants=v)
    assert "Below the level this scan reliably finds" not in _page(9000.0, variants=v)
    # a variant at a few percent keeps its old wording on a deep run
    assert "At a few percent of reads" in _page(9000.0, variants=(MtVariant(3243, "A", "G", 0.03, 8000, False),))


def test_a_contamination_check_that_was_not_determined_is_explained_and_not_printed_as_ND():
    t = _page(15.0, contamination="ND")
    assert "contamination check: not determined" in t and "too little depth" in t
    assert "check: ND" not in t
    assert "contamination check: NO" in _page(9000.0, contamination="NO")
