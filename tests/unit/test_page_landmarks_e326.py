# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E-326: every page a run writes has one main landmark, and the emergency card has its one h1.

Of the other pages of a comprehensive run, 16 had no `<main>` (axe `landmark-one-main`, `region`). The landmark is added where every page
passes (`report.reader_text.reader_text` -> `report.accessibility.main_landmark`), so a page that has none gets one around its body."""
from __future__ import annotations

import re

from report.accessibility import main_landmark
from report.reader_text import reader_text


def _text(h):
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", h)).strip()


def test_a_page_without_main_gets_one_around_its_body_and_nothing_else_changes():
    page = '<!doctype html><html><head><style>p{color:red}</style></head><body class="x"><h1>T</h1><p>One &amp; two.</p></body></html>'
    out = main_landmark(page)
    assert out == ('<!doctype html><html><head><style>p{color:red}</style></head><body class="x"><main id="page-main"><h1>T</h1>'
                   '<p>One &amp; two.</p></main></body></html>')
    assert _text(out) == _text(page)


def test_a_page_with_main_and_a_fragment_without_a_body_are_left_alone():
    with_main = "<html><body><header><h1>T</h1></header><main id='x'><p>a</p></main></body></html>"
    assert main_landmark(with_main) == with_main
    assert main_landmark("<section><h2>a</h2></section>") == "<section><h2>a</h2></section>"
    assert main_landmark("") == ""
    once = main_landmark("<html><body><p>a</p></body></html>")
    assert main_landmark(once) == once and once.count("<main") == 1


def test_the_write_boundary_adds_it():
    assert '<main id="page-main">' in reader_text("<html><body><h1>T</h1><p>a</p></body></html>")


def test_the_emergency_card_has_one_h1_and_a_main_landmark():
    from pathlib import Path
    src = (Path(__file__).resolve().parents[2] / "core" / "emergency_card.py").read_text(encoding="utf-8")
    assert src.count('<h1 class="ec-title-main">Emergency Medical Genetics Card</h1>') == 1
    assert ".ec-title-main{{margin:0;" in src, "drawn as the div it was: no h1 margin"


def test_the_pharmacogenomic_cards_written_beside_the_report_have_their_landmark(tmp_path):
    from core import artifact_emission as ae
    from report import pgx_cards
    ae.establish(established_by="test_page_landmarks_e326", classification=ae.DataClassification.SYNTHETIC_PUBLIC, private_roots=[tmp_path])
    try:
        pgx = {"gene_results": {}, "actionable_findings": [], "pgx_summary": {}}
        wallet, plist = pgx_cards.write_cards(pgx, tmp_path, date="2026-11-28")
    finally:
        ae.reset()
    for f in (wallet, plist):
        html = f.read_text(encoding="utf-8")
        assert html.count('<main id="page-main">') == 1, f.name


def test_the_build_stamp_of_a_companion_page_sits_inside_its_main_landmark():
    from pipeline.common import _stamp_html
    out = _stamp_html("<html><body><h1>T</h1><p>a</p></body></html>")
    i, j, k = out.index('<main id="page-main">'), out.index("GENOMELENS-BUILD:"), out.index("</main>")
    assert i < j < k
    assert "color:var(--muted);" in out          # no fallback gray: without the token the stamp inherits the page's text color
