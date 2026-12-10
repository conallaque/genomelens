# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E18 (found by the first print-overflow check of the rebased stack, 2026-11-26): the page header's title line is wider than the printed page.

The layout stylesheet sets the header's title and date on one unbreakable row. With v2.0's longer version label ("GenomeLens v2.0 (release candidate) (report format 6.23.0)") that row was 710 px
in the 688 px printable width of A4 (E4 had measured no wide box). On paper the row may wrap. The real page header is measured in Chromium with print media at the printable width; the same
fixture on the stylesheet without the rule fails. Skipped without Playwright's Chromium. Synthetic inputs only."""
from __future__ import annotations

import contextlib
import io
import tempfile
from pathlib import Path

import pytest

from report.components.report_css import REPORT_CSS
from report.components.report_layout_css import LAYOUT_CSS

PRINTABLE = 688
_JS = """() => [...document.querySelectorAll('.hdr, .hdr *, .hdr-sub, .hdr-sub *, .disc')].map(e => { const r = e.getBoundingClientRect();
  return {cls: String(e.className), right: Math.round(r.right), width: Math.round(r.width)}; })"""


def _widest(css: str) -> list[dict]:
    try:
        from playwright.sync_api import sync_playwright
    except ImportError:
        pytest.skip("Playwright is not installed")
    with contextlib.redirect_stdout(io.StringIO()):
        from report import assemble
    header = assemble._page_header(ai_tier_note="", dna_filename="t", qc_chip="<span class='qc-chip'>QC: Fair</span>", report_date="November 26, 2026 at 03:46")
    html = (f"<!DOCTYPE html><html><head><meta charset='utf-8'><style>{css}</style><style>{LAYOUT_CSS}</style></head><body>{header}</div></body></html>")
    with tempfile.TemporaryDirectory() as td, sync_playwright() as pw:
        path = Path(td) / "h.html"
        path.write_text(html, encoding="utf-8")
        try:
            browser = pw.chromium.launch()
        except Exception as e:      # no browser binary on this machine
            pytest.skip(f"Chromium is not available: {e}")
        page = browser.new_context(viewport={"width": PRINTABLE, "height": 900}).new_page()
        page.emulate_media(media="print")
        page.goto(path.as_uri(), wait_until="load")
        rows = page.evaluate(_JS)
        browser.close()
    return [r for r in rows if r["right"] > PRINTABLE]


def test_the_page_header_fits_the_printed_width():
    assert _widest(REPORT_CSS) == []


def test_the_title_line_was_wider_than_the_page_without_the_rule():
    old = REPORT_CSS.replace("  .hdr-line{flex-wrap:wrap}\n", "")
    assert old != REPORT_CSS
    assert any("hdr-line" in r["cls"] for r in _widest(old))
