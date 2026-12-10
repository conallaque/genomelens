# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E14 (ledger E-315; the neurodevelopment check's E-411, 2026-11-25): paper is light, whatever the browser's color scheme.

Printed from a browser set to dark mode, the report kept the dark theme's tokens: the print block forced the body white and black, but every element colored by a token kept its dark-theme
value. The caveat box's bold lead printed light on a light box (the project's case), muted text and links printed pale on white, and black text sat on dark cards. Measured in Chromium with
print media on the last full synthetic render, 1,896 of 7,489 text elements were below 4.5:1 with a dark browser and 14 with a light one; the program's own PDF export prints light, so its
PDFs were never affected. The light theme's tokens and its light-page rules now apply in print, and the rules that paint something dark for a dark page are for the screen only (8 elements are
below 4.5:1 in either scheme after the fix, the fixed inline colors of E-311). These tests hold the stylesheet by its text, and measure a fixture (the real page header, with the caveat box) in
Chromium with print media in both schemes; each fails on the stylesheet at E13. Skipped without Playwright's Chromium. Synthetic inputs only."""
from __future__ import annotations

import contextlib
import io
import re
import tempfile
from pathlib import Path

import pytest

from report.components.report_css import REPORT_CSS
from report.components.report_layout_css import LAYOUT_CSS

AA = 4.5
LIGHT_ON_PAPER = re.compile(r"@media\s*\(\s*prefers-color-scheme\s*:\s*light\s*\)\s*,\s*print\s*\{")
DARK_PRELUDE = re.compile(r"@media([^{]*prefers-color-scheme\s*:\s*dark[^{]*)\{")


# ── the stylesheet's text ────────────────────────────────────────────────────────────────────────────────────────────────
def test_the_light_themes_tokens_and_page_rules_apply_on_paper():
    """Both blocks written for a light page, the tokens and the pale-gray remap, name print as well as the light scheme."""
    assert len(LIGHT_ON_PAPER.findall(REPORT_CSS)) == 2, "the light tokens and the light page's pale-gray remap both apply in print"
    start = LIGHT_ON_PAPER.search(REPORT_CSS).end()
    assert ":root" in REPORT_CSS[start:start + 40] and "--txt:#1f2328" in REPORT_CSS[start:start + 400], "the first is the light theme's tokens"


def test_what_is_painted_dark_for_a_dark_page_is_for_the_screen_only():
    for name, css in (("report", REPORT_CSS), ("layout", LAYOUT_CSS)):
        for prelude in DARK_PRELUDE.findall(css):
            assert prelude.strip().startswith("screen and"), f"{name} stylesheet: a dark-scheme rule that also applies on paper: @media{prelude}"
    assert len(DARK_PRELUDE.findall(REPORT_CSS)) >= 2, "non-vacuity: the report stylesheet has dark-scheme rules (the ROH ideogram and the local-ancestry painting)"


# ── in Chromium, print media, both schemes ──────────────────────────────────────────────────────────────────────────────
_JS = r"""
() => {
  const parse = (s) => { const m = s.match(/rgba?\(([^)]+)\)/); if (!m) return null;
    const p = m[1].split(',').map(x => parseFloat(x)); return {r: p[0], g: p[1], b: p[2], a: p.length > 3 ? p[3] : 1}; };
  const over = (t, b) => ({r: t.r * t.a + b.r * (1 - t.a), g: t.g * t.a + b.g * (1 - t.a), b: t.b * t.a + b.b * (1 - t.a), a: 1});
  const lin = (v) => { v /= 255; return v <= 0.03928 ? v / 12.92 : Math.pow((v + 0.055) / 1.055, 2.4); };
  const lum = (c) => 0.2126 * lin(c.r) + 0.7152 * lin(c.g) + 0.0722 * lin(c.b);
  const ratio = (a, b) => { const x = lum(a), y = lum(b); return ((x > y ? x : y) + 0.05) / ((x > y ? y : x) + 0.05); };
  const out = [];
  for (const el of document.querySelectorAll('.hdr, .hdr *, .hdr-sub, .hdr-sub *, .disc, .disc *')) {
    if (![...el.childNodes].some(n => n.nodeType === 3 && n.textContent.trim())) continue;
    const chain = []; for (let e = el; e; e = e.parentElement) chain.push(e);
    let bg = {r: 255, g: 255, b: 255, a: 1};
    for (let i = chain.length - 1; i >= 0; i--) { const c = parse(getComputedStyle(chain[i]).backgroundColor); if (c && c.a > 0) bg = over(c, bg); }
    const f = parse(getComputedStyle(el).color);
    out.push({tag: el.tagName, cls: String(el.className), text: el.textContent.trim().slice(0, 30), ratio: Math.round(ratio(over(f, bg), bg) * 100) / 100});
  }
  const paint = document.querySelector('.la-paint, .roh-ideogram');
  return {texts: out, paint: paint ? getComputedStyle(paint).backgroundColor : null};
}
"""


def _fixture(css: str) -> str:
    with contextlib.redirect_stdout(io.StringIO()):
        from report import assemble
    header = assemble._page_header(ai_tier_note="", dna_filename="t", qc_chip="", report_date="d")
    return (f"<!DOCTYPE html><html><head><meta charset='utf-8'><style>{css}</style><style>{LAYOUT_CSS}</style></head><body>"
            f"{header}<div class='la-paint' style='min-height:20px'>painted</div></div></body></html>")


def _measure(scheme: str, css: str = REPORT_CSS) -> dict:
    try:
        from playwright.sync_api import sync_playwright
    except ImportError:
        pytest.skip("Playwright is not installed")
    with tempfile.TemporaryDirectory() as td, sync_playwright() as pw:
        path = Path(td) / "p.html"
        path.write_text(_fixture(css), encoding="utf-8")
        try:
            browser = pw.chromium.launch()
        except Exception as e:      # no browser binary on this machine
            pytest.skip(f"Chromium is not available: {e}")
        page = browser.new_context(viewport={"width": 688, "height": 900}, color_scheme=scheme).new_page()
        page.emulate_media(media="print")
        page.goto(path.as_uri(), wait_until="load")
        out = page.evaluate(_JS)
        browser.close()
    return out


def _lead(measured: dict) -> float:
    return next(t["ratio"] for t in measured["texts"] if t["tag"] == "STRONG" and "Informational" in t["text"])


@pytest.mark.parametrize("scheme", ["dark", "light"])
def test_every_text_of_the_header_and_its_caveat_box_keeps_aa_on_paper_in_either_scheme(scheme):
    got = _measure(scheme)
    low = [t for t in got["texts"] if t["ratio"] < AA]
    assert len(got["texts"]) >= 6 and not low, low


def test_the_caveat_boxs_bold_lead_prints_the_same_from_a_dark_browser_as_from_a_light_one():
    dark, light = _lead(_measure("dark")), _lead(_measure("light"))
    assert dark >= AA and abs(dark - light) < 0.01, (dark, light)


def _channels(color: str) -> list[int]:
    return [int(v) for v in re.findall(r"\d+", color)[:3]]


def test_nothing_is_painted_dark_on_paper_from_a_dark_browser():
    assert min(_channels(_measure("dark")["paint"])) > 200, "the painting's dark background is for the screen"


def test_the_bold_lead_was_nearly_invisible_and_the_painting_dark_without_the_fix():
    """Non-vacuity: with print dropped from the light blocks, a dark browser prints the lead as light text on a light box."""
    old = LIGHT_ON_PAPER.sub("@media(prefers-color-scheme:light){", REPORT_CSS)
    assert old != REPORT_CSS
    assert _lead(_measure("dark", old)) < 3.0
    painted = REPORT_CSS.replace("@media screen and (prefers-color-scheme:dark)", "@media(prefers-color-scheme:dark)")
    assert painted != REPORT_CSS and max(_channels(_measure("dark", painted)["paint"])) < 40, "and the painting printed dark"
