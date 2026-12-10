# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E33 (ledger E-330, found 2026-11-27 by printing every page of a comprehensive run from a dark browser): `start_here.html` prints light, whatever the browser's scheme.

The page's print tokens sit on `:root` (specificity 0,1,0) and its dark-scheme tokens on `:root:not([data-theme="light"])` and `:root[data-theme="dark"]` (0,2,0), so in a browser set to dark mode the dark tokens won on
paper: the links, which the print block colors black, printed on the dark ground (14 text elements at 1.18 to 1 on the synthetic run: "Key findings at a glance", "reasons to see a specialist", "medicines section", ...).
The program's own PDFs are made in a light browser and were never affected; a person who prints the page from a dark-mode browser was. The dark tokens are now for the screen only (`@media screen`), the same shape as the
main report's fix (E14). The page is rendered from invented facts and measured in Chromium: every text element's color against the ground it is painted on, in print media, in a dark browser, in a light one and with
the page forced to `data-theme="dark"`; on screen the page still follows the browser's dark mode and the forced theme. The old stylesheet is rebuilt from the new one as the control and fails. Skipped without Playwright's
Chromium. Synthetic inputs only.
"""
from __future__ import annotations

import re
import tempfile
from pathlib import Path

import pytest

from report import start_here as S

_JS = r"""() => {
  const parse = (s) => { const m = s.match(/rgba?\(([^)]+)\)/); if (!m) return null; const p = m[1].split(',').map(x => parseFloat(x));
    return {r: p[0], g: p[1], b: p[2], a: p.length > 3 ? p[3] : 1}; };
  const over = (t, b) => ({r: t.r * t.a + b.r * (1 - t.a), g: t.g * t.a + b.g * (1 - t.a), b: t.b * t.a + b.b * (1 - t.a), a: 1});
  const lin = (v) => { v /= 255; return v <= 0.03928 ? v / 12.92 : Math.pow((v + 0.055) / 1.055, 2.4); };
  const lum = (c) => 0.2126 * lin(c.r) + 0.7152 * lin(c.g) + 0.0722 * lin(c.b);
  const ground = (el) => { const chain = []; for (let e = el; e; e = e.parentElement) chain.push(e);
    let bg = {r: 255, g: 255, b: 255, a: 1};                      // the paper
    for (const e of chain.reverse()) { const c = parse(getComputedStyle(e).backgroundColor); if (c && c.a > 0) bg = over(c, bg); }
    return bg; };
  const out = [];
  for (const el of document.querySelectorAll('body *')) {
    if (![...el.childNodes].some(n => n.nodeType === 3 && n.textContent.trim())) continue;
    const cs = getComputedStyle(el); if (cs.display === 'none' || cs.visibility === 'hidden' || !el.offsetWidth) continue;
    const bg = ground(el); let fg = parse(cs.color); if (!fg) continue; fg = over(fg, bg);
    const a = lum(fg), b = lum(bg); const ratio = (Math.max(a, b) + 0.05) / (Math.min(a, b) + 0.05);
    out.push({text: el.textContent.trim().slice(0, 40), ratio: Math.round(ratio * 100) / 100});
  }
  const body = parse(getComputedStyle(document.body).backgroundColor);
  return {min: Math.min(...out.map(o => o.ratio)), n: out.length, worst: out.sort((x, y) => x.ratio - y.ratio).slice(0, 3), bodyBackground: body ? [body.r, body.g, body.b] : null};
}"""


def _facts() -> S.StartFacts:
    return S.StartFacts(grade="Fair", matched=1234, generated="November 26, 2026 at 03:46", high=[{"gene": "GENE1", "name": "an invented variant", "genotype": "AG"}],
                        moderate=3, low=5, unresolved=2, genes_read=["CYP2C19", "SLCO1B1"], genes_unread=["CYP2D6"], sections={sec for sec, _title, _line in S.WHERE})


def _old_css(css: str) -> str:
    """The stylesheet as it was: the dark tokens for every medium, print included."""
    old = css.replace("@media screen and (prefers-color-scheme:dark)", "@media (prefers-color-scheme:dark)")
    return re.sub(r'@media screen\{(:root\[data-theme="dark"\]\{[^}]*\})\}', r"\1", old)


def _measure(html: str, media: str, scheme: str, theme: str | None = None) -> dict:
    try:
        from playwright.sync_api import sync_playwright
    except ImportError:
        pytest.skip("Playwright is not installed")
    with tempfile.TemporaryDirectory() as td, sync_playwright() as pw:
        path = Path(td) / "start_here.html"
        path.write_text(html, encoding="utf-8")
        try:
            browser = pw.chromium.launch()
        except Exception as e:      # no browser binary on this machine
            pytest.skip(f"Chromium is not available: {e}")
        page = browser.new_context(viewport={"width": 900, "height": 900}, color_scheme=scheme).new_page()
        page.emulate_media(media=media)
        page.goto(path.as_uri(), wait_until="load")
        if theme:
            page.evaluate(f"document.documentElement.setAttribute('data-theme', '{theme}')")
        result = page.evaluate(_JS)
        browser.close()
    return result


@pytest.fixture(scope="module")
def page() -> str:
    html = S.render(_facts())
    assert S.CSS in html, "non-vacuity: the page carries its stylesheet"
    return html


def test_the_dark_tokens_are_for_the_screen_only():
    assert "@media screen and (prefers-color-scheme:dark)" in S.CSS and re.search(r'@media screen\{:root\[data-theme="dark"\]', S.CSS)
    assert "@media (prefers-color-scheme:dark)" not in S.CSS


def test_the_page_prints_light_from_a_dark_browser(page):
    got = _measure(page, "print", "dark")
    assert got["min"] >= 4.5 and got["bodyBackground"] == [255, 255, 255], got


def test_it_prints_the_same_from_a_light_browser(page):
    got = _measure(page, "print", "light")
    assert got["min"] >= 4.5 and got["bodyBackground"] == [255, 255, 255], got


def test_a_page_forced_to_the_dark_theme_still_prints_light(page):
    got = _measure(page, "print", "light", theme="dark")
    assert got["min"] >= 4.5 and got["bodyBackground"] == [255, 255, 255], got


def test_on_screen_it_still_follows_the_browsers_dark_mode_and_the_forced_theme(page):
    dark = _measure(page, "screen", "dark")
    forced = _measure(page, "screen", "light", theme="dark")
    light = _measure(page, "screen", "light")
    assert dark["bodyBackground"] == forced["bodyBackground"] == [20, 24, 31], (dark, forced)
    assert light["bodyBackground"] == [251, 250, 247], light
    assert min(dark["min"], forced["min"], light["min"]) >= 4.5, (dark, forced, light)


def test_the_old_stylesheet_fails_in_the_same_measurement(page):
    """The control: with the dark tokens for every medium, as before, the printed page is below 3 to 1 in a dark browser and when forced."""
    old = page.replace(S.CSS, _old_css(S.CSS))
    assert old != page
    assert _measure(old, "print", "dark")["min"] < 3 and _measure(old, "print", "light", theme="dark")["min"] < 3
