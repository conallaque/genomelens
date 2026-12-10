# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""External review, 2026-11-24 (Lane E, P1-2): text keeps WCAG AA contrast (4.5:1) in both themes.

The synthetic chip's report, measured at 1512x982 in Chromium (every text element composited over the background the browser paints),
had 893 text elements below 4.5:1 in light mode and 844 in dark mode (222 and 387 below 3:1). The causes, by count: the `--dim` token
(3.3:1 on the dark card, 4.3:1 on the light one); states "dimmed" by `opacity` (not called, not assessable, 0.5 to 0.7); fixed pale grays
written inline (2.9:1 on white); an accent token spelled `--accent` that the stylesheet never defines, so its blue fallback (3.2:1 on the
dark page) always applied; fixed light-theme colors in the allergy section; and white cards in dark mode that inherited light text.
These tests hold the stylesheets to what was fixed: the tokens by arithmetic, and the dimmed states, the allergy colors, the pale grays
and the light cards by measuring a fixture page in Chromium in both themes (skipped without Playwright's Chromium).
Each test fails on the stylesheets at E5 (70851561)."""
from __future__ import annotations

import re
import tempfile
from pathlib import Path

import pytest

from report.allergy_section import _CSS as ALLERGY_CSS
from report.components.report_css import REPORT_CSS
from report.components.report_layout_css import LAYOUT_CSS, LIGHT_CARD_SECTIONS

ROOT = Path(__file__).resolve().parents[2]
AA = 4.5
TEXT_TOKENS = ("txt", "muted", "dim", "acc", "acc2", "grn", "ora", "red", "yel", "pur", "blu", "pink")


def _lum(h: str) -> float:
    h = h.lstrip("#")
    r, g, b = (int(h[i:i + 2], 16) / 255 for i in (0, 2, 4))
    f = lambda v: v / 12.92 if v <= 0.03928 else ((v + 0.055) / 1.055) ** 2.4          # noqa: E731
    return 0.2126 * f(r) + 0.7152 * f(g) + 0.0722 * f(b)


def _ratio(a: str, b: str) -> float:
    x, y = _lum(a), _lum(b)
    return (max(x, y) + 0.05) / (min(x, y) + 0.05)


def _pairs(block: str) -> dict[str, str]:
    return dict(re.findall(r"--([a-z0-9]+):(#[0-9a-fA-F]{6})", block))


@pytest.fixture(scope="module")
def themes() -> dict[str, dict[str, str]]:
    dark = _pairs(re.search(r":root\{(.*?)\}", REPORT_CSS, re.S).group(1))
    light = {**dark, **_pairs(re.search(r"prefers-color-scheme:light\)(?:,print)?\{\s*:root\{(.*?)\}", REPORT_CSS, re.S).group(1))}
    return {"dark": dark, "light": light}


@pytest.mark.parametrize("theme", ["dark", "light"])
def test_every_text_token_reaches_aa_on_the_page_and_the_card(themes, theme):
    t = themes[theme]
    low = [(k, bg, round(_ratio(t[k], t[bg]), 2)) for k in TEXT_TOKENS for bg in ("bg", "bg2") if _ratio(t[k], t[bg]) < AA]
    assert not low, f"{theme}: {low}"


@pytest.mark.parametrize("theme", ["dark", "light"])
def test_the_neutral_text_tokens_also_reach_aa_on_the_table_header_gray(themes, theme):
    t = themes[theme]
    low = [(k, round(_ratio(t[k], t["bg3"]), 2)) for k in ("txt", "muted", "dim") if _ratio(t[k], t["bg3"]) < AA]
    assert not low, f"{theme}: {low}"


def test_the_dim_token_was_below_aa_before_the_fix():
    """Non-vacuity: the values this fix replaced (dark #656d76, light #6e7781) fail the same arithmetic."""
    assert _ratio("#656d76", "#161b22") < AA and _ratio("#6e7781", "#f6f8fa") < AA


def test_the_light_cards_of_dark_mode_use_the_light_theme_exactly(themes):
    card = re.search(r"--bg:#ffffff;(.*?)color-scheme:light", LAYOUT_CSS, re.S).group(0)
    palette = _pairs(card)
    assert palette and all(themes["light"][k].lower() == v.lower() for k, v in palette.items()), \
        {k: (v, themes["light"][k]) for k, v in palette.items() if themes["light"][k].lower() != v.lower()}


def test_the_light_card_selector_is_the_list_constant():
    block = re.search(r"@media not all and \(prefers-color-scheme:light\)\{\s*(#.*?)\{", LAYOUT_CSS, re.S).group(1)
    assert set(re.findall(r"#([a-z0-9-]+)", block)) == set(LIGHT_CARD_SECTIONS)


def test_no_declaration_of_the_report_stylesheet_dims_text_with_opacity():
    """Opacity lowers the contrast of whatever it covers; the dimmed states are drawn in the muted token instead."""
    dims = [(m.group(1).strip()[-40:], m.group(2)) for m in re.finditer(r"([^{}]*)\{[^{}]*?\bopacity:([0-9.]+)", REPORT_CSS)
            if float(m.group(2)) < 0.8]
    assert not dims, dims


@pytest.mark.parametrize("selector", [".prs-card-na", ".hla-tag-missing", ".anc-aim-redundant", ".pgx-uncalled", ".trait-na", ".med-unknown"])
def test_each_dimmed_state_is_drawn_in_the_muted_token(selector):
    rule = re.search(re.escape(selector) + r"[^{}]*\{([^{}]*)\}", REPORT_CSS).group(1)
    assert "color:var(--muted)" in rule and "opacity" not in rule


def test_the_report_stylesheet_uses_no_accent_token_it_does_not_define():
    assert "--accent" not in REPORT_CSS, "var(--accent) is undefined in the report: its fallback always applied"


def test_the_allergy_section_follows_the_theme_tokens():
    assert "var(--red," in ALLERGY_CSS and "var(--ora," in ALLERGY_CSS and "var(--muted," in ALLERGY_CSS
    assert "#6b7280" not in ALLERGY_CSS and "opacity:.75" not in ALLERGY_CSS


# ── measured in Chromium, both themes ────────────────────────────────────────────────────────────────────────────────────
_JS = r"""
(sel) => {
  const parse = (s) => { const m = s.match(/rgba?\(([^)]+)\)/); if (!m) return null;
    const p = m[1].split(',').map(x => parseFloat(x)); return {r: p[0], g: p[1], b: p[2], a: p.length > 3 ? p[3] : 1}; };
  const over = (t, b) => ({r: t.r * t.a + b.r * (1 - t.a), g: t.g * t.a + b.g * (1 - t.a), b: t.b * t.a + b.b * (1 - t.a), a: 1});
  const lin = (v) => { v /= 255; return v <= 0.03928 ? v / 12.92 : Math.pow((v + 0.055) / 1.055, 2.4); };
  const lum = (c) => 0.2126 * lin(c.r) + 0.7152 * lin(c.g) + 0.0722 * lin(c.b);
  const ratio = (a, b) => { const x = lum(a), y = lum(b); return ((x > y ? x : y) + 0.05) / ((x > y ? y : x) + 0.05); };
  const out = {};
  for (const el of document.querySelectorAll(sel)) {
    const chain = []; for (let e = el; e; e = e.parentElement) chain.push(e);
    let bg = {r: 255, g: 255, b: 255, a: 1}, opacity = 1;
    for (let i = chain.length - 1; i >= 0; i--) {
      const s = getComputedStyle(chain[i]); const c = parse(s.backgroundColor);
      if (c && c.a > 0) bg = over(c, bg);
      opacity *= parseFloat(s.opacity);
    }
    const f0 = parse(getComputedStyle(el).color);
    const fg = over({r: f0.r, g: f0.g, b: f0.b, a: f0.a * opacity}, bg);
    out[el.id || el.className] = Math.round(ratio(fg, bg) * 100) / 100;
  }
  return out;
}
"""

FIXTURE = f"""<!DOCTYPE html><html><head><meta charset="utf-8"><style>{REPORT_CSS}</style><style>{LAYOUT_CSS}</style>{ALLERGY_CSS}</head><body>
<div class="wrap">
<div class="trait-card trait-na"><div class="trait-name" id="t-name">Alcohol flush</div><div class="trait-result" id="t-result">Not called</div>
  <div class="trait-evidence" id="t-evidence">rs671 not called</div><div class="trait-conf conf-n/a" id="t-conf">Confidence: n/a</div></div>
<table class="pgx-tbl"><tr class="pgx-uncalled"><td id="p-cell">*10</td><td class="pgx-na" id="p-na">not on chip</td></tr></table>
<div class="prs-card prs-card-na"><div class="prs-name" id="prs-name">Breast cancer</div></div>
<details class="anc-aims"><summary id="aims">Ancestry-informative markers</summary></details>
<section class="alg-sec" id="allergy-genetics"><table class="alg-tbl"><tr><td class="alg-det" id="a-det">Detected<br><span class="alg-dim" id="a-dim1">why</span></td>
  <td class="alg-un" id="a-un">Unresolved</td><td class="alg-na" id="a-na">Not assessable<br><span class="alg-dim" id="a-dim2">no probe</span></td></tr></table></section>
<section id="neurochemistry"><p><span style="font-size:.8em;color:#8a94a3" id="gray-card">secondary text</span>
  <span style="color:#9aa4b0;font-size:.8em" id="gray-card2">more</span></p></section>
<div id="plain" style="background:#ffffff"><span style="font-size:.8em;color:#8a94a3" id="gray-light">secondary text</span></div>
</div></body></html>"""

#: the elements each theme must keep at AA
DIMMED = ("t-name", "t-result", "t-evidence", "t-conf", "p-cell", "p-na", "prs-name", "aims", "a-det", "a-un", "a-na", "a-dim1", "a-dim2")


def _measure(scheme: str, ids: str, fixture: str | None = None) -> dict:
    try:
        from playwright.sync_api import sync_playwright
    except ImportError:
        pytest.skip("Playwright is not installed")
    with tempfile.TemporaryDirectory() as td, sync_playwright() as pw:
        path = Path(td) / "fixture.html"
        path.write_text(fixture or FIXTURE, encoding="utf-8")
        try:
            browser = pw.chromium.launch()
        except Exception as e:      # no browser binary on this machine
            pytest.skip(f"Chromium is not available: {e}")
        page = browser.new_context(viewport={"width": 1512, "height": 982}, color_scheme=scheme).new_page()
        page.goto(path.as_uri(), wait_until="load")
        out = page.evaluate(_JS, ids)
        browser.close()
    return out


@pytest.mark.parametrize("scheme", ["dark", "light"])
def test_the_dimmed_states_and_the_allergy_section_keep_aa_in_both_themes(scheme):
    got = _measure(scheme, ", ".join("#" + i for i in DIMMED))
    low = {k: v for k, v in got.items() if v < AA}
    assert len(got) == len(DIMMED) and not low, low


def test_a_fixed_pale_gray_is_darkened_in_light_mode_and_on_a_light_card_in_dark_mode():
    light = _measure("light", "#gray-light, #gray-card, #gray-card2")
    assert all(v >= AA for v in light.values()), light
    dark = _measure("dark", "#gray-card, #gray-card2")
    assert all(v >= AA for v in dark.values()), dark


def test_a_fixed_pale_gray_on_the_dark_page_itself_is_left_alone():
    """Non-vacuity of the scoping: outside a light card in dark mode the pale gray already reads (5.6:1), so no rule touches it."""
    assert "color:#8a94a3" in FIXTURE and _ratio("#8a94a3", "#0d1117") >= AA


# ── E8: the fixed amber, red, purple and pink text literals are theme tokens ─────────────────────────────────────────────────
#: the literals the stylesheet wrote as the color of text before E8 (borders, backgrounds and chart fills are decoration and are not text)
_FIXED_TEXT = r"(?<![-\w])color:#(?:f59e0b|a06800|b45309|ef4444|a855f7|f472b6)"


def test_no_text_in_the_report_stylesheet_is_a_fixed_amber_red_purple_or_pink():
    left = re.findall(_FIXED_TEXT + r"[^;}]*", REPORT_CSS)
    assert not left, left
    assert "--warn" not in REPORT_CSS, "var(--warn, #b45309) never had a --warn: its amber fallback always applied"


def test_the_pink_token_has_a_value_in_both_themes_and_the_light_cards_carry_it(themes):
    assert "pink" in themes["dark"] and themes["light"]["pink"] != themes["dark"]["pink"]
    assert "--pink:" in re.search(r"--bg:#ffffff;(.*?)color-scheme:light", LAYOUT_CSS, re.S).group(0)


LEFTOVERS = f"""<!DOCTYPE html><html><head><meta charset="utf-8"><style>{REPORT_CSS}</style><style>{LAYOUT_CSS}</style></head><body>
<div class="wrap">
<div class="card" style="background:var(--bg2);padding:8px">
<details class="phewas-cat" open><summary><span class="phewas-cat-name" id="l-phewas-cat">Anthropometric</span></summary>
  <p class="ph-missing" id="l-ph-missing">8 panel SNPs not typed</p></details>
<span class="hla-allele" id="l-hla">HLA-B*57:01</span> <span class="hla-clinical-label" id="l-hla-label">clinical</span>
<span class="wellness-cat-name" id="l-wellness">Sleep</span><div class="wellness-action"><strong id="l-wellness-action">Action:</strong> go</div>
<span class="roh-n" id="l-roh">0.0 Mb</span> <span class="ga-sub-val" id="l-ga">12</span>
<span class="mr-outcome" id="l-mr">Type 2 Diabetes</span> <span class="sim-name" id="l-sim">Clopidogrel</span>
<span class="rep-gene" id="l-rep">PTPN22</span> <div class="rep-advice"><strong id="l-rep-advice">Advice</strong></div>
<span class="badge badge-moderate" id="l-badge-moderate">Moderate</span>
<span class="pgx-rec-active"><span class="pgx-rec-pheno" id="l-pgx-pheno">IM</span></span>
</div>
<div class="phewas-intro" id="l-phewas-intro" style="background:#fff8e6;border:1px solid #f0e0a8;border-radius:8px;padding:10px 14px;font-size:.88em;color:#3d3000">
 How to read this.</div>
</div></body></html>"""
LEFTOVER_IDS = ("l-phewas-cat", "l-ph-missing", "l-hla", "l-hla-label", "l-wellness", "l-wellness-action", "l-roh", "l-ga", "l-mr", "l-sim", "l-rep",
                "l-rep-advice", "l-badge-moderate", "l-pgx-pheno", "l-phewas-intro")


@pytest.mark.parametrize("scheme", ["dark", "light"])
def test_the_leftover_sections_keep_aa_in_both_themes_on_the_card_and_on_their_own_tints(scheme):
    got = _measure(scheme, ", ".join("#" + i for i in LEFTOVER_IDS), LEFTOVERS)
    low = {k: v for k, v in got.items() if v < AA}
    assert len(got) == len(LEFTOVER_IDS) and not low, low


def test_every_local_ancestry_chip_reads_white_text_at_aa():
    """`.la-sp` writes white text; the chips' backgrounds were mid-tone colors (white on #f59e0b is 2.1:1, on #3b82f6 3.7:1)."""
    chips = re.findall(r"\.la-sp-([a-z]+)\{background:(#[0-9a-fA-F]{6})\}", REPORT_CSS)
    assert len(chips) == 6, chips
    low = [(n, c, round(_ratio("#ffffff", c), 2)) for n, c in chips if _ratio("#ffffff", c) < AA]
    assert not low, low
