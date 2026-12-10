# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E30 (ledger E-329, found on the real summary PDF of the batch-4 stack, 2026-11-26): gene symbols and identifiers print whole in the summary's two small tables, and a part heading is not split across pages.

On paper a table cell may break a word anywhere (E4: a column never clips), and `overflow-wrap:anywhere` lets the table shrink every column to a few letters. The summary's drug-by-gene grid printed its gene headings as
"CYP2 / D6", "CYP2C / 19", "SLCO1 / B1", "VKOR / C1", "TPM / T" and "DPY / D" (a split CYP2C9 and CYP2C19 read alike), and the carrier table's "Genotype", "Variant", "Pathogenic" and "rs2476601" broke the same way: 15
words in the summary. The two tables have few columns, so their cells now break a word only when nothing else fits (`overflow-wrap:break-word`, scoped to the two ids so the wide tables keep what keeps them on the page);
15 broken words become 1, the allele name `HLA-B*57:01`, which breaks at its hyphen. On the same pages "PART 6" printed at the foot of one page and its title on the next: the heading is now one unit. The real
blocks of the committed synthetic chip are measured in Chromium with print media at the printable width. Skipped without Playwright's Chromium. Synthetic inputs only.
"""
from __future__ import annotations

import contextlib
import io
import re
import tempfile
from pathlib import Path

import pytest

with contextlib.redirect_stdout(io.StringIO()):
    from pgx.core import analyze_pgx
    from pipeline.common import parse_dna_file
    from report.components.report_css import REPORT_CSS
    from report.components.report_layout_css import LAYOUT_CSS
    from report.pages.carrier import build_carrier_html
    from report.pages.pgx import build_drug_gene_grid_html
    from risk.carrier import analyze_carriers

ROOT = Path(__file__).resolve().parents[2]
PRINTABLE = 688
RULE = re.compile(r"[ \t]*#pgx-actionable \.ag-tbl th,[^\n{]*\{overflow-wrap:break-word\}\n?")
_WIDE_WORDS = r"""() => {
  const probe = document.createElement('span'); probe.style.cssText = 'position:absolute;visibility:hidden;white-space:nowrap;left:-9999px;top:0';
  document.body.appendChild(probe); const out = [];
  for (const cell of document.querySelectorAll('#pgx-actionable .ag-tbl td, #pgx-actionable .ag-tbl th, #carrier-status .snp-tbl td, #carrier-status .snp-tbl th')) {
    const cs = getComputedStyle(cell); const inner = cell.clientWidth - parseFloat(cs.paddingLeft) - parseFloat(cs.paddingRight);
    const walker = document.createTreeWalker(cell, NodeFilter.SHOW_TEXT);
    for (let n = walker.nextNode(); n; n = walker.nextNode()) {
      const f = getComputedStyle(n.parentElement); probe.style.font = f.font; probe.style.letterSpacing = f.letterSpacing; probe.style.textTransform = f.textTransform;
      for (const w of n.textContent.split(/\s+/)) { if (w.length < 4 || /[-*]/.test(w)) continue; probe.textContent = w;
        if (probe.getBoundingClientRect().width > inner + 0.5) out.push(w); }
    }
  }
  return out; }"""
_TABLES_WIDER = "() => [...document.querySelectorAll('table')].filter(t => t.getBoundingClientRect().right > " + str(PRINTABLE) + " + 1).length"


@pytest.fixture(scope="module")
def blocks() -> str:
    """The summary's two small blocks, built by the real page builders from the committed synthetic chip."""
    with contextlib.redirect_stdout(io.StringIO()):
        df = parse_dna_file(str(ROOT / "data" / "test_genome.txt"))
        grid = build_drug_gene_grid_html(analyze_pgx(df))
        carrier = build_carrier_html(analyze_carriers(df))
    assert 'class="ag-tbl' in grid and 'class="snp-tbl' in carrier, "non-vacuity: both real blocks hold their tables"
    return f'<section class="pgx-section" id="pgx-actionable"><h2>Pharmacogenomics: what applies to you</h2>{grid}</section>{carrier}'


def _measure(css: str, body: str, script: str):
    try:
        from playwright.sync_api import sync_playwright
    except ImportError:
        pytest.skip("Playwright is not installed")
    html = f"<!DOCTYPE html><html><head><meta charset='utf-8'><style>{css}</style><style>{LAYOUT_CSS}</style></head><body><main class='wrap'>{body}</main></body></html>"
    with tempfile.TemporaryDirectory() as td, sync_playwright() as pw:
        path = Path(td) / "p.html"
        path.write_text(html, encoding="utf-8")
        try:
            browser = pw.chromium.launch()
        except Exception as e:      # no browser binary on this machine
            pytest.skip(f"Chromium is not available: {e}")
        page = browser.new_context(viewport={"width": PRINTABLE, "height": 900}).new_page()
        page.emulate_media(media="print")
        page.goto(path.as_uri(), wait_until="load")
        result = page.evaluate(script)
        browser.close()
    return result


def test_the_rule_is_in_the_stylesheet_and_the_control_removes_exactly_it():
    assert len(RULE.findall(REPORT_CSS)) == 1 and RULE.sub("", REPORT_CSS) != REPORT_CSS


def test_gene_symbols_and_identifiers_print_whole_in_the_two_tables(blocks):
    assert _measure(REPORT_CSS, blocks, _WIDE_WORDS) == []


def test_without_the_rule_the_same_blocks_break_them(blocks):
    """Non-vacuity: the stylesheet without the rule prints gene symbols and column heads split, as the summary did."""
    broken = _measure(RULE.sub("", REPORT_CSS), blocks, _WIDE_WORDS)
    assert len(broken) >= 8 and {"CYP2C19", "SLCO1B1"} & set(broken), broken


def test_the_two_tables_still_fit_the_printed_width(blocks):
    assert _measure(REPORT_CSS, blocks, _TABLES_WIDER) == 0


def test_a_part_heading_is_one_unit_on_paper():
    got = _measure(REPORT_CSS, "<div class='part'><div class='part-head'><span class='part-n'>Part 6</span><span class='part-title'>Data quality and methods</span></div></div>",
                   "() => { const s = getComputedStyle(document.querySelector('.part-head')); return [s.breakInside, s.breakAfter]; }")
    assert got == ["avoid", "avoid"], got
