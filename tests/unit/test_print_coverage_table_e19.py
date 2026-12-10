# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E19 (found on page 4 of the printed summary of the rebased stack, 2026-11-26): the coverage block's question column broke words in the middle.

The print rules let a table cell break a word where it must (E4: a column never clips), and the three-column coverage table gave its question column so little room that "Confidence" and
"confirmation" printed as "Confidenc / e" and "confirmati / on". The column now keeps room for its longest word. The real coverage block (the synthetic chip's panel numbers) is measured in
Chromium with print media at the printable width: no word of the table is wider than its cell; the same fixture without the rule breaks them. Skipped without Playwright's Chromium."""
from __future__ import annotations

import tempfile
from pathlib import Path

import pytest

from report.components.report_css import REPORT_CSS
from report.components.report_layout_css import LAYOUT_CSS
from report.pages.coverage import build_coverage_html

PANELS = [{"panel": "ABO / blood type", "requested": 4, "called": 0, "callable_pct": 0.0}, {"panel": "Genetic longevity proxy", "requested": 9, "called": 3, "callable_pct": 33.3},
          {"panel": "PGx", "requested": 25, "called": 3, "callable_pct": 12.0}, {"panel": "PRS/PGS", "requested": 77, "called": 7, "callable_pct": 9.1},
          {"panel": "PheWAS", "requested": 96, "called": 11, "callable_pct": 11.5}, {"panel": "Supplements", "requested": 16, "called": 5, "callable_pct": 31.2},
          {"panel": "Y-DNA", "requested": 49, "called": 2, "callable_pct": 4.1}]
QC = {"grade": "Fair", "grade_class": "qc-grade-fair", "grade_note": "Moderate coverage. Some risk scores will be incomplete.", "callability_pct": 100.0, "total_snps": 200028,
      "panel_callability": {"panels": PANELS, "total_requested": 276, "total_called": 31, "answered_pct": 11.2, "source_type": "array"}}
COUNTS = {"guideline": 1, "established": 0, "observational": 14, "preliminary": 0, "insufficient": 2}
CONFIRM = {"variants": 3, "drug_gene": 2, "specialist": 1}
_JS = r"""() => {
  const probe = document.createElement('span'); probe.style.cssText = 'position:absolute;visibility:hidden;white-space:nowrap;left:-9999px;top:0';
  document.body.appendChild(probe); const out = [];
  for (const cell of document.querySelectorAll('.cov-tbl td, .cov-tbl th')) {
    const cs = getComputedStyle(cell); const inner = cell.clientWidth - parseFloat(cs.paddingLeft) - parseFloat(cs.paddingRight);
    const walker = document.createTreeWalker(cell, NodeFilter.SHOW_TEXT);
    for (let n = walker.nextNode(); n; n = walker.nextNode()) {
      const f = getComputedStyle(n.parentElement); probe.style.font = f.font; probe.style.letterSpacing = f.letterSpacing; probe.style.textTransform = f.textTransform;
      for (const w of n.textContent.split(/\s+/)) { if (w.length < 5) continue; probe.textContent = w;
        if (probe.getBoundingClientRect().width > inner + 0.5) out.push(w); }
    }
  }
  return out; }"""


def _broken(css: str) -> list[str]:
    try:
        from playwright.sync_api import sync_playwright
    except ImportError:
        pytest.skip("Playwright is not installed")
    body = build_coverage_html(QC, grade_counts=COUNTS, confirm=CONFIRM, quality_section=True)
    html = f"<!DOCTYPE html><html><head><meta charset='utf-8'><style>{css}</style><style>{LAYOUT_CSS}</style></head><body><div class='wrap'>{body}</div></body></html>"
    with tempfile.TemporaryDirectory() as td, sync_playwright() as pw:
        path = Path(td) / "c.html"
        path.write_text(html, encoding="utf-8")
        try:
            browser = pw.chromium.launch()
        except Exception as e:      # no browser binary on this machine
            pytest.skip(f"Chromium is not available: {e}")
        page = browser.new_context(viewport={"width": 688, "height": 900}).new_page()
        page.emulate_media(media="print")
        page.goto(path.as_uri(), wait_until="load")
        words = page.evaluate(_JS)
        browser.close()
    return sorted(set(words))


def test_no_word_of_the_coverage_table_is_broken_in_the_middle_on_paper():
    assert _broken(REPORT_CSS) == []


def test_the_question_column_broke_its_words_without_the_rule():
    # measured without RC7 G7's table rules too: they keep the words of a narrow table whole, which would hide what this control shows about the one rule it removes
    i = REPORT_CSS.index("  /* G7 (E-33 / A-05 / H-33 / Q-11")
    j = REPORT_CSS.index("  .ref-tbl th:nth-child(5),.ref-tbl td:nth-child(5){width:18%}\n") + len("  .ref-tbl th:nth-child(5),.ref-tbl td:nth-child(5){width:18%}\n")
    base = REPORT_CSS[:i] + REPORT_CSS[j:]
    old = base.replace('  .cov-tbl th[scope="row"]{min-width:8.5em;overflow-wrap:normal}\n', "")
    assert old != base
    assert {"Confidence", "confirmation"} & set(_broken(old))
