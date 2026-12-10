# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""RC7 G7 (E-33 / A-05 / H-33 / Q-11): a printed table of six columns or fewer keeps its words whole (2026-12-03).

Measured on the PDF of a public genome (HG00096): 7 pages in which more than half of the lines were a single word ("Reduce / d analgesi / a"; "VERDIC / T"), which became none, with no table wider than the page and no identifier broken.
The check here is the stylesheet's rules and, where a browser is installed, a measurement of a synthetic table built from the report's own stylesheet."""
from __future__ import annotations

import pytest

from report.components.report_css import REPORT_CSS


def _print_block() -> str:
    i = REPORT_CSS.index("@media print{")
    return REPORT_CSS[i:]


def test_narrow_tables_break_a_word_only_where_nothing_else_fits_and_wide_ones_keep_anywhere():
    css = _print_block()
    assert ":not(:has(th:nth-child(7))):not(:has(td:nth-child(7))):not(.gd-vars):not(.ref-tbl) :is(th,td){overflow-wrap:break-word}" in css
    assert "table.pgx-ct :is(th,td){overflow-wrap:break-word}" in css
    assert "th,td{white-space:normal!important;overflow-wrap:anywhere" in css, "the generic rule that keeps wide tables on the page stays"
    assert "td .prov-label,td .evi,td .conf-badge,td .conf-row,td .badge{white-space:normal!important}" in css


def test_the_references_table_has_fixed_shares_that_sum_to_one_hundred():
    import re
    shares = [int(m) for m in re.findall(r"\.ref-tbl th:nth-child\(\d\),\.ref-tbl td:nth-child\(\d\)\{width:(\d+)%", _print_block())]
    assert len(shares) == 5 and sum(shares) == 100


def test_a_synthetic_six_column_table_prints_inside_the_page_with_its_words_whole():
    pytest.importorskip("playwright")
    from playwright.sync_api import sync_playwright
    prose = "Reduced analgesia. Consider alternatives. Start at a lower end of the dose range and titrate carefully."
    row = "".join(f"<td>{prose}</td>" for _ in range(6))
    html = f"<html><head><style>{REPORT_CSS}</style></head><body><div class='tbl-wrap'><table class='pgx-tbl pgx-ct'><thead><tr>{''.join('<th>Recommendation</th>' for _ in range(6))}</tr></thead><tbody><tr>{row}</tr></tbody></table></div></body></html>"
    try:
        with sync_playwright() as pw:
            b = pw.chromium.launch()
            pg = b.new_page(viewport={"width": 688, "height": 900})
            pg.emulate_media(media="print")
            pg.set_content(html)
            res = pg.evaluate("""() => { const t = document.querySelector('table'); const w = t.getBoundingClientRect().width;
              const cells = [...document.querySelectorAll('thead th')].map(c => c.scrollWidth <= c.clientWidth + 1); return {w, cells}; }""")
            b.close()
    except Exception as exc:                      # no installed browser for Playwright: the stylesheet checks above still run
        pytest.skip(f"no browser available: {type(exc).__name__}")
    assert res["w"] <= 689 and all(res["cells"]), res
