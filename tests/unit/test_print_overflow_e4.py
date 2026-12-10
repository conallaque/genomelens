# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""External review, 2026-11-24 (Lane E, P1-1): no table of the report may be wider than the printable width of its PDF.

The PDF of the synthetic chip's report (163 pages) cut off the rightmost column of the "Brain development and nerve-signaling genes"
table ("COMMON VARIANTS NEARBY" printed as "COMMON VARIA"). The cause is one rule: a table wider than its box sits in a `.tbl-wrap`
with `overflow-x:auto`, which scrolls on a screen and clips on paper. Measured in Chromium with print media at the width the PDF prints
at (A4 less 14 mm margins, 688 px), 40 of the report's tables were wider than the page, among them the category tables ("Summary"
cut), the PheWAS tables (up to 1,331 px), the pharmacogenomics grid, the carrier table and the 15-column qualification ledger.
The print stylesheet now lets the wrap show the whole table, gives the table the page's width and lets cells wrap.

These tests print real sections of the report (the committed chip's recommendation and category tables, the intelligence-markers section) and
fixture tables built to the widths the review found, in Chromium, and fail when any table is wider than the page. They need Playwright's
Chromium (installed for the PDF export) and are skipped without it. Each test fails on the stylesheet at batch 1 (0f5603ad)."""
from __future__ import annotations

import contextlib
import io
import re
from pathlib import Path

import pytest

from report.components.report_css import REPORT_CSS
from report.components.report_layout_css import LAYOUT_CSS
from tools.dev import print_overflow as po

ROOT = Path(__file__).resolve().parents[2]

#: the print rules this fix added, as one block, so a test can print the same page without them (the stylesheet at batch 1)
_START = "/* EVERY TABLE FITS THE PAGE"
_END = "svg{max-width:100%!important;height:auto}"


def _without_the_fit_rules(css: str) -> str:
    i = css.index(_START)
    j = css.index(_END) + len(_END)
    return css[:i] + css[j:]


def _page(body: str, css: str = REPORT_CSS) -> str:
    return (f"<!DOCTYPE html><html><head><meta charset='utf-8'><style>{css}</style><style>{LAYOUT_CSS}</style></head>"
            f"<body><div class='wrap'>{body}</div></body></html>")


def _measure(body: str, css: str = REPORT_CSS) -> dict:
    try:
        return po.measure(_page(body, css))
    except RuntimeError as e:        # no Playwright or no Chromium on this machine
        pytest.skip(str(e))


def _table(cols: list[str], rows: int, cell: str, cls: str = "snp-tbl") -> str:
    head = "".join(f"<th>{c}</th>" for c in cols)
    body = "".join("<tr>" + "".join(f"<td>{cell.format(r=r, c=c)}</td>" for c in range(len(cols))) + "</tr>" for r in range(rows))
    return f'<div class="tbl-wrap"><table class="{cls}"><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table></div>'


#: tables built to the widths the review's PDF showed: (name, columns, a cell's text)
LONG = "A published association near this gene, as the GWAS Catalog records it, with a study, a p value and an effect"
FIXTURES = {
    "five text columns (the brain-development table)": (["Gene", "What it does", "Conditions ClinVar ties to it", "In this file",
                                                         "Common variants nearby"], LONG),
    "seven columns (a category table, Summary last)": (["rsID", "Gene", "Variant", "Genotype", "Risk Alleles", "Significance", "Summary"], LONG),
    "fourteen columns (a PheWAS table)": ([f"Column {i}" for i in range(14)], "Marker-score tier 82nd"),
    "fifteen columns with long identifiers (the qualification ledger)": (
        [f"Header {i}" for i in range(15)], "benefit:modeled:clopidogrel_stroke_after_10y EXPECTED_COST_OFFSET"),
}


def test_the_stylesheet_at_batch_1_clips_every_one_of_the_fixture_tables():
    """Non-vacuity: the tables the review found really are wider than the page without the fix."""
    css = _without_the_fit_rules(REPORT_CSS)
    for name, (cols, cell) in FIXTURES.items():
        res = _measure(_table(cols, 4, cell), css)
        assert res["tables"], f"{name} fits without the fix, so this fixture does not reproduce the defect"


def test_the_print_stylesheet_fits_every_fixture_table_to_the_page():
    for name, (cols, cell) in FIXTURES.items():
        res = _measure(_table(cols, 4, cell))
        assert not res["tables"] and not res["wide_boxes"], f"{name}: {po.describe(res)}"


def test_a_wide_svg_is_scaled_to_the_page_in_print():
    svg = '<svg width="760" height="120" viewBox="0 0 760 120"><rect width="760" height="120"/></svg>'
    assert not _measure(svg)["wide_boxes"]
    assert _measure(svg, _without_the_fit_rules(REPORT_CSS))["wide_boxes"]


def test_the_wrap_shows_the_whole_table_on_paper_but_still_scrolls_on_a_screen():
    assert "overflow:visible!important" in REPORT_CSS[REPORT_CSS.index("@media print"):]
    assert ".tbl-wrap{overflow-x:auto" in REPORT_CSS                       # the screen rule stays: a wide table scrolls on a laptop
    assert REPORT_CSS.index(".tbl-wrap{overflow-x:auto") < REPORT_CSS.index(_START)


def test_the_intelligence_markers_section_fits_the_page():
    from report.pages.intelligence_markers import build_intelligence_markers_html
    from risk.intelligence_markers import analyze_intelligence_markers
    cv = {"available": True, "clinvar_date": "2026-11-02", "negative_disclaimer": "No result here means ...", "findings": []}
    html = build_intelligence_markers_html(analyze_intelligence_markers(cv, []))
    assert "COMMON VARIANTS NEARBY".lower() in re.sub(r"<[^>]+>", " ", html).lower()
    res = _measure(html)
    assert not res["tables"], po.describe(res)
    before = _measure(html, _without_the_fit_rules(REPORT_CSS))
    assert before["tables"], "the section's table is wider than the page without the fix"


# ── the real report ──────────────────────────────────────────────────────────────────────────────────────────────────────
@pytest.fixture(scope="module")
def report_html() -> str:
    """The main report of the committed synthetic chip (data/test_genome.txt, not a person), built as the pipeline builds it."""
    with contextlib.redirect_stdout(io.StringIO()):
        from pgx.core import analyze_pgx
        from pipeline.common import load_snp_database, parse_dna_file, tier1_lookup
        from report.assemble import build_html_report
        df = parse_dna_file(str(ROOT / "data" / "test_genome.txt"))
        tier1, apoe = tier1_lookup(df, load_snp_database())
        return build_html_report(tier1_results=tier1, apoe_genotype=apoe.genotype, ai_results={}, exec_summary=None,
                                 dna_filepath=str(ROOT / "data" / "test_genome.txt"), no_ai=True, model="none",
                                 pgx_result=analyze_pgx(df))


def test_no_table_of_the_synthetic_report_is_wider_than_the_page_in_print(report_html):
    res = _measure_file(report_html)
    assert not res["tables"] and not res["wide_boxes"], po.describe(res)


def test_the_same_report_without_the_fit_rules_has_tables_wider_than_the_page(report_html):
    """Non-vacuity on the real report: its category tables overflowed before."""
    old = report_html.replace(REPORT_CSS, _without_the_fit_rules(REPORT_CSS))
    assert old != report_html
    res = _measure_file(old)
    assert len(res["tables"]) >= 10, po.describe(res)


def _measure_file(html: str) -> dict:
    try:
        return po.measure(html)
    except RuntimeError as e:
        pytest.skip(str(e))
