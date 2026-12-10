# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E7 (the coordinator's ruling of 2026-11-25): the professional report's pharmacogenomics section prints as a compact table, and no finding is dropped.

The comprehensive report's pharmacogenomics section is a third of its pages because its folds print open: a card for each gene, then the drug-database list.
The professional report keeps the section's text and its folds in the page, and leads with one table (one row for each finding of a gene: gene, genotype read,
phenotype, finding, verdict, evidence grade); the folds are collapsed in print. These tests hold it to that: the default section is unchanged, every finding
of the full section is a row of the table, the folds and the novelty panels are the same text, the table is the engine's own reading (the rule of the
drug-by-gene grid, not a second one), and in Chromium, with print media, the compact section prints a fraction of the full one's pages with no clipped column.
Synthetic inputs only (the committed chip); the Chromium tests are skipped without Playwright's Chromium."""
from __future__ import annotations

import contextlib
import html
import io
import re
import tempfile
from pathlib import Path

import pytest

from report.components.report_css import REPORT_CSS
from report.components.report_layout_css import LAYOUT_CSS
from report.pages.pgx import build_pgx_html, drug_gene_cells
from report.pages.pgx_compact import build_pgx_compact_table_html, gene_rows
from report.pgx_cards import DRUG_TEXT_POINTER

ROOT = Path(__file__).resolve().parents[2]


@pytest.fixture(scope="module")
def pgx() -> dict:
    with contextlib.redirect_stdout(io.StringIO()):
        from pgx.core import analyze_pgx
        from pipeline.common import parse_dna_file
        return analyze_pgx(parse_dna_file(str(ROOT / "data" / "test_genome.txt")))


def _text(html: str) -> str:
    import html as htmllib
    return re.sub(r"\s+", " ", htmllib.unescape(re.sub(r"<[^>]+>", " ", html))).strip()


def _element(html: str, start: str, tag: str) -> str:
    """The balanced `<tag>` element whose opening matches the regex `start`."""
    m = re.search(start, html)
    assert m, start
    depth = 0
    for t in re.finditer(rf"<{tag}\b|</{tag}>", html[m.start():]):
        depth += 1 if t.group(0).startswith("<" + tag) and not t.group(0).startswith("</") else -1
        if depth == 0:
            return html[m.start():m.start() + t.end()]
    raise AssertionError(f"unbalanced <{tag}>")


# ── the text ─────────────────────────────────────────────────────────────────────────────────────────────────────────────
def test_the_default_section_is_unchanged_by_the_option(pgx):
    full = build_pgx_html(pgx)
    assert full == build_pgx_html(pgx, compact=False)
    assert 'class="pgx-section" id="pharmacogenomics"' in full and "pgx-compact" not in full and "pgx-ct" not in full
    assert build_pgx_html(None, compact=True) == "" and build_pgx_html({}, compact=True) == ""


def test_the_compact_section_keeps_the_sections_id_so_the_links_to_it_land(pgx):
    compact = build_pgx_html(pgx, compact=True)
    assert 'class="pgx-section pgx-compact" id="pharmacogenomics"' in compact and compact.count('id="pharmacogenomics"') == 1


def test_every_finding_of_the_full_section_is_a_row_of_the_compact_table(pgx):
    table = _text(build_pgx_compact_table_html(pgx))
    assert pgx["actionable_findings"], "the synthetic chip has actionable findings"
    for a in pgx["actionable_findings"]:                         # the engine's actionable findings: gene, drug, the guideline's text
        assert _text(a["drug"]) in table and _text(DRUG_TEXT_POINTER) in table and _text(a["recommendation"]) not in table, a
        assert _text(a["gene"]) in table and _text(a["phenotype"]) in table
    for gene, res in pgx["per_gene"].items():                    # every gene with its phenotype, and every drug the gene's guideline names
        assert gene in table and _text(res["phenotype"]) in table, gene
        for rec in res["drug_recs"]:
            assert _text(rec["drug"]) in table, (gene, rec["drug"])
    for gene in pgx["per_gene"]:
        assert any(r["gene"] == gene for r in gene_rows(pgx)), gene


def test_a_drugs_state_is_the_one_the_drug_by_gene_grid_gives_it(pgx):
    """The grid's rule (`drug_gene_cells`) is the only rule: a drug is a recommendation where the engine lists the pair as actionable, not read where the
    gene's call is indeterminate, no change listed otherwise. The table adds no second reading."""
    row_state = {}
    for r in gene_rows(pgx):
        for d in r["drugs"]:
            row_state[(r["gene"], d)] = {"change": "change", "unread": "unread", "none": "none"}[r["state"]]
    seen = 0
    for drug, cells in drug_gene_cells(pgx):
        for gene, (state, _code, _rec) in cells.items():
            assert row_state[(gene, drug)] == state, (gene, drug, row_state[(gene, drug)], state)
            seen += 1
    assert seen and seen == len(row_state)


def test_a_gene_with_no_guideline_drug_still_has_its_row():
    pgx = {"n_genes_tested": 1, "actionable_findings": [], "per_gene": {"ZZZ1": {
        "gene": "ZZZ1", "phenotype": "Normal Metabolizer (NM)", "phenotype_code": "NM", "phenotype_class": "pheno-nm", "indeterminate": False,
        "activity_score": 2.0, "baseline_activity": 2.0, "callable_variants": 1, "total_variants": 1, "variant_calls": [], "drug_recs": [],
        "confidence": "high", "cpic_guideline": "A made-up guideline"}}}
    rows = gene_rows(pgx)
    assert len(rows) == 1 and rows[0]["state"] == "none" and rows[0]["drugs"] == []
    assert "the guideline names no drug for this gene" in _text(build_pgx_compact_table_html(pgx))


def test_the_folds_and_the_novelty_panels_are_the_full_sections_text_in_the_same_page(pgx):
    full, compact = build_pgx_html(pgx), build_pgx_html(pgx, compact=True)
    gene_fold = _element(full, r'<details class="pgx-fold"><summary>Gene by gene', "details")
    assert gene_fold in compact and gene_fold.count("pgx-card") >= len(pgx["per_gene"])
    drug_db = re.search(r'<details class="pgx-fold"><summary>Drug-database matches', full)
    if drug_db:
        assert _element(full, r'<details class="pgx-fold"><summary>Drug-database matches', "details") in compact
    intro = full[full.index('<p class="pgx-intro">'):full.index("</p>", full.index('<p class="pgx-intro">')) + 4]
    caveat = full[full.index('<div class="pgx-caveat">\n<strong>Caveats:'):]
    caveat = caveat[:caveat.index("</div>") + 6]
    assert intro in compact and caveat in compact
    if pgx.get("novelty_panels"):
        assert "Non-clinical gene panels" in compact and compact.count("<details") == full.count("<details") + 1
        assert "novelty" in _text(compact).lower()


def test_the_leading_grid_and_list_are_replaced_by_the_table_and_nothing_else_is_taken_away(pgx):
    full, compact = build_pgx_html(pgx), build_pgx_html(pgx, compact=True)
    assert "pgx-ataglance" in full and "pgx-actionable" in full
    assert "pgx-ataglance" not in compact and 'class="pgx-actionable"' not in compact
    assert compact.count('class="pgx-card"') == full.count('class="pgx-card"')            # every gene's card is still in the page
    for a in pgx["actionable_findings"]:                                                  # and every actionable finding is stated in the table
        assert html.unescape(DRUG_TEXT_POINTER) in html.unescape(compact)   # DRUG-HIDE-01: the pointer, not the text (the CPIC database section keeps CPIC's own text)


def test_the_evidence_grades_come_from_the_hierarchy_and_a_gene_not_read_is_cannot_assess(pgx):
    table = build_pgx_compact_table_html(pgx)
    rows = gene_rows(pgx)
    assert any(r["state"] == "change" for r in rows) and any(r["state"] == "unread" for r in rows)
    assert table.count('data-evidence="guideline"') == sum(1 for r in rows if r["state"] == "change")
    assert table.count('data-evidence="insufficient"') == sum(1 for r in rows if r["state"] == "unread")
    assert "Discuss with clinician" in table and "Cannot assess" in table


def test_what_a_call_does_not_cover_is_flagged_in_the_table_beside_the_phenotype(pgx):
    table = _text(build_pgx_compact_table_html(pgx))
    assert pgx["per_gene"]["CYP2D6"]["um_caveat"] and "ultrarapid status not assessed" in table and "copy number not assessed" in table
    assert "incomplete call" in table


# ── in Chromium, with print media ────────────────────────────────────────────────────────────────────────────────────────
def _page(body: str) -> str:
    return (f"<!DOCTYPE html><html><head><meta charset='utf-8'><style>{REPORT_CSS}</style><style>{LAYOUT_CSS}</style></head>"
            f"<body><div class='wrap'>{body}</div></body></html>")


def _chromium():
    try:
        from playwright.sync_api import sync_playwright
    except ImportError:
        pytest.skip("Playwright is not installed")
    return sync_playwright


def _printed(body: str) -> tuple[int, float]:
    """(printed A4 pages, height of the first gene card in print media) of a page holding `body`."""
    sync_playwright = _chromium()
    with tempfile.TemporaryDirectory() as td, sync_playwright() as pw:
        path = Path(td) / "p.html"
        path.write_text(_page(body), encoding="utf-8")
        try:
            browser = pw.chromium.launch()
        except Exception as e:      # no browser binary on this machine
            pytest.skip(f"Chromium is not available: {e}")
        page = browser.new_page()
        page.emulate_media(media="print")
        page.goto(path.as_uri(), wait_until="load")
        card = page.evaluate("() => { const c = document.querySelector('.pgx-card'); return c ? c.getBoundingClientRect().height : -1; }")
        out = Path(td) / "p.pdf"
        page.pdf(path=str(out), format="A4", margin={"top": "18mm", "bottom": "22mm", "left": "14mm", "right": "14mm"}, print_background=True)
        browser.close()
        import fitz
        doc = fitz.open(out)
        n = len(doc)
        doc.close()
    return n, card


def test_in_print_the_full_section_shows_its_cards_and_the_compact_section_shows_none_of_its_folds(pgx):
    full_pages, full_card = _printed(build_pgx_html(pgx))
    compact_pages, compact_card = _printed(build_pgx_html(pgx, compact=True))
    assert full_card > 0, "the full section prints its gene cards (the layout stylesheet opens its folds)"
    assert compact_card == 0, "the compact section's folds do not print"
    assert full_pages >= 12 and compact_pages <= 8 and compact_pages * 3 <= full_pages, (full_pages, compact_pages)


def test_no_table_of_the_compact_section_is_wider_than_the_printed_page(pgx):
    from tools.dev import print_overflow as po
    try:
        res = po.measure(_page(build_pgx_html(pgx, compact=True)))
    except RuntimeError as e:
        pytest.skip(str(e))
    assert not res["tables"] and not res["wide_boxes"], po.describe(res)
