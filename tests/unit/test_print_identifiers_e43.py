# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E43 (ledger E-331; review round R8-13): rsIDs and PMIDs stay whole on paper.

The print stylesheet lets a table cell break anywhere (`overflow-wrap:anywhere`, which is what keeps wide tables on the page), and the synthetic report's PDF showed the cost: 69 rsIDs and 19 PMIDs
of the comprehensive report, 12 and 19 of the professional one, were cut in two ("rs429 / 358", "PMID:834644 / 3"). A reader who copies one gets another identifier. An rsID link never breaks now, nor does
its cell, a PMID link is not broken inside, and the two columns that print an rsID as plain text break a word only where nothing else fits.

These tests print fixture tables built in the report's own markup and the real report of the committed synthetic chip, in Chromium at the PDF's printable width, and fail when an identifier is laid out on
two lines or a table is clipped. The control of each is the stylesheet without the rules, so none passes by a fixture that cannot split. They need Playwright's Chromium and skip without it; the
PDF test also needs PyMuPDF. Synthetic inputs only."""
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

_START = "/* IDENTIFIERS STAY WHOLE ON PAPER"
_ANCHORS = "  .rsid-cell,.rsid-cell a,.ref-pmids a{white-space:nowrap!important;overflow-wrap:normal!important}\n"
_REF_COLUMN = "  .ref-tbl td:nth-child(2){overflow-wrap:break-word}\n"
_CURATED_COLUMN = "  .snp-tbl:not(:has(th:nth-child(8))) td:nth-child(3){overflow-wrap:break-word}\n"


_G7_START = "  /* G7 (E-33 / A-05 / H-33 / Q-11"
_G7_END = "  .ref-tbl th:nth-child(5),.ref-tbl td:nth-child(5){width:18%}\n"


def _without_g7(css: str) -> str:
    """The stylesheet before RC7 G7's table rules (2026-12-03): they keep the words of a narrow table whole, which also keeps its identifiers whole, so the controls below are measured without them: each identifier
    rule here is still the one that protects the identifier on the wide tables G7 leaves on `anywhere`."""
    i = css.index(_G7_START)
    j = css.index(_G7_END) + len(_G7_END)
    return css[:i] + css[j:]


def _without(css: str, *lines: str) -> str:
    css = _without_g7(css)
    for line in lines:
        assert css.count(line) == 1, line
        css = css.replace(line, "")
    return css


def _without_the_identifier_rules(css: str) -> str:
    """The stylesheet before this change: from the comment that opens the block to the last of its three rules."""
    css = _without_g7(css)
    i = css.index(_START)
    j = css.index(_CURATED_COLUMN) + len(_CURATED_COLUMN)
    return css[:i] + css[j:]


LONG = ("A published association near this gene, as the GWAS Catalog records it, with a study, a p value, an effect size and the population it was measured in, "
        "so that the summary column wants most of the page and the narrow columns beside it are squeezed")
#: an identifier for each way a printed table carries one, each with a number of its own
RSID_LINK_CURATED, VARIANT_PLAIN, RSID_LINK_REF, REF_PLAIN, PMIDS = "rs1111111", "rs4444444", "rs5555555", "rs3333333", ("2222221", "2222222", "2222223")


def _link(rs: str) -> str:
    return f'<a href="https://www.ncbi.nlm.nih.gov/snp/{rs}" target="_blank" rel="noopener">{rs}</a>'


def _tables() -> str:
    curated_rows = "".join(
        f'<tr><td class="rsid-cell">{_link(RSID_LINK_CURATED)}</td><td><strong>FTO</strong></td><td>{VARIANT_PLAIN}</td><td class="gt-cell">AT</td><td>1 copy</td><td>Moderate</td>'
        f'<td class="sum-cell">{LONG}</td></tr>' for _ in range(4))
    pmids = " ".join(f'<a href="https://pubmed.ncbi.nlm.nih.gov/{n}" target="_blank" rel="noopener">PMID:{n}</a>' for n in PMIDS)
    ref_rows = "".join(
        f'<tr><td class="rsid-cell">{_link(RSID_LINK_REF)}</td><td><strong>APOE</strong> E4 allele ({REF_PLAIN})</td><td><span class="ref-level lvl-clin">Clinical-Validated</span></td>'
        f'<td class="sum-cell">{LONG}</td><td class="ref-pmids">{pmids}</td></tr>' for _ in range(4))
    return ('<div class="tbl-wrap"><table class="snp-tbl"><thead><tr><th>rsID</th><th>Gene</th><th>Variant</th><th>Genotype</th><th>Risk Alleles</th><th>Significance</th><th>Summary</th></tr></thead>'
            f'<tbody>{curated_rows}</tbody></table></div>'
            '<div class="tbl-wrap"><table class="ref-tbl"><thead><tr><th>rsID</th><th>Gene / Variant</th><th>Evidence Level</th><th>Summary</th><th>PMIDs</th></tr></thead>'
            f'<tbody>{ref_rows}</tbody></table></div>')


def _page(body: str, css: str = REPORT_CSS) -> str:
    return (f"<!DOCTYPE html><html><head><meta charset='utf-8'><style>{css}</style><style>{LAYOUT_CSS}</style></head>"
            f"<body><div class='wrap'>{body}</div></body></html>")


def _measure(markup: str) -> dict:
    try:
        return po.measure(markup)
    except RuntimeError as e:        # no Playwright or no Chromium on this machine
        pytest.skip(str(e))


def _split(res: dict) -> set[str]:
    return {i["text"] for i in res["identifiers"]["split"]}


def test_without_the_rules_every_kind_of_printed_identifier_is_cut_in_two():
    """Non-vacuity: the fixture reproduces the defect for each of the four ways a table carries an identifier."""
    res = _measure(_page(_tables(), _without_the_identifier_rules(REPORT_CSS)))
    cut = _split(res)
    assert {RSID_LINK_CURATED, VARIANT_PLAIN, RSID_LINK_REF, REF_PLAIN} <= cut, cut
    assert set(PMIDS) & cut, cut
    assert res["identifiers"]["total"] >= 20 and not res["tables"], "the cells wrap and nothing is clipped, which is why the break was accepted"


def test_with_the_rules_no_identifier_is_cut_and_no_table_is_clipped():
    res = _measure(_page(_tables()))
    assert res["identifiers"]["split"] == [] and res["identifiers"]["total"] >= 20, po.describe(res)
    assert not res["tables"] and not res["wide_boxes"], po.describe(res)


@pytest.mark.parametrize(("rule", "cut"), [
    (_ANCHORS, {RSID_LINK_CURATED, RSID_LINK_REF, *PMIDS}),
    (_REF_COLUMN, {REF_PLAIN}),
    (_CURATED_COLUMN, {VARIANT_PLAIN}),
], ids=["identifier links", "references table's Gene / Variant column", "curated tables' Variant column"])
def test_each_rule_is_needed_for_what_it_protects(rule, cut):
    res = _measure(_page(_tables(), _without(REPORT_CSS, rule)))
    assert cut & _split(res), f"without this rule none of {sorted(cut)} is cut: the fixture does not need it"
    others = _split(res) - cut
    assert not others, f"removing one rule cut identifiers it does not protect: {sorted(others)}"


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


def test_no_identifier_of_the_synthetic_report_is_cut_in_print(report_html):
    res = _measure(report_html)
    assert res["identifiers"]["total"] >= 50, "the real report carries identifiers to measure"
    assert res["identifiers"]["split"] == [] and not res["tables"], po.describe(res)


def test_the_same_report_without_the_rules_has_identifiers_cut_in_print(report_html):
    """Non-vacuity on the real report: its curated and references tables cut identifiers before."""
    old = report_html.replace(REPORT_CSS, _without_the_identifier_rules(REPORT_CSS))
    assert old != report_html
    assert _measure(old)["identifiers"]["split"], "the real report does not reproduce the defect without the rules"


def test_the_tool_reports_and_fails_on_a_cut_identifier(tmp_path, capsys):
    broken, whole = tmp_path / "broken.html", tmp_path / "whole.html"
    broken.write_text(_page(_tables(), _without_the_identifier_rules(REPORT_CSS)), encoding="utf-8")
    whole.write_text(_page(_tables()), encoding="utf-8")
    try:
        assert po.main([str(broken)]) == 1
        text = capsys.readouterr().out
        assert "broken across lines" in text and RSID_LINK_CURATED in text
        assert po.main([str(whole)]) == 0
    except RuntimeError as e:
        pytest.skip(str(e))
    assert "0 broken across lines" in capsys.readouterr().out


def test_the_printed_pdf_text_has_no_identifier_continued_on_the_next_line(tmp_path):
    """The check the review made: extract the PDF's text and look for an identifier whose digits continue on the next line."""
    fitz = pytest.importorskip("fitz")
    sync_api = pytest.importorskip("playwright.sync_api")

    def printed(css: str) -> str:
        source = tmp_path / "t.html"
        source.write_text(_page(_tables(), css), encoding="utf-8")
        with sync_api.sync_playwright() as pw:
            try:
                browser = pw.chromium.launch()
            except Exception as exc:
                pytest.skip(f"Chromium is not available: {exc}")
            tab = browser.new_page()
            tab.goto(source.as_uri())
            tab.pdf(path=str(tmp_path / "t.pdf"), format="A4", print_background=True, margin={"top": "18mm", "bottom": "22mm", "left": "14mm", "right": "14mm"})
            browser.close()
        return "\n".join(page.get_text("text") for page in fitz.open(str(tmp_path / "t.pdf")))

    cut = r"\brs\d+\n\d|PMID:\s?\d+\n\d"
    assert not re.findall(cut, printed(REPORT_CSS))
    assert re.findall(cut, printed(_without_the_identifier_rules(REPORT_CSS))), "non-vacuity: the stylesheet before this change cuts them"
