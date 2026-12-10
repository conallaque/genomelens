# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E37 (ledger E-328): two headings of the report keep their spaces in the PDF's outline.

The outline E27 added to the exported PDF is built by Chromium from each heading's rendered text, and the spaces between a flex container's items are lost there. Two headings were flex containers: the APOE
heading read "APOE Genotype:E3/E4Above Average" (the genotype and the risk label are separate spans) and the supplement section's read "SUPPLEMENTSSupplement stack" (a small kicker above the title, inside the heading).
The APOE heading is now an ordinary block of inline pieces, with the space after the genotype kept inside the genotype's span, where the outline keeps it. The supplement kicker repeats the title's own word and is
decoration, so it sits above the heading, outside it, hidden from assistive technology: the heading's name, in the outline and for a screen reader, is the title alone. (Measured in Chromium: a kicker marked
`aria-hidden` inside the heading is still in the outline name.) The section's layout is unchanged: the kicker and the title stack in a wrapper that has the heading's old flex column. This measures the real report page
and the real section markup in Chromium's PDF, and rebuilds the old markup and stylesheet as the control. Skipped without Playwright's Chromium or PyMuPDF. Synthetic inputs only.
"""
from __future__ import annotations

import contextlib
import io
import re
import tempfile
from pathlib import Path

import pytest

fitz = pytest.importorskip("fitz")
sync_api = pytest.importorskip("playwright.sync_api")

with contextlib.redirect_stdout(io.StringIO()):
    from core import pdf_export as pe
    from report import assemble
    from report.components.report_css import REPORT_CSS
    from wellness import supplement_dashboard as dash

_FLEX_APOE_RULE = ".apoe-section h2{border-bottom-color:transparent;display:flex;\n  align-items:center;gap:10px;flex-wrap:wrap}\n"
_KICKER_ABOVE = '<span class="sx-rs-kick" aria-hidden="true">Supplements</span><h2 class="sx-rs-title" id="sx-rs-h">Supplement stack</h2>'
_KICKER_INSIDE = '<h2 class="sx-rs-title" id="sx-rs-h"><span class="sx-rs-kick">Supplements</span>Supplement stack</h2>'


def _outline(html: str) -> list[str]:
    with tempfile.TemporaryDirectory() as td:
        source, pdf = Path(td) / "page.html", Path(td) / "page.pdf"
        source.write_text(html, encoding="utf-8")
        with sync_api.sync_playwright() as pw:
            try:
                browser = pw.chromium.launch()
            except Exception as exc:        # no browser binary on this machine
                pytest.skip(f"Chromium is not available: {exc}")
            page = browser.new_page()
            page.goto(source.as_uri())
            page.pdf(path=str(pdf), format="A4", **pe._accessible_pdf_options(page))
            browser.close()
        return [title for _level, title, _page in fitz.open(str(pdf)).get_toc()]


def _page_of(section: str, css: str = REPORT_CSS) -> str:
    return f"<!DOCTYPE html><html lang='en'><head><meta charset='utf-8'><title>Probe</title><style>{css}</style></head><body><main><h1>Probe</h1>{section}</main></body></html>"


def _report(genotype: str | None) -> str:
    with contextlib.redirect_stdout(io.StringIO()):
        return assemble.build_html_report(tier1_results=[], apoe_genotype=genotype, ai_results={}, exec_summary=None, dna_filepath="/synthetic/t.vcf.gz",
                                          no_ai=True, model="none", report_mode="comprehensive")


def test_the_apoe_heading_with_no_genotype_keeps_its_spaces_in_the_outline_of_the_real_report_page():
    assert "APOE genotype: Not Determined" in _outline(_report(None))


def test_the_apoe_heading_with_a_genotype_and_a_label_keeps_its_spaces_in_the_outline_of_the_real_report_page():
    report = _report("E3/E4")
    heading = re.search(r'<section class="apoe-section[^>]*>\s*(<h2>.*?</h2>)', report, re.S).group(1)
    assert re.search(r'<span class="apoe-gt">E3/E4 </span><span class="apoe-rl">[^<]+</span></h2>', heading), heading
    label = re.search(r'<span class="apoe-rl">([^<]+)</span>', heading).group(1)
    assert f"APOE genotype: E3/E4 {label}" in _outline(report)


def test_the_supplement_sections_outline_name_is_its_title_alone():
    section = dash.render_report_section({})
    assert _KICKER_ABOVE in section and '<div class="sx-rs-titlewrap">' + _KICKER_ABOVE + "</div>" in section
    titles = _outline(_page_of(section))
    assert "Supplement stack" in titles and not [t for t in titles if "SUPPLEMENTS" in t.upper()], titles


def test_the_old_markup_runs_the_words_together_in_the_same_measurement():
    """The control: the flex row and the kicker inside the heading, as they were, give the two broken names, so the tests above measure the defect."""
    assert "display:flex" not in re.search(r"\.apoe-section h2\{[^}]*\}", REPORT_CSS).group(0)
    old_css = REPORT_CSS.replace(".apoe-section h2{border-bottom-color:transparent}\n", _FLEX_APOE_RULE)
    assert old_css != REPORT_CSS
    apoe = ('<section class="apoe-section apoe-gray" id="apoe"><h2>APOE Genotype: <span class="apoe-gt">E3/E4</span> <span class="apoe-rl">Above Average</span></h2><p>x</p></section>')
    assert "APOE Genotype:E3/E4Above Average" in _outline(_page_of(apoe, old_css))
    section = dash.render_report_section({})
    old_section = (section.replace('<div class="sx-rs-titlewrap">' + _KICKER_ABOVE + "</div>", _KICKER_INSIDE)
                   .replace("</style>", ".sx-rs h2.sx-rs-title{display:flex;flex-direction:column;gap:2px}</style>", 1))
    assert old_section != section and "SUPPLEMENTSSupplement stack" in _outline(_page_of(old_section))
