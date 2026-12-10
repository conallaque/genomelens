# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E25 (ledger E-325): the main report has the landmarks and the one heading a screen reader navigates by, in every mode, and its sideways-scrolling boxes take the keyboard.

axe-core 4.10.3 over the first batch-3 renders (2026-11-26) found, on the main report of each mode: no `<h1>` (the title was a `div`), no `<main>` landmark (so 297 nodes of the comprehensive report outside any landmark), links in running
text told apart from the text by color alone at 1.2 to 2.6 to 1 (WCAG 1.4.1 asks for 3 to 1 or more than color), and a box that scrolls sideways with no keyboard access (WCAG 2.1.1, level A). It also showed that the summary report never
closed the `div.wrap` that holds its body, because the closing tag lived in the methodology section, which the summary does not hold. The title is now the `h1`, `<main id="report-main">` holds everything between the header and the footer
and is closed for every mode, links in paragraphs and list items are underlined, and `report/accessibility.py` gives each scrolling box `tabindex="0"` where the pipeline writes the page. These tests build the real report in each mode and read
its structure, render the header and the links in Chromium (skipped without it), and run the finisher. The structure tests fail at E24; the header test shows the `h1` looks as the `div` did. Synthetic inputs only.
"""
from __future__ import annotations

import contextlib
import io
import itertools
import re
import tempfile
from html.parser import HTMLParser
from pathlib import Path

import pytest

with contextlib.redirect_stdout(io.StringIO()):
    from report import assemble
    from report.accessibility import focusable_scrollers
    from report.components.report_css import REPORT_CSS
    from report.components.report_layout_css import LAYOUT_CSS
    from report.reader_text import reader_text

MODES = ("summary", "professional", "comprehensive")
VOID = {"area", "base", "br", "col", "embed", "hr", "img", "input", "link", "meta", "source", "track", "wbr"}
TRACKED = {"div", "section", "main", "header", "footer", "nav", "table", "ul", "ol", "details", "article", "aside"}


@pytest.fixture(scope="module")
def reports() -> dict[str, str]:
    with contextlib.redirect_stdout(io.StringIO()):
        return {m: assemble.build_html_report(tier1_results=[], apoe_genotype=None, ai_results={}, exec_summary=None, dna_filepath="/synthetic/t.vcf.gz",
                                              no_ai=True, model="none", report_mode=m) for m in MODES}


class _Outline(HTMLParser):
    """Counts landmarks, lists the body's direct children, the headings in order, and the tracked tags left open or closed without an opener."""

    def __init__(self) -> None:
        super().__init__(convert_charrefs=True)
        self.counts: dict[str, int] = {}
        self.stack: list[str] = []
        self.body_children: list[str] = []
        self.headings: list[tuple[int, str]] = []
        self.problems: list[str] = []
        self._in_body = False
        self._heading: list | None = None

    def handle_starttag(self, tag, attrs):
        self.counts[tag] = self.counts.get(tag, 0) + 1
        if tag == "body":
            self._in_body = True
        elif self._in_body and not self.stack and tag not in ("script", "style"):
            self.body_children.append(tag)
        if re.fullmatch(r"h[1-6]", tag):
            self._heading = [int(tag[1]), ""]
        if tag in TRACKED:
            self.stack.append(tag)

    def handle_endtag(self, tag):
        if re.fullmatch(r"h[1-6]", tag) and self._heading:
            self.headings.append((self._heading[0], " ".join(self._heading[1].split())))
            self._heading = None
        if tag in TRACKED:
            if self.stack and self.stack[-1] == tag:
                self.stack.pop()
            else:
                self.problems.append(f"</{tag}> with {self.stack[-1] if self.stack else 'nothing'} open")

    def handle_data(self, data):
        if self._heading is not None:
            self._heading[1] += data


def _outline(html: str) -> _Outline:
    p = _Outline()
    p.feed(html)
    p.close()
    return p


# ── the structure, in every mode ────────────────────────────────────────────────────────────────────────────────────────
@pytest.mark.parametrize("mode", MODES)
def test_the_page_has_one_h1_one_main_one_header_and_one_footer(reports, mode):
    counts = _outline(reports[mode]).counts
    assert [counts.get(t, 0) for t in ("h1", "main", "header", "footer")] == [1, 1, 1, 1], counts


@pytest.mark.parametrize("mode", MODES)
def test_the_h1_is_the_title_and_the_first_heading(reports, mode):
    headings = _outline(reports[mode]).headings
    assert headings[0][0] == 1 and headings[0][1].startswith("DNA Analysis Report"), headings[:2]


@pytest.mark.parametrize("mode", MODES)
def test_every_block_tag_is_closed_and_none_is_closed_twice(reports, mode):
    """The summary report left `div.wrap` open: the tag that closed it was the methodology's, and the summary holds no methodology."""
    p = _outline(reports[mode])
    assert p.stack == [] and p.problems == [], (p.stack[:3], p.problems[:3])


@pytest.mark.parametrize("mode", MODES)
def test_everything_in_the_body_is_inside_a_landmark(reports, mode):
    assert _outline(reports[mode]).body_children == ["header", "main", "footer"]


@pytest.mark.parametrize("mode", MODES)
def test_heading_levels_never_skip_going_down(reports, mode):
    levels = [level for level, _ in _outline(reports[mode]).headings]
    jumps = [(a, b) for a, b in itertools.pairwise(levels) if b > a + 1]
    assert not jumps and len(levels) >= 2, jumps


@pytest.mark.parametrize("mode", MODES)
def test_the_contents_nav_and_the_sections_are_inside_main(reports, mode):
    html = reports[mode]
    inside = html[html.index("<main"):html.index("</main>")]
    assert 'aria-label="Contents"' in inside and "<h2" in inside and "<footer" not in inside and "<header" not in inside.split("<main", 1)[1]


# ── the header looks as it did, and the links ──────────────────────────────────────────────────────────────────────────
_PROPS = ["display", "fontSize", "fontWeight", "letterSpacing", "lineHeight", "marginTop", "marginBottom", "whiteSpace", "color"]


def _browser_page(html: str):
    try:
        from playwright.sync_api import sync_playwright
    except ImportError:
        pytest.skip("Playwright is not installed")
    pw = sync_playwright().start()
    try:
        browser = pw.chromium.launch()
    except Exception as e:      # no browser binary on this machine
        pw.stop()
        pytest.skip(f"Chromium is not available: {e}")
    page = browser.new_context(viewport={"width": 1100, "height": 800}).new_page()
    td = tempfile.TemporaryDirectory()
    path = Path(td.name) / "p.html"
    path.write_text(html, encoding="utf-8")
    page.goto(path.as_uri(), wait_until="load")
    return page, lambda: (browser.close(), pw.stop(), td.cleanup())


def test_the_h1_looks_as_the_div_it_replaces_did():
    header = assemble._page_header(ai_tier_note="", dna_filename="t", qc_chip="<span class='qc-chip'>QC: Fair</span>", report_date="November 26, 2026 at 03:46")
    as_div = header.replace('<h1 class="hdr-title">', '<div class="hdr-title">').replace("</span></h1>", "</span></div>")
    assert as_div != header
    results = []
    for variant in (header, as_div):
        html = f"<!DOCTYPE html><html><head><meta charset='utf-8'><style>{REPORT_CSS}</style><style>{LAYOUT_CSS}</style></head><body>{variant}</main></body></html>"
        page, close = _browser_page(html)
        try:
            results.append(page.evaluate("""(props) => { const e = document.querySelector('.hdr-title'); const s = getComputedStyle(e); const r = e.getBoundingClientRect();
                return {tag: e.tagName, box: [Math.round(r.width), Math.round(r.height)], ...Object.fromEntries(props.map(p => [p, s[p]]))}; }""", _PROPS))
        finally:
            close()
    h1, div = results
    assert (h1.pop("tag"), div.pop("tag")) == ("H1", "DIV")
    assert h1 == div, {k: (h1[k], div[k]) for k in h1 if h1[k] != div[k]}


def test_links_in_running_text_are_underlined_and_the_contents_links_are_not():
    body = ('<main class="wrap"><p>Text with <a id="p" href="#x">a link</a>.</p><ul><li>Item with <a id="li" href="#x">a link</a></li></ul>'
            '<div class="econ-sub">Sub with <a id="sub" href="#x">a link</a></div><table><tr><td>Cell with <a id="td" href="#x">a link</a></td></tr></table><div class="sum-cell">Cell with <a id="sum" href="#x">a link</a></div>'
            '<nav class="toc rc-nav" aria-label="Contents"><div class="toc-links"><a id="toc" href="#x">Contents link</a></div></nav></main>')
    page, close = _browser_page(f"<!DOCTYPE html><html><head><meta charset='utf-8'><style>{REPORT_CSS}</style></head><body>{body}</body></html>")
    try:
        got = page.evaluate("() => Object.fromEntries(['p', 'li', 'sub', 'td', 'sum', 'toc'].map(id => [id, getComputedStyle(document.getElementById(id)).textDecorationLine]))")
    finally:
        close()
    assert got == {"p": "underline", "li": "underline", "sub": "underline", "td": "underline", "sum": "underline", "toc": "none"}, got


# ── the scrolling boxes ─────────────────────────────────────────────────────────────────────────────────────────────────
@pytest.mark.parametrize("box, tagged", [
    ('<div class="tbl-wrap"><table></table></div>', '<div class="tbl-wrap" tabindex="0"><table></table></div>'),
    ('<div class="tbl-wrap" style="margin-top:8px">', '<div class="tbl-wrap" style="margin-top:8px" tabindex="0">'),
    ('<div style="overflow-x:auto"><table></table></div>', '<div style="overflow-x:auto" tabindex="0"><table></table></div>'),
    ("<div style='overflow-x: auto'>", "<div style='overflow-x: auto' tabindex=\"0\">"),
    ('<div class="vk-tablewrap">', '<div class="vk-tablewrap" tabindex="0">'),
    ('<div class="a tbl-wrap b">', '<div class="a tbl-wrap b" tabindex="0">'),
])
def test_a_box_that_scrolls_sideways_takes_the_keyboard(box, tagged):
    assert focusable_scrollers(box) == tagged


@pytest.mark.parametrize("box", ['<div class="tbl-wrap" tabindex="-1">', '<div class="part">', '<div class="tbl-wrapper-not">', '<div style="overflow:hidden">',
                                 '<div class="econ-panel"><table class="tbl-wrap-like"></table></div>', "<span class='tbl-wrap'>"])
def test_nothing_else_is_touched(box):
    assert focusable_scrollers(box) == box


def test_the_finisher_is_idempotent_and_leaves_text_alone():
    page = '<p>tbl-wrap in a sentence</p><div class="tbl-wrap"><table></table></div>'
    once = focusable_scrollers(page)
    assert once.count('tabindex="0"') == 1 and focusable_scrollers(once) == once and once.startswith("<p>tbl-wrap in a sentence</p>")


def test_the_reader_text_boundary_applies_it_to_the_pages_the_pipeline_writes():
    with contextlib.redirect_stdout(io.StringIO()):
        from tools.demo.econ_reference_scenario import artifacts, build
        pages = artifacts(build())
    boxes = 0
    for name, html in pages.items():
        written = reader_text(html)
        for m in re.finditer(r"<div([^<>]*)>", written):
            if "tbl-wrap" in m.group(1) or re.search(r"overflow(?:-x)?\s*:\s*auto", m.group(1)):
                boxes += 1
                assert "tabindex" in m.group(1), (name, m.group(0)[:120])
    assert boxes >= 3, "non-vacuity: the reference scenario's pages have scrolling boxes"


def test_the_contents_heading_looks_as_the_h3_it_replaces_did():
    nav = ('<nav class="toc rc-nav" aria-label="Contents"><{tag}>Contents</{tag}><div class="toc-links"><a class="nl" href="#x">A section</a></div></nav>')
    props = ["display", "fontSize", "fontWeight", "letterSpacing", "textTransform", "color", "marginTop", "marginBottom", "paddingTop", "paddingBottom", "borderBottomWidth", "lineHeight"]
    results = []
    for tag in ("h2", "h3"):
        html = (f"<!DOCTYPE html><html><head><meta charset='utf-8'><style>{REPORT_CSS}</style><style>{LAYOUT_CSS}</style></head>"
                f"<body><main class='wrap'>{nav.format(tag=tag)}</main></body></html>")
        page, close = _browser_page(html)
        try:
            results.append(page.evaluate("""(props) => { const e = document.querySelector('nav.toc h2, nav.toc h3'); const s = getComputedStyle(e); const r = e.getBoundingClientRect();
                return {box: [Math.round(r.width), Math.round(r.height)], ...Object.fromEntries(props.map(p => [p, s[p]]))}; }""", props))
        finally:
            close()
    h2, h3 = results
    assert h2 == h3, {k: (h2[k], h3[k]) for k in h2 if h2[k] != h3[k]}
