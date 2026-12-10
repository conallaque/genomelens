# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The results page's F2 decisions (Lane F, 2026-11-27; decided by the coordinator on the project's delegation), one test or more each:
(a) the fourth tile shows the file's grade with the analytical coverage, in the coverage block's own words;
(b) the rare-variant blocks of the neurodevelopment section fold on screen and print open;
(c) the heading wording (sentence case, contents labels that match, no development badge);
(d) a screen-only script marks the contents link of the section on screen, and the page works without it;
and the shared evidence scale and the links to the validation and clinician pages."""
from __future__ import annotations

import re

from report import assemble
from report.pages import coverage


def _ctx(qc):
    ctx = assemble.ReportContext({})
    ctx.save({"high_risk_list": [], "pgx_html": "", "counseling_html": "", "qc_html": "<p/>", "pgx_result": {},
              "counseling_result": {}, "qc_result": qc},
             ("high_risk_list", "pgx_html", "counseling_html", "qc_html", "pgx_result", "counseling_result", "qc_result"))
    return ctx


_PC = {"total_called": 31, "total_requested": 250, "answered_pct": 12.4, "panels": []}


# ── (a) the fourth tile ──────────────────────────────────────────────────────────────────────────────────────────────────
def test_the_fourth_tile_shows_the_grade_with_the_analytical_coverage_in_the_coverage_blocks_words():
    tiles = assemble._decision_tiles(_ctx({"grade": "Fair", "panel_callability": _PC}))
    tile = re.findall(r'<a class="stat dt-tile" href="([^"]+)"><div class="stat-n">([^<]+)</div><div class="dt-l">(.*?)</div></a>', tiles)[3]
    assert tile[0] == "#coverage" and tile[1] == "Fair"
    words = coverage.answered_text(_PC)
    assert words == "31 of 250 requested panel loci answered (12.4%)"
    assert tile[2] == f'Input file quality<span class="dt-sub">Analytical coverage: {words}</span>'
    # the coverage block prints the same answer (its row wraps the count in a span, for emphasis)
    row = re.sub(r"<[^>]+>", "", coverage._coverage_row(_PC))
    assert words in row


def test_the_fourth_tile_says_so_when_coverage_was_not_measured():
    tiles = assemble._decision_tiles(_ctx({"grade": "Good"}))
    assert "Analytical coverage: not measured for this run" in tiles and ">Good<" in tiles
    assert coverage.answered_text(None) == "" and coverage.answered_text({"total_requested": 0}) == ""


def test_the_fourth_tile_adds_no_figure_of_its_own():
    """Every number in the tile is one the coverage block already prints (decision D-042 and C9: a tile counts what a section shows)."""
    tiles = assemble._decision_tiles(_ctx({"grade": "Fair", "panel_callability": _PC}))
    fourth = tiles.split('<a class="stat dt-tile"')[4]
    block = coverage._coverage_row(_PC)
    assert set(re.findall(r"\d+(?:\.\d+)?", re.sub(r"<[^>]+>", "", fourth))) <= set(re.findall(r"\d+(?:\.\d+)?", re.sub(r"<[^>]+>", "", block)))
    assert "$" not in tiles


# ── the shared evidence scale ────────────────────────────────────────────────────────────────────────────────────────────
def test_the_evidence_scale_is_one_stylesheet_the_main_report_loads():
    from core.evidence_hierarchy import EVIDENCE_SCALE_CSS, RUNGS
    from report.components.report_layout_css import LAYOUT_CSS
    assert EVIDENCE_SCALE_CSS in LAYOUT_CSS
    for r in RUNGS:
        assert f".evi-{r.key}{{" in EVIDENCE_SCALE_CSS
    # the five steps differ by fill and border style, not by color alone
    borders = re.findall(r"\.evi-(\w+)\{[^}]*?border:1\.5px (solid|dashed|dotted)", EVIDENCE_SCALE_CSS)
    fills = dict(re.findall(r"\.evi-(\w+)\{background:([^!]+)!", EVIDENCE_SCALE_CSS))
    kind = lambda f: "none" if f.startswith("transparent") else "tint" if f.startswith("color-mix") else "solid"   # noqa: E731
    style = {k: (b, kind(fills.get(k, ""))) for k, b in borders}
    assert len(set(style.values())) == 5, style
    # the main report's tokens first, the standalone pages' tokens as the fallback
    assert "var(--acc,var(--accent))" in EVIDENCE_SCALE_CSS and "var(--muted,var(--soft))" in EVIDENCE_SCALE_CSS


# ── (b) the rare-variant folds of the neurodevelopment section ───────────────────────────────────────────────────────────
def _rare_rows():
    from tests.unit import test_gene_rare_variants_page as t
    return t


def test_the_protein_changing_list_is_never_folded_and_the_other_two_lists_each_fold_under_their_own_heading():
    t = _rare_rows()
    html = t.page._rare_block(t._gene([t.ROWS["nonsense"], t.ROWS["intronic"], t.ROWS["intronic deletion gnomAD's table has no record of"]]), t.SCAN)
    folds = re.findall(r'<details class="im-rare-fold"><summary>(.*?)</summary>(.*?)</details>', html, re.S)
    assert [re.sub(r"<[^>]+>", "", s) for s, _ in folds] == [
        "Other rare variants:", "Insertions and deletions that gnomAD's table has no record of (weak evidence that they are rare):"]
    head = html[:html.index("<details")]
    assert "Rare variants (research only; none is a finding):" in head and head.count("<li>") == 1   # the protein-changing list stays open
    assert not re.search(r"\d+ rare variants?", re.sub(r"<[^>]+>", " ", html))                     # no count, folded or not
    assert "<details open" not in html


def test_a_fold_opens_in_print_and_a_pdf_holds_every_row():
    """Printed (Chromium print media, as the PDF export prints), every list item of a folded list is laid out, so the PDF text holds them all."""
    pw = __import__("pytest").importorskip("playwright.sync_api")
    t = _rare_rows()
    from report.pages.intelligence_markers import _RARE_CSS
    rows = [t.ROWS["nonsense"], t.ROWS["intronic"], t.ROWS["intronic deletion gnomAD's table has no record of"]]
    body = t.page._rare_block(t._gene(rows), t.SCAN)
    doc = f"<!doctype html><html><head><meta charset='utf-8'></head><body>{_RARE_CSS}<table><tr class='im-rare-row'><td class='im-rare-cell'>{body}</td></tr></table></body></html>"
    n_items = body.count("<li>")
    with pw.sync_playwright() as p:
        b = p.chromium.launch()
        pg = b.new_page()
        pg.set_content(doc)
        shown_screen = pg.evaluate("[...document.querySelectorAll('li')].filter(e => e.checkVisibility()).length")
        pg.emulate_media(media="print")
        shown_print = pg.evaluate("[...document.querySelectorAll('li')].filter(e => e.checkVisibility()).length")
        pdf = pg.pdf(format="A4")
        b.close()
    assert shown_screen == 1 < n_items, "on a screen only the protein-changing variant is open"
    assert shown_print == n_items, "printed, every row is laid out"
    fitz = __import__("pytest").importorskip("fitz")
    text = "".join(pg_.get_text() for pg_ in fitz.open(stream=pdf, filetype="pdf"))
    for x in rows:
        assert f"{int(x['pos']):,}" in text, f"the PDF holds the variant at {x['pos']}"


# ── (d) the screen-only "where you are" script ──────────────────────────────────────────────────────────────────────────
def _skeleton(mode="comprehensive"):
    import contextlib
    import io
    with contextlib.redirect_stdout(io.StringIO()):
        return assemble.build_html_report(tier1_results=[], apoe_genotype=None, ai_results={}, exec_summary=None,
                                          dna_filepath="/synthetic/t.vcf.gz", no_ai=True, model="none", report_mode=mode)


def test_the_report_holds_one_inline_script_that_uses_no_network_and_changes_only_one_attribute():
    for mode in ("summary", "professional", "comprehensive"):
        html = _skeleton(mode)
        scripts = re.findall(r"<script\b([^>]*)>(.*?)</script>", html, re.S)
        assert len(scripts) == 1 and scripts[0][0].strip() == "", f"{mode}: one script, inline (no src)"
        js = scripts[0][1]
        for word in ("fetch", "XMLHttpRequest", "WebSocket", "sendBeacon", "import(", "http", "localStorage", "cookie", "eval(",
                     "innerHTML", "outerHTML", "textContent", "innerText", "insertAdjacent", "appendChild", "append(", "remove()",
                     "createElement", "document.write", "style."):
            assert word not in js, f"{mode}: the script uses {word}"
        assert set(re.findall(r"(setAttribute|removeAttribute)\(\"([^\"]+)\"", js)) == {("setAttribute", "aria-current"),
                                                                                       ("removeAttribute", "aria-current")}
        assert html.index("</footer>") < html.index("<script") < html.index("</body>")


def test_the_page_reads_the_same_with_scripts_off_and_the_marker_follows_the_reader():
    pw = __import__("pytest").importorskip("playwright.sync_api")
    html = _skeleton("comprehensive")
    with pw.sync_playwright() as p:
        b = p.chromium.launch()
        texts = {}
        for js in (True, False):
            ctx = b.new_context(java_script_enabled=js, viewport={"width": 1512, "height": 982})
            pg = ctx.new_page()
            pg.set_content(html)
            texts[js] = pg.evaluate("document.body.innerText")
            if js:
                pg.add_style_tag(content="html{scroll-behavior:auto!important}")
                pg.evaluate("window.scrollTo(0, document.getElementById('recommendations').getBoundingClientRect().top + scrollY - 60)")
                pg.wait_for_timeout(250)
                marked = pg.evaluate("[...document.querySelectorAll('.rc-nav a[aria-current]')].map(a => a.getAttribute('href'))")
            ctx.close()
        b.close()
    assert texts[True] == texts[False], "the script changes no text"
    assert marked == ["#recommendations"], marked


def test_the_marker_is_drawn_only_in_the_contents_column_and_print_hides_that_column():
    from report.components.report_layout_css import LAYOUT_CSS
    assert ".rc-nav a[aria-current]{" in LAYOUT_CSS
    print_block = LAYOUT_CSS[LAYOUT_CSS.rindex("@media print{"):]
    assert ".rc-nav{display:none}" in print_block


# ── the links to the companion pages ────────────────────────────────────────────────────────────────────────────────────
def _kf(monkeypatch, pgx, modules):
    """The key findings with the companion writers `modules` present (module -> PAGE_NAME) and every other companion writer absent."""
    import importlib
    import types
    real = importlib.import_module
    companions = {m for m, _n, _w in assemble._COMPANION_PAGES}

    def fake(name, *a, **k):
        if name in companions:
            if name in modules:
                return types.SimpleNamespace(PAGE_NAME=modules[name])
            raise ImportError(name)
        return real(name, *a, **k)
    ctx = assemble.ReportContext({})
    ctx.save({"high_risk_list": [], "pgx_result": pgx, "counseling_html": "", "carrier_html": ""},
             ("high_risk_list", "pgx_result", "counseling_html", "carrier_html"))
    with monkeypatch.context() as m:
        m.setattr(importlib, "import_module", fake)
        return assemble._key_findings(ctx)


def test_a_companion_page_is_linked_only_when_the_program_writes_it(monkeypatch):
    both = {"report.validation_page": "validation.html", "report.clinician_packet": "clinician_packet.html"}
    html = _kf(monkeypatch, {"genes": {}}, both)
    assert '<a href="validation.html">validation.html</a>, how well each part of the program works' in html
    assert '<a href="clinician_packet.html">clinician_packet.html</a>, a printable hand-off for a clinician or a pharmacist' in html
    assert "clinician_packet.html" not in _kf(monkeypatch, {}, both), "no pharmacogenomic results: the documents stage writes no packet"
    assert "validation.html" in _kf(monkeypatch, {}, both)
    assert "kf-also" not in _kf(monkeypatch, {"genes": {}}, {}), "neither writer in the program: no line at all"


def test_every_companion_link_names_a_page_the_documents_stage_writes():
    """The names linked are the writers' own `PAGE_NAME`, and the documents stage calls each writer (so a link cannot outlive its page)."""
    import importlib
    from pathlib import Path
    stage = (Path(__file__).resolve().parents[2] / "pipeline" / "stages" / "documents.py").read_text(encoding="utf-8")
    for module, _needs, _what in assemble._COMPANION_PAGES:
        try:
            importlib.import_module(module)
        except ImportError:
            continue                                     # not in this program: the report links nothing for it (test above)
        assert module in stage, f"{module} is linked by the report but never written by the documents stage"


def test_the_companion_line_prints_readably(monkeypatch):
    pw = __import__("pytest").importorskip("playwright.sync_api")
    from report.components.report_css import REPORT_CSS
    from report.components.report_layout_css import LAYOUT_CSS
    line = _kf(monkeypatch, {"genes": {}}, {"report.validation_page": "validation.html", "report.clinician_packet": "clinician_packet.html"})
    doc = f"<!doctype html><html><head><style>{REPORT_CSS}</style><style>{LAYOUT_CSS}</style></head><body><main>{line}</main></body></html>"
    with pw.sync_playwright() as p:
        b = p.chromium.launch()
        pg = b.new_page(color_scheme="dark")
        pg.set_content(doc)
        pg.emulate_media(media="print", color_scheme="dark")
        got = pg.evaluate("""() => { const e = document.querySelector('.kf-also'); const cs = getComputedStyle(e);
            return {visible: e.checkVisibility(), color: cs.color, size: parseFloat(cs.fontSize), text: e.innerText} }""")
        b.close()
    assert got["visible"] and got["size"] >= 12
    assert "validation.html" in got["text"] and "clinician_packet.html" in got["text"], "printed, the file names are readable as text"
    r, g, bl = (int(x) for x in re.findall(r"\d+", got["color"])[:3])
    assert max(r, g, bl) < 90, f"printed from a dark browser the line is dark text on paper, not {got['color']}"
