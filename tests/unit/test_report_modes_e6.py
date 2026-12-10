# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""External review, 2026-11-24 (Lane E, P1-4): three report modes, so that not every audience has to read the whole report.

"163 pages is too long for a default personal report ... keep the existing comprehensive report, just stop requiring every audience to consume
it." `--report-mode summary | professional | comprehensive` writes the same report with fewer sections. A mode is a FILTER over the section keys
of `_PARTS` (and the sections written into the page after the build): it never recomputes or rewords, so a section a mode keeps is
byte-identical to that section in the comprehensive report, and the comprehensive report, the default, is the report as it was before.
Lane C's contract holds in every mode: four decision tiles in the hero, a contents column that lists only what the mode holds and links that
land, part numbers that are positions in `_PARTS` (so a dropped part leaves a gap and "see Part 3" stays true), and one visible line that says
which mode the report is. Synthetic inputs only (the committed chip)."""
from __future__ import annotations

import contextlib
import inspect
import io
import re
from pathlib import Path

import pytest

from core import report_modes
from report import assemble

ROOT = Path(__file__).resolve().parents[2]
SLOT = "<!--GENOMELENS:CANONICAL-ECON-SLOT-->"


# ── the tables ───────────────────────────────────────────────────────────────────────────────────────────────────────────
def test_the_modes_have_one_set_of_names_in_the_command_line_the_cover_and_the_builder():
    assert report_modes.MODES == ("summary", "professional", "comprehensive") == tuple(assemble.REPORT_MODES)
    assert report_modes.DEFAULT_MODE == "comprehensive" == assemble.DEFAULT_REPORT_MODE
    assert set(report_modes.NOTES) == {"summary", "professional"}              # the comprehensive report needs no note


def test_every_key_a_mode_names_is_a_key_of_the_parts_or_an_injected_section():
    """Lane C's (b): a section renamed in `_PARTS` cannot silently vanish from a mode."""
    parts_keys = {k for _a, _t, _n, groups in assemble._PARTS for _l, ks in groups for k in ks}
    for mode, keys in assemble.REPORT_MODES.items():
        assert keys <= parts_keys | set(assemble.INJECTED_SECTIONS), (mode, sorted(keys - parts_keys - set(assemble.INJECTED_SECTIONS)))
    assert assemble.REPORT_MODES["comprehensive"] == (parts_keys | set(assemble.INJECTED_SECTIONS)) - assemble._COMPACT_BLOCKS


def test_the_modes_nest_apart_from_the_compact_blocks_and_the_economics_block_never_comes_without_its_parts():
    m, summary_only, professional_only = assemble.REPORT_MODES, assemble._SUMMARY_BLOCKS, assemble._PROFESSIONAL_BLOCKS
    compact = summary_only | professional_only
    assert summary_only == {"pgx_actionable"} and professional_only == {"pgx_compact"}
    assert summary_only <= m["summary"] and professional_only <= m["professional"]
    assert not summary_only & m["professional"] and not professional_only & m["summary"] and not compact & m["comprehensive"]
    assert m["summary"] - compact < m["professional"] - compact < m["comprehensive"]
    for keys in m.values():
        assert ("economics_block" in keys) == ("health_economics" in keys) == ("other_values" in keys)


def test_the_summary_and_the_professional_report_leave_out_what_the_review_says_they_do():
    m = assemble.REPORT_MODES
    assert {"key_findings", "coverage", "recommendations", "pgx_actionable"} <= m["summary"] and "pgx" not in m["summary"]
    assert "methodology" not in m["summary"] and "methodology" in m["professional"]
    assert not {"economics_block", "categories", "supplements", "ancestry", "model_audit", "intelligence_markers"} & m["summary"]
    assert {"economics_block", "pgx_compact", "references", "clinical_variants", "pharmgkb"} <= m["professional"]
    assert not {"pgx", "pgx_actionable"} & m["professional"] and "pgx" in m["comprehensive"]
    assert not {"categories", "supplements", "ancestry", "model_audit", "intelligence_markers", "wellness", "allergy"} & m["professional"]
    assert "intelligence_markers" in m["comprehensive"] and "model_audit" in m["comprehensive"]


def test_an_unknown_mode_is_refused_before_anything_is_built():
    with pytest.raises(ValueError, match="unknown report mode"):
        assemble.report_mode_sections("brief")
    with pytest.raises(ValueError, match="unknown report mode"):
        assemble.build_html_report(tier1_results=[], apoe_genotype=None, ai_results={}, exec_summary=None, dna_filepath="/x.vcf",
                                   no_ai=True, model="none", report_mode="brief")


def test_every_section_the_mode_view_blanks_is_a_key_of_the_parts():
    keys = {k for _a, _t, _n, groups in assemble._PARTS for _l, ks in groups for k in ks}
    assert set(assemble._SECTION_FIELDS) <= keys


# ── the reports ──────────────────────────────────────────────────────────────────────────────────────────────────────────
@pytest.fixture(scope="module")
def reports() -> dict[str, str]:
    """The committed synthetic chip's main report in each mode (and the default), built as the pipeline builds it."""
    out: dict[str, str] = {}
    with contextlib.redirect_stdout(io.StringIO()):
        from core import qc as qcmod
        from pgx.core import analyze_pgx
        from pipeline.common import load_snp_database, parse_dna_file, tier1_lookup
        path = str(ROOT / "data" / "test_genome.txt")
        df = parse_dna_file(path)
        db = load_snp_database()
        tier1, apoe = tier1_lookup(df, db)
        qc = qcmod.run_qc(df, filepath=path, tier1_match_count=len(tier1), file_format="23andme", db_size=len(db))
        pgx = analyze_pgx(df)
        base = dict(tier1_results=tier1, apoe_genotype=apoe.genotype, ai_results={}, exec_summary=None, dna_filepath=path, no_ai=True,
                    model="none", pgx_result=pgx, qc_result=qc, supplements_in_report=True)
        from wellness import supplements

        def written(html: str, mode: str) -> str:
            """What the render stage does after the build: the supplement stack goes in only where the mode holds it."""
            return supplements.inject_report_section(html, {"stack": []}) if assemble.mode_holds(mode, "supplements") else html
        def same_minute(html: str) -> str:
            """The page says when it was built (to the minute in the header, to the second in the build stamp); four builds may straddle one."""
            html = re.sub(r"[A-Z][a-z]+ \d{2}, \d{4} at \d{2}:\d{2}", "DATE", html)
            return re.sub(r"\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}(?:\.\d+)?(?:[+-]\d{2}:\d{2}|Z)?", "TIMESTAMP", html)
        out["default"] = same_minute(written(assemble.build_html_report(**base), "comprehensive"))
        for mode in report_modes.MODES:
            out[mode] = same_minute(written(assemble.build_html_report(**base, report_mode=mode), mode))
    return out


def _sections(html: str) -> dict[str, str]:
    """Every <section id=...> of a page, outermost first, by id."""
    found = {}
    for m in re.finditer(r'<section\b[^>]*\bid="([^"]+)"', html):
        depth = 0
        for t in re.finditer(r"<section\b|</section>", html[m.start():]):
            depth += 1 if t.group(0).startswith("<section") else -1
            if depth == 0:
                found.setdefault(m.group(1), html[m.start():m.start() + t.end()])
                break
    return found


def _links(html: str) -> set[str]:
    return set(re.findall(r"href=['\"]#([^'\"]+)['\"]", html))


def _ids(html: str) -> set[str]:
    return set(re.findall(r'\bid="([^"]+)"', html))


def test_the_default_is_the_comprehensive_report_byte_for_byte(reports):
    assert reports["default"] == reports["comprehensive"]
    assert "report-mode" not in reports["comprehensive"]


def test_each_mode_holds_fewer_sections_than_the_next(reports):
    n = {m: len(_sections(reports[m])) for m in report_modes.MODES}
    assert n["summary"] < n["professional"] < n["comprehensive"], n
    for need in ("key-findings", "coverage", "recommendations"):
        assert need in _sections(reports["summary"]), need
    assert "intelligence-markers" not in _sections(reports["professional"])


def test_every_section_a_mode_keeps_is_byte_identical_to_the_comprehensive_one(reports):
    """Documented differences, and no other. The summary: its compact pharmacogenomics block is not in the comprehensive report at all, and the key
    findings' link to the pharmacogenomics points at that block (the only text that differs in them). The professional report: its pharmacogenomics section
    is the compact one (the same text, a table for its lead, folds collapsed in print: `test_pgx_compact_e7.py`); the key findings are the comprehensive
    report's."""
    full = _sections(reports["comprehensive"])
    for mode, allowed in (("summary", {"key-findings", "pgx-actionable"}), ("professional", {"pharmacogenomics"})):
        got = _sections(reports[mode])
        assert got, mode
        differ = {k for k, v in got.items() if full.get(k) != v}
        assert differ <= allowed, f"{mode}: {sorted(differ)}"
    kf = _sections(reports["summary"])["key-findings"].replace('href="#pgx-actionable"', 'href="#pharmacogenomics"')
    assert kf == full["key-findings"]


def test_the_contents_list_only_what_the_mode_holds_and_every_link_lands(reports):
    for mode in report_modes.MODES:
        html = reports[mode]
        contents = html[html.index('<nav class="toc rc-nav"'):html.index("</nav>")]
        ids = _ids(html)
        assert not [t for t in _links(contents) if t not in ids], (mode, sorted(_links(contents) - ids))
    summary = reports["summary"]
    toc = summary[summary.index('<nav class="toc rc-nav"'):summary.index("</nav>")]
    assert "#coverage" in toc and "#supplements" not in toc and "#intelligence-markers" not in toc and "#value-of-information" not in toc


def test_no_mode_has_an_in_page_link_that_does_not_land(reports):
    """Built as the pipeline builds it (supplement stack written in, economics slot not yet filled), the report of every mode, the comprehensive
    one included, has no `href="#..."` without a matching id. The links the renderers write as literals are audited at the end of this file."""
    for mode in report_modes.MODES:
        dangling = _links(reports[mode]) - _ids(reports[mode])
        assert not dangling, (mode, sorted(dangling))


def test_the_four_decision_tiles_stay_four_and_stay_in_every_mode(reports):
    for mode in report_modes.MODES:
        html = reports[mode]
        assert html.count('class="stats dt-tiles"') == 1 and len(re.findall(r'class="stat dt-tile"', html)) == 4, mode
        assert html.index('class="stats dt-tiles"') < html.index('id="key-findings"')


def test_a_dropped_part_leaves_a_gap_in_the_numbers_and_the_last_part_stays(reports):
    numbers = {m: [int(n) for n in re.findall(r'<span class="part-n">Part (\d)</span>', reports[m])] for m in report_modes.MODES}
    assert numbers["comprehensive"][0] == 1 and numbers["comprehensive"][-1] == 6
    assert numbers["summary"] == [1, 3, 6]                                  # the economics part (2) is dropped: a gap, not a renumbering
    assert set(numbers["professional"]) <= set(numbers["comprehensive"]) and numbers["professional"][-1] == 6
    assert 'id="part-quality"' in reports["summary"] and 'id="methodology"' not in reports["summary"]
    assert reports["professional"].index('id="part-quality"') < reports["professional"].index('id="methodology"')


def test_the_economics_slot_is_filled_once_when_the_mode_holds_the_economics_and_is_absent_when_it_does_not(reports):
    assert reports["comprehensive"].count(SLOT) == 1 and reports["professional"].count(SLOT) == 1
    assert SLOT not in reports["summary"] and 'id="part-economics"' not in reports["summary"]


def test_the_supplement_link_follows_the_mode_even_when_the_run_says_a_supplement_section_is_coming(reports):
    assert "href='#supplements'" in reports["comprehensive"]
    assert "href='#supplements'" not in reports["summary"] and "href='#supplements'" not in reports["professional"]


def test_the_cover_says_which_mode_this_is_in_one_visible_line(reports):
    for mode in ("summary", "professional"):
        html = reports[mode]
        line = re.search(r'<div class="hdr-mode" id="report-mode"><strong>(.*?)</strong></div>', html).group(1)
        assert line == report_modes.NOTES[mode] and "the comprehensive report holds every section" in line
        assert html.index('id="report-mode"') < html.index('id="key-findings"') and html.count('id="report-mode"') == 1
        assert report_modes.note_of_page(html) == line
    assert report_modes.note_of_page(reports["comprehensive"]) == ""


def test_the_pdf_cover_carries_the_same_line():
    from core.pdf_export import _build_cover_page
    cover = _build_cover_page("t.txt", "abc", "v2", "today", "Fair", mode_note=report_modes.NOTES["summary"])
    assert report_modes.NOTES["summary"] in cover and "pdf-cover-mode" in cover
    assert "pdf-cover-mode" not in _build_cover_page("t.txt", "abc", "v2", "today", "Fair").replace(".pdf-cover-mode", "")


# ── the command line, the stages and the run index ───────────────────────────────────────────────────────────────────────
def test_the_flag_parses_and_defaults_to_the_comprehensive_report():
    import cli
    parser = cli.build_parser()
    assert parser.parse_args(["data/test_genome.txt"]).report_mode == "comprehensive"
    for mode in report_modes.MODES:
        assert parser.parse_args(["data/test_genome.txt", "--report-mode", mode]).report_mode == mode
    with pytest.raises(SystemExit):
        parser.parse_args(["data/test_genome.txt", "--report-mode", "brief"])


def test_the_stages_pass_the_mode_and_guard_the_four_injections():
    from pipeline.stages import consistency, render
    r = inspect.getsource(render)
    assert 'report_mode=report_mode' in r
    assert 'if supplement_result and _mode_holds(report_mode, "supplements"):' in r                  # 1  the supplement stack
    assert 'if interp_result is not None and _mode_holds(report_mode, "batched_interpretation"):' in r  # 4  the batched fragment
    c = inspect.getsource(consistency)
    assert '"economics_block"' in c and "_econ_in_report" in c                                         # 2  the canonical slot
    from core import report_modes as m
    assert not m.NOTES.get("comprehensive")
    assert 'if mode_holds(mode, "methodology")' in inspect.getsource(assemble)                          # 3  methodology and the audit appendix


def test_the_model_audit_appendix_is_written_only_by_the_comprehensive_report():
    ctx = assemble.ReportContext({"report_mode": "professional", "model_audit_html": "<AUDIT/>", "supplements_in_report": False})
    assert assemble._mode_view(ctx).model_audit_html == ""
    ctx = assemble.ReportContext({"report_mode": "comprehensive", "model_audit_html": "<AUDIT/>"})
    assert assemble._mode_view(ctx) is ctx


def test_the_run_index_says_the_main_report_is_not_the_comprehensive_one():
    from report import run_index as ri
    note = report_modes.NOTES["summary"]
    assert note in ri.entry_for("report.html", "report.html", "summary").what
    assert note in ri.entry_for("report.pdf", "report.html", "summary").what
    assert ri.entry_for("report.html", "report.html") == ri.MAIN_REPORT == ri.entry_for("report.html", "report.html", "comprehensive")
    manifest = ri.build_manifest([("report.html", "HTML_REPORT")], main_report="report.html", elsewhere=0, report_version="v", build="b",
                                 report_mode="professional")
    assert report_modes.NOTES["professional"] in next(o["description"] for o in manifest["outputs"] if o["name"] == "report.html")


def test_each_mode_writes_its_own_form_of_the_pharmacogenomics_and_only_that(reports):
    summary, professional, full = reports["summary"], reports["professional"], reports["comprehensive"]
    assert 'id="pgx-actionable"' in summary and 'id="pharmacogenomics"' not in summary
    assert 'pgx-ataglance' in summary and "pgx_pharmacist_list.html" in summary and "(the actionable findings under Key findings, above)" in summary
    assert professional.count('id="pharmacogenomics"') == 1 and 'class="pgx-section pgx-compact" id="pharmacogenomics"' in professional
    assert 'id="pgx-actionable"' not in professional and '<table class="pgx-tbl pgx-ct"' in professional
    assert full.count('id="pharmacogenomics"') == 1 and 'class="pgx-section pgx-compact"' not in full and '<table class="pgx-tbl pgx-ct"' not in full
    assert 'id="pgx-actionable"' not in full


def test_the_key_findings_and_the_tile_link_to_the_pharmacogenomics_the_mode_holds(reports):
    def tile_href(html: str) -> str:
        return re.search(r'href="([^"]+)"><div class="stat-n">\d+</div><div class="dt-l">Drug-gene findings', html).group(1)
    assert tile_href(reports["summary"]) == "#pgx-actionable"
    assert tile_href(reports["professional"]) == tile_href(reports["comprehensive"]) == "#pharmacogenomics"
    assert re.search(r'href="#pgx-actionable">Pharmacogenomics, with its caveats', reports["summary"])
    for mode in ("professional", "comprehensive"):
        assert re.search(r'href="#pharmacogenomics">Pharmacogenomics, with its caveats', reports[mode]), mode


# ── the links written into the renderers themselves ──────────────────────────────────────────────────────────────────────
#: Every in-page link a renderer writes as a literal: (file, target id) -> (the section keys the file renders, the key of the section the id belongs
#: to). A mode that holds any of the file's sections must hold the target's, or the link would point at a section the mode leaves out. The scan
#: below fails on a literal link that is not listed, so a new one has to be added here (and so checked against the modes) by whoever writes it.
LITERAL_LINKS = {
    ("report/pages/pgx.py", "pharmacogenomics"): ({"pharmgkb", "top_drugs", "pgx", "pgx_compact", "pgx_sim", "medications", "interactions"},
                                                  {"pgx", "pgx_compact"}),
    ("report/pages/intelligence_markers.py", "clinical-variants"): ({"intelligence_markers"}, {"clinical_variants"}),
    ("report/pages/intelligence_markers.py", "hla-immune"): ({"intelligence_markers"}, {"hla"}),
    ("report/pages/economics/research_models.py", "economic-categories"): ({"other_values"}, {"economics_block"}),
    ("report/pages/coverage.py", "quality-control"): ({"coverage"}, {"qc"}),
}
#: links to an anchor inside the section that writes them (a condition's own row), not to another section
OWN_ANCHORS = {("report/urologic_detection_html.py", "cond-"), ("report/gene_detection_html.py", "cond-")}


def test_every_literal_in_page_link_of_the_renderers_is_listed_and_no_mode_holds_a_section_without_its_target():
    found = set()
    for path in (ROOT / "report").rglob("*.py"):
        rel = str(path.relative_to(ROOT))
        if rel in {"report/assemble.py", "report/run_index.py", "report/start_here.py", "report/findings_first.py",
                   "report/economic_editions.py", "report/econ_report.py", "report/personalized_plan.py", "report/clinician_packet.py"}:
            continue                                   # other pages (the clinician packet is a standalone page with its own contents links), or the assembly itself (checked by the mode tests above)
        for m in re.finditer(r"""href=["']#([A-Za-z0-9_-]+)""", path.read_text(encoding="utf-8")):
            found.add((rel, m.group(1)))
    unlisted = {f for f in found if f not in LITERAL_LINKS and f not in OWN_ANCHORS}
    assert not unlisted, f"a renderer writes a link this test does not know: {sorted(unlisted)}"
    for (rel, target), (renders, goes_to) in LITERAL_LINKS.items():
        assert (rel, target) in found, f"{rel} no longer links to #{target}: remove it from the table"
        assert goes_to <= set(assemble._SECTION_LINKS) and all(assemble._SECTION_LINKS[k][0] == f"#{target}" or k == "economics_block"
                                                               for k in goes_to)
        for mode, keys in assemble.REPORT_MODES.items():
            if keys & renders:
                assert keys & goes_to, f"{mode} holds {sorted(keys & renders)} but none of {sorted(goes_to)}, which {rel} links to (#{target})"


def test_the_mode_line_has_a_style_in_the_report_stylesheet_and_the_card_palette_reads_it():
    from report.components.report_css import REPORT_CSS
    rule = re.search(r"\.hdr-mode\{([^}]*)\}", REPORT_CSS).group(1)
    assert "var(--acc)" in rule and "var(--bg2)" in rule            # theme tokens, so both themes keep it at AA (test_contrast_e6)


def test_the_help_shows_how_to_ask_for_a_short_report():
    import cli
    text = cli.build_parser().format_help()
    assert "--report-mode {summary,professional,comprehensive}" in text and "dna-analyze genome.txt --report-mode summary" in text
