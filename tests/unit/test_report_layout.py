# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The main report's layout (C9, 2026-11-23, from the project's ideas of 2026-10-31): five parts, the economics second, a
contents column, a one-line header. Judged by eye at 1512x982 in the browser; what is pinned here is what must not break.

- every section the report builds is placed, once, in one of the five parts, and a part with nothing in it is left out;
- the parts come in order: summary, economics, health and medicines, ancestry and traits, data quality and methods, with
  the methodology and the model-audit appendix after the last;
- the economics stay one block in their D-042 order, around the canonical slot, which appears exactly once;
- the contents list only the sections the report has, each link lands on an element, and the quality-control link keeps
  its exact old form (the supplement injection looks for it); told the supplement section is coming, the contents list it
  under health and the injection adds no second link;
- the build stamp is in the page body above the summary and off the sticky header (the PDF finds the body's first page
  by it); the layout's styles are in a block the consolidated economics page leaves out;
- the summary opens with four decision tiles that count what the sections list, with no dollar figure, and the four counts
  that headed the report move, unchanged, to the data quality part;
- the pharmacogenomics section leads with a drug-by-gene grid whose cell states come from the engine's own fields (an
  actionable finding, an indeterminate call), never from a recommendation's wording, and folds the two long lists under
  it; on the committed synthetic chip its changes are exactly the actionable findings.
Built from synthetic inputs only.
"""
from __future__ import annotations

import contextlib
import inspect
import io
import re
from pathlib import Path

import pytest

from report import assemble

PARTS = ["part-summary", "part-economics", "part-health", "part-ancestry", "part-exploratory", "part-quality"]


def _call(fn, **given):
    return fn(**{**{name: "" for name in inspect.signature(fn).parameters}, **given})


def test_every_section_is_placed_once_in_one_part():
    params = [n for n in inspect.signature(assemble._report_sections).parameters]
    out = _call(assemble._report_sections, **{n: f"<x-{n}/>" for n in params})
    for name in params:
        assert out.count(f"<x-{name}/>") == 1, name
    order = [m.group(1) for m in re.finditer(r'<div class="part" id="([^"]+)"', out)]
    assert order == PARTS
    keys = [k for _, _, _, groups in assemble._PARTS for _, ks in groups for k in ks]
    assert len(keys) == len(set(keys)) and set(keys) == set(assemble._SECTION_LINKS) | {"categories"}


def test_the_economics_come_second_as_one_block_around_the_slot_once():
    out = _call(assemble._report_sections, key_findings_html="<KF/>", other_values_before_html="<OVB/>",
                qualified_economics_html="<QE/>", other_values_after_html="<OVA/>", economics_html="<HE/>",
                voi_html="<VOI/>", pgx_html="<PGX/>")
    slot = "<!--GENOMELENS:CANONICAL-ECON-SLOT-->"
    assert out.count(slot) == 1
    assert out.index("<KF/>") < out.index('id="part-economics"') < out.index("<OVB/>") < out.index("<QE/>") \
        < out.index(slot) < out.index("<OVA/>") < out.index("<HE/>") < out.index("<VOI/>") < out.index('id="part-health"') \
        < out.index("<PGX/>")


def test_a_part_with_no_section_is_left_out_but_the_economics_slot_and_the_last_heading_stay():
    out = _call(assemble._report_sections, apoe_html="<APOE/>")
    assert re.findall(r'<div class="part" id="([^"]+)"', out) == ["part-economics", "part-health", "part-quality"]


@pytest.fixture(scope="module")
def report():
    with contextlib.redirect_stdout(io.StringIO()):
        return assemble.build_html_report(tier1_results=[], apoe_genotype=None, ai_results={}, exec_summary=None,
                                          dna_filepath="/synthetic/t.vcf.gz", no_ai=True, model="none")


def _contents(html):
    return html[html.index('<nav class="toc rc-nav"'):html.index("</nav>")]


def test_the_contents_link_only_to_what_the_report_has(report):
    targets = re.findall(r"href=['\"]#([^'\"]+)['\"]", _contents(report))
    ids = set(re.findall(r'\bid="([^"]+)"', report))
    canonical = {"canonical-economics"}                         # filled in by stage 23; not linked from here
    assert targets and not [t for t in targets if t not in ids and t not in canonical]
    assert "href='#pharmacogenomics'" not in _contents(report)  # no PGx result here, so no link
    assert "<a href='#quality-control' class='nl nl-pro'>Data quality and callability</a>" in _contents(report) or \
        "quality-control" not in ids


def test_told_the_supplement_section_is_coming_the_contents_list_it_under_health_once():
    from wellness import supplements
    page = (_call(assemble._table_of_contents, qc_html="<QC/>", ancestry_html="<A/>", supplements=True)
            + '<section class="apoe-section" id="apoe"><h2>APOE</h2></section>')
    health = page[page.index("3 · Health and medicines"):page.index("4 · Ancestry and traits")]
    assert "href='#supplements'" in health
    injected = supplements.inject_report_section(page, {"stack": []})
    assert injected.count("href='#supplements'") == 1 and 'id="supplements"' in injected
    untold = _call(assemble._table_of_contents, qc_html="<QC/>")          # a page built without knowing
    assert supplements.inject_report_section(untold, {"stack": []}).count("href='#supplements'") == 1


def test_the_build_stamp_is_in_the_body_above_the_summary_and_off_the_sticky_header(report):
    header = report[report.index('<header class="hdr">'):report.index("</header>")]
    assert "GENOMELENS-BUILD" not in header
    body = report[report.index("</header>"):]
    assert "GENOMELENS-BUILD" in body and body.index("GENOMELENS-BUILD") < body.index('id="key-findings"')


def test_the_layout_styles_are_kept_off_pages_built_from_the_report(report):
    from report.components.report_css import REPORT_CSS
    from report.components.report_layout_css import LAYOUT_CSS
    blocks = re.findall(r"<style([^>]*)>(.*?)</style>", report, re.S)
    layout = [attrs for attrs, css in blocks if ".rc-nav" in css]
    assert layout == [' data-section-only="report-layout"']
    assert ".rc-nav" not in REPORT_CSS and ".part-head" not in REPORT_CSS and LAYOUT_CSS.strip() in report


def test_the_summary_opens_with_four_decision_tiles_that_add_no_figure_and_the_counts_move_to_data_quality():
    ctx = assemble.ReportContext({})
    ctx.save({"high_risk_list": [{}, {}], "pgx_html": "<p/>", "counseling_html": "", "qc_html": "<p/>",
              "pgx_result": {"actionable_findings": [{"gene": "CYP2C19", "drug": "Clopidogrel"},
                                                     {"gene": "CYP2C19", "drug": "Clopidogrel"},
                                                     {"gene": "SLCO1B1", "drug": "Simvastatin"}]},
              "counseling_result": {"triggers": [{}]}, "qc_result": {"grade": "Fair"}},
             ("high_risk_list", "pgx_html", "counseling_html", "qc_html", "pgx_result", "counseling_result", "qc_result"))
    tiles = assemble._decision_tiles(ctx)
    got = re.findall(r'href="([^"]+)"><div class="stat-n">([^<]+)</div><div class="dt-l">([^<]+)', tiles)
    # F2 (a): the fourth tile shows the file's grade with the analytical coverage, and links to the coverage block that answers both
    assert [(h, n) for h, n, _ in got] == [("#key-findings", "2"), ("#pharmacogenomics", "2"),
                                          ("#key-findings", "1"), ("#coverage", "Fair")]
    assert "$" not in tiles                                                       # counts only: no dollar figure
    counts = assemble._file_counts(high_count=3, risk_variants=4, sorted_cats=[1, 2], total_matched=26,
                                   unresolved_dosage=0)
    assert 'id="file-counts"' in counts and all(f">{n}<" in counts for n in (26, 4, 3, 2))


def test_the_full_report_puts_the_tiles_before_the_key_findings_and_the_counts_in_the_data_quality_part(report):
    assert report.index('class="stats dt-tiles"') < report.index('id="key-findings"')
    assert report.index('id="part-quality"') < report.index('id="file-counts"') < report.index('id="methodology"')
    assert report.count('class="stats"') == 1                               # the four counts, once, in the data quality part


# ── the pharmacogenomics lead: the drug-by-gene grid (C9 step 3) ─────────────

def test_each_grid_cell_takes_its_state_from_the_engine_never_from_the_wording():
    from report.pages import pgx as page
    result = {"per_gene": {
        "CYP2C19": {"phenotype_code": "IM", "drug_recs": [{"drug": "Clopidogrel", "IM": "AVOID standard dose."},
                                                          {"drug": "Voriconazole", "NM": "Standard dosing."}]},
        "CYP2D6": {"phenotype_code": "IND", "drug_recs": [{"drug": "Codeine", "PM": "Avoid codeine."}]},
        "SLCO1B1": {"phenotype_code": "NF", "drug_recs": [{"drug": "Simvastatin", "IM": "Limit the dose.",
                                                           "NF": "Avoid nothing; standard dosing."}]}},
        "actionable_findings": [{"gene": "CYP2C19", "drug": "Clopidogrel"}]}
    rows = page.drug_gene_cells(result)
    assert [(d, {g: c[0] for g, c in cells.items()}) for d, cells in rows] == [
        ("Clopidogrel", {"CYP2C19": "change"}), ("Simvastatin", {"SLCO1B1": "none"}),
        ("Voriconazole", {"CYP2C19": "none"}), ("Codeine", {"CYP2D6": "unread"})]
    html = page.build_drug_gene_grid_html(result)
    assert html.count('class="ag-change"') == 1 and "1 of 4 drugs with a change" in html


def test_on_the_committed_synthetic_chip_the_changes_are_exactly_the_actionable_findings():
    from analyze import parse_dna_file
    from pgx.core import analyze_pgx
    from report.pages import pgx as page
    with contextlib.redirect_stdout(io.StringIO()):
        result = analyze_pgx(parse_dna_file(str(Path(__file__).resolve().parents[2] / "data" / "test_genome.txt")))
    changes = {(g, d) for d, cells in page.drug_gene_cells(result) for g, c in cells.items() if c[0] == "change"}
    assert changes and changes == {(a["gene"], a["drug"]) for a in result["actionable_findings"]}
    html = page.build_pgx_html(result)
    assert html.index('class="pgx-ataglance"') < html.index('class="pgx-actionable"') < html.index('class="pgx-fold"')
    folds = re.findall(r'<details class="pgx-fold">(.*?)</details>', html, re.S)
    assert len(folds) == 2 and 'class="pgx-grid"' in folds[0] and 'class="pgx-drug-database"' in folds[1]


def test_a_nearly_empty_chromosome_painting_is_folded_under_a_line_that_says_so():
    from report.pages import ancestry as page
    svg = "<svg><rect/></svg>"
    folded = page._painting_html(svg, {"n_windows_called": 2, "n_windows_total": 588})
    assert folded.startswith('<details class="la-fold">') and "2 of 588 windows" in folded and svg in folded
    assert page._painting_html(svg, {"n_windows_called": 60, "n_windows_total": 588}) == f'<div class="la-paint">{svg}</div>'
    assert page._painting_html("", {"n_windows_called": 0, "n_windows_total": 588}) == ""


def test_the_sections_drawn_in_fixed_light_colors_are_light_cards_in_dark_mode_only():
    from report.components import report_layout_css as css
    block = css.LAYOUT_CSS[css.LAYOUT_CSS.index("@media not all and (prefers-color-scheme:light){"):]
    rule = block[:block.index("}\n}") + 3]
    selectors = rule[rule.index("{") + 1:rule.index("{", rule.index("{") + 1)]
    assert {s.strip().lstrip("#") for s in selectors.split(",")} == set(css.LIGHT_CARD_SECTIONS)
    assert "--txt:#1f2328" in rule and "background:var(--bg)" in rule      # the light palette inside, drawn on it


def test_the_ancestral_story_counts_its_chapters_one_after_another_when_the_story_skips_some():
    from report.pages import ancestry as page
    story = {"available": True, "template": {"chapters": [
        {"title": "Chapter 1 — Deep Prehistory (before ~10,000 years ago)", "body": "a"},
        {"title": "Chapter 3 — Your Maternal Line (U)", "body": "b"},
        {"title": "Chapter 5 — Who You Are", "body": "c"},
        {"title": "An untitled note", "body": "d"}]}}
    html = page.build_ancestral_story_html(story)
    assert re.findall(r"<h3[^>]*>([^<]+)</h3>", html) == [
        "Chapter 1 — Deep Prehistory (before ~10,000 years ago)", "Chapter 2 — Your Maternal Line (U)",
        "Chapter 3 — Who You Are", "An untitled note"]
    assert story["template"]["chapters"][1]["title"].startswith("Chapter 3")          # the story itself is not changed


def test_the_folds_print_open_so_the_pdf_keeps_what_it_printed_before_they_were_folded():
    """A closed <details> prints only its summary. The PGx gene cards, the drug-database list and the nearly empty painting
    were always visible, and the PDF is the report's standalone record, so the folds are a screen device only: the print
    rules show their content (checked in a real PDF render on 2026-11-23: the 11 gene cards, the list and the painting
    print, as on main)."""
    from report.components.report_layout_css import LAYOUT_CSS
    print_block = LAYOUT_CSS[LAYOUT_CSS.index("@media print{"):]
    assert ".pgx-fold::details-content" in print_block and ".la-fold::details-content" in print_block
    assert "content-visibility:visible" in print_block and "listed in the HTML report" not in print_block
