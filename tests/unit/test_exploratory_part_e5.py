# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""External review, 2026-11-24 (Lane E, P2): the cognitive-genetics section is research, so it sits apart from the personal medical summary.

The section was headed "Biological intelligence markers" and sat among the traits of part 4 ("Ancestry and traits"), so a reader met a
research-stage gene list beside blood type and trait predictions. It is now headed "Neurodevelopment and Cognitive Genetics (exploratory
research)" and has a part of its own, "Exploratory research", between the ancestry part and the data-quality part (the methodology section is
written after the last part and must follow the part that lists it, so the data-quality part stays last). Every disclaimer the section had is
still there. Synthetic inputs only: the committed chip's report and a made-up ClinVar result."""
from __future__ import annotations

import contextlib
import inspect
import io
import json
import re
from pathlib import Path

import pytest

from report import assemble
from report.pages.intelligence_markers import build_intelligence_markers_html
from risk.intelligence_markers import analyze_intelligence_markers

ROOT = Path(__file__).resolve().parents[2]
TITLE = "Neurodevelopment and Cognitive Genetics (exploratory research)"
_CV = {"available": True, "clinvar_date": "2026-11-02", "negative_disclaimer": "No result here means ...", "findings": []}


def _call(fn, **given):
    return fn(**{**{name: "" for name in inspect.signature(fn).parameters}, **given})


@pytest.fixture(scope="module")
def section() -> str:
    return build_intelligence_markers_html(analyze_intelligence_markers(_CV, []))


def test_the_heading_is_the_reviews_wording_in_the_data_the_builder_and_the_page(section):
    data = json.loads((ROOT / "data" / "intelligence_markers.json").read_text(encoding="utf-8"))
    from tools.builders import build_intelligence_markers as builder
    assert data["title"] == builder.TITLE == TITLE
    assert f"<h2>{TITLE}</h2>" in section and "Biological intelligence markers" not in section


def test_every_disclaimer_of_the_section_is_kept(section):
    text = re.sub(r"<[^>]+>", " ", section)
    for needle in ("does not measure or predict intelligence", "The genes are not added up into any score", "Not priced"):
        assert needle in text, needle


def test_the_section_is_in_the_exploratory_part_not_in_the_traits_of_the_ancestry_part(section):
    out = _call(assemble._report_sections, ancestry_html="<A/>", blood_type_html="<BT/>", intelligence_markers_html=section,
                qc_html="<QC/>")
    parts = [m.group(1) for m in re.finditer(r'<div class="part" id="([^"]+)"', out)]
    assert parts == ["part-economics", "part-ancestry", "part-exploratory", "part-quality"]
    ancestry, exploratory = out.index('id="part-ancestry"'), out.index('id="part-exploratory"')
    assert ancestry < out.index("<BT/>") < exploratory < out.index('id="intelligence-markers"') < out.index('id="part-quality"')


def test_the_contents_list_the_section_under_the_exploratory_part_with_the_new_name():
    page = _call(assemble._table_of_contents, intelligence_markers_html="<x/>", ancestry_html="<A/>", qc_html="<QC/>")
    exploratory = page[page.index("5 · Exploratory research"):page.index("6 · Data quality and methods")]
    assert "href='#intelligence-markers'" in exploratory and "Neurodevelopment and cognitive genetics" in exploratory
    assert "Intelligence markers" not in page
    ancestry = page[page.index("4 · Ancestry and traits"):page.index("5 · Exploratory research")]
    assert "intelligence-markers" not in ancestry


def test_a_report_without_the_section_has_no_exploratory_part_and_keeps_the_number_of_the_others():
    out = _call(assemble._report_sections, apoe_html="<APOE/>")
    assert "part-exploratory" not in out
    assert "Part 6" in out and "Data quality and methods" in out         # a gap in the numbers, not a renumbering


def test_the_part_kept_with_no_section_is_the_one_the_methodology_follows():
    anchors = [a for a, *_ in assemble._PARTS]
    assert assemble._ALWAYS_KEPT_PART == "part-quality" and anchors.index("part-quality") == len(anchors) - 1
    keys = [k for _a, _t, _n, groups in assemble._PARTS for _l, ks in groups for k in ks]
    assert keys.index("methodology") > keys.index("intelligence_markers")


def test_in_the_whole_report_the_methodology_still_comes_after_the_part_that_lists_it():
    from risk.intelligence_markers import analyze_intelligence_markers as analyze
    with contextlib.redirect_stdout(io.StringIO()):
        report = assemble.build_html_report(
            tier1_results=[], apoe_genotype=None, ai_results={}, exec_summary=None, dna_filepath="/synthetic/t.vcf.gz",
            no_ai=True, model="none", intelligence_markers_result=analyze(_CV, []))
    assert report.index('id="part-exploratory"') < report.index('id="intelligence-markers"') < report.index('id="part-quality"') \
        < report.index('id="file-counts"') < report.index('id="methodology"')
    assert "Part 5</span><span class=\"part-title\">Exploratory research" in report
    assert "Part 6</span><span class=\"part-title\">Data quality and methods" in report
