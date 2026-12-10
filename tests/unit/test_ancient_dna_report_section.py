# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The main report's Ancient DNA section (project, 2026-10-30): the ancient-DNA page's family-line comparison, rendered
after Deep Ancestry with the page's labels.

The section shows the father's and mother's lines against the Viking-age and Celtic-speaking Iron Age sets, with the
page's disclaimer and its reasons why this is not a Viking or Celtic test. The trait genes, history notes and method
stay on `ancient_dna.html`, so no marker with a medical meaning is read here. Its styles reach only its own elements:
the page's `body`, heading and link rules stay on the page.
"""
from __future__ import annotations

import inspect
import re

import pytest

from ancestry import ancient_dna as ad
from report import assemble
from report.pages import ancient_dna as page

CASES = {
    "male": ({"status": "resolved", "terminal_haplogroup": "I1a1b1", "confidence": "high"},
             {"status": "called", "haplogroup": "H", "confidence": "high"}),
    "female": ({"status": "no_y_data", "terminal_haplogroup": "Unknown"},
               {"status": "called", "haplogroup": "U", "confidence": "moderate"}),
    "nothing": (None, None),
}


def _text(html: str) -> str:
    html = re.sub(r"<style.*?</style>|<svg.*?</svg>", " ", html, flags=re.S)
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html))


@pytest.fixture(params=sorted(CASES))
def section(request):
    y, mt = CASES[request.param]
    return page.render_ancient_dna_section(ad.analyze_ancient_dna(None, y, mt))


def test_the_section_says_it_is_for_fun_and_not_a_test(section):
    text = _text(section)
    for phrase in ("For fun and education only", "not medical advice", "not proof of ancestry",
                   "Why this is not a Viking or Celtic test",
                   "a different method from the ancient-population affinity in Deep Ancestry"):
        assert phrase in text, phrase


@pytest.mark.parametrize("claim", [r"you are (a )?viking", r"\d+\s*% viking", r"descended from vikings",
                                   r"you are (a )?celt", r"\d+\s*% celtic", r"descended from (the )?celts"])
def test_the_section_claims_no_descent(section, claim):
    assert not re.search(claim, _text(section), re.I), claim


@pytest.mark.parametrize("word", ["MC1R", "HFE", "C282Y", "red hair", r"\$\s*\d", r"\bQALY"])
def test_the_section_reads_no_medical_marker_and_carries_no_economics(section, word):
    assert not re.search(word, _text(section), re.I), word


def test_its_headings_sit_under_the_report_section_and_the_page_keeps_its_own():
    res = ad.analyze_ancient_dna(None, *CASES["male"])
    sec, full = page.render_ancient_dna_section(res), page.render_ancient_dna_html(res)
    assert len(re.findall(r"<h2[ >]", sec)) == 1
    assert "<h3>Father&rsquo;s line: Y-DNA</h3>" in sec and "<h3>Mother&rsquo;s line: mtDNA</h3>" in sec
    assert "<h4>Viking-age men</h4>" in sec
    assert "<h2>Father&rsquo;s line: Y-DNA</h2>" in full and "<h3>Viking-age men</h3>" in full


def test_an_unmade_comparison_adds_no_section():
    assert page.render_ancient_dna_section(None) == ""
    assert page.render_ancient_dna_section({"available": False}) == ""


def test_its_styles_reach_only_its_own_elements():
    css = re.sub(r"</?style[^>]*>", "", page._SECTION_CSS)
    selectors = [s.strip() for s in re.findall(r"(?:^|})\s*([^{}@]+)\{", css)]
    assert selectors and not [s for s in selectors if re.match(r"(:root|html|body|h[1-6]|a)\b", s)]
    assert page._CSS_CLASSES in page._CSS and page._CSS_COLORS in page._CSS      # the page uses the same rules


def test_the_report_places_it_after_deep_ancestry_and_lists_it():
    def call(fn, **given):
        return fn(**{**{name: "" for name in inspect.signature(fn).parameters}, **given})
    body = call(assemble._report_sections, deep_ancestry_html="<DA/>", ancient_dna_html="<AD/>",
                blood_type_html="<BT/>")
    assert body.index("<DA/>") < body.index("<AD/>") < body.index("<BT/>")
    assert "href='#ancient-dna'" in call(assemble._table_of_contents, ancient_dna_html="<AD/>")
    assert "href='#ancient-dna'" not in call(assemble._table_of_contents)


def test_the_economics_page_built_from_the_report_carries_none_of_it():
    from pipeline.common import _build_consolidated_econ_page
    res = ad.analyze_ancient_dna(None, *CASES["male"])
    report_html = ("<html><head><style>.report-rule{}</style></head><body>" + page.render_ancient_dna_section(res)
                   + '<section id="health-economics"><p>economics</p></section></body></html>')
    out = _build_consolidated_econ_page(report_html, "<html><body><p>sheet</p></body></html>", "synthetic")
    assert ".report-rule{}" in out and "<p>economics</p>" in out
    assert "vk-embed" not in out and "Viking" not in out
