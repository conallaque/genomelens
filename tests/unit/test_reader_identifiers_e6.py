# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""External review, 2026-11-24 (Lane E, P2): no engine constant, benefit identity or repeated badge in the words a reader sees.

The canonical economics section of the report printed "EXPECTED_COST_OFFSET: not valued", the badge "REFUSED · REFUSED", a row titled
"benefit:reproductive:partner_screening", the arm "individual_health", and the pages carried "SEX_UNRESOLVED", "LICENSE_DISABLED" and
"DO_NOT_BUNDLE". The engine keeps these as keys other code reads, so the page says them in words at the write boundary
(`report/reader_text.py`), in visible text only: the data attributes the parity tools read stay as they were. The badge no longer repeats
a qualification that is its state. Synthetic inputs only (the economics reference scenario). Each test fails on the code before (E5)."""
from __future__ import annotations

import html as htmllib
import re

import pytest

from report import reader_text as rt

UPPER_SNAKE = re.compile(r"\b[A-Z][A-Z0-9]*(?:_[A-Z0-9]+)+\b")
#: published notation, not engine vocabulary: F_ROH (the inbreeding coefficient from runs of homozygosity), the EFO ontology numbers
NOTATION = re.compile(r"F_ROH|EFO_\d+")


def _visible(html: str) -> str:
    parts = rt._NOT_TEXT.split(html)
    return " ".join(htmllib.unescape(parts[i]) for i in range(0, len(parts), 2))


def _engine_constants(html: str) -> list[str]:
    return [t for t in UPPER_SNAKE.findall(_visible(html)) if not NOTATION.fullmatch(t)]


@pytest.fixture(scope="module")
def reference_economics() -> str:
    from report.renderers import build_qualified_economics_html
    from tools.econ_reference_scenario import build
    return build_qualified_economics_html(build()["qualified"])


def test_the_reference_scenarios_economics_section_shows_engine_constants_before_the_boundary(reference_economics):
    """Non-vacuity: the renderer's own output does print the constants the review named."""
    found = set(_engine_constants(reference_economics))
    assert {"EXPECTED_COST_OFFSET", "NPV_BENEFIT_MINUS_SPEND", "INFORMATION_ONLY", "DIFFERENT_BENEFICIARY"} <= found, found


def test_after_the_boundary_no_engine_constant_and_no_benefit_identity_is_visible(reference_economics):
    text = _visible(rt.reader_text(reference_economics))
    assert _engine_constants(rt.reader_text(reference_economics)) == []
    assert not re.search(r"\bbenefit:[a-z]+:", text), re.findall(r"\bbenefit:[a-z]+:[\w:.*\-]+", text)[:5]
    assert "REFUSED · REFUSED" not in text


def test_the_data_attributes_the_parity_tools_read_are_not_touched(reference_economics):
    before = re.findall(r'data-econ-[a-z]+="[^"]*"', reference_economics)
    after = re.findall(r'data-econ-[a-z]+="[^"]*"', rt.reader_text(reference_economics))
    assert before and before == after
    assert 'data-econ-arm="individual_health"' in rt.reader_text(reference_economics)


@pytest.mark.parametrize("constant, words", sorted(rt.IDENTIFIER_WORDS.items()))
def test_each_listed_constant_becomes_its_words_in_visible_text_only(constant, words):
    page = f'<td data-x="{constant}">{constant}</td><p>Then {constant} here.</p>'
    out = rt.identifiers_in_words(page)
    assert f'data-x="{constant}"' in out and f">{words[:1].upper() + words[1:] if words[:1].islower() else words}</td>" in out
    assert f"Then {words} here." in out and "_" not in _visible(out).replace("F_ROH", "")


def test_a_lower_case_phrase_opens_a_sentence_with_a_capital_and_notation_is_left_alone():
    out = rt.reader_text("<p>Not shown (LICENSE_DISABLED). LICENSE_DISABLED: the file is licensed. F_ROH and EFO_0004337 stay.</p>")
    assert "Not shown (license restriction). License restriction: the file" in out
    assert "F_ROH and EFO_0004337 stay" in out


@pytest.mark.parametrize("kind, words", sorted(rt.BENEFIT_KIND_WORDS.items()))
def test_a_benefit_identity_becomes_a_kind_and_a_name(kind, words):
    out = rt.identifiers_in_words(f"<strong>benefit:{kind}:some_name:PTPN22-x</strong>")
    assert out == f"<strong>{words}: some name, PTPN22-x</strong>"


def test_the_row_titles_the_review_saw_read_in_words():
    out = rt.reader_text("<strong>benefit:reproductive:partner_screening</strong> &middot; NMB: not valued")
    assert "reproductive: partner screening" in out and "benefit:" not in out


def test_the_sentence_that_restated_a_code_beside_its_own_words_says_it_once():
    out = rt.reader_text("Sex is not resolved from this input (SEX_UNRESOLVED), so this branch is shown, not counted.")
    assert out == "Sex is not resolved from this input, so this branch is shown, not counted."


def test_the_boundary_is_idempotent_and_keeps_the_code_in_a_code_tag_that_is_lower_case():
    page = "<code>some_engine_key</code> EXPECTED_COST_OFFSET benefit:pgx:clopidogrel"          # a key the closed table does not list stays as written (E-452 lists pooled_economics)
    once = rt.reader_text(page)
    assert rt.reader_text(once) == once and "<code>some_engine_key</code>" in once
