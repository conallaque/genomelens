# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E-452 (2026-11-27): no engine key and no status constant in capitals reaches a reader of the economics part.

The qualified economics section printed "`evidence_qualified_total` admits only results ..." (a key in backticks), "the independent renderers for <code>pooled_economics</code>, <code>value_of_information</code>, ..."
(the values of `Surface`, in code spans) and the badge "REFUSED" beside findings and in the qualification ledger. The engine keeps all of them (keys other code reads, a status the data attributes carry), so the
page says them in words at the write boundary, from the closed table of reader words (`report/reader_text.py`), in visible text only. A refusal badge is replaced only when it is the whole text of its tag;
a sentence that uses the word is left as written. `tools/audit/econ_parity.py` accepts the words as the state. Synthetic inputs only (the economics reference scenario)."""
from __future__ import annotations

import dataclasses
import html as htmllib
import re
from types import SimpleNamespace

import pytest

from econ.qualification.qualified_surface import Surface
from report import reader_text as rt
from report.renderers import build_qualified_economics_html
from tools.audit import econ_parity as ep
from tools.econ_reference_scenario import build

KEYS = ("evidence_qualified_total", "pooled_economics", "value_of_information")


def _visible(html: str) -> str:
    parts = rt._NOT_TEXT.split(html)
    return " ".join(htmllib.unescape(parts[i]) for i in range(0, len(parts), 2))


def _badges(html: str, word: str) -> int:
    """Tags whose whole text is `word` (a badge, a ledger cell, the state beneath it)."""
    return len(re.findall(rf">\s*{re.escape(word)}\s*<", html))


@pytest.fixture(scope="module")
def page() -> str:
    """The reference scenario's economics section with every surface suppressed, so the personal page's sentence is in it."""
    qualified = build()["qualified"]
    return build_qualified_economics_html(dataclasses.replace(qualified, surfaces_suppressed=tuple(Surface)))


def test_before_the_boundary_the_page_carries_the_headline_key_in_backticks_and_refusal_badges(page):
    assert "`evidence_qualified_total` admits only results deriving to" in page
    assert _badges(page, "REFUSED") >= 10, "the premise: the reference scenario has refused rows, in the ledger and beside findings"


def test_after_the_boundary_no_key_and_no_backtick_is_visible(page):
    text = _visible(rt.reader_text(page))
    for key in KEYS:
        assert key not in text, key
    assert "`" not in text
    assert "The evidence-qualified total admits only results deriving to EVIDENCE-QUALIFIED on the individual-health arm." in text


def test_the_personal_pages_sentence_names_the_suppressed_surfaces_in_words(page):
    assert "<code>" not in re.search(r"independent renderers for (.*?) are replaced", page, re.S).group(1)        # the renderer itself names them in words
    text = _visible(rt.reader_text(page))
    assert ("independent renderers for pharmacogenomic findings, pooled economics, value of information, replacement testing, reproductive, prevention economics, "
            "decision layer, whole-genome decision, personal items, modeled total are replaced by their canonical results") in text


def test_every_value_of_surface_has_words_or_is_already_a_word():
    for surface in Surface:
        assert surface.value in rt.IDENTIFIER_WORDS or "_" not in surface.value, surface.value


def test_a_refusal_badge_becomes_words_wherever_it_is_the_whole_text_of_a_tag(page):
    before = _badges(page, "REFUSED")
    out = rt.reader_text(page)
    assert _badges(out, "REFUSED") == 0
    assert _badges(out, "Not valued, by design") == before
    # the qualification ledger's cell: one badge, and the state is not repeated beneath it when it says the same (E-05)
    assert 'class="econ-conf econ-qual-refused">Not valued, by design</span> </td>' in out
    assert 'class="econ-conf econ-qual-refused">Not valued, by design</span><div class="econ-sub">Not valued, by design</div>' not in out


def test_the_class_names_and_data_attributes_the_parity_tools_read_are_not_touched(page):
    out = rt.reader_text(page)
    assert re.findall(r'data-econ-[a-z]+="[^"]*"', page) == re.findall(r'data-econ-[a-z]+="[^"]*"', out)
    assert page.count("econ-qual-refused") == out.count("econ-qual-refused")


def test_a_sentence_that_uses_the_word_is_left_as_written():
    sentence = "<p>REFUSED BECAUSE NO STUDY ISOLATES THE CONTRAST: the row is REFUSED, not zero.</p>"
    assert rt.reader_text(sentence) == sentence
    assert rt.reader_text("<td> REFUSED </td>") == "<td> Not valued, by design </td>"


def test_the_boundary_is_idempotent_on_the_whole_page(page):
    once = rt.reader_text(page)
    assert rt.reader_text(once) == once


def test_the_parity_audit_accepts_the_words_as_the_refused_state_and_not_a_bare_not_valued():
    refused = SimpleNamespace(state="REFUSED", labels=(), qualification="REFUSED")
    assert ep._state_ok("expected cost offset: not valued · Not valued, by design", refused)
    assert ep._state_ok("EXPECTED COST OFFSET: not valued · REFUSED", refused)                      # the form before the boundary still passes
    assert not ep._state_ok("expected cost offset: not valued", refused)                           # a row that says nothing about why is not accepted
    valued = SimpleNamespace(state="QUALIFIED", labels=(), qualification="EVIDENCE_QUALIFIED")
    assert not ep._state_ok("a figure · Not valued, by design", valued)                           # the words are the state of a refusal only
