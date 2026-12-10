# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The batched report's "Why incomplete" line reads as whole sentences (E-412, 2026-11-25).

WHAT IT PRINTED. `report/batched_interpretation.py::_coverage_banner` joined the reconciliation's `blocking_reasons`, a dict of section id to the engine's own log phrases, as
"{id}: {reason}, {reason}; {id}: {reason}": "clinical_variants: accounted_for 5 != expected 7, 1 planned batch(es) unresolved; hla: 2 pair(s) reached no terminal state". A key, a colon, a list and the
engine's notation ("!=", "pair(s)", "batch(es)") ran into the reader's sentence (found in the check of the Neurodevelopment section).

WHAT IT PRINTS. One sentence for each section that blocks, named as the report names the section, each reason a clause in words; one sentence first when the coverage check itself failed. This renders the
banner for one, two and three reasons, and for one, two and three sections, and pins the singular and plural forms.
"""
from __future__ import annotations

import html
import re

import pytest

from report.batched_interpretation import _coverage_banner

NO_OUTCOME = "2 pair(s) reached no terminal state"
UNBALANCED = "accounted_for 5 != expected 7"
UNFINISHED = "1 planned batch(es) unresolved"
CRITICAL = "2 critical issue(s): code_a, code_b"


def _result(blocking: dict | None = None, error: str = "", complete: bool = False) -> dict:
    return {"complete": complete, "coverage": {"candidates": 7, "interpreted": 5, "interpretation_failed": 0, "unsupported": 0, "excluded": 0, "unaccounted": 2},
            "coverage_error": error, "reconciliation": {"blocking_reasons": blocking or {}}}


def _why(result: dict) -> str:
    """The text of the "Why incomplete" row of the banner as a reader sees it."""
    text = re.sub(r"\s+", " ", html.unescape(re.sub(r"<[^>]+>", " ", _coverage_banner(result)))).strip()
    assert "Why incomplete" in text, text
    return text.split("Why incomplete", 1)[1].strip()


def test_one_reason_is_one_sentence():
    assert _why(_result({"clinical_variants": [NO_OUTCOME]})) == "In the clinical findings section, 2 findings never reached an outcome."


def test_two_reasons_are_joined_with_and():
    assert _why(_result({"clinical_variants": [NO_OUTCOME, UNBALANCED]})) == (
        "In the clinical findings section, 2 findings never reached an outcome and 5 findings are accounted for where 7 were expected.")


def test_three_reasons_are_a_list_in_one_sentence():
    assert _why(_result({"clinical_variants": [NO_OUTCOME, UNBALANCED, UNFINISHED]})) == (
        "In the clinical findings section, 2 findings never reached an outcome, 5 findings are accounted for where 7 were expected, and 1 planned batch did not finish.")


def test_one_two_and_three_sections_are_one_sentence_each_in_the_engines_order():
    blocking = {"pharmacogenomics": [UNFINISHED], "neurodevelopment": [NO_OUTCOME, UNBALANCED], "hla": [CRITICAL]}
    sentences = ["In the medication findings section, 1 planned batch did not finish.",
                 "In the neurodevelopment section, 2 findings never reached an outcome and 5 findings are accounted for where 7 were expected.",
                 "In the immune-type findings section, 2 critical issues were recorded (code_a, code_b)."]
    for n in (1, 2, 3):
        assert _why(_result(dict(list(blocking.items())[:n]))) == " ".join(sentences[:n])


@pytest.mark.parametrize("reason,clause", [
    ("1 pair(s) reached no terminal state", "1 finding never reached an outcome"),
    ("accounted_for 1 != expected 2", "1 finding is accounted for where 2 were expected"),
    ("accounted_for 2 != expected 1", "2 findings are accounted for where 1 was expected"),
    ("1 planned batch(es) unresolved", "1 planned batch did not finish"),
    ("3 planned batch(es) unresolved", "3 planned batches did not finish"),
    ("1 critical issue(s): code_a", "1 critical issue was recorded (code_a)"),
])
def test_singular_and_plural_forms(reason, clause):
    assert _why(_result({"hla": [reason]})) == f"In the immune-type findings section, {clause}."


def test_a_failed_coverage_check_is_a_sentence_before_the_sections():
    out = _why(_result({"hla": [NO_OUTCOME]}, error="3 candidates have no outcome: a, b"))
    assert out == ("The coverage check did not pass (3 candidates have no outcome: a, b). "
                   "In the immune-type findings section, 2 findings never reached an outcome.")


def test_a_failed_check_with_no_blocking_section_is_still_a_sentence():
    assert _why(_result(error="the ledger did not balance.")) == "The coverage check did not pass (the ledger did not balance)."


def test_a_reason_in_a_form_the_report_does_not_know_is_kept_as_the_engine_wrote_it():
    assert _why(_result({"hla": ["something new happened."]})) == "In the immune-type findings section, something new happened."


def test_no_engine_notation_or_section_key_reaches_the_reader():
    blocking = {"clinical_variants": [NO_OUTCOME, UNBALANCED, UNFINISHED, CRITICAL], "risk_susceptibility": [NO_OUTCOME], "module_notes": [UNFINISHED]}
    text = _why(_result(blocking))
    for raw in ("accounted_for", "!=", "pair(s)", "batch(es)", "issue(s)", "clinical_variants", "risk_susceptibility", "module_notes"):
        assert raw not in text, raw
    assert not re.search(r"\b[a-z]+_[a-z_]+:", text), text
    assert text[0].isupper() and text.endswith(".") and text.count("In the ") == 3


def test_an_unknown_section_id_is_named_in_words():
    assert _why(_result({"wellness_extras": [NO_OUTCOME]})).startswith("In the wellness extras section, ")


def test_the_text_is_escaped_and_a_complete_run_says_nothing_of_why():
    banner = _coverage_banner(_result(error="<b>x</b>"))
    assert "<b>x</b>" not in banner and "&lt;b&gt;x&lt;/b&gt;" in banner          # escaped in the page
    assert "<b>x</b>" in _why(_result(error="<b>x</b>"))                          # and shown to the reader as text
    assert "Why incomplete" not in _coverage_banner(_result(complete=True))
