# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Conservative response recovery.

Run 02 lost 21 findings to `not JSON`. Recovery closes the structural cases --
a fence, an envelope, prose around one array -- and REFUSES everything where
choosing a reading would amount to authoring a clinical claim.

The refusals matter more than the recoveries. A test suite that only proves
recovery works would be measuring the wrong thing.
"""
from __future__ import annotations

import json

import pytest

from interpret.response_recovery import (RecoveryAmbiguous, classify_failure,
                                         recover_json)

ROWS = [{"finding_id": "F0001", "plain_summary": "s", "why_it_matters": "w"}]
BODY = json.dumps(ROWS)


# ── safe recoveries ──────────────────────────────────────────────────────

def test_clean_json_passes_through() -> None:
    out, how = recover_json(BODY)
    assert out == ROWS and how == "clean"


def test_single_markdown_fence_is_removed() -> None:
    out, how = recover_json(f"```json\n{BODY}\n```")
    assert out == ROWS and how == "fence"


def test_bare_fence_without_language_tag() -> None:
    out, how = recover_json(f"```\n{BODY}\n```")
    assert out == ROWS and how == "fence"


def test_known_envelope_is_unwrapped() -> None:
    out, how = recover_json(json.dumps({"response": BODY}))
    assert out == ROWS and how == "envelope"


def test_envelope_carrying_a_list_directly() -> None:
    out, _ = recover_json(json.dumps({"content": ROWS}))
    assert out == ROWS


def test_reasoning_alongside_content_is_not_ambiguous() -> None:
    """A reasoning model may emit both. Reasoning is not a content field."""
    out, _ = recover_json(json.dumps({"content": ROWS, "reasoning": "thinking"}))
    assert out == ROWS


def test_prose_before_and_after_one_array() -> None:
    out, how = recover_json(f"Here is the answer:\n{BODY}\nLet me know!")
    assert out == ROWS and how == "isolated_array"


def test_identical_repeated_arrays_are_the_same_answer() -> None:
    out, _ = recover_json(f"{BODY}\n{BODY}")
    assert out == ROWS


# ── refusals: every one of these must FAIL CLOSED ────────────────────────

def test_two_different_arrays_refuse() -> None:
    other = json.dumps([{"finding_id": "F0002", "plain_summary": "x",
                         "why_it_matters": "y"}])
    with pytest.raises(RecoveryAmbiguous):
        recover_json(f"{BODY}\n{other}")


def test_multiple_fences_refuse() -> None:
    with pytest.raises(RecoveryAmbiguous):
        recover_json(f"```json\n{BODY}\n```\ntext\n```json\n{BODY}\n```")


def test_two_populated_content_fields_refuse() -> None:
    with pytest.raises(RecoveryAmbiguous):
        recover_json(json.dumps({"response": BODY, "text": BODY}))


def test_truncated_array_is_unrecoverable() -> None:
    """Truncation loses clinical text. Never reconstruct it."""
    out, how = recover_json(BODY[:-12])
    assert out is None and how == "unrecoverable"


def test_unterminated_string_is_unrecoverable() -> None:
    out, how = recover_json('[{"finding_id": "F0001", "plain_summary": "half')
    assert out is None and how == "unrecoverable"


def test_empty_response_is_not_recovered() -> None:
    for raw in ("", "   ", None):
        out, how = recover_json(raw)
        assert out is None
        assert how in ("empty", "none")


def test_reasoning_only_response_is_unrecoverable() -> None:
    out, how = recover_json("Let me think about this finding carefully...")
    assert out is None and how == "unrecoverable"


def test_recovery_never_invents_fields() -> None:
    """A recovered object is returned verbatim; nothing is filled in."""
    partial = json.dumps([{"finding_id": "F0001"}])
    out, _ = recover_json(f"```json\n{partial}\n```")
    assert out == [{"finding_id": "F0001"}]
    assert "plain_summary" not in out[0], "recovery must not author content"


# ── failure classification drives retry/split policy ─────────────────────

@pytest.mark.parametrize("raw,error,expected", [
    ("", "", "empty_response"),
    ("```json\n[]\n```", "", "markdown_fence"),
    ("x", "not JSON: Unterminated string starting at: line 5 column 23",
     "truncated_string"),
    ("x", "not JSON: Expecting value: line 4 column 21", "prose_or_non_json"),
    ("x", "not JSON: Expecting ',' delimiter: line 10 column 4",
     "delimiter_or_truncated_array"),
    ("x", "item 0 answers unknown finding_id 'small:X'", "identity_failure"),
    ("x", "schema: item 0 missing ['plain_summary']", "schema_violation"),
])
def test_classify_failure(raw, error, expected) -> None:
    assert classify_failure(raw, error) == expected


def test_run02_error_signatures_all_classify() -> None:
    """Every distinct Run-02 error string must land in a real bucket."""
    run02 = [
        "schema: not JSON: Expecting ',' delimiter: line 10 column 4 (char 1132)",
        "schema: not JSON: Expecting ',' delimiter: line 10 column 4 (char 995)",
        "schema: not JSON: Expecting value: line 4 column 21 (char 92)",
        "schema: not JSON: Unterminated string starting at: line 5 column 23",
        "schema: not JSON: Expecting ',' delimiter: line 19 column 4 (char 1626)",
        "schema: item 0 answers unknown finding_id 'small:CHRNA3:rs1051730'",
    ]
    got = {classify_failure("some text", e) for e in run02}
    assert "other" not in got
    assert got == {"delimiter_or_truncated_array", "prose_or_non_json",
                   "truncated_string", "identity_failure"}
