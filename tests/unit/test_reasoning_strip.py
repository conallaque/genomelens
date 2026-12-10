# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A model's reasoning must never reach a report or a JSON parser.

Found 2026-10-04 with `richardyoung/qwen3-14b-abliterated`, which returned 'reasoning\\n</think>\\n\\nOK'. Its chat template opens the think block
in the PROMPT, so the output holds only the closing tag, and the stripper removed complete <think>...</think> pairs only.
"""
import json

import pytest

from analyze import strip_reasoning


def test_a_complete_block_is_removed():
    assert strip_reasoning("<think>weighing the options</think>\n\nThe answer.") == "The answer."


def test_a_template_opened_block_leaves_only_the_closing_tag_and_the_reasoning_goes_with_it():
    assert strip_reasoning("方\n</think>\n\nOK") == "OK"
    assert strip_reasoning("Let me think about the variants.\nFirst, BRCA1.\n</think>\n\nThe finding is benign.") == "The finding is benign."


def test_the_json_an_answer_carries_survives_the_reasoning_that_preceded_it():
    out = strip_reasoning('I should answer in JSON.\n</think>\n{"verdict": "benign", "stars": 3}')
    assert json.loads(out) == {"verdict": "benign", "stars": 3}


def test_several_blocks_and_a_closing_tag_together():
    assert strip_reasoning("<think>a</think>first <think>b</think>second") == "first second"
    assert strip_reasoning("<think>a</think>kept\nmore reasoning</think>final") == "final"


def test_text_without_reasoning_is_unchanged_apart_from_whitespace():
    assert strip_reasoning("  plain answer \n") == "plain answer"
    assert strip_reasoning("") == ""


@pytest.mark.parametrize("only_reasoning", ["<think>no answer was written</think>", "no answer was written</think>", "<think>cut off"])
def test_a_model_that_only_reasoned_returns_its_text_not_an_empty_string(only_reasoning):
    out = strip_reasoning(only_reasoning)
    assert out and "think>" not in out
    assert out in ("no answer was written", "cut off")


def test_call_ollama_returns_the_stripped_text(monkeypatch):
    """Through the real function: the gate is satisfied by an injected daemon record and the HTTP call by a canned stream."""
    import analyze
    from core import local_model_gate as G

    monkeypatch.setattr(G, "daemon_tags", lambda *a, **k: [{"name": "m:latest", "model": "m:latest", "size": 9_000_000_000, "digest": "a" * 64}])

    class Resp:
        def raise_for_status(self):
            pass

        def iter_lines(self, decode_unicode=True):
            yield json.dumps({"message": {"content": "reasoning here\n</think>\n\n"}})
            yield json.dumps({"message": {"content": "OK"}, "done": True})

        def __enter__(self):
            return self

        def __exit__(self, *a):
            return False

    import requests
    monkeypatch.setattr(requests, "post", lambda *a, **k: Resp())
    assert analyze.call_ollama("hi", model="m", num_predict=1024) == "OK"
