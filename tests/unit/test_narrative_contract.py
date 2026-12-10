# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The local-model call contract for the narrative report.

These tests exist because the narrative feature was broken on every run for
an unknown length of time and looked like it worked. The call posted a
`messages` array -- the /api/chat field -- to /api/generate, which ignores
it, returns an empty `response` and no `message` key at all. Reading
`resp.json()["message"]["content"]` raised KeyError('message'), and a bare
`except Exception` substituted the error text FOR the narrative, so
narrative_report.html was still written and still looked like a report.

Verified against a live local model: before the fix the feature returned
"*Narrative generation failed: 'message'*" for a two-finding synthetic
fixture; after it, 4,738 characters of narrative.

No live model is required here, and no personal genome is read: the
transport is stubbed and the findings are synthetic.
"""
from __future__ import annotations

import pytest

from report import narrative as N


class _Resp:
    """Minimal stand-in for a requests.Response."""

    def __init__(self, payload, status=200):
        self._payload = payload
        self.status_code = status

    def raise_for_status(self):
        if self.status_code >= 400:
            raise RuntimeError(f"HTTP {self.status_code}")

    def json(self):
        return self._payload


@pytest.fixture


def findings():
    """Synthetic findings. Never a real genome."""
    return [{"gene": "HFE", "variant_name": "p.C282Y", "category": "iron",
             "risk_copies": 2, "significance": "high"}]


def _run(monkeypatch, tmp_path, findings, payload, status=200):
    """Call the generator with the transport stubbed, returning (result, call)."""
    seen = {}

    def fake_post(url, json=None, timeout=None, **kw):
        seen["url"] = url
        seen["json"] = json
        seen["timeout"] = timeout
        return _Resp(payload, status)

    import requests
    monkeypatch.setattr(requests, "post", fake_post)
    out = tmp_path / "narrative_report.html"
    try:
        text = N.generate_narrative_report(
            output_path=out, file_label="SYNTHETIC", file_hash="x",
            version="test", model="test-model", tier1_results=findings)
        return text, seen, out
    finally:
        pass


# ── the transport contract ────────────────────────────────────────────────
def test_the_chat_endpoint_is_paired_with_a_messages_payload(monkeypatch,
                                                             tmp_path,
                                                             findings):
    """`messages` belongs to /api/chat. Sending it to /api/generate is the
    original defect: that endpoint ignores it and answers with no `message`
    key, so the response read can never succeed."""
    text, seen, _ = _run(monkeypatch, tmp_path, findings,
                         {"message": {"content": "A narrative."}})
    assert seen["url"].endswith("/api/chat"), seen["url"]
    assert "messages" in seen["json"], "the chat endpoint needs `messages`"
    assert "prompt" not in seen["json"], (
        "`prompt` is the /api/generate field; mixing the two is what broke")
    assert text == "A narrative."


def test_a_generate_shaped_response_raises_and_writes_no_report(monkeypatch,
                                                                tmp_path,
                                                                findings):
    """THE REGRESSION TEST.

    This is exactly what the old code received: /api/generate's shape, with
    a `response` key and no `message`. It must raise, and it must NOT leave
    behind an HTML file, because a file that exists is read as a successful
    run.
    """
    with pytest.raises(N.NarrativeGenerationError) as e:
        _run(monkeypatch, tmp_path, findings,
             {"model": "m", "response": "", "done": True})
    assert "response shape" in str(e.value)
    assert not (tmp_path / "narrative_report.html").exists(), (
        "a failed narrative left a file that looks like a report")


def test_a_model_error_payload_raises(monkeypatch, tmp_path, findings):
    """Ollama reports a missing model as {"error": ...} with HTTP 200, so
    raise_for_status does not catch it. The configured default model was in
    fact absent from this machine, which is how this was found."""
    with pytest.raises(N.NarrativeGenerationError) as e:
        _run(monkeypatch, tmp_path, findings,
             {"error": "model 'qwen3:14b' not found"})
    assert "not found" in str(e.value)


def test_an_empty_narrative_raises(monkeypatch, tmp_path, findings):
    """An empty string is a failure, not a report."""
    with pytest.raises(N.NarrativeGenerationError):
        _run(monkeypatch, tmp_path, findings, {"message": {"content": "   "}})


def test_a_thinking_block_is_stripped(monkeypatch, tmp_path, findings):
    """Reasoning models emit <think> blocks that are not for the reader."""
    text, _, _ = _run(
        monkeypatch, tmp_path, findings,
        {"message": {"content": "<think>plan</think>The narrative."}})
    assert text == "The narrative."


def test_failure_is_raised_rather_than_returned_as_the_narrative(monkeypatch,
                                                                 tmp_path,
                                                                 findings):
    """The defining defect: a failure must never become the report body.

    pipeline.py already wraps this call, logs a warning and continues, which
    is the right behavior for an optional section -- but only if the
    exception actually reaches it. Since 2026-11-22 the call goes through the
    shared transport (`core.ollama.chat`), which reports a failed request as
    a RuntimeError, as it does for every caller.
    """
    import requests

    def boom(*a, **kw):
        raise requests.RequestException("connection refused")

    monkeypatch.setattr(requests, "post", boom)
    with pytest.raises(RuntimeError, match="connection refused"):
        N.generate_narrative_report(
            output_path=tmp_path / "n.html", file_label="SYNTHETIC",
            file_hash="x", version="test", model="test-model",
            tier1_results=findings)
    assert not (tmp_path / "n.html").exists()


@pytest.fixture(autouse=True)
def _local_gate_stub(monkeypatch):
    """These tests pin the narrative's response CONTRACT with a mocked
    transport and a placeholder model name; the local-only gate itself is
    pinned in tests/unit/test_local_model_gate.py (closure pass 2026-09-28)."""
    import core.local_model_gate as G
    monkeypatch.setattr(G, "enforce_local", lambda *a, **k: {"model": "stub", "digest": "stub"})


# ── the narrative is checked against the deterministic results (D7, 2026-11-23) ──

def test_a_narrative_that_contradicts_the_results_is_not_written(monkeypatch, tmp_path, findings):
    """HTT repeat expansions are not assessed by this pipeline, so its unit may state neither presence nor absence: a
    narrative that reassures about HTT contradicts the results and fails closed, with no file written."""
    for text in ("You do not carry an HTT repeat expansion.", "Your HTT result is normal."):
        with pytest.raises(N.NarrativeGenerationError, match="contradicts the deterministic results"):
            _run(monkeypatch, tmp_path, findings, {"message": {"content": text}})
        assert not (tmp_path / "narrative_report.html").exists()


def test_a_narrative_within_the_results_is_written(monkeypatch, tmp_path, findings):
    text, _, out = _run(monkeypatch, tmp_path, findings,
                        {"message": {"content": "You carry two copies of HFE p.C282Y. HTT was not assessed."}})
    assert text.startswith("You carry two copies") and out.exists()
