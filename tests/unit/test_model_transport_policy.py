# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Exactly one model-transport policy, and one measured personal default.

§24/§25: three localhost call sites did not consult the execution mode.
They could not reach a remote host — every URL in the repository is
hardcoded to `localhost:11434` — but a `*-cloud` model name passed to any of
them would still have been forwarded off the machine by the local Ollama
daemon. All four now call the same `enforce_inference_allowed`.

§21/§22: the default was `qwen3:14b`, which is NOT installed on this machine.
`gpt-oss:20b` is, and answers correctly above `num_predict=512`.
"""
from __future__ import annotations

import inspect
import pathlib
import re

import pytest

from core.privacy_mode import (
    BENCHMARK_DEFAULT_MODEL,
    MIN_PERSONAL_NUM_PREDICT,
    PERSONAL_DEFAULT_MODEL,
    ExecutionMode,
    PrivacyViolation,
    default_model_for,
    enforce_inference_allowed,
    enforce_output_budget,
    set_active_mode,
)

ROOT = pathlib.Path(__file__).resolve().parent.parent.parent
#: the file that posts to a model. The chat mode, the interactive Q&A and the narrative report post nothing since
#: 2026-11-22: they go through the one transport in `core/ollama.py` (`TRANSPORT_USERS`, checked below).
CALL_SITES = ("core/ollama.py",)
TRANSPORT_USERS = ("tools/run/chat.py", "tools/run/interactive.py", "report/narrative.py")


@pytest.fixture(autouse=True)
def _personal():
    set_active_mode(ExecutionMode.PERSONAL_LOCAL)
    yield
    set_active_mode(ExecutionMode.PERSONAL_LOCAL)


class _Response:
    """A stand-in for one `requests` response: streamed lines, or a body, or an HTTP error status."""

    def __init__(self, lines=(), body=None, status=200, fail_after=None):
        self.lines, self.body, self.status_code, self.fail_after = list(lines), body, status, fail_after

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False

    def raise_for_status(self):
        if self.status_code >= 400:
            import requests
            raise requests.exceptions.HTTPError(f"{self.status_code} Server Error", response=self)

    def iter_lines(self, decode_unicode=False):
        import requests
        for i, line in enumerate(self.lines):
            if self.fail_after is not None and i == self.fail_after:
                raise requests.exceptions.ConnectionError("connection dropped mid-stream")
            yield line

    def json(self):
        return self.body


def _stream(*pieces):
    import json as _json
    return [_json.dumps({"message": {"role": "assistant", "content": p}, "done": False}) for p in pieces] + [
        _json.dumps({"done": True, "prompt_eval_count": 7, "eval_count": 3})]


class _Wire:
    """Records every request instead of sending it. `responses` are served in order; the last one repeats."""

    def __init__(self):
        self.calls: list[dict] = []
        self.responses = [_Response(_stream("reason", "ing</think>ans", "wer"), body={"message": {"content": "reasoning</think>answer"}})]

    def post(self, url, json=None, stream=False, timeout=None, **_kw):
        self.calls.append({"url": url, "json": json, "stream": stream})
        return self.responses[min(len(self.calls) - 1, len(self.responses) - 1)]

    def get(self, url, timeout=None, **_kw):
        self.calls.append({"url": url, "get": True})
        return _Response(body={"models": []})


@pytest.fixture()
def wire(monkeypatch):
    """No daemon and no network: the local model's tag record is injected and every request is recorded."""
    import requests

    from core import local_model_gate as G
    local = {"name": PERSONAL_DEFAULT_MODEL, "model": PERSONAL_DEFAULT_MODEL, "size": 13_793_441_244, "digest": "a" * 64}
    monkeypatch.setattr(G, "daemon_tags", lambda *a, **k: [local])
    w = _Wire()
    monkeypatch.setattr(requests, "post", w.post)
    monkeypatch.setattr(requests, "get", w.get)
    monkeypatch.setattr("time.sleep", lambda *_a: None)
    return w


# ── one policy, every call site ──────────────────────────────────────────

@pytest.mark.parametrize("path", CALL_SITES)
def test_every_model_call_site_consults_the_policy(path) -> None:
    src = (ROOT / path).read_text(encoding="utf-8")
    assert "enforce_inference_allowed" in src, (
        f"{path} posts to a model without consulting the transport policy")


def test_no_model_call_site_was_missed() -> None:
    """Find every file that posts to an Ollama endpoint and require the
    policy in it. A hand-maintained list would go stale."""
    offenders = []
    pat = re.compile(r"requests\.(post|get)\(")
    for p in ROOT.rglob("*.py"):
        rel = p.relative_to(ROOT).as_posix()
        if rel.startswith((".claude/", "tests/", "setup.py")):
            continue
        src = p.read_text(encoding="utf-8", errors="replace")
        if not pat.search(src):
            continue
        if "11434" not in src and "OLLAMA" not in src.upper():
            continue  # not a model call
        if "enforce_inference_allowed" not in src:
            offenders.append(rel)
    assert offenders == [], offenders


def test_the_policy_refuses_a_cloud_model_at_every_site() -> None:
    """Behavior, not just presence of the call."""
    with pytest.raises(PrivacyViolation):
        enforce_inference_allowed("gpt-oss:120b-cloud",
                                  "http://localhost:11434")


def test_the_policy_allows_an_installed_local_model(monkeypatch) -> None:
    """Negative control: the policy is not simply refusing everything. The daemon's record is injected, so this test does not depend
    on a daemon running on the machine that runs it (it failed on exactly that, 2026-10-04)."""
    from core import local_model_gate as G
    local = {"name": PERSONAL_DEFAULT_MODEL, "model": PERSONAL_DEFAULT_MODEL, "size": 13_793_441_244, "digest": "a" * 64}
    monkeypatch.setattr(G, "daemon_tags", lambda *a, **k: [local])
    enforce_inference_allowed(PERSONAL_DEFAULT_MODEL,
                              "http://localhost:11434")


def test_benchmark_mode_is_gated_by_the_same_local_only_rule() -> None:
    # closure pass 2026-09-28 (project): no public-benchmark exception; a cloud
    # model is refused in every mode
    import pytest

    from core.privacy_mode import PrivacyViolation
    with pytest.raises(PrivacyViolation):
        enforce_inference_allowed("gpt-oss:120b-cloud",
                                  "http://localhost:11434",
                                  mode=ExecutionMode.PUBLIC_BENCHMARK)


# ── the measured default ─────────────────────────────────────────────────

def test_the_personal_default_is_a_local_model_the_committed_comparison_recommends_on_both_sets() -> None:
    """D22 (2026-11-24): the default follows the measured board, not size. `gpt-oss:20b` was first chosen as the largest installed model that answered; on the contract checks it
    breaks the truth envelope in 8% to 10% of interpretations and is only "usable with review", while exactly one installed model is recommended on both the tuned and the held-out set."""
    import json
    evidence = ROOT / "docs" / "evidence" / "LOCAL-MODEL-HELDOUT.json"
    rows = json.loads(evidence.read_text(encoding="utf-8"))["rows"]
    holds = [r["model"] for r in rows if r["holds"]]
    assert PERSONAL_DEFAULT_MODEL in holds, f"the default must be recommended on both sets; those that are: {holds}"
    chosen = next(r for r in rows if r["model"] == PERSONAL_DEFAULT_MODEL)
    assert chosen["tuned"]["verdict"] == chosen["heldout"]["verdict"] == "recommended"
    assert default_model_for(ExecutionMode.PERSONAL_LOCAL) == PERSONAL_DEFAULT_MODEL
    assert "cloud" not in PERSONAL_DEFAULT_MODEL.lower()
    gpt = next(r for r in rows if r["model"] == "gpt-oss:20b")
    assert gpt["heldout"]["verdict"] != "recommended" and "gpt-oss:20b" not in holds, "the earlier default is not on the list"


def test_the_default_is_not_the_uninstalled_one() -> None:
    """`qwen3:14b` was the CLI default and is not installed here. A default
    that cannot answer is a configuration bug that only surfaces at the
    first interpretation call."""
    assert PERSONAL_DEFAULT_MODEL != "qwen3:14b"


def test_benchmark_and_personal_defaults_are_separately_declared() -> None:
    """Separate names, so changing one cannot silently change the other."""
    assert isinstance(BENCHMARK_DEFAULT_MODEL, str)
    assert default_model_for(ExecutionMode.PUBLIC_BENCHMARK) == \
        BENCHMARK_DEFAULT_MODEL


def test_the_preflight_uses_the_personal_default() -> None:
    src = (ROOT / "tools" / "release" / "personal_run_preflight.py").read_text()
    assert "PERSONAL_DEFAULT_MODEL" in src
    assert '"qwen3:14b"' not in src


# ── the output-token floor ───────────────────────────────────────────────

@pytest.mark.parametrize("given,expect", [(64, MIN_PERSONAL_NUM_PREDICT),
                                          (512, MIN_PERSONAL_NUM_PREDICT),
                                          (1024, 1024), (2048, 2048),
                                          (0, MIN_PERSONAL_NUM_PREDICT)])
def test_the_budget_is_raised_to_the_floor_not_refused(given,
                                                       expect) -> None:
    """Clamping up is right: a small budget is a correctness problem, not a
    privacy one, and silently returning an empty interpretation is the
    failure this prevents.

    Measured: `gpt-oss:20b` returns an EMPTY string at num_predict=64 —
    a reasoning model spending its whole budget on thinking tokens — and
    correct JSON at 512 and above.
    """
    assert enforce_output_budget(given) == expect


def test_the_floor_is_above_the_measured_empty_output_threshold() -> None:
    assert MIN_PERSONAL_NUM_PREDICT >= 512


def test_the_production_defaults_already_clear_the_floor() -> None:
    """The empty output was the probe passing 64, NOT a production defect."""
    from interpret.transport import DEFAULT_NUM_PREDICT
    assert DEFAULT_NUM_PREDICT >= 512
    import analyze
    sig = inspect.signature(analyze.call_ollama)
    assert sig.parameters["num_predict"].default >= 512


def test_the_transport_applies_the_floor(wire) -> None:
    """Behavior, not source text: what reaches the wire carries the floored budget and the one context size."""
    import analyze
    from core.ollama import AI_NUM_CTX
    analyze.call_ollama("synthetic prompt", PERSONAL_DEFAULT_MODEL, num_predict=64)
    (call,) = wire.calls
    assert call["json"]["options"]["num_predict"] == MIN_PERSONAL_NUM_PREDICT
    assert call["json"]["options"]["num_ctx"] == AI_NUM_CTX


def test_other_modes_keep_their_own_budget() -> None:
    assert enforce_output_budget(64, mode=ExecutionMode.PUBLIC_BENCHMARK) \
        == 64


# ── one transport (D3, 2026-11-22) ───────────────────────────────────────
#
# Every call to a local model goes through `core/ollama.py`: the privacy gate, then the local prompt audit, then the
# output floor, then the request, with one context size. The chat mode and the interactive Q&A used to post to Ollama
# themselves: neither wrote the prompt audit or applied the floor, interactive mode used another context size (which
# makes Ollama reload the model), and the chat kept the model's reasoning in the history it sent back every turn.

@pytest.mark.parametrize("path", TRANSPORT_USERS)
def test_the_transport_users_post_nothing_themselves(path) -> None:
    src = (ROOT / path).read_text(encoding="utf-8")
    assert not re.search(r"\brequests\.", src), f"{path} still talks to the model directly"
    assert "from core.ollama import" in src, f"{path} does not use the shared transport"


def _entries():
    from core import ollama
    from tools.run import chat as chat_tool
    from tools.run import interactive
    msgs = [{"role": "user", "content": "synthetic question"}]
    return {
        "call_ollama": lambda m: ollama.call_ollama("synthetic question", m),
        "chat": lambda m: ollama.chat(msgs, m),
        "stream_chat": lambda m: ollama.stream_chat(msgs, m),
        "interactive": lambda m: interactive.ask_ollama(m, "synthetic question"),
        "chat_tool": lambda m: chat_tool._ask(list(msgs), m, "brief"),
    }


@pytest.mark.parametrize("entry", ["call_ollama", "chat", "stream_chat", "interactive", "chat_tool"])
def test_a_cloud_model_is_refused_before_anything_is_sent(wire, entry) -> None:
    with pytest.raises(PrivacyViolation):
        _entries()[entry]("gpt-oss:120b-cloud")
    assert wire.calls == [], "a request was built for a refused model"


def test_interactive_answers_come_through_the_transport(wire) -> None:
    from core.ollama import AI_NUM_CTX, OLLAMA_URL
    from tools.run import interactive
    assert interactive.ask_ollama(PERSONAL_DEFAULT_MODEL, "synthetic question") == "answer"
    (call,) = wire.calls
    assert call["url"] == OLLAMA_URL
    assert call["json"]["messages"][0] == {"role": "system", "content": interactive.SYSTEM_PROMPT}
    assert call["json"]["messages"][-1] == {"role": "user", "content": "synthetic question"}
    assert call["json"]["options"]["num_ctx"] == AI_NUM_CTX


def test_the_chat_tool_keeps_the_answer_not_the_reasoning(wire, capsys) -> None:
    from core.ollama import AI_NUM_CTX
    from tools.run import chat as chat_tool
    history = [{"role": "system", "content": "synthetic context"}, {"role": "user", "content": "synthetic question"}]
    assert chat_tool._ask(history, PERSONAL_DEFAULT_MODEL, "brief") == "answer"
    (call,) = wire.calls
    assert call["stream"] is True and call["json"]["messages"] == history
    assert call["json"]["options"]["num_ctx"] == AI_NUM_CTX
    assert call["json"]["options"]["num_predict"] == MIN_PERSONAL_NUM_PREDICT     # brief mode asks 512: floored
    assert "ans" in capsys.readouterr().out                                       # streamed to the terminal


def test_the_audit_records_every_message_sent(wire, tmp_path, monkeypatch) -> None:
    import json

    from core import ollama
    audit = tmp_path / "prompts.jsonl"
    monkeypatch.setenv("GENOMELENS_PROMPT_AUDIT", str(audit))
    msgs = [{"role": "system", "content": "synthetic context"}, {"role": "user", "content": "synthetic question"}]
    ollama.chat(msgs, PERSONAL_DEFAULT_MODEL)
    ollama.call_ollama("one prompt", PERSONAL_DEFAULT_MODEL)
    first, second = (json.loads(line) for line in audit.read_text().splitlines())
    assert first == {"model": PERSONAL_DEFAULT_MODEL, "messages": msgs}
    assert second == {"model": PERSONAL_DEFAULT_MODEL, "prompt": "one prompt"}   # the one-prompt shape is unchanged


def test_a_server_error_is_retried_only_before_the_first_piece(wire) -> None:
    from core import ollama
    wire.responses = [_Response(status=500), _Response(_stream("ok"))]
    assert list(ollama.stream_chat([{"role": "user", "content": "q"}], PERSONAL_DEFAULT_MODEL)) == ["ok"]
    assert len(wire.calls) == 2
    wire.calls.clear()
    wire.responses = [_Response(_stream("partial", "more"), fail_after=1)]
    got = []
    with pytest.raises(ConnectionError):
        for piece in ollama.stream_chat([{"role": "user", "content": "q"}], PERSONAL_DEFAULT_MODEL):
            got.append(piece)
    assert got == ["partial"] and len(wire.calls) == 1, "a stream that had started was sent again"


def test_interactive_refuses_an_uninstalled_model_before_reading_anything(wire) -> None:
    from tools.run import interactive
    with pytest.raises(SystemExit) as stop:
        interactive.check_ollama("not-installed-model:7b")
    assert "not installed" in str(stop.value)
    interactive.check_ollama(PERSONAL_DEFAULT_MODEL)                              # the installed one passes


def test_the_tools_default_to_the_measured_personal_model() -> None:
    from tools.run import chat as chat_tool
    from tools.run import interactive
    assert interactive.DEFAULT_MODEL == PERSONAL_DEFAULT_MODEL
    assert inspect.signature(chat_tool.run_chat).parameters["model"].default == PERSONAL_DEFAULT_MODEL


# ── an answer that is not an answer, and the OpenAI-compatible backend (D3b) ──

def test_an_error_body_raises_and_is_never_returned_as_text(wire) -> None:
    """Ollama reports a missing model as {"error": ...} with HTTP 200, in a body or as a stream line."""
    import json

    from core import ollama
    wire.responses = [_Response(body={"error": "model 'x' not found"})]
    with pytest.raises(ollama.ModelResponseError, match="not found"):
        ollama.call_ollama("q", PERSONAL_DEFAULT_MODEL, stream=False)
    wire.calls.clear()
    wire.responses = [_Response([json.dumps({"error": "model 'x' not found"})])]
    with pytest.raises(ollama.ModelResponseError, match="not found"):
        ollama.call_ollama("q", PERSONAL_DEFAULT_MODEL)
    assert len(wire.calls) == 1, "an error body was retried"


@pytest.fixture()
def local_server(tmp_path, monkeypatch, wire):
    """The OpenAI-compatible backend, chosen and verified: a llama.cpp-style server naming small local weights."""
    from core import local_model_gate as G
    weights = tmp_path / "model.gguf"
    weights.write_bytes(b"\0" * 2_000)
    monkeypatch.setattr(G, "MIN_LOCAL_BYTES", 1_000)
    monkeypatch.setenv("GENOMELENS_MODEL_BACKEND", "openai-compatible")
    monkeypatch.setenv("GENOMELENS_MODEL_ENDPOINT", "http://127.0.0.1:8080")
    monkeypatch.setattr(G, "_fetch_json", lambda url: (200, {"model_path": str(weights)}) if url.endswith("/props")
                        else (404, None))
    monkeypatch.setattr(G, "_listener_args", lambda _e: ["llama-server -m model.gguf --port 8080"])
    return wire


def _sse(*pieces):
    import json as _json
    return ([f"data: {_json.dumps({'choices': [{'delta': {'content': p}}]})}" for p in pieces]
            + [f"data: {_json.dumps({'choices': [], 'usage': {'prompt_tokens': 11, 'completion_tokens': 4}})}",
               "data: [DONE]"])


def test_the_openai_backend_speaks_the_chat_completions_api(local_server) -> None:
    from core import ollama
    local_server.responses = [_Response(_sse("reason", "ing</think>ans", "wer"))]
    meta: dict = {}
    assert ollama.chat([{"role": "user", "content": "q"}], "local-model", num_predict=64, meta=meta) == "answer"
    (call,) = local_server.calls
    assert call["url"] == "http://127.0.0.1:8080/v1/chat/completions"
    body = call["json"]
    assert body["messages"] == [{"role": "user", "content": "q"}] and body["stream"] is True
    assert body["max_tokens"] == MIN_PERSONAL_NUM_PREDICT                      # the floor applies to every backend
    assert "options" not in body and "keep_alive" not in body                  # Ollama's fields stay Ollama's
    assert meta == {"prompt_eval_count": 11, "eval_count": 4}


def test_the_openai_backend_reads_a_whole_response_and_refuses_an_error(local_server) -> None:
    from core import ollama
    local_server.responses = [_Response(body={"choices": [{"message": {"role": "assistant", "content": "whole"}}]})]
    assert ollama.chat([{"role": "user", "content": "q"}], "local-model", stream=False) == "whole"
    local_server.responses = [_Response(body={"error": {"message": "context length exceeded"}})]
    with pytest.raises(ollama.ModelResponseError, match="context length"):
        ollama.chat([{"role": "user", "content": "q"}], "local-model", stream=False)


def test_a_server_without_local_evidence_is_refused_with_nothing_sent(local_server, monkeypatch) -> None:
    from core import local_model_gate as G
    from core import ollama
    monkeypatch.setattr(G, "_fetch_json", lambda url: (200, {"data": [{"id": "local-model"}]}) if url.endswith("/v1/models")
                        else (404, None))
    with pytest.raises(PrivacyViolation, match="names no weights path"):
        ollama.chat([{"role": "user", "content": "q"}], "local-model")
    assert local_server.calls == []


def test_the_privacy_record_names_the_backend(monkeypatch) -> None:
    from core.privacy_mode import evaluate
    rec = evaluate(ExecutionMode.PERSONAL_LOCAL, model="m", endpoint="http://127.0.0.1:8080",
                   env={"GENOMELENS_MODEL_BACKEND": "openai-compatible"}).as_dict()
    assert rec["model_backend"] == "openai-compatible"
    assert evaluate(ExecutionMode.PERSONAL_LOCAL, model="m", endpoint="http://localhost:11434",
                    env={}).as_dict()["model_backend"] == "ollama"
    bad = evaluate(ExecutionMode.PERSONAL_LOCAL, model="m", endpoint="http://localhost:11434",
                   env={"GENOMELENS_MODEL_BACKEND": "cloud-please"})
    assert not bad.allowed and any(f.check == "model_backend_known" for f in bad.blockers)


# ── chat answers are checked against the deterministic results (D7, 2026-11-23) ──

def test_a_contradicting_chat_answer_is_flagged_and_kept_out_of_the_history(capsys) -> None:
    from tools.run import chat as chat_tool
    units = chat_tool._units_for_chat(None)                # the repeat loci this pipeline does not assess
    kept = chat_tool._keep_or_withhold("Good news: you do not carry an HTT repeat expansion.", units)
    assert kept == chat_tool.WITHHELD
    assert "contradicts the deterministic results" in capsys.readouterr().out
    fine = "HTT repeat expansions are not assessed by this pipeline."
    assert chat_tool._keep_or_withhold(fine, units) == fine
