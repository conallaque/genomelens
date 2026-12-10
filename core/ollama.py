# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The local-model client: ONE transport for every call to a local model, under the transport policy.

Layer: L0 foundation. Moved verbatim from `analyze.py` (restructure Phase 6); made the one transport on 2026-11-22.

EVERY CALL GOES THROUGH HERE. Interpretation calls `call_ollama` (one prompt); the chat mode (`tools/run/chat.py`)
calls `stream_chat`, and the interactive Q&A (`tools/run/interactive.py`) and the narrative report
(`report/narrative.py`) call `chat` (a list of messages). Each call runs the same four steps, in this order:
  1. the privacy gate (`core.privacy_mode.enforce_inference_allowed`, which runs the local-model gate in
     `core.local_model_gate` for the active backend): a cloud model, or one that is not weights on this machine,
     raises here;
  2. the local prompt audit (`GENOMELENS_PROMPT_AUDIT`), which records everything that will be sent;
  3. the output-token floor (`core.privacy_mode.enforce_output_budget`);
  4. the request, with one context size (`AI_NUM_CTX`) and the model kept loaded between calls.
Nothing is sent before step 1 passes. The chat mode, the interactive Q&A and the narrative report used to post to
Ollama themselves: none wrote the audit or applied the floor, two used other context sizes (which makes Ollama reload
the model), and the chat sent the model's reasoning back to it every turn.

TWO BACKENDS (`core.local_model_gate.active_backend`). Ollama by default (`/api/chat`); or, with
`GENOMELENS_MODEL_BACKEND=openai-compatible` and `GENOMELENS_MODEL_ENDPOINT`, a server on this machine that speaks the
OpenAI chat API (`/v1/chat/completions`: llama.cpp's server, vLLM), accepted only on the evidence that gate module
describes. That server sets its own context size, so `num_ctx`, `keep_alive` and `think` apply to Ollama only.
Callers pass messages, a model and sampling settings; how each request is built stays in this module.

AN ANSWER THAT IS NOT AN ANSWER RAISES `ModelResponseError`: an error body (Ollama reports a missing model as
`{"error": ...}` with HTTP 200) or a body without the content field. It is never retried or turned into text.
"""
from __future__ import annotations

import json
import os
import re
import time
from collections.abc import Iterator
from dataclasses import dataclass
from pathlib import Path

from core.artifact_emission import ArtifactKind, emit_text
from core.privacy_mode import PERSONAL_DEFAULT_MODEL

OLLAMA_URL = "http://localhost:11434/api/chat"
#: The model a caller that names none gets: the personal-mode default, the same one the command line asks for
#: (`cli.DEFAULT_OLLAMA_MODEL`). It was a literal of its own ("qwen3:14b") until 2026-11-25 (ledger E-401).
OLLAMA_MODEL = PERSONAL_DEFAULT_MODEL


# ONE context size for EVERY Ollama call. Changing num_ctx between calls forces
# Ollama to reload the model, and reloading a large model (e.g. the 30B on a
# 25GB-unified Mac) intermittently OOMs → HTTP 500. Keeping num_ctx constant
# means the model loads once and never reloads. 16384 fits the largest prompt
# (cross-category synthesis, capped at 48k chars ≈ 12k tokens + output).
AI_NUM_CTX = 16384

#: a stream that sends nothing for this long is treated as a stalled model
_IDLE_SECONDS = 90


class ModelResponseError(RuntimeError):
    """The local model answered, but not with an answer: an error body, or a shape this transport does not read."""


def strip_reasoning(content: str) -> str:
    """The model's answer without its reasoning.

    Two shapes occur. A model that opens its own reasoning block emits `<think>...</think>answer`. A model whose chat template opens the
    block IN THE PROMPT (the qwen3 family, abliterated variants included) emits `reasoning</think>answer`: the opening tag was never in
    the output, so removing complete pairs alone leaves the reasoning and the closing tag in front of the answer, which then fails JSON
    parsing and reads as model prose in a report. Everything before the last closing tag is reasoning. If nothing follows the last tag
    the model only reasoned; the reasoning text is returned rather than an empty string, as before.
    """
    raw = content
    stripped = re.sub(r"<think>.*?</think>", "", content, flags=re.DOTALL)
    if "</think>" in stripped:
        stripped = stripped.rsplit("</think>", 1)[1]
    stripped = stripped.replace("<think>", "").strip()           # an unclosed block: the model was cut off while reasoning
    if not stripped and raw.strip():
        after = re.sub(r"^.*</think>", "", raw, flags=re.DOTALL).strip()
        stripped = after or raw.replace("<think>", "").replace("</think>", "").strip()
    return stripped


# ── the four steps ────────────────────────────────────────────────────────────

@dataclass(frozen=True)
class _Request:
    """One prepared request: which backend, where it goes, and its body."""

    backend: str
    url: str
    payload: dict


def _audit(model: str, messages: list[dict]) -> None:
    """LOCAL PROMPT AUDIT (release gate 2026-09-26): with the variable set, everything this process sends to a model is
    appended to a LOCAL file first, so what leaves the process can be inspected. Never sent anywhere. One user message is
    recorded as `{"model", "prompt"}`, as it always was; anything else as `{"model", "messages"}`, every message included
    (the chat's system message carries the genetic context)."""
    path = os.environ.get("GENOMELENS_PROMPT_AUDIT")
    if not path:
        return
    if len(messages) == 1 and messages[0].get("role") == "user":
        record = {"model": model, "prompt": messages[0].get("content", "")}
    else:
        record = {"model": model, "messages": messages}
    try:
        previous = Path(path).read_text() if Path(path).exists() else ""
        emit_text(path, previous + json.dumps(record) + "\n",
                  writer_id="analyze.prompt_audit", artifact_kind=ArtifactKind.RUN_DIAGNOSTIC)
    except OSError:
        pass


def _prepare(messages: list[dict], model: str, *, stream: bool, num_ctx: int, num_predict: int,
             think: bool | None, temperature: float, seed: int | None) -> _Request:
    """Steps 1 to 3, then the request. Raises before anything is sent.

    PRIVACY GATE. Refuses when the model or the endpoint is not local, in every mode. This is the transport-layer
    backstop, not the primary check: preflight is where an operator finds out, and this is where it is prevented.
    Every call funnels through here, so a caller who skipped preflight still cannot send a genome-derived prompt to a
    cloud-proxied model."""
    from core.local_model_gate import active_backend, active_endpoint
    from core.privacy_mode import enforce_inference_allowed, enforce_output_budget
    backend = active_backend()
    endpoint = OLLAMA_URL if backend == "ollama" else active_endpoint()
    enforce_inference_allowed(model, endpoint)
    _audit(model, messages)
    # A reasoning model can spend its whole output budget on thinking tokens
    # and return an empty string, which reads like a transport failure. The
    # floor is raised rather than refused: a small budget is a correctness
    # problem, not a privacy one.
    num_predict = enforce_output_budget(num_predict)
    if backend == "openai-compatible":
        body: dict = {"model": model, "messages": messages, "stream": stream, "temperature": temperature,
                      "max_tokens": num_predict, **({"seed": int(seed)} if seed is not None else {})}
        if stream:
            body["stream_options"] = {"include_usage": True}
        return _Request(backend, f"{endpoint}/v1/chat/completions", body)
    payload: dict = {
        "model": model,
        "messages": messages,
        "stream": stream,
        # Constant num_ctx (see AI_NUM_CTX) — avoids model-reload thrash.
        "options": {"temperature": temperature, "num_ctx": num_ctx,
                    "num_predict": num_predict,
                    # a fixed seed for reproducibility runs (closure pass 2026-09-28)
                    **({"seed": int(seed)} if seed is not None else {})},
        # Keep the model loaded between the many sequential tier-2 calls.
        "keep_alive": "15m",
    }
    # Thinking-model control: for direct synthesis/interpretation tasks we
    # disable reasoning (think=False) so the whole num_predict budget produces
    # the visible answer rather than being consumed inside a <think> block —
    # which otherwise strips to an empty result. Left at the model default when
    # think is None.
    if think is not None:
        payload["think"] = think
    return _Request(backend, OLLAMA_URL, payload)


def _keep_accounting(obj: dict, meta: dict | None) -> None:
    """`prompt_eval_count` is the model's REAL tokenized prompt length; kept so a token-budget estimator can be
    measured. An OpenAI-compatible server reports the same counts under `usage`."""
    if meta is None:
        return
    usage = obj.get("usage") if isinstance(obj.get("usage"), dict) else {}
    for key, alt in (("prompt_eval_count", "prompt_tokens"), ("eval_count", "completion_tokens")):
        value = obj.get(key) if obj.get(key) is not None else usage.get(alt)
        if value is not None:
            meta[key] = value


def _refuse_error_body(obj: dict) -> None:
    if isinstance(obj, dict) and obj.get("error"):
        err = obj["error"]
        raise ModelResponseError(f"local model returned an error: {err.get('message', err) if isinstance(err, dict) else err}")


def _pieces(req: _Request, timeout: int, meta: dict | None) -> Iterator[str]:
    """Step 4, streamed: the content pieces as the model writes them. A read-idle guard resets on every token, so a long
    reasoning generation never trips the socket timeout, while a stalled model does not hang the run."""
    import requests
    last_token_t = time.time()
    with requests.post(req.url, json=req.payload, stream=True, timeout=(30, timeout)) as resp:
        resp.raise_for_status()
        for line in resp.iter_lines(decode_unicode=True):
            if not line:
                if time.time() - last_token_t > _IDLE_SECONDS:
                    raise TimeoutError(f"Ollama stream idle for >{_IDLE_SECONDS}s (model stalled)")
                continue
            if req.backend == "openai-compatible":
                if not line.startswith("data:"):
                    continue
                line = line[5:].strip()
                if line == "[DONE]":
                    break
            try:
                obj = json.loads(line)
            except ValueError:
                continue
            _refuse_error_body(obj)
            if req.backend == "openai-compatible":
                choices = obj.get("choices") or []
                piece = ((choices[0].get("delta") or {}).get("content") or "") if choices else ""
                if obj.get("usage"):
                    _keep_accounting(obj, meta)
            else:
                piece = (obj.get("message") or {}).get("content", "")
            if piece:
                last_token_t = time.time()
                yield piece
            if obj.get("done"):
                _keep_accounting(obj, meta)       # Ollama's final chunk carries the token accounting
                break


def _whole(req: _Request, timeout: int, meta: dict | None) -> str:
    """Step 4 without streaming: one response body."""
    import requests
    resp = requests.post(req.url, json=req.payload, timeout=timeout)
    resp.raise_for_status()
    body = resp.json()
    _refuse_error_body(body)
    _keep_accounting(body if isinstance(body, dict) else {}, meta)
    try:
        if req.backend == "openai-compatible":
            return body["choices"][0]["message"]["content"]
        return body["message"]["content"]
    except (KeyError, IndexError, TypeError) as exc:
        keys = sorted(body) if isinstance(body, dict) else type(body).__name__
        raise ModelResponseError(f"unexpected response shape from the local model; keys were {keys}") from exc


def _translated(e: Exception, req: _Request) -> Exception:
    """The transport's errors, as callers have always received them."""
    import requests
    if isinstance(e, requests.exceptions.ConnectionError):
        if req.backend == "openai-compatible":
            return ConnectionError(f"Cannot connect to the local model server at {req.url}. Start it, or unset "
                                   "GENOMELENS_MODEL_BACKEND to use Ollama")
        return ConnectionError("Cannot connect to Ollama at localhost:11434. Start it with: ollama serve")
    if isinstance(e, requests.exceptions.Timeout):
        return TimeoutError("Ollama request timed out." if req.backend == "ollama"
                            else "The local model server timed out.")
    return RuntimeError(f"Ollama error: {e}" if req.backend == "ollama" else f"Local model server error: {e}")


def _retryable(e: Exception) -> bool:
    """A transient 5xx (a model reload, a momentary out-of-memory): worth a brief backoff and another try."""
    import requests
    status = getattr(getattr(e, "response", None), "status_code", None)
    return isinstance(e, requests.exceptions.HTTPError) and bool(status) and 500 <= status < 600


# ── the transport ─────────────────────────────────────────────────────────────

def stream_chat(messages: list[dict], model: str, *, timeout: int = 1800, num_ctx: int = AI_NUM_CTX,
                num_predict: int = 1024, think: bool | None = None, temperature: float = 0.3,
                seed: int | None = None, retries: int = 2, meta: dict | None = None) -> Iterator[str]:
    """One chat turn, streamed: the raw pieces as the model writes them, reasoning included. Join them and pass the
    text through `strip_reasoning` before keeping it.

    The gate, the audit and the floor run when `stream_chat` is called, before it returns, so a refused model raises at
    once with nothing sent. A transient server error is retried only before the first piece arrives; once text has
    been handed to the caller, a retry would repeat it, so the error is raised instead."""
    req = _prepare(list(messages), model, stream=True, num_ctx=num_ctx, num_predict=num_predict, think=think,
                   temperature=temperature, seed=seed)

    def pieces() -> Iterator[str]:
        for attempt in range(retries + 1):
            started = False
            try:
                for piece in _pieces(req, timeout, meta):
                    started = True
                    yield piece
                return
            except ModelResponseError:
                raise
            except TimeoutError as e:
                raise RuntimeError(f"Ollama error: {e}") from e
            except Exception as e:
                if not started and attempt < retries and _retryable(e):
                    time.sleep(3 * (attempt + 1))
                    continue
                raise _translated(e, req) from e

    return pieces()


def chat(messages: list[dict], model: str, *, timeout: int = 1800, stream: bool = True, num_ctx: int = AI_NUM_CTX,
         num_predict: int = 1024, think: bool | None = None, retries: int = 2, meta: dict | None = None,
         temperature: float = 0.3, seed: int | None = None) -> str:
    """One chat turn: the model's answer without its reasoning.

    Streaming (default) resets a 90s read-idle guard on every token. `keep_alive` holds an Ollama model resident between
    calls, and transient 5xx errors (a model reload, a momentary out-of-memory) are retried with backoff: the whole
    tier-2 pass makes many sequential calls, so a single transient blip must not blank a section. The answer is
    complete before anything is returned, so a retry never repeats text."""
    req = _prepare(list(messages), model, stream=stream, num_ctx=num_ctx, num_predict=num_predict, think=think,
                   temperature=temperature, seed=seed)
    last_err: Exception | None = None
    for attempt in range(retries + 1):
        try:
            content = "".join(_pieces(req, timeout, meta)) if stream else _whole(req, timeout, meta)
            return strip_reasoning(content)
        except ModelResponseError:
            raise
        except TimeoutError as e:
            raise RuntimeError(f"Ollama error: {e}") from e
        except Exception as e:
            last_err = e
            if attempt < retries and _retryable(e):
                time.sleep(3 * (attempt + 1))   # brief backoff, then retry
                continue
            raise _translated(e, req) from e
    raise RuntimeError(f"Ollama error after retries: {last_err}")


def call_ollama(prompt: str, model: str, timeout: int = 1800,
                stream: bool = True, num_ctx: int = AI_NUM_CTX,
                num_predict: int = 1024, think: bool | None = None,
                retries: int = 2, meta: dict | None = None,
                temperature: float = 0.3, seed: int | None = None) -> str:
    """Send a prompt to the local model and return the response text: one user message through `chat`, under the same
    gate, audit, floor and retries.

    `meta`, if given, is filled with the response's own accounting --
    `prompt_eval_count` is the model's REAL tokenized prompt length. The return
    type is unchanged and existing callers are unaffected; this exists so a
    token-budget estimator can be measured against the tokenizer instead of
    trusted. Without it the estimator is an assumption that only announces
    itself when a batch overruns the context."""
    return chat([{"role": "user", "content": prompt}], model, timeout=timeout, stream=stream, num_ctx=num_ctx,
                num_predict=num_predict, think=think, retries=retries, meta=meta, temperature=temperature, seed=seed)
