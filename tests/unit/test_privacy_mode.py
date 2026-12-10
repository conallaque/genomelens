# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""PERSONAL_LOCAL fails closed, and before the private file is opened.

`core/execution_provenance.py` already DETECTED a cloud model and labeled
the run honestly. That was the right fix for a report that claimed "all
analysis runs entirely on your local machine" while interpretation went to
`gpt-oss:120b-cloud` — and it is not sufficient for personal data.
`pipeline.py:654` calls `detect()` to RECORD the mode; nothing refused it. A
cloud model was truthfully described, then used.

THE LEAK VECTOR IS THE MODEL NAME. Every HTTP call in this repository is
hardcoded to `http://localhost:11434`. There is no remote-host config. But a
local Ollama daemon forwards a `*-cloud` model to a hosted service, so
`--model gpt-oss:120b-cloud` sends derived clinical findings off the machine
*through a localhost URL*. An endpoint-only audit misses it completely.
"""
from __future__ import annotations

import pathlib
import sys
import types

import pytest

from core.privacy_mode import (BLOCKING_REDIRECT_ENV_VARS,
                               FORBIDDEN_CLIENT_MODULES, ExecutionMode,
                               PrivacyViolation, REPORTED_ENV_VARS,
                               assert_no_cloud_client,
                               assert_private_read_allowed, endpoint_is_local,
                               evaluate, require_personal_local)

LOCAL = "http://localhost:11434/api/chat"
CLEAN_ENV: dict = {}


def _ev(**kw):
    kw.setdefault("env", CLEAN_ENV)
    kw.setdefault("endpoint", LOCAL)
    return evaluate(ExecutionMode.PERSONAL_LOCAL, **kw)


# ── the modes ────────────────────────────────────────────────────────────

def test_the_three_modes_exist_and_only_one_enforces_locality() -> None:
    assert {m.value for m in ExecutionMode} == {
        "personal_local", "public_benchmark", "synthetic_test"}
    assert ExecutionMode.PERSONAL_LOCAL.requires_local_inference
    assert not ExecutionMode.PUBLIC_BENCHMARK.requires_local_inference
    assert not ExecutionMode.SYNTHETIC_TEST.requires_local_inference


def test_the_public_benchmark_cloud_exception_does_not_reach_personal() -> None:
    """§2 states this explicitly and it is the whole reason the modes are
    separate: a benchmark may legitimately use a cloud model."""
    bench = evaluate(ExecutionMode.PUBLIC_BENCHMARK,
                     model="gpt-oss:120b-cloud", endpoint=LOCAL,
                     env=CLEAN_ENV)
    assert bench.allowed, "the benchmark exception still applies there"
    assert not _ev(model="gpt-oss:120b-cloud").allowed, (
        "and must NOT apply to personal data")


def test_an_unknown_mode_is_refused_not_defaulted() -> None:
    with pytest.raises(ValueError, match="unknown execution mode"):
        ExecutionMode.parse("sort-of-local")


# ── the model name blocks ────────────────────────────────────────────────

@pytest.mark.parametrize("model", ["gpt-oss:120b-cloud",
                                   "GPT-OSS:120B-CLOUD", "something:cloud",
                                   "cloud/llama"])
def test_a_cloud_model_is_refused_even_on_a_localhost_endpoint(model
                                                               ) -> None:
    """The case an endpoint audit misses."""
    d = _ev(model=model)
    assert not d.allowed
    assert [b.check for b in d.blockers] == ["model_is_local"]
    assert "forwards it to a hosted service" in d.blockers[0].detail


@pytest.mark.parametrize("model", ["qwen3:14b", "gpt-oss:20b", "llama3.2:3b"])
def test_a_local_model_on_a_local_endpoint_passes(model) -> None:
    """Negative control. Without this, every refusal above could be the gate
    refusing everything."""
    assert _ev(model=model).allowed


# ── endpoints ────────────────────────────────────────────────────────────

@pytest.mark.parametrize("url,local", [
    ("http://localhost:11434", True), ("http://127.0.0.1:11434", True),
    ("http://[::1]:11434", True),
    ("https://api.openai.com/v1", False),
    ("https://api.anthropic.com/v1", False),
    ("https://ollama.com/api/chat", False),
    ("https://example.com", False), ("", False), (None, False),
    ("not a url", False),
])
def test_endpoint_locality_is_conservative(url, local) -> None:
    """An unparseable URL is NOT local. The failure mode of guessing
    "probably fine" is a genome leaving the machine."""
    assert endpoint_is_local(url) is local


def test_a_remote_endpoint_is_refused() -> None:
    d = _ev(model="qwen3:14b", endpoint="https://api.openai.com/v1")
    assert not d.allowed
    assert "endpoint_is_loopback" in [b.check for b in d.blockers]


# ── environment redirection ──────────────────────────────────────────────

def test_ollama_host_pointing_off_machine_is_refused() -> None:
    d = _ev(model="qwen3:14b", env={"OLLAMA_HOST": "https://ollama.com"})
    assert not d.allowed
    assert "env_OLLAMA_HOST" in [b.check for b in d.blockers]


def test_ollama_host_pointing_at_loopback_is_allowed() -> None:
    assert _ev(model="qwen3:14b",
               env={"OLLAMA_HOST": "http://127.0.0.1:11434"}).allowed


def test_only_variables_this_stack_honours_can_block() -> None:
    """A gate that fires on irrelevant environment state teaches the
    operator that refusals are noise, and the next one gets waved through.

    Measured: the first draft blocked a perfectly local configuration
    because `ANTHROPIC_BASE_URL` happened to be set in the shell — for a
    client no code path in this repository has.
    """
    assert set(BLOCKING_REDIRECT_ENV_VARS) == {"OLLAMA_HOST",
                                               "GENOMELENS_MODEL_ENDPOINT"}
    noisy = {"ANTHROPIC_BASE_URL": "https://api.anthropic.com",
             "OPENAI_API_KEY": "sk-whatever",
             "OPENAI_BASE_URL": "https://api.openai.com"}
    assert _ev(model="qwen3:14b", env=noisy).allowed


def test_no_cloud_provider_variable_is_even_reported() -> None:
    """Naming Anthropic in a privacy report reads as though Anthropic were
    part of the system. It is not."""
    joined = " ".join(REPORTED_ENV_VARS).lower()
    for vendor in ("anthropic", "openai", "gemini", "google"):
        assert vendor not in joined, vendor


# ── no cloud client exists, positively ───────────────────────────────────

def test_no_cloud_sdk_is_importable_anywhere() -> None:
    """The positive form of the rule. A hostname denylist can only refuse a
    destination someone tried to reach; this asserts the machinery for
    reaching one is absent."""
    for mod in FORBIDDEN_CLIENT_MODULES:
        if mod == "boto3":
            continue  # not an inference client on its own
        with pytest.raises(ImportError):
            __import__(mod)


def test_no_source_file_imports_a_cloud_client() -> None:
    """Repo-wide, so a future `import anthropic` fails here rather than in
    production. Excludes this file and the module whose refuse-list names
    the hostnames."""
    root = pathlib.Path(__file__).resolve().parent.parent.parent
    me = pathlib.Path(__file__).resolve()
    allowed = {"privacy_mode.py"}
    offenders = []
    for sub in ("core", "econ", "risk", "report", "interpret", "pgx",
                "wellness", "tools", "ancestry"):
        for p in (root / sub).rglob("*.py"):
            if p.resolve() == me or p.name in allowed:
                continue
            for n, line in enumerate(p.read_text(
                    encoding="utf-8", errors="replace").splitlines(), 1):
                st = line.strip()
                if not st.startswith(("import ", "from ")):
                    continue
                for mod in ("anthropic", "openai", "google.generativeai",
                            "cohere", "replicate", "litellm"):
                    if f" {mod}" in st or st.endswith(mod):
                        offenders.append(f"{p.name}:{n}: {st[:60]}")
    assert offenders == [], offenders


def test_a_loaded_cloud_client_blocks_the_run() -> None:
    """Belt and braces: even if one were installed and imported, the
    fail-closed entry point refuses before the file is opened."""
    sys.modules["anthropic"] = types.ModuleType("anthropic")
    try:
        with pytest.raises(PrivacyViolation, match="cloud-inference client"):
            require_personal_local("qwen3:14b", endpoint=LOCAL,
                                   env=CLEAN_ENV)
    finally:
        del sys.modules["anthropic"]


def test_the_clean_process_really_is_clean() -> None:
    """Negative control for the test above."""
    assert assert_no_cloud_client() == ()


# ── fail closed, and BEFORE the file is opened ───────────────────────────

def test_require_raises_rather_than_warning() -> None:
    with pytest.raises(PrivacyViolation) as e:
        require_personal_local("gpt-oss:120b-cloud", endpoint=LOCAL,
                               env=CLEAN_ENV)
    assert "has NOT been opened" in str(e.value)


def test_there_is_no_override_parameter() -> None:
    """A caller who could override this would override it."""
    import inspect
    sig = inspect.signature(require_personal_local)
    for bad in ("force", "allow_remote", "skip_checks", "insecure"):
        assert bad not in sig.parameters


def test_a_missing_decision_is_refused_not_assumed_fine() -> None:
    with pytest.raises(PrivacyViolation, match="no privacy decision"):
        assert_private_read_allowed(None)


def test_a_failed_decision_blocks_the_read() -> None:
    bad = _ev(model="gpt-oss:120b-cloud")
    assert not bad.allowed
    with pytest.raises(PrivacyViolation, match="refusing to open"):
        assert_private_read_allowed(bad)


def test_a_passing_decision_permits_the_read() -> None:
    assert_private_read_allowed(_ev(model="qwen3:14b"))


# ── the §6 record and §27 banner ─────────────────────────────────────────

def test_the_record_carries_backend_identity_and_no_content() -> None:
    d = _ev(model="qwen3:14b").as_dict()
    for k in ("execution_mode", "model_name", "model_backend",
              "local_or_remote", "endpoint_classification"):
        assert k in d, k
    assert d["local_or_remote"] == "local"
    assert d["endpoint_classification"] == "loopback"


def test_the_record_does_not_overclaim() -> None:
    """§6: do not claim absolute privacy beyond what has been verified."""
    boundary = _ev(model="qwen3:14b").as_dict()["claim_boundary"]
    assert "cannot control" in boundary
    assert "claims no guarantee" in boundary


def test_the_banner_states_every_mandated_line() -> None:
    b = _ev(model="qwen3:14b").banner
    assert "PERSONAL LOCAL MODE" in b
    assert "Local inference only: YES" in b
    assert "Cloud fallback: DISABLED" in b
    assert "Network-required genomic operations: DISABLED" in b


def test_the_banner_does_not_say_yes_when_it_is_not() -> None:
    b = _ev(model="gpt-oss:120b-cloud").banner
    assert "Local inference only: NO" in b
    assert "Cloud fallback: DISABLED" not in b
