# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Execution mode, and what each one is allowed to do with private data.

WHY THIS EXISTS, AND WHAT IT IS NOT. `core/execution_provenance.py` already
DETECTS a cloud model and labels the run honestly -- it was written after a
benchmark report claimed "all analysis runs entirely on your local machine"
while interpretation went to `gpt-oss:120b-cloud`. Labeling was the right fix
for that defect and it is not sufficient for personal data: the pipeline
(`pipeline/stages/compare_impute.py`) calls `detect()` to RECORD the mode, and nothing refuses it. A cloud model is
currently truthfully described, then used.

THE LEAK VECTOR IS THE MODEL NAME, NOT THE URL. Every HTTP call in this
repository is hardcoded to `http://localhost:11434` -- `OLLAMA_URL` in `core/ollama.py`, the one transport the
chat mode (`tools/run/chat.py`) and the interactive Q&A (`tools/run/interactive.py`) also use since 2026-11-22,
and `generate_narrative_report` in `report/narrative.py`.
There is no remote-host configuration and no environment override. But a
local Ollama daemon FORWARDS a `*-cloud` model to Ollama's hosted service, so
`--model gpt-oss:120b-cloud` sends derived clinical findings off the machine
through a localhost URL. Auditing endpoints alone would have missed this
entirely.

    localhost endpoint + cloud model name = data leaves the machine

So enforcement keys on the model name, with the endpoint checked as well
because both must hold.

FAIL CLOSED, AND BEFORE THE FILE IS OPENED. `require_personal_local()` raises
rather than warning, and the ordering is the point: validate the environment,
THEN open private input. A check that runs after the first batch has been
sent has already leaked. `assert_private_read_allowed()` exists so a reader
can prove the ordering in a test rather than trusting a comment.

WHAT IS NOT CLAIMED. This module controls what THIS PROGRAM does. It cannot
stop an OS-level backup, an iCloud-synced folder, or another process. Paths
are reported so the operator can judge; no absolute guarantee is offered.
"""
from __future__ import annotations

import enum
import os
import socket
from dataclasses import dataclass, field
from pathlib import Path

from core.execution_provenance import model_is_cloud

ROOT = Path(__file__).resolve().parent.parent

#: Hosts a personal-mode inference endpoint may use.
LOCAL_HOSTS = frozenset({"localhost", "127.0.0.1", "::1", "0.0.0.0",
                         "[::1]", "host.docker.internal"})

#: A REFUSE-LIST, not a client list. These strings exist so that an endpoint
#: naming a hosted provider is classified non-local even if DNS resolution
#: fails or is poisoned; nothing here is ever dialed.
#:
#: Kept deliberately after being asked to "remove any path that connects to
#: Anthropic": there is no such path -- no SDK, no client, no import -- and
#: deleting these hostnames would WEAKEN the gate rather than strengthen it,
#: because `endpoint_is_local()` would then fall back to DNS alone. The
#: distinction is that a denylist entry refuses a destination; it does not
#: reach one.
REMOTE_PROVIDER_MARKERS = (
    "api.openai.com", "api.anthropic.com", "generativelanguage.googleapis",
    "openai.azure.com", "bedrock", "ollama.com", "api.together",
    "api.groq.com", "api.mistral.ai", "huggingface.co", "replicate.com",
    "api.cohere", "api.deepseek", "openrouter.ai",
)

#: Module names that would constitute a cloud-inference client. None is
#: imported or installed; `assert_no_cloud_client()` proves it at runtime and
#: a test proves it repo-wide.
FORBIDDEN_CLIENT_MODULES = ("anthropic", "openai", "google.generativeai",
                            "cohere", "replicate", "mistralai", "groq",
                            "together", "litellm", "boto3")

#: Environment variables THIS PROGRAM'S STACK ACTUALLY HONORS. Only these
#: can block, and the distinction matters more than it looks.
#:
#: The first draft of this module also blocked on `OPENAI_BASE_URL` and
#: `ANTHROPIC_BASE_URL`. Testing it on this machine immediately refused a
#: perfectly local configuration, because `ANTHROPIC_BASE_URL` happened to be
#: set in the shell -- for a client no code path in this repository has. A
#: gate that fires on irrelevant environment state is worse than no gate: it
#: teaches the operator that refusals are noise, and the next one gets
#: waved through too. So those variables moved to the reported-only list
#: below, and only genuine redirects for the Ollama stack block.
BLOCKING_REDIRECT_ENV_VARS = ("OLLAMA_HOST", "GENOMELENS_MODEL_ENDPOINT")

#: Reported, never blocking. DELIBERATELY EMPTY OF CLOUD-PROVIDER VARIABLES.
#:
#: An earlier draft listed `ANTHROPIC_BASE_URL`, `OPENAI_API_KEY` and friends
#: here so an operator would know they were in the environment. That was
#: wrong in a way worth recording: naming them implies this program might use
#: them, and it cannot -- there is no such client anywhere in the repository
#: and no such SDK installed (`test_no_cloud_sdk_is_importable_anywhere`
#: keeps it that way). A privacy report that mentions Anthropic reads as
#: though Anthropic were part of the system.
#:
#: `OLLAMA_API_KEY` stays, because the Ollama stack this program DOES use
#: would read it.
REPORTED_ENV_VARS = ("OLLAMA_API_KEY",)

#: Kept as an alias so an external caller referring to the old name still
#: gets the blocking set rather than silently getting nothing.
REDIRECT_ENV_VARS = BLOCKING_REDIRECT_ENV_VARS
CREDENTIAL_ENV_VARS = REPORTED_ENV_VARS


class ExecutionMode(enum.Enum):
    """Who the data belongs to, which decides what may touch it."""

    PERSONAL_LOCAL = "personal_local"
    """The operator's own genome, labs, medications, diagnoses. Local
    inference only; no remote anything. The public-benchmark cloud
    exception does NOT apply here."""

    PUBLIC_BENCHMARK = "public_benchmark"
    """An operator-attested public benchmark fixture. Still not a license
    to upload: the attestation covers the data's public status, not the
    operator's consent to transmit it."""

    SYNTHETIC_TEST = "synthetic_test"
    """Fabricated fixtures. No privacy constraint, because there is no
    subject."""

    @classmethod
    def parse(cls, value) -> ExecutionMode:
        if isinstance(value, cls):
            return value
        raw = str(value or "").strip().lower().replace("-", "_")
        for m in cls:
            if raw == m.value:
                return m
        raise ValueError(
            f"unknown execution mode {value!r}; expected one of "
            f"{[m.value for m in cls]}")

    @property
    def handles_private_data(self) -> bool:
        return self is ExecutionMode.PERSONAL_LOCAL

    @property
    def requires_local_inference(self) -> bool:
        """Personal data only. A benchmark run may legitimately use a cloud
        model, and this is exactly the exception §2 says must not extend to
        personal mode."""
        return self is ExecutionMode.PERSONAL_LOCAL


class PrivacyViolation(RuntimeError):
    """Raised instead of warning. Never caught-and-continued internally."""


def assert_no_cloud_client() -> tuple[str, ...]:
    """Refuse if a cloud-inference SDK has been imported into this process.

    The positive form of the rule. A denylist of hostnames can only refuse a
    destination someone tried to reach; this checks that the machinery for
    reaching one is not present at all. Returns the (empty) list of offenders
    so a caller can report it.
    """
    import sys
    present = tuple(m for m in FORBIDDEN_CLIENT_MODULES
                    if m in sys.modules)
    if present:
        raise PrivacyViolation(
            f"a cloud-inference client is loaded in this process: "
            f"{list(present)}. PERSONAL_LOCAL refuses to proceed; the "
            f"private input has NOT been opened.")
    return present


def _host_of(url: str) -> str:
    from urllib.parse import urlparse
    try:
        return (urlparse(url).hostname or "").lower()
    except ValueError:
        return ""


def endpoint_is_local(url: str | None) -> bool:
    """True only for a loopback host. An unparseable URL is NOT local.

    Deliberately conservative: the failure mode of guessing "probably fine"
    is a genome leaving the machine.
    """
    if not url:
        return False
    host = _host_of(url)
    if not host:
        return False
    if host in LOCAL_HOSTS:
        return True
    if any(mark in url.lower() for mark in REMOTE_PROVIDER_MARKERS):
        return False
    # A bare hostname that resolves off-box is not local.
    try:
        return socket.gethostbyname(host).startswith("127.")
    except (OSError, UnicodeError):
        return False


@dataclass(frozen=True)
class PrivacyFinding:
    """One reason a mode's requirements are not met."""

    check: str
    ok: bool
    detail: str
    blocker: bool = True

    def as_dict(self) -> dict:
        return {"check": self.check, "ok": self.ok, "detail": self.detail,
                "blocker": self.blocker}


@dataclass(frozen=True)
class PrivacyDecision:
    """The verdict. `allowed` is derived from the findings, not asserted."""

    mode: ExecutionMode
    model: str | None
    endpoint: str | None
    findings: tuple[PrivacyFinding, ...] = field(default_factory=tuple)
    #: which local backend would serve the call (`core.local_model_gate.active_backend`)
    backend: str = "ollama"

    @property
    def blockers(self) -> tuple[PrivacyFinding, ...]:
        return tuple(f for f in self.findings if f.blocker and not f.ok)

    @property
    def allowed(self) -> bool:
        return not self.blockers

    @property
    def local_or_remote(self) -> str:
        if not self.mode.requires_local_inference:
            return "not_enforced"
        return "local" if self.allowed else "remote_or_unverified"

    def as_dict(self) -> dict:
        """The §6 record. Model identity and classification, never content."""
        return {
            "execution_mode": self.mode.value,
            "model_name": self.model,
            "model_backend": self.backend if self.endpoint else "none",
            "local_or_remote": self.local_or_remote,
            "endpoint_classification": (
                "loopback" if endpoint_is_local(self.endpoint)
                else "non_loopback_or_unset"),
            "inference_allowed": self.allowed,
            "blockers": [f.as_dict() for f in self.blockers],
            "checks": [f.as_dict() for f in self.findings],
            "claim_boundary": (
                "Describes what this program does. It cannot control an "
                "OS-level backup, a cloud-synced folder, or another "
                "process, and claims no guarantee about them."),
        }

    @property
    def banner(self) -> str:
        """§27. Printed immediately before a personal run."""
        loc = "YES" if self.local_or_remote == "local" else "NO"
        return (
            "PERSONAL LOCAL MODE\n"
            f"Local inference only: {loc}\n"
            f"Cloud fallback: {'DISABLED' if self.allowed else 'NOT VERIFIED'}\n"
            "Network-required genomic operations: DISABLED\n"
            f"Model: {self.model or '(deterministic only)'}\n"
            f"Endpoint: {self.endpoint or '(none)'}")


def evaluate(mode, *, model: str | None = None,
             endpoint: str | None = None,
             env: dict | None = None) -> PrivacyDecision:
    """Check a proposed configuration. Pure: reads no private file."""
    m = ExecutionMode.parse(mode)
    e = dict(os.environ if env is None else env)
    out: list[PrivacyFinding] = []

    if not m.requires_local_inference:
        out.append(PrivacyFinding(
            "local_inference_required", True,
            f"{m.value} does not enforce local inference", blocker=False))
        return PrivacyDecision(m, model, endpoint, tuple(out))

    # ── the model name: the actual leak vector ──────────────────────────
    cloud = model_is_cloud(model)
    out.append(PrivacyFinding(
        "model_is_local", not cloud,
        (f"{model!r} is a cloud-proxied model: a local Ollama daemon "
         f"forwards it to a hosted service, so derived clinical findings "
         f"would leave the machine through a localhost URL"
         if cloud else f"{model!r} carries no cloud marker")))

    if model is not None and str(model).strip() == "":
        out.append(PrivacyFinding(
            "model_name_stated", False,
            "an empty model name cannot be checked; pass a name or run "
            "deterministic-only"))

    # ── the backend: Ollama, or an OpenAI-compatible server on this machine ──
    from core.local_model_gate import NonLocalInference, active_backend
    try:
        backend = active_backend(e)
    except NonLocalInference as exc:
        backend = "unknown"
        out.append(PrivacyFinding("model_backend_known", False, exc.reason))

    # ── the endpoint ────────────────────────────────────────────────────
    if endpoint is not None:
        local_ep = endpoint_is_local(endpoint)
        out.append(PrivacyFinding(
            "endpoint_is_loopback", local_ep,
            f"{endpoint!r} is "
            f"{'loopback' if local_ep else 'NOT a loopback address'}"))

    # ── environment redirection that this stack honors ────────────────
    for var in BLOCKING_REDIRECT_ENV_VARS:
        val = e.get(var, "").strip()
        if not val:
            continue
        ok = endpoint_is_local(val if "://" in val else f"http://{val}")
        out.append(PrivacyFinding(
            f"env_{var}", ok,
            f"{var}={val!r} would redirect inference "
            f"{'to loopback (allowed)' if ok else 'OFF THIS MACHINE'}"))

    # ── reported, never blocking ───────────────────────────────────────
    for var in REPORTED_ENV_VARS:
        if e.get(var):
            out.append(PrivacyFinding(
                f"env_present_{var}", True,
                f"{var} is set. No code path in this repository reads it, "
                f"so it cannot route a genome from here -- reported so the "
                f"operator knows it is in the environment.",
                blocker=False))

    return PrivacyDecision(m, model, endpoint, tuple(out), backend=backend)


def require_personal_local(model: str | None = None, *,
                           endpoint: str | None = None,
                           env: dict | None = None) -> PrivacyDecision:
    """Fail closed. Raises `PrivacyViolation` rather than warning.

    There is deliberately no `force=` or `allow_remote=` parameter: a caller
    who could override this would override it, which is how a privacy gate
    becomes a comment.
    """
    assert_no_cloud_client()
    d = evaluate(ExecutionMode.PERSONAL_LOCAL, model=model,
                 endpoint=endpoint, env=env)
    if not d.allowed:
        raise PrivacyViolation(
            "PERSONAL_LOCAL refuses this configuration; the private input "
            "has NOT been opened.\n" + "\n".join(
                f"  - {f.check}: {f.detail}" for f in d.blockers))
    return d


def assert_private_read_allowed(decision: PrivacyDecision | None) -> None:
    """Call immediately before opening a private file.

    Exists so the ORDERING is checkable. A privacy gate that runs after the
    first batch has been sent has already leaked, and a comment saying
    "validated above" is not a proof. `None` is refused rather than treated
    as "no mode selected, probably fine".
    """
    if decision is None:
        raise PrivacyViolation(
            "no privacy decision was made before opening private input; "
            "call require_personal_local() first")
    if decision.mode.handles_private_data and not decision.allowed:
        raise PrivacyViolation(
            "privacy validation did not pass; refusing to open private "
            "input:\n" + "\n".join(f"  - {f.check}: {f.detail}"
                                   for f in decision.blockers))

# ── the process-wide active mode ────────────────────────────────────────────
#
# DEFAULTS TO PERSONAL_LOCAL, deliberately. An operator who forgets to pass a
# mode gets the protective one; a benchmark or synthetic run must opt OUT in
# writing. The reverse default would mean the only unprotected configuration
# is the one you reach by forgetting.
_ACTIVE_MODE: ExecutionMode = ExecutionMode.PERSONAL_LOCAL


def active_mode() -> ExecutionMode:
    return _ACTIVE_MODE


def set_active_mode(mode) -> ExecutionMode:
    """Declare what this process is handling. Called by the CLI/preflight."""
    global _ACTIVE_MODE
    _ACTIVE_MODE = ExecutionMode.parse(mode)
    return _ACTIVE_MODE


def enforce_inference_allowed(model: str | None, endpoint: str | None = None,
                              *, mode=None) -> None:
    """The TRANSPORT-LAYER gate. Called from the one local-model transport in `core/ollama.py`.

    Preflight is where an operator finds out; this is where it is actually
    prevented. Every model call in the repository funnels through that
    transport -- `call_ollama` for interpretation (`interpret/transport.py::make_model_call`
    delegates to it), `stream_chat` for the chat mode and `chat` for the
    interactive Q&A -- except `report/narrative.py`, which posts to the same
    localhost endpoint itself and calls this too. So one check here cannot be
    bypassed by a caller who forgot to run preflight.
    """
    m = ExecutionMode.parse(mode) if mode is not None else active_mode()
    # LOCAL ONLY IN EVERY MODE (closure pass, 2026-09-28): the project's rule
    # has no public-benchmark exception; the model must be weights the local
    # daemon itself reports as installed here (any such model, 2026-10-04), on
    # a loopback endpoint
    from core.local_model_gate import NonLocalInference, enforce_local
    try:
        enforce_local(model, endpoint)
    except NonLocalInference as e:
        raise PrivacyViolation(f"{m.value} refuses this inference call; nothing was sent.\n  - {e}") from e
    if not m.requires_local_inference:
        return
    d = evaluate(m, model=model, endpoint=endpoint)
    if not d.allowed:
        raise PrivacyViolation(
            f"{m.value} refuses this inference call; nothing was sent.\n"
            + "\n".join(f"  - {f.check}: {f.detail}" for f in d.blockers))

# ── the personal-mode model default ─────────────────────────────────────────
#
# CHOSEN ON MEASURED BEHAVIOR, not preference, and re-chosen on 2026-11-24 (D22).
#
# FIRST CHOICE (earlier): `gpt-oss:20b`, because it was the largest installed model that answered correctly (correct JSON in 3.0 s at num_predict>=512; EMPTY at 64, a reasoning
# model spends its budget on thinking tokens before emitting content). `llama3.2:3b` (correct JSON in 1.7 s) was set aside as faster and much smaller, "the wrong trade for clinical
# interpretation". That test asked whether a model ANSWERS, not whether its answers keep the program's contract.
#
# THE BOARD (D13) AND THE HELD-OUT SET (D22) ask that: each batch is sent five times through the production prompt and model call, and the texts are held to the truth envelope
# (no absence or presence claim without authority, no stretched absence). On the first set `gpt-oss:20b` had 4 violations in 40 interpretations (10%) and on a set written after the
# prompts were tuned, 5 in 60 (8%): "usable with review", never "recommended". `llama3.2:3b` is the ONE installed model recommended on BOTH sets (1 violation in 40 and 1 in 57,
# coverage 93% to 98%, 2 to 3 seconds a finding, 2.0 GB). `mistral-small:latest`, the first set's best, fell to "usable with review" on the held-out set (13% violations).
# `docs/evidence/LOCAL-MODEL-BOARD.md` and `LOCAL-MODEL-HELDOUT.md` hold the numbers, and a test requires the default to be a model the held-out comparison says holds.
#
# DECIDED by the coordinator's instruction on the project's delegation (2026-11-24): pick the board's recommended default by his rules (local, measured, no cloud). THE TRADE, said plainly:
# the board measures whether a text keeps the contract, not whether its prose is good, and a 3-billion-parameter model may write plainer prose than a 20-billion one. A different model is
# one `--model` argument away, and reversing this is this constant and one test. The empty-output floor below still applies to a reasoning model chosen by hand.
PERSONAL_DEFAULT_MODEL = "llama3.2:3b"

#: Benchmark and developer runs keep their own default; this is not a global
#: change.
BENCHMARK_DEFAULT_MODEL = "gpt-oss:20b"

#: Output-token floor for personal interpretation. Below this, a reasoning
#: model can return an empty string that looks like a transport failure.
MIN_PERSONAL_NUM_PREDICT = 1024


def default_model_for(mode) -> str:
    m = ExecutionMode.parse(mode)
    return (PERSONAL_DEFAULT_MODEL if m is ExecutionMode.PERSONAL_LOCAL
            else BENCHMARK_DEFAULT_MODEL)


def enforce_output_budget(num_predict: int, *, mode=None) -> int:
    """Raise the budget to the personal floor rather than failing.

    Clamping up is right here and refusing would be wrong: a small budget
    is not a privacy problem, it is a correctness one, and silently
    returning an empty interpretation is the failure this prevents.
    """
    m = ExecutionMode.parse(mode) if mode is not None else active_mode()
    if m is not ExecutionMode.PERSONAL_LOCAL:
        return int(num_predict)
    return max(int(num_predict or 0), MIN_PERSONAL_NUM_PREDICT)
