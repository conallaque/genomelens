# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""THE LOCAL-ONLY INFERENCE GATE (closure pass 2026-09-28; any local model, 2026-10-04).

The project's rule: no genome, variant, phenotype or laboratory value, no
interpreted finding and no report content may reach any external AI API or
cloud model -- in ANY execution mode, public-benchmark runs included.

WHAT CHANGED ON 2026-10-04, AND WHAT DID NOT. The rule did not change. The
mechanism did. The gate used to hold ONE allowlisted model pinned by its
weights digest, so a perfectly local model the author had installed was refused
because of its name. It now accepts any model the local Ollama daemon itself
reports as installed on this machine, and verifies that fact on every call. The
allowlist was never what made a call local; the daemon's record of the model
was, and that check is unchanged and still required.

AN OLLAMA MODEL NAME ALONE DOES NOT ESTABLISH LOCAL EXECUTION. A local Ollama
daemon forwards a `*-cloud` model to ollama.com through the same localhost API,
and a local alias of a cloud model (`ollama cp`, or a Modelfile `FROM
...-cloud`) carries no "cloud" in its name. Names are checked for the cloud
markers, and then not trusted. The daemon says where a model runs: its tag
list marks a remote model with `remote_host` / `remote_model` and a size of a
few hundred bytes (the manifest), where local weights are gigabytes.

The gate therefore requires, for every call:
  1. the endpoint and OLLAMA_HOST / GENOMELENS_MODEL_ENDPOINT are loopback;
  2. the local daemon answers on loopback (fail closed when it cannot be asked);
  3. the model is installed in that daemon (`name` and `name:latest` are the
     same model, as Ollama treats them);
  4. the model's tag record has no remote field, the name carries no cloud
     marker, and the recorded size is that of local weights.
Any failure raises before anything is sent.

`preflight()` runs the same checks once, BEFORE any input is parsed or any batch
is built, and turns a failure into one error that says what to do. The
per-call gate stays in place behind it: preflight is where an operator finds
out, the transport check is where it is prevented.

A SECOND BACKEND (2026-11-22, decided by the coordinator on the project's
delegation): a server on this machine that speaks the OpenAI chat API, chosen
with `GENOMELENS_MODEL_BACKEND=openai-compatible` and `GENOMELENS_MODEL_ENDPOINT`
(a loopback address). A loopback address proves nothing on its own: a proxy on
localhost can forward to a cloud service, and such servers keep no record like
the Ollama daemon's `remote_host`. So `verify_openai_compatible` accepts a server
only when it names, through its own API, a weights file or folder that exists on
this machine and holds at least `MIN_LOCAL_BYTES`:
  - llama.cpp's server: `GET /props` -> `model_path`;
  - vLLM: `GET /v1/models` -> the served model's `root`.
Anything else fails closed: LM Studio and any other server that names no path, a
proxy, a name that is not a path here (a vLLM model started from a hub name),
and a file too small to be weights.

THE --rpc GAP. A llama.cpp server started with `--rpc` sends layers, and with them
the prompt's activations, to other machines while naming a local `model_path`. It
is refused when the server's `/props` or the arguments of the process listening on
the endpoint's port mention RPC. When neither can be read (no `lsof`, or another
user's process), the gap remains, and the verification record says so
(`rpc_check: "not_possible"`).
"""
from __future__ import annotations

import json
import os
import subprocess
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

from core.execution_provenance import model_is_cloud

#: every call in this repository is made to this daemon (see core/privacy_mode.py)
DAEMON_URL = "http://127.0.0.1:11434"
#: local weights are tens to thousands of megabytes; a remote model's manifest is a few hundred bytes. The remote fields below are the
#: primary evidence; this floor is the second line for a record that lacks them.
MIN_LOCAL_BYTES = 100_000_000
_LOOPBACK = ("localhost", "127.0.0.1", "::1", "[::1]")
_LIST_AT_MOST = 8

#: the local-model backends; "ollama" unless GENOMELENS_MODEL_BACKEND names the other
BACKENDS = ("ollama", "openai-compatible")
#: files that hold a model's weights, counted when a served model's `root` is a folder
_WEIGHT_SUFFIXES = (".gguf", ".safetensors", ".bin", ".pt", ".pth", ".ggml")


class NonLocalInference(RuntimeError):
    """A proposed inference call could leave this machine; nothing was sent. `reason` is the message without that closing clause."""

    def __init__(self, reason: str):
        self.reason = reason
        super().__init__(f"{reason}; nothing was sent")


class LocalModelUnavailable(NonLocalInference):
    """The local daemon or the requested model cannot be used. Raised by `preflight`, before anything is processed; the message is
    complete as given (it says what to do), so nothing is appended to it."""

    def __init__(self, message: str):
        self.reason = message
        RuntimeError.__init__(self, message)


def _host(url: str) -> str:
    u = urllib.parse.urlparse(url if "//" in url else "http://" + url)
    return (u.hostname or "").lower()


def check_endpoint(endpoint: str | None) -> None:
    for name, val in (("endpoint", endpoint),
                      ("OLLAMA_HOST", os.environ.get("OLLAMA_HOST")),
                      ("GENOMELENS_MODEL_ENDPOINT", os.environ.get("GENOMELENS_MODEL_ENDPOINT"))):
        if val and _host(val) not in _LOOPBACK:
            raise NonLocalInference(f"{name} {val!r} is not a loopback address")


def daemon_tags(timeout: float = 5.0) -> list[dict]:
    with urllib.request.urlopen(f"{DAEMON_URL}/api/tags", timeout=timeout) as r:
        return json.load(r).get("models") or []


def canonical_name(name: str | None) -> str:
    """Ollama's own equivalence: `name` and `name:latest` are one model. Case is not significant."""
    n = str(name or "").strip().lower()
    return n if ":" in n.rsplit("/", 1)[-1] else n + ":latest"


def _record_for(name: str, tags: list[dict]) -> dict | None:
    want = canonical_name(name)
    return next((t for t in tags if canonical_name(t.get("name")) == want or canonical_name(t.get("model")) == want), None)


def _why_not_local(rec: dict) -> str | None:
    """The reason a daemon tag record is not local weights, or None when it is."""
    if rec.get("remote_host") or rec.get("remote_model"):
        return f"served remotely by {rec.get('remote_host') or rec.get('remote_model')!r}"
    if model_is_cloud(rec.get("name")) or model_is_cloud(rec.get("model")):
        return "a cloud model by name"
    if int(rec.get("size") or 0) < MIN_LOCAL_BYTES:
        return f"{int(rec.get('size') or 0)} bytes, which is a manifest and not local weights"
    return None


def installed_local_models(tags: list[dict] | None = None) -> list[dict]:
    """Every model the daemon reports that passes the local-weights checks, largest first."""
    tags = daemon_tags() if tags is None else tags
    out = []
    for t in tags:
        if _why_not_local(t) is None:
            d = t.get("details") or {}
            out.append({"model": t.get("name") or t.get("model"), "size": int(t.get("size") or 0), "digest": str(t.get("digest") or ""),
                        "parameter_size": d.get("parameter_size"), "quantization": d.get("quantization_level")})
    return sorted(out, key=lambda m: -m["size"])


def verify_local_model(model: str | None, *, tags: list[dict] | None = None) -> dict:
    """The daemon's own record of `model`, verified local; raises otherwise. Any installed local model passes."""
    name = str(model or "").strip()
    if not name:
        raise NonLocalInference("no model name was given, so it cannot be checked")
    if model_is_cloud(name):
        raise NonLocalInference(f"model {name!r} is a cloud model by name and is never used")
    try:
        tags = daemon_tags() if tags is None else tags
    except OSError as e:
        raise NonLocalInference(f"the local daemon could not confirm {name!r} is local ({e})") from e
    rec = _record_for(name, tags)
    if rec is None:
        raise NonLocalInference(f"model {name!r} is not installed in the local Ollama daemon")
    why = _why_not_local(rec)
    if why:
        raise NonLocalInference(f"model {name!r} is {why}; only weights installed on this machine are allowed")
    d = rec.get("details") or {}
    return {"model": rec.get("name") or name, "digest": str(rec.get("digest") or ""), "size": int(rec["size"]),
            "quantization": d.get("quantization_level"), "parameter_size": d.get("parameter_size"), "endpoint": DAEMON_URL}


def active_backend(env: dict | None = None) -> str:
    """GENOMELENS_MODEL_BACKEND, or "ollama" when it is unset. An unknown value raises: a typo must not fall back to
    some other way of sending."""
    raw = str((os.environ if env is None else env).get("GENOMELENS_MODEL_BACKEND") or "ollama").strip().lower()
    if raw not in BACKENDS:
        raise NonLocalInference(f"GENOMELENS_MODEL_BACKEND={raw!r} is not one of {', '.join(BACKENDS)}")
    return raw


def active_endpoint(env: dict | None = None) -> str:
    """The OpenAI-compatible server's base URL from GENOMELENS_MODEL_ENDPOINT, without a trailing `/v1`. It has no
    default: that backend is used only when an operator names the server."""
    raw = str((os.environ if env is None else env).get("GENOMELENS_MODEL_ENDPOINT") or "").strip().rstrip("/")
    if not raw:
        raise NonLocalInference("GENOMELENS_MODEL_BACKEND=openai-compatible needs GENOMELENS_MODEL_ENDPOINT, the "
                                "server's loopback address (for example http://127.0.0.1:8080)")
    if "//" not in raw:
        raw = "http://" + raw
    return raw[:-3] if raw.endswith("/v1") else raw


def _fetch_json(url: str, timeout: float = 5.0) -> tuple[int, object]:
    """(HTTP status, parsed body) from a loopback server; (0, None) when nothing answers or the body is not JSON."""
    try:
        with urllib.request.urlopen(url, timeout=timeout) as r:
            return r.status, json.load(r)
    except urllib.error.HTTPError as e:
        return e.code, None
    except (OSError, ValueError):
        return 0, None


def _listener_args(endpoint: str) -> list[str] | None:
    """The command lines of the processes listening on `endpoint`'s port, or None when they cannot be read."""
    u = urllib.parse.urlparse(endpoint)
    port = u.port or (443 if u.scheme == "https" else 80)
    try:
        pids = subprocess.run(["lsof", "-nP", f"-iTCP:{port}", "-sTCP:LISTEN", "-t"], capture_output=True,
                              text=True, timeout=5).stdout.split()
        if not pids:
            return None
        return [subprocess.run(["ps", "-o", "command=", "-p", pid], capture_output=True, text=True,
                               timeout=5).stdout.strip() for pid in pids]
    except (OSError, subprocess.SubprocessError):
        return None


def _mentions_rpc(obj) -> bool:
    """True when a `/props` body carries a non-empty field whose name mentions RPC (the servers it offloads to)."""
    if isinstance(obj, dict):
        return any(("rpc" in str(k).lower() and bool(v)) or _mentions_rpc(v) for k, v in obj.items())
    if isinstance(obj, list):
        return any(_mentions_rpc(v) for v in obj)
    return False


def _weights_bytes(path: Path) -> int:
    """The bytes of weights at `path`: the file's size, or for a folder the sum of its weight files."""
    if path.is_file():
        return path.stat().st_size
    if path.is_dir():
        return sum(f.stat().st_size for f in path.rglob("*") if f.is_file() and f.suffix.lower() in _WEIGHT_SUFFIXES)
    return 0


def verify_openai_compatible(model: str | None, endpoint: str | None = None, *, fetch=None,
                             listener_args=None) -> dict:
    """The server at `endpoint` runs local weights for `model`, as the module docstring defines it; raises otherwise.

    `fetch` (url -> (status, body)) and `listener_args` (endpoint -> command lines, or None) are the two reads,
    injected in tests. Returns the verification record: the model, the backend, the endpoint, the weights path and
    size, which evidence was used, and whether the --rpc check could run."""
    name = str(model or "").strip()
    if not name:
        raise NonLocalInference("no model name was given, so it cannot be checked")
    if model_is_cloud(name):
        raise NonLocalInference(f"model {name!r} is a cloud model by name and is never used")
    base = (endpoint or active_endpoint()).rstrip("/")
    base = base[:-3] if base.endswith("/v1") else base
    check_endpoint(base)
    fetch = fetch or _fetch_json
    status, props = fetch(f"{base}/props")
    if status == 200 and isinstance(props, dict) and props.get("model_path"):
        if _mentions_rpc(props):
            raise NonLocalInference(f"the server at {base} offloads to other machines over RPC (its /props says so)")
        path, evidence = str(props["model_path"]), "llama.cpp /props model_path"
    else:
        status, models = fetch(f"{base}/v1/models")
        served = models.get("data") if isinstance(models, dict) else None
        if status != 200 or not isinstance(served, list):
            raise NonLocalInference(f"the server at {base} answers neither /props nor /v1/models, so nothing shows it "
                                    "runs weights on this machine")
        entry = next((d for d in served if isinstance(d, dict) and str(d.get("id", "")).strip() == name), None)
        if entry is None:
            raise NonLocalInference(f"model {name!r} is not among the models the server at {base} serves")
        if not entry.get("root"):
            raise NonLocalInference(f"the server at {base} names no weights path for {name!r} (LM Studio and proxies "
                                    "do not), so nothing shows it runs on this machine")
        path, evidence = str(entry["root"]), "vLLM /v1/models root"
    weights = Path(path).expanduser()
    size = _weights_bytes(weights)
    if size == 0:
        raise NonLocalInference(f"the server names {path!r}, which is not weights on this machine")
    if size < MIN_LOCAL_BYTES:
        raise NonLocalInference(f"the server names {path!r}, which holds {size} bytes: not local weights")
    args = (listener_args or _listener_args)(base)
    if args is not None and any("--rpc" in a for a in args):
        raise NonLocalInference(f"the server at {base} was started with --rpc, which offloads to other machines")
    return {"model": name, "backend": "openai-compatible", "endpoint": base, "weights_path": str(weights),
            "size": size, "evidence": evidence, "rpc_check": "not_possible" if args is None else "checked",
            "digest": "", "parameter_size": None, "quantization": None}


def enforce_local(model: str | None, endpoint: str | None = None, *, tags: list[dict] | None = None) -> dict:
    """The per-call locality check for the active backend (`active_backend`): the Ollama daemon's record, or the
    OpenAI-compatible server's evidence. The Ollama daemon's address is never taken for the other backend's server."""
    if active_backend() == "openai-compatible":
        return verify_openai_compatible(model, None if (not endpoint or "11434" in str(endpoint)) else endpoint)
    check_endpoint(endpoint)
    return verify_local_model(model, tags=tags)


def _installed_hint(tags: list[dict]) -> str:
    names = [m["model"] for m in installed_local_models(tags)]
    if not names:
        return "No local model is installed; install one with `ollama pull <name>`."
    shown = ", ".join(names[:_LIST_AT_MOST]) + (f" and {len(names) - _LIST_AT_MOST} more" if len(names) > _LIST_AT_MOST else "")
    return f"Installed local models: {shown}. Choose one with --model."


def preflight(model: str | None, endpoint: str | None = None, *, tags: list[dict] | None = None) -> dict:
    """Validate the loopback endpoint, the daemon and the model BEFORE any input is parsed. One error, saying what to do.

    Returns the verification record (model, digest, size, quantization) so a run can log which local weights it used.
    With the OpenAI-compatible backend it is `verify_openai_compatible`'s record.
    """
    try:
        backend = active_backend()
    except NonLocalInference as e:
        raise LocalModelUnavailable(f"Local model check failed: {e.reason}. The run was stopped before any input was "
                                    "read and nothing was sent.") from e
    if backend == "openai-compatible":
        try:
            return verify_openai_compatible(model, endpoint)
        except NonLocalInference as e:
            raise LocalModelUnavailable(f"Local model check failed: {e.reason}. Start the server on this machine with "
                                        "local weights, unset GENOMELENS_MODEL_BACKEND to use Ollama, or run with "
                                        "--no-ai. The run was stopped before any input was read and nothing was "
                                        "sent.") from e
    name = str(model or "").strip()
    try:
        check_endpoint(endpoint)
    except NonLocalInference as e:
        raise LocalModelUnavailable(f"Local model check failed: {e.reason}. Point inference at the local Ollama daemon, or run with "
                                    "--no-ai. The run was stopped before any input was read and nothing was sent.") from e
    try:
        tags = daemon_tags() if tags is None else tags
    except OSError as e:
        raise LocalModelUnavailable(f"Local model check failed: the Ollama daemon is not answering at {DAEMON_URL} ({e}). Start it (open "
                                    "the Ollama app, or run `ollama serve`) and try again, or run with --no-ai. The run was stopped "
                                    "before any input was read.") from e
    try:
        return verify_local_model(name, tags=tags)
    except NonLocalInference as e:
        raise LocalModelUnavailable(f"Local model check failed: {e.reason}. {_installed_hint(tags)} The run was stopped before any input "
                                    "was read and nothing was sent.") from e
