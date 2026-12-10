# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A local web page for a run: drop the files, fill in the details, run the analysis, open the reports.

    python genomelens.py web [--port 8765] [--runs-dir DIR] [--no-browser]
    (the same as: python -m tools.run.web ...)

THE FORM IS THE PARSER. Every field on the page is one option of `cli.build_parser()`: its flag, choices, default
and help text are read from the parser, and the server checks a run by parsing its arguments with that same parser
before it starts. An option the page does not offer is listed in `EXCLUDED` with the reason, and a test fails when
the parser gains an option that is in neither, so the page cannot drift from the pipeline unnoticed.

A RUN IS ONE ANALYSIS IN A SUBPROCESS: the worker entry point (`serve/worker.py`, C10), which runs what
`python analyze.py ...` runs, started from this checkout with the interpreter that started the server (or, in a bundled
app, the app itself) and kept awake with `caffeinate`, as `scripts/run_personal.sh` does. One run at a time; others
wait in a queue.
The run store, the runner and the argument building are product code (`serve/runs.py`, since milestone C7), shared
with `genomelens serve`; this module is the page and its routes, and it imports those names back.
A dropped file is copied into the run's folder. A typed path is passed as it is and the file is not copied, which
suits a large BAM or FASTQ.

FIRST-RUN DATA (C10, 2026-11-24). The reference data the analysis reads (the human genome, ClinVar, AlphaMissense, gnomAD, the PGS Catalog
scores) is not part of the program; a fresh install, and the desktop app, have none of it. The page shows what is missing and what each piece
costs (`GET /api/setup`, from `serve/data_setup.py`, which opens no connection), and downloads exactly the pieces the person names, only after
the page has shown them their sizes and the person has said yes (`POST /api/setup/start`, `confirm: true`; one download at a time; it can be
stopped). The page never downloads anything on its own.

COMPARING TWO RUNS (2026-11-28). `GET /api/compare/<run>/<run>` says what differs between two finished runs of this runs folder (`serve/compare.py`): what about them can explain a
difference (the genome file, the program's build, the ClinVar release, another reference table, an option), the headline figures side by side, the findings that are new, gone or changed, and
every other field that differs, grouped. It reads the two runs' own records, writes nothing and carries no path and no file hash.

PRIVACY. The server listens on 127.0.0.1 only and answers only requests addressed to 127.0.0.1 or localhost on its
own port, so a web site that rebinds its name to this machine is refused. Every request needs the session key: the
address the server prints carries it once, the browser keeps it in a SameSite=Strict cookie, and the page also sends
it in a header with every change it makes, so another site cannot start or change a run. The page and the reports
are served with a Content-Security-Policy that allows no other origin, so nothing is loaded from the internet.
Each run is written to `<runs root>/web/<run id>/` (`run.json`, `inputs/`, `output/` with the reports and
`run.log`) with owner-only permissions. The runs root is `core.personal_run.run_root()` (`GENOMELENS_PRIVATE_RUN_DIR`,
else `private_runs/` in this checkout), and the server refuses one that is cloud-synced or that git would not ignore.
"""
from __future__ import annotations

import argparse
import hashlib
import http.cookies
import http.server
import json
import mimetypes
import os
import re
import secrets
import shutil
import sys
import urllib.parse
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:                                   # run by file path: put the repository on the path
    sys.path.insert(0, str(ROOT))

# The run store, the runner and the argument building live in the product (`serve/runs.py`, milestone C7). The page
# uses them from here, and `__all__` (at the end) re-exports them for the tests and tools that read `web.<name>`.
from serve import data_setup  # noqa: E402
from serve.compare import compare_runs  # noqa: E402
from serve.runs import (  # noqa: E402
    COMPANION,
    COVERED_BY,
    EXCLUDED,
    FILE_ROLES,
    SECTIONS,
    InputError,
    Runner,
    RunStore,
    ServerBusy,
    UnsafeRunRoot,
    _code_version,
    _ignored_by_git,
    _now,
    build_argv,
    check_argv,
    compare_warnings,
    display_command,
    field_kind,
    form_dests,
    main_input_name,
    parser_actions,
    runs_root,
    safe_name,
    stage_of,
    suggest_role,
)

HOST = "127.0.0.1"
DEFAULT_PORT = 8765
TOKEN_HEADER = "X-GenomeLens-Token"
COOKIE = "genomelens_web"
TEST_GENOME = ROOT / "data" / "test_genome.txt"



_CHUNK = 1 << 20
_SPACE_MARGIN = 1 << 30                                         # keep 1 GB free beyond an upload






# ── the form, read from the parser ───────────────────────────────────────────





def form_schema() -> list[dict]:
    """The sections and fields of the form, with each field's flag, kind, choices, default and help from the parser."""
    actions = parser_actions()
    sections = []
    for title, fields in SECTIONS:
        rows = []
        for dest, label in fields:
            acts = actions[dest]
            kind = "model" if dest == "model" else field_kind(acts)
            flag = "--no-emergency-card" if kind == "toggle" else acts[0].option_strings[0]
            rows.append({"dest": dest, "label": label, "kind": kind, "flag": flag,
                         "choices": list(acts[0].choices or []), "default": acts[0].default,
                         "help": " ".join(a.help or "" for a in acts if a.help and a.help != argparse.SUPPRESS)})
        sections.append({"title": title, "fields": rows})
    return sections






# ── arguments ────────────────────────────────────────────────────────────────

















# ── where runs are kept ─────────────────────────────────────────────────────













# ── one run at a time ────────────────────────────────────────────────────────





# ── what the page asks for ───────────────────────────────────────────────────

def local_models() -> tuple[list[dict], str]:
    """The models installed in the local Ollama daemon (127.0.0.1), cloud models excluded by the pipeline's own gate."""
    from core import local_model_gate
    try:
        return local_model_gate.installed_local_models(), ""
    except (OSError, ValueError) as e:
        return [], (f"The local Ollama daemon is not answering ({e}). Runs without AI work; for AI, open the Ollama "
                    "app and reload this page.")


def imputation_status() -> dict:
    from core.imputation import imputation_available
    ok, why = imputation_available()
    return {"available": bool(ok), "reason": "" if ok else str(why)}


def options_payload(store: RunStore) -> dict:
    import cli
    models, models_note = local_models()
    actions = parser_actions()
    roles = [{"role": r, "label": label, "flag": "(the main input)" if r == "dna_file" else actions[r][0].option_strings[0]}
             for r, label in FILE_ROLES.items()]
    roles.append({"role": COMPANION, "label": "Kept beside its file (an index, or an earlier run's variant_watch.json)",
                  "flag": "(no option)"})
    return {"sections": form_schema(), "roles": roles, "models": models, "models_note": models_note,
            "default_model": cli.DEFAULT_OLLAMA_MODEL, "runs_root": str(store.web), "excluded": EXCLUDED,
            "test_genome": str(TEST_GENOME) if TEST_GENOME.is_file() else "", "imputation": imputation_status(),
            "code_version": store.version, "home": str(Path.home())}


def run_payload(store: RunStore, run_id: str) -> dict:
    run = store.read(run_id)
    return {**run, "outputs": store.outputs(run_id), "log": store.log_tail(run_id)}




def run_summary(run: dict) -> dict:
    genome = main_input_name(run.get("inputs", {}))
    return {"id": run["id"], "state": run.get("state"), "created": run.get("created"), "started": run.get("started"),
            "finished": run.get("finished"), "exit_code": run.get("exit_code"), "genome": genome, "again_of": run.get("again_of")}


# ── HTTP ─────────────────────────────────────────────────────────────────────

#: A short page for a browser that reaches the server without what it needs (its key, the right address, a file).
_NOTICE = """<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1"><title>GenomeLens</title><style>
body { margin: 0; min-height: 100vh; display: grid; place-items: center; background: #f4f6fa; color: #172033;
  font: 15px/1.55 -apple-system, BlinkMacSystemFont, "Segoe UI", Helvetica, Arial, sans-serif; }
main { max-width: 470px; margin: 24px; padding: 28px 30px; background: #fff; border: 1px solid #e2e7ef;
  border-radius: 16px; box-shadow: 0 10px 30px rgba(16, 24, 40, .07); }
h1 { font-size: 18px; margin: 0 0 8px; } p { margin: 0; color: #586377; }
code { font: 13px ui-monospace, Menlo, monospace; background: #edf1f7; padding: 1px 6px; border-radius: 5px; }
@media (prefers-color-scheme: dark) { body { background: #0d1117; color: #e6ecf3; }
  main { background: #161b24; border-color: #283140; box-shadow: none; } p { color: #9aa6b6; } code { background: #222b38; } }
</style></head><body><main><h1>__TITLE__</h1><p>__MESSAGE__</p></main></body></html>"""
_NEEDS_KEY = ("This page needs its key", "Open the address printed in the terminal where you started "
              "<code>python genomelens.py web</code>. It carries the key once; after that this browser remembers it.")
_WRONG_HOST = ("Wrong address", "This page answers only at <code>http://127.0.0.1</code> on its own port.")


def _csp(nonce: str | None) -> str:
    """No other origin, ever. The page runs only its own nonce-tagged script; a report may run its inline script."""
    if nonce:
        return (f"default-src 'none'; script-src 'nonce-{nonce}'; style-src 'nonce-{nonce}'; connect-src 'self'; "
                "img-src 'self' data:; base-uri 'none'; form-action 'none'; frame-ancestors 'none'")
    return ("default-src 'none'; script-src 'self' 'unsafe-inline'; style-src 'self' 'unsafe-inline'; "
            "img-src 'self' data: blob:; font-src 'self' data:; connect-src 'none'; base-uri 'none'; "
            "form-action 'none'; frame-ancestors 'none'")


class Handler(http.server.BaseHTTPRequestHandler):
    server_version = "GenomeLensLocal"
    sys_version = ""
    store: RunStore
    runner: Runner
    setup_job: data_setup.SetupJob
    port: int

    # ── checks every request passes ──
    def _allowed_hosts(self) -> set[str]:
        return {f"127.0.0.1:{self.port}", f"localhost:{self.port}"}

    def _cookie_token(self) -> str:
        jar = http.cookies.SimpleCookie()
        try:
            jar.load(self.headers.get("Cookie") or "")
        except http.cookies.CookieError:
            return ""
        return jar[COOKIE].value if COOKIE in jar else ""

    def _token_ok(self, given: str) -> bool:
        return bool(given) and secrets.compare_digest(given.encode(), self.store.token.encode())

    def _gate(self, *, api: bool, changes: bool) -> bool:
        """Host, key and (for a change) origin. Sends the refusal and returns False when the request fails one."""
        if (self.headers.get("Host") or "") not in self._allowed_hosts():
            self._refuse(403, _WRONG_HOST, api)
            return False
        origin = self.headers.get("Origin")
        if changes and origin and origin not in {f"http://{h}" for h in self._allowed_hosts()}:
            self._text(403, "Refused: the request came from another site.")
            return False
        key = self.headers.get(TOKEN_HEADER, "") if api else self._cookie_token()
        if not self._token_ok(key):
            self._refuse(401, _NEEDS_KEY, api)
            return False
        return True

    def _refuse(self, code: int, notice: tuple[str, str], api: bool) -> None:
        """A refusal as plain text for the page's script, or as a short page for a person at the browser."""
        if api:
            return self._text(code, re.sub(r"<[^>]+>", "", f"{notice[0]}. {notice[1]}"))
        body = _NOTICE.replace("__TITLE__", notice[0]).replace("__MESSAGE__", notice[1]).encode()
        self._drain()
        self._headers(code, "text/html; charset=utf-8", len(body))
        self.wfile.write(body)

    # ── responses ──
    def _headers(self, code: int, ctype: str, length: int, extra: dict | None = None) -> None:
        self.send_response(code)
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Length", str(length))
        for k, v in {"Cache-Control": "no-store", "X-Content-Type-Options": "nosniff", "Referrer-Policy": "no-referrer",
                     "Cross-Origin-Resource-Policy": "same-origin", "Cross-Origin-Opener-Policy": "same-origin",
                     "Content-Security-Policy": _csp(None), **(extra or {})}.items():
            self.send_header(k, v)
        self.end_headers()

    def _text(self, code: int, message: str) -> None:
        body = message.encode()
        self._drain()
        self._headers(code, "text/plain; charset=utf-8", len(body))
        self.wfile.write(body)

    def _json(self, code: int, payload) -> None:
        body = json.dumps(payload).encode()
        self._drain()
        self._headers(code, "application/json", len(body))
        self.wfile.write(body)

    def _drain(self, limit: int = 16 << 20) -> None:
        """Read what is left of a request body (up to `limit`), so a refusal reaches the browser as a reply."""
        left = int(self.headers.get("Content-Length") or 0) - getattr(self, "_consumed", 0)
        while left > 0 and limit > 0:
            chunk = self.rfile.read(min(_CHUNK, left, limit))
            if not chunk:
                break
            left -= len(chunk)
            limit -= len(chunk)
        self._consumed = int(self.headers.get("Content-Length") or 0)

    def _body(self) -> dict:
        length = int(self.headers.get("Content-Length") or 0)
        if length > 1 << 20:
            raise InputError("The request is too large.")
        raw = self.rfile.read(length) if length else b"{}"
        self._consumed = length
        try:
            data = json.loads(raw or b"{}")
        except ValueError as e:
            raise InputError(f"The request is not JSON: {e}") from e
        if not isinstance(data, dict):
            raise InputError("The request must be a JSON object.")
        return data

    def log_message(self, fmt: str, *args) -> None:
        """One short line per request, without the query string (it can hold a file name)."""
        path = (getattr(self, "path", "") or "").split("?", 1)[0]
        sys.stderr.write(f"  {getattr(self, 'command', '') or ''} {path} -> {args[1] if len(args) > 1 else ''}\n")

    # ── routes ──
    def do_GET(self) -> None:
        url = urllib.parse.urlsplit(self.path)
        if url.path == "/":
            return self._page(urllib.parse.parse_qs(url.query).get("t", [""])[0])
        if url.path == "/favicon.ico":                          # the page carries its own icon; this ends the request
            return self._headers(204, "image/x-icon", 0)
        if url.path.startswith("/api/"):
            if self._gate(api=True, changes=False):
                self._dispatch(lambda: self._get_api(url.path))
            return
        if url.path.startswith("/runs/") and self._gate(api=False, changes=False):
            return self._output_file(url.path)
        if not url.path.startswith("/runs/"):
            self._refuse(404, ("Not found", "There is nothing at this address."), api=False)

    def do_POST(self) -> None:
        url = urllib.parse.urlsplit(self.path)
        if self._gate(api=True, changes=True):
            self._dispatch(lambda: self._post_api(url.path))

    def do_PUT(self) -> None:
        url = urllib.parse.urlsplit(self.path)
        if self._gate(api=True, changes=True):
            self._dispatch(lambda: self._upload(url.path, urllib.parse.parse_qs(url.query).get("name", [""])[0]))

    def do_DELETE(self) -> None:
        url = urllib.parse.urlsplit(self.path)
        m = re.fullmatch(r"/api/runs/([^/]+)/inputs", url.path)
        if self._gate(api=True, changes=True):
            if not m:
                return self._json(404, {"error": "Not found."})
            name = urllib.parse.parse_qs(url.query).get("name", [""])[0]
            self._dispatch(lambda: (self.store.remove_input(m.group(1), name), self._json(200, {"removed": name})))

    def _dispatch(self, handler) -> None:
        try:
            handler()
        except InputError as e:
            self._json(400, {"error": str(e)})
        except KeyError:
            self._json(404, {"error": "No such run."})
        except (BrokenPipeError, ConnectionResetError):
            pass                                                # the browser went away; nothing to answer
        except Exception as e:                                  # a defect here must reach the page, not just stderr
            self._json(500, {"error": f"The server failed: {type(e).__name__}: {e}"})

    def _page(self, query_token: str) -> None:
        from tools.run.web_page import render_page
        given = query_token or self._cookie_token()
        if (self.headers.get("Host") or "") not in self._allowed_hosts():
            return self._refuse(403, _WRONG_HOST, api=False)
        if not self._token_ok(given):
            return self._refuse(401, _NEEDS_KEY, api=False)
        nonce = secrets.token_urlsafe(16)
        body = render_page(nonce=nonce, token=self.store.token).encode()
        cookie = f"{COOKIE}={self.store.token}; Path=/; HttpOnly; SameSite=Strict; Max-Age=31536000"
        self._headers(200, "text/html; charset=utf-8", len(body),
                      {"Content-Security-Policy": _csp(nonce), "Set-Cookie": cookie})
        self.wfile.write(body)

    def _get_api(self, path: str) -> None:
        if path == "/api/options":
            return self._json(200, options_payload(self.store))
        if path == "/api/setup":                                # what reference data is missing and what each piece costs; no network
            return self._json(200, {**data_setup.status(), "job": self.setup_job.snapshot()})
        if path == "/api/runs":
            return self._json(200, {"runs": [dict(run_summary(r), has_results=self.store.has_results(r["id"]))
                                             for r in self.store.all()]})
        m = re.fullmatch(r"/api/compare/([^/]+)/([^/]+)", path)     # what differs between two finished runs (serve/compare.py); read, never written
        if m:
            return self._json(200, compare_runs(self.store, m.group(1), m.group(2)))
        m = re.fullmatch(r"/api/runs/([^/]+)", path)
        if not m:
            return self._json(404, {"error": "Not found."})
        self._json(200, run_payload(self.store, m.group(1)))

    def _post_api(self, path: str) -> None:
        if path == "/api/runs":
            self._body()
            return self._json(200, self.store.create())
        if path in ("/api/setup/start", "/api/setup/cancel"):
            body = self._body()
            try:
                return self._json(200, self.setup_job.start(body.get("options"), body.get("confirm")) if path.endswith("start")
                                  else self.setup_job.cancel())
            except data_setup.SetupError as e:
                raise InputError(str(e)) from None
        if path in ("/api/setup/link", "/api/setup/unlink"):    # use reference data the person already has: only a link is made
            body = self._body()
            try:
                return self._json(200, data_setup.link_existing(body.get("folder"), body.get("confirm"), self.setup_job)
                                  if path.endswith("/link") else data_setup.unlink_existing(self.setup_job))
            except data_setup.SetupError as e:
                raise InputError(str(e)) from None
        m = re.fullmatch(r"/api/runs/([^/]+)/(paths|preview|start|cancel|again)", path)
        if not m:
            return self._json(404, {"error": "Not found."})
        run_id, action = m.groups()
        body = self._body()
        if action == "paths":
            return self._json(200, self.store.add_path(run_id, body.get("path", "")))
        if action == "again":                                   # a new draft with an earlier run's files and options (nothing is copied)
            return self._json(200, self.store.again(run_id, body.get("report_mode") or None, body.get("compare") is not False))
        if action == "cancel":
            self.runner.cancel(run_id)
            return self._json(200, run_payload(self.store, run_id))
        roles, options = body.get("roles") or {}, body.get("options") or {}
        compare_run = body.get("compare_run") or None
        if not isinstance(roles, dict) or not isinstance(options, dict):
            raise InputError("roles and options must be objects.")
        with self.store.lock:
            run, argv, errors, warnings = self.store.prepare(run_id, roles, options, compare_run)
            if action == "preview" or errors:
                return self._json(200, {"argv": argv, "command": display_command(argv), "errors": errors,
                                        "warnings": warnings, "started": False})
            if run["state"] != "draft":
                raise InputError("This run has already started.")
            run.update(state="queued", queued=_now(), argv=argv, command=display_command(argv))
            self.store.save(run)
        self.runner.submit(run_id)
        self._json(200, {"argv": argv, "command": display_command(argv), "errors": [], "warnings": warnings,
                         "started": True})

    def _upload(self, path: str, raw_name: str) -> None:
        """Stream one dropped file to the run's inputs folder: never held in memory, written under a temporary name
        and moved into place only when every byte has arrived."""
        m = re.fullmatch(r"/api/runs/([^/]+)/inputs", path)
        if not m:
            return self._json(404, {"error": "Not found."})
        run_id, name = m.group(1), safe_name(urllib.parse.unquote(raw_name))
        length = int(self.headers.get("Content-Length") or -1)
        if not name or length <= 0:
            raise InputError("The upload needs a file name and a non-empty file.")
        folder = self.store.folder(run_id) / "inputs"
        if shutil.disk_usage(folder).free < length + _SPACE_MARGIN:
            raise InputError("Not enough free disk space for this file. Use it where it is (Add path) instead.")
        self.store.reserve_upload(run_id, name)
        part, digest, left = folder / f".{name}.part", hashlib.sha256(), length
        try:
            with part.open("wb") as fh:
                while left > 0 and (chunk := self.rfile.read(min(_CHUNK, left))):
                    fh.write(chunk)
                    digest.update(chunk)
                    left -= len(chunk)
            self._consumed = length - left
            if left:
                raise InputError("The upload stopped before the end of the file.")
            os.replace(part, folder / name)
        except BaseException:
            part.unlink(missing_ok=True)
            with self.store.lock:
                self.store.uploading.discard((run_id, name))
            raise
        item = self.store.record_input(run_id, name, {"source": "upload", "path": str(folder / name), "size": length,
                                                      "sha256": digest.hexdigest(), "notes": []})
        self._json(200, item)

    def _output_file(self, path: str) -> None:
        """A file a run wrote, served from that run's output folder only, so the reports' links to each other work."""
        m = re.fullmatch(r"/runs/([^/]+)/(.+)", path)
        try:
            folder = (self.store.folder(m.group(1)) / "output").resolve() if m else None
        except KeyError:
            folder = None
        rel = urllib.parse.unquote(m.group(2)) if m else ""
        target = (folder / rel).resolve() if folder else None
        if (target is None or not target.is_relative_to(folder) or not target.is_file()
                or any(part.startswith(".") for part in target.relative_to(folder).parts)):
            return self._refuse(404, ("Not found", "That file is not among this run's reports."), api=False)
        ctype = mimetypes.guess_type(target.name)[0] or "application/octet-stream"
        if ctype.startswith("text/") or target.suffix in (".log", ".json"):
            ctype = ("text/plain" if target.suffix == ".log" else ctype) + "; charset=utf-8"
        self._headers(200, ctype, target.stat().st_size)
        with target.open("rb") as fh:
            shutil.copyfileobj(fh, self.wfile, _CHUNK)


class LocalServer(http.server.ThreadingHTTPServer):
    daemon_threads = True


def make_server(store: RunStore, port: int = DEFAULT_PORT, tries: int = 10) -> LocalServer:
    """The server, bound to 127.0.0.1 only: the first free port from `port` (0 asks the system for one)."""
    runner = Runner(store)
    setup_job = data_setup.SetupJob()
    last: OSError | None = None
    for candidate in ([0] if port == 0 else range(port, port + tries)):
        handler = type("BoundHandler", (Handler,), {"store": store, "runner": runner, "setup_job": setup_job, "port": candidate})
        try:
            server = LocalServer((HOST, candidate), handler)
        except OSError as e:
            last = e
            continue
        handler.port = server.server_address[1]
        server.runner = runner                                  # type: ignore[attr-defined]
        server.setup_job = setup_job                            # type: ignore[attr-defined]
        return server
    raise OSError(f"no free port from {port} to {port + tries - 1}: {last}")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="genomelens.py web", description=__doc__.splitlines()[0])
    ap.add_argument("--port", type=int, default=DEFAULT_PORT, help=f"port on 127.0.0.1 (default {DEFAULT_PORT}; "
                                                                     "the next free one if it is taken)")
    ap.add_argument("--runs-dir", default=None, metavar="DIR",
                    help="where runs are kept (default: GENOMELENS_PRIVATE_RUN_DIR, else private_runs/ in this "
                         "checkout); each run goes in DIR/web/<run id>")
    ap.add_argument("--no-browser", action="store_true", help="print the address but do not open a browser")
    args = ap.parse_args(argv)
    os.umask(0o077)                                             # everything a run writes is readable by this user only
    try:
        store = RunStore(runs_root(args.runs_dir))
    except UnsafeRunRoot as e:
        print(f"ERROR: {e}", file=sys.stderr)
        return 2
    try:
        lock = store.claim()                                    # one server per runs folder (serve/runs.py)
    except ServerBusy as e:
        print(f"ERROR: {e}", file=sys.stderr)
        return 2
    store.mark_interrupted()
    server = make_server(store, args.port)
    url = f"http://{HOST}:{server.server_address[1]}/?t={store.token}"
    print(f"GenomeLens local page: {url}\n  runs are kept in {store.web}\n  stop with Ctrl-C", flush=True)
    if not args.no_browser:
        import webbrowser
        webbrowser.open(url)
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print("\nStopping.", flush=True)
    finally:
        server.runner.stop()                                    # type: ignore[attr-defined]
        server.setup_job.stop()                                 # type: ignore[attr-defined]
        server.server_close()
        lock.release()
    return 0



__all__ = [
    "COMPANION",
    "COOKIE",
    "COVERED_BY",
    "DEFAULT_PORT",
    "EXCLUDED",
    "FILE_ROLES",
    "HOST",
    "ROOT",
    "SECTIONS",
    "TEST_GENOME",
    "TOKEN_HEADER",
    "_CHUNK",
    "_NEEDS_KEY",
    "_NOTICE",
    "_SPACE_MARGIN",
    "_WRONG_HOST",
    "Handler",
    "InputError",
    "LocalServer",
    "RunStore",
    "Runner",
    "UnsafeRunRoot",
    "_code_version",
    "_ignored_by_git",
    "_now",
    "build_argv",
    "check_argv",
    "compare_warnings",
    "display_command",
    "field_kind",
    "form_dests",
    "form_schema",
    "imputation_status",
    "local_models",
    "main",
    "make_server",
    "options_payload",
    "parser_actions",
    "run_payload",
    "run_summary",
    "runs_root",
    "safe_name",
    "stage_of",
    "suggest_role",
]


if __name__ == "__main__":
    raise SystemExit(main())
