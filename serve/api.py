# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""GenomeLens's local API, version 1: runs on this machine, driven by another program.

    python genomelens.py serve [--port 8766] [--runs-dir DIR]

Layer: L5 entry, beside `cli`. Milestone C7 (2026-11-22). It shares the run store and runner (`serve/runs.py`) with the
local web page, and the product never imports `tools/`.

ONE TABLE OF ROUTES (`ROUTES`). The handler dispatches on it and `openapi()` describes it, so the description cannot
drift from what the server answers: `GET /v1/openapi.json`.

WHAT A RUN TAKES. Files are named by their full path and used where they are: the API never copies or receives a
genome. Each file has a role (the page's roles, `serve.runs.FILE_ROLES`, or `companion` for a file kept beside another,
such as an index), suggested from its name when none is given. The options are the page's, checked with the pipeline's
own parser before a run starts; the earlier run to compare with is chosen by its id, as on the page.

VERSION 2 (milestone C15, 2026-11-23). `POST /v2/jobs` takes a genome and its options in one request, queues the run and answers at once
with the job (`serve/jobs.py`); the runner takes the queue one run at a time. `GET /v2/jobs/{job_id}` says where it is (`?wait=` holds the
request for up to 55 seconds until it finishes), `DELETE` cancels it, and once it has succeeded `GET /v2/analyses/{run_id}` serves the
version 2.0 partner record (`genomelens_partner_v2.0`: the pharmacogenomic decisions of 1.1, and the clinical and carrier decisions).
`/v1` is unchanged and still serves the 1.1 record. `serve/client.py` is a typed client for both.

PARTNER RECORDS (milestone C8, 2026-11-23). `GET /v1/analyses` serves the partner record (`genomelens_partner_v1`,
`econ/partner/partner_export.py`) of every run that succeeded, newest first, each checked again with the contract's own
validator: a record that fails is never served, and the run is listed with the reason instead. `GET
/v1/analyses/{run_id}` serves one, and `GET /v1/analyses/schemas/{version}` the JSON Schema of each version this server
reads. A record goes out with its run's id, finish time, batch and label, never the genome's file name or path
(`serve/partner.py`). `genomelens batch` (`serve/batch.py`) makes runs that appear here.

FIRST-RUN DATA (milestone C10, 2026-11-23). `GET /v1/setup` says which reference data is missing and what each piece costs
(from `setup.py`'s own read-only check; nothing is downloaded), and the state of a download this server started. `POST
/v1/setup/start` runs `genomelens setup` for the pieces the request names, and only with `confirm: true`; one download at a
time; `POST /v1/setup/cancel` stops it (`serve/data_setup.py`). The server never downloads on its own.

ACCESS. The server listens on 127.0.0.1 only. Every request, reads included, carries the runs folder's key in the
`X-GenomeLens-Token` header; a cookie is never accepted, so a web page open in a browser cannot ride on one. The Host
must be this server's own address (127.0.0.1 or localhost on its port), so a site that rebinds its name to this machine
is refused, and a request a browser marks as sent from a page (`Origin`, or `Sec-Fetch-Site` other than `none`) is
refused. Every response carries a Content-Security-Policy that loads nothing, `X-Content-Type-Options: nosniff` and
`Cache-Control: no-store`. One server per runs folder (`serve.runs.RootLock`), and one analysis process at a time:
process-wide state in the pipeline forces a process per run.
"""
from __future__ import annotations

import argparse
import http.server
import json
import mimetypes
import os
import re
import secrets
import sys
import urllib.parse
from dataclasses import dataclass
from typing import Any

from econ.partner import partner_export as px
from serve import data_setup, jobs, partner
from serve.runs import (
    _RUN_ID,
    COMPANION,
    FILE_ROLES,
    InputError,
    Runner,
    RunStore,
    ServerBusy,
    UnsafeRunRoot,
    _now,
    display_command,
    main_input_name,
    runs_root,
)

API_VERSION = "2.0.0"
HOST = "127.0.0.1"
DEFAULT_PORT = 8766
TOKEN_HEADER = "X-GenomeLens-Token"
#: Sent with every response: load nothing, run nothing, frame nothing.
SECURITY_HEADERS = {"Content-Security-Policy": "default-src 'none'; frame-ancestors 'none'; base-uri 'none'",
                    "X-Content-Type-Options": "nosniff", "Cache-Control": "no-store", "Referrer-Policy": "no-referrer"}
_MAX_BODY = 1 << 20


@dataclass(frozen=True)
class Route:
    method: str
    path: str                     # {run_id} and {name} are parameters
    operation: str                # the handler method that answers it
    summary: str
    body: dict | None = None      # the JSON Schema of the request body
    query: tuple[dict, ...] = ()  # query parameters: {"name", "description", "schema"}


_ROLE = {"type": "string", "enum": sorted([*FILE_ROLES, COMPANION]),
         "description": "What the file is: an option of the pipeline (dna_file is the main input), or companion."}
_INPUT = {"type": "object", "additionalProperties": False, "required": ["path"],
          "properties": {"path": {"type": "string", "description": "The file's full path on this machine."},
                         "role": _ROLE}}
_START = {"type": "object", "additionalProperties": False,
          "properties": {"roles": {"type": "object", "additionalProperties": _ROLE,
                                   "description": "A role for each file of the run, by file name."},
                         "options": {"type": "object", "description": "The page's options, by the parser's name."},
                         "compare_run": {"type": ["string", "null"],
                                         "description": "An earlier run of this folder to compare with, by its id."}}}

_SETUP_START = {"type": "object", "additionalProperties": False, "required": ["options", "confirm"],
                "properties": {"options": {"type": "array", "minItems": 1, "uniqueItems": True,
                                           "items": {"type": "string", "enum": list(data_setup.ALLOWED_OPTIONS)},
                                           "description": "The pieces to download, each named: setup.py's options."},
                               "confirm": {"const": True, "description": "True, once the person has seen what is fetched "
                                                                         "and its size (GET /v1/setup)."}}}

_JOB = {"type": "object", "additionalProperties": False, "required": ["genome"],
        "properties": {"genome": {"type": "string", "description": "The full path of the main file (a chip export, a VCF or a "
                                                                    "FASTQ read file); it is used where it is, never copied."},
                       "files": {"type": "array", "maxItems": 32, "items": _INPUT,
                                 "description": "The other files of the run (an index, a BAM, a bloodwork file), each with its role."},
                       "options": {"type": "object", "description": "The page's options, by the parser's name."},
                       "label": {"type": "string", "minLength": 1, "maxLength": 80, "description": "A name for the job."},
                       "key": {"type": "string", "pattern": jobs.KEY.pattern,
                               "description": "A key of the caller's choice: a second request with the same key returns the first job."}}}
_WAIT = {"name": "wait", "description": f"Hold the request until the job finishes, for at most this many seconds (up to "
                                        f"{int(jobs.MAX_WAIT_SECONDS)}).",
         "schema": {"type": "number", "minimum": 0, "maximum": jobs.MAX_WAIT_SECONDS}}
_STATE = {"name": "state", "description": "Only the jobs in this state.", "schema": {"type": "string", "enum": list(jobs.STATES)}}

ROUTES: tuple[Route, ...] = (
    Route("GET", "/v1/openapi.json", "openapi", "This API's OpenAPI description."),
    Route("GET", "/v1/runs", "list_runs", "Every run of this runs folder, newest first."),
    Route("POST", "/v1/runs", "create_run", "Create a draft run."),
    Route("GET", "/v1/runs/{run_id}", "get_run",
          "One run: its record (state, stage reached, command, times, exit code), its outputs and the end of its log."),
    Route("POST", "/v1/runs/{run_id}/inputs", "add_input",
          "Add a file to a draft run by its full path; it is used where it is, never copied.", _INPUT),
    Route("POST", "/v1/runs/{run_id}/preview", "preview_run",
          "The command a draft run would run, what stops it, and what it would miss.", _START),
    Route("POST", "/v1/runs/{run_id}/start", "start_run",
          "Start a draft run; it waits while another run goes.", _START),
    Route("POST", "/v1/runs/{run_id}/cancel", "cancel_run", "Cancel a queued or running run."),
    Route("GET", "/v1/runs/{run_id}/outputs/{name}", "get_output", "One file the run wrote, by its name."),
    Route("GET", "/v1/setup", "get_setup",
          "Which reference data is missing and what each piece costs, and the state of the download this server started. "
          "Opens no connection and downloads nothing."),
    Route("POST", "/v1/setup/start", "start_setup",
          "Download the named reference data (genomelens setup <options>), only with confirm: true; one download at a "
          "time.", _SETUP_START),
    Route("POST", "/v1/setup/cancel", "cancel_setup", "Stop the download this server started."),
    Route("GET", "/v1/analyses", "list_analyses",
          "The partner record (genomelens_partner_v1) of every run that succeeded, newest first, each checked against "
          "the contract; a run with no record that passes is listed with the reason, its record never served."),
    Route("GET", "/v1/analyses/schemas/{version}", "get_analysis_schema",
          "The JSON Schema of one version of the partner contract this server reads."),
    Route("GET", "/v1/analyses/{run_id}", "get_analysis",
          "One run's partner record, served only when the run succeeded and the record passes the contract."),
    Route("POST", "/v2/jobs", "submit_job",
          "Queue one genome for analysis in a single request; answers 202 with the job, or 200 with the first job when the key "
          "was used before.", _JOB),
    Route("GET", "/v2/jobs", "list_jobs", "Every job, newest first.", None, (_STATE,)),
    Route("GET", "/v2/jobs/{job_id}", "get_job",
          "One job: its state, its place in the queue, its progress and, once it has succeeded, where its record is.", None,
          (_WAIT,)),
    Route("DELETE", "/v2/jobs/{job_id}", "cancel_job", "Cancel a queued or running job."),
    Route("GET", "/v2/analyses", "list_analyses_v2",
          "The version 2.0 partner record (genomelens_partner_v2.0) of every job that succeeded, newest first, each checked "
          "against the contract; a run with no record that passes is listed with the reason."),
    Route("GET", "/v2/analyses/{run_id}", "get_analysis_v2",
          "One job's version 2.0 partner record, served only when the job succeeded and the record passes the contract."),
    Route("GET", "/v2/schema", "get_schema_v2", "The JSON Schema of the version 2.0 partner contract."),
)

_PARAM = {"run_id": _RUN_ID.pattern.strip("^$"), "job_id": _RUN_ID.pattern.strip("^$"), "name": r"[A-Za-z0-9][A-Za-z0-9._-]*",
          "version": r"[A-Za-z0-9][A-Za-z0-9._-]*"}
_COMPILED = [(r, re.compile("^" + re.sub(r"\{(\w+)\}", lambda m: f"(?P<{m.group(1)}>{_PARAM[m.group(1)]})", r.path) + "$"))
             for r in ROUTES]


def openapi() -> dict[str, Any]:
    """The OpenAPI 3.1 description of `ROUTES`."""
    error_schema = {"type": "object", "required": ["error"], "properties": {"error": {"type": "string"}}}
    reasons = (("400", "The request cannot be done, and why."), ("401", "No key, or the wrong one."),
               ("403", "Not this server's address, or sent from a web page."), ("404", "No such run, file or route."),
               ("405", "This route does not take that method."))
    errors = {code: {"description": why, "content": {"application/json": {"schema": error_schema}}} for code, why in reasons}
    paths: dict[str, dict] = {}
    for r in ROUTES:
        op: dict[str, Any] = {"operationId": r.operation, "summary": r.summary, "security": [{"token": []}],
                              "responses": {"200": {"description": "Done.", "content": {
                                  "application/json": {"schema": {"type": "object"}}}}, **errors}}
        if r.operation == "get_output":
            op["responses"]["200"] = {"description": "The file's bytes.", "content": {"application/octet-stream": {}}}
        names = re.findall(r"\{(\w+)\}", r.path)
        params = [{"name": n, "in": "path", "required": True, "schema": {"type": "string", "pattern": f"^{_PARAM[n]}$"}} for n in names]
        params += [{"name": q["name"], "in": "query", "required": False, "description": q["description"], "schema": q["schema"]}
                   for q in r.query]
        if params:
            op["parameters"] = params
        if r.operation == "submit_job":
            op["responses"]["202"] = {"description": "The job is queued.", "content": {"application/json": {"schema": {"type": "object"}}}}
        if r.body is not None:
            op["requestBody"] = {"required": True, "content": {"application/json": {"schema": r.body}}}
        paths.setdefault(r.path, {})[r.method.lower()] = op
    return {"openapi": "3.1.0",
            "info": {"title": "GenomeLens local API", "version": API_VERSION,
                     "description": (__doc__ or "").split("\n\n", 2)[-1].strip()},
            "servers": [{"url": "http://127.0.0.1:{port}", "variables": {"port": {"default": str(DEFAULT_PORT)}}}],
            "components": {"securitySchemes": {"token": {"type": "apiKey", "in": "header", "name": TOKEN_HEADER}}},
            "security": [{"token": []}], "paths": paths}


class Handler(http.server.BaseHTTPRequestHandler):
    """Answers `ROUTES`; `store`, `runner` and `port` are set on the subclass `make_server` binds."""

    store: RunStore
    runner: Runner
    setup_job: data_setup.SetupJob
    port: int
    server_version = "GenomeLens"
    sys_version = ""

    # ── answering ────────────────────────────────────────────────────────────

    def _send(self, code: int, body: bytes, ctype: str, extra: dict[str, str] | None = None) -> None:
        self.send_response(code)
        for k, v in {**SECURITY_HEADERS, "Content-Type": ctype, "Content-Length": str(len(body)), **(extra or {})}.items():
            self.send_header(k, v)
        self.end_headers()
        if self.command != "HEAD":
            self.wfile.write(body)

    def _json(self, code: int, payload: Any) -> None:
        self._send(code, json.dumps(payload, indent=1).encode(), "application/json; charset=utf-8")

    def _error(self, code: int, message: str) -> None:
        self._json(code, {"error": message})

    def log_message(self, fmt: str, *args) -> None:       # the address and the method only, never a body or a key
        sys.stderr.write(f"  {self.command} {urllib.parse.urlsplit(self.path).path} -> {args[1] if len(args) > 1 else ''}\n")

    # ── access ───────────────────────────────────────────────────────────────

    def _allowed(self) -> bool:
        """Host, key, and not sent from a web page. Sends the refusal and returns False when one fails."""
        if (self.headers.get("Host") or "") not in {f"127.0.0.1:{self.port}", f"localhost:{self.port}"}:
            self._error(403, "This server answers only at its own address on 127.0.0.1.")
            return False
        site = (self.headers.get("Sec-Fetch-Site") or "none").lower()
        if self.headers.get("Origin") or site != "none":
            self._error(403, "Requests sent from a web page are refused; this API is for programs on this machine.")
            return False
        given = self.headers.get(TOKEN_HEADER) or ""
        if not given or not secrets.compare_digest(given.encode(), self.store.token.encode()):
            self._error(401, f"Send the runs folder's key in the {TOKEN_HEADER} header.")
            return False
        return True

    def _body(self) -> dict:
        length = int(self.headers.get("Content-Length") or 0)
        if length > _MAX_BODY:
            raise InputError("The request body is too large.")
        raw = self.rfile.read(length) if length else b"{}"
        try:
            body = json.loads(raw or b"{}")
        except ValueError:
            raise InputError("The request body is not JSON.") from None
        if not isinstance(body, dict):
            raise InputError("The request body must be a JSON object.")
        return body

    # ── dispatch ─────────────────────────────────────────────────────────────

    def _dispatch(self) -> None:
        if not self._allowed():
            return
        path = urllib.parse.urlsplit(self.path).path
        matched = [(r, m) for r, rx in _COMPILED if (m := rx.match(path))]
        route = next(((r, m) for r, m in matched if r.method == self.command), None)
        if route is None:
            return self._error(405 if matched else 404, "This route does not take that method." if matched
                               else "No such route; see /v1/openapi.json.")
        r, m = route
        try:
            getattr(self, r.operation)(**m.groupdict())
        except InputError as e:
            self._error(400, str(e))
        except KeyError:
            self._error(404, "No such run.")

    def do_GET(self) -> None:
        self._dispatch()

    def do_POST(self) -> None:
        self._dispatch()

    def do_DELETE(self) -> None:
        self._dispatch()

    def do_PUT(self) -> None:
        self._dispatch()

    # ── the operations (one per route) ───────────────────────────────────────

    def openapi(self) -> None:
        self._json(200, openapi())

    def list_runs(self) -> None:
        self._json(200, {"runs": [self._summary(r) for r in self.store.all()]})

    def create_run(self) -> None:
        self._body()
        run = self.store.create()
        self._json(200, self._record(run["id"]))

    def get_run(self, run_id: str) -> None:
        self._json(200, self._record(run_id))

    def add_input(self, run_id: str) -> None:
        body = self._body()
        role = body.get("role")
        if role is not None and role not in FILE_ROLES and role != COMPANION:
            raise InputError(f"Unknown role {role!r}; see /v1/openapi.json for the roles.")
        item = self.store.add_path(run_id, str(body.get("path") or ""))
        if role is not None:
            with self.store.lock:
                run = self.store.read(run_id)
                run["inputs"][item["name"]]["role"] = role
                self.store.save(run)
                item["role"] = role
        self._json(200, item)

    def _prepare(self, run_id: str):
        body = self._body()
        roles, options = body.get("roles") or {}, body.get("options") or {}
        if not isinstance(roles, dict) or not isinstance(options, dict):
            raise InputError("roles and options must be objects.")
        return self.store.prepare(run_id, roles, options, body.get("compare_run") or None)

    def preview_run(self, run_id: str) -> None:
        with self.store.lock:
            _, argv, errors, warnings = self._prepare(run_id)
        self._json(200, {"argv": argv, "command": display_command(argv), "errors": errors, "warnings": warnings})

    def start_run(self, run_id: str) -> None:
        with self.store.lock:
            run, argv, errors, warnings = self._prepare(run_id)
            if errors:
                return self._json(400, {"error": errors[0], "errors": errors, "warnings": warnings})
            if run["state"] != "draft":
                raise InputError("This run has already started.")
            run.update(state="queued", queued=_now(), argv=argv, command=display_command(argv))
            self.store.save(run)
        self.runner.submit(run_id)
        self._json(200, {"started": True, "argv": argv, "command": display_command(argv), "warnings": warnings})

    def cancel_run(self, run_id: str) -> None:
        self._body()
        self.runner.cancel(run_id)
        self._json(200, self._record(run_id))

    def get_output(self, run_id: str, name: str) -> None:
        path = self.store.folder(run_id) / "output" / name
        if not path.is_file() or path.is_symlink():
            return self._error(404, "No such file in this run's output.")
        ctype = mimetypes.guess_type(name)[0] or "application/octet-stream"
        self._send(200, path.read_bytes(), ctype, {"Content-Disposition": f'attachment; filename="{name}"'})

    def get_setup(self) -> None:
        self._json(200, {**data_setup.status(), "job": self.setup_job.snapshot()})

    def start_setup(self) -> None:
        body = self._body()
        try:
            self._json(200, self.setup_job.start(body.get("options"), body.get("confirm")))
        except data_setup.SetupError as e:
            raise InputError(str(e)) from None

    def cancel_setup(self) -> None:
        self._body()
        try:
            self._json(200, self.setup_job.cancel())
        except data_setup.SetupError as e:
            raise InputError(str(e)) from None

    def list_analyses(self) -> None:
        analyses, not_available = [], []
        for run in self.store.all():
            try:
                output = self.store.folder(str(run.get("id") or "")) / "output"     # an id the store would refuse: skipped
            except KeyError:
                continue
            if run.get("state") == "draft":
                continue
            record, why = partner.run_record(run, output)
            if record is not None:
                analyses.append(partner.entry(run, record))
            else:
                not_available.append({**partner.about(run), "state": run.get("state"), "reason": why})
        self._json(200, {"contract": px.CONTRACT_NAME, "schema_version": px.SCHEMA_VERSION,
                         "schemas": partner.schemas(), "analyses": analyses, "not_available": not_available})

    def get_analysis(self, run_id: str) -> None:
        run = self.store.read(run_id)
        record, why = partner.run_record(run, self.store.folder(run_id) / "output")
        if record is None:
            return self._error(404, f"No partner record is served for this run: {why}.")
        self._json(200, partner.entry(run, record))

    def get_analysis_schema(self, version: str) -> None:
        if version not in px.SUPPORTED_VERSIONS:
            return self._error(404, f"No schema for that version; this server reads {', '.join(sorted(px.SUPPORTED_VERSIONS))}.")
        self._json(200, px.json_schema(version))

    # ── version 2: jobs and the 2.0 partner record ────────────────────────────

    def _query(self) -> dict[str, str]:
        return {k: v[-1] for k, v in urllib.parse.parse_qs(urllib.parse.urlsplit(self.path).query).items()}

    def submit_job(self) -> None:
        job, new = jobs.submit(self.store, self.runner, self._body())
        self._json(202 if new else 200, job)

    def list_jobs(self) -> None:
        self._json(200, {"jobs": jobs.jobs(self.store, self.runner, self._query().get("state"))})

    def get_job(self, job_id: str) -> None:
        self.store.read(job_id)                                 # KeyError: no such job
        try:
            seconds = float(self._query().get("wait") or 0)
        except ValueError:
            raise InputError("wait must be a number of seconds.") from None
        self._json(200, jobs.wait(self.store, self.runner, job_id, seconds) if seconds > 0
                   else jobs.view(self.store, self.runner, self.store.read(job_id)))

    def cancel_job(self, job_id: str) -> None:
        self.store.read(job_id)
        self._json(200, jobs.cancel(self.store, self.runner, job_id))

    def list_analyses_v2(self) -> None:
        analyses, not_available = [], []
        for run in self.store.all():
            try:
                output = self.store.folder(str(run.get("id") or "")) / "output"
            except KeyError:
                continue
            if run.get("state") == "draft":
                continue
            record, why = partner.run_record(run, output, partner.RECORD_NAME_V2)
            if record is not None:
                analyses.append({**partner.about(run), "schema": "/v2/schema", "record": record})
            else:
                not_available.append({**partner.about(run), "state": run.get("state"), "reason": why})
        self._json(200, {"contract": px.CONTRACT_NAME_V2, "schema_version": px.V2_VERSION, "schema": "/v2/schema",
                         "analyses": analyses, "not_available": not_available})

    def get_analysis_v2(self, run_id: str) -> None:
        run = self.store.read(run_id)
        record, why = partner.run_record(run, self.store.folder(run_id) / "output", partner.RECORD_NAME_V2)
        if record is None:
            return self._error(404, f"No version 2.0 partner record is served for this run: {why}.")
        self._json(200, {**partner.about(run), "schema": "/v2/schema", "record": record})

    def get_schema_v2(self) -> None:
        self._json(200, px.json_schema(px.V2_VERSION))

    # ── what a run looks like from here ──────────────────────────────────────

    def _outputs(self, run_id: str) -> list[dict]:
        return [{"name": o["name"], "size": o["size"],
                 "url": f"/v1/runs/{run_id}/outputs/{urllib.parse.quote(o['name'])}"} for o in self.store.outputs(run_id)]

    def _record(self, run_id: str) -> dict:
        run = self.store.read(run_id)
        return {**run, "outputs": self._outputs(run_id), "log": self.store.log_tail(run_id)}

    @staticmethod
    def _summary(run: dict) -> dict:
        genome = main_input_name(run.get("inputs", {}))
        return {k: run.get(k) for k in ("id", "state", "created", "started", "finished", "exit_code", "progress", "batch",
                                        "label")} | {"genome": genome}


class APIServer(http.server.ThreadingHTTPServer):
    daemon_threads = True


def make_server(store: RunStore, port: int = DEFAULT_PORT, tries: int = 10) -> APIServer:
    """The API server, bound to 127.0.0.1 only: the first free port from `port` (0 asks the system for one)."""
    runner = Runner(store)
    setup_job = data_setup.SetupJob()
    last: OSError | None = None
    for candidate in ([0] if port == 0 else range(port, port + tries)):
        handler = type("BoundHandler", (Handler,), {"store": store, "runner": runner, "setup_job": setup_job,
                                                    "port": candidate})
        try:
            server = APIServer((HOST, candidate), handler)
        except OSError as e:
            last = e
            continue
        handler.port = server.server_address[1]
        server.runner = runner                                  # type: ignore[attr-defined]
        server.setup_job = setup_job                            # type: ignore[attr-defined]
        return server
    runner.stop()
    raise OSError(f"no free port from {port} to {port + tries - 1}: {last}")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="genomelens.py serve", description=(__doc__ or "").splitlines()[0])
    ap.add_argument("--port", type=int, default=DEFAULT_PORT,
                    help=f"port on 127.0.0.1 (default {DEFAULT_PORT}; the next free one if it is taken)")
    ap.add_argument("--runs-dir", default=None, metavar="DIR",
                    help="where runs are kept (default: GENOMELENS_PRIVATE_RUN_DIR, else private_runs/ under "
                         "GENOMELENS_HOME or this checkout); each run goes in DIR/web/<run id>")
    args = ap.parse_args(argv)
    umask = os.umask(0o077)                                     # everything a run writes is readable by this user only
    try:
        return _serve(args)
    finally:
        os.umask(umask)


def _serve(args: argparse.Namespace) -> int:
    try:
        store = RunStore(runs_root(args.runs_dir))
        lock = store.claim()
    except (UnsafeRunRoot, ServerBusy) as e:
        print(f"ERROR: {e}", file=sys.stderr)
        return 2
    store.mark_interrupted()
    server = make_server(store, args.port)
    port = server.server_address[1]
    print(f"GenomeLens API: http://{HOST}:{port}/v1  (description: /v1/openapi.json)\n"
          f"  send the key in the {TOKEN_HEADER} header: {store.token}\n"
          f"  runs are kept in {store.web}\n  stop with Ctrl-C", flush=True)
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


__all__ = ["API_VERSION", "DEFAULT_PORT", "ROUTES", "SECURITY_HEADERS", "TOKEN_HEADER", "APIServer", "Handler", "Route",
           "main", "make_server", "openapi"]
