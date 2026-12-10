# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Jobs: the asynchronous face of a run, for a program that submits a genome and comes back for its partner record.

Layer: L5 entry, beside `serve/api.py` (`/v2/jobs`), which answers with it. Milestone C15 (2026-11-23).

A job IS a run of the runs folder (`serve/runs.py`). One request creates the run, names its files, applies the options and queues it,
which the page and `/v1/runs` do in four; the runner then takes the queue one run at a time, in the order it was filled, and each
job's state is the run's. A job is never a draft: it is queued, running, or finished (succeeded, failed, canceled, or interrupted by
a server that stopped), and a finished one that produced a partner record points at it (`/v2/analyses/<id>`).

A job says nothing about the genome's file name or path: the record a partner reads holds neither, and neither does its queue.
Submitting is idempotent on a key the caller chooses: a second request with the same key returns the first job, so a client that
timed out and tries again does not queue the same genome twice.
"""
from __future__ import annotations

import re
import shutil
import time
from typing import Any

from serve import partner
from serve.runs import COMPANION, FILE_ROLES, InputError, Runner, RunStore, _now, display_command

#: A job is never a draft: submitting creates and queues in one step.
TERMINAL = ("succeeded", "failed", "canceled", "interrupted")
STATES = ("queued", "running", *TERMINAL)
#: The longest a request may wait for a job to finish (`?wait=`); longer, and the caller asks again.
MAX_WAIT_SECONDS = 55.0
_POLL_SECONDS = 0.2
KEY = re.compile(r"[A-Za-z0-9][A-Za-z0-9._:-]{0,63}")
_MAX_FILES = 32


def _reason(run: dict[str, Any]) -> str | None:
    """One short, fixed sentence for a job that did not succeed; never the log, a path or an exception's text."""
    state = run.get("state")
    if state == "failed":
        return "the analysis stopped with an error; its log is in the runs folder"
    if state == "canceled":
        return "the job was canceled"
    if state == "interrupted":
        return "the server stopped while the job was waiting or running"
    return None


def position(runner: Runner, run_id: str) -> int | None:
    """Where a queued job stands: 1 is the next to run. None when it is not waiting."""
    with runner.waiting.mutex:
        waiting = [r for r in runner.waiting.queue if r]
    return waiting.index(run_id) + 1 if run_id in waiting else None


def view(store: RunStore, runner: Runner, run: dict[str, Any]) -> dict[str, Any]:
    """One job as the API shows it: its state and times, its place in the queue and, once it is done, where its record is."""
    run_id = str(run["id"])
    job: dict[str, Any] = {k: run.get(k) for k in ("id", "state", "created", "queued", "started", "finished", "label")}
    job["key"] = run.get("job_key")
    job["position"] = position(runner, run_id) if run.get("state") == "queued" else None
    job["progress"] = run.get("progress")
    job["error"] = _reason(run)
    record, _ = partner.run_record(run, store.folder(run_id) / "output", partner.RECORD_NAME_V2) if run.get("state") == "succeeded" \
        else (None, "")
    job["analysis"] = f"/v2/analyses/{run_id}" if record is not None else None
    return job


def find_by_key(store: RunStore, key: str) -> dict[str, Any] | None:
    return next((r for r in store.all() if r.get("job_key") == key), None)


def submit(store: RunStore, runner: Runner, body: dict[str, Any]) -> tuple[dict[str, Any], bool]:
    """Create, fill and queue one run from a request body; return (the job, whether it is new).

    The body: `genome` (the full path of the main file), optional `files` (a list of `{path, role}`), `options` (the page's
    options by the parser's name), `label`, and `key` (the idempotency key). Raises `InputError` with the reason when the run cannot
    start; nothing of a refused request stays in the runs folder."""
    key = body.get("key")
    if key is not None and not (isinstance(key, str) and KEY.fullmatch(key)):
        raise InputError("key must be 1 to 64 letters, digits and . _ : - characters, starting with a letter or digit.")
    label = body.get("label")
    if label is not None and not (isinstance(label, str) and 0 < len(label) <= 80 and label.isprintable()):
        raise InputError("label must be a printable string of 1 to 80 characters.")
    files = [] if body.get("files") is None else body["files"]
    options = {} if body.get("options") is None else body["options"]
    if not isinstance(files, list) or len(files) > _MAX_FILES or not all(isinstance(f, dict) for f in files):
        raise InputError(f"files must be a list of at most {_MAX_FILES} objects with a path and a role.")
    if not isinstance(options, dict):
        raise InputError("options must be an object.")
    if not isinstance(body.get("genome"), str) or not body["genome"].strip():
        raise InputError("genome is required: the full path of the main file.")
    with store.lock:
        if key and (existing := find_by_key(store, key)) is not None:
            return view(store, runner, existing), False
        run = store.create()
    run_id = run["id"]
    queued = False
    try:
        genome = store.add_path(run_id, body["genome"])
        roles = {genome["name"]: "dna_file"}
        for f in files:
            role = f.get("role")
            if role is not None and role not in FILE_ROLES and role != COMPANION:
                raise InputError(f"Unknown role {role!r}.")
            item = store.add_path(run_id, str(f.get("path") or ""))
            if role is not None:
                roles[item["name"]] = role
        with store.lock:
            run, argv, errors, _ = store.prepare(run_id, roles, options, None)
            if errors:
                raise InputError(errors[0])
            run.update(state="queued", queued=_now(), argv=argv, command=display_command(argv))
            if key:
                run["job_key"] = key
            if label:
                run["label"] = label
            store.save(run)
            queued = True
    finally:
        folder = store.web / run_id            # a refused request leaves no run behind: this folder was made a moment ago
        if not queued and folder.is_dir() and store.read(run_id).get("state") == "draft":
            shutil.rmtree(folder, ignore_errors=True)
    runner.submit(run_id)
    return view(store, runner, store.read(run_id)), True


def jobs(store: RunStore, runner: Runner, state: str | None = None) -> list[dict[str, Any]]:
    """Every job, newest first, optionally only those in `state`. Drafts are runs of the page that were never started."""
    if state is not None and state not in STATES:
        raise InputError(f"state must be one of {', '.join(STATES)}.")
    return [view(store, runner, r) for r in store.all() if r.get("state") != "draft" and (state is None or r.get("state") == state)]


def wait(store: RunStore, runner: Runner, run_id: str, seconds: float) -> dict[str, Any]:
    """The job once it has finished, or as it stands after `seconds` (at most `MAX_WAIT_SECONDS`)."""
    deadline = time.monotonic() + max(0.0, min(float(seconds), MAX_WAIT_SECONDS))
    while True:
        run = store.read(run_id)
        if run.get("state") in TERMINAL or time.monotonic() >= deadline:
            return view(store, runner, run)
        time.sleep(_POLL_SECONDS)


def cancel(store: RunStore, runner: Runner, run_id: str) -> dict[str, Any]:
    """Cancel a queued or running job (a finished one is refused); return it as it then stands."""
    run = store.read(run_id)
    if run.get("state") in TERMINAL:
        raise InputError(f"This job has already finished ({run['state']}).")
    runner.cancel(run_id)
    return view(store, runner, store.read(run_id))


__all__ = ["KEY", "MAX_WAIT_SECONDS", "STATES", "TERMINAL", "cancel", "find_by_key", "jobs", "position", "submit", "view", "wait"]
