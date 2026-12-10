# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""`genomelens batch`: run every genome a manifest lists, one after another, and collect their partner records.

    python genomelens.py batch MANIFEST [--options FILE.json] [--runs-dir DIR]

Layer: L5 entry, beside `serve/api.py`. Milestone C8 (2026-11-23), for a partner who runs many genomes at once.

THE MANIFEST. A text file, one genome per line: its path, or a label, a tab and its path. A relative path is read from
the manifest's folder. Blank lines and lines that start with # are skipped. A label is the partner's own name for the
sample, given back beside its record so the records can be matched to the samples; labels must be unique. Every line is
checked before anything runs. A file that is missing, empty or unreadable, or that is not a genome this command runs (a
VCF, a consumer-array text, CSV or zip file, an R1 FASTQ with its mate beside it, or an indexed BAM or CRAM alone, from
which variants are called first), stops the batch with every problem listed, and nothing is made.

THE OPTIONS. `--options` names a JSON object of the local page's options (the `options` of a run in
`/v1/openapi.json`), applied to every genome and checked with the pipeline's own parser before the first run. With no
model named, the runs use no AI.

THE RUNS. Each genome is one run of the runs folder (`serve/runs.py`), made, run and recorded as the local page and
`genomelens serve` make them, so each appears there with its reports, its log, its batch and its label. One analysis at a
time. The batch holds the runs folder's lock (`RootLock`): it does not start while a server uses the folder, and no
server starts while it runs.

THE RESULT. `<runs root>/batches/<batch id>/partner_batch.json`, rewritten after each genome, so an interrupted batch
keeps what it finished. For each line of the manifest it gives the line number, the label, the run and the run's state,
and either the run's partner record (`genomelens_partner_v1`), checked again with the contract's validator
(`serve/partner.py`), or why there is none. It holds no genome file name or path. It is written through the emission
boundary (`core/artifact_emission.py`) as a genome-derived artifact of unknown provenance, so only under the runs root,
which `runs_root` has already refused if it syncs to a cloud or git would track it.

THE DASHBOARD. When the batch ends (or is interrupted) and at least one genome has a record, `dashboard.html` and `dashboard.json` are written beside the result (`serve/cohort_dashboard.py`): the
cohort as counts, shares and quartiles, with no label, run, file name or path, and small cells never shown as numbers. `--no-dashboard` leaves them out.

Exit codes: 0 when every genome has a record; 1 when one or more has none; 2 when the batch is refused before it starts
(the manifest, the options, the runs folder or its lock); 130 when it is interrupted.
"""
from __future__ import annotations

import argparse
import datetime as _dt
import hashlib
import json
import os
import secrets
import signal
import sys
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from core import artifact_emission as ae
from econ.partner import partner_export as px
from serve import cohort_dashboard, partner
from serve.runs import (
    _TERMINAL,
    InputError,
    Runner,
    RunStore,
    ServerBusy,
    UnsafeRunRoot,
    _now,
    build_argv,
    check_argv,
    display_command,
    runs_root,
    suggest_role,
)

#: The version of `partner_batch.json`'s own layout. The records inside carry the contract's version.
BATCH_VERSION = "genomelens_partner_batch_v1.0"
RESULT_NAME = "partner_batch.json"
WRITER_ID = "serve.batch.partner_batch"
MAX_LABEL = 120
_POLL = 0.5


@dataclass(frozen=True)
class Entry:
    """One genome of the manifest: its line number, its label (None when the line gives none) and its path."""

    line: int
    label: str | None
    path: Path


def _file_problem(path: Path) -> str:
    from core.fastq_input import alignment_index, is_fastq, mate_of
    if not path.exists():
        return "no such file"
    if not path.is_file():
        return "a folder, not a file"
    if not os.access(path, os.R_OK) or path.stat().st_size == 0:
        return "cannot be read, or is empty"
    role = suggest_role(path.name, set())
    if role == "bam":                           # an alignment alone: variants are called from it (lane B's B4)
        return "" if alignment_index(str(path)) else "an alignment with no index (.bai, .csi or .crai) beside it"
    if role != "dna_file":
        return ("not a genome this command runs (a VCF, a consumer-array text, CSV or zip file, an R1 FASTQ, or an "
                "indexed BAM or CRAM)")
    if is_fastq(str(path)) and not ((mate := mate_of(str(path))) and Path(mate).is_file()):
        return "a FASTQ whose second file is not beside it under its mate's name (a pair named otherwise takes /v1)"
    return ""


def read_manifest(manifest: Path) -> tuple[list[Entry], list[str]]:
    """The manifest's genomes, and every problem that stops the batch."""
    try:
        text = manifest.read_text(encoding="utf-8")
    except (OSError, UnicodeDecodeError) as e:
        return [], [f"{manifest}: cannot be read as a text file ({type(e).__name__})."]
    entries: list[Entry] = []
    problems: list[str] = []
    seen: dict[str, int] = {}
    for n, raw in enumerate(text.splitlines(), 1):
        if not raw.strip() or raw.lstrip().startswith("#"):
            continue
        fields = [f.strip(" ") for f in raw.strip(" \r").split("\t")]    # a tab separates even an empty label
        if len(fields) > 2 or not fields[-1]:
            problems.append(f"line {n}: give a path, or a label, a tab and a path.")
            continue
        label = fields[0] if len(fields) == 2 else None
        if label is not None:
            if not label or len(label) > MAX_LABEL or not label.isprintable():
                problems.append(f"line {n}: a label is printable text of 1 to {MAX_LABEL} characters.")
                continue
            if label in seen:
                problems.append(f"line {n}: the label {label!r} is already on line {seen[label]}.")
                continue
            seen[label] = n
        path = Path(fields[-1]).expanduser()
        path = path if path.is_absolute() else (manifest.parent / path).absolute()
        why = _file_problem(path)
        if why:
            problems.append(f"line {n}: {path}: {why}.")
            continue
        entries.append(Entry(n, label, path))
    if not entries and not problems:
        problems.append(f"{manifest}: lists no genome.")
    return entries, problems


def read_options(path: Path | None) -> tuple[dict[str, Any], list[str]]:
    """The options for every run, checked as the page's are (the pipeline's own parser), before any run is made."""
    if path is None:
        return {}, []
    try:
        options = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, ValueError) as e:
        return {}, [f"{path}: cannot be read as JSON ({type(e).__name__})."]
    if not isinstance(options, dict):
        return {}, [f"{path}: the options must be a JSON object, by the page's option names."]
    argv, errors = build_argv({"genome": {"path": "genome.txt", "role": "dna_file"}}, options, Path("report.html"))
    return options, [f"{path}: {e}" for e in (errors or check_argv(argv))]


class Batch:
    """One batch: its runs, made and run one at a time, and `partner_batch.json`, rewritten after each."""

    def __init__(self, store: RunStore, entries: list[Entry], options: dict[str, Any], manifest_sha256: str,
                 out: Any = None, dashboard: bool = True):
        self.store, self.entries, self.options = store, entries, options
        self.dashboard = dashboard
        self.out = out or sys.stdout
        self.id = f"batch-{_dt.datetime.now():%Y%m%d-%H%M%S}-{secrets.token_hex(3)}"
        self.folder = store.root / "batches" / self.id
        self.path = self.folder / RESULT_NAME
        self.result: dict[str, Any] = {
            "batch_version": BATCH_VERSION, "contract": px.CONTRACT_NAME, "schema_version": px.SCHEMA_VERSION,
            "batch_id": self.id, "state": "running", "started": _now(), "finished": None,
            "code_version": store.version, "manifest_sha256": manifest_sha256, "counts": {},
            "entries": [{"line": e.line, "label": e.label, "run_id": None, "state": "waiting"} for e in entries]}

    def _say(self, text: str) -> None:
        print(text, file=self.out, flush=True)

    def _write(self) -> None:
        states = [e["state"] for e in self.result["entries"]]
        self.result["counts"] = {"entries": len(states), "records": sum("record" in e for e in self.result["entries"]),
                                 "without_record": sum("error" in e for e in self.result["entries"]),
                                 "not_run": sum(s in ("waiting", "not run") for s in states)}
        text = json.dumps(self.result, indent=2, sort_keys=True, allow_nan=False) + "\n"
        ae.emit_text(self.path, text, writer_id=WRITER_ID, artifact_kind=ae.ArtifactKind.JSON_PAYLOAD)

    def _dashboard(self) -> None:
        """The aggregate of what finished, beside the result: no genome in it (`serve/cohort_dashboard.py`). A defect in making it is said and does not change the batch's outcome."""
        if not self.dashboard or not self.result["counts"].get("records"):
            return
        try:
            cohort_dashboard.write_dashboard(self.folder, cohort_dashboard.summarize(self.result))
        except (OSError, ValueError, KeyError, TypeError) as e:
            self._say(f"  no cohort dashboard: {type(e).__name__}: {e}")
            return
        self._say(f"  cohort dashboard: {self.folder / cohort_dashboard.PAGE_NAME}")

    def _start(self, entry: Entry) -> tuple[str, list[str]]:
        """Make the run for one genome and queue it; return its id and what stops it (nothing when it is queued)."""
        run_id = self.store.create()["id"]
        with self.store.lock:
            run = self.store.read(run_id)
            run.update(batch=self.id, **({"label": entry.label} if entry.label else {}))
            self.store.save(run)
        try:
            self.store.add_path(run_id, str(entry.path))
            with self.store.lock:
                run, argv, errors, _warnings = self.store.prepare(run_id, {}, self.options)
                if not errors:
                    run.update(state="queued", queued=_now(), argv=argv, command=display_command(argv))
                    self.store.save(run)
        except InputError as e:
            errors = [str(e)]
        if errors:
            with self.store.lock:
                run = self.store.read(run_id)
                run.update(state="failed", finished=_now(), error=errors[0], errors=errors)
                self.store.save(run)
        return run_id, errors

    def _wait(self, run_id: str) -> dict[str, Any]:
        shown = None
        while True:
            run = self.store.read(run_id)
            progress = run.get("progress")
            if progress and progress != shown:
                shown = progress
                self._say(f"    Stage {progress['stage']} of {progress['of']}: {progress['title']}")
            if run.get("state") in _TERMINAL:
                return run
            time.sleep(_POLL)

    def run(self, runner: Runner) -> int:
        ae.establish(established_by="genomelens batch", private_roots=(self.store.root,),
                     classification=ae.DataClassification.UNKNOWN)
        from core.personal_run import ensure_private_folder
        ensure_private_folder(self.folder.parent)                    # `batches/` under the runs root: owner-only too (ledger E-948)
        self.folder.mkdir(mode=0o700)
        self._write()
        self._say(f"GenomeLens batch {self.id}: {len(self.entries)} genome(s), one at a time.\n"
                  f"  runs: {self.store.web}\n  result: {self.path}")
        current: str | None = None
        try:
            for i, (entry, slot) in enumerate(zip(self.entries, self.result["entries"], strict=True), 1):
                self._say(f"[{i}/{len(self.entries)}] line {entry.line}{f' ({entry.label})' if entry.label else ''}: "
                          f"{entry.path.name}")
                run_id, errors = self._start(entry)
                slot["run_id"] = run_id
                if errors:
                    slot.update(state="failed", error=f"the run did not start: {errors[0]}")
                else:
                    current = run_id
                    runner.submit(run_id)
                    run = self._wait(run_id)
                    current = None
                    record, why = partner.run_record(run, self.store.folder(run_id) / "output")
                    slot.update(state=run["state"], exit_code=run.get("exit_code"))
                    slot.update({"record": record} if record is not None else {"error": why})
                self._say(f"    {slot['state']}: " + (f"partner record ({slot['record']['schema_version']})"
                                                       if "record" in slot else slot["error"]))
                self._write()
        except KeyboardInterrupt:
            if current is not None:
                try:
                    runner.cancel(current)
                    run = self._wait(current)
                except (InputError, KeyError):
                    run = self.store.read(current)
                slot = next(s for s in self.result["entries"] if s["run_id"] == current)
                slot.update(state=run.get("state"), exit_code=run.get("exit_code"),
                            error="the batch was interrupted while this genome ran")
            for slot in self.result["entries"]:
                if slot["state"] == "waiting":
                    slot["state"] = "not run"
            self.result.update(state="interrupted", finished=_now())
            self._write()
            self._say(f"Interrupted. What finished is in {self.path}")
            self._dashboard()
            return 130
        self.result.update(state="finished", finished=_now())
        self._write()
        counts = self.result["counts"]
        self._say(f"Done: {counts['records']} of {counts['entries']} genome(s) have a partner record.\n  {self.path}")
        self._dashboard()
        return 0 if counts["records"] == counts["entries"] else 1


def _interrupt(_signum, _frame) -> None:
    raise KeyboardInterrupt


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="genomelens.py batch", description=(__doc__ or "").splitlines()[0])
    ap.add_argument("manifest", type=Path, metavar="MANIFEST",
                    help="a text file, one genome per line: its path, or a label, a tab and its path")
    ap.add_argument("--options", type=Path, default=None, metavar="FILE.json",
                    help="a JSON object of the local page's options, applied to every genome (default: none, no AI)")
    ap.add_argument("--no-dashboard", action="store_true",
                    help="do not write the cohort dashboard (dashboard.html and dashboard.json: counts, shares and quartiles, no genome in them) beside the result")
    ap.add_argument("--runs-dir", default=None, metavar="DIR",
                    help="where runs are kept (default: GENOMELENS_PRIVATE_RUN_DIR, else private_runs/ under "
                         "GENOMELENS_HOME or this checkout); the result goes in DIR/batches/<batch id>")
    args = ap.parse_args(argv)
    umask = os.umask(0o077)                                     # everything a run writes is readable by this user only
    try:
        return _main(args)
    finally:
        os.umask(umask)


def _main(args: argparse.Namespace) -> int:
    entries, problems = read_manifest(args.manifest)
    options, option_problems = read_options(args.options)
    problems += option_problems
    if problems:
        print("ERROR: the batch did not start; nothing was made:", *problems, sep="\n  ", file=sys.stderr)
        return 2
    try:
        store = RunStore(runs_root(args.runs_dir))
        lock = store.claim()
    except (UnsafeRunRoot, ServerBusy) as e:
        print(f"ERROR: {e}", file=sys.stderr)
        return 2
    runner = None
    previous = signal.signal(signal.SIGTERM, _interrupt)
    try:
        store.mark_interrupted()
        digest = hashlib.sha256(args.manifest.read_bytes()).hexdigest()
        runner = Runner(store)
        return Batch(store, entries, options, digest, dashboard=not args.no_dashboard).run(runner)
    finally:
        signal.signal(signal.SIGTERM, previous)
        if runner is not None:
            runner.stop()
        lock.release()


__all__ = ["BATCH_VERSION", "MAX_LABEL", "RESULT_NAME", "WRITER_ID", "Batch", "Entry", "main", "read_manifest",
           "read_options"]
