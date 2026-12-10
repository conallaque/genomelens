# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""First-run reference data: what is missing, and a download only the person starts (C10, 2026-11-23).

Layer: L5 entry, beside `serve/runs.py`. A fresh install, a desktop app's first launch, has none of the reference data the
analysis reads (the GRCh38 genome, ClinVar, AlphaMissense, gnomAD, the PGS Catalog scores), and the program never
downloads anything on its own. This module tells a program or a page what is missing and what each piece costs, and, when
the person says so, runs `genomelens setup` for exactly the pieces they named.

WHAT IS MISSING comes from `setup.py`'s own read-only check (`check_reference_assets`, the same list `genomelens setup
--check` prints), never from a copy of its logic, so the two cannot disagree; the sizes are the ones `setup.py` states
for each download. `status()` opens no network connection and writes nothing.

A DOWNLOAD starts only from `SetupJob.start`, which refuses anything the caller did not spell out: a list of options from
`ALLOWED_OPTIONS` (the ones the analysis reads; not the 3 GB Beagle panels, not CADD's 81 GB, not `--all`) and
`confirm=True`. One download at a time, in its own process group so it can be stopped whole, started through the program's
own entry point as a run is (`setup_command`): `genomelens setup <options>`, so the download logic is `setup.py`'s,
untouched. Its output is kept in memory (the last lines), never in a file: it names public files and sizes, nothing about a
person or a genome. Nothing here runs a download on its own, at import or when asked for the status.
"""
from __future__ import annotations

import collections
import contextlib
import datetime as _dt
import email.utils
import io
import json
import os
import re
import subprocess
import sys
import threading
import time
from pathlib import Path
from typing import Any

from core import paths
from serve.runs import ROOT, _now, _stop_group, run_env

#: The `setup.py` options a first run may start: the pieces the analysis reads. Each is spelled out by the caller.
ALLOWED_OPTIONS = ("--genome", "--clinvar", "--clinvar-refresh", "--alphamissense", "--gnomad", "--pgs")

#: What `setup.py` itself says each costs (its help text and docstrings; "not stated" where it says nothing).
SIZES = {
    "--genome": "about 0.9 GB to download, 3.1 GB on disk",
    "--clinvar": "about 380 MB when ClinVar has a newer release",
    "--clinvar-refresh": "about 380 MB",
    "--alphamissense": "about 0.6 GB",
    "--gnomad": "size not stated by setup.py",
    "--pgs": "about 200 MB",
}

_OPTION_IN_LABEL = re.compile(r"\(setup\.py (--[a-z-]+)\)")
_TAIL_LINES = 200


def status() -> dict[str, Any]:
    """What reference data is present now, from `setup.py`'s read-only check: no download, no network, no file written."""
    import setup as reference_setup
    with contextlib.redirect_stdout(io.StringIO()):                    # the check prints its table; the caller wants data
        found = reference_setup.check_reference_assets()
    assets = []
    for label, present in found.items():
        named = _OPTION_IN_LABEL.search(label)
        option = named.group(1) if named else ("--clinvar-refresh" if "ClinVar" in label else "")
        assets.append({"name": _OPTION_IN_LABEL.sub("", label).strip(" ()") or label, "option": option,
                       "present": bool(present), "size": SIZES.get(option, "size not stated by setup.py")})
    missing = [a for a in assets if not a["present"]]
    return {"home": str(paths.home()), "reference_dir": str(paths.reference_dir()), "complete": not missing,
            "linked_folder": linked_folder(), "clinvar": clinvar_release(),
            "missing": sorted({a["option"] for a in missing if a["option"] in ALLOWED_OPTIONS}), "assets": assets}


def clinvar_release(today: _dt.date | None = None) -> dict[str, Any]:
    """The ClinVar release the reference data holds, read from the metadata file beside the table (`clinvar_plp_grch38.meta.json`, else GRCh37's):
    {release: "YYYY-MM-DD" or None, age_days: int or None, rows: int or None}. The release is the date ClinVar's server gave its file (`source_last_modified`),
    which is when NCBI published it; ClinVar publishes about once a week. No network and nothing written; a missing or unreadable file gives Nones."""
    today = today or _dt.date.today()
    for build in ("grch38", "grch37"):
        try:
            meta = json.loads((paths.reference_dir() / "clinvar" / f"clinvar_plp_{build}.meta.json").read_text())
            released = email.utils.parsedate_to_datetime(str(meta.get("source_last_modified"))).date()
        except (OSError, ValueError, TypeError):
            continue
        rows = meta.get("rows")
        return {"release": released.isoformat(), "age_days": max(0, (today - released).days), "rows": rows if isinstance(rows, int) else None}
    return {"release": None, "age_days": None, "rows": None}


def linked_folder() -> str | None:
    """The folder `<home>/reference` points at when the person chose to use reference data they already have, else None."""
    reference = paths.reference_dir()
    return str(reference.resolve()) if reference.is_symlink() else None


def link_existing(folder: Any, confirm: Any, job: SetupJob | None = None) -> dict[str, Any]:
    """Use reference data the person already has: make `<home>/reference` a link to their folder (C10, 2026-11-24).

    The person's folder is only READ: nothing is copied, moved, renamed or written into it, here or by a download later (a
    download is refused while the data is linked, `SetupJob.start`). Only the link itself is made, and only in the place the app
    keeps its own reference data, and only when that place is empty or already a link (a link is replaced; a folder that holds
    files is never touched). It needs `confirm: True`, an absolute path to a folder that exists, and at least one piece the
    analysis reads in it; if the folder has none, but has a `reference` folder that does, that one is used. A link made for
    a folder with nothing in it is taken away again."""
    if confirm is not True:
        raise SetupError("A folder is linked only when the request says confirm: true, after the person has been shown which "
                         "folder will be read.")
    if not isinstance(folder, str) or not folder.strip():
        raise SetupError("Give the full path of the folder that holds the reference data.")
    if job is not None and job.running():
        raise SetupError("A download is running into the reference folder; wait for it, or stop it, before choosing another folder.")
    target = _existing_folder(folder.strip())
    reference = paths.reference_dir()
    own = paths.home().resolve()
    if target == own or target == own / "reference" or own / "reference" in target.parents:
        raise SetupError("That is the folder GenomeLens keeps its own data in; choose the folder that holds your reference data.")
    if reference.exists() and not reference.is_symlink() and (not reference.is_dir() or any(reference.iterdir())):
        raise SetupError(f"{reference} already holds files, and GenomeLens does not replace a folder that has files in it. "
                         "Move or remove them yourself first, or keep using what is there.")
    for candidate in [target, *([target / "reference"] if (target / "reference").is_dir() else [])]:
        previous = os.readlink(reference) if reference.is_symlink() else None
        reference.parent.mkdir(parents=True, exist_ok=True)
        if reference.is_symlink():
            reference.unlink()
        elif reference.exists():
            reference.rmdir()                                           # empty (checked above), never a folder with files
        reference.symlink_to(candidate, target_is_directory=True)
        try:
            found = status()
        except Exception:
            _undo_link(reference, previous)                             # the check itself failed: leave things as they were
            raise
        if any(a["present"] for a in found["assets"]):
            return {**found, "linked": str(candidate)}
        _undo_link(reference, previous)                                 # nothing there: take our link away again
    raise SetupError(f"No reference data the analysis reads was found in {target}. Choose the folder that holds the genome, "
                     "ClinVar, AlphaMissense, gnomAD or PGS files (for the usual layout, the one named reference).")


def _undo_link(reference: Path, previous: str | None) -> None:
    """Remove the link just made and put back the one that was there before it, if there was one."""
    reference.unlink()
    if previous is not None:
        reference.symlink_to(previous, target_is_directory=True)


def unlink_existing(job: SetupJob | None = None) -> dict[str, Any]:
    """Stop using a linked folder: remove the link and nothing else. A real folder at `<home>/reference` is never removed."""
    reference = paths.reference_dir()
    if job is not None and job.running():
        raise SetupError("A download is running; wait for it, or stop it, first.")
    if not reference.is_symlink():
        raise SetupError("The reference data is not linked from another folder, so there is nothing to stop using.")
    reference.unlink()
    return status()


def _existing_folder(text: str) -> Path:
    """A path the person typed, as an absolute, resolved folder that exists; SetupError otherwise."""
    path = Path(text).expanduser()
    if not path.is_absolute():
        raise SetupError("Give the full path of the folder (it starts with / or ~).")
    if not path.is_dir():
        raise SetupError(f"{path} is not a folder that exists.")
    return path.resolve()


def setup_command(options: list[str]) -> list[str]:
    """How a download is started: the program's own entry point, as a run is (`serve/runs.py::worker_command`)."""
    if getattr(sys, "frozen", False):
        return [sys.executable, "setup", *options]
    return [sys.executable, "-m", "genomelens", "setup", *options]


class SetupError(ValueError):
    """A download the caller did not spell out, or cannot start now."""


class SetupJob:
    """At most one `genomelens setup` process at a time, its last output lines, and how it ended."""

    def __init__(self) -> None:
        self.lock = threading.Lock()
        self.proc: subprocess.Popen | None = None
        self.tail: collections.deque[str] = collections.deque(maxlen=_TAIL_LINES)
        self.info: dict[str, Any] = {"state": "idle"}

    def start(self, options: Any, confirm: Any) -> dict[str, Any]:
        """Start the download of exactly `options`, once `confirm` is True; raise `SetupError` otherwise."""
        if confirm is not True:
            raise SetupError("A download starts only when the request says confirm: true, after the person has been shown "
                             "what is fetched and how large it is (GET /v1/setup).")
        if (not isinstance(options, list) or not options or not all(isinstance(o, str) for o in options)
                or len(set(options)) != len(options)):
            raise SetupError("Name the pieces to download as a list of options, each once.")
        refused = [o for o in options if o not in ALLOWED_OPTIONS]
        if refused:
            raise SetupError(f"Not offered here: {', '.join(refused)}. The options are {', '.join(ALLOWED_OPTIONS)}.")
        if (folder := linked_folder()) is not None:
            raise SetupError(f"The reference data is linked from {folder}, which GenomeLens only reads and never writes to. To add or "
                             "update pieces there, run `genomelens setup` yourself in a terminal; or stop using that folder first.")
        with self.lock:
            if self.proc is not None and self.proc.poll() is None:
                raise SetupError("A download is already running; wait for it, or cancel it.")
            self.tail.clear()
            self.proc = subprocess.Popen(setup_command(options), cwd=str(ROOT), stdout=subprocess.PIPE,
                                         stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL, env=run_env(), text=True,
                                         errors="replace", start_new_session=True)
            self.info = {"state": "running", "options": list(options), "started": _now(), "pid": self.proc.pid,
                         "download": [f"{o}: {SIZES[o]}" for o in options]}
            threading.Thread(target=self._read, args=(self.proc,), name="genomelens-setup", daemon=True).start()
            return self.snapshot()

    def _read(self, proc: subprocess.Popen) -> None:
        for line in proc.stdout or ():
            self.tail.append(line.rstrip("\n"))
        code = proc.wait()
        with self.lock:
            if self.proc is proc:
                self.info.update(state=("canceled" if self.info.get("cancel_requested") else
                                        "succeeded" if code == 0 else "failed"), exit_code=code, finished=_now())

    def running(self) -> bool:
        return self.proc is not None and self.proc.poll() is None

    def cancel(self) -> dict[str, Any]:
        with self.lock:
            proc = self.proc
            if proc is None or proc.poll() is not None:
                raise SetupError("No download is running.")
            self.info["cancel_requested"] = True
        _stop_group(proc)
        return self.wait(10)

    def wait(self, seconds: float) -> dict[str, Any]:
        """The job's state once it has ended, or after `seconds`."""
        deadline = time.time() + seconds
        while time.time() < deadline and self.info.get("state") == "running":
            time.sleep(0.05)
        return self.snapshot()

    def snapshot(self) -> dict[str, Any]:
        return {**self.info, "output": list(self.tail)}

    def stop(self) -> None:
        """Stop a running download when the server stops (it would go on with no page)."""
        proc = self.proc
        if proc is not None and proc.poll() is None:
            with contextlib.suppress(OSError):
                os.killpg(proc.pid, 15)


__all__ = ["ALLOWED_OPTIONS", "SIZES", "SetupError", "SetupJob", "setup_command", "status"]
