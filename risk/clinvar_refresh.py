# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The scheduled ClinVar refresh, and a re-check of every saved run after it.

Status: used by tests only; not on the production path (`validation/production_reachability.json`).

ROUTE 04 (variant monitoring), lane B milestone B6, 2026-11-23. The weekly job on the project's machine runs
`python3 setup.py --clinvar` (decision D-033). This is a tracked entry point for the same refresh that also does what the
refresh is for: once ClinVar has moved, every saved run is re-checked against the new release without reading a genome.

    python -m risk.clinvar_refresh --runs DIR [DIR ...]      refresh ClinVar, then re-check the runs under each DIR
    python -m risk.clinvar_refresh --no-refresh --runs DIR   re-check only (the tables as they are)
    python -m risk.clinvar_refresh --force ...               rebuild the tables even if NCBI has nothing newer

What it does, in order:
  1. `setup.setup_clinvar(force)`, called as it is: the download, the Last-Modified check, the archive of the release
     being replaced (`variant_watch.archive_table`) and the distill all stay where they are. Its log lines are
     timestamped here. Unlike `setup.py`'s own command line, this never rewrites `reference/setup_manifest.json`.
  2. When the refresh succeeds, every run folder under the given roots that holds a `variant_watch.json` is re-checked
     by `risk.reanalysis`: the current tables are read once per genome build for all of them, and each folder gets its
     `reanalysis.json` and `reanalysis.html`. A folder that cannot be re-checked is reported and the sweep goes on.

Nothing is installed by this module. The launchd and systemd templates in `tools/scheduling/` run it weekly; installing
one is the project's step. Run folders hold findings from a genome: the roots are always given by whoever schedules it, and
nothing here has a default root.
"""
from __future__ import annotations

import argparse
import datetime as _dt
import os
import sys
from collections.abc import Callable, Iterable
from pathlib import Path

from risk import reanalysis as R

#: How deep below a root a run folder may sit (a root of runs, each with its own folder, is depth 1).
MAX_DEPTH = 4
_SKIP_DIRS = {".git", ".single_sample_view", "__pycache__", "node_modules"}


def stamped(msg: str) -> None:
    """One log line with a timestamp; the job's log had none, so a reader could not tell one week's run from another."""
    print(f"[{_dt.datetime.now():%Y-%m-%d %H:%M:%S}] {msg}", flush=True)


def refresh(force: bool = False, log: Callable[[str], None] = stamped) -> bool:
    """Run the existing `setup.setup_clinvar` unchanged, with its log lines routed through `log`. True on success,
    including "already up to date"."""
    import setup
    original = setup.log
    setup.log = log
    try:
        return bool(setup.setup_clinvar(force=force))
    finally:
        setup.log = original


def find_run_folders(roots: Iterable[str | Path], max_depth: int = MAX_DEPTH) -> list[Path]:
    """Every folder at most `max_depth` below a root that holds a saved snapshot, in path order."""
    found: set[Path] = set()
    for root in roots:
        base = Path(root).expanduser()
        if not base.is_dir():
            continue
        for here, dirs, files in os.walk(base):
            depth = len(Path(here).relative_to(base).parts)
            dirs[:] = [d for d in dirs if d not in _SKIP_DIRS and not d.startswith(".")] if depth < max_depth else []
            if R.SNAPSHOT_NAME in files:
                found.add(Path(here))
    return sorted(found)


def sweep(run_dirs: Iterable[Path], *, write: bool = True, log: Callable[[str], None] = stamped) -> list[dict]:
    """Re-check each run folder's saved snapshot against the current tables, read once per build. Returns one summary per
    folder: its status, how many changes and how many of them are ClinVar's own, or why it could not be re-checked."""
    folders = list(run_dirs)
    saved: dict[Path, dict] = {}
    out: list[dict] = []
    for d in folders:
        try:
            saved[d] = R.load_snapshot(d)
        except R.ReanalysisError as e:
            out.append({"run_dir": str(d), "status": "unreadable", "reason": str(e)})
            log(f"  {d}: not re-checked ({e})")
    keys: dict[str, set[str]] = {}
    for s in saved.values():
        keys.setdefault(R.saved_build(s), set()).update(R.saved_keys(s))
    records = {build: R.current_records(build, k) for build, k in keys.items()}
    if write and saved:
        R.establish_for(saved)
    for d, s in saved.items():
        try:
            res = R.reanalyze_snapshot(s, records[R.saved_build(s)], run_dir=d)   # with the files the run kept (B8)
            if write:
                R.write_outputs(d, res)
        except Exception as e:      # one folder must not stop the sweep; it is reported with its reason
            out.append({"run_dir": str(d), "status": "failed", "reason": f"{type(e).__name__}: {e}"})
            log(f"  {d}: re-check failed ({type(e).__name__}: {e})")
            continue
        row = {"run_dir": str(d), "status": res["status"], "changes": len(res["changes"]), "clinvar_changes": len(res["news"])}
        out.append(row)
        log(f"  {d}: {res['status']}" + (f", {row['changes']} changed, {row['clinvar_changes']} of them ClinVar's own"
                                          if res["status"] == "compared" else ""))
    return out


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="python -m risk.clinvar_refresh",
                                 description="Refresh ClinVar, then re-check the saved runs under the given folders.")
    ap.add_argument("--runs", nargs="*", default=[], metavar="DIR", help="folders that hold run folders (searched a few levels down)")
    ap.add_argument("--force", action="store_true", help="rebuild the tables even if NCBI has nothing newer")
    ap.add_argument("--no-refresh", action="store_true", help="skip the refresh; re-check against the tables as they are")
    a = ap.parse_args(argv)
    if not a.no_refresh:
        stamped("ClinVar refresh starting")
        if not refresh(force=a.force):
            stamped("ClinVar refresh INCOMPLETE; saved runs are not re-checked this time")
            return 1
    folders = find_run_folders(a.runs)
    stamped(f"Re-checking {len(folders)} saved run(s)" + ("" if a.runs else " (no --runs given)"))
    rows = sweep(folders)
    stamped("Done: " + ", ".join(f"{s} {sum(r['status'] == s for r in rows)}"
                                 for s in sorted({r["status"] for r in rows})) if rows else "Done: nothing to re-check")
    return 0


if __name__ == "__main__":
    sys.exit(main())
