# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The weekly re-analysis service: a sweep over the saved runs on this machine, and a "what changed" page for each (route 04, lane B, B19, 2026-11-24).

Status: used by tests only; not on the production path (`validation/production_reachability.json`).

WHAT IT COMPOSES. B6 (`risk/clinvar_refresh.py`) refreshes ClinVar and, once the refresh succeeds, re-checks every saved run against the new release, reading the current tables once per genome build. B1 (`risk/reanalysis.py`) is
the re-check, and since B8 it is complete: it also sees the alleles the run carried that ClinVar had not classified when the run was made, from the files the run kept. Each re-check writes `reanalysis.json` and
`reanalysis.html` into the run folder. Those answer "how does this run differ from ClinVar today". A weekly job also needs "what is NEW since the last time it looked", and nothing remembered the last time: every week the page showed the
whole cumulative list again, and a run re-checked against a release it had already seen was overwritten by a status line with no changes in it.

WHAT IT ADDS. After the sweep, for each run folder, this keeps a small history beside the snapshot (`reanalysis_history.json`) and writes `what_changed.html`:
  * NEW OR UPDATED AT THIS CHECK: a change that was not in the last check's list, or whose current ClinVar record moved since (a change is identified by its variant, its cause and its current classification, stars and zygosity);
  * STILL DIFFERENT: changes already reported, with the date each was first seen;
  * NO LONGER DIFFERENT: changes in the last check's list that are gone (a record that was reclassified back, or retired);
  * a history of the checks (date, ClinVar release, how many changed, how many new), and what the check could and could not see (B8's `sees` and `cannot_see`).
A check against a release the last check already used does not add a history line and does not wipe the page: it says "nothing newer" and keeps the last comparison. The history is the only memory, it lives in the run folder, and a run folder with
no history is simply treated as never checked: every change in its first check is new.

LOCAL ONLY, NOTHING OUTBOUND. The one network use in the whole job is the public ClinVar file's DOWNLOAD, by B6's `refresh`, which sends nothing about any run, and `--no-refresh` skips it, so a sweep can run with no network at all (a test
runs one with every socket refused). This module imports no network library, the page loads nothing from anywhere (no script, stylesheet, image or link), no variant, gene or path goes into the job's log (counts only), and nothing is
installed, notified or sent. The history and the page hold a person's findings: they are written through `core.artifact_emission` as private, ignored by git and refused by the privacy guard, and the run folders are always named by whoever
schedules the job (nothing here has a default root).

    python -m risk.reanalysis_service --runs DIR [DIR ...]        refresh ClinVar, re-check the runs under each DIR, write the pages
    python -m risk.reanalysis_service --no-refresh --runs DIR     re-check against the tables as they are (no network)
"""
from __future__ import annotations

import argparse
import datetime as _dt
import json
import sys
from collections.abc import Callable, Iterable, Mapping
from pathlib import Path
from typing import Any

from risk import clinvar_refresh as CR
from risk import reanalysis as R

HISTORY_NAME = "reanalysis_history.json"
PAGE_NAME = "what_changed.html"
SCHEMA = 1
WRITER_ID = "risk.reanalysis_service"
#: the history keeps this many checks (three years of weekly ones); the first-seen dates of the changes still listed are kept whatever its length
MAX_CHECKS = 156
#: a status in which a comparison was made; any other (same release, older table, no table) leaves the last comparison in place
COMPARED = "compared"


def change_key(row: Mapping[str, Any]) -> str:
    """What identifies one change across checks: the variant, why it changed, and where ClinVar now has it. A record that moves again (its stars, its classification) is a new key, so it is reported again."""
    cur = row.get("current_record") or {}
    return "|".join(str(x) for x in (row.get("variant"), row.get("cause"), cur.get("kind"), cur.get("significance"), cur.get("stars"), cur.get("zygosity")))


def _fresh() -> dict[str, Any]:
    return {"schema": SCHEMA, "first_seen": {}, "checks": [], "last_compared": None}


def load_history(run_dir: Path | str) -> dict[str, Any]:
    """The run folder's history, or a fresh one when there is none or it cannot be read (the next check then reports every change as new)."""
    try:
        h = json.loads((Path(run_dir) / HISTORY_NAME).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return _fresh()
    return h if isinstance(h, dict) and h.get("schema") == SCHEMA else _fresh()


def record_check(run_dir: Path | str, res: Mapping[str, Any], *, today: str) -> dict[str, Any]:
    """Fold one re-check result into the run's history. Returns the history (not written) and, under `"delta"`, what changed since the last comparison."""
    hist = load_history(run_dir)
    status = str(res.get("status") or "")
    cur = res.get("current") or {}
    release = cur.get("clinvar")
    checks: list[dict[str, Any]] = hist["checks"]
    entry: dict[str, Any] = {"date": today, "status": status, "clinvar": release}
    delta: dict[str, Any] = {"status": status, "changes": None, "new": None, "resolved": None}
    last = hist.get("last_compared")
    if status != COMPARED:
        checks.append(entry)
        del checks[:-MAX_CHECKS]
        return {**hist, "delta": delta}
    rows = list(res.get("changes") or [])
    keys = {change_key(r): r for r in rows}
    if last and last.get("clinvar") == release:
        # the same release again (a re-run, or a second job): nothing is new that was not new the first time, and no line is added to the history
        new_keys, resolved_keys = list(last.get("new_keys") or []), list(last.get("resolved_keys") or [])
        repeat = True
    else:
        before = set((last or {}).get("keys") or [])
        new_keys = sorted(k for k in keys if k not in before)
        resolved_keys = sorted(k for k in before if k not in keys)
        repeat = False
    for k in keys:
        hist["first_seen"].setdefault(k, today)
    # the rows that dropped out are the last comparison's rows for the keys now gone; on a repeat of the same release the list the first check made is kept as it was
    gone_rows = dict((last or {}).get("resolved_rows") or {}) if repeat else {k: r for k, r in ((last or {}).get("rows_by_key") or {}).items() if k in resolved_keys}
    hist["last_compared"] = {
        "date": today if not repeat else (last or {}).get("date", today), "clinvar": release, "keys": sorted(keys), "new_keys": new_keys, "resolved_keys": resolved_keys,
        "rows_by_key": {k: _slim(r) for k, r in keys.items()}, "resolved_rows": {k: _slim(r) for k, r in gone_rows.items()},
        "news": len(res.get("news") or []), "counts": res.get("counts") or {}, "gene_status_changes": res.get("gene_status_changes") or [],
        "saved": res.get("saved") or {}, "current": cur, "sees": res.get("sees") or [], "cannot_see": res.get("cannot_see") or [], "disclaimer": res.get("disclaimer"),
        "status_text": res.get("status_text"),
    }
    entry.update(changes=len(keys), new=len(new_keys), resolved=len(resolved_keys))
    if not repeat:
        checks.append(entry)
        del checks[:-MAX_CHECKS]
    delta.update(changes=len(keys), new=len(new_keys), resolved=len(resolved_keys), repeat=repeat)
    return {**hist, "delta": delta}


def _slim(r: Mapping[str, Any]) -> dict[str, Any]:
    return {k: r.get(k) for k in ("gene", "variant", "cause", "cause_text", "direction", "saved_record", "current_record")}


def _e(x: object) -> str:
    return R._e(x)


def _row(key: str, r: Mapping[str, Any], seen: str | None, css: str = "") -> str:
    return (f"<tr class='{css}'><td>{_e(r.get('gene'))}</td><td><code>{_e(r.get('variant'))}</code></td><td>{R._cell(r.get('saved_record'))}</td>"
            f"<td>{R._cell(r.get('current_record'))}</td><td>{_e(R._DIRECTION_TEXT.get(str(r.get('direction')), r.get('direction')))}</td>"
            f"<td>{_e(r.get('cause_text'))}</td><td>{_e(seen or '')}</td></tr>")


def _table(rows_html: str, empty: str, last_col: str) -> str:
    if not rows_html:
        return f"<p class='muted'>{_e(empty)}</p>"
    return (f"<table><tr><th>Gene</th><th>Variant</th><th>Earlier run</th><th>Now</th><th>Change</th><th>Why</th><th>{_e(last_col)}</th></tr>{rows_html}</table>")


def render_page(run_dir: Path | str, hist: Mapping[str, Any], res: Mapping[str, Any], *, today: str) -> str:
    """The standalone page. It loads nothing from anywhere: no script, style sheet, image or link."""
    last = hist.get("last_compared") or {}
    first = hist.get("first_seen") or {}
    rows = last.get("rows_by_key") or {}
    new_keys = set(last.get("new_keys") or [])
    new_html = "".join(_row(k, rows[k], first.get(k), "news") for k in sorted(new_keys) if k in rows)
    still_html = "".join(_row(k, r, first.get(k)) for k, r in sorted(rows.items()) if k not in new_keys)
    gone = last.get("resolved_rows") or {}
    gone_html = "".join(_row(k, r, first.get(k)) for k, r in sorted(gone.items()))
    checks = "".join(f"<tr><td>{_e(c.get('date'))}</td><td>{_e(c.get('clinvar') or 'not recorded')}</td><td>{_e(c.get('status'))}</td>"
                     f"<td>{_e('' if c.get('changes') is None else c.get('changes'))}</td><td>{_e('' if c.get('new') is None else c.get('new'))}</td></tr>"
                     for c in reversed(hist.get("checks") or []))
    sv, cu = last.get("saved") or {}, last.get("current") or {}
    limits = "".join(f"<li>{_e(c.get('text'))}</li>" for c in last.get("cannot_see") or [])
    sees = "".join(f"<li>{_e(t)}</li>" for t in last.get("sees") or [])
    genes = "".join(f"<li>{_e(g.get('gene'))}: {_e(g.get('from'))} → {_e(g.get('to'))}</li>" for g in last.get("gene_status_changes") or [])
    status_now = _e(res.get("status_text") or "")
    body = ""
    if last:
        # the lists are the last COMPARISON's: a check against a release already seen, or with no newer release, keeps them and says which check they come from
        when = "this check" if last.get("date") == today else f"the check of {last.get('date')}"
        body = (f"<h2>New or updated at {_e(when)} ({len(new_keys & set(rows))})</h2>{_table(new_html, 'Nothing new at that check.', 'First seen')}"
                f"<h2>Changed earlier, still different from the original run ({len(set(rows) - new_keys)})</h2>"
                f"{_table(still_html, 'No earlier change is still standing.', 'First seen')}"
                f"<h2>No longer different ({len(gone)})</h2>{_table(gone_html, 'Nothing has dropped out of the list.', 'First seen')}")
        if genes:
            body += f"<h2>Actionable genes whose status changed</h2><p class='muted'>Coverage counts are the earlier run's.</p><ul>{genes}</ul>"
    return f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>What changed</title>
<style>
body{{font-family:-apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,sans-serif;color:#1f2328;background:#fff;max-width:980px;margin:0 auto;padding:24px 16px;line-height:1.5}}
h1{{font-size:1.5em;margin:0 0 4px}} h2{{font-size:1.1em;margin:22px 0 6px}}
.muted{{color:#5b6673}} .status{{background:#f0f7ff;border-left:4px solid #0969da;padding:10px 14px;margin:14px 0}}
.limits{{background:#fff8e6;border-left:4px solid #d29922;padding:10px 14px;margin:18px 0}}
table{{width:100%;border-collapse:collapse;font-size:.9em}} th,td{{text-align:left;padding:6px 8px;border-bottom:1px solid #e3e6ea;vertical-align:top}}
tr.news td{{background:#fff5f5}} code{{font-size:.95em}}
@media (prefers-color-scheme:dark){{body{{background:#0d1117;color:#e6edf3}} .muted{{color:#9aa4b2}} .status{{background:#0f2238}} .limits{{background:#2b2111}} tr.news td{{background:#2d1517}} th,td{{border-color:#30363d}}}}
</style></head><body>
<h1>What changed in {_e(Path(run_dir).name)}</h1>
<p class="muted">Checked on {_e(today)}. The variants saved by the run of {_e(sv.get('generated'))} (ClinVar {_e(sv.get('clinvar'))}) against ClinVar {_e(cu.get('clinvar'))},
without reading the genome again.</p>
<div class="status">{status_now}</div>
{body}
<h2>The checks so far</h2>
<table><tr><th>Date</th><th>ClinVar release</th><th>Result</th><th>Changed</th><th>New</th></tr>{checks}</table>
{('<h2>What this check could see</h2><ul>' + sees + '</ul>') if sees else ''}
<div class="limits"><h2 style="margin-top:0">What this check cannot see</h2><ul>{limits}</ul></div>
<p class="muted">{_e(last.get('disclaimer') or res.get('disclaimer'))}</p>
<p class="muted">Written on this machine by the weekly check. Nothing in this page was sent anywhere, and the page loads nothing from anywhere; it holds findings from a genome, so keep it with the run.</p>
</body></html>
"""


def write_outputs(run_dir: Path | str, hist: Mapping[str, Any], html_text: str) -> tuple[Path, Path]:
    """`reanalysis_history.json` and `what_changed.html` beside the snapshot, as private as the re-check's own files."""
    from core.artifact_emission import ArtifactKind, ArtifactSensitivity, emit_json, emit_text
    d = Path(run_dir)
    state = {k: v for k, v in hist.items() if k != "delta"}
    j = emit_json(d / HISTORY_NAME, state, indent=1, default=str, writer_id=WRITER_ID, artifact_kind=ArtifactKind.RUN_DIAGNOSTIC,
                  sensitivity=ArtifactSensitivity.MAY_CONTAIN_GENOMIC_OR_HEALTH)
    h = emit_text(d / PAGE_NAME, html_text, writer_id=WRITER_ID, artifact_kind=ArtifactKind.HTML_REPORT, sensitivity=ArtifactSensitivity.MAY_CONTAIN_GENOMIC_OR_HEALTH)
    return j, h


def check_folder(run_dir: Path | str, res: Mapping[str, Any], *, today: str) -> dict[str, Any]:
    """Update one run folder's history and page from its re-check result; returns the counts."""
    R.establish_for([run_dir])
    hist = record_check(run_dir, res, today=today)
    page = render_page(run_dir, hist, res, today=today)
    write_outputs(run_dir, hist, page)
    return hist["delta"]


def run(roots: Iterable[str | Path], *, refresh: bool = True, force: bool = False, today: str | None = None,
        log: Callable[[str], None] = CR.stamped) -> dict[str, Any]:
    """Refresh ClinVar (unless told not to), re-check every saved run under the roots, and write each run's history and page. One run that cannot be read or re-checked is reported and the sweep goes on.

    The log gets counts and statuses only: never a gene, a variant or a path inside a run."""
    today = today or _dt.date.today().isoformat()
    if refresh:
        log("ClinVar refresh starting")
        if not CR.refresh(force=force, log=log):
            log("ClinVar refresh INCOMPLETE; saved runs are not re-checked this time")
            return {"status": "refresh_incomplete", "date": today, "runs": []}
    folders = CR.find_run_folders(roots)
    log(f"Re-checking {len(folders)} saved run(s)")
    rows = CR.sweep(folders, write=True, log=lambda _m: None)          # B6's re-check; its per-run lines name paths, so the service logs its own
    out: list[dict[str, Any]] = []
    for row in rows:
        d = Path(row["run_dir"])
        if row.get("status") in ("unreadable", "failed"):
            out.append(dict(row))
            continue
        try:
            res = json.loads((d / R.JSON_NAME).read_text(encoding="utf-8"))
            delta = check_folder(d, res, today=today)
        except Exception as e:             # one folder must not stop the sweep
            out.append({"run_dir": str(d), "status": "service_failed", "reason": f"{type(e).__name__}: {e}"})
            continue
        out.append({**row, **{k: v for k, v in delta.items() if k != "status"}})
    summary = {"status": "done", "date": today, "runs": out}
    log(_digest(out))
    return summary


def _digest(rows: list[Mapping[str, Any]]) -> str:
    """One line for the job's log: how many runs ended in each state and how many changes are new. No run's name, gene or variant."""
    if not rows:
        return "Done: nothing to re-check"
    by: dict[str, int] = {}
    for r in rows:
        by[str(r.get("status"))] = by.get(str(r.get("status")), 0) + 1
    new = sum(int(r.get("new") or 0) for r in rows)
    return "Done: " + ", ".join(f"{s} {n}" for s, n in sorted(by.items())) + f"; {new} change(s) new at this check"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="python -m risk.reanalysis_service",
                                 description="Refresh ClinVar, re-check the saved runs under the given folders, and write a 'what changed' page in each.")
    ap.add_argument("--runs", nargs="*", default=[], metavar="DIR", help="folders that hold run folders (searched a few levels down); there is no default")
    ap.add_argument("--force", action="store_true", help="rebuild the tables even if NCBI has nothing newer")
    ap.add_argument("--no-refresh", action="store_true", help="skip the refresh: no network is used at all; re-check against the tables as they are")
    ap.add_argument("--date", default=None, metavar="YYYY-MM-DD", help="the date to record for this check (default: today)")
    a = ap.parse_args(argv)
    res = run(a.runs, refresh=not a.no_refresh, force=a.force, today=a.date)
    return 1 if res["status"] == "refresh_incomplete" else 0


if __name__ == "__main__":
    sys.exit(main())
