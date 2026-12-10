# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Reanalysis: a past run's saved ClinVar snapshot re-checked against the current ClinVar release, without the genome.

ROUTE 04 (variant monitoring), lane B milestone B1, 2026-11-22. Every run saves `variant_watch.json` beside its report: the
ClinVar-classified variants the person carries, each with its zygosity, and the ClinVar release that classified them
(risk/variant_watch.py). This module reads that snapshot, looks each saved variant up in the current release's tables
(`variant_watch._lookup`), classifies it again by the screen's own rules (`risk.clinical_variants._classify`, then
`variant_watch.snapshot`), and labels every change by its cause with `variant_watch.diff`:

    python -m risk.reanalysis <run_dir>      writes <run_dir>/reanalysis.json and <run_dir>/reanalysis.html

The command line is the entry point until the product command (`genomelens reanalyze <run_dir>`) is wired to `main`.

WHAT IT CANNOT SEE. The snapshot keeps classified matches only, never the genome. A variant the person carries that ClinVar
had not classified when the run was made (no record, or a benign one) was never saved, so if ClinVar has since classified it,
this re-check cannot see it. Re-running the analysis on the original file can. `cannot_see` states this and the other limits
in every result, and the page prints them.

Educational screening, not a clinical test: a pathogenic match must be confirmed in an accredited laboratory, and a downgrade
should be discussed before changing anything done because of the earlier result.
"""
from __future__ import annotations

import argparse
import collections
import datetime as _dt
import gzip
import html
import json
import sys
from collections.abc import Iterable, Mapping
from pathlib import Path
from typing import Any

from risk import variant_watch as VW

SCHEMA = "reanalysis/1"
SNAPSHOT_NAME = "variant_watch.json"
JSON_NAME = "reanalysis.json"
HTML_NAME = "reanalysis.html"
WRITER_ID = "risk.reanalysis"

#: The input marker both sides of the diff carry. The re-labeled snapshot is built from the saved one, so the input is the
#: same by construction; an earlier run that recorded no input hash would otherwise read as a different input file.
SAME_SNAPSHOT = "reanalysis:same-saved-snapshot"

#: Cause labels in plain words, for the page and the console.
CAUSE_TEXT = {
    "CLINVAR_RECLASSIFIED": "ClinVar reclassified it",
    "CLINVAR_DROPPED": "ClinVar no longer lists it in the classes this screen reads",
    "CLINVAR_NEW_RECORD": "ClinVar has a new record for it",
    "ENGINE_CHANGE": "the same ClinVar record, read differently by this program",
    "UNATTRIBUTED": ("the release changed, but the earlier release's table is not archived, so a ClinVar change cannot be "
                     "told apart from a change in this program"),
    "INPUT_CHANGE": "a different input file",
}

#: What a saved snapshot cannot show, stated in every result. The first item is the one the route record names.
CANNOT_SEE = (
    ("newly_classified",
     "A variant you carry that ClinVar had not classified when the earlier run was made (no record, or a benign one) was not "
     "saved, because the snapshot keeps classified matches only, never the genome. If ClinVar has since classified such a "
     "variant as pathogenic, likely pathogenic, uncertain or conflicting, this re-check cannot see it. Re-running the "
     "analysis on the original file can."),
    ("zero_star",
     "Pathogenic records with no review stars were not saved, because the screen does not report them (apart from the "
     "corneal genes listed for the keratoconus assessment). If such a record has since gained a review star, this re-check "
     "cannot see it."),
    ("coverage",
     "How much of each actionable gene was checked is the earlier run's count, made against the pathogenic sites ClinVar "
     "knew then. Sites ClinVar has added since were never checked against your genome."),
)
NO_WATCH_ENTRIES = (
    "watch_table",
    "No uncertain or conflicting variants outside the actionable genes were saved. Either none matched, or the earlier run "
    "had no watch table (built by `python setup.py --clinvar-refresh`); the snapshot does not record which. A later "
    "reclassification of such a variant cannot be seen here.")
#: The one limit left when the run kept its carried alleles and its readable stretches (B8).
CANNOT_SEE_WITH_CARRIED_COVERAGE = (
    "An insertion or deletion ClinVar has added since the run can be seen only if you carry it: the stretches the run read show "
    "the absence of single-base variants, not of insertions or deletions. Variants the earlier run could not read at all (low "
    "depth, no call) are still unknown.")

DISCLAIMER = (
    "Educational screening against ClinVar, not a clinical diagnostic test. A newly pathogenic match must be confirmed in an "
    "accredited laboratory and discussed with a genetic counselor; discuss a downgrade before changing anything you did "
    "because of the earlier result.")


class ReanalysisError(Exception):
    """The run folder holds no usable snapshot."""


# ── reading ─────────────────────────────────────────────────────────────────────────────────────────────────────────────────
def load_snapshot(run_dir: Path | str) -> dict:
    """The saved `variant_watch.json` of a run folder."""
    path = Path(run_dir) / SNAPSHOT_NAME
    if not path.is_file():
        raise ReanalysisError(f"no {SNAPSHOT_NAME} in {run_dir}: this folder is not a run made with the variant watch "
                              "(2026-10-19 or later), so there is nothing saved to re-check")
    try:
        saved = json.loads(path.read_text())
    except (OSError, ValueError) as e:
        raise ReanalysisError(f"{path} could not be read: {e}") from e
    if not isinstance(saved, dict) or saved.get("schema") != VW.SCHEMA:
        raise ReanalysisError(f"{path} is not a {VW.SCHEMA} snapshot")
    return saved


def saved_build(saved: Mapping[str, Any]) -> str:
    """The genome build the earlier run used, so a GRCh37 run is checked against the GRCh37 tables."""
    return str((saved.get("clinvar") or {}).get("build") or "grch38")


def saved_keys(saved: Mapping[str, Any]) -> set[str]:
    return set((saved.get("matches") or {}).keys())


def live_tables(build: str) -> tuple[Path, Path]:
    """The current release's main and watch tables (either may be absent)."""
    from risk.clinical_variants import CLINVAR_DIR
    return CLINVAR_DIR / f"clinvar_plp_{build}.tsv.gz", CLINVAR_DIR / f"clinvar_watch_{build}.tsv.gz"


def current_records(build: str, keys: Iterable[str]) -> dict[str, dict]:
    """Each key's record in the current release, with the table that answered (one pass over both tables). A caller re-checking
    many run folders can collect their keys, call this once, and pass the result to `reanalyze_snapshot`."""
    return VW._lookup(list(live_tables(build)), set(keys), detail=True)


# ── what the run kept in place of the genome (2026-11-23, lane B, B8) ─────────────────────────────────────────────────────
def _sha256(path: Path) -> str:
    import hashlib
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def carried_files(run_dir: Path | str | None, saved: Mapping[str, Any]) -> dict:
    """The run's carried-variant and readable-interval files, each used only when it is the file the run wrote (its SHA-256
    matches the snapshot's pointer): {"carried": Path or None, "readable": Path or None, "reasons": [...]}."""
    out: dict[str, Any] = {"carried": None, "readable": None, "reasons": []}
    ptr = saved.get("carried_variants") or {}
    if not ptr or run_dir is None:
        out["reasons"].append("the run kept no carried-variant file (runs before 2026-11-23, or a file with no sample column)")
        return out
    for slot, sub in (("carried", ptr), ("readable", ptr.get("readable_intervals") or {})):
        if not sub:
            if slot == "readable":
                out["reasons"].append("the input had no reference blocks, so the run kept no readable stretches")
            continue
        path = Path(run_dir) / str(sub.get("file") or "")
        if not path.is_file():
            out["reasons"].append(f"{path.name} is not in the run folder")
        elif _sha256(path) != sub.get("sha256"):
            out["reasons"].append(f"{path.name} is not the file this run wrote (its checksum differs), so it is not used")
        else:
            out[slot] = path
    return out


_TABLE_CACHE: dict = {}


def _main_table(build: str) -> dict:
    """The current main table as the screen loads it, cached by file identity for a sweep over many run folders."""
    from risk.clinical_variants import load_clinvar_table
    path = live_tables(build)[0]
    st = path.stat()
    ident = (str(path), st.st_mtime_ns, st.st_size)
    if _TABLE_CACHE.get("ident") != ident:
        _TABLE_CACHE.update(ident=ident, table=load_clinvar_table(build) or {})
    return _TABLE_CACHE["table"]


def carried_records(build: str, path: Path) -> tuple[dict[str, dict], dict[str, str]]:
    """Every allele in a carried-variant file that has a record in the current release, in `_lookup(detail=True)`'s shape, and
    each one's zygosity. One pass over the file; the tables are the screen's own (main table first, then the watch index)."""
    table, watch = _main_table(build), VW.load_watch_index(build)
    recs: dict[str, dict] = {}
    zygs: dict[str, str] = {}
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 5:
                continue
            k = (p[0], int(p[1]), p[2], p[3])
            key = f"{p[0]}:{p[1]}:{p[2]}:{p[3]}"
            t = table.get(k)
            if t is not None:
                recs[key] = {"significance": t["sig"], "stars": t["stars"], "gene": t["gene"], "is_vus": t["is_vus"],
                             "table": "main", "condition": t["condition"]}
            elif watch is not None and (w := watch.lookup(k)) is not None:
                recs[key] = {"significance": VW._KIND_TEXT.get(w[0]), "stars": w[1], "gene": w[2], "is_vus": True,
                             "table": "watch", "kind": w[0], "condition": None}
            else:
                continue
            zygs[key] = p[4]
    return recs, zygs


def _read_intervals(bed: Path) -> dict[str, tuple[list[int], list[int]]]:
    """The readable stretches by contig, sorted and merged whatever order the file lists them in, as (starts, ends); BED is
    0-based and half-open, so a 1-based position p is read when start < p <= end."""
    raw: dict[str, list[tuple[int, int]]] = {}
    with gzip.open(bed, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) >= 3:
                raw.setdefault(p[0], []).append((int(p[1]), int(p[2])))
    out: dict[str, tuple[list[int], list[int]]] = {}
    for c, spans in raw.items():
        spans.sort()
        starts: list[int] = []
        ends: list[int] = []
        for a, b in spans:
            if starts and a <= ends[-1]:
                ends[-1] = max(ends[-1], b)
            else:
                starts.append(a)
                ends.append(b)
        out[c] = (starts, ends)
    return out


def readable_now(build: str, bed: Path, genes: Iterable[str]) -> dict[str, dict]:
    """For each gene, the current release's single-base pathogenic sites and how many of them the run's readable stretches
    cover. Insertion and deletion sites are left out: a reference block does not show their absence."""
    import bisect
    stretches = _read_intervals(bed)
    want = set(genes)
    out: dict[str, dict] = {}
    for (c, pos, ref, alt), rec in _main_table(build).items():
        g = rec.get("gene")
        if g not in want or rec.get("is_vus") or len(ref) != 1 or len(alt) != 1:
            continue
        row = out.setdefault(g, {"single_base_sites": 0, "read": 0})
        row["single_base_sites"] += 1
        se = stretches.get(c)
        if se:
            i = bisect.bisect_right(se[0], pos - 1) - 1
            if i >= 0 and se[1][i] >= pos:
                row["read"] += 1
    return out


# ── re-labeling ─────────────────────────────────────────────────────────────────────────────────────────────────────────────
def _parts(key: str) -> tuple[str, int, str, str]:
    chrom, pos, ref, alt = key.split(":", 3)
    return chrom, int(pos), ref, alt


def relabel(saved: Mapping[str, Any], records: Mapping[str, Mapping[str, Any]],
            carried: Mapping[str, str] | None = None) -> dict:
    """The saved snapshot as the screen would write it today: the same variants and the person's saved zygosity, each
    classified from its current ClinVar record by the screen's own rules. A saved variant with no current record in either
    table is left out, as the screen would leave it out. `carried` adds the run's carried alleles that have a current record
    (key -> zygosity, from `carried_records`), which is how a variant ClinVar has newly classified is seen.

    Gene coverage is the earlier run's count (marked `coverage_as_of`): it cannot be measured again without the genome. The
    SMN statement is carried over unchanged. The categories need no sex or allele fraction (sex changes only the X-linked
    reading's wording, and the clonal-hematopoiesis flag is not saved in a snapshot)."""
    from risk.clinical_variants import _classify
    build = saved_build(saved)
    findings: list[dict] = []
    watch_items: list[dict] = []
    zygosity = {k: str(m.get("zygosity") or "unknown") for k, m in (saved.get("matches") or {}).items()}
    for k, z in (carried or {}).items():
        zygosity.setdefault(k, z)
    for key, zyg in zygosity.items():
        rec = records.get(key)
        if rec is None:
            continue
        chrom, pos, ref, alt = _parts(key)
        stars = int(rec.get("stars") or 0)
        if rec.get("table") == "watch":
            watch_items.append({"chrom": chrom, "pos": pos, "ref": ref, "alt": alt, "kind": rec.get("kind"), "stars": stars,
                                "gene": rec.get("gene"), "zygosity": zyg})
        else:
            findings.append({"chrom": chrom, "pos": pos, "ref": ref, "alt": alt, "gene": rec.get("gene"),
                             "condition": str(rec.get("condition") or "").replace("_", " "),
                             "significance": rec.get("significance"), "stars": stars, "vc": "", "is_vus": bool(rec.get("is_vus")),
                             "mc": "", "zygosity": zyg})
    cvr = _classify(findings, 0, None)
    cvr["watchlist"] = {"available": True, "items": watch_items}
    earlier = {r.get("gene"): r for r in saved.get("gene_status") or [] if r.get("gene")}
    cvr["site_coverage"] = {"genes": {g: {"pathogenic_sites": int(r.get("pathogenic_sites") or 0),
                                          "sites_read": int(r.get("sites_read") or 0),
                                          # what the earlier run's alignment read and showed (SiteCoverage.read_from_alignment) carries over
                                          **({k: r[k] for k in ("sites_read_vcf", "sites_read_bam", "reads_show_allele")}
                                             if "sites_read_bam" in r else {})} for g, r in earlier.items()}}
    snap = VW.snapshot(cvr, build, SAME_SNAPSHOT)
    tag = (saved.get("clinvar") or {}).get("tag")
    for row in snap["gene_status"]:
        row["coverage_as_of"] = tag
        if row["gene"] not in earlier and row["state"] not in ("PATHOGENIC_MATCHED", "UNCERTAIN_ONLY"):
            row["state"] = "NOT_IN_EARLIER_RUN"
            row["text"] = "not on the list of genes the earlier run checked, so its coverage was never measured"
    snap["smn"] = saved.get("smn")
    snap["relabeled_from"] = {"generated": saved.get("generated"), "clinvar": tag, "engine_commit": saved.get("engine_commit")}
    return snap


# ── the result ──────────────────────────────────────────────────────────────────────────────────────────────────────────────
def cannot_see(saved: Mapping[str, Any], files: Mapping[str, Any] | None = None) -> list[dict]:
    """What this re-check cannot see without the genome, given what the snapshot holds and what the run kept (`carried_files`).
    With the carried-variant file, every carried allele is checked, so the limits that came from saving only classified matches
    fall away; with the readable stretches, sites ClinVar has added are checked where they are single-base."""
    files = files or {}
    if files.get("carried") is not None:
        items = [{"id": "coverage", "text": CANNOT_SEE_WITH_CARRIED_COVERAGE if files.get("readable") is not None
                  else dict(CANNOT_SEE)["coverage"]}]
        return items
    items = [{"id": i, "text": t} for i, t in CANNOT_SEE]
    if not any(str(m.get("kind") or "").startswith("watch_") for m in (saved.get("matches") or {}).values()):
        items.append({"id": NO_WATCH_ENTRIES[0], "text": NO_WATCH_ENTRIES[1]})
    return items


def sees(files: Mapping[str, Any]) -> list[str]:
    """What the run's kept files let this re-check see, in plain words."""
    out = []
    if files.get("carried") is not None:
        out.append("Every allele the earlier run read was checked against the current release, so a variant you carry that "
                   "ClinVar has classified since the run is seen, whatever it was before.")
    if files.get("readable") is not None:
        out.append("For each actionable gene, the current release's single-base pathogenic sites were checked against the "
                   "stretches of your genome the earlier run read.")
    return out


def _record(m: Mapping[str, Any] | None, fields: tuple[str, ...]) -> dict | None:
    return None if m is None else {f: m.get(f) for f in fields}


def reanalyze_snapshot(saved: Mapping[str, Any], records: Mapping[str, Mapping[str, Any]] | None = None, *,
                       run_dir: Path | str | None = None) -> dict:
    """The full re-check of one saved snapshot. `records` (from `current_records`) may be passed by a caller that read the
    current tables once for many run folders; they must come from the current release's tables. `run_dir` lets the re-check
    use the carried-variant and readable-interval files the run kept beside the snapshot (`carried_files`)."""
    build = saved_build(saved)
    live = VW._release(build)
    saved_tag, live_tag = (saved.get("clinvar") or {}).get("tag"), live.get("tag")
    main_t, watch_t = live_tables(build)
    files = carried_files(run_dir, saved)
    res: dict[str, Any] = {
        "schema": SCHEMA, "generated": _dt.datetime.now().isoformat(timespec="seconds"), "build": build,
        "saved": {"generated": saved.get("generated"), "clinvar": saved_tag, "engine": saved.get("engine_commit"),
                  "matches": len(saved.get("matches") or {})},
        "current": {"clinvar": live_tag, "engine": VW._engine_commit(), "watch_table": watch_t.exists()},
        "changes": [], "news": [], "gene_status_changes": [], "counts": {},
        "kept_files": {"carried_variants": files["carried"] is not None, "readable_intervals": files["readable"] is not None,
                       "reasons": files["reasons"]},
        "sees": sees(files), "cannot_see": cannot_see(saved, files), "disclaimer": DISCLAIMER,
    }
    if not main_t.exists():
        return dict(res, status="no_current_table",
                    status_text=f"No current ClinVar table for {build}: run `python setup.py --clinvar`, then re-check.")
    if not live_tag:
        return dict(res, status="current_release_unknown",
                    status_text=("The current ClinVar table has no release date (its sidecar is missing or unreadable), so it "
                                 "cannot be compared with the earlier run's release. Refresh ClinVar, then re-check."))
    if saved_tag == live_tag:
        return dict(res, status="same_release",
                    status_text=(f"No newer ClinVar release: the earlier run already used ClinVar {live_tag}. Nothing to "
                                 "re-check until the next refresh."))
    if saved_tag and live_tag < saved_tag:
        return dict(res, status="current_release_older",
                    status_text=(f"The current ClinVar table ({live_tag}) is older than the one the earlier run used "
                                 f"({saved_tag}). Refresh ClinVar, then re-check."))
    if records is None:
        records = current_records(build, saved_keys(saved))
    carried_zyg = None
    if files["carried"] is not None:
        extra, carried_zyg = carried_records(build, files["carried"])
        records = {**extra, **records}
    relabeled = relabel(saved, records, carried_zyg)
    if files["readable"] is not None:
        now = readable_now(build, files["readable"], [r["gene"] for r in relabeled["gene_status"]])
        for row in relabeled["gene_status"]:
            if row["gene"] in now:
                row["current_release_single_base_sites"] = now[row["gene"]]
    d = VW.diff(dict(saved, input_hash=SAME_SNAPSHOT), relabeled)
    sm, cm = saved.get("matches") or {}, relabeled["matches"]
    for row in d["changes"]:
        row["cause_text"] = CAUSE_TEXT.get(row["cause"], row["cause"])
        row["saved_record"] = _record(sm.get(row["variant"]), ("kind", "significance", "stars", "condition", "zygosity"))
        row["current_record"] = _record(cm.get(row["variant"]), ("kind", "significance", "stars", "condition", "zygosity"))
    counts = collections.Counter(r["cause"] for r in d["changes"])
    status_text = (f"Re-checked {len(sm):,} saved variants against ClinVar {live_tag} (the earlier run used "
                   f"{saved_tag or 'an unrecorded release'}): {len(d['changes']):,} changed, {len(d['news']):,} of them "
                   "ClinVar's own.")
    if not saved_tag:
        status_text += " The earlier release is not recorded, so no change can be attributed to ClinVar."
    if not watch_t.exists():
        status_text += (" The current release has no watch table, so saved uncertain and conflicting variants outside the "
                        "actionable genes could not be re-checked.")
    return dict(res, status="compared", status_text=status_text, changes=d["changes"], news=d["news"],
                gene_status_changes=d["gene_status_changes"], counts=dict(sorted(counts.items())),
                archived_tables=d["archived_tables"], relabeled=relabeled)


def reanalyze(run_dir: Path | str, records: Mapping[str, Mapping[str, Any]] | None = None) -> dict:
    """Re-check one run folder's saved snapshot, with the files the run kept beside it; nothing is written (see
    `write_outputs`)."""
    return reanalyze_snapshot(load_snapshot(run_dir), records, run_dir=run_dir)


# ── the page ────────────────────────────────────────────────────────────────────────────────────────────────────────────────
_KIND_TEXT = {"pathogenic": "pathogenic or likely pathogenic", "uncertain_acmg": "uncertain (actionable gene)",
              "watch_uncertain": "uncertain", "watch_conflicting": "conflicting", "zero_star": "pathogenic, no review stars"}
_DIRECTION_TEXT = {"UPGRADED": "more serious", "DOWNGRADED": "less serious", "NO_LONGER_MATCHED": "no longer listed",
                   "NEW_MATCH": "newly listed", "RECLASSIFIED_SAME_TIER": "reclassified, same tier",
                   "REVIEW_STARS_CHANGED": "review stars changed", "SIGNIFICANCE_TEXT_CHANGED": "wording changed"}


def _e(x: object) -> str:
    return html.escape("" if x is None else str(x))


def _cell(rec: Mapping[str, Any] | None) -> str:
    if rec is None:
        return "<span class='muted'>not listed</span>"
    stars = int(rec.get("stars") or 0)
    return f"{_e(_KIND_TEXT.get(str(rec.get('kind')), rec.get('kind')))} <span class='muted'>({'★' * stars}{'☆' * (4 - stars)})</span>"


def render_html(res: Mapping[str, Any]) -> str:
    """A standalone page for the run folder."""
    sv, cu = res.get("saved") or {}, res.get("current") or {}
    rows = "".join(
        f"<tr class='{'news' if r['cause'].startswith('CLINVAR_') else ''}'><td>{_e(r.get('gene'))}</td>"
        f"<td><code>{_e(r['variant'])}</code></td><td>{_cell(r.get('saved_record'))}</td><td>{_cell(r.get('current_record'))}</td>"
        f"<td>{_e(_DIRECTION_TEXT.get(r['direction'], r['direction']))}</td><td>{_e(r.get('cause_text'))}</td></tr>"
        for r in res.get("changes") or [])
    table = (f"<table><tr><th>Gene</th><th>Variant</th><th>Earlier run</th><th>Now</th><th>Change</th><th>Why</th></tr>{rows}"
             "</table>") if rows else ("<p>No saved variant changed.</p>" if res.get("status") == "compared" else "")
    genes = "".join(f"<li>{_e(g['gene'])}: {_e(g.get('from'))} → {_e(g.get('to'))}</li>" for g in res.get("gene_status_changes") or [])
    genes_html = (f"<h2>Actionable genes whose status changed</h2><p class='muted'>Coverage counts are the earlier run's.</p>"
                  f"<ul>{genes}</ul>") if genes else ""
    limits = "".join(f"<li>{_e(c['text'])}</li>" for c in res.get("cannot_see") or [])
    seen = "".join(f"<li>{_e(t)}</li>" for t in res.get("sees") or [])
    seen_html = f"<h2>What this re-check could see</h2><ul>{seen}</ul>" if seen else ""
    return f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>ClinVar re-check</title>
<style>
body{{font-family:-apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,sans-serif;color:#1f2328;background:#fff;max-width:980px;
margin:0 auto;padding:24px 16px;line-height:1.5}}
h1{{font-size:1.5em;margin:0 0 4px}} h2{{font-size:1.1em;margin:22px 0 6px}}
.muted{{color:#5b6673}} .status{{background:#f0f7ff;border-left:4px solid #0969da;padding:10px 14px;margin:14px 0}}
.limits{{background:#fff8e6;border-left:4px solid #d29922;padding:10px 14px;margin:18px 0}}
table{{width:100%;border-collapse:collapse;font-size:.9em}} th,td{{text-align:left;padding:6px 8px;border-bottom:1px solid #e3e6ea;
vertical-align:top}} tr.news td{{background:#fff5f5}} code{{font-size:.95em}}
@media (prefers-color-scheme:dark){{body{{background:#0d1117;color:#e6edf3}} .muted{{color:#9aa4b2}}
.status{{background:#0f2238}} .limits{{background:#2b2111}} tr.news td{{background:#2d1517}} th,td{{border-color:#30363d}}}}
</style></head><body>
<h1>ClinVar re-check of an earlier run</h1>
<p class="muted">The variants saved by the run of {_e(sv.get('generated'))} (ClinVar {_e(sv.get('clinvar'))}, program
{_e(sv.get('engine'))}) checked again against ClinVar {_e(cu.get('clinvar'))} on {_e(res.get('generated'))}, without reading the
genome again.</p>
<div class="status">{_e(res.get('status_text'))}</div>
{table}
{genes_html}
{seen_html}
<div class="limits"><h2 style="margin-top:0">What this re-check cannot see</h2><ul>{limits}</ul></div>
<p class="muted">{_e(res.get('disclaimer'))}</p>
</body></html>
"""


def render_text(res: Mapping[str, Any]) -> str:
    out = [str(res.get("status_text") or "")]
    for r in res.get("changes") or []:
        out.append(f"  [{r['cause']}] {r.get('gene')} {r['variant']}: {r['direction']}")
    out.append("Cannot see: " + str((res.get("cannot_see") or [{}])[0].get("text", "")))
    return "\n".join(out)


# ── writing ─────────────────────────────────────────────────────────────────────────────────────────────────────────────────
def establish_for(run_dirs: Iterable[Path | str]) -> None:
    """Declare the run folders private before writing into them: a snapshot is derived from a person's genome."""
    from core import artifact_emission as ae
    ae.establish(established_by=WRITER_ID, private_roots=tuple(Path(d) for d in run_dirs),
                 classification=ae.DataClassification.PRIVATE_PERSONAL)


def write_outputs(run_dir: Path | str, res: Mapping[str, Any]) -> tuple[Path, Path]:
    """`reanalysis.json` and `reanalysis.html` beside the snapshot. Both hold the person's findings: they stay in the run
    folder, are ignored by git, and are refused by the privacy guard."""
    from core.artifact_emission import ArtifactKind, ArtifactSensitivity, emit_json, emit_text
    d = Path(run_dir)
    j = emit_json(d / JSON_NAME, dict(res), indent=2, default=str, writer_id=WRITER_ID, artifact_kind=ArtifactKind.RUN_DIAGNOSTIC,
                  sensitivity=ArtifactSensitivity.MAY_CONTAIN_GENOMIC_OR_HEALTH)
    h = emit_text(d / HTML_NAME, render_html(res), writer_id=WRITER_ID, artifact_kind=ArtifactKind.HTML_REPORT,
                  sensitivity=ArtifactSensitivity.MAY_CONTAIN_GENOMIC_OR_HEALTH)
    return j, h


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="python -m risk.reanalysis",
                                 description=("Re-check a past run's saved ClinVar snapshot against the current ClinVar release, "
                                              "without reading the genome again."))
    ap.add_argument("run_dir", help="the folder of an earlier run (it holds variant_watch.json)")
    ap.add_argument("--json", action="store_true", help="print the result as JSON")
    ap.add_argument("--no-write", action="store_true", help="print only; write nothing into the run folder")
    a = ap.parse_args(argv)
    run_dir = Path(a.run_dir).expanduser()
    try:
        res = reanalyze(run_dir)
    except ReanalysisError as e:
        print(f"reanalysis: {e}", file=sys.stderr)
        return 2
    print(json.dumps(res, indent=2, default=str) if a.json else render_text(res))
    if not a.no_write:
        from core.artifact_emission import is_cloud_synced
        establish_for([run_dir])
        if is_cloud_synced(run_dir):
            print(f"warning: {run_dir} is inside a cloud-synced folder; the re-check holds your findings and will be copied off "
                  "this machine", file=sys.stderr)
        for p in write_outputs(run_dir, res):
            print(f"wrote {p}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
