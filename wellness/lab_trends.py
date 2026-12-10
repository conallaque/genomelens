# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Lab results over time: each marker's results across several dated lab files, each beside the range ITS OWN lab printed
(D14, 2026-11-23).

Status: used by tests only; not on the production path (`validation/production_reachability.json`).

Layer: wellness (lab data). It reads the same files the bloodwork ingest reads (a FHIR Observation file, a CSV lab table, or a
JSON file with a `history` list of dated entries), but keeps EVERY dated result instead of only the latest, converts each value
and each range bound to the biomarker catalog's unit (`wellness.lab_units`: a unit it does not know is refused, never guessed),
and writes one HTML page and one JSON file.

    python -m wellness.lab_trends FILE[=LAB] [FILE[=LAB] ...] --out DIR

WHAT IT SAYS, AND WHAT IT DOES NOT. For each marker: the latest result, how it compares with the one before (higher, lower or
about the same: within `STEADY_BAND_PCT` percent counts as about the same), whether the last tests have all gone the same way,
and where each result sits against the range the lab printed beside it. It says nothing about what a value or a change means.
  - The 5% band is a display convention, not a clinical threshold. Tests vary by themselves from day to day, by different
    amounts for different tests, so "higher" is a statement about two numbers and not about a person's health.
  - A reference range belongs to the lab and the day that printed it. Two labs print different ranges for the same test, so
    each result keeps its own range and lab, and a marker whose ranges differ is marked as such. The page never compares a result
    with a range from another lab, and never fills in a range the file did not print ("no range printed").
  - The catalog's own ranges (the engine's "optimal" and "clinical" bands) are not used here at all: this page is about what the
    labs said.

WHAT IS LEFT OUT, WITH A COUNT SHOWN ON THE PAGE. A result with no date (it cannot be placed in time); a result whose name no
marker matches and has no known LOINC code; a result in a unit the table does not convert for that marker; a censored result
("<0.5"), a result that was not final, one with no value (the FHIR reader's own counts). A PDF has no reliable per-row date and is
not read here. Duplicates (the same marker, date, lab and value in two files) are kept once.

LOINC. A result's LOINC code is used to name the marker when the label could not, as at the ingest boundary. The page shows a code
only when it is one this program holds, always with LOINC's own name, and then carries the LOINC license's notice.
"""
from __future__ import annotations

import argparse
import datetime as dt
import html
import json
from collections import Counter
from dataclasses import asdict, dataclass, field
from itertools import pairwise
from pathlib import Path

from core.artifact_emission import ArtifactKind, EmissionDenied, emit_text, establish, establishment
from wellness import bloodwork as _bw
from wellness import lab_loinc, lab_units
from wellness.bloodwork_ingest import _csv_rows, _fhir_resources, _fhir_rows, _resolve

#: a result within this percent of the one before it counts as "about the same"
STEADY_BAND_PCT = 5.0
#: for "has gone the same way at each of the last tests", every step must be at least this percent
STEP_PCT = 2.0
PAGE_NAME, DATA_NAME = "lab_trends.html", "lab_trends.json"


@dataclass(frozen=True)
class Reading:
    """One dated result, in the catalog's unit, with the range its lab printed (converted the same way)."""
    marker_id: str
    taken: str                     # YYYY-MM-DD
    value: float
    unit: str                      # the catalog's unit
    lab: str = ""
    ref_low: float | None = None
    ref_high: float | None = None
    source: str = ""               # the file name
    loinc: str = ""                # the code the file gave, if it gave one
    original: str = ""             # the value and unit as printed, when a conversion happened

    @property
    def status(self) -> str:
        """Against ITS OWN range: below, within or above; "none" when no range was printed."""
        if self.ref_low is None and self.ref_high is None:
            return "none"
        if self.ref_low is not None and self.value < self.ref_low:
            return "below"
        if self.ref_high is not None and self.value > self.ref_high:
            return "above"
        return "within"

    @property
    def range_text(self) -> str:
        lo, hi = self.ref_low, self.ref_high
        if lo is None and hi is None:
            return ""
        if lo is not None and hi is not None:
            return f"{_num(lo)} to {_num(hi)}"
        if lo is not None:
            return f"at least {_num(lo)}"
        return f"up to {_num(hi)}" if hi is not None else ""


@dataclass
class Trend:
    marker_id: str
    name: str
    system: str
    unit: str
    readings: list[Reading] = field(default_factory=list)
    direction: str = "single"            # higher | lower | about the same | single
    change: float | None = None          # latest minus previous
    change_pct: float | None = None
    days: int | None = None              # between the previous and the latest
    sustained: str = ""                  # "rising" | "falling" | "" (3 or more results, each step beyond STEP_PCT)
    crossed: str = ""                    # e.g. "within to above": the status moved between the last two results
    ranges_differ: bool = False

    @property
    def latest(self) -> Reading:
        return self.readings[-1]


def _num(x: float) -> str:
    return f"{x:.1f}".rstrip("0").rstrip(".") if abs(x) < 1000 else f"{x:,.0f}"


def _to_catalog(marker: str, value: float, unit: str) -> tuple[float | None, str]:
    """(the value in the catalog's unit or None when the unit is refused, that unit). A result with no unit, or a marker the
    unit table does not cover, is taken to be in the catalog's unit, as the ingest takes it."""
    canon = lab_units.canonical_unit(marker) or unit
    d = lab_units.decide(marker, value, unit)
    return (float(value), canon) if d is None else (d.value, d.unit)


def _bound(marker: str, bound: float | None, unit: str) -> float | None:
    if bound is None:
        return None
    canon = lab_units.canonical_unit(marker) or unit
    if lab_units.decide(marker, bound, unit) is None:
        return float(bound)
    return lab_units.convert(marker, bound, unit, canon)


def _day(text: str) -> str:
    return str(text or "")[:10] if len(str(text or "")) >= 10 else ""


def readings_from_file(path: str | Path, lab: str = "") -> tuple[list[Reading], dict]:
    """Every dated result in one file, and the counts of what was left out and why. `lab` names the laboratory when the file
    does not (a result's own lab, where the file gives one, wins)."""
    p = Path(path)
    diag: Counter = Counter()
    try:
        text = p.read_text(encoding="utf-8-sig")
    except UnicodeDecodeError:
        diag["unsupported_binary_file"] += 1
        return [], dict(diag)
    rows: list = []
    resources = _fhir_resources(text)
    if resources is not None:
        rows, skipped = _fhir_rows(resources)
        diag.update({f"not_read_{k}": v for k, v in skipped.items() if v})
    else:
        parsed = _csv_rows(text)
        if parsed is not None:
            rows, skipped = parsed
            diag.update({f"not_read_{k}": v for k, v in skipped.items() if v})
        else:
            rows = _history_rows(text, diag)
    out: list[Reading] = []
    known = {b["id"] for b in _bw._BIOMARKERS}
    for r in rows:
        marker = getattr(r, "marker_id", None) or _resolve(getattr(r, "label", "") or "")
        if not marker or marker not in known:
            diag["unresolved"] += 1
            continue
        day = _day(getattr(r, "date", ""))
        try:
            dt.date.fromisoformat(day)
        except ValueError:                               # no date, or one that is not a real day
            diag["undated"] += 1
            continue
        unit = str(getattr(r, "unit", "") or "")
        value, canon = _to_catalog(marker, float(r.value), unit)
        if value is None:
            diag["unit_refused"] += 1
            continue
        converted = lab_units.normalize_unit(unit) not in ("", lab_units.normalize_unit(canon))
        out.append(Reading(
            marker_id=marker, taken=day, value=value, unit=canon, lab=str(getattr(r, "lab", "") or lab),
            ref_low=_bound(marker, getattr(r, "ref_low", None), unit) if unit else getattr(r, "ref_low", None),
            ref_high=_bound(marker, getattr(r, "ref_high", None), unit) if unit else getattr(r, "ref_high", None),
            source=p.name, loinc=str(getattr(r, "loinc", "") or ""),
            original=f"{_num(float(r.value))} {unit}".strip() if converted else ""))
    return out, dict(diag)


def _history_rows(text: str, diag: Counter) -> list:
    """Rows from a JSON file with a `history` list of dated entries (the bloodwork JSON format): no range, no lab."""
    from types import SimpleNamespace
    try:
        raw = json.loads(text)
    except ValueError:
        diag["unsupported_text_file"] += 1
        return []
    if not isinstance(raw, dict) or not isinstance(raw.get("history"), list):
        diag["unsupported_text_file"] += 1
        return []
    declared = raw.get("units") if isinstance(raw.get("units"), dict) else {}
    system = str(raw.get("unit_system", "")).strip().lower()
    scalars = {k: v for k, v in raw.items() if k != "history" and not isinstance(v, list | dict)}
    rows = []
    measured = {b["id"] for b in _bw._BIOMARKERS}
    for date, labs in _bw._parse_series(raw["history"], scalars, declared, system):
        for marker, value in labs.items():
            if isinstance(value, int | float) and marker in measured:
                # the loader has already converted to the catalog's unit and may have read a placeholder date ("T1")
                rows.append(SimpleNamespace(marker_id=marker, label=marker, value=float(value), unit="",
                                            date=date if len(date) >= 10 and date[4] == "-" else "", ref_low=None,
                                            ref_high=None, lab="", loinc=""))
    return rows


def build_trends(readings: list[Reading]) -> list[Trend]:
    """One trend per marker, in the order of the catalog's systems, from every dated reading."""
    by: dict[str, list[Reading]] = {}
    seen = set()
    for r in sorted(readings, key=lambda x: (x.taken, x.lab, x.value)):
        key = (r.marker_id, r.taken, r.lab, r.value)
        if key in seen:
            continue
        seen.add(key)
        by.setdefault(r.marker_id, []).append(r)
    catalog = {b["id"]: b for b in _bw._BIOMARKERS}
    order = {b["id"]: i for i, b in enumerate(_bw._BIOMARKERS)}
    out = []
    for mid in sorted(by, key=lambda m: order.get(m, 999)):
        rs = by[mid]
        t = Trend(mid, catalog[mid]["name"], catalog[mid]["system"], catalog[mid]["unit"], rs)
        ranges = {(r.ref_low, r.ref_high) for r in rs if r.status != "none"}
        t.ranges_differ = len(ranges) > 1
        if len(rs) >= 2:
            prev, last = rs[-2], rs[-1]
            t.change = round(last.value - prev.value, 6)
            t.change_pct = round(t.change / abs(prev.value) * 100, 1) if prev.value else None
            t.days = (dt.date.fromisoformat(last.taken) - dt.date.fromisoformat(prev.taken)).days
            pct = t.change_pct if t.change_pct is not None else (100.0 if t.change > 0 else -100.0 if t.change < 0 else 0.0)
            t.direction = "higher" if pct > STEADY_BAND_PCT else "lower" if pct < -STEADY_BAND_PCT else "about the same"
            if prev.status != "none" and last.status != "none" and prev.status != last.status:
                t.crossed = f"{prev.status} to {last.status}"
        if len(rs) >= 3:
            steps = [(b.value - a.value) / abs(a.value) * 100 if a.value else 0.0 for a, b in pairwise(rs)]
            if all(s >= STEP_PCT for s in steps):
                t.sustained = "rising"
            elif all(s <= -STEP_PCT for s in steps):
                t.sustained = "falling"
        out.append(t)
    return out


# ── the page ─────────────────────────────────────────────────────────────────

CSS = """
:root{color-scheme:light dark;--bg:#fbfaf7;--card:#fff;--ink:#1d2430;--soft:#4b5565;--line:#d9dde3;--accent:#1f5f8b;--band:rgba(31,95,139,.14);
--above:#9a3412;--below:#1e40af;--within:#216e39}
@media (prefers-color-scheme:dark){:root:not([data-theme="light"]){--bg:#14181f;--card:#1c222c;--ink:#e8ecf2;--soft:#aab4c3;--line:#34404f;
--accent:#7db7e6;--band:rgba(125,183,230,.18);--above:#f4a261;--below:#8ab4ff;--within:#7fd49a}}
*{box-sizing:border-box}body{margin:0;background:var(--bg);color:var(--ink);font:17px/1.55 system-ui,-apple-system,"Segoe UI",Roboto,sans-serif}
.wrap{max-width:1040px;margin:0 auto;padding:32px 28px 56px}h1{margin:0 0 6px;font-size:38px;line-height:1.1}h2{margin:34px 0 12px;font-size:23px}
.lede{margin:0 0 18px;color:var(--soft);max-width:44em}.counts{color:var(--soft);font-size:15px}a{color:var(--accent)}
.grid{display:grid;grid-template-columns:1fr;gap:16px}
.card{background:var(--card);border:1px solid var(--line);border-radius:12px;padding:16px 20px;display:grid;
grid-template-columns:minmax(0,1fr) minmax(0,1.1fr);gap:2px 32px;align-items:start}
.card details{grid-column:1/-1;min-width:0}.viz{min-width:0}.tw{overflow-x:auto}
.card h3{margin:0 0 2px;font-size:19px}.unit{color:var(--soft);font-weight:400;font-size:15px}
.now{margin:2px 0 6px;font-size:15px;color:var(--soft)}.big{font-size:28px;font-weight:650;color:var(--ink)}
.tag{display:inline-block;padding:1px 9px;border-radius:999px;border:1px solid var(--line);font-size:13px;margin-left:6px}
.above{color:var(--above)}.below{color:var(--below)}.within{color:var(--within)}
svg{display:block;width:100%;height:auto;margin:2px 0 6px}.pt{fill:var(--accent)}.ln{stroke:var(--accent);fill:none;stroke-width:1.8}
.bandbox{fill:var(--band)}details{margin-top:6px;font-size:14px}summary{cursor:pointer;color:var(--accent)}
table{border-collapse:collapse;width:100%;margin-top:6px}th,td{border-bottom:1px solid var(--line);padding:3px 6px;text-align:left;font-size:14px}
.note{border-left:4px solid var(--line);padding:2px 14px;margin:10px 0;color:var(--soft);font-size:15px}
.lo{font-size:13px;color:var(--soft)}footer{margin-top:40px;padding-top:14px;border-top:1px solid var(--line);color:var(--soft);font-size:14px}
@media (max-width:820px){.card{grid-template-columns:minmax(0,1fr)}h1{font-size:30px}.wrap{padding:22px 16px}}
@media print{body{font-size:11pt}.card{break-inside:avoid}details{display:block}}
"""


def _sparkline(rs: list[Reading]) -> str:
    """An inline SVG of the readings in date order, the latest lab range as a band. No script, nothing loaded."""
    w, h, pad = 300, 64, 8
    vals = [r.value for r in rs]
    last = rs[-1]
    lo = min(vals + ([last.ref_low] if last.ref_low is not None else []))
    hi = max(vals + ([last.ref_high] if last.ref_high is not None else []))
    span = (hi - lo) or 1.0
    days = [dt.date.fromisoformat(r.taken).toordinal() for r in rs]
    d0, dspan = days[0], (days[-1] - days[0]) or 1

    def x(i: int) -> float:
        return pad + (w - 2 * pad) * ((days[i] - d0) / dspan if len(rs) > 1 else 0.5)

    def y(v: float) -> float:
        return h - pad - (h - 2 * pad) * ((v - lo) / span)

    band = ""
    if last.ref_low is not None or last.ref_high is not None:
        top = y(last.ref_high) if last.ref_high is not None else pad
        bot = y(last.ref_low) if last.ref_low is not None else h - pad
        band = f'<rect class="bandbox" x="{pad}" y="{top:.1f}" width="{w - 2 * pad}" height="{max(1.0, bot - top):.1f}"/>'
    pts = " ".join(f"{x(i):.1f},{y(v):.1f}" for i, v in enumerate(vals))
    line = f'<polyline class="ln" points="{pts}"/>' if len(rs) > 1 else ""
    dots = "".join(f'<circle class="pt" cx="{x(i):.1f}" cy="{y(v):.1f}" r="3.2"/>' for i, v in enumerate(vals))
    return (f'<svg viewBox="0 0 {w} {h}" role="img" aria-label="{len(rs)} results from {rs[0].taken} to {rs[-1].taken}">'
            f'{band}{line}{dots}</svg>')


def _sentence(t: Trend) -> str:
    esc = html.escape
    last = t.latest
    where = f" ({esc(last.lab)})" if last.lab else ""
    head = f"{esc(last.taken)}{where}"
    if t.direction == "single":
        return f"One result, on {head}."
    prev = t.readings[-2]
    change = t.change if t.change is not None else 0.0
    pct = f", {abs(t.change_pct):g}%" if t.change_pct is not None else ""
    if t.direction == "about the same":
        core = f"About the same as on {esc(prev.taken)} ({_num(prev.value)}), a change of {_num(change)}{pct}."
    else:
        core = (f"{t.direction.capitalize()} than on {esc(prev.taken)} ({_num(prev.value)}): "
                f"{'up' if change > 0 else 'down'} {_num(abs(change))}{pct}.")
    extra = ""
    if t.sustained:
        extra = f" Each of the last {len(t.readings)} results was {'higher' if t.sustained == 'rising' else 'lower'} than the one before."
    return f"Latest {head}. {core}{extra}"


def render_page(trends: list[Trend], diagnostics: dict, files: list[str]) -> str:
    esc = html.escape
    multi = [t for t in trends if len(t.readings) >= 2]
    used_loinc = False
    groups: dict[str, list[Trend]] = {}
    for t in trends:
        groups.setdefault(t.system, []).append(t)
    body = []
    for system, ts in groups.items():
        cards = []
        for t in ts:
            last = t.latest
            st = last.status
            stag = "" if st == "none" else f'<span class="tag {st}">{st} this lab\'s range</span>'
            note = ""
            if st == "none":
                note = '<div class="lo">No range printed for the latest result.</div>'
            if t.crossed:
                note += f'<div class="lo">Against its own lab\'s range, the last two results moved from {esc(t.crossed)}.</div>'
            if t.ranges_differ:
                note += '<div class="lo">The ranges printed differ between these results, so each is shown against its own.</div>'
            rows = []
            for r in reversed(t.readings):
                code = lab_loinc.entry(r.loinc) if r.loinc else None
                used_loinc = used_loinc or code is not None
                cell_code = f"{esc(code.label())}" if code else ""
                rows.append(f"<tr><td>{esc(r.taken)}</td><td>{_num(r.value)}</td><td>{esc(r.lab) or '—'}</td>"
                            f"<td>{esc(r.range_text) or 'none printed'}</td><td class=\"{r.status}\">{'' if r.status == 'none' else r.status}</td>"
                            f"<td>{esc(r.original)}</td><td>{esc(r.source)}</td><td>{cell_code}</td></tr>")
            cards.append(
                f'<article class="card" id="{esc(t.marker_id)}"><div><h3>{esc(t.name)} <span class="unit">{esc(t.unit)}</span></h3>'
                f'<div class="big">{_num(last.value)}{stag}</div><div class="now">{_sentence(t)}</div></div>'
                f'<div class="viz">{_sparkline(t.readings)}{note}</div>'
                f'<details><summary>All {len(t.readings)} result{"s" if len(t.readings) != 1 else ""}</summary><div class="tw"><table>'
                "<tr><th>Date</th><th>Value</th><th>Lab</th><th>Range printed</th><th>Against it</th><th>As printed</th>"
                f"<th>File</th><th>LOINC</th></tr>{''.join(rows)}</table></div></details></article>")
        body.append(f'<h2>{esc(system)}</h2><div class="grid">{"".join(cards)}</div>')
    left_out = {k: v for k, v in diagnostics.items() if v}
    counts = (f"{len(trends)} markers from {len(files)} file{'s' if len(files) != 1 else ''}; {len(multi)} with two or more results. "
              + ("Left out: " + ", ".join(f"{v} {k.replace('_', ' ')}" for k, v in sorted(left_out.items())) + "." if left_out else
                 "Nothing was left out."))
    notice = f'<p>{esc(lab_loinc.NOTICE)}</p>' if used_loinc else ""
    empty = "" if trends else '<p class="note">No dated, readable results were found in these files.</p>'
    return f"""<!DOCTYPE html>
<html lang="en">
<head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>Lab results over time</title>
<style>{CSS}</style></head>
<body><div class="wrap">
<h1>Lab results over time</h1>
<p class="lede">Each result is shown beside the range its own lab printed. A change is a statement about two numbers, not about your health. Ask your doctor what a change means for you.</p>
<p class="counts">{esc(counts)}</p>
{empty}{''.join(body)}
<div class="note">"About the same" means within {STEADY_BAND_PCT:g}% of the result before. That is a display rule, not a medical limit: tests vary by themselves, by different amounts for different tests. Ranges are the ones each lab printed, on the day it printed them, in this program's unit. Where no range was printed, none is shown.</div>
<footer>{notice}<p>Made from {len(files)} file{'s' if len(files) != 1 else ''} on this computer. This page only shows what is written in those files, and interprets none of it.</p></footer>
</div></body></html>
"""


def as_data(trends: list[Trend], diagnostics: dict, files: list[str]) -> dict:
    return {"files": files, "left_out": {k: v for k, v in diagnostics.items() if v}, "steady_band_pct": STEADY_BAND_PCT,
            "markers": [{**{k: v for k, v in asdict(t).items() if k != "readings"},
                         "readings": [{**asdict(r), "status": r.status} for r in t.readings]} for t in trends]}


def build(paths: list[tuple[str, str]]) -> tuple[list[Trend], dict]:
    """Trends and the counts of what was left out, from `(path, lab)` pairs."""
    readings: list[Reading] = []
    diag: Counter = Counter()
    for path, lab in paths:
        rs, d = readings_from_file(path, lab)
        readings += rs
        diag.update(d)
    return build_trends(readings), dict(diag)


def write_pages(paths: list[tuple[str, str]], out: Path) -> tuple[Path, Path]:
    """Build the trends and write the page and the JSON into `out`, through the emission boundary."""
    out = Path(out)
    trends, diag = build(paths)
    files = [Path(p).name for p, _lab in paths]
    if establishment() is None:                      # called alone: the output folder is the private root
        establish(established_by="wellness.lab_trends", private_roots=[out])
    page = emit_text(out / PAGE_NAME, render_page(trends, diag, files), writer_id="wellness.lab_trends.page",
                     artifact_kind=ArtifactKind.HTML_REPORT)
    data = emit_text(out / DATA_NAME, json.dumps(as_data(trends, diag, files), indent=2),
                     writer_id="wellness.lab_trends.data", artifact_kind=ArtifactKind.JSON_PAYLOAD)
    return page, data


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("files", nargs="+", help="a lab file, optionally FILE=LAB NAME when the file does not name its laboratory")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args(argv)
    pairs = []
    for spec in args.files:
        path, _eq, lab = spec.partition("=")
        if not Path(path).exists():
            print(f"error: {path} not found")
            return 2
        pairs.append((path, lab.strip()))
    try:
        page, data = write_pages(pairs, args.out)
    except EmissionDenied as e:
        print(f"error: not written: {e}")
        return 3
    print(f"wrote {page} and {data}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
