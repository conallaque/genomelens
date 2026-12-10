# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The aggregate view of a batch: what a cohort of genomes looked like, with no genome in it.

Layer: L5 entry, beside `serve/batch.py`, whose `partner_batch.json` it reads. Product code: it imports only `core/` and `serve/`.

    python -m serve.cohort_dashboard BATCH/partner_batch.json [--out DIR] [--min-cell N]
    (`genomelens batch` writes the dashboard beside `partner_batch.json` when it ends; `--no-dashboard` leaves it out)

A partner who runs a few dozen genomes through `genomelens batch` wants the cohort, not each person: how many analyses finished and how well, how often each decision came up, what share of them
the evidence supports, how completely each gene panel was read. `partner_batch.json` holds the per-genome records, the label the partner gave each genome and the run it was. This holds none of
that: only counts, shares and quartiles, so that it can be shown or sent without a person being in it.

WHAT IS NEVER IN IT. No label, no run id, no manifest line, no file name or path, no hash, no row for a genome, and no extreme value (a minimum or maximum is one person's). Nothing is added across
decisions either (the engine's headline figure is a reconciled total of its own, and a cohort total of conditional payoffs would be another thing under the same name). Free text a record carries
(`status_reason`, `blocked_by`, `unlocked_by`) is not read.

SMALL CELLS. A count below `min_cell` (5 by default; a larger value is allowed, a value below 3 is refused) is never shown as a number: it reads "fewer than 5". A count that would let the reader
subtract a small cell from a total (all but fewer than 5 genomes have it) reads "all but fewer than 5". In a distribution, categories below the threshold are merged into one "other" row, and
the smallest shown categories are merged into it until it is itself at least the threshold, so no hidden count can be found by subtraction; when one category is nearly all of them, it and the
rest are both hidden ("all but fewer than 5" or "5 or more", and "fewer than 5"). A decision that comes up in fewer genomes than the threshold is not listed; how many such decisions there are is
said. Quartiles need 10 values and a median alone 5. With fewer records than the threshold the dashboard says the cohort is too small to describe and shows only how many analyses ran. How many
genomes the batch listed, how many have an analysis and how many do not are about the run and not about a person, and are shown as they are.
"""
from __future__ import annotations

import argparse
import html
import json
import statistics
import sys
from collections import Counter
from collections.abc import Iterable
from pathlib import Path
from typing import Any

VERSION = "genomelens_cohort_dashboard_v1.0"
MIN_CELL = 5
#: The fewest a threshold may be set to: below this a cell is one or two genomes.
FLOOR = 3
#: Quartiles need this many values; a median alone needs `min_cell`.
MIN_QUARTILES = 10
RESULT_NAME = "dashboard.json"
PAGE_NAME = "dashboard.html"
WRITER_ID = "serve.cohort_dashboard"

#: The record's lists that hold decisions, by what they are called here; `pathways` is every record's, the other two are version 2.0's.
_DECISION_LISTS = (("pathways", "Economic pathways"), ("clinical_decisions", "Clinical decisions"), ("carrier_decisions", "Carrier decisions"))


def _records(batch: dict) -> list[dict]:
    """The partner records of a batch's entries, in no particular order (the order is the manifest's, which says who is who)."""
    records = [e["record"] for e in batch.get("entries", []) if isinstance(e, dict) and isinstance(e.get("record"), dict)]
    return sorted(records, key=lambda r: json.dumps(r, sort_keys=True, default=str))


def _below(k: int) -> str:
    return f"fewer than {k}"


def cell(count: int, total: int, k: int) -> dict:
    """One count as a reader may see it: a number, "fewer than k" for a small one, "all but fewer than k" for one that leaves a small remainder."""
    if count == 0 or count == total or (count >= k and total - count >= k):
        return {"genomes": count}
    if count < k:
        return {"genomes": None, "text": _below(k)}
    return {"genomes": None, "text": f"all but {_below(k)}"}


def distribution(values: Iterable[Any], k: int, total: int | None = None) -> list[dict]:
    """The categories of a list of values with how many genomes each has, safe to show: a category below `k` is merged into "other", the smallest shown categories are merged into it until it is
    itself at least `k` (so that no hidden count can be found by subtraction), and every number that remains passes `cell` against `total` (the cohort: the number of genomes, which is what a
    reader subtracts from; by default the number of values). When one category is all but fewer than `k` of the values, it and the rest are both hidden ("all but fewer than k" or "k or more", and "fewer than k"), so neither is the other's remainder."""
    counts = Counter(str(v) for v in values if v not in (None, ""))
    n = sum(counts.values())
    if not n:
        return []
    total = max(total or n, n)
    small = [v for v in counts if counts[v] < k]
    hidden = sum(counts[v] for v in small)
    big = sorted((v for v in counts if counts[v] >= k), key=lambda v: (counts[v], v))        # the smallest first
    while 0 < hidden < k and big:
        hidden += counts[big.pop(0)]                                                          # merge the next smallest into "other", until "other" is itself large enough
    if not big and hidden:                                                                    # nothing is left to show by category
        top = max(counts, key=lambda v: (counts[v], v))
        if n - counts[top] < k <= counts[top]:                                                # one category is all but fewer than k of the values: both are hidden, so neither is the other's remainder
            say = f"all but {_below(k)}" if n == total else f"{k} or more"
            return [{"value": top, "genomes": None, "text": say}, {"value": "other", "genomes": None, "text": _below(k)}]
        if hidden < k:
            return [{"value": "all categories", "genomes": None, "text": _below(k) + " in each"}]
        return [{"value": "other", **cell(hidden, total, k)}]
    rows = [{"value": v, **cell(counts[v], total, k)} for v in sorted(big, key=lambda v: (-counts[v], v))]
    if hidden:
        rows.append({"value": "other", **cell(hidden, total, k)})
    return rows


def quantiles(values: list[float], k: int) -> dict | None:
    """The median of at least `k` values, and with at least 10 the quartiles; never an extreme, and not how many values there were (that would say how many genomes have none). None when too few."""
    values = sorted(v for v in values if isinstance(v, int | float) and not isinstance(v, bool))
    if len(values) < k:
        return None
    out: dict[str, Any] = {"median": round(statistics.median(values), 6)}
    if len(values) >= MIN_QUARTILES:
        q = statistics.quantiles(values, n=4, method="inclusive")
        out |= {"p25": round(q[0], 6), "p75": round(q[2], 6)}
    return out


def _decision_rows(records: list[dict], key: str, k: int) -> dict:
    """Each decision a list of the records holds: in how many genomes it comes up, its economic states or carrier states, and the quartiles of its expected present values."""
    total = len(records)
    by_decision: dict[str, list[dict]] = {}
    mechanism: dict[str, Counter] = {}
    for record in records:
        seen = {}
        for item in record.get(key) or []:
            if isinstance(item, dict) and item.get("decision"):
                seen.setdefault(str(item["decision"]), item)        # a genome counts once for a decision
        for name, item in seen.items():
            by_decision.setdefault(name, []).append(item)
            mechanism.setdefault(name, Counter())[str(item.get("mechanism") or "")] += 1
    rows, unlisted = [], 0
    for name in sorted(by_decision, key=lambda n: (-len(by_decision[n]), n)):
        items = by_decision[name]
        if len(items) < k:
            unlisted += 1
            continue
        row: dict[str, Any] = {"decision": name, "mechanism": mechanism[name].most_common(1)[0][0] or None, "genomes": cell(len(items), total, k),
                               "states": distribution((i.get("carrier_state" if key == "carrier_decisions" else "economic_state") for i in items), k, total)}
        spread = quantiles([i["expected_present_value"] for i in items if isinstance(i.get("expected_present_value"), int | float)], k)
        if spread:
            row["expected_present_value"] = spread
        rows.append(row)
    return {"listed": rows, "unlisted_decisions": unlisted}


def _callability(records: list[dict], k: int) -> list[dict]:
    """How completely each gene panel was read: the quartiles of its callable fraction and in how many genomes its structure was resolved."""
    by_module: dict[str, list[dict]] = {}
    for record in records:
        modules = (record.get("callability") or {}).get("by_module") or {}
        for name, info in modules.items():
            if isinstance(info, dict):
                by_module.setdefault(str(name), []).append(info)
    rows = []
    for name in sorted(by_module):
        infos = by_module[name]
        if len(infos) < k:
            continue
        resolved = sum(1 for i in infos if i.get("structurally_resolved") is True)
        row: dict[str, Any] = {"module": name, "genomes": cell(len(infos), len(records), k), "structurally_resolved": cell(resolved, len(records), k)}
        fractions = quantiles([i.get("snp_callable_fraction") for i in infos], k)
        if fractions:
            row["snp_callable_fraction"] = fractions
        rows.append(row)
    return rows


READING = (
    "Counts below the threshold are not shown as numbers: they read \"fewer than {k}\", and a count that would leave fewer than {k} genomes outside it reads \"all but fewer than {k}\".",
    "Small categories are merged into \"other\", with enough of the next smallest that the merged row is itself at least {k}.",
    "A decision that comes up in fewer than {k} genomes is not listed; how many there are is said.",
    "Quartiles need 10 genomes and a median alone {k}. No minimum or maximum is shown, and nothing is added across decisions.",
    "No label, run, file name, path or hash of any genome is in this page.",
)


def summarize(batch: dict, min_cell: int = MIN_CELL) -> dict:
    """The aggregate of a batch (the dict `genomelens batch` writes as `partner_batch.json`), as the module's docstring describes."""
    if min_cell < FLOOR:
        raise ValueError(f"min_cell must be at least {FLOOR}: a smaller cell is one or two genomes")
    records = _records(batch)
    entries = [e for e in batch.get("entries", []) if isinstance(e, dict)]
    k = min_cell
    out: dict[str, Any] = {
        "dashboard_version": VERSION, "min_cell": k, "reading": [t.format(k=k) for t in READING],
        "batch": {"genomes": len(entries), "analyses": len(records), "without_analysis": len(entries) - len(records),
                  "state": batch.get("state") if batch.get("state") in ("running", "finished", "interrupted") else None,
                  "contract": batch.get("contract"), "schema_version": batch.get("schema_version"), "code_version": batch.get("code_version")},
        "described": len(records) >= k}
    if len(records) < k:
        out["too_small"] = f"{len(records)} analyses are fewer than {k}, too few to describe as a cohort without describing a person."
        return out
    analysis = [r.get("analysis") or {} for r in records]
    n = len(records)
    out["analysis"] = {"status": distribution((a.get("status") for a in analysis), k, n),
                       "source": distribution((f"{a.get('source_type')} / {a.get('genome_build')}" for a in analysis if a.get("source_type")), k, n),
                       "schema_versions": distribution((r.get("schema_version") for r in records), k, n)}
    out["callability"] = _callability(records, k)
    for key, title in _DECISION_LISTS:
        table = _decision_rows(records, key, k)
        if table["listed"] or table["unlisted_decisions"]:
            out[key] = {"title": title, **table}
    screens = quantiles([(r.get("carrier_screen") or {}).get("panel_fraction_read") for r in records], k)
    if screens:
        out["carrier_screen_panel_fraction_read"] = screens
    return out


# ── the page ──────────────────────────────────────────────────────────────────

def _e(value: Any) -> str:
    return html.escape("" if value is None else str(value), quote=True)


def _shown(c: dict) -> str:
    return _e(c["text"] if c.get("genomes") is None else f"{c['genomes']:,}")


def _q(q: dict | None) -> str:
    if not q:
        return ""
    text = f"median {q['median']:g}"
    return text + (f", quartiles {q['p25']:g} to {q['p75']:g}" if "p25" in q else "")


def _table(head: list[str], rows: list[list[str]]) -> str:
    return ("<table><thead><tr>" + "".join(f"<th>{_e(h)}</th>" for h in head) + "</tr></thead><tbody>"
            + "".join("<tr>" + "".join(f"<td>{c}</td>" for c in row) + "</tr>" for row in rows) + "</tbody></table>")


def _dist(rows: list[dict]) -> str:
    return _table(["", "Genomes"], [[_e(r["value"]), _shown(r)] for r in rows]) if rows else "<p>Nothing to show.</p>"


def render_html(summary: dict) -> str:
    """The dashboard as one self-contained page: plain structure, no script, nothing loaded from elsewhere."""
    b, k = summary["batch"], summary["min_cell"]
    parts = ["<h1>Cohort dashboard</h1>",
             f"<p>{b['analyses']} of {b['genomes']} analyses finished with a partner record"
             + (f" ({b['without_analysis']} did not)" if b["without_analysis"] else "") + f". Batch state: {_e(b['state'] or 'unknown')}. "
             f"Contract {_e(b.get('contract'))}, record version {_e(b.get('schema_version'))}, program build {_e(b.get('code_version'))}.</p>"]
    if not summary["described"]:
        parts.append(f"<p><strong>{_e(summary['too_small'])}</strong></p>")
    else:
        a = summary["analysis"]
        parts += ["<h2>The analyses</h2>", "<h3>Status</h3>", _dist(a["status"]), "<h3>Source and genome build</h3>", _dist(a["source"])]
        if summary["callability"]:
            parts += ["<h2>How completely each gene panel was read</h2>",
                      _table(["Panel", "Genomes", "Fraction of the panel's loci called", "Structure resolved in"],
                             [[_e(r["module"]), _shown(r["genomes"]), _e(_q(r.get("snp_callable_fraction"))), _shown(r["structurally_resolved"])] for r in summary["callability"]]),
                      "<p>The fraction of a panel's declared loci that produced a call is not the same as a resolved diplotype.</p>"]
        for key, _title in _DECISION_LISTS:
            section = summary.get(key)
            if not section:
                continue
            rows = []
            for r in section["listed"]:
                states = "; ".join(f"{s['value']}: {s['genomes'] if s.get('genomes') is not None else s.get('text')}" for s in r.get("states", []))
                rows.append([_e(r["decision"]), _e(r.get("mechanism") or ""), _shown(r["genomes"]), _e(states), _e(_q(r.get("expected_present_value")))])
            parts += [f"<h2>{_e(section['title'])}</h2>",
                      _table(["Decision", "Mechanism", "Genomes", "States", "Expected present value (model estimate)"], rows) if rows else "<p>Nothing is listed.</p>",
                      f"<p>{section['unlisted_decisions']} further decision(s) come up in fewer than {k} genomes each and are not listed.</p>" if section["unlisted_decisions"] else ""]
        if summary.get("carrier_screen_panel_fraction_read"):
            parts += ["<h2>Carrier panel</h2>", f"<p>Share of the carrier panel's loci that could be read: {_e(_q(summary['carrier_screen_panel_fraction_read']))}. A negative is not an all-clear.</p>"]
    parts += ["<h2>How to read this page</h2>", "<ul>" + "".join(f"<li>{_e(t)}</li>" for t in summary["reading"]) + "</ul>",
              "<p>Dollar figures are the model's estimates, as each analysis states them; they are not clinical claims, and they are not added across decisions.</p>"]
    return ('<!doctype html>\n<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">'
            "<title>Cohort dashboard</title></head><body>\n" + "\n".join(p for p in parts if p) + "\n</body></html>\n")


# ── writing ───────────────────────────────────────────────────────────────────

def write_dashboard(folder: Path, summary: dict) -> tuple[Path, Path]:
    """The two files of a dashboard, in `folder`, through the emission boundary (an aggregate of genome-derived records is written as one: only under a private root)."""
    from core import artifact_emission as ae
    folder = Path(folder)
    page, data = folder / PAGE_NAME, folder / RESULT_NAME
    ae.emit_text(data, json.dumps(summary, indent=2, sort_keys=True, allow_nan=False) + "\n", writer_id=WRITER_ID, artifact_kind=ae.ArtifactKind.JSON_PAYLOAD)
    ae.emit_text(page, render_html(summary), writer_id=WRITER_ID, artifact_kind=ae.ArtifactKind.HTML_REPORT)
    return page, data


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="python -m serve.cohort_dashboard", description=__doc__.splitlines()[0])
    ap.add_argument("batch", type=Path, metavar="partner_batch.json", help="the result `genomelens batch` wrote")
    ap.add_argument("--out", type=Path, default=None, metavar="DIR", help="where to write the dashboard (default: beside the batch result)")
    ap.add_argument("--min-cell", type=int, default=MIN_CELL, metavar="N", help=f"the smallest count shown as a number (default {MIN_CELL}; at least {FLOOR})")
    args = ap.parse_args(argv)
    try:
        batch = json.loads(args.batch.read_text(encoding="utf-8"))
        summary = summarize(batch, args.min_cell)
    except (OSError, UnicodeDecodeError, ValueError) as e:
        print(f"ERROR: {args.batch}: {e}", file=sys.stderr)
        return 2
    from core import artifact_emission as ae
    folder = (args.out or args.batch.parent).expanduser().resolve()
    ae.establish(established_by="genomelens cohort dashboard", private_roots=(folder,), classification=ae.DataClassification.UNKNOWN)
    folder.mkdir(parents=True, exist_ok=True, mode=0o700)
    page, data = write_dashboard(folder, summary)
    print(f"cohort dashboard: {page}\n  data: {data}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
