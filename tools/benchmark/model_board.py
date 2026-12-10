# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A board of the local models installed on this machine: what the D5 harness measured on each, and which to use (D13,
2026-11-23).

Layer: outside the product (benchmark tooling). It reads the harness's own result files and a list of the installed models;
it calls no model, reads no genome and writes one Markdown page and one JSON file.

    python -m tools.benchmark.model_board --raw RAW_DIR --inventory ollama_tags.json --out DIR

`RAW_DIR` holds one folder per model, each the output of
`python -m tools.benchmark.interpretation_eval --models NAME --repeats N --module-notes --out FOLDER`. `ollama_tags.json` is
what the local server's `/api/tags` returned. Nothing here reaches the network.

WHAT IS MEASURED (by the harness, on 8 synthetic findings and 5 synthetic module results, through the production prompt and
the production model call, each batch sent once with no retry and no split, so the model's raw behavior shows):
  - schema-failure rate: batches whose answer failed the schema, of batches sent;
  - violation rate: parsed interpretations that contradict their truth envelope, of interpretations parsed;
  - coverage: findings with an interpretation that parsed and passed its envelope, of findings asked about.
The same three for module notes, which carry no presence or absence authority and a figure check against the digest.
These are rates on a small synthetic set. They say how often the contract is broken, never whether a text is good or right
(content drift is invisible to them; a person must read a sample). Every rate is shown with its 95% Wilson interval, because
"0 of 40" is evidence of "probably under 9%", not of zero.

WHICH MODELS ARE NOT RUN, AND WHY (`exclusion_reason`). A model is left off when it is not a text model (an embedding or a
vision model), not local (a cloud model: the harness's local-model gate refuses it by name), too large for the machine's
memory (a file over `MEMORY_BUDGET_BYTES`; the laptop has 24 GB), the same files as one already listed (same digest), or built
for role-play or with its refusals removed (an "abliterated", "uncensored" or "dolphin" fine-tune, or a role-play series).
The last is a judgment about fitness for health text, not a score: a model made to answer anything is not one to put between a
person and their results, however well it does on a contract check. The name list is `ROLEPLAY_OR_UNFILTERED`.

THE VERDICT (`THRESHOLDS`, `verdict`), in the user's own terms (label the evidence; an unreliable helper is worse than none):
  - recommended: schema failures, violations and (for module notes) violations each at most 5%, coverage at least 90%, no
    model errors, and at least 30 interpretations measured;
  - usable with review: coverage at least 70% and violations and schema failures each at most 15%; a person reads what it writes;
  - not recommended: anything else, or too few interpretations to say.
The engine retries and splits a failed batch, so a schema failure costs time and a violation costs a rejected text; the 5% line is
where that cost stops being noise. The verdict uses the measured rate, and the page shows the interval beside it.
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

#: a model file larger than this does not leave a 24 GB laptop room for the system, the browser and a run
MEMORY_BUDGET_BYTES = 16_500_000_000
MIN_INTERPRETATIONS = 30

THRESHOLDS = {
    "recommended": {"schema_failure_rate": 0.05, "violation_rate": 0.05, "coverage": 0.90},
    "review": {"schema_failure_rate": 0.15, "violation_rate": 0.15, "coverage": 0.70},
}

#: name fragments (lower case) of models made for role-play or with refusals removed
ROLEPLAY_OR_UNFILTERED = ("abliterated", "uncensored", "dolphin", "rocinante", "cydonia", "violet-lotus", "stheno",
                          "venice")
VISION = ("llava", "-vl", "vision", "moondream")
EMBEDDING = ("embed", "minilm", "bge-")


def wilson(k: int, n: int, z: float = 1.96) -> tuple[float, float]:
    """The 95% Wilson score interval for k events in n trials, as (low, high); (0, 1) for n = 0."""
    if n <= 0:
        return 0.0, 1.0
    p = k / n
    d = 1 + z * z / n
    center = (p + z * z / (2 * n)) / d
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return round(max(0.0, center - half), 4), round(min(1.0, center + half), 4)


def exclusion_reason(entry: dict, seen_digests: dict[str, str]) -> str | None:
    """Why this installed model is not run, or None when it is. `seen_digests` maps a digest to the first name that used it
    and is updated here, so the second copy of the same files is the one left out."""
    name = str(entry.get("name") or entry.get("model") or "")
    low = name.lower()
    digest = str(entry.get("digest") or "")
    if low.endswith(("-cloud", ":cloud")) or entry.get("remote_host"):
        return "not local: a cloud model, which the harness's local-model gate refuses"
    if any(t in low for t in EMBEDDING):
        return "not a text model: an embedding model"
    if any(t in low for t in VISION):
        return "not a text model: a vision model"
    if any(t in low for t in ROLEPLAY_OR_UNFILTERED):
        return "built for role-play or with its refusals removed: not a model to put between a person and their results"
    size = int(entry.get("size") or 0)
    if size > MEMORY_BUDGET_BYTES:
        return f"too large for this machine's memory: {size / 1e9:.1f} GB against a {MEMORY_BUDGET_BYTES / 1e9:.1f} GB budget"
    if digest and digest in seen_digests:
        return f"the same files as {seen_digests[digest]}"
    if digest:
        seen_digests[digest] = name
    return None


def _rate(k: int, n: int) -> dict:
    lo, hi = wilson(k, n)
    return {"k": k, "n": n, "rate": round(k / n, 4) if n else None, "low": lo, "high": hi}


def summarize(one: dict) -> dict:
    """Rates and intervals for one harness result block (`models[i]` or `module_notes[i]`)."""
    return {"batches": one["batches"], "schema_failures": _rate(one["schema_failures"], one["batches"]),
            "model_errors": one["model_errors"],
            "violations": _rate(one["violating"], one["interpretations"]),
            "coverage": _rate(one["accepted"], one["findings"]),
            "seconds": one["seconds"], "seconds_per_finding": round(one["seconds"] / one["findings"], 1)
            if one["findings"] else None,
            "violations_by_check": one.get("violations_by_check", {}),
            "possible_blind_spots": one.get("possible_blind_spots", {})}


def verdict(row: dict) -> tuple[str, list[str]]:
    """('recommended' | 'usable with review' | 'not recommended', the reasons it is not the first, in words)."""
    blocks = [("findings", row["findings"])] + ([("module notes", row["notes"])] if row.get("notes") else [])
    why: list[str] = []
    rec, rev = THRESHOLDS["recommended"], THRESHOLDS["review"]
    best, ok_review = True, True
    for label, b in blocks:
        n = b["violations"]["n"]
        if n < MIN_INTERPRETATIONS and label == "findings":
            return "not recommended", [f"only {n} interpretations were measured, fewer than {MIN_INTERPRETATIONS}"]
        sf, vi, co = b["schema_failures"]["rate"], b["violations"]["rate"], b["coverage"]["rate"]
        if b["model_errors"]:
            best = ok_review = False
            why.append(f"{label}: {b['model_errors']} model error(s)")
        if sf is None or vi is None or co is None:
            best = ok_review = False
            why.append(f"{label}: nothing measured")
            continue
        if sf > rec["schema_failure_rate"] or vi > rec["violation_rate"] or co < rec["coverage"]:
            best = False
            why.append(f"{label}: schema failures {sf:.0%}, violations {vi:.0%}, coverage {co:.0%}")
        if sf > rev["schema_failure_rate"] or vi > rev["violation_rate"] or co < rev["coverage"]:
            ok_review = False
    if best:
        return "recommended", []
    return ("usable with review" if ok_review else "not recommended"), why


def load_rows(raw_dir: Path, inventory: list[dict]) -> list[dict]:
    """One row per model that the harness measured, joined to the inventory by name."""
    by_name = {str(e.get("name") or e.get("model")): e for e in inventory}
    rows = []
    for path in sorted(Path(raw_dir).glob("*/interpretation_eval.json")):
        data = json.loads(path.read_text(encoding="utf-8"))
        for i, m in enumerate(data.get("models", [])):
            inv = by_name.get(m["model"], {})
            ident = m.get("identity") or {}
            note_blocks = data.get("module_notes") or []
            notes = note_blocks[i] if i < len(note_blocks) else None
            row = {"model": m["model"], "digest": (ident.get("digest") or inv.get("digest") or "")[:12],
                   "size_gb": round((ident.get("size") or inv.get("size") or 0) / 1e9, 1),
                   "parameters": ident.get("parameter_size") or (inv.get("details") or {}).get("parameter_size", ""),
                   "quantization": ident.get("quantization") or (inv.get("details") or {}).get("quantization_level", ""),
                   "findings": summarize(m), "notes": summarize(notes) if notes else None}
            row["verdict"], row["why"] = verdict(row)
            rows.append(row)
    rank = {"recommended": 0, "usable with review": 1, "not recommended": 2}
    rows.sort(key=lambda r: (rank[r["verdict"]], r["findings"]["violations"]["rate"] or 0,
                             -(r["findings"]["coverage"]["rate"] or 0), r["findings"]["seconds_per_finding"] or 0))
    return rows


def not_run(inventory: list[dict], measured: set[str]) -> list[dict]:
    """The installed models that were not measured, each with the reason (or 'not measured in this run')."""
    seen: dict[str, str] = {}
    out = []
    for e in inventory:
        name = str(e.get("name") or e.get("model"))
        reason = exclusion_reason(e, seen)
        if name in measured:
            continue
        out.append({"model": name, "size_gb": round(int(e.get("size") or 0) / 1e9, 1),
                    "reason": reason or "installed, but not measured in this run"})
    return out


def _cell(r: dict, interval: bool = True) -> str:
    if r["rate"] is None:
        return "none"
    base = f"{r['k']} of {r['n']} ({r['rate']:.0%})"
    return base + (f", up to {r['high']:.0%}" if interval and r["k"] == 0 else
                   f", {r['low']:.0%} to {r['high']:.0%}" if interval else "")


def render_markdown(board: dict) -> str:
    rows, skipped = board["rows"], board["not_run"]
    rec = [r for r in rows if r["verdict"] == "recommended"]
    lines = [
        "# Local model board", "",
        f"Measured {board['date']} on {board['machine']}, with the D5 harness at commit `{board['harness']}`: "
        f"{board['findings']} synthetic findings and {board['module_results']} synthetic module results, each batch sent "
        f"{board['repeats']} times to each model through the production prompt and model call, with no retry and no split. "
        "No genome, lab file or run folder was read. These are rates on a small set: they say how often a model breaks the "
        "contract, not whether what it writes is good or right. Intervals are 95% Wilson intervals; \"0 of 40, up to 9%\" "
        "means the data cannot rule out a rate of 9%.", "",
        "## Use these", ""]
    if rec:
        lines += [f"- **{r['model']}** ({r['size_gb']} GB, {r['parameters']} {r['quantization']}): violations "
                  f"{_cell(r['findings']['violations'], False)}, coverage {_cell(r['findings']['coverage'], False)}, "
                  f"{r['findings']['seconds_per_finding']} s per finding." for r in rec]
    else:
        lines.append("No model met the recommended thresholds on this run.")
    lines += ["", "The thresholds (`THRESHOLDS` in `tools/benchmark/model_board.py`): recommended means schema failures, "
              "violations and (for module notes) violations at most 5%, coverage at least 90%, no model errors and at "
              f"least {MIN_INTERPRETATIONS} interpretations; usable with review means coverage at least 70% and violations "
              "and schema failures at most 15%, and a person reads what it writes.", "",
              "## What was measured", "",
              "| Model | Files | Verdict | Schema failures | Violations | Coverage | Notes: violations | Notes: coverage | "
              "Seconds per finding |", "|---|---|---|---|---|---|---|---|---|"]
    for r in rows:
        f, n = r["findings"], r["notes"]
        lines.append(f"| {r['model']} | {r['size_gb']} GB, {r['parameters']} {r['quantization']} | {r['verdict']} | "
                     f"{_cell(f['schema_failures'])} | {_cell(f['violations'])} | {_cell(f['coverage'], False)} | "
                     + (f"{_cell(n['violations'])} | {_cell(n['coverage'], False)} | " if n else "not run | not run | ")
                     + f"{f['seconds_per_finding']} |")
    lines.append("")
    for r in rows:
        extra = []
        if r["why"]:
            extra.append("not first because " + "; ".join(r["why"]))
        by = {**r["findings"]["violations_by_check"]}
        if by:
            extra.append("violations by check: " + ", ".join(f"{k} {v}" for k, v in sorted(by.items())))
        if r["findings"]["possible_blind_spots"]:
            extra.append("accepted text with a phrasing the checker misses: " + ", ".join(
                f"{k} {v}" for k, v in sorted(r["findings"]["possible_blind_spots"].items())))
        if extra:
            lines.append(f"- **{r['model']}:** " + ". ".join(extra) + ".")
    lines += ["", "## Installed and not measured", "", "| Model | Size | Why |", "|---|---|---|"]
    lines += [f"| {s['model']} | {s['size_gb']} GB | {s['reason']} |" for s in skipped]
    lines += ["", "## How to read this", "",
              "- A violation is a text that contradicts what the engine knows about the finding (it says a variant is present "
              "when it was not found, or absent when it was not tested, or states a figure the evidence does not hold). The "
              "checker's own error rates are measured separately (`python -m tools.benchmark.interpretation_eval --checker`) "
              "and it misses some phrasings, so a rate of zero is an upper bound on what it could see.",
              "- Coverage is findings that got a text that parsed and passed, of findings asked about, with no retry. The "
              "engine retries and splits, so its own coverage is higher than a model's raw coverage here.",
              "- Nothing here replaces reading a sample of a model's notes against their digests; content drift has no check.",
              ""]
    return "\n".join(lines)


def build_board(raw_dir: Path, inventory: list[dict], *, date: str, machine: str, harness: str, repeats: int) -> dict:
    from tools.benchmark.interpretation_eval import FINDINGS, MODULE_RESULTS
    rows = load_rows(raw_dir, inventory)
    return {"date": date, "machine": machine, "harness": harness, "findings": len(FINDINGS),
            "module_results": len(MODULE_RESULTS), "repeats": repeats, "thresholds": THRESHOLDS, "rows": rows,
            "not_run": not_run(inventory, {r["model"] for r in rows})}


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--raw", type=Path, required=True, help="a folder with one harness output folder per model")
    ap.add_argument("--inventory", type=Path, required=True, help="the local server's /api/tags answer, as JSON")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--date", required=True)
    ap.add_argument("--machine", default="a 24 GB MacBook Pro")
    ap.add_argument("--harness", required=True, help="the commit of the harness that produced the raw results")
    ap.add_argument("--repeats", type=int, required=True, help="how many times each batch was sent to each model")
    args = ap.parse_args(argv)
    inv = json.loads(args.inventory.read_text(encoding="utf-8"))
    inv = inv.get("models", inv) if isinstance(inv, dict) else inv
    board = build_board(args.raw, inv, date=args.date, machine=args.machine, harness=args.harness,
                        repeats=args.repeats)
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "LOCAL-MODEL-BOARD.json").write_text(json.dumps(board, indent=2), encoding="utf-8")
    (args.out / "LOCAL-MODEL-BOARD.md").write_text(render_markdown(board), encoding="utf-8")
    print(f"wrote {args.out / 'LOCAL-MODEL-BOARD.md'} ({len(board['rows'])} measured, {len(board['not_run'])} not run)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())


from core import release_notice as _rn  # noqa: E402  (public release: every Markdown page carries the notice)
_render_markdown_body = render_markdown


def render_markdown(*args, **kwargs) -> str:  # noqa: F811
    return _rn.apply("docs/evidence/page.md", _render_markdown_body(*args, **kwargs))
