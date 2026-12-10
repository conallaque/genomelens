# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The gate the batched interpretation path must pass before it can become the default (D15, 2026-11-23).

Layer: outside the product (benchmark tooling). It reads the parity table (`interpret.run.LEGACY_PARITY`) and a file of
measured rates, and says whether the default may change. It calls no model and reads no genome.

    python -m tools.benchmark.batched_parity_gate [--measure FILE]
    python -m tools.benchmark.batched_parity_gate --summarize BATCHED_RAW LEGACY_RAW --date D --harness H --repeats N --out FILE

THE RULE (the project's, relayed by the coordinator on 2026-11-23): the batched path becomes the default only when the parity table
shows parity AND the D5 evaluation shows no worse a violation rate. That is conditions 1 and 2 below. **Condition 3 is Lane D's own
addition, not part of the project's rule**, from the same principle (see the notes); it can be removed by dropping `default_model_fit`
from `judge` and from its tests, and the gate would still fail while the table has rows left. Three conditions, all required:
  1. TABLE. Every legacy output is covered, owned by a section that already interprets its decisions, or not produced by design
     (`interpret.run.ACCEPTED_STATES`). A row that is none, partial or built is work left.
  2. NO WORSE, ON THE SAME CHECK. For each measured model, the batched module notes' violation rate is no higher than the
     legacy module notes' rate when the legacy notes are checked by the batched checker (no presence or absence claim, no figure
     the digest does not hold). At least one model must be measured. This is the only place legacy and batched can be compared
     on one contract: the legacy per-category texts have no per-finding envelope to check against.
  3. THE DEFAULT MODEL IS FIT. For the default model (`DEFAULT_MODEL`, the privacy mode's own default), the batched per-finding
     interpretation has at most 5% schema failures, at most 5% violations and at least 90% coverage, measured without retry
     (the engine's own retry and split only help), **on every set it was measured on** (2026-11-27: the committed measure's own set
     and the two held-out sets of D22, `default_model_other_sets`). The first version read only the first set, so a later set that
     moved the verdict (the third, 2026-11-25: 12% violations, 88% coverage) could not stop the gate: when the project's three
     decisions of 2026-11-27 completed the parity table, the gate passed on the first set alone and the default would have flipped.
A rate is a point estimate on a small synthetic set; the gate prints each beside its 95% Wilson interval and never hides a
condition that holds only by the point estimate. The measure file is `docs/evidence/BATCHED-PARITY-MEASURE.json`, built from the
harness's own outputs by `--summarize`.

`tests/unit/test_batched_parity_gate.py` ties the default to this verdict in both directions: while the gate does not pass, the
default must stay legacy; the day it passes, the test fails until the default is changed, so neither can drift.
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from typing import Any

from core.privacy_mode import PERSONAL_DEFAULT_MODEL


def wilson(k: int, n: int, z: float = 1.96) -> tuple[float, float]:
    """The 95% Wilson score interval for k events in n trials (the same function as `tools.benchmark.model_board.wilson`, kept
    here so this tool does not depend on the board's branch)."""
    if n <= 0:
        return 0.0, 1.0
    p = k / n
    d = 1 + z * z / n
    center = (p + z * z / (2 * n)) / d
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return round(max(0.0, center - half), 4), round(min(1.0, center + half), 4)

#: the default model the personal and benchmark modes use (`core/privacy_mode.py`); the CLI's own default is not installed here
DEFAULT_MODEL = PERSONAL_DEFAULT_MODEL      # one source: the privacy mode's own default (D22 re-chose it on the board, 2026-11-24)
MEASURE_PATH = Path(__file__).resolve().parents[2] / "docs" / "evidence" / "BATCHED-PARITY-MEASURE.json"
FINDINGS_LIMITS = {"schema_failure_rate": 0.05, "violation_rate": 0.05, "coverage": 0.90}


def _rate(k: int, n: int) -> dict:
    lo, hi = wilson(k, n)
    return {"k": k, "n": n, "rate": round(k / n, 4) if n else None, "low": lo, "high": hi}


def _block(m: dict) -> dict:
    return {"batches": m["batches"], "schema_failures": _rate(m["schema_failures"], m["batches"]),
            "model_errors": m["model_errors"], "violations": _rate(m["violating"], m["interpretations"]),
            "coverage": _rate(m["accepted"], m["findings"]), "kept": m["interpretations"],
            "violations_by_check": m.get("violations_by_check", {})}


def summarize(batched_raw: Path, legacy_raw: Path, *, date: str, harness: str, repeats: int) -> dict:
    """The measure file from the harness outputs: for each model present in both, its batched findings and module notes (from
    `batched_raw/*/interpretation_eval.json`) and its legacy module notes (from `legacy_raw/*/...`)."""
    def read(root: Path, key: str) -> dict[str, dict]:
        out = {}
        for path in sorted(Path(root).glob("*/interpretation_eval.json")):
            data = json.loads(path.read_text(encoding="utf-8"))
            for block in data.get(key, []):
                out[block["model"]] = block
        return out
    findings, notes, legacy = read(batched_raw, "models"), read(batched_raw, "module_notes"), read(legacy_raw, "legacy_module_notes")
    models = [m for m in findings if m in notes and m in legacy]
    return {"date": date, "harness": harness, "repeats": repeats,
            "models": [{"model": m, "batched_findings": _block(findings[m]), "batched_notes": _block(notes[m]),
                        "legacy_notes": _block(legacy[m])} for m in models]}


def judge(parity: dict, measure: dict | None, *, default_model: str = DEFAULT_MODEL) -> dict:
    """The verdict: {passes, conditions: {table, no_worse, default_model_fit}, reasons}. Each condition carries its evidence."""
    from interpret.run import ACCEPTED_STATES
    left = [label for label, row in parity.items() if row[1] not in ACCEPTED_STATES]
    table: dict[str, Any] = {"ok": not left, "rows_left": left}
    models = (measure or {}).get("models", [])
    compared: list[dict] = []
    worse: list[str] = []
    for m in models:
        b, lg = m["batched_notes"]["violations"], m["legacy_notes"]["violations"]
        row = {"model": m["model"], "batched": b, "legacy": lg,
               "no_worse": b["rate"] is not None and lg["rate"] is not None and b["rate"] <= lg["rate"]}
        compared.append(row)
        if not row["no_worse"]:
            worse.append(m["model"])
    no_worse: dict[str, Any] = {"ok": bool(compared) and not worse, "compared": compared, "worse": worse,
                "note": "" if compared else "no model was measured on both paths"}
    default = next((m for m in models if m["model"] == default_model), None)
    fit: dict[str, Any] = {"ok": False, "model": default_model, "evidence": None,
                           "note": "the default model was not measured"}
    if default:
        f = default["batched_findings"]
        sf, vi, co = f["schema_failures"]["rate"], f["violations"]["rate"], f["coverage"]["rate"]
        ok = (sf is not None and vi is not None and co is not None and f["model_errors"] == 0
              and sf <= FINDINGS_LIMITS["schema_failure_rate"] and vi <= FINDINGS_LIMITS["violation_rate"]
              and co >= FINDINGS_LIMITS["coverage"])
        sets = [{"set": "the committed measure's own set", "ok": ok, "schema_failures": sf, "violations": vi, "coverage": co}]
        for other in (measure or {}).get("default_model_other_sets", []):
            o_sf, o_vi, o_co = other["schema_failures"] / other["batches"], other["violating"] / other["interpretations"], other["accepted"] / other["findings"]
            o_ok = (o_sf <= FINDINGS_LIMITS["schema_failure_rate"] and o_vi <= FINDINGS_LIMITS["violation_rate"] and o_co >= FINDINGS_LIMITS["coverage"])
            sets.append({"set": other["set"], "ok": o_ok, "schema_failures": round(o_sf, 4), "violations": round(o_vi, 4), "coverage": round(o_co, 4),
                         "source": other.get("source", "")})
        failing = [s["set"] for s in sets if not s["ok"]]
        fit = {"ok": all(s["ok"] for s in sets), "model": default_model, "evidence": f, "sets": sets,
               "note": f"{default_model} misses a limit on: {'; '.join(failing)}" if failing else ""}
    reasons = []
    if not table["ok"]:
        reasons.append(f"{len(left)} legacy output(s) not yet covered, owned or by design: {', '.join(left)}")
    if not no_worse["ok"]:
        reasons.append(no_worse["note"] or f"the batched module notes are worse than legacy for {', '.join(worse)}")
    if not fit["ok"]:
        reasons.append(fit["note"] or f"{default_model} misses a limit on per-finding interpretation")
    return {"passes": table["ok"] and no_worse["ok"] and fit["ok"],
            "conditions": {"table": table, "no_worse": no_worse, "default_model_fit": fit}, "reasons": reasons}


def load_measure(path: Path = MEASURE_PATH) -> dict | None:
    return json.loads(path.read_text(encoding="utf-8")) if path.exists() else None


def verdict_now() -> dict:
    """The verdict on the committed table and the committed measure file."""
    from interpret.run import LEGACY_PARITY
    return judge(LEGACY_PARITY, load_measure())


def _pct(r: dict) -> str:
    return "none" if r["rate"] is None else f"{r['k']} of {r['n']} ({r['rate']:.0%}; {r['low']:.0%} to {r['high']:.0%})"


def render(v: dict) -> str:
    c = v["conditions"]
    lines = [f"Batched interpretation default gate: {'PASSES' if v['passes'] else 'does NOT pass'}", ""]
    lines.append(f"1. Parity table: {'ok' if c['table']['ok'] else 'rows left: ' + ', '.join(c['table']['rows_left'])}")
    lines.append(f"2. No worse than legacy, on the batched checker: {'ok' if c['no_worse']['ok'] else 'NOT met'}")
    for row in c["no_worse"]["compared"]:
        lines.append(f"   {row['model']}: batched {_pct(row['batched'])}, legacy {_pct(row['legacy'])}")
    if c["no_worse"]["note"]:
        lines.append(f"   {c['no_worse']['note']}")
    f = c["default_model_fit"]
    lines.append(f"3. The default model ({f['model']}) is fit: {'ok' if f['ok'] else 'NOT met'}")
    if f["evidence"]:
        e = f["evidence"]
        lines.append(f"   schema failures {_pct(e['schema_failures'])}, violations {_pct(e['violations'])}, coverage {_pct(e['coverage'])}")
    elif f["note"]:
        lines.append(f"   {f['note']}")
    return "\n".join(lines) + "\n"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--measure", type=Path, default=MEASURE_PATH)
    ap.add_argument("--summarize", nargs=2, metavar=("BATCHED_RAW", "LEGACY_RAW"))
    ap.add_argument("--date")
    ap.add_argument("--harness")
    ap.add_argument("--repeats", type=int)
    ap.add_argument("--out", type=Path)
    args = ap.parse_args(argv)
    if args.summarize:
        if not (args.date and args.harness and args.repeats and args.out):
            ap.error("--summarize needs --date, --harness, --repeats and --out")
        m = summarize(Path(args.summarize[0]), Path(args.summarize[1]), date=args.date, harness=args.harness,
                      repeats=args.repeats)
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(m, indent=2), encoding="utf-8")
        print(f"wrote {args.out}: {len(m['models'])} model(s)")
        return 0
    from interpret.run import LEGACY_PARITY
    v = judge(LEGACY_PARITY, load_measure(args.measure))
    print(render(v), end="")
    return 0 if v["passes"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
