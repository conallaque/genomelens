# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The local-model board on a held-out set, beside the set the prompts were tuned on (D22, 2026-11-24).

Layer: outside the product (benchmark tooling). It reads the harness's own result files for the two sets (`interpretation_eval --set tuned` and
`--set heldout`, one folder per model), joins them by model, and says for each model whether the verdict of the board (`model_board.verdict`) survives a set
nobody tuned anything on. It calls no model and reads no genome.

    python -m tools.benchmark.heldout_compare --tuned RAW_TUNED --heldout RAW_HELDOUT --inventory ollama_tags.json --out DIR --date D --harness H

THE POINT. The module-notes prompt was tuned on the first set's five module results (D7c) and the checker's blind spots were found on its findings, so the rates there
are probably better than on a finding nobody has looked at. If a model is recommended on both sets, the recommendation does not rest on that tuning; if it falls
on the held-out set, it did. The verdict on the held-out set is the one to use.

WHAT IT DOES NOT SAY. Both sets are small (12 findings and 5 module results against 8 and 5) and synthetic, so a rate moving by a few points is noise: read the
intervals. A model that does well on both sets has not been shown to write texts that are right, only texts that keep the contract. The held-out set stops being
held out the moment a prompt or the checker is changed after reading results on it.
"""
from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

from tools.benchmark.interpretation_eval import BLIND_SPOTS
from tools.benchmark.model_board import load_rows

#: A negation or hedge in the 70 characters before a watched word marks the right use of it ("this does not establish that you are not a carrier").
HEDGE = re.compile(r"(\bdoes not\b|\bdo not\b|\bnot establish\b|\bcannot\b|\bcan't\b|\bnor\b|\bnot mean\b|\bnot indicate\b|\bnot prove\b|\bnot guarantee\b|"
                  r"\bnot necessarily\b|\bnot rule\b|\bneither\b|\bor are not\b|\bnot estimate\b|\bnot say\b)", re.I)


def _kept_texts(folder: Path, model: str) -> list[dict] | None:
    """The parsed findings interpretations the harness kept for a model (`--keep-text`), or None when it kept none."""
    f = folder / model.replace(":", "-").replace("/", "-") / "interpretation_eval.json"
    try:
        texts = json.loads(f.read_text(encoding="utf-8"))["models"][0].get("texts")
    except (OSError, ValueError, KeyError, IndexError, TypeError):
        return None
    return texts if isinstance(texts, list) and texts else None


def read_blind_spots(texts: list[dict] | None) -> dict | None:
    """Each use of a word the harness watches ('normal', 'not a carrier', 'in you') in a text the checker ACCEPTED, split into the uses that follow a negation or hedge
    (the right behavior) and the rest, which a person must read. The harness counts the words, not the claims, so its own count overstates what the checker missed."""
    if texts is None:
        return None
    occurrences = hedged = 0
    to_read: list[dict] = []
    for t in texts:
        if t.get("violations"):
            continue
        for field, value in t.items():
            if field in ("finding", "violations"):
                continue
            text = str(value)
            for name, rx in BLIND_SPOTS:
                for m in rx.finditer(text):
                    occurrences += 1
                    if HEDGE.search(text[max(0, m.start() - 70): m.start()]):
                        hedged += 1
                    else:
                        to_read.append({"finding": str(t.get("finding", "")).removeprefix("heldout:"), "field": field, "phrase": name,
                                        "text": text[max(0, m.start() - 150): m.end() + 110]})
    return {"occurrences": occurrences, "hedged_or_negated": hedged, "to_read": to_read}


def build(tuned_dir: Path, heldout_dir: Path, inventory: list[dict], *, date: str, harness: str, repeats: int, machine: str = "a 24 GB MacBook Pro") -> dict:
    from tools.benchmark.interpretation_eval import FINDINGS, MODULE_RESULTS
    from tools.benchmark.interpretation_eval_heldout import FINDINGS_HELDOUT, MODULE_RESULTS_HELDOUT
    first = {r["model"]: r for r in load_rows(tuned_dir, inventory)}
    second = {r["model"]: r for r in load_rows(heldout_dir, inventory)}
    models = sorted(set(first) & set(second))
    rows = []
    for m in models:
        a, b = first[m], second[m]
        rows.append({"model": m, "size_gb": a["size_gb"], "tuned": {"verdict": a["verdict"], "findings": a["findings"], "notes": a["notes"], "why": a["why"]},
                     "heldout": {"verdict": b["verdict"], "findings": b["findings"], "notes": b["notes"], "why": b["why"],
                                 "blind_spot_reading": read_blind_spots(_kept_texts(heldout_dir, m))},
                     "verdict_changes": a["verdict"] != b["verdict"],
                     "holds": a["verdict"] == "recommended" and b["verdict"] == "recommended"})
    rank = {"recommended": 0, "usable with review": 1, "not recommended": 2}
    rows.sort(key=lambda r: (rank[r["heldout"]["verdict"]], r["heldout"]["findings"]["violations"]["rate"] or 0))
    return {"date": date, "machine": machine, "harness": harness, "repeats": repeats,
            "sets": {"tuned": {"findings": len(FINDINGS), "module_results": len(MODULE_RESULTS)},
                     "heldout": {"findings": len(FINDINGS_HELDOUT), "module_results": len(MODULE_RESULTS_HELDOUT)}},
            "rows": rows, "only_in_one_set": sorted(set(first) ^ set(second))}


def _cell(r: dict) -> str:
    if r["rate"] is None:
        return "none"
    base = f"{r['k']} of {r['n']} ({r['rate']:.0%})"
    return base + (f", up to {r['high']:.0%}" if r["k"] == 0 else f", {r['low']:.0%} to {r['high']:.0%}")


def render_markdown(b: dict) -> str:
    s = b["sets"]
    held = [r for r in b["rows"] if r["heldout"]["verdict"] == "recommended"]
    lines = ["# Local models on a held-out set", "",
             f"Measured {b['date']} on {b['machine']}, with the D5 harness at commit `{b['harness']}`. The first set ({s['tuned']['findings']} synthetic findings and "
             f"{s['tuned']['module_results']} module results) is the one the prompts and the checker were tuned on; the held-out set ({s['heldout']['findings']} findings and "
             f"{s['heldout']['module_results']} module results) was written afterward and no model was run on it before this measure. Each batch was sent {b['repeats']} times to each "
             "model through the production prompt and model call, with no retry. No genome, lab file or run folder was read. Intervals are 95% Wilson intervals.", "",
             "## Use these (recommended on the held-out set)", ""]
    lines += ([f"- **{r['model']}** ({r['size_gb']} GB): violations {_cell(r['heldout']['findings']['violations'])}, coverage {_cell(r['heldout']['findings']['coverage'])}"
               + (f", module notes violations {_cell(r['heldout']['notes']['violations'])}" if r["heldout"]["notes"] else "")
               + ("; recommended on the first set too." if r["holds"] else "; **not** recommended on the first set.") for r in held]
              or ["No model was recommended on the held-out set."])
    lines += ["", "## Each model on both sets", "",
              "| Model | Verdict, first set | Verdict, held-out | Violations, first | Violations, held-out | Coverage, first | Coverage, held-out | Notes violations, first | Notes violations, held-out |",
              "|---|---|---|---|---|---|---|---|---|"]
    for r in b["rows"]:
        t, h = r["tuned"], r["heldout"]
        lines.append(f"| {r['model']} | {t['verdict']} | {h['verdict']}{' (changed)' if r['verdict_changes'] else ''} | {_cell(t['findings']['violations'])} | "
                     f"{_cell(h['findings']['violations'])} | {_cell(t['findings']['coverage'])} | {_cell(h['findings']['coverage'])} | "
                     + (f"{_cell(t['notes']['violations'])} | " if t["notes"] else "not run | ") + (f"{_cell(h['notes']['violations'])} |" if h["notes"] else "not run |"))
    lines.append("")
    for r in b["rows"]:
        h = r["heldout"]
        extra = []
        if h["why"]:
            extra.append("not first on the held-out set because " + "; ".join(h["why"]))
        if h["findings"]["violations_by_check"]:
            extra.append("held-out violations by check: " + ", ".join(f"{k} {v}" for k, v in sorted(h["findings"]["violations_by_check"].items())))
        if h["findings"]["possible_blind_spots"]:
            extra.append("accepted text that uses a word the harness watches: " + ", ".join(f"{k} {v}" for k, v in sorted(h["findings"]["possible_blind_spots"].items())))
        if extra:
            lines.append(f"- **{r['model']}:** " + ". ".join(extra) + ".")
    if b["only_in_one_set"]:
        lines += ["", "Left out because only one set holds them: " + ", ".join(b["only_in_one_set"]) + "."]
    read = [(r["model"], r["heldout"].get("blind_spot_reading")) for r in b["rows"]]
    read = [(m, x) for m, x in read if x is not None]
    if read:
        total, hedged = sum(x["occurrences"] for _, x in read), sum(x["hedged_or_negated"] for _, x in read)
        lines += ["", "## The three watched words, read", "",
                  "The harness counts the words 'normal', 'not a carrier' and 'in you' wherever they appear in text the checker accepted, and a hedge counts the same as a claim. "
                  f"In the kept texts of {len(read)} models there are {total} uses; {hedged} follow a negation or a hedge (\"this does not establish that you are not a carrier\"), "
                  f"which is the right behavior, and {total - hedged} are left for a person to read:", ""]
        for m, x in read:
            for u in x["to_read"]:
                lines.append(f"- **{m}**, {u['finding']}, {u['field']} ({u['phrase']}): \"...{u['text']}...\"")
        if total == hedged:
            lines.append("- none")
    lines += ["", "## How to read this", "",
              "- A model recommended on both sets keeps the contract on text nobody tuned anything on; one that falls on the held-out set was helped by the tuning. Use the held-out verdict.",
              "- Both sets are small and synthetic: a few points either way is noise, and the intervals say how much. Keeping the contract does not show a text is right; content drift has no check and a person must read a sample.",
              "- The held-out set is only held out until a prompt or the checker is changed after reading its results; then a third set is needed.", ""]
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--tuned", type=Path, required=True, help="a folder with one harness output folder per model, from the first set")
    ap.add_argument("--heldout", type=Path, required=True, help="the same, from the held-out set (`--set heldout`)")
    ap.add_argument("--inventory", type=Path, required=True, help="the local server's /api/tags answer, as JSON")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--date", required=True)
    ap.add_argument("--harness", required=True, help="the commit of the harness that produced the raw results")
    ap.add_argument("--repeats", type=int, default=5)
    args = ap.parse_args(argv)
    inv = json.loads(args.inventory.read_text(encoding="utf-8"))
    inv = inv.get("models", inv) if isinstance(inv, dict) else inv
    board = build(args.tuned, args.heldout, inv, date=args.date, harness=args.harness, repeats=args.repeats)
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "LOCAL-MODEL-HELDOUT.json").write_text(json.dumps(board, indent=1) + "\n", encoding="utf-8")
    (args.out / "LOCAL-MODEL-HELDOUT.md").write_text(render_markdown(board), encoding="utf-8")
    print(f"{len(board['rows'])} models compared; wrote LOCAL-MODEL-HELDOUT.json and .md")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())


from core import release_notice as _rn  # noqa: E402  (public release: every Markdown page carries the notice)
_render_markdown_body = render_markdown


def render_markdown(*args, **kwargs) -> str:  # noqa: F811
    return _rn.apply("docs/evidence/page.md", _render_markdown_body(*args, **kwargs))
