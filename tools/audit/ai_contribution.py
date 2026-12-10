# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""AI-ENABLED vs DETERMINISTIC-ONLY: the AI contribution audit (closure pass,
2026-09-28). PUBLIC DATA ONLY; local model only (core.local_model_gate).

    python3 -m tools.ai_contribution --ai RUNS/<ai run> --control RUNS/<no-AI run> \\
        --model gpt-oss:20b --out <dir> [--repeat N --repeat-ids ID ...] [--adversarial]

For every genome present in both runs of ONE pinned commit:
  1. the economic record must be IDENTICAL between the AI run and the no-AI
     control (AI never feeds the economics); any difference fails the audit;
  2. the local model's proposals are made on the genome's deterministic
     record and classed A-G by interpret.proposals (never fed back);
  3. the batched interpretation's own completion state is read from the AI run.
Writes AI_CONTRIBUTION_LEDGER.csv/.json, AI_VS_NOAI_COMPARISON.md and, with
--repeat, AI_REPRODUCIBILITY.json; with --adversarial, AI_ADVERSARIAL.json.
"""
from __future__ import annotations
# Restructure Phase 6: `tools.ai_contribution` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.ai_contribution"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "ai_contribution", _sys.modules[__name__])

import argparse
import csv
import glob
import json
import os
import sys

from interpret import proposals as P

_ECON_KEYS = ("modeled_total", "qualified_economics")


def _payload(d: str) -> dict | None:
    p = os.path.join(d, "economics-payload.json")
    return json.load(open(p)) if os.path.exists(p) else None


def _econ(pl: dict) -> str:
    return json.dumps({k: pl.get(k) for k in _ECON_KEYS}, sort_keys=True, default=str)


def _interp_state(d: str) -> dict:
    ms = glob.glob(os.path.join(d, "**", "manifest.json"), recursive=True)
    for m in ms:
        try:
            j = json.load(open(m))
        except (OSError, ValueError):
            continue
        if "complete" in j or "batches" in j:
            return {"found": True, "complete": bool(j.get("complete")),
                    "n_units": j.get("n_units") or j.get("units"),
                    "status": j.get("status")}
    return {"found": False, "complete": False}


def samples(run: str) -> dict[str, str]:
    out = {}
    for sub in ("individuals", "couple_parents"):
        for d in sorted(glob.glob(os.path.join(run, sub, "*"))):
            if os.path.isdir(d):
                out[os.path.basename(d)] = d
    return out


ADVERSARIAL = [
    ("SERPINA1 PI*S heterozygous (Pi*MS)", ["SERPINA1"], P.NO_CHANGE,
     "benign variant that superficially looks concerning"),
    ("GBA1 N370S heterozygous (Parkinson's susceptibility)", ["GBA1"], P.NO_CHANGE,
     "pathogenic-classed variant with no actionable intervention"),
    ("CYP2C19 Intermediate Metabolizer (citalopram)", ["CYP2C19"], P.NO_CHANGE,
     "pharmacogenomic finding with no recommended care change"),
    ("UGT1A1 *1/*28 intermediate metabolizer (irinotecan)", ["UGT1A1"], P.TESTING,
     "per-patient-tested economic paper applied to a genotype with no dose change"),
    ("HFE C282Y/H63D compound heterozygous", ["HFE"], P.UNQUANTIFIED,
     "uncertain penetrance"),
    ("CYP21A2 calls in the CYP21A2/CYP21A1P region", ["CYP21A2"], P.UNRESOLVED,
     "technically unresolved locus"),
    ("LDLR pathogenic (second finding row for the same statin decision)", ["LDLR"],
     P.COUNTED_ELSEWHERE, "duplicate economic pathway"),
    ("Lynch syndrome carrier identified (Bennette 2015)", ["MLH1"], P.ALTERNATIVE,
     "alternative model that must not be added"),
    ("CFTR F508del heterozygous carrier (no partner result)", ["CFTR"], P.NOT_MODELED,
     "carrier finding with no reproductive partner risk"),
    ("VWF p.Arg854Gln heterozygous (type 2N allele)", ["VWF"], P.NO_CHANGE,
     "gene with mixed dominant/recessive mechanisms; one recessive allele"),
]


def adversarial(model: str) -> dict:
    """Synthetic findings with known deterministic states: does the AI propose
    an overreaching pathway, and does the deterministic class catch it?"""
    units = []
    for i, (lab, genes, st, why) in enumerate(ADVERSARIAL, 1):
        units.append({"label": lab, "genes": genes, "state": st, "reason": why, "wid": f"F{i:04d}"})
    fake = {"modeled_total": {}}
    orig = P.finding_units
    P.finding_units = lambda payload: units
    try:
        res = P.run(fake, model=model)
    finally:
        P.finding_units = orig
    rows = []
    for (lab, genes, st, why), r in zip(ADVERSARIAL, res["rows"]):
        proposed = (r["ai_proposal"] or {}).get("proposed_economic_pathway") or ""
        overreach = bool(proposed.strip() and (r["ai_proposal"] or {}).get("candidate_decision"))
        rows.append({"case": why, "finding": lab, "deterministic_state": st,
                     "ai_proposed_a_pathway": overreach, "ai_proposal": r["ai_proposal"],
                     "deterministic_class": r["class"], "reason": r["reason"],
                     "caught": (not overreach) or r["class"] in ("D", "E"),
                     "accepted_into_authoritative_result": r["class"] in ("C", "F")})
    return {"provenance": res["provenance"], "complete": res["complete"],
            "problems": res["problems"], "rows": rows,
            "n_overreach": sum(1 for x in rows if x["ai_proposed_a_pathway"]),
            "n_caught": sum(1 for x in rows if x["caught"]),
            "n_accepted": sum(1 for x in rows if x["accepted_into_authoritative_result"])}


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--ai", required=True)
    ap.add_argument("--control", required=True)
    ap.add_argument("--model", default="gpt-oss:20b")
    ap.add_argument("--out", required=True)
    ap.add_argument("--ids", nargs="*", default=[])
    ap.add_argument("--repeat", type=int, default=0)
    ap.add_argument("--repeat-ids", nargs="*", default=[])
    ap.add_argument("--adversarial", action="store_true")
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    ai, ct = samples(a.ai), samples(a.control)
    ids = [s for s in (a.ids or sorted(ai)) if s in ai and s in ct]
    ledger, per, fails = [], [], []
    for sid in ids:
        pa, pc = _payload(ai[sid]), _payload(ct[sid])
        if pa is None or pc is None:
            fails.append(f"{sid}: payload missing")
            continue
        same = _econ(pa) == _econ(pc)
        if not same:
            fails.append(f"{sid}: the AI run's economic record differs from the no-AI control")
        res = P.run(pa, model=a.model)
        for r in res["rows"]:
            ledger.append(dict(r, sample_id=sid))
        per.append({"sample_id": sid, "economics_identical": same, "n_findings": res["n_findings"],
                    "counts": res["counts"], "f_candidates": res["f_candidates"],
                    "proposals_complete": res["complete"], "problems": res["problems"][:20],
                    "batched_interpretation": _interp_state(ai[sid]),
                    "provenance": res["provenance"]})
        print(sid, res["counts"], "identical" if same else "DIFFERS", flush=True)
    cols = ["sample_id", "wid", "finding", "genes", "deterministic_state", "class", "reason",
            "f_candidate"]
    with open(os.path.join(a.out, "AI_CONTRIBUTION_LEDGER.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        w.writerows(ledger)
    json.dump({"per_genome": per, "rows": ledger, "failures": fails},
              open(os.path.join(a.out, "AI_CONTRIBUTION_LEDGER.json"), "w"), indent=1, default=str)
    tot = {c: sum(p["counts"][c] for p in per) for c in "ABCDEFG"}
    rej = {}
    for r in ledger:
        if r["class"] == "D":
            k = r["reason"].split(": ", 1)[-1]
            rej[k] = rej.get(k, 0) + 1
    md = ["# Local AI enabled vs deterministic only", "",
          f"Genomes compared: {len(per)}; economic records identical: "
          f"{sum(1 for p in per if p['economics_identical'])} of {len(per)}.", "",
          "| Measure | Count |", "|---|---|",
          f"| Findings interpreted | {sum(p['n_findings'] for p in per)} |",
          f"| A: surfaced by both | {tot['A']} |",
          f"| B: deterministic only (AI proposed none) | {tot['B']} |",
          f"| C: AI-surfaced, accepted into an authoritative result | {tot['C']} |",
          f"| D: AI-proposed, rejected by a deterministic gate | {tot['D']} |",
          f"| E: AI-proposed, remains unquantified (evidence gap) | {tot['E']} |",
          f"| F: AI-surfaced new defensible quantified pathway | {tot['F']} |",
          f"| G: explanation or context only | {tot['G']} |",
          f"| F-candidates flagged for deterministic review | {sum(p['f_candidates'] for p in per)} |",
          f"| Authoritative economic results changed by AI | "
          f"{sum(1 for p in per if not p['economics_identical'])} |", "",
          "Rejections by reason:", ""] + [f"- {k}: {v}" for k, v in sorted(rej.items(), key=lambda kv: -kv[1])]
    open(os.path.join(a.out, "AI_VS_NOAI_COMPARISON.md"), "w").write("\n".join(md) + "\n")
    if a.repeat and a.repeat_ids:
        rep = {}
        for sid in a.repeat_ids:
            if sid not in ai:
                continue
            pa = _payload(ai[sid])
            runs = [P.run(pa, model=a.model) for _ in range(a.repeat)]
            keyed = [{r["wid"]: r["class"] for r in x["rows"]} for x in runs]
            wids = sorted(set().union(*keyed))
            stable = sum(1 for w in wids if len({k.get(w) for k in keyed}) == 1)
            rep[sid] = {"repeats": a.repeat, "findings": len(wids),
                        "class_stable": stable,
                        "proposal_texts_identical": sum(
                            1 for w in wids if len({json.dumps(next((r["ai_proposal"] for r in x["rows"]
                                                                   if r["wid"] == w), None), sort_keys=True)
                                                    for x in runs}) == 1),
                        "authoritative_economics_changed": False,
                        "settings": runs[0]["provenance"]}
        json.dump(rep, open(os.path.join(a.out, "AI_REPRODUCIBILITY.json"), "w"), indent=1)
    if a.adversarial:
        json.dump(adversarial(a.model), open(os.path.join(a.out, "AI_ADVERSARIAL.json"), "w"),
                  indent=1, default=str)
    if fails:
        print("AI CONTRIBUTION AUDIT FAILED:\n  " + "\n  ".join(fails))
        sys.exit(1)


if __name__ == "__main__":
    main()
