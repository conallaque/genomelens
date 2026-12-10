# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The program's SMN1/SMN2 call on the GeT-RM SMN reference genomes in 1000 Genomes 30x (lane E, T1, 2026-12-04).

    python3 -m tools.benchmark.public_truth_smn --ref GRCh38.fa --cram-urls cram_urls.json --cache DIR
    python3 -m tools.benchmark.public_truth_smn --score DIR

PUBLIC DATA ONLY. Each sample's NYGC 30x CRAM is read remotely, only in the SMN regions, by the production adapter `core.smn_calls.call_smn`
(pinned SMNCopyNumberCaller), the same way `tools/benchmark/validate_smn.py` reads its MLPA samples. One JSON per sample in `<cache>/smn/`,
written when done; a finished sample is skipped on a restart.

TRUTH. `validation/public_truth/getrm_smn.tsv`: the GeT-RM consensus SMN1 and SMN2 copy numbers (Prior et al., J Mol Diagn 2021). SCORED:
SMN1 copies, SMN2 copies (the caller's intact SMN2 count, `smn2_cn`; its SMN2delta7-8 count is separate) and the carrier flag (SMN1 = 1).
NOT SCORED: the silent-carrier marker g.27134T>G (rs143838139): the program does not output it.
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
TRUTH = ROOT / "validation" / "public_truth" / "getrm_smn.tsv"


def load_truth() -> dict[str, dict]:
    with TRUTH.open(encoding="utf-8") as h:
        rows = csv.DictReader((ln for ln in h if not ln.startswith("#")), delimiter="\t")
        return {r["sample"]: {"smn1": int(r["smn1"]), "smn2": int(r["smn2"]), "marker": r["rs143838139_detected"]}
                for r in rows if r["in_1000g_30x"] == "True"}


def score_one(truth: dict, call: dict) -> dict:
    if call.get("smn1") is None:
        return {"outcome": "no_call", "status": call.get("status")}
    carrier_truth = truth["smn1"] == 1
    return {"outcome": "match" if (call["smn1"], call["smn2"]) == (truth["smn1"], truth["smn2"]) else "MISMATCH",
            "smn1_match": call["smn1"] == truth["smn1"], "smn2_match": call["smn2"] == truth["smn2"],
            "carrier_truth": carrier_truth, "carrier_called": bool(call.get("is_carrier")) or call["smn1"] == 1,
            "carrier_match": carrier_truth == (bool(call.get("is_carrier")) or call["smn1"] == 1)}


def score(cache: Path) -> dict:
    truth = load_truth()
    rows = []
    for sample, t in sorted(truth.items()):
        path = cache / "smn" / f"{sample}.json"
        call = json.loads(path.read_text()) if path.exists() else None
        rows.append({"sample": sample, "getrm_smn1": t["smn1"], "getrm_smn2": t["smn2"], "getrm_marker": t["marker"],
                     **({"call": call, "score": score_one(t, call)} if call else {"score": {"outcome": "not_run"}})})
    return {"rows": rows, "smn1_match": sum(1 for r in rows if r["score"].get("smn1_match")),
            "smn2_match": sum(1 for r in rows if r["score"].get("smn2_match")),
            "carrier_match": sum(1 for r in rows if r["score"].get("carrier_match")), "n": len(rows)}


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--ref")
    ap.add_argument("--cram-urls", type=Path)
    ap.add_argument("--cache", type=Path, required=True)
    ap.add_argument("--score", action="store_true")
    ap.add_argument("--workers", type=int, default=8)
    args = ap.parse_args(argv)
    if args.score:
        print(json.dumps(score(args.cache), indent=1))
        return 0
    from core.smn_calls import call_smn
    urls = json.loads(args.cram_urls.read_text())
    out = args.cache / "smn"
    out.mkdir(parents=True, exist_ok=True)
    for sample in sorted(load_truth()):
        done = out / f"{sample}.json"
        if done.exists():
            continue
        scan = call_smn(urls[sample], args.cache / "smn-work" / sample, reference=args.ref, slice_workers=args.workers)
        c = scan.call
        done.write_text(json.dumps({"sample": sample, "source": urls[sample], "status": scan.status, "reason": scan.reason,
                                    "smn1": None if c is None else c.smn1_cn, "smn2": None if c is None else c.smn2_cn,
                                    "delta78": None if c is None else c.smn2_delta78_cn, "is_carrier": None if c is None else c.is_carrier,
                                    "qc": scan.qc}, indent=1, default=str))
        print(sample, scan.status, None if c is None else (c.smn1_cn, c.smn2_cn, c.smn2_delta78_cn), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
