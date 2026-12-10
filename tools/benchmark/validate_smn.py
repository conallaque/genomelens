# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Validate the SMN adapter (pinned SMNCopyNumberCaller v1.1.2) on PUBLIC 1000 Genomes genomes against MLPA. 2026-11-24 (lane B, B12).

    python3 -m tools.benchmark.validate_smn --ref GRCh38_full_analysis_set_plus_decoy_hla.fa --index 1000G_2504_high_coverage.sequence.index --out DIR

PUBLIC DATA ONLY. Each sample's NYGC 30x CRAM is read remotely, region by region, from the 1000 Genomes AWS mirror (core/read_slices.py, the same way
tools/benchmark/validate_hard_genes.py reads the CYP2D6 regions); only the tool's own regions are fetched (the SMN1 and SMN2 exons and about 3,000 depth-normalization
windows). No person's genome is read here.

TRUTH. MLPA with the MRC Holland SALSA P021 probemix on 1000 Genomes DNA (Coriell), Vijzelaar et al., PLoS One 2019 (PMID 31339938, CC BY), supplementary file
pone.0220211.s001.xlsx (SHA-256 d8bd4ed385adca5a52feb5204bf3a13379f14d085f861ef4725cb1d562fb0186, read 2026-11-24): for each sample the copy number of exons 1 to 6 (the TOTAL
SMN copy number, SMN1 + SMN2 + SMN2delta7-8) and of exons 7 and 8 (the INTACT copies, SMN1 + SMN2). The file gives no per-gene SMN1 copy number, so this validates what a
read-depth caller measures: the total, the intact count and so the number of delta7-8 copies. It does NOT validate the SMN1 call itself (the SMN1 versus SMN2 split from the
eight differentiating sites); the tool's authors do that against digital PCR and a newer MLPA (Chen 2020, PMID 32066871: 99.8% SMN1 agreement over 1,224 samples), and this
script reports what the adapter says for SMN1 beside the truth so the two can be read together. The twelve samples below are a stratified pick from the 1,255 in the file, chosen to span
total 2 to 6, no delta7-8 copy, one and two (the common European exon 7-8 deletion), and populations with very different SMN1 copy numbers.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

from core.smn_calls import call_smn

S3 = "https://1000genomes.s3.amazonaws.com/1000G_2504_high_coverage/data"

#: sample -> (population in the MLPA file, MLPA copy number exons 1-6, MLPA copy number exons 7-8). The values are the file's, to two decimals.
TRUTH: dict[str, tuple[str, float, float]] = {
    "HG00097": ("England", 3.94, 3.80),
    "NA19430": ("Kenya", 3.96, 3.92),
    "HG00096": ("England", 3.06, 3.16),
    "HG03258": ("Gambia", 3.14, 3.08),
    "HG00100": ("England", 2.08, 2.16),
    "HG00109": ("England", 4.90, 4.92),
    "NA19038": ("Kenya", 5.94, 6.00),
    "HG00257": ("England", 3.92, 3.00),
    "NA20519": ("Italy", 3.94, 3.04),
    "HG01613": ("Spain", 3.96, 3.12),
    "HG00177": ("Finland", 3.00, 2.12),
    "HG00125": ("England", 4.00, 2.08),
}


def expected(total: float, intact: float) -> dict:
    """The integer truth the three read-depth quantities round to."""
    t, f = round(total), round(intact)
    return {"total": t, "intact": f, "delta78": t - f}


def derived(call) -> dict | None:
    """The total, intact and delta7-8 copy numbers a call implies (None when the SMN1 copy number is a no-call)."""
    if call is None or call.smn1_cn is None or call.smn2_cn is None or call.smn2_delta78_cn is None:
        return None
    return {"total": call.smn1_cn + call.smn2_cn + call.smn2_delta78_cn, "intact": call.smn1_cn + call.smn2_cn, "delta78": call.smn2_delta78_cn}


def score(truth: tuple[str, float, float], scan) -> dict:
    exp = expected(truth[1], truth[2])
    if scan.status == "not_assessed":
        return {"outcome": "not_assessed"}
    d = derived(scan.call)
    raw_total, raw_full = scan.qc.get("total_cn_raw"), scan.qc.get("full_length_cn_raw")
    out = {"expected": exp, "raw_error_total": None if raw_total is None else round(raw_total - truth[1], 3),
           "raw_error_intact": None if raw_full is None else round(raw_full - truth[2], 3)}
    if scan.status == "no_call" or d is None:
        return {**out, "outcome": "no_call"}
    return {**out, "derived": d, "outcome": "match" if d == exp else "MISMATCH", "total_match": d["total"] == exp["total"],
            "intact_match": d["intact"] == exp["intact"], "delta78_match": d["delta78"] == exp["delta78"]}


def _bytes_received() -> int | None:
    try:
        import psutil
        return int(sum(c.bytes_recv for n, c in psutil.net_io_counters(pernic=True).items() if not n.startswith("lo")))
    except Exception:                                            # a measurement only; the validation does not depend on it
        return None


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--ref", required=True)
    ap.add_argument("--index", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--samples", default=",".join(TRUTH))
    ap.add_argument("--workers", type=int, default=8, help="parallel range-request workers per sample")
    ap.add_argument("--tools-root", default=None)
    a = ap.parse_args(argv)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    paths = {}
    for line in Path(a.index).read_text().splitlines():
        if not line.startswith("#"):
            u = line.split("\t")[0]
            paths[u.rsplit("/", 1)[-1].split(".")[0]] = "/".join(u.split("/")[-2:])
    report = []
    for s in a.samples.split(","):
        before = _bytes_received()
        scan = call_smn(f"{S3}/{paths[s]}", out / "work", reference=a.ref, slice_workers=a.workers, tools_root=Path(a.tools_root) if a.tools_root else None)
        after = _bytes_received()
        sc = score(TRUTH[s], scan)
        row = {"sample": s, "population": TRUTH[s][0], "mlpa_total": TRUTH[s][1], "mlpa_intact": TRUTH[s][2], "status": scan.status, "reason": scan.reason,
               "smn1": None if scan.call is None else scan.call.smn1_cn, "smn2": None if scan.call is None else scan.call.smn2_cn,
               "delta78": None if scan.call is None else scan.call.smn2_delta78_cn, "is_carrier": None if scan.call is None else scan.call.is_carrier,
               "qc": scan.qc, "score": sc, "megabytes_received": None if before is None or after is None else round((after - before) / 1e6)}
        report.append(row)
        with open(out / "smn_validation.jsonl", "a") as jl:           # each sample's full result as soon as it is done
            jl.write(json.dumps(row) + "\n")
        print(json.dumps({k: row[k] for k in ("sample", "status", "smn1", "smn2", "delta78", "megabytes_received")} | {"outcome": sc["outcome"]}), flush=True)
    (out / "smn_validation.json").write_text(json.dumps(report, indent=1))
    scored = [r for r in report if r["score"]["outcome"] in ("match", "MISMATCH", "no_call")]
    print(f"SMN: {sum(r['score']['outcome'] == 'match' for r in scored)}/{len(scored)} scored samples match MLPA on total, intact and delta7-8 copy number; "
          f"{sum(r['score']['outcome'] == 'no_call' for r in scored)} no-call; {sum(r['score']['outcome'] == 'not_assessed' for r in report)} not assessed")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
