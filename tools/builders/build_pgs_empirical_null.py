#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Build the empirical null of each genome-wide PGS Catalog score from the 503 European genomes of 1000 Genomes phase 3 (RC7, 2026-12-02).

WHY. A score of millions of variants has its expected variance summed as if the variants were independent; most are in linkage
disequilibrium, so the true spread is far wider. On the public NA12878 genome the five genome-wide scores, every one centered (dose
ratio 0.99-1.04), gave z -2.0 to -10.6. The spread of the score across real genomes is the calibration: this scores each of the 503
EUR genomes and records the mean and standard deviation, which `risk.pgs_catalog` then uses in place of the independence variance.

INPUT. `validation-public/kg-phase3-geno/chr<N>.eur.bcf`: the phase 3 genotype VCFs (GRCh37), kept to these scores' positions and the
503 EUR samples (`fetch_extract.sh` there, with each source file's size and SHA-256 in `manifest.tsv`). A score variant is matched on
GRCh37 position and alleles: effect allele = ALT counts ALT copies, = REF counts REF copies; anything else is left out, and so is the
variant in the person's score (`risk.pgs_catalog` imputes a missing variant at its expected dose, as the null does not have it).

OUTPUT. `data/provenance/pgs_empirical_null_1kg_eur.json`: per score, mean, SD, the number of genomes and of variants matched.

    python3 -m tools.builders.build_pgs_empirical_null --geno DIR [--only PGS000014 ...]
"""
from __future__ import annotations

import argparse
import contextlib
import datetime as _dt
import io
import json
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "data" / "provenance" / "pgs_empirical_null_1kg_eur.json"
SCORES = ("PGS000014", "PGS000016", "PGS000018", "PGS000027", "PGS000039")       # the five of 100,000+ variants


def _variants(pid: str) -> dict:
    with contextlib.redirect_stdout(io.StringIO()):
        from risk import pgs_catalog as P
        vs = P.parse_pgs_scoring_file(P.PGS_DIR / f"{pid}_hmPOS_GRCh37.txt.gz")
    by: dict[tuple[str, int], list] = {}
    for v in vs:
        if v.get("pos"):
            by.setdefault((str(v["chrom"]).replace("chr", ""), int(v["pos"])), []).append((v["effect_allele"], v.get("other_allele") or "",
                                                                                         float(v["weight"])))
    return by


def build(geno: Path, only: list[str] | None = None, log=print, per_sample: dict | None = None) -> dict:
    ids = list(only) if only else list(SCORES)            # any scores named; the five genome-wide ones by default (RC8 adds its own)
    want = {pid: _variants(pid) for pid in ids}
    n_samples = None
    acc: dict[str, np.ndarray] = {}
    matched = {pid: 0 for pid in ids}
    t = time.time()
    for c in [str(i) for i in range(1, 23)]:
        bcf = geno / f"chr{c}.eur.bcf"
        if not bcf.exists():
            raise SystemExit(f"{bcf} is missing; run fetch_extract.sh first")
        if n_samples is None:
            n_samples = len(subprocess.run(["bcftools", "query", "-l", str(bcf)], capture_output=True, text=True, check=True).stdout.split())
            acc = {pid: np.zeros(n_samples) for pid in ids}
        p = subprocess.Popen(["bcftools", "query", "-f", "%POS\t%REF\t%ALT\t[%GT]\n", str(bcf)], stdout=subprocess.PIPE, text=True)
        assert p.stdout is not None
        for line in p.stdout:
            pos_s, ref, alt, gts = line.rstrip("\n").split("\t")
            key = (c, int(pos_s))
            hits = [(pid, rows) for pid, by in want.items() if (rows := by.get(key))]
            if not hits:
                continue
            alts = alt.split(",")
            if len(gts) != 3 * n_samples or len(alts) != 1:       # a multi-allelic or unphased record: not vectorized, left out
                continue
            g = np.frombuffer(gts.encode(), dtype=np.uint8).reshape(n_samples, 3)
            alt_copies = (g[:, 0] == ord("1")).astype(np.int8) + (g[:, 2] == ord("1")).astype(np.int8)
            for pid, rows in hits:
                for ea, oa, w in rows:
                    if ea == alts[0] and (not oa or oa == ref):
                        acc[pid] += w * alt_copies
                    elif ea == ref and (not oa or oa == alts[0]):
                        acc[pid] += w * (2 - alt_copies)
                    else:
                        continue
                    matched[pid] += 1
        p.wait()
        log(f"chr{c} done ({time.time() - t:.0f}s)")
    out = {}
    for pid in ids:
        a = acc[pid]
        out[pid] = {"mean": float(a.mean()), "sd": float(a.std(ddof=1)), "n_genomes": int(n_samples or 0), "variants_matched": matched[pid],
                    "variants_in_score": sum(len(r) for r in want[pid].values())}
        log(f"{pid}: mean {a.mean():.5g}, sd {a.std(ddof=1):.5g} over {n_samples} genomes, {matched[pid]:,} variants matched")
    if per_sample is not None:
        names = subprocess.run(["bcftools", "query", "-l", str(geno / "chr1.eur.bcf")], capture_output=True, text=True, check=True).stdout.split()
        per_sample.update({pid: dict(zip(names, (float(x) for x in acc[pid]), strict=True)) for pid in ids})
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--geno", type=Path, required=True)
    ap.add_argument("--only", nargs="*", help="score IDs (any; default: the five genome-wide scores)")
    ap.add_argument("--out", type=Path, default=OUT)
    ap.add_argument("--per-sample", type=Path, help="also write each genome's score here (a check file, not committed)")
    a = ap.parse_args(argv)
    each: dict = {}
    scores = build(a.geno, a.only, per_sample=each if a.per_sample else None)
    if a.per_sample:
        a.per_sample.write_text(json.dumps(each, sort_keys=True) + "\n")
    n = max((s["n_genomes"] for s in scores.values()), default=0)
    manifest = (a.geno / "manifest.tsv").read_text() if (a.geno / "manifest.tsv").exists() else ""
    doc = {"source": "1000 Genomes phase 3 (20130502, v5a genotypes, GRCh37), the 503 EUR samples (integrated_call_samples_v3 panel)",
           "label": f"Calculated from published data (1000G EUR empirical distribution, n={n})",
           "ancestry_scope": "European (1000 Genomes EUR: CEU, FIN, GBR, IBS, TSI); a genome of another ancestry is compared with Europeans",
           "built": _dt.date.today().isoformat(), "source_files": [ln.split("\t")[:3] for ln in manifest.splitlines() if ln.strip()],
           "scores": scores}
    a.out.write_text(json.dumps(doc, indent=1, sort_keys=True) + "\n")
    print(f"wrote {a.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
