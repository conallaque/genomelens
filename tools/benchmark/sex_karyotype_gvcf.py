# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Read the sex-chromosome copy number of a PUBLIC genome from its gVCF depth and record it (RC9, 2026-12-04). PUBLIC DATA ONLY.

    python3 -m tools.benchmark.sex_karyotype_gvcf SAMPLE PATH_TO_GVCF [...]      writes validation/sex_karyotype_public_<date>.json

The depth of each reference block or variant record (FORMAT DP) at evenly spaced positions of the autosomes, the non-PAR core of X and the Y gives the same ratios `core.reads` measures from an alignment (one copy of a chromosome is
0.5 of the autosomal median); `core.sex_karyotype.classify` turns them into a call. A Y with no record at any sampled position is a Y with no reads, said as such.
"""
from __future__ import annotations

import datetime as _dt
import json
import statistics
import sys
from pathlib import Path

from core.sex_karyotype import classify

ROOT = Path(__file__).resolve().parents[2]
AUTOSOMES = [f"chr{i}" for i in range(1, 23)]


def _depths(vf, chrom: str, n: int, lo: float, hi: float) -> list[int]:
    ln = next(c.length for c in vf.header.contigs.values() if c.name == chrom)
    out: list[int] = []
    for k in range(n):
        pos = int(ln * lo + ln * (hi - lo) * k / n)
        for r in vf.fetch(chrom, pos, pos + 1):
            dp = r.samples[0].get("DP")
            if dp is not None:
                out.append(int(dp))
            break
    return out


def measure(path: str) -> dict:
    import pysam
    vf = pysam.VariantFile(path)
    auto = [d for c in AUTOSOMES for d in _depths(vf, c, 12, 0.05, 0.95)]
    base = statistics.median(auto)
    x, y = _depths(vf, "chrX", 60, 0.30, 0.90), _depths(vf, "chrY", 60, 0.25, 0.65)
    xr = statistics.median(x) / base
    yr = statistics.median(y) / base if y else None
    call = classify(xr, yr, x_windows=len(x), y_windows=len(y), y_no_reads=not y)
    return {"autosomal_median_depth": base, "autosomal_positions": len(auto), "x_positions": len(x), "y_positions": len(y), "x_ratio": round(xr, 3), "y_ratio": None if yr is None else round(yr, 3),
            "call": {k: call.get(k) for k in ("karyotype", "sex", "x_copies", "y_copies", "confidence", "aneuploid", "mosaic_possible")}}


if __name__ == "__main__":
    pairs = list(zip(sys.argv[1::2], sys.argv[2::2], strict=True))
    doc = {"date": _dt.date.today().isoformat(), "source": "1000 Genomes DRAGEN 3.7.6 30x gVCF (public); depth at evenly spaced positions", "samples": {s: measure(p) for s, p in pairs}}
    dest = ROOT / "validation" / f"sex_karyotype_public_{doc['date']}.json"
    dest.write_text(json.dumps(doc, indent=1, sort_keys=True) + "\n")
    print("wrote", dest.name)
