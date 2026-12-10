#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Build each PGS Catalog score's effect-allele frequencies from 1000 Genomes phase 3, for scores whose files publish none (RC7 D-A-401).

WHY. A scoring file with no allele-frequency column gave every variant a frequency of 0.30, and the score's null (expected mean and
variance) was built on it: ten scores were withheld at carried-dose ratios of 1.5-2.7 and one passed with an impossible z. The frequency
of each effect allele in the population the score was developed in (European, for every score scored here) centers the score.

SOURCE. The 1000 Genomes phase 3 sites VCF (GRCh37; `ALL.wgs.phase3_shapeit2_mvncall_integrated_v5b.20130502.sites.vcf.gz`, public, from
the project's S3 mirror), its per-superpopulation frequencies (`EUR_AF`, ...). Each score variant is matched on its GRCh37 harmonized
position and alleles: the effect allele as ALT takes the ALT's frequency, as REF one minus the ALT frequencies; anything else (another
allele, a strand mismatch, no record) gets none, and the scorer leaves that variant out rather than guessing.

OUTPUT. `reference/pgs_af/<PGS id>_af_1kg_<POP>.tsv.gz`, one line per scoring-file row in the order `risk.pgs_catalog.
parse_pgs_scoring_file` returns them (the GRCh37 and GRCh38 harmonized files list the same rows in the same order), blank where none.
Kept beside the scoring files, never in git (the frequencies of millions of variants). `risk.pgs_catalog` reads it.

    python3 -m tools.builders.build_pgs_af_reference --sites PATH/sites.vcf.gz [--pop EUR] [--only PGS000018 ...]
"""
from __future__ import annotations

import argparse
import contextlib
import gzip
import io
import sys
import time
from pathlib import Path


def _rows(pgs_id: str):
    with contextlib.redirect_stdout(io.StringIO()):
        from risk import pgs_catalog as P
    f = P.PGS_DIR / f"{pgs_id}_hmPOS_GRCh37.txt.gz"
    return P.parse_pgs_scoring_file(f), P


def _needs(vs) -> bool:
    return sum(1 for v in vs if v.get("af") is not None) < 0.5 * max(1, len(vs))


def build(sites: Path, pop: str, only: list[str] | None = None, log=print) -> dict:
    import numpy as np
    with contextlib.redirect_stdout(io.StringIO()):
        from risk import pgs_catalog as P
    ids = sorted({c["pgs_id"] for c in P.CONDITIONS.values()})
    if only:
        ids = [i for i in ids if i in only]
    scores = {}                                   # pid -> (packed keys, effect alleles, other alleles), compact
    for pid in ids:
        vs, _ = _rows(pid)
        if not _needs(vs):
            log(f"{pid}: the file publishes frequencies; skipped")
            continue
        keys = np.array([P._pack(v["chrom"], v["pos"]) if v.get("pos") else -1 for v in vs], dtype=np.int64)
        scores[pid] = (keys, [v["effect_allele"] for v in vs], [v.get("other_allele") or "" for v in vs])
        del vs
    want = set()
    for keys, _e, _o in scores.values():
        want.update(int(k) for k in keys if k > 0)
    log(f"{len(scores)} scores, {len(want):,} positions to look up")
    tag = f"{pop}_AF="
    t = time.time()
    found = {}
    with gzip.open(sites, "rt") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            c, p, _id, ref, alt, _q, _f, info = line.split("\t", 8)[:8]
            k = P._pack(c, int(p))
            if k not in want:
                continue
            for kv in info.split(";"):
                if kv.startswith(tag):
                    with contextlib.suppress(ValueError):       # a malformed frequency is no frequency
                        found[k] = (ref.upper(), alt.upper().split(","), [float(x) for x in kv[len(tag):].split(",")])
                    break
    log(f"  {len(found):,} positions found in 1000 Genomes ({time.time() - t:.0f}s)")
    out = {}
    for pid, (keys, eff, oth) in scores.items():
        col, n = [], 0
        for k, ea, oa in zip(keys.tolist(), eff, oth, strict=True):
            r = found.get(k)
            a = None
            if r:
                ref, alts, afs = r
                if ea in alts and (not oa or oa == ref or oa in alts):
                    a = afs[alts.index(ea)]
                elif ea == ref and (not oa or oa in alts):
                    a = max(0.0, 1.0 - sum(afs))
            if a is not None and 0.0 < a < 1.0:
                n += 1
                col.append(f"{a:.6g}")
            else:
                col.append("")
        P.PGS_AF_REFERENCE_DIR.mkdir(parents=True, exist_ok=True)
        dest = P.PGS_AF_REFERENCE_DIR / f"{pid}_af_1kg_{pop}.tsv.gz"
        with gzip.open(dest, "wt") as w:
            w.write(f"# {pid} effect-allele frequency, 1000 Genomes phase 3 {pop} ({sites.name}), one line per scoring-file row\n")
            w.write("\n".join(col) + "\n")
        out[pid] = (n, len(keys))
        log(f"{pid}: {n:,} of {len(keys):,} variants have a {pop} frequency -> {dest.name}")
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--sites", type=Path, required=True)
    ap.add_argument("--pop", default="EUR", choices=("EUR", "AFR", "AMR", "EAS", "SAS"))
    ap.add_argument("--only", nargs="*")
    a = ap.parse_args(argv)
    build(a.sites, a.pop, a.only)
    return 0


if __name__ == "__main__":
    sys.exit(main())
