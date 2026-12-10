#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Build the GRCh37 ROH marker backbone, `data/roh_backbone_grch37/` (RC9, 2026-12-05, ledger E-796).

    python3 -m tools.builders.build_roh_backbone_grch37 --sites SITES.vcf.gz --fasta37 hs37d5.fa [--thin 15000] [--chrom N]

BUILD TIME ONLY. The GRCh38 backbone (`build_roh_backbone.py`) is the 1000 Genomes biallelic SNVs at 0.1 < AF < 0.9, thinned to at least 15 kb apart. This is the same recipe on the same project's GRCh37 release: the 1000 Genomes phase 3 sites file
(hs37d5, `ALL.wgs.phase3_shapeit2_mvncall_integrated_v5b.20130502.sites.vcf.gz`, AF from its INFO), the same filter, the same 15 kb thinning (physical distance only), and every REF checked against hs37d5 (a mismatch is dropped, never written). The markers are the
release's own GRCh37 sites, not a lift of the GRCh38 ones, so no marker rests on an assembly mapping. Shards are atomic (`.partial` renamed), a chromosome with no marker is refused.
"""
from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SHARD_DIR = ROOT / "data" / "roh_backbone_grch37"
AF_MIN, AF_MAX = 0.10, 0.90
CHROMS = [str(i) for i in range(1, 23)] + ["X"]


def build_shard(chrom: str, sites: str, fasta37: str, thin_bp: int) -> Path:
    import pysam
    SHARD_DIR.mkdir(parents=True, exist_ok=True)
    final = SHARD_DIR / f"chr{chrom}.tsv"
    if final.exists():
        print(f"chr{chrom}: shard already present, skipping")
        return final
    partial = final.with_suffix(".partial")
    ref = pysam.FastaFile(fasta37)
    cmd = ["bcftools", "query", "-r", chrom, "-i", f'TYPE="snp" && N_ALT=1 && AF>{AF_MIN} && AF<{AF_MAX}', "-f", "%CHROM\\t%POS\\t%REF\\t%ALT\\t%INFO/AF\\n", sites]
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    kept = seen = dropped = last = 0
    with open(partial, "w") as fh:
        fh.write(f"# ROH marker backbone, GRCh37, chromosome {chrom}\n# source: 1000 Genomes phase 3 sites (hs37d5), {Path(sites).name}\n# filter: biallelic SNV, {AF_MIN} < AF < {AF_MAX}\n"
                 f"# thinning: >= {thin_bp} bp apart, physical distance only (no LD pruning against sample genotypes; residual LD biases ROH calls UP)\n# ref_verified_against_assembly: True\n#chrom\tpos\tref\talt\taf\n")
        for line in proc.stdout:
            parts = line.rstrip("\n").split("\t")
            if len(parts) != 5:
                continue
            c, pos_s, r, alt, af = parts
            seen += 1
            pos = int(pos_s)
            if last and pos - last < thin_bp:
                continue
            if ref.fetch(c, pos - 1, pos).upper() != r.upper():
                dropped += 1
                continue
            fh.write(f"{c}\t{pos}\t{r}\t{alt}\t{af}\n")
            last, kept = pos, kept + 1
    if proc.wait() != 0 or kept == 0:
        err = (proc.stderr.read() or "").strip()[:300]
        partial.unlink(missing_ok=True)
        raise RuntimeError(f"chr{chrom}: extraction failed or empty (kept {kept} of {seen}): {err}")
    partial.rename(final)
    print(f"chr{chrom}: {kept} markers from {seen} candidates ({dropped} dropped on REF mismatch)")
    return final


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--sites", required=True)
    ap.add_argument("--fasta37", required=True)
    ap.add_argument("--thin", type=int, default=15_000)
    ap.add_argument("--chrom", choices=CHROMS)
    a = ap.parse_args(argv)
    for c in ([a.chrom] if a.chrom else CHROMS):
        build_shard(c, a.sites, a.fasta37, a.thin)
    return 0


if __name__ == "__main__":
    sys.exit(main())
