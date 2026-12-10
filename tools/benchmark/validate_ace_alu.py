# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Validate the ACE I/D breakpoint caller (`core.ace_alu`) on PUBLIC 1000 Genomes NYGC 30x genomes (2026-12-03, the project's request). PUBLIC DATA ONLY.

    python3 -m tools.benchmark.validate_ace_alu --ref GRCh38...fa --out DIR [--per-pop 12] [--seed 11]

For each sampled genome the CRAM is read remotely at the site and at 40 control windows (the depth), the caller runs, and its genotype is compared with:
  1. the 1000 Genomes phase 3 mobile-element-insertion genotype of this Alu (ALU_umary_ALU_11398, `<INS:ME:ALU>`, chr17:61,565,904 on GRCh37; phase 3 integrated SV map): the coordinator's named truth. That map was made from LOW-coverage (about 7x)
     data and calls this Alu 0/0 for 1,302, 0/1 for 1,181 and 1/1 for only 21 of 2,504 people, against about one in five expected homozygous insertion genotypes, so it cannot be treated as exact for I/I;
  2. rs4343 (GRCh38 chr17:63,488,670), a SNP 140 bases away that tags the polymorphism, from the high-coverage phased genotypes (3,202 people): an independent, high-quality, read-free check by linkage;
  3. the population allele frequencies and Hardy-Weinberg proportions of the called genotypes.
"""
from __future__ import annotations

import argparse
import collections
import json
import random
from pathlib import Path

import pysam

from core.ace_alu import estimate
from core.read_slices import extract_slice
from core.reads import ReadSource

S3 = "https://1000genomes.s3.amazonaws.com"
SV_VCF = f"{S3}/phase3/integrated_sv_map/ALL.wgs.integrated_sv_map_v2.20130502.svs.genotypes.vcf.gz"
#: the S3 mirror holds this object as an empty placeholder; the EBI mirror serves it (one record needs the 3,202-sample header and one range read, about 30 seconds)
PHASED = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20201028_3202_phased/CCDG_14151_B01_GRM_WGS_2020-08-05_chr17.filtered.shapeit2-duohmm-phased.vcf.gz"
P = 63_488_530


def _regions() -> list[tuple[str, int, int]]:
    out = [("chr17", P - 3000, P + 3000)]
    for i in range(20):
        for sign in (-1, 1):
            lo = P + sign * (20_000 + i * 9_000)
            out.append(("chr17", lo, lo + 4_000))
    return out


def mei_truth() -> dict[str, int]:
    vf = pysam.VariantFile(SV_VCF)
    r = next(vf.fetch("17", 61_565_900, 61_565_910))
    return {s: sum(g) for s, rec in r.samples.items() for g in [rec["GT"]] if None not in g}


def hgsvc2_truth(path: str) -> dict[str, int]:
    """The long-read (HGSVC2 freeze 4, GRCh38) genotype of the ACE Alu, INS of 289 bases at chr17:63,488,529: insertion copies per person (0, 1, 2)."""
    vf = pysam.VariantFile(path)
    for r in vf:
        if r.chrom == "chr17" and 63_488_000 <= r.pos <= 63_489_100 and (dict(r.info).get("SVLEN") or (0,))[0] > 200:
            return {s: sum(1 for x in rec["GT"] if x == 1) for s, rec in r.samples.items() if None not in rec["GT"]}
        if r.chrom == "chr18":
            break
    return {}


def snp_truth() -> dict[str, int]:
    """rs4343 alt (A) allele count per sample, from the high-coverage phased genotypes."""
    vf = pysam.VariantFile(PHASED)
    for r in vf.fetch("chr17", 63_488_669, 63_488_671):
        if r.pos == 63_488_670:
            return {s: sum(1 for a in rec["GT"] if a not in (None, 0)) for s, rec in r.samples.items() if None not in rec["GT"]}
    return {}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--per-pop", type=int, default=12)
    ap.add_argument("--seed", type=int, default=11)
    ap.add_argument("--hgsvc2", default="", help="the HGSVC2 freeze-4 SV VCF (variants_freeze4_sv_insdel_alt.vcf.gz): long-read genotypes of this Alu for 35 people; when given, exactly those people are run")
    ap.add_argument("--exclude", default="", help="a features.json whose samples are the training set")
    ap.add_argument("--urls", default=str(Path(__import__("os").environ.get("GENOMELENS_PUBLIC_DATA", "~/genomelens-public-data")).expanduser() / "validation-public/cram_urls.json"))
    ap.add_argument("--ped", default=str(Path(__import__("os").environ.get("GENOMELENS_PUBLIC_DATA", "~/genomelens-public-data")).expanduser() / "validation-public/g1k_3202_ped.txt"))
    a = ap.parse_args(argv)
    urls = json.loads(Path(a.urls).read_text())
    ped = {ln.split()[1]: ln.split()[6] for ln in Path(a.ped).read_text().splitlines()[1:] if len(ln.split()) > 6}
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    mei, snp = mei_truth(), snp_truth()
    lr = hgsvc2_truth(a.hgsvc2) if a.hgsvc2 else {}
    excl = set(json.loads(Path(a.exclude).read_text())) if a.exclude else set()
    rng = random.Random(a.seed)
    picks = []
    for pop in ("EUR", "AFR", "EAS", "SAS", "AMR"):
        pool = sorted(s for s in mei if ped.get(s) == pop and s in urls and s in snp and s not in excl)
        rng.shuffle(pool)
        picks += pool[: a.per_pop]
    if lr:
        picks = sorted(s for s in lr if s in urls and s in mei and s in snp)
    res_path = out / "result.json"
    res = json.loads(res_path.read_text()) if res_path.exists() else {}
    for s in picks:
        if s in res:
            continue
        bam = out / f"{s}.bam"
        if not bam.exists():
            extract_slice(urls[s], _regions(), bam, naming="ucsc", reference=a.ref, workers=1, with_read_group=False, dedupe=True)
        with ReadSource(str(bam), a.ref) as src:
            e = estimate(src)
        res[s] = {"pop": ped.get(s), "mei": mei[s], "rs4343_alt": snp[s], "long_read": lr.get(s), "state": e["state"], "call": e.get("most_likely"), "p": round(max((e.get("posterior") or {0: 0}).values()), 3),
                  "span": e.get("spanning_reads"), "clips": (e.get("left_junction_clips") or 0) + (e.get("right_junction_clips") or 0), "coverage": e.get("coverage"), "reason": e.get("reason")}
        res_path.write_text(json.dumps(res, indent=1))
        print(s, res[s]["pop"], "mei", mei[s], "rs4343", snp[s], res[s]["call"], res[s]["p"], res[s]["span"], res[s]["clips"], flush=True)
    return 0




def summarize(res: dict) -> dict:
    """Concordance tables of the caller against the phase-3 MEI genotype and against rs4343, with the population I-allele frequencies and Hardy-Weinberg counts of the calls."""
    called = {s: r for s, r in res.items() if r["state"] == "estimated"}
    idx = {"D/D": 0, "I/D": 1, "I/I": 2}
    mei = collections.Counter((r["mei"], idx[r["call"]]) for r in called.values())
    snp = collections.Counter((r["rs4343_alt"], idx[r["call"]]) for r in called.values())
    def acc(table, flip=False):
        n = sum(table.values())
        return sum(v for (t, c), v in table.items() if (c == t if not flip else c == 2 - t)) / n if n else None
    lrt = collections.Counter((r["long_read"], idx[r["call"]]) for r in called.values() if r.get("long_read") is not None)
    pop = {}
    for p in sorted({r["pop"] for r in called.values()}):
        c = [idx[r["call"]] for r in called.values() if r["pop"] == p]
        pop[p] = {"n": len(c), "DD": c.count(0), "ID": c.count(1), "II": c.count(2), "I_allele_frequency": round(sum(c) / (2 * len(c)), 3) if c else None}
    return {"n_genomes": len(res), "n_called": len(called), "n_not_assessable": len(res) - len(called), "mei_table": {f"mei{t}_call{c}": v for (t, c), v in sorted(mei.items())},
            "rs4343_table": {f"alt{t}_call{c}": v for (t, c), v in sorted(snp.items())}, "long_read_table": {f"long{t}_call{c}": v for (t, c), v in sorted(lrt.items())}, "concordance_with_long_reads": acc(lrt), "concordance_with_mei": acc(mei), "concordance_with_rs4343_direct": acc(snp), "concordance_with_rs4343_reversed": acc(snp, True),
            "populations": pop, "min_posterior": min((r["p"] for r in called.values()), default=None)}


if __name__ == "__main__":
    raise SystemExit(main())
