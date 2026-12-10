"""Writes synthetic_chr22.g.vcf.gz: a SYNTHETIC GRCh38 chr22 gVCF, no person's data (RC7 G2, 2026-12-02).

At every chr22 marker of data/roh_backbone a genotype is drawn from the marker's allele frequency (Hardy-Weinberg, seeded), except
inside the planted run 20,000,001-30,000,000, where it is homozygous (reference or alternate, by frequency). Heterozygous and
homozygous-alternate markers are explicit PASS records; everything else is reference blocks at MIN_DP 30, except 40,000,001-41,000,000,
a block at MIN_DP 3 (thin: no block reader may type it). Run from the repository root:  python3 tests/fixtures/gvcf_blocks/make_fixture.py
"""
import os
import random
import sys

sys.path.insert(0, ".")
import pysam

from risk.roh_hmm import load_backbone

HERE = os.path.dirname(os.path.abspath(__file__))
START, END, RUN, THIN = 10_500_001, 50_800_000, (20_000_001, 30_000_000), (40_000_001, 41_000_000)
rng = random.Random(20261202)
recs = {}
for m in load_backbone("22"):
    p, af = int(m["pos"]), float(m["af"])
    if not (START <= p <= END) or (THIN[0] <= p <= THIN[1]):
        continue
    if RUN[0] <= p <= RUN[1]:
        g = (1, 1) if rng.random() < af else (0, 0)
    else:
        g = tuple(sorted(int(rng.random() < af) for _ in range(2)))
    if g != (0, 0):
        recs[p] = (m["ref"], m["alt"], g)
lines = ["##fileformat=VCFv4.2", "##source=GenomeLens synthetic fixture (tests/fixtures/gvcf_blocks/make_fixture.py)",
         "##contig=<ID=chr22,length=50818468>", '##INFO=<ID=END,Number=1,Type=Integer,Description="End">',
         '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">', '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',
         '##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description="Minimum depth">',
         "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSYNTHETIC"]


def block(a, b):
    if a > b:
        return
    if a <= THIN[0] - 1 < b:          # split around the thin stretch
        block(a, THIN[0] - 1)
        block(THIN[0], b)
        return
    if a <= THIN[1] < b:
        block(a, THIN[1])
        block(THIN[1] + 1, b)
        return
    dp = 3 if THIN[0] <= a <= THIN[1] else 30
    lines.append(f"chr22\t{a}\t.\tN\t<NON_REF>\t.\tPASS\tEND={b}\tGT:MIN_DP\t0/0:{dp}")


prev = START
for p in sorted(recs):
    ref, alt, g = recs[p]
    block(prev, p - 1)
    lines.append(f"chr22\t{p}\t.\t{ref}\t{alt},<NON_REF>\t50\tPASS\t.\tGT:DP\t{g[0]}/{g[1]}:30")
    prev = p + 1
block(prev, END)
plain = os.path.join(HERE, "synthetic_chr22.g.vcf")
with open(plain, "w") as f:
    f.write("\n".join(lines) + "\n")
pysam.tabix_compress(plain, plain + ".gz", force=True)
os.remove(plain)
print(len(lines), "lines")
