# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The builder of the ancestry reference panel (`tools/builders/build_kgp_pca_panel.py`, X1): the chain lift, the selection rules and, where plink2 is installed, one whole build on a tiny SYNTHETIC reference.

No real person is here. The synthetic reference has two populations, a few hundred SNPs and every kind of record the rules must turn away: a SNP that is A/T, a position two records share, an indel, a rare SNP, a poorly
called SNP, a SNP the chain cannot place, one whose alleles differ in the older callset, and one inside a long-range linkage disequilibrium region.
"""
from __future__ import annotations

import gzip
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest

from ancestry import pc_panel
from tools.builders import build_kgp_pca_panel as B


class _Blk:
    def __init__(self, t_start, t_end, q_start, strand="+"):
        self.t_start, self.t_end, self.q_start, self.q_end, self.q_strand = t_start, t_end, q_start, q_start + (t_end - t_start), strand
        self.score, self.chain_id, self.q_name, self.t_name = 1, "1", "chr1", "chr1"


def test_a_position_is_moved_by_its_block_and_a_gap_or_a_reversed_chain_maps_nowhere():
    t = B.LiftTable([_Blk(1000, 2000, 500), _Blk(3000, 4000, 2500), _Blk(5000, 6000, 100, strand="-")])
    got = t.lift(np.array([1001, 2000, 2001, 3500, 5500, 999]))
    assert list(got) == [501, 1500, 0, 3000, 0, 0], "1-based in, 1-based out; the end of a block is its last base; a gap and a reversed block are unmapped"


def test_blocks_that_overlap_are_not_used_at_all():
    t = B.LiftTable([_Blk(1000, 3000, 0), _Blk(2500, 3500, 9000), _Blk(10_000, 11_000, 0)])
    assert list(t.lift(np.array([1500, 2700, 3200, 10_500]))) == [0, 0, 0, 500], "an ambiguous stretch maps nowhere; a clean block still does"


def test_a_long_block_that_covers_several_short_ones_makes_all_of_them_ambiguous():
    t = B.LiftTable([_Blk(0, 10_000, 0), _Blk(100, 200, 5000), _Blk(300, 400, 6000), _Blk(9000, 9500, 7000)])
    assert not t.lift(np.array([150, 350, 9100, 5000])).any()


def test_the_high_ld_regions_are_excluded_by_grch37_position():
    chrom = np.array([1, 1, 6, 6, 17, 3])
    pos = np.array([50_000_000, 40_000_000, 30_000_000, 36_000_000, 42_000_000, 40_000_000])
    assert list(B.in_high_ld(chrom, pos)) == [True, False, True, False, True, False]


def test_the_keys_distinguish_chromosome_position_and_the_two_alleles_in_order():
    a = B.encode([1, 1, 2], [100, 100, 100], ["A", "A", "A"], ["G", "C", "G"])
    b = B.encode([1], [100], ["G"], ["A"])
    assert len(set(a)) == 3 and b[0] not in set(a), "a swapped pair of alleles is another key"


def test_the_draw_of_snps_is_seeded_sorted_and_the_whole_table_when_it_is_small():
    import pandas as pd
    df = pd.DataFrame({"chrom": [2, 1, 1, 3, 1], "pos37": range(5), "pos38": [50, 90, 10, 5, 70], "ref": list("AAAAA"), "alt": list("CCCCC"), "id": list("abcde")})
    assert list(B.select(df, 10, 1)["id"]) == ["c", "e", "b", "a", "d"]
    one, two = B.select(df, 3, 7), B.select(df, 3, 7)
    assert list(one["id"]) == list(two["id"]) and len(one) == 3 and list(one["pos38"]) == sorted(one["pos38"][one["chrom"] == 1]) + list(one["pos38"][one["chrom"] != 1])


# ── one whole build on a tiny synthetic reference ───────────────────────────────────────────────────────────────

pytestmark_plink = pytest.mark.skipif(shutil.which("plink2") is None and not Path("/opt/homebrew/bin/plink2").exists(), reason="plink2 is not installed")


def _write_reference(d: Path):
    rng = np.random.default_rng(5)
    n = 60
    iids = [f"S{i:03d}" for i in range(n)]
    pops = ["EUR"] * 30 + ["AFR"] * 30
    rows = []                                                             # (chrom, pos38, ref, alt, kind, freq_eur, freq_afr)
    pos = 1_000_000
    for i in range(240):
        pos += 4000
        fe = rng.uniform(0.1, 0.9)
        fa = float(np.clip(fe + rng.normal(0, 0.25), 0.06, 0.94))
        ref, alt = ("A", "G") if i % 2 == 0 else ("C", "T")
        rows.append((1 if i < 120 else 2, pos if i < 120 else pos - 480_000, ref, alt, "ok", fe, fa))
    extra = [(1, 3_000_001, "A", "T", "palindromic", 0.4, 0.5), (1, 3_000_101, "C", "T", "shared_a", 0.4, 0.5), (1, 3_000_101, "C", "A", "shared_b", 0.4, 0.5),
             (1, 3_000_201, "C", "CA", "indel", 0.4, 0.5), (1, 3_000_301, "A", "G", "rare", 0.01, 0.02), (1, 3_000_401, "A", "G", "no_chain", 0.4, 0.6),
             (1, 3_000_501, "A", "G", "swapped_in_37", 0.4, 0.6), (1, 3_000_601, "A", "G", "poorly_called", 0.4, 0.6), (1, 50_000_100, "A", "G", "high_ld", 0.4, 0.6)]
    rows += extra
    rows.sort(key=lambda r: (r[0], r[1]))                                   # plink2 wants one run of records per chromosome, in order
    lines = ["##fileformat=VCFv4.2", "##contig=<ID=1>", "##contig=<ID=2>", '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
             "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(iids)]
    for chrom, p, ref, alt, kind, fe, fa in rows:
        f = np.array([fe] * 30 + [fa] * 30)
        a1, a2 = rng.random(n) < f, rng.random(n) < f
        gts = [f"{int(x)}/{int(y)}" for x, y in zip(a1, a2, strict=True)]
        if kind == "rare":
            gts = ["0/0"] * (n - 1) + ["0/1"]
        if kind == "poorly_called":
            gts = ["./."] * (n // 2) + gts[n // 2:]
        lines.append(f"{chrom}\t{p}\t{chrom}:{p}:{ref}:{alt}\t{ref}\t{alt}\t.\t.\t.\tGT\t" + "\t".join(gts))
    vcf = d / "ref38.vcf"
    vcf.write_text("\n".join(lines) + "\n")
    (d / "GRCh38_1000G.king.cutoff.out.id").write_text("#IID\nS058\nS059\n")
    (d / "GRCh37_1000G.king.cutoff.out.id").write_text("#IID\n")
    (d / "GRCh38_1000G_ALL.psam").write_text("#IID\tPAT\tMAT\tSEX\tSuperPop\tPopulation\n" + "".join(f"{i}\t0\t0\t1\t{p}\t{'GBR' if p == 'EUR' else 'YRI'}\n" for i, p in zip(iids, pops, strict=True)))
    # the older callset: positions are the newer ones minus 10,000 (the chain), with the same alleles but for the swapped one, and without the unplaceable one
    p37 = ["#CHROM\tPOS\tID\tREF\tALT"]
    for chrom, p, ref, alt, kind, _fe, _fa in rows:
        if kind in ("no_chain", "indel", "shared_b"):
            continue
        a, b = (alt, ref) if kind == "swapped_in_37" else (ref, alt)
        p37.append(f"{chrom}\t{p - 10_000}\t{chrom}:{p - 10_000}:{a}:{b}\t{a}\t{b}")
    (d / "GRCh37_1000G_ALL.pvar").write_text("##contig=<ID=1>\n" + "\n".join(p37) + "\n")
    (d / "GRCh37_1000G_ALL.psam").write_text("#IID\n")
    chain = d / "chain.gz"
    with gzip.open(chain, "wt") as fh:                                    # the newer build's position minus 10,000, except that a gap [3,000,350, 3,000,450) maps nowhere
        fh.write("chain 1000 chr1 248956422 + 10000 3000350 chr1 249250621 + 0 2990350 1\n2990350\n\n")
        fh.write("chain 1000 chr1 248956422 + 3000450 200000000 chr1 249250621 + 2990450 199990000 3\n196999550\n\n")
        fh.write("chain 900 chr2 242193529 + 10000 200000000 chr2 243199373 + 0 199990000 2\n199990000\n\n")
    return vcf, chain


@pytestmark_plink
def test_a_whole_build_on_a_tiny_reference_keeps_what_the_rules_keep_and_nothing_else(tmp_path):
    ref = tmp_path / "ref"
    ref.mkdir()
    vcf, chain = _write_reference(ref)
    done = subprocess.run([B.PLINK, "--vcf", str(vcf), "--make-pgen", "--out", str(ref / "GRCh38_1000G_ALL")], capture_output=True, text=True)
    assert done.returncode == 0, done.stdout[-500:]
    # the psam written by plink2 carries no population columns: use ours
    (ref / "GRCh38_1000G_ALL.psam").write_text("#IID\tPAT\tMAT\tSEX\tSuperPop\tPopulation\n" + "".join(
        f"S{i:03d}\t0\t0\t1\t{'EUR' if i < 30 else 'AFR'}\t{'GBR' if i < 30 else 'YRI'}\n" for i in range(60)))
    out = tmp_path / "panel.npz"
    rc = B.main(["--extracted", str(ref), "--chain", str(chain), "--workdir", str(tmp_path / "work"), "--out", str(out), "--n-snps", "1000", "--threads", "1", "--memory", "1000",
                 "--archive-sha256", "synthetic"])
    assert rc == 0 and out.exists()
    p = pc_panel.load(out)
    assert p is not None and p.n_samples == 58, "the two related samples the king list names are not in the panel"
    counts = p.meta["counts"]
    assert counts["candidates"]["palindromic"] >= 1 and counts["candidates"]["shared_position"] >= 2
    assert counts["lift"]["in_high_ld_regions"] == 1
    kept = set(zip(p.chrom.tolist(), p.pos38.tolist(), strict=True))
    for gone in ((1, 3_000_001), (1, 3_000_101), (1, 3_000_201), (1, 3_000_301), (1, 3_000_401), (1, 3_000_501), (1, 3_000_601), (1, 50_000_100)):
        assert gone not in kept, gone
    assert 60 <= len(kept) <= 240, "the ordinary SNPs survive pruning in part (58 people of two populations leave many pairs correlated)"
    assert (p.pos37[p.pos37 > 0] == p.pos38[p.pos37 > 0] - 10_000).all(), "the GRCh37 position is the chain's"
    assert set(np.unique(p.genotypes)) <= {-1, 0, 1, 2} and np.all((p.alt_freq > 0) & (p.alt_freq < 1))
    assert set(p.superpop) == {"EUR", "AFR"} and set(p.ref) <= set("AC") and set(p.alt) <= set("GT")
    # the first ordinary SNP's counts really are of its ALT allele: frequency in the generating population is within sampling error
    assert abs(float(p.alt_freq[0]) - p.genotypes[:, 0].mean() / 2.0) < 1e-6
    assert p.meta["source"]["sha256"] == "synthetic" and p.meta["chain"]["sha256"] and "plink v2" in p.meta["plink2"].lower()
