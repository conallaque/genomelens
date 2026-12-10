# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E-796: runs of homozygosity on a GRCh37 sequence callset, from the GRCh37 backbone (RC9, 2026-12-05).

`risk/roh_hmm.py` returned "not assessed" for every GRCh37 callset because its 168,832-marker backbone is GRCh38. `data/roh_backbone_grch37/` is the same recipe on the 1000 Genomes phase 3 GRCh37 release (biallelic SNVs, 0.1 < AF < 0.9, 15 kb apart, every REF
checked against hs37d5), built by `tools/builders/build_roh_backbone_grch37.py`. The synthetic callset below is built from that backbone: a planted homozygous stretch at 20 to 30 Mb of chr22, heterozygous everywhere else.
"""
from __future__ import annotations

import itertools

import pytest

pytest.importorskip("pysam")

from risk import roh_hmm


def _synthetic_grch37(tmp_path, run=(20_000_000, 30_000_000)):
    import pysam
    markers = roh_hmm.load_backbone("22", "grch37")
    lines = ["##fileformat=VCFv4.2", "##contig=<ID=22,length=51304566>", '##FORMAT=<ID=GT,Number=1,Type=String,Description="gt">',
             "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSYN"]
    for m in markers:
        gt = "1/1" if run[0] <= m["pos"] <= run[1] else "0/1"
        lines.append(f"22\t{m['pos']}\t.\t{m['ref']}\t{m['alt']}\t50\tPASS\t.\tGT\t{gt}")
    p = tmp_path / "syn37.vcf"
    p.write_text("\n".join(lines) + "\n")
    pysam.tabix_compress(str(p), str(p) + ".gz", force=True)
    pysam.tabix_index(str(p) + ".gz", preset="vcf", force=True)
    return str(p) + ".gz"


def test_the_grch37_backbone_is_the_same_recipe_at_about_the_same_size():
    n37 = sum(len(roh_hmm.load_backbone(str(c), "grch37")) for c in range(1, 23))
    n38 = sum(len(roh_hmm.load_backbone(str(c))) for c in range(1, 23))
    assert abs(n37 - n38) / n38 < 0.05, (n37, n38)
    for c in ("1", "22"):
        ms = roh_hmm.load_backbone(c, "grch37")
        assert all(0.1 < m["af"] < 0.9 for m in ms) and all(b["pos"] - a["pos"] >= 15_000 for a, b in itertools.pairwise(ms))


def test_every_backbone_ref_equals_the_grch37_assembly_where_the_fasta_is_present():
    import os
    fa = __import__("os").environ.get("GENOMELENS_PUBLIC_DATA", "/nonexistent-public-data") + "/validation-public/ref-hs37d5/hs37d5.fa"
    if not os.path.exists(fa):
        pytest.skip("hs37d5 is not on this machine")
    import pysam
    f = pysam.FastaFile(fa)
    for m in roh_hmm.load_backbone("22", "grch37"):
        assert f.fetch("22", m["pos"] - 1, m["pos"]).upper() == m["ref"]


def test_the_planted_run_is_found_on_grch37_and_is_not_annotated_with_grch38_gene_regions(tmp_path):
    from risk.roh import was_assessed
    r = roh_hmm.detect_roh_hmm(_synthetic_grch37(tmp_path), "grch37")
    assert was_assessed(r), r.get("parameters")
    long_runs = [x for x in r["runs"] if x["length_mb"] >= 8]
    assert len(long_runs) == 1 and abs(long_runs[0]["start_bp"] - 20_000_000) < 400_000 and abs(long_runs[0]["end_bp"] - 30_000_000) < 400_000
    assert all("disease_genes" not in x for x in r["runs"])
    assert "GRCh37" in r["parameters"]["backbone"] and "not annotated" in r["parameters"]["backbone"]


def test_the_grch38_backbone_path_is_unchanged():
    assert roh_hmm.load_backbone("22")[0]["pos"] == 10_571_787 and roh_hmm.BACKBONES["grch38"] == roh_hmm.BACKBONE_DIR
