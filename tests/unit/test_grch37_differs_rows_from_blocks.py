# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A GRCh37 gVCF with reference blocks over CYP3A5 rs776746 (*3), rs1135840 and rs505922 gives each a tier-1 row and the right allele count (RC9, 2026-12-05).

On GRCh37 the assembly itself carries the OTHER allele at these sites (hg19 has C at rs776746 where GRCh38 has T, so a hom-reference GRCh37 block is *3/*3: CYP3A5 Poor Metabolizer, and the tacrolimus line follows). The back-fill kept every GRCh37 curated row whose hg19 base differs from the
registry REF match-only, so a block over the site made no row. A site whose hg19 base is one of the registry's own alleles is now offered to the block reader, and `core.locus_resolution` (E-716) counts the effect allele against the hg19 base. A site in a strand-flipped segment (E-799) stays match-only.
"""
from __future__ import annotations

import os

import pandas as pd
import pysam
import pytest

from core import genome_input as G
from core import locus_resolution as L

SITES = {"rs776746": ("7", 99_270_539, "C"), "rs1135840": ("22", 42_522_613, "G"), "rs505922": ("9", 136_149_229, "T")}       # rsid -> (chrom, GRCh37 position, hg19 base)

_HDR = ("##fileformat=VCFv4.2\n##DeepVariant_version=1.10.0\n##contig=<ID=7,length=159138663>\n##contig=<ID=22,length=51304566>\n##contig=<ID=9,length=141213431>\n##ALT=<ID=NON_REF,Description=\"x\">\n"
        "##INFO=<ID=END,Number=1,Type=Integer,Description=\"e\">\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"q\">\n"
        "##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description=\"m\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n")


def _frame(path):
    df = pd.DataFrame({"genotype": {}})
    df.index.name = "rsid"
    df, _ = G.enrich_and_profile_vcf(df, path, "grch37")
    df.attrs["build"] = "grch37"
    return df


def _synthetic(tmp_path, min_dp=30):
    p = tmp_path / "b.g.vcf"
    p.write_text(_HDR + "".join(f"{c}\t{pos - 500}\t.\tN\t<NON_REF>\t.\tPASS\tEND={pos + 500}\tGT:GQ:MIN_DP\t0/0:60:{min_dp}\n" for c, pos, _b in SITES.values()))
    pysam.tabix_compress(str(p), str(p) + ".gz", force=True)
    pysam.tabix_index(str(p) + ".gz", preset="vcf", force=True)
    return str(p) + ".gz"


def test_a_block_over_each_site_makes_a_tier1_row(tmp_path):
    df = _frame(_synthetic(tmp_path))
    for rs, (chrom, pos, _b) in SITES.items():
        assert rs in df.index and df.at[rs, "source"] == "wgs_refblock" and int(df.at[rs, "pos"]) == pos and str(df.at[rs, "chrom"]) == chrom, rs


def test_the_effect_allele_is_counted_against_the_hg19_base(tmp_path):
    df = _frame(_synthetic(tmp_path))
    for rs, (_c, _p, base) in SITES.items():
        other = next(x for x in "ACGT" if x != base)
        assert L.allele_dose(df, rs, base).dose == 2 and L.allele_dose(df, rs, other).dose == 0, rs
    assert L.allele_dose(df, "rs776746", "C").callable and L.allele_dose(df, "rs776746", "C").reference_base == "C"      # CYP3A5 *3/*3 on a hom-reference GRCh37 block


def test_a_thin_block_does_not_type_the_site(tmp_path):
    df = _frame(_synthetic(tmp_path, min_dp=3))
    for rs in SITES:
        d = L.allele_dose(df, rs, "C")
        assert d.dose is None or not d.callable, (rs, d)


def test_a_strand_flipped_site_stays_match_only():
    from core.rsid_coordinates import canonical_first
    coords = dict(canonical_first())
    assert G._grch37_base_is_an_allele("rs10993994", coords["rs10993994"]) is False


def test_the_other_curated_sites_are_unchanged():
    from core.rsid_coordinates import canonical_first
    coords = dict(canonical_first())
    assert G._grch37_base_is_an_allele("rs776746", coords["rs776746"]) is True and G._grch37_base_is_an_allele("rs1801133", coords["rs1801133"]) is True


_LANE_C = __import__("os").environ.get("GENOMELENS_PUBLIC_DATA", "/nonexistent-public-data") + "/hg002-rehearsal/inputs/HG002.lanec-depthblocks-gatkstyle2.grch37.g.vcf.gz"


def test_lane_cs_grch37_gvcf_with_blocks_over_the_sites_gives_the_rows():
    if not os.path.exists(_LANE_C):
        pytest.skip("Lane C's GRCh37 gVCF is not on this machine")
    vf = pysam.VariantFile(_LANE_C)
    if not all(list(vf.fetch(c, p - 1, p)) for c, p, _b in SITES.values()):
        pytest.skip("Lane C's gVCF has no block over one of the sites")
    df = _frame(_LANE_C)
    for rs in SITES:
        assert rs in df.index, rs
    assert L.allele_dose(df, "rs776746", "C").dose == 2
