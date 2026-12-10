# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E-862: a reference block's depth is the lowest value the producer states, whichever convention it uses (RC9, 2026-12-05).

GATK and DRAGEN write FORMAT MIN_DP and a mean DP; older producers INFO MinDP; DeepVariant writes FORMAT MIN_DP and no DP. The evidence reader took INFO MinDP, else FORMAT DP, so a DeepVariant block had no depth and no locus ever got a negative.
"""
from __future__ import annotations

import os

import pysam
import pytest

from core.evidence import EvidenceReader

_HDR = ("##fileformat=VCFv4.2\n##DeepVariant_version=1.10.0\n##contig=<ID=1,length=249250621>\n##ALT=<ID=NON_REF,Description=\"x\">\n##INFO=<ID=END,Number=1,Type=Integer,Description=\"e\">\n"
        "##INFO=<ID=MinDP,Number=1,Type=Integer,Description=\"m\">\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n"
        "##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description=\"m\">\n##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"q\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n")


def _reader(tmp_path, info, fmt, sample):
    p = tmp_path / "g.vcf"
    p.write_text(_HDR + f"1\t1000\t.\tA\t<NON_REF>\t.\tPASS\tEND=2000{info}\t{fmt}\t{sample}\n")
    pysam.tabix_compress(str(p), str(p) + ".gz", force=True)
    pysam.tabix_index(str(p) + ".gz", preset="vcf", force=True)
    return EvidenceReader(str(p) + ".gz", assembly="GRCh38")


@pytest.mark.parametrize("name, info, fmt, sample, want_min, want_depth", [
    ("deepvariant: MIN_DP only", "", "GT:GQ:MIN_DP", "0/0:50:22", 22, 22),
    ("gatk/dragen: MIN_DP and a mean DP", "", "GT:DP:MIN_DP:GQ", "0/0:35:18:60", 18, 35),
    ("older: INFO MinDP and FORMAT DP", ";MinDP=14", "GT:DP:GQ", "0/0:30:60", 14, 30),
    ("all three, the minimum wins", ";MinDP=25", "GT:DP:MIN_DP", "0/0:40:19", 19, 40),
    ("DP only", "", "GT:DP", "0/0:27", 27, 27),
])
def test_the_block_depth_is_the_lowest_stated_value(tmp_path, name, info, fmt, sample, want_min, want_depth):
    ev = _reader(tmp_path, info, fmt, sample).at("1", 1500, "C", "T")
    assert ev.evidence_source == "reference_block", name
    assert ev.min_block_depth == want_min and ev.depth == want_depth, (name, ev.min_block_depth, ev.depth)


def test_a_deepvariant_block_now_supports_a_negative(tmp_path):
    ev = _reader(tmp_path, "", "GT:GQ:MIN_DP", "0/0:50:22").at("1", 1500, "C", "T")
    assert ev.state.is_negative_claim


def test_a_thin_deepvariant_block_does_not(tmp_path):
    ev = _reader(tmp_path, "", "GT:GQ:MIN_DP", "0/0:50:4").at("1", 1500, "C", "T")
    assert not ev.state.is_negative_claim


_PUBLIC = {"GRCh38 DeepVariant (public HG002)": (__import__("os").environ.get("GENOMELENS_PUBLIC_DATA", "/nonexistent-public-data") + "/hg002-rehearsal/inputs38-gvcf/coolmps-hg2-SL100000290-30x_HG002.deepvariant.g.vcf.gz", "GRCh38", "chr1"),
           "GRCh37 depth blocks, DeepVariant style (Lane C)": (__import__("os").environ.get("GENOMELENS_PUBLIC_DATA", "/nonexistent-public-data") + "/hg002-rehearsal/inputs/HG002.lanec-depthblocks.grch37.g.vcf.gz", "grch37", "1"),
           "GRCh37 depth blocks, GATK style (Lane C)": (__import__("os").environ.get("GENOMELENS_PUBLIC_DATA", "/nonexistent-public-data") + "/hg002-rehearsal/inputs/HG002.lanec-depthblocks-gatkstyle.grch37.g.vcf.gz", "grch37", "1")}


@pytest.mark.parametrize("label", list(_PUBLIC))
def test_public_and_lane_c_gvcfs_give_a_block_depth_at_a_reference_block(label):
    """Taken from the file itself: the first long homozygous-reference block on chr1, asked about at its middle base."""
    path, assembly, chrom = _PUBLIC[label]
    if not os.path.exists(path):
        pytest.skip("the public gVCF is not on this machine")
    vf = pysam.VariantFile(path)
    block = next(r for r in vf.fetch(chrom, 20_000_000, 30_000_000) if r.alts in (None, ("<NON_REF>",), ("<*>",)) and r.stop - r.pos > 200)
    mid = (block.pos + block.stop) // 2
    ev = EvidenceReader(path, assembly=assembly).at(chrom, mid, str(block.ref)[0] if block.ref else "A", "T")
    assert ev.evidence_source == "reference_block" and ev.min_block_depth is not None and ev.min_block_depth > 0, (label, ev.as_dict())
    assert ev.min_block_depth <= (ev.depth if ev.depth is not None else ev.min_block_depth)
