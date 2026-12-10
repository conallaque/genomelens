# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Coverage of a gene's coding exons by a whole-genome file: the arithmetic behind "a clean result is earned by coverage".

SYNTHETIC RECORDS -- NOT A REAL PERSON. `exon_coverage` reports which share of a gene's coding-exon bases a file vouches for, and at what depth, from the records the
gene scan read (variants, gVCF reference blocks, an all-sites file's "." sites) and an optional callable-region mask. A wrong fraction would silently flip a clean
result into "not assessed" or the reverse, so the arithmetic is pinned exactly, on plain objects.
"""
from __future__ import annotations

import pytest

from risk.gene_detection import detect
from risk.gene_detection.detect import MIN_DEPTH, _depth_of, exon_coverage


class _Model:
    chrom = "7"


class _Mask:
    def __init__(self, spans):
        self.spans = spans

    def covers(self, chrom, pos):
        return chrom == "7" and any(lo <= pos <= hi for lo, hi in self.spans)


EXONS = [(100, 199), (300, 399)]                                    # 200 coding bases in two exons


def _rec(pos, end, dp=None, block=True):
    return {"pos": pos, "end": end, "min_dp": dp, "is_block": block}


def test_min_depth_is_the_engines_own_negative_threshold():
    from core.findings import MIN_DP_NEGATIVE
    assert MIN_DEPTH == MIN_DP_NEGATIVE and MIN_DEPTH >= 10


@pytest.mark.parametrize("info,fmt,sample,expect", [
    ("END=500;MinDP=33", "GT:DP", "0/0:30", 33),                    # a block's own minimum wins over the sample's DP
    (".", "GT:DP:GQ:MIN_DP", "0/0:30:60:12", 12),                   # GATK and DeepVariant gVCF blocks: MIN_DP in the sample
    (".", "GT:DP:GQ", "0/1:25:60", 25),                             # a variant call: its read depth
    (".", "GT:GQ", "0/1:60", None),                                 # no depth stated
    ("MinDP=x", "GT:DP", "0/1:25", None),                           # unreadable
    (".", "GT:DP", "0/1:.", None),
    ("END=9", "GT:MIN_DP:DP", "0/0:7:40", 7),
])
def test_the_depth_a_record_vouches_with(info, fmt, sample, expect):
    assert _depth_of(info, fmt, sample) == expect


def test_a_block_over_everything_at_adequate_depth_covers_everything():
    c = exon_coverage(_Model, EXONS, [_rec(1, 1000, 30)], None)
    assert c == {"exon_bases_all": 200, "exon_fraction_vouched": 1.0, "exon_fraction_adequate": 1.0, "block_evidence": True}


def test_a_thin_block_is_seen_but_not_adequate():
    c = exon_coverage(_Model, EXONS, [_rec(1, 1000, MIN_DEPTH - 1)], None)
    assert c["exon_fraction_vouched"] == 1.0 and c["exon_fraction_adequate"] == 0.0 and c["block_evidence"] is True
    assert exon_coverage(_Model, EXONS, [_rec(1, 1000, MIN_DEPTH)], None)["exon_fraction_adequate"] == 1.0          # the threshold itself is adequate


def test_partial_coverage_is_counted_base_by_base_across_exons():
    recs = [_rec(150, 199, 30), _rec(300, 349, 30)]                 # the back half of exon 1 and the front half of exon 2
    c = exon_coverage(_Model, EXONS, recs, None)
    assert c["exon_fraction_vouched"] == 0.5 and c["exon_fraction_adequate"] == 0.5


def test_records_overlapping_each_other_do_not_count_a_base_twice():
    recs = [_rec(100, 160, 30), _rec(140, 199, 30), _rec(120, 180, 30)]
    assert exon_coverage(_Model, EXONS, recs, None)["exon_fraction_vouched"] == 0.5


def test_a_block_that_starts_before_the_gene_and_ends_inside_it_counts_only_the_overlap():
    assert exon_coverage(_Model, EXONS, [_rec(1, 149, 30)], None)["exon_fraction_vouched"] == 0.25


def test_a_record_with_no_stated_depth_is_given_the_benefit_of_the_doubt():
    c = exon_coverage(_Model, EXONS, [_rec(1, 1000, None)], None)
    assert c["exon_fraction_adequate"] == 1.0


def test_a_variant_record_covers_its_own_bases_and_is_not_block_evidence():
    c = exon_coverage(_Model, EXONS, [_rec(120, 120, 40, block=False)], None)
    assert c["exon_fraction_vouched"] == 1 / 200 and c["block_evidence"] is False


def test_a_callable_region_mask_adds_adequate_coverage_and_is_block_evidence():
    c = exon_coverage(_Model, EXONS, [], _Mask([(100, 199)]))
    assert c["exon_fraction_vouched"] == 0.5 and c["exon_fraction_adequate"] == 0.5 and c["block_evidence"] is True
    assert exon_coverage(_Model, EXONS, [], _Mask([(1000, 2000)]))["block_evidence"] is False       # a mask that covers none of the gene shows nothing about it


def test_a_mask_lifts_a_thin_block_to_adequate_where_it_covers():
    c = exon_coverage(_Model, EXONS, [_rec(1, 1000, 3)], _Mask([(300, 399)]))
    assert c["exon_fraction_vouched"] == 1.0 and c["exon_fraction_adequate"] == 0.5


def test_a_gene_with_no_coding_exons_has_nothing_to_vouch_for():
    assert exon_coverage(_Model, [], [_rec(1, 10, 30)], None) == {"exon_bases_all": 0, "exon_fraction_vouched": 0.0, "exon_fraction_adequate": 0.0, "block_evidence": False}


def test_symbolic_and_all_sites_alleles_count_as_reference_evidence_and_real_alleles_do_not(tmp_path):
    """`is_block` is set by the reader: an END block, a `<*>` or `<NON_REF>` alternate, or an all-sites file's "." site; a real alternate allele is a variant."""
    gene = "HPSE2"
    m = detect.load_model(gene)
    lo, hi = m.span_g()
    chrom = f"chr{m.chrom}"
    body = ("##fileformat=VCFv4.2\n##reference=GRCh38\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
            f"{chrom}\t{lo + 10}\t.\tA\t<*>\t.\t.\t.\tGT:DP\t0/0:30\n"
            f"{chrom}\t{lo + 20}\t.\tA\t.\t.\t.\t.\tGT:DP\t0/0:30\n"
            f"{chrom}\t{lo + 30}\t.\tA\t<NON_REF>\t.\t.\t.\tGT:DP\t0/0:30\n"
            f"{chrom}\t{lo + 40}\t.\tA\tG\t50\tPASS\t.\tGT:DP\t0/1:30\n"
            f"{chrom}\t{lo + 50}\t.\tA\t.\t.\t.\tEND={lo + 60}\tGT:DP\t0/0:30\n")
    p = tmp_path / "s.vcf"
    p.write_text(body)
    recs, _blocks = detect.read_gene_records(str(p), {gene: m})
    flags = {r["pos"] - lo: r["is_block"] for r in recs[gene]}
    assert flags == {10: True, 20: True, 30: True, 40: False, 50: True}
