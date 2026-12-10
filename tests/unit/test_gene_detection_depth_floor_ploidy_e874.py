# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E-874: gene detection's depth floor is halved on a man's non-pseudoautosomal X and Y (one copy is read at half the depth of two). SYNTHETIC RECORDS -- NOT A REAL PERSON."""
from __future__ import annotations

from risk.gene_detection.detect import MIN_DEPTH, depth_floor, exon_coverage

HALF = -(-MIN_DEPTH // 2)


class _Model:
    chrom = "X"


def _blk(depth):
    return {"pos": 1, "end": 1000, "min_dp": depth, "is_block": True}


def test_floor_is_halved_only_for_a_male_on_non_par_x_and_y():
    assert depth_floor("X", 153_000_000, "grch37", "male") == HALF
    assert depth_floor("chrX", 100_000_000, "grch38", "Male") == HALF
    assert depth_floor("Y", 20_000_000, "grch37", "male") == HALF
    assert depth_floor("X", 153_000_000, "grch37", "female") == MIN_DEPTH
    assert depth_floor("X", 153_000_000, "grch37", None) == MIN_DEPTH
    assert depth_floor("7", 1_000_000, "grch37", "male") == MIN_DEPTH


def test_pseudoautosomal_regions_keep_the_full_floor_for_a_male():
    assert depth_floor("X", 2_000_000, "grch37", "male") == MIN_DEPTH
    assert depth_floor("X", 156_000_000, "grch38", "male") == MIN_DEPTH
    assert depth_floor("Y", 2_000_000, "grch37", "male") == MIN_DEPTH
    assert depth_floor("X", 2_000_000, "grch37", "female") == MIN_DEPTH


def test_a_block_at_half_the_floor_is_adequate_for_a_man_and_not_for_a_woman_or_unknown_sex():
    recs = [_blk(HALF)]
    spans = [(1, 1000)]
    assert exon_coverage(_Model, spans, recs, None, sex="male", build="grch37")["exon_fraction_adequate"] == 1.0
    assert exon_coverage(_Model, spans, recs, None, sex="female", build="grch37")["exon_fraction_adequate"] == 0.0
    assert exon_coverage(_Model, spans, recs, None)["exon_fraction_adequate"] == 0.0


def test_below_half_the_floor_is_still_inadequate_for_a_man():
    assert exon_coverage(_Model, [(1, 1000)], [_blk(HALF - 1)], None, sex="male", build="grch37")["exon_fraction_adequate"] == 0.0


def test_an_autosomal_gene_is_unchanged():
    class M:
        chrom = "7"
    assert exon_coverage(M, [(1, 1000)], [_blk(HALF)], None, sex="male", build="grch37")["exon_fraction_adequate"] == 0.0
