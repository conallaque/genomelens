# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The project-requested ACE I/D caller (2026-12-03): a real call for the 287-base Alu insertion in ACE intron 16, from the reads at the breakpoints, with the capture bias modeled.

The insert-size reading it replaces read D/D at 100% in every public genome, because a chromosome that carries the insertion yields few spanning PAIRS. Read at the BREAKPOINTS the two alleles are plain to see (measured on 60 public 1000 Genomes genomes):
a D (no insertion) chromosome gives reads that span the empty site (about 0.23 per x of depth); an I chromosome gives soft-clipped reads at the two Alu-flank junctions (about 0.35 per x, both junctions together) and NO spanning read. So the
expected counts are Poisson with rates set by the genome's depth and the geometry, and each genotype has its own: DD (2 x span rate, no clips), ID (1 x span, 1 x clips), II (no span, 2 x clips).
SYNTHETIC counts here; the public-genome validation is tools/benchmark/validate_ace_alu.py.
"""
from __future__ import annotations

import pytest

from core.ace_alu import ALPHA, BETA, LEFT_JUNCTION, RIGHT_JUNCTION, genotype_posterior


@pytest.mark.parametrize("span,clips,cov,best", [(18, 0, 40.0, "D/D"), (9, 12, 40.0, "I/D"), (0, 24, 40.0, "I/I"), (0, 28, 45.0, "I/I"), (21, 1, 38.0, "D/D"), (11, 14, 42.0, "I/D")])
def test_the_three_genotypes_are_told_apart_from_the_counts_and_the_depth(span, clips, cov, best):
    post = genotype_posterior(span, clips, cov)
    assert max(post, key=post.get) == best and post[best] > 0.9, post
    assert abs(sum(post.values()) - 1) < 1e-9


def test_the_expected_support_follows_the_depth_not_a_fixed_ratio():
    """No spanning read and ten clips are I/I at 99% on a 10x genome (two I chromosomes give about 7 clips) and only 90% on a 40x one (they would give about 28, so a heterozygote is back in play)."""
    assert genotype_posterior(0, 10, 10.0)["I/I"] > 0.99 > 0.91 > genotype_posterior(0, 10, 40.0)["I/I"] > 0.89


def test_thin_support_is_not_a_confident_call():
    post = genotype_posterior(1, 1, 6.0)
    assert max(post.values()) < 0.9


def test_the_rates_are_the_measured_geometry():
    assert 0.18 < ALPHA < 0.30 and 0.28 < BETA < 0.42 and RIGHT_JUNCTION < LEFT_JUNCTION and LEFT_JUNCTION - RIGHT_JUNCTION == 13, "a 13-base target-site duplication"


def test_a_site_with_no_reads_at_all_is_not_assessable():
    from core.ace_alu import estimate

    class Nothing:
        def reads(self, *a, **k):
            return iter(())

        def read_count(self, *a, **k):
            return 0

    r = estimate(Nothing())
    assert r["state"] == "not_assessable" and r["label"] == "Estimated"
