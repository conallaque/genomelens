# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""RC7 G7 (H-26): the carrier evidence cell printed a raw caller key ("caller: dragen") and an allele-depth list with an unexplained third number ("AD 17,23,0"; a gVCF lists a <NON_REF> depth after the alleles) (2026-12-03).
It now names the caller as its product is written and labels the depths: "AD ref 17, alt 23"; a nonzero depth for another allele is shown as "other"."""
from __future__ import annotations

from report.pages.carrier import _evidence_cell


def _cell(ad, caller="dragen"):
    return _evidence_cell({"evidence_state": "positive", "depth": 40, "evidence": {"allele_depths": ad}, "allele_fraction": 0.575, "genotype_quality": 47, "caller": caller})


def test_the_three_number_depth_is_labeled_and_the_empty_third_is_not_shown():
    html = _cell([17, 23, 0])
    assert "AD ref 17, alt 23" in html and "17,23,0" not in html and "other" not in html


def test_a_nonzero_third_depth_is_shown_as_other():
    assert "AD ref 17, alt 23, other 4" in _cell([17, 23, 4])


def test_two_depths_and_longer_lists_are_labeled_or_kept():
    assert "AD ref 12, alt 9" in _cell([12, 9])
    assert "AD 5,4,3,2" in _cell([5, 4, 3, 2])


def test_the_caller_is_named_as_its_product_is_written():
    assert "caller: DRAGEN" in _cell([1, 2, 0], "dragen") and "caller: GATK HaplotypeCaller" in _cell([1, 2, 0], "gatk")
    assert "caller: somethingelse" in _cell([1, 2, 0], "somethingelse")
