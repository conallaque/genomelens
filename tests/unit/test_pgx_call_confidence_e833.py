# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Per-call confidence on a definition-read card (ledger E-833, 2026-12-04; PGX-EXCEED-PHARMCAT plan item 6). SYNTHETIC gVCFs; no real person.

PharmCAT states no confidence for a call. The card now carries how well this genome's own reads support the letters the call rests on: depth, genotype quality, filter, het allele
balance and positions read, as a tier with the reason it moved. Evidence quality only; it never changes the diplotype, phenotype or any drug text.
"""
from __future__ import annotations

import pytest

from pgx import definition_calls as C

pytest.importorskip("pysam")


def _call(tmp_path, a="*1", b="*2", name="c", **kw):
    from tests.unit._pgx_definition_fixtures import synthetic_reader
    return C.call_gene("TPMT", None, synthetic_reader(tmp_path, "TPMT", a, b, name, **kw))


def _site(gene="TPMT", allele="*2"):
    return C.genes()[gene]["alleles"][allele]["sites"][0]["position"]


def test_a_clean_call_is_high_and_says_why(tmp_path):
    c = _call(tmp_path)["confidence"]
    assert c["tier"] == "High" and c["min_depth"] == 30 and c["min_genotype_quality"] == 60 and c["positions_read"] == c["positions"], c


def test_thin_depth_lowers_the_tier_and_names_the_number(tmp_path):
    p = _site()
    got = _call(tmp_path, rewrite={p: ("GT:DP:GQ:AD\t0/1:30", "GT:DP:GQ:AD\t0/1:14")}, name="d14")["confidence"]
    assert got["tier"] == "Moderate" and got["min_depth"] == 14 and any("depth 14" in r for r in got["reasons"]), got


def test_very_thin_depth_is_low(tmp_path):
    p = _site()
    got = _call(tmp_path, rewrite={p: ("0/1:30", "0/1:6")}, name="d6")["confidence"]
    assert got["tier"] == "Low", got


def test_a_filtered_record_is_not_read_and_the_tier_says_so(tmp_path):
    p = _site()
    got = _call(tmp_path, rewrite={p: ("\t50\tPASS\t", "\t50\tLowQual\t")}, name="filt")["confidence"]
    assert got["tier"] == "Moderate" and got["positions_read"] == got["positions"] - 1 and any("not read" in r for r in got["reasons"]), got


def test_a_skewed_het_is_moderate(tmp_path):
    p = _site()
    got = _call(tmp_path, rewrite={p: (":15,15,15", ":27,3,0")}, name="skew")["confidence"]
    assert got["tier"] == "Moderate" and any("allele fraction" in r for r in got["reasons"]), got


def test_confidence_never_changes_the_diplotype(tmp_path):
    p = _site()
    good = _call(tmp_path, name="g1")
    thin = _call(tmp_path, rewrite={p: ("0/1:30", "0/1:6")}, name="g2")
    assert good["diplotype"] == thin["diplotype"] == "*1/*2" and good["cpic_results"] == thin["cpic_results"]
