# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Couple genotype logic (tools/couple_genotypes.py). Synthetic only."""
from tools import couple_genotypes as CG


def _v(key, gt, ai=1):
    h, ph = CG.haps(gt, ai)
    return {"key": key, "haps": h, "phased": ph}


def test_het_by_het_gives_one_in_four_biallelic():
    o = CG.offspring("GLDC", [_v("chr9:1 C>A", "0|1")], [_v("chr9:1 C>A", "1|0")])
    probs = {x["genotype"]: x["probability"] for x in o["offspring"]}
    assert probs["chr9:1 C>A/chr9:1 C>A"] == 0.25 and probs["ref/ref"] == 0.25


def test_serpina1_names_pi_types_and_a_trans_sz_parent():
    s, z = "chr14:94380925 T>A", "chr14:94378610 C>T"
    o = CG.offspring("SERPINA1", [_v(s, "1|0"), _v(z, "0|1")], [_v(s, "0|1")])
    g = {x["genotype"]: x["probability"] for x in o["offspring"]}
    assert g == {"S/S": 0.25, "S/M": 0.25, "S/Z": 0.25, "Z/M": 0.25}


def test_hbb_names_the_allele_pair():
    o = CG.offspring("HBB", [_v("chr11:5227002 T>A", "0|1")], [_v("chr11:5227003 C>T", "1|0")])
    assert "C/S" in {x["genotype"] for x in o["offspring"]}


def test_a_cis_neighbour_makes_an_mnv_and_a_trans_one_does_not():
    assert CG.cis_neighbours(100, "0|1", [(101, "T", "A", "0|1")]) == [(101, "T", "A")]
    assert CG.cis_neighbours(100, "0|1", [(101, "T", "A", "1|0")]) == []
    assert CG.cis_neighbours(100, "0|1", [(105, "T", "A", "0|1")]) == []


def test_unphased_calls_cannot_exclude_an_mnv():
    assert CG.cis_neighbours(100, "0/1", [(101, "T", "A", "0/1")]) == CG.PHASE_UNKNOWN
    assert CG.cis_neighbours(100, "0|1", [(101, "T", "A", "0/1")]) == CG.PHASE_UNKNOWN
    assert CG.cis_neighbours(100, "0/1", []) == []


def test_two_unphased_hets_in_one_parent_are_flagged():
    o = CG.offspring("GJB2", [_v("a", "0/1"), _v("b", "0/1")], [_v("a", "0/1")])
    assert o["phase_unknown"] is True
