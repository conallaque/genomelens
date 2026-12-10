# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""CYP2C19 read at every CPIC defining position (ledger E-823, 2026-12-04; Lane E's E-733). SYNTHETIC gVCFs written from CPIC's definitions (`tests/unit/_pgx_definition_fixtures.py`); no real person.

E-823. The card scored CYP2C19 from five sites, so a carrier of *3, *4, *8, *9, *13, *15, *35 or *39 read as if the allele were absent: GeT-RM's `*1/*3`, `*1/*4` and `*1/*9` read
as normal (CPIC: intermediate), `*2/*35` and `*2/*3` as intermediate (CPIC: poor), `*8/*17` and `*13/*17` as rapid, `*1/*39` as normal where CPIC's table says Indeterminate. The card now
takes the diplotype and CPIC's phenotype from CPIC's definitions read at every position, and names a pair only when this genome's own evidence leaves one.
"""
from __future__ import annotations

import pytest

from pgx import core
from pgx import definition_calls as C

pytest.importorskip("pysam")


def _reader(tmp_path, a, b):
    from tests.unit._pgx_definition_fixtures import synthetic_reader
    return synthetic_reader(tmp_path, "CYP2C19", a, b, f"c19_{a}_{b}".replace("*", "s"))


def _card(tmp_path, a, b, scored="NM"):
    from core import evidence
    evidence.set_active_reader(_reader(tmp_path, a, b))
    try:
        return C.card_fields("CYP2C19", core.GENES["CYP2C19"], {"phenotype": "scored", "phenotype_code": scored})
    finally:
        evidence.set_active_reader(None)


@pytest.mark.parametrize(("a", "b", "result"), [
    ("*1", "*3", "Intermediate Metabolizer"), ("*1", "*4", "Intermediate Metabolizer"), ("*8", "*17", "Intermediate Metabolizer"), ("*13", "*17", "Rapid Metabolizer"),
    ("*2", "*15", "Intermediate Metabolizer"), ("*3", "*3", "Poor Metabolizer"), ("*2", "*3", "Poor Metabolizer"), ("*17", "*17", "Ultrarapid Metabolizer"), ("*1", "*9", "Likely Intermediate Metabolizer"),
])
def test_the_diplotype_is_named_and_cpics_result_is_the_tables_own(tmp_path, a, b, result):
    got = C.call_gene("CYP2C19", None, _reader(tmp_path, a, b))
    assert got["diplotype"] == f"{a}/{b}" and got["cpic_results"] == [result], got


def test_a_carrier_the_scored_panel_called_normal_is_no_longer_normal(tmp_path):
    for a, b, code in (("*1", "*3", "IM"), ("*1", "*4", "IM"), ("*8", "*17", "IM"), ("*2", "*3", "PM")):
        card = _card(tmp_path, a, b)
        assert card["cpic_diplotype"] == f"{a}/{b}" and card["phenotype_code"] == code, (a, b, card)


def test_an_allele_of_uncertain_function_is_stated_as_cpic_states_it_not_as_normal(tmp_path):
    card = _card(tmp_path, "*1", "*39")
    assert card["cpic_diplotype"] == "*1/*39" and card["phenotype"] == "Indeterminate" and card["phenotype_code"] == "IND" and card["indeterminate"] is True, card


def test_cpics_reference_sequence_and_star1_are_one_genotype_not_two_candidates(tmp_path):
    got = C.call_gene("CYP2C19", None, _reader(tmp_path, "*1", "*2"))
    assert got["diplotype"] == "*1/*2" and got["pairs"] == ["*1/*2"], got       # `*2/*38` is the same genome (CPIC's *38 is its reference sequence)


def test_pairs_the_file_cannot_tell_apart_are_listed_with_each_phenotype_and_none_is_named(tmp_path):
    card = _card(tmp_path, "*2", "*35", scored="IM")
    assert card["diplotype_estimated"] is True and card["cpic_diplotype"] == card["estimated_pair"]["pair"] and ("Most likely pair (estimated from allele frequencies)" in card["phase_caveat"] or "Most likely phase (estimated from phased population haplotypes)" in card["phase_caveat"]) and card["alternatives"] == ["*1/*2", "*2/*35"], card      # the old panel's single diplotype is withdrawn
    assert card["alternatives_phenotypes"] == {"*1/*2": "Intermediate Metabolizer", "*2/*35": "Poor Metabolizer"}
    assert "nothing in this file tells them apart" in card["phase_caveat"]
    assert card["phenotype_estimated"] is True and card["phenotype_label"] == "Estimated" and "confirm with a targeted test" in card["phase_caveat"] and card["phenotype_code"]     # the pairs disagree: the named pair's phenotype, labeled Estimated, with the flag that it could be the other


def test_the_alleles_that_cannot_be_read_from_a_callset_are_listed_every_time(tmp_path):
    card = _card(tmp_path, "*1", "*1")
    assert card["alleles_not_read"] == ["*36", "*37", "*42"], card
