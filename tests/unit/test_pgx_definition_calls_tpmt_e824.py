# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""TPMT read at every CPIC defining position (ledger E-824, 2026-12-04; Lane E's E-733). SYNTHETIC gVCFs written from CPIC's definitions (`tests/unit/_pgx_definition_fixtures.py`); no real person.

E-824. The card scored TPMT from three sites (*2, *3B, *3C), so a carrier of *6, *12, *16, *21, *24, *32, *40 or *46 read as normal: GeT-RM's `*1/*2`-like and rare-allele genomes
(`*1/*16`, `*1/*6`, `*1/*21` are intermediate in CPIC's table; `*1/*12`, `*1/*24`, `*1/*32` and `*1/*40` are Indeterminate there). The card now takes the diplotype and CPIC's phenotype from
CPIC's definitions read at every position, and says Indeterminate where CPIC's table does, instead of the scored normal.
"""
from __future__ import annotations

import pytest

from pgx import core
from pgx import definition_calls as C

pytest.importorskip("pysam")


def _reader(tmp_path, a, b):
    from tests.unit._pgx_definition_fixtures import synthetic_reader
    return synthetic_reader(tmp_path, "TPMT", a, b, f"tpmt_{a}_{b}".replace("*", "s"))


def _card(tmp_path, a, b, scored="NM"):
    from core import evidence
    evidence.set_active_reader(_reader(tmp_path, a, b))
    try:
        return C.card_fields("TPMT", core.GENES["TPMT"], {"phenotype": "scored", "phenotype_code": scored})
    finally:
        evidence.set_active_reader(None)


@pytest.mark.parametrize(("a", "b", "result"), [
    ("*1", "*2", "Intermediate Metabolizer"), ("*1", "*3C", "Intermediate Metabolizer"), ("*3A", "*3A", "Poor Metabolizer"), ("*1", "*16", "Intermediate Metabolizer"),
    ("*3A", "*16", "Poor Metabolizer"), ("*1", "*6", "Intermediate Metabolizer"), ("*1", "*21", "Intermediate Metabolizer"), ("*1", "*12", "Indeterminate"),
    ("*1", "*24", "Indeterminate"), ("*1", "*32", "Indeterminate"), ("*1", "*40", "Indeterminate"),
])
def test_the_diplotype_is_named_and_cpics_result_is_the_tables_own(tmp_path, a, b, result):
    got = C.call_gene("TPMT", None, _reader(tmp_path, a, b))
    assert got["diplotype"] == f"{a}/{b}" and got["cpic_results"] == [result], got
    assert got["alleles_not_read"] == [], got


def test_a_carrier_the_scored_panel_called_normal_is_no_longer_normal(tmp_path):
    for a, b, code in (("*1", "*16", "IM"), ("*1", "*6", "IM"), ("*1", "*21", "IM"), ("*3A", "*16", "PM")):
        card = _card(tmp_path, a, b)
        assert card["cpic_diplotype"] == f"{a}/{b}" and card["phenotype_code"] == code, (a, b, card)


@pytest.mark.parametrize("b", ["*12", "*24", "*32", "*40"])
def test_an_allele_of_uncertain_function_is_stated_as_cpic_states_it_not_as_normal(tmp_path, b):
    card = _card(tmp_path, "*1", b)
    assert card["cpic_diplotype"] == f"*1/{b}" and card["phenotype"] == "Indeterminate" and card["phenotype_code"] == "IND" and card["indeterminate"] is True, card


def test_a_cis_or_trans_pair_the_file_cannot_phase_is_listed_with_each_phenotype_and_none_is_named(tmp_path):
    # *3A is *3B and *3C on one copy; one change at each site on different copies is *3B/*3C. Unphased reads fit both, and they give different phenotypes
    card = _card(tmp_path, "*1", "*3A", scored="IM")
    assert card["diplotype_estimated"] is True and card["cpic_diplotype"] == card["estimated_pair"]["pair"] and ("Most likely pair (estimated from allele frequencies)" in card["phase_caveat"] or "Most likely phase (estimated from phased population haplotypes)" in card["phase_caveat"]) and card["alternatives"] == ["*1/*3A", "*3B/*3C"], card
    assert card["alternatives_phenotypes"] == {"*1/*3A": "Intermediate Metabolizer", "*3B/*3C": "Poor Metabolizer"}
    assert "nothing in this file tells them apart" in card["phase_caveat"]
    assert card["phenotype_estimated"] is True and card["phenotype_label"] == "Estimated" and "confirm with a targeted test" in card["phase_caveat"] and card["phenotype_code"]     # the pairs disagree: the named pair's phenotype, labeled Estimated, with the flag that it could be the other


def test_pairs_that_agree_on_the_phenotype_say_so_and_the_phenotype_is_stated(tmp_path):
    card = _card(tmp_path, "*1", "*46")
    assert card["cpic_diplotype"] in (None, card.get("estimated_pair", {}).get("pair")) and card["alternatives"] == ["*1/*46", "*8/*33"] and card["phenotype_code"] == "IM", card
    assert "every pair gives the same CPIC phenotype" in card["phase_caveat"] and "*1/*46 gives Intermediate Metabolizer" in card["phase_caveat"]


def test_a_caveat_the_card_already_prints_stays_word_for_word_before_the_new_explanation(tmp_path):
    from core import evidence
    old = "A154T and Y240C are both heterozygous: presumed *1/*3A (an existing sentence the card prints)."
    evidence.set_active_reader(_reader(tmp_path, "*1", "*3A"))
    try:
        card = C.card_fields("TPMT", core.GENES["TPMT"], {"phenotype_code": "IM", "phase_caveat": old})
    finally:
        evidence.set_active_reader(None)
    assert card["phase_caveat"].startswith(old + " ") and "nothing in this file tells them apart" in card["phase_caveat"]
