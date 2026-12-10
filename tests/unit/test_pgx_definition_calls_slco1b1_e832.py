# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""SLCO1B1 read at every CPIC defining position (ledger E-832, 2026-12-04; Lane E's E-733). SYNTHETIC gVCFs written from CPIC's definitions (`tests/unit/_pgx_definition_fixtures.py`); no real person.

E-832. The card scored SLCO1B1 from two sites (rs4149056 and rs2306283) with a stated "*5 versus *15" limit, and named no diplotype (0 of 56 development-set genomes had one). It now takes the
diplotype and CPIC's phenotype from CPIC's definitions read at every position. Where one change at each site fits both `*1/*15` and `*5/*37` the two pairs are listed (here they give the same CPIC
phenotype, which is said plainly: the phenotype is known although the diplotype is not).
"""
from __future__ import annotations

import pytest

from pgx import core
from pgx import definition_calls as C

pytest.importorskip("pysam")


def _reader(tmp_path, a, b):
    from tests.unit._pgx_definition_fixtures import synthetic_reader
    return synthetic_reader(tmp_path, "SLCO1B1", a, b, f"s_{a}_{b}".replace("*", "s"))


def _card(tmp_path, a, b, scored="NM"):
    from core import evidence
    evidence.set_active_reader(_reader(tmp_path, a, b))
    try:
        return C.card_fields("SLCO1B1", core.GENES["SLCO1B1"], {"phenotype": "scored", "phenotype_code": scored})
    finally:
        evidence.set_active_reader(None)


@pytest.mark.parametrize(("a", "b", "result"), [
    ("*1", "*1", "Normal Function"), ("*1", "*5", "Decreased Function"), ("*5", "*5", "Poor Function"), ("*1", "*37", "Normal Function"), ("*37", "*37", "Normal Function"),
    ("*15", "*37", "Decreased Function"), ("*15", "*15", "Poor Function"), ("*5", "*15", "Poor Function"),
])
def test_the_diplotype_is_named_and_cpics_result_is_the_tables_own(tmp_path, a, b, result):
    got = C.call_gene("SLCO1B1", None, _reader(tmp_path, a, b))
    assert got["diplotype"] == f"{a}/{b}" and got["cpic_results"] == [result], got


def test_a_change_at_each_site_that_fits_two_pairs_lists_both_and_says_the_phenotype_is_known(tmp_path):
    card = _card(tmp_path, "*1", "*15", scored="IM")
    assert card["diplotype_estimated"] is True and card["cpic_diplotype"] == card["estimated_pair"]["pair"] and ("Most likely pair (estimated from allele frequencies)" in card["phase_caveat"] or "Most likely phase (estimated from phased population haplotypes)" in card["phase_caveat"]) and card["alternatives"] == ["*1/*15", "*5/*37"], card
    assert card["alternatives_phenotypes"] == {"*1/*15": "Decreased Function", "*5/*37": "Decreased Function"}
    assert "every pair gives the same CPIC phenotype (Decreased Function either way)" in card["phase_caveat"] and card["phenotype_code"] == "IM"


def test_the_card_takes_cpics_phenotype_for_a_named_pair(tmp_path):
    for a, b, code in (("*1", "*5", "IM"), ("*5", "*5", "PM"), ("*1", "*1", "NM")):
        card = _card(tmp_path, a, b)
        assert card["cpic_diplotype"] == f"{a}/{b}" and card["phenotype_code"] == code, (a, b, card)


def test_the_alleles_that_cannot_be_read_are_listed_and_the_old_fixed_limit_is_gone(tmp_path):
    from core import evidence
    from pgx.state import attach_panel_limits
    evidence.set_active_reader(_reader(tmp_path, "*1", "*5"))
    try:
        card = C.card_fields("SLCO1B1", core.GENES["SLCO1B1"], {"phenotype": "scored", "phenotype_code": "IM"})
    finally:
        evidence.set_active_reader(None)
    per_gene = {"SLCO1B1": {"phenotype_code": "IM", **card}}
    attach_panel_limits(per_gene)
    assert per_gene["SLCO1B1"]["untested_alleles"] == card["alleles_not_read"] and "*5 vs *15 discrimination" not in per_gene["SLCO1B1"]["untested_alleles"]
