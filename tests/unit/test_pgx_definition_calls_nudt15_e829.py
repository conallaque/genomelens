# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""NUDT15 read at every CPIC defining position (ledger E-829, 2026-12-04; Lane E's E-733). SYNTHETIC gVCFs written from CPIC's definitions (`tests/unit/_pgx_definition_fixtures.py`); no real person.

E-829. The card scored NUDT15 from two sites and named no diplotype, so a carrier of *4, *5, *6 or *9 (a GAGTCG repeat change) read as normal where CPIC's table says intermediate or poor:
3 of 7 development-set phenotypes were wrong. The card now takes the diplotype and CPIC's phenotype from CPIC's definitions read at every position, including the repeat count, and reads the
former *2 as *3 (PharmVar documents it as the suballele *3.002).
"""
from __future__ import annotations

import pytest

from pgx import core
from pgx import definition_calls as C

pytest.importorskip("pysam")


def _reader(tmp_path, a, b):
    from tests.unit._pgx_definition_fixtures import synthetic_reader
    return synthetic_reader(tmp_path, "NUDT15", a, b, f"n15_{a}_{b}".replace("*", "s"))


def _card(tmp_path, a, b, scored="NM"):
    from core import evidence
    evidence.set_active_reader(_reader(tmp_path, a, b))
    try:
        return C.card_fields("NUDT15", core.GENES["NUDT15"], {"phenotype": "scored", "phenotype_code": scored})
    finally:
        evidence.set_active_reader(None)


@pytest.mark.parametrize(("a", "b", "result"), [
    ("*1", "*1", "Normal Metabolizer"), ("*3", "*3", "Poor Metabolizer"), ("*3", "*5", "Poor Metabolizer"), ("*3", "*6", "Poor Metabolizer"), ("*3", "*9", "Poor Metabolizer"),
    ("*1", "*4", "Intermediate Metabolizer"), ("*1", "*5", "Normal Metabolizer"), ("*1", "*6", "Intermediate Metabolizer"), ("*1", "*9", "Intermediate Metabolizer"), ("*6", "*6", "Poor Metabolizer"),
])
def test_the_diplotype_is_named_and_cpics_result_is_the_tables_own(tmp_path, a, b, result):
    got = C.call_gene("NUDT15", None, _reader(tmp_path, a, b))
    assert got["diplotype"] == f"{a}/{b}" and got["cpic_results"] == [result], got


def test_a_carrier_the_scored_panel_called_normal_is_no_longer_normal(tmp_path):
    for a, b, code in (("*1", "*4", "IM"), ("*1", "*6", "IM"), ("*1", "*9", "IM"), ("*6", "*6", "PM")):
        card = _card(tmp_path, a, b)
        assert card["cpic_diplotype"] == f"{a}/{b}" and card["phenotype_code"] == code, (a, b, card)


def test_the_former_star2_is_read_as_star3_and_is_not_listed_as_unread(tmp_path):
    assert C.FORMER_NAMES["NUDT15"] == {"*2": "*3"}
    got = C.call_gene("NUDT15", None, _reader(tmp_path, "*1", "*1"))
    assert "*2" not in got["alleles_not_read"], got


def test_the_repeat_count_is_read_from_the_inserted_sequence(tmp_path):
    # GeT-RM HG00599 (public) carries the six-base insertion on both copies and reads *2/*2 by the former name; DRAGEN writes it as an insertion of GGAGTC
    reader = _reader(tmp_path, "*3", "*3")
    assert any(len(r.alts[0]) > len(r.ref) and 48037700 < r.pos < 48037830 for r in reader._vf.fetch("chr13", 48037700, 48037830))
    assert C.call_gene("NUDT15", None, reader)["diplotype"] == "*3/*3"


def test_a_repeat_change_and_a_snv_that_two_pairs_explain_are_listed_not_picked(tmp_path):
    # the four-copy repeat plus the 415C>T change fit *1/*3 (both on one copy) and *3/*6 (the repeat on the other copy); they differ in phenotype and nothing here phases them
    card = _card(tmp_path, "*1", "*3", scored="IM")
    assert card["diplotype_estimated"] is True and card["cpic_diplotype"] == card["estimated_pair"]["pair"] and ("Most likely pair (estimated from allele frequencies)" in card["phase_caveat"] or "Most likely phase (estimated from phased population haplotypes)" in card["phase_caveat"]) and card["alternatives"] == ["*1/*3", "*3/*6"], card
    assert card["alternatives_phenotypes"] == {"*1/*3": "Intermediate Metabolizer", "*3/*6": "Poor Metabolizer"}
    assert "nothing in this file tells them apart" in card["phase_caveat"] and card["phenotype_estimated"] is True and card["phenotype_label"] == "Estimated" and "confirm with a targeted test" in card["phase_caveat"] and card["phenotype_code"]     # the pairs disagree: the named pair's phenotype, labeled Estimated, with the flag that it could be the other
