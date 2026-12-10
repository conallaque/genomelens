# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""UGT1A1 read at every CPIC defining position (ledger E-830, 2026-12-04; Lane E's E-733). SYNTHETIC gVCFs written from CPIC's definitions (`tests/unit/_pgx_definition_fixtures.py`); no real person.

E-830. The card scored UGT1A1 from the *80 tag alone and named no diplotype, so a carrier of *6 (rs4148323), *27 or a TA-repeat change that the tag does not mark read as normal where CPIC's table says
intermediate: 3 of 41 development-set phenotypes were wrong and none had a diplotype. The card now takes the diplotype and CPIC's phenotype from CPIC's definitions read at every position, including
the TA repeat (DRAGEN writes the extra TA as an insertion, left-aligned).
"""
from __future__ import annotations

import pytest

from pgx import core
from pgx import definition_calls as C

pytest.importorskip("pysam")


def _reader(tmp_path, a, b):
    from tests.unit._pgx_definition_fixtures import synthetic_reader
    return synthetic_reader(tmp_path, "UGT1A1", a, b, f"u_{a}_{b}".replace("*", "s").replace("+", "p"))


def _card(tmp_path, a, b, scored="NM"):
    from core import evidence
    evidence.set_active_reader(_reader(tmp_path, a, b))
    try:
        return C.card_fields("UGT1A1", core.GENES["UGT1A1"], {"phenotype": "scored", "phenotype_code": scored})
    finally:
        evidence.set_active_reader(None)


@pytest.mark.parametrize(("a", "b", "result"), [
    ("*1", "*1", "Normal Metabolizer"), ("*80+*28", "*80+*28", "Poor Metabolizer"), ("*6", "*80+*28", "Poor Metabolizer"), ("*1", "*6", "Intermediate Metabolizer"),
    ("*1", "*27", "Intermediate Metabolizer"), ("*1", "*37", "Intermediate Metabolizer"), ("*1", "*36", "Normal Metabolizer"), ("*80", "*80", "Indeterminate"),
    ("*80+*28", "*80+*37", "Poor Metabolizer"),
])
def test_the_diplotype_is_named_and_cpics_result_is_the_tables_own(tmp_path, a, b, result):
    got = C.call_gene("UGT1A1", None, _reader(tmp_path, a, b))
    assert got["diplotype"] == f"{a}/{b}" and got["cpic_results"] == [result], got
    assert got["alleles_not_read"] == [], got


def test_a_carrier_the_scored_panel_called_normal_is_no_longer_normal(tmp_path):
    for a, b, code in (("*1", "*6", "IM"), ("*1", "*27", "IM"), ("*1", "*37", "IM"), ("*6", "*80+*28", "PM")):
        card = _card(tmp_path, a, b)
        assert card["cpic_diplotype"] == f"{a}/{b}" and card["phenotype_code"] == code, (a, b, card)


def test_the_extra_ta_is_read_from_the_inserted_sequence(tmp_path):
    reader = _reader(tmp_path, "*80+*28", "*80+*28")
    assert any(len(r.alts[0]) > len(r.ref) and 233760200 < r.pos < 233760260 for r in reader._vf.fetch("chr2", 233760200, 233760260))


def test_the_tag_and_the_repeat_change_that_fit_cis_or_trans_are_listed_with_each_phenotype_and_none_is_picked(tmp_path):
    # one change at the *80 tag and one at the TA repeat fit *1/*80+*28 (both on one copy) and *28/*80 (one on each copy); DRAGEN writes both as unphased 0/1, so nothing here phases them
    card = _card(tmp_path, "*1", "*80+*28", scored="IM")
    assert card["alternatives"] == ["*1/*80+*28", "*28/*80"], card
    assert card["alternatives_phenotypes"] == {"*1/*80+*28": "Intermediate Metabolizer", "*28/*80": "Indeterminate"}
    assert "nothing in this file tells them apart" in card["phase_caveat"]
    # E-905: the phased panel puts *80 with TA(8) on nearly every chromosome that carries either, so the cis pair is named, labeled Estimated, with the other phenotype flagged and both pairs still listed
    assert card["diplotype_estimated"] is True and card["cpic_diplotype"] == "*1/*80+*28" and "Most likely phase (estimated from phased population haplotypes)" in card["phase_caveat"]
    assert card["phenotype_estimated"] is True and "confirm with a targeted test" in card["phase_caveat"]


def test_an_indeterminate_pair_is_stated_as_cpic_states_it(tmp_path):
    card = _card(tmp_path, "*80", "*80")
    assert card["cpic_diplotype"] == "*80/*80" and card["phenotype"] == "Indeterminate" and card["phenotype_code"] == "IND" and card["indeterminate"] is True, card
