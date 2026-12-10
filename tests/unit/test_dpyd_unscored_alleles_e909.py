# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""DPYD: alleles CPIC's definitions read that the card does not score lower its activity score, and a phase that cannot change the phenotype is named (ledger E-909, 2026-12-05). SYNTHETIC genomes.

HG01631-type genomes carry c.295_298delTCAT (*7, CPIC activity 0) beside a normal-function variant: the card's scored panel cannot see the deletion, so it said Normal Metabolizer where CPIC's table says Intermediate. The adjustment can only lower
the score (never a false normal), uses CPIC's activity values, leaves alleles with no activity value alone, and states what it added. Recommendation strings are untouched (pinned in test_dpyd_c557_scoring_e908.py).
"""
from __future__ import annotations

import pytest

from core import evidence
from pgx import core
from pgx import definition_calls as C

pytest.importorskip("pysam")


def _card(tmp_path, a, b, score=2.0, label="Normal Metabolizer (NM)"):
    from tests.unit._pgx_definition_fixtures import synthetic_reader
    evidence.set_active_reader(synthetic_reader(tmp_path, "DPYD", a, b, "".join(ch for ch in f"d{a}{b}" if ch.isalnum())[:40]))
    C.set_ancestry("EUR")
    try:
        return C.card_fields("DPYD", core._dpyd_gene_def(), {"phenotype": label, "phenotype_code": "NM", "activity_score": score})
    finally:
        evidence.set_active_reader(None)
        C._ANCESTRY.update(set=False, superpopulation=None)


def test_a_het_star7_deletion_beside_a_normal_variant_lowers_the_score_to_intermediate(tmp_path):
    got = _card(tmp_path, "c.295_298delTCAT (*7)", "c.1627A>G (*5)")
    assert got["activity_score"] == 1.0 and got["phenotype_code"] == "IM" and got["phenotype"].startswith("Intermediate")
    assert got["phenotype_adjusted"]["alleles"] == ["c.295_298delTCAT (*7)"] and got["phenotype_adjusted"]["from"] == 2.0


def test_nothing_changes_for_a_genome_with_no_unscored_allele_of_lower_function(tmp_path):
    got = _card(tmp_path, "c.1627A>G (*5)", "Reference")
    assert "phenotype_adjusted" not in got and "activity_score" not in got


def test_an_allele_the_panel_already_scores_is_not_counted_twice(tmp_path):
    got = _card(tmp_path, "c.2846A>T", "Reference", score=1.5, label="Intermediate Metabolizer (IM)")
    assert "phenotype_adjusted" not in got


def test_a_phase_that_cannot_change_the_phenotype_is_named_and_labeled(tmp_path):
    got = _card(tmp_path, "c.85T>C (*9A)", "c.1627A>G (*5)")                # about 70 percent to 30 percent, but the DPYD score does not depend on which copy carries which
    assert got["diplotype_estimated"] is True and got["cpic_diplotype"] == got["estimated_pair"]["pair"]
    assert got["estimated_pair"]["statement"].startswith("Estimated,") and "same phenotype either way" in got["estimated_pair"]["statement"] and len(got["alternatives"]) == 2


def test_c61_has_no_published_frequency_but_cpic_gives_it_no_function_and_it_lowers_the_score(tmp_path):
    """E-910: c.61C>T is absent from CPIC's frequency table (no frequency is published) yet CPIC lists it as a no-function allele; the activity values come from CPIC's whole allele table."""
    from pgx import definition_calls as D
    assert D._dpyd_function()["c.61C>T"] == {"function": "No function", "activity": "0.0"}
    got = _card(tmp_path, "c.61C>T + c.85T>C (*9A)", "c.1371C>T")
    assert got["activity_score"] == 1.0 and got["phenotype_code"] == "IM" and got["phenotype_adjusted"]["alleles"] == ["c.61C>T"]
