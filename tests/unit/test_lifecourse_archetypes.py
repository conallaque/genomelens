# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The four synthetic archetypes behave as their economics require.

SYNTHETIC TEST FIXTURES -- NOT REAL PEOPLE (see tools/demo/lifecourse_archetypes.py).
"""
from __future__ import annotations

from tools.demo import lifecourse_archetypes as A


def test_early_diagnosis_has_value_only_with_an_effect_and_ph_is_lower():
    r = A.early_diagnosis()
    assert r["aft"]["nmb"] > r["ph"]["nmb"] > 0
    assert r["no_effect_nmb"] < 0                       # monitoring costs, no health gain
    cap = {h["horizon"]: h for h in r["aft"]["horizons"]}
    assert cap["5 years"]["net_financial"] < 0           # a payer pays first
    assert r["aft"]["timing"]["time_to_value"].startswith(("10-20", "MULTI-DECADE"))


def test_pgx_option_value_is_bounded_and_not_monetized():
    r = A.pediatric_pgx()
    lo, hi = r["p_any_exposure_bounds"]
    assert lo == 0.07 and abs(hi - 0.11) < 1e-12
    assert r["option_value"] is None and r["current_realized"] == []
    assert r["restricted_at_current_age"] == ["drug_b"]


def test_asymptomatic_finding_ranks_confirmation_first():
    r = A.asymptomatic_finding()
    assert r["ranking"][0]["name"] == "phenotype assay 1"
    assert r["threshold"]["is_cost_effectiveness_result"] is False


def test_adult_onset_in_child_has_no_current_value_and_separate_relatives():
    r = A.adult_onset_in_child()
    assert r["current_value_status"] == "NO_CHANGE_IN_CARE"
    assert r["option_value"]["realized_before_activation"] == 0.0
    assert r["family_ledger"]["added_to_index_nmb"] is False
    assert "aunts_uncles" in r["family_ledger"]["groups_descriptive_only"]
