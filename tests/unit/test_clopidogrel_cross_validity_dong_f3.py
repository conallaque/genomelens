# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""F3 (2026-11-28, review R2): the clopidogrel decision is cross-checked against Dong 2023's scenario of the same comparison, and the miss is recorded.

The engine's `DECISIONS["clopidogrel"]` (genotype-guided escalation against universal clopidogrel, Limdi 2020) gives about +682 USD of net benefit per patient tested at the report's willingness to pay (test
included); Dong 2023's own scenario with every patient on clopidogrel at baseline (Table 1, p. 252, a row its text numbers differently) gives about +11 USD from its printed incremental cost and ICER. The two are
about 63 times apart, and neither establishes the sign: the engine's own note says the randomized trial did not establish the effect, and Dong's probabilistic analysis puts 91% of simulations at low value. The
ledger entry records the miss as found (D-031: nothing is tuned toward the target), states the sign as not established, and the validation record's statement says so in a sentence built from the entry.
Published figures and the engine's own terms only."""
from __future__ import annotations

import dataclasses

import pytest

from econ.audit import outcome_targets as ot
from econ.qualification import validation_record as vr
from econ.totals import modeled_total as mt

ID = "clopidogrel_engine_vs_dong2023_100pct_clopidogrel"
WTP = 118_891.36                                   # the report's willingness to pay (D-038)
ENTRY = next(e for e in ot.load() if e["id"] == ID)


def test_the_entry_is_a_recorded_miss_with_its_source_placed_in_the_paper():
    assert ENTRY["kind"] == "cross_validity" and ENTRY["count_as"] == "cross_checked_against_a_model_by_others"
    assert ENTRY["result"] == ot.MISS and ENTRY["independent"] is True
    assert "PMID 35652783" in ENTRY["source"]["citation"] and "Table 1" in ENTRY["source"]["table"] and "p. 252" in ENTRY["source"]["table"]
    assert "not established" in ENTRY["note"] and "not as negative" in ENTRY["note"]
    assert ENTRY["quantity"]["args"] == {"test_cost": 94.0, "dong_dcost": 229.0, "dong_icer": 99987.0, "dong_year": 2020, "dong_psa_low_value_share": 0.91, "within_factor": 3.0}


def test_the_observed_values_are_the_two_net_benefits_computed_apart_from_the_recomputer():
    """Each side recomputed here by hand from published terms: the engine's per-patient-tested terms (0.010528 QALYs, 446 USD of 2016 dollars with the test) and Dong's printed 229 USD and ICER 99,987."""
    o = ENTRY["observed"]
    engine = WTP * ((6493.0 - 6047.0) / 42_365.0) - 446.0 * mt.price_factor(2016)
    dong = WTP * (229.0 / 99_987.0) - 229.0 * mt.price_factor(2020)
    assert o["engine_net_benefit_per_patient_tested"] == pytest.approx(engine, abs=0.05)            # the engine rounds its restated cost to the cent
    assert o["dong_net_benefit_per_patient_tested"] == pytest.approx(dong, abs=0.01)
    assert round(engine) == 682 and round(dong) == 11
    assert o["ratio_of_the_two"] == pytest.approx(engine / dong, abs=0.1) and o["ratio_of_the_two"] > 3.0
    assert o["same_sign"] is True and o["sign_established"] is False
    assert o["dong_icer_in_the_report_price_year"] == pytest.approx(99_987.0 * mt.price_factor(2020), abs=1.0)
    assert o["dong_icer_in_the_report_price_year"] < WTP                          # Dong's deterministic ICER sits under the willingness to pay, while 91% of its simulations are low value


def test_dongs_printed_figures_agree_with_each_other_so_the_target_is_read_correctly():
    """The source's own arithmetic for the scenario: totals, per-person cost, QALY difference and ICER (Table 1), to the rounding the table prints."""
    cohort, cost_no, cost_yes = 2800, 12_154_473, 12_795_388
    assert round(cost_no / cohort) == 4341 and round(cost_yes / cohort) == 4570
    assert (cost_yes - cost_no) / cohort == pytest.approx(229.0, abs=0.5)
    assert round(0.8636 - 0.8613, 4) == 0.0023
    from_icer = 229.0 / 99_987.0
    assert from_icer == pytest.approx(0.0023, abs=0.00005)                          # the ICER pins the QALY difference inside the rounding of 0.0023


def test_the_recomputer_is_not_vacuous_a_model_that_agrees_passes_and_one_of_the_other_sign_misses(monkeypatch):
    real = mt.DECISIONS["clopidogrel"]
    dong_qaly = 229.0 / 99_987.0
    agreeing = dataclasses.replace(real, dqaly=dong_qaly, dcost_usd=229.0 * mt.price_factor(2020) / mt.price_factor(2016) - 94.0)
    monkeypatch.setitem(mt.DECISIONS, "clopidogrel", agreeing)
    fresh = ot.recompute(ENTRY)
    assert fresh["result"] == ot.PASS and fresh["observed"]["ratio_of_the_two"] == pytest.approx(1.0, abs=0.01)
    opposite = dataclasses.replace(real, dqaly=0.001)                                # 0.001 QALYs for 446 USD: a negative net benefit
    monkeypatch.setitem(mt.DECISIONS, "clopidogrel", opposite)
    fresh = ot.recompute(ENTRY)
    assert fresh["observed"]["same_sign"] is False and fresh["result"] == ot.MISS


def test_the_sign_is_called_established_only_when_nothing_in_either_record_says_otherwise(monkeypatch):
    """The engine's note says 'not established', and Dong's simulations are mostly low value: either alone keeps the sign unestablished."""
    real = mt.DECISIONS["clopidogrel"]
    quiet = dataclasses.replace(real, note=real.note.replace("not established", "settled"))
    monkeypatch.setitem(mt.DECISIONS, "clopidogrel", quiet)
    args = dict(ENTRY["quantity"]["args"])
    assert ot.recompute(ENTRY)["observed"]["sign_established"] is False             # Dong's 91% still says so
    args["dong_psa_low_value_share"] = 0.10
    fresh = ot.clopidogrel_vs_dong_clopidogrel_scenario(ENTRY, **args)
    assert fresh["observed"]["sign_established"] is True


def test_the_validation_record_counts_it_and_says_it_in_a_sentence_built_from_the_entry():
    b = vr.build()
    assert b["counts"]["cross_checked_against_a_model_by_others"] == 2
    o = ENTRY["observed"]
    sentence = ("The clopidogrel escalation model is cross-checked against Dong 2023's scenario of the same comparison and does not agree: "
                f"its net benefit per patient tested is {o['engine_net_benefit_per_patient_tested']:,.0f} USD against {o['dong_net_benefit_per_patient_tested']:,.0f} USD, "
                f"{o['ratio_of_the_two']:.0f} times apart, and the sign of the effect is not established by either model.")
    assert sentence in b["statement"]
    assert "682 USD against 11 USD, 63 times apart" in b["statement"]
    without = vr._clopidogrel_cross_check_sentence([e for e in ot.load() if e["id"] != ID])
    assert without == ""
