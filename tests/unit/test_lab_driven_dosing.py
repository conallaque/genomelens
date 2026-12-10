# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Lab-driven supplement cards dose from the MEASURED value (project policy: a dose change needs a measured effect).

SYNTHETIC LABS, WEIGHTS AND HEIGHTS -- NOT A REAL PERSON.

Pinned here:
- vitamin D: the dose is the BMI-class curve of Ekwaru 2014 (PMID 25372709; observational, Table 4 read as an INCREMENT curve and inverted)
  at the rise still needed to reach 30 ng/mL (Endocrine Society 2011); Heaney 2003 (PMID 12499343) is only the printed cross-check;
- a self-started dose never exceeds the 4,000 IU/day upper limit: the card shows 4,000 and says the rest is clinician-directed;
- without a BMI (no weight, weight without height, underweight) the fixed card stays and says why;
- every dosed card carries `dose_basis` (a string) AND `dose_computation` (data), and the page prints both;
- a personal dose-response is estimated from dated results with stated doses, labeled as an estimate from n points, never defaulting a
  missing dose to zero, and shown beside the model dose;
- serum B12 of 200-300 pg/mL gets a "measure methylmalonic acid" card, not a product;
- the alternate-day iron note is a clinician note scoped to its trial, and never appears on a card an HFE result blocks.
"""
from __future__ import annotations

import json
import math

import pandas as pd
import pytest

from wellness import bloodwork as bw
from wellness import supplement_dashboard as D
from wellness import supplement_safety as safety
from wellness import supplements as S
from wellness import vitamin_d_dosing as V

BMI_NORMAL, BMI_OVERWEIGHT, BMI_OBESE = 24.0, 27.0, 32.0


def _body(bmi):
    return V.body_inputs(None, None, bmi)


def _write(tmp_path, name="labs.json", **content):
    p = tmp_path / name
    p.write_text(json.dumps(content))
    return str(p)


def _labs(tmp_path, **vals):
    return bw.compare_bloodwork(_write(tmp_path, **vals), None, None, {"sex": "male", "age": 40})


def _vd_card(res):
    cards = [c for t in res["tiers"].values() for c in t if c.get("rule_id") == "lab_vitamin_d"]
    assert len(cards) == 1
    return cards[0]


def _stack(tmp_path, weight=None, height=None, **vals):
    return S.build_supplement_stack(bloodwork_result=_labs(tmp_path, **vals), weight_kg=weight, height_cm=height)


# ── the curve: Ekwaru 2014 Table 4 read as an increment curve ────────────────────────────────────────────────────────

def test_the_zero_dose_levels_are_derived_from_the_text_not_tabulated():
    zero = {cls: V.curve(cls)[0][1] for cls in (V.NORMAL, V.OVERWEIGHT, V.OBESE)}
    assert zero == {V.NORMAL: pytest.approx(74.9), V.OVERWEIGHT: pytest.approx(68.5), V.OBESE: pytest.approx(61.4)}
    assert V.curve(V.NORMAL)[0][0] == 0.0 and V.curve(V.NORMAL)[-1] == (15000.0, 163.0)


def test_the_curve_inverts_to_the_dose_and_is_monotone():
    for cls in (V.NORMAL, V.OVERWEIGHT, V.OBESE):
        last = -1.0
        for level in range(62, 135, 6):
            d = V.dose_for_level(cls, float(level))
            assert d is not None and d >= last
            last = d
            if d > 0:
                assert V.level_at(cls, d) == pytest.approx(level)             # round trip
    assert V.dose_for_level(V.NORMAL, 170.0) is None and V.level_at(V.NORMAL, 15001) is None


def test_the_group_average_rows_of_table_4_are_not_used_for_a_deficient_person():
    # Table 4's own "dose for 75 nmol/L" row for normal weight is 28 IU/day (the group-average person starts near 75): wrong for 14 ng/mL
    plan = V.plan(14.0, _body(BMI_NORMAL))
    assert plan["raw_need_iu_per_day"] > 3000


@pytest.mark.parametrize("bmi,cls", [(18.5, V.UNDERWEIGHT), (18.6, V.NORMAL), (25.0, V.NORMAL), (25.1, V.OVERWEIGHT), (30.0, V.OVERWEIGHT), (30.1, V.OBESE)])
def test_bmi_classes_use_ekwarus_own_cut_points(bmi, cls):
    assert V.bmi_class(bmi) == cls


def test_bmi_class_is_decided_on_the_bmi_as_shown_to_one_decimal():
    # 25.04 is shown, and classed, as 25.0 (normal); 25.05+ rounds up
    body = V.body_inputs(weight_kg=72.6, height_cm=170.0)          # 25.12 -> shown 25.1
    assert body["bmi"] == 25.1 and V.bmi_class(body["bmi"]) == V.OVERWEIGHT
    body = V.body_inputs(weight_kg=72.2, height_cm=170.0)          # 24.98 -> shown 25.0
    assert body["bmi"] == 25.0 and V.bmi_class(body["bmi"]) == V.NORMAL


# ── the dose: several levels and builds, hand-derived from Table 4 ───────────────────────────────────────────────────

@pytest.mark.parametrize("level,bmi,raw,shown,capped", [
    (14.0, BMI_NORMAL, 3666.9, 3700, False),
    (14.0, BMI_OVERWEIGHT, 4261.1, 4000, True),
    (14.0, BMI_OBESE, 6067.2, 4000, True),
    (19.0, BMI_NORMAL, 2353.3, 2400, False),
    (19.0, BMI_OVERWEIGHT, 2700.7, 2700, False),
    (19.0, BMI_OBESE, 3670.2, 3700, False),
])
def test_the_dose_for_several_levels_and_builds(level, bmi, raw, shown, capped):
    p = V.plan(level, _body(bmi))
    assert p["computed"] and p["raw_need_iu_per_day"] == pytest.approx(raw, abs=0.1)
    assert p["dose_iu_per_day"] == shown and p["capped"] is capped and p["clinician_directed"] is capped
    assert p["current_dose"] == {"iu_per_day": 0.0, "stated": False}
    assert p["needed_rise_ng_ml"] == pytest.approx(30 - level)


def test_a_heavier_build_needs_more_for_the_same_level():
    raws = [V.plan(19.0, _body(b))["raw_need_iu_per_day"] for b in (BMI_NORMAL, BMI_OVERWEIGHT, BMI_OBESE)]
    assert raws == sorted(raws) and raws[2] / raws[0] > 1.4        # Ekwaru: about 1.5x (overweight) to 2.6x (obese) at the group level


def test_a_lower_level_needs_more():
    assert V.plan(10.0, _body(BMI_NORMAL))["raw_need_iu_per_day"] > V.plan(15.0, _body(BMI_NORMAL))["raw_need_iu_per_day"]


def test_the_increment_is_anchored_at_the_stated_current_dose():
    p = V.plan(19.0, _body(BMI_NORMAL), current_iu=1000)
    assert p["current_dose"] == {"iu_per_day": 1000.0, "stated": True}
    assert p["raw_need_iu_per_day"] == pytest.approx(3732.2, abs=0.1) and p["dose_iu_per_day"] == 3700
    assert p["corroboration"]["iu_per_day"] == 2600                  # 1000 + 27.456 / 0.0175


def test_the_dose_rounds_half_up_to_100_iu():
    assert V._round_iu(3650) == 3700 and V._round_iu(3649.9) == 3600 and V._round_iu(2350) == 2400


def test_heaney_is_the_cross_check_not_the_model():
    p = V.plan(14.0, _body(BMI_NORMAL))
    assert p["corroboration"] == {"method": "heaney2003_linear_slope", "iu_per_day": 2300, "slope_nmol_l_per_mcg_day": 0.70}
    assert p["model"] == "ekwaru2014_bmi_class_curve_inverted" and p["dose_iu_per_day"] == 3700          # the model's dose, not Heaney's
    assert V.plan(19.0, _body(BMI_NORMAL))["corroboration"]["iu_per_day"] == 1600


# ── the upper-limit cap ─────────────────────────────────────────────────────────────────────────────────────────────

def test_a_need_above_the_upper_limit_shows_4000_and_says_the_rest_is_clinician_directed(tmp_path):
    res = _stack(tmp_path, weight=100, height=172, vitamin_d=14)             # BMI 33.8, obese: raw need about 6,000
    card = _vd_card(res)
    assert card["dose"] == "4,000 IU (100 mcg) daily" and card["tier"] == S.TIER_RECOMMENDED
    assert card["dose_computation"]["capped"] is True and card["clinician_directed_remainder"] is True
    assert card["nutrients"] == [{"nutrient": "vitamin_d", "unit": "IU", "low": 4000, "high": 4000}]
    text = " ".join(card["dose_summary"])
    assert "upper limit" in text and "clinician-directed repletion" in text
    assert "4,000 IU/day adult upper limit" in card["dose_basis"] and "PMID 21118827" in card["dose_basis"]


def test_the_cap_is_applied_to_the_raw_need_not_the_rounded_one():
    # raw 3,955.8 rounds to 4,000 and is NOT capped; raw 4,261 is capped
    near = V.plan(12.9, _body(BMI_NORMAL))
    assert 3900 < near["raw_need_iu_per_day"] <= 4000 and near["capped"] is False and near["dose_iu_per_day"] == 4000
    assert V.plan(14.0, _body(BMI_OVERWEIGHT))["capped"] is True
    over = V.plan(12.7, _body(BMI_NORMAL))                    # raw 4,019 rounds to 4,000 but EXCEEDS the limit, so it is capped
    assert 4000 < over["raw_need_iu_per_day"] < 4050 and over["capped"] is True and over["dose_iu_per_day"] == 4000


def test_a_need_beyond_the_tables_reach_is_capped_not_guessed():
    p = V.plan(0.4, _body(BMI_OBESE))
    assert p["beyond_curve"] is True and p["raw_need_iu_per_day"] is None and p["capped"] and p["dose_iu_per_day"] == 4000
    assert "more than the curve reaches" in " ".join(V.summary_lines(p))


def test_a_stated_dose_already_at_the_limit_gives_clinician_directed_repletion_and_no_product(tmp_path):
    p = _write(tmp_path, d3_dose_iu_per_day=5000, vitamin_d=15)
    res = S.build_supplement_stack(bloodwork_result=bw.compare_bloodwork(p, None), weight_kg=70, height_cm=172)
    card = _vd_card(res)
    assert card["tier"] == S.TIER_INDICATED and card["dose"] == "clinician-directed repletion" and card["monthly_cost_usd"] == 0
    assert "product_id" not in card and card["dose_computation"]["dose_iu_per_day"] is None
    assert res["n_supplements"] == 0 and card["dose_basis"].startswith("No dose is computed")


# ── the no-weight fallback ──────────────────────────────────────────────────────────────────────────────────────────

def test_without_weight_the_fixed_card_stays_and_says_why(tmp_path):
    card = _vd_card(_stack(tmp_path, vitamin_d=14))
    assert card["dose"] == "1,500-2,000 IU (37.5-50 mcg) daily" and card["basis_label"] == S.LAB_BASIS_LABEL
    assert card["dose_basis"].startswith("Fixed Endocrine Society 2011 maintenance range") and "NOT computed from your level" in card["dose_basis"]
    assert "neither --weight-kg with --height-cm nor a BMI in the bloodwork file" in card["dose_basis"]
    dc = card["dose_computation"]
    assert dc["computed"] is False and dc["reason_code"] == "no_body_size" and dc["dose_iu_per_day"] is None
    assert any("Dose not computed" in line for line in card["dose_summary"])
    assert "The dose is the fixed guideline range because" in card["reasoning"]


@pytest.mark.parametrize("kw,code", [({"weight": 80}, "weight_or_height_only"), ({"height": 175}, "weight_or_height_only"),
                                     ({"weight": 30, "height": 240}, "implausible_body_size")])
def test_a_weight_without_a_height_is_not_a_bmi(tmp_path, kw, code):
    card = _vd_card(_stack(tmp_path, vitamin_d=14, **kw))
    assert card["dose"] == "1,500-2,000 IU (37.5-50 mcg) daily" and card["dose_computation"]["reason_code"] == code
    if code == "weight_or_height_only":
        assert "needs both --weight-kg and --height-cm" in card["dose_computation"]["reason"]


def test_an_underweight_bmi_keeps_the_fixed_card(tmp_path):
    card = _vd_card(_stack(tmp_path, weight=50, height=175, vitamin_d=14))     # BMI 16.3
    assert card["dose_computation"]["reason_code"] == "underweight" and card["dose"] == "1,500-2,000 IU (37.5-50 mcg) daily"
    assert "279 of its 22,214 visits" in card["dose_computation"]["reason"]


def test_a_bmi_reported_in_the_bloodwork_file_is_used_when_no_weight_is_typed(tmp_path):
    card = _vd_card(_stack(tmp_path, vitamin_d=14, bmi=24.0))
    assert card["dose"] == "3,700 IU (92.5 mcg) daily"
    assert card["dose_computation"]["bmi"] == {"value": 24.0, "class": V.NORMAL, "source": "BMI reported in the bloodwork file"}


def test_typed_weight_and_height_win_over_a_reported_bmi_and_a_disagreement_is_noted():
    body = V.body_inputs(weight_kg=70, height_cm=172, reported_bmi=31.0)
    assert body["source"] == "--weight-kg and --height-cm" and body["bmi"] == 23.7 and "31" in body["note"]
    assert V.body_inputs(weight_kg=70, height_cm=172, reported_bmi=24.0)["note"] is None


def test_a_bmi_reported_out_of_range_is_ignored():
    assert V.body_inputs(reported_bmi=300)["bmi"] is None and V.body_inputs(reported_bmi=float("nan"))["bmi"] is None


def test_a_gene_block_keeps_the_caution_card_without_a_dose(tmp_path):
    (card,) = S.lab_driven(_labs(tmp_path, vitamin_d=14), blocks=[safety.BLOCK_VITAMIN_D], weight_kg=70, height_cm=172)[0]
    assert card["tier"] == S.TIER_CAUTION and card["dose"] == "—"
    assert card["dose_computation"]["computed"] is False and "blocks vitamin D" in card["dose_computation"]["reason"]


def test_the_trigger_is_unchanged_below_20_only(tmp_path):
    assert not any(c.get("rule_id") == "lab_vitamin_d" for t in _stack(tmp_path, weight=70, height=172, vitamin_d=20)["tiers"].values() for c in t)
    assert _vd_card(_stack(tmp_path, weight=70, height=172, vitamin_d=19.9))["dose_computation"]["computed"]


# ── structural: every vitamin D lab card carries the basis and the computation ───────────────────────────────────────

def test_every_dosed_card_names_its_sources_and_inputs(tmp_path):
    card = _vd_card(_stack(tmp_path, weight=70, height=172, vitamin_d=14))
    assert card["dose"] == "3,700 IU (92.5 mcg) daily" and card["basis_label"] == S.LAB_COMPUTED_BASIS_LABEL
    basis = card["dose_basis"]
    for needle in ("25372709", "Ekwaru 2014", "observational", "12499343", "Heaney 2003", "abstract only", "21646368", "21118827",
                   "14 ng/mL", "BMI 23.7", "normal weight", "--weight-kg and --height-cm", "30 ng/mL", "assumed current dose of zero",
                   "4,000 IU/day", "re-measure after about 3 months", "20-25 nmol/L per 1,000 IU", "may overshoot", "97.5%"):
        assert needle in basis, needle
    dc = card["dose_computation"]
    assert dc["computed"] is True and dc["measured"]["value"] == 14.0 and dc["target"]["value"] == 30.0 and dc["bmi"]["class"] == V.NORMAL
    assert {s["pmid"] for s in dc["sources"]} == {"25372709", "12499343", "21646368", "21118827"}
    assert dc["sources"][0]["design"].startswith("observational") and "not a trial" in dc["sources"][0]["design"]
    assert dc["upper_limit_iu_per_day"] == 4000 and dc["rounding"] == "nearest 100 IU/day"
    assert card["dose_summary"] and card["dose_basis_short"].startswith("computed from your 25(OH)D")


def test_a_stated_current_dose_is_named_in_the_basis(tmp_path):
    p = _write(tmp_path, d3_dose_iu_per_day=1000, vitamin_d=19)
    card = _vd_card(S.build_supplement_stack(bloodwork_result=bw.compare_bloodwork(p, None), weight_kg=70, height_cm=172))
    assert "your stated current dose of 1,000 IU/day" in card["dose_basis"] and card["dose"] == "3,700 IU (92.5 mcg) daily"


def test_no_lab_vitamin_d_card_lacks_a_basis_whatever_the_inputs(tmp_path):
    for kw in ({}, {"weight": 70, "height": 172}, {"weight": 100, "height": 172}, {"weight": 80}, {"weight": 50, "height": 175}):
        card = _vd_card(_stack(tmp_path, vitamin_d=14, **kw))
        assert isinstance(card["dose_basis"], str) and len(card["dose_basis"]) > 60
        assert isinstance(card["dose_computation"], dict) and isinstance(card["dose_computation"]["computed"], bool)
        assert card["dose_summary"]


def test_a_computed_dose_is_priced_as_whole_units_at_that_dose(tmp_path):
    fixed = _vd_card(_stack(tmp_path, vitamin_d=14))
    dosed = _vd_card(_stack(tmp_path, weight=70, height=172, vitamin_d=14))
    assert "at the catalog dose" in fixed["cost_basis"]
    assert "computed dose of 3,700 IU/day" in dosed["cost_basis"] and dosed["monthly_cost_usd"] > fixed["monthly_cost_usd"]
    assert dosed["general_population_evidence"]["summary"] == S.COMPUTED_DOSE_EVIDENCE_SUMMARY
    assert "catalog dose matches" in fixed["general_population_evidence"]["summary"]


def test_the_run_log_line_has_states_and_a_source_but_never_a_value(tmp_path):
    line = S.dosing_summary(_stack(tmp_path, weight=70.5, height=172.5, vitamin_d=14.25))
    assert line == "computed from the measured 25(OH)D and BMI (BMI from --weight-kg and --height-cm)"
    capped = S.dosing_summary(_stack(tmp_path, weight=100, height=172, vitamin_d=14))
    assert capped.endswith("capped at the upper limit, the rest clinician-directed")
    fixed = S.dosing_summary(_stack(tmp_path, weight=50, height=175, vitamin_d=14))
    assert fixed == "fixed range, not computed (underweight)" and not any(ch.isdigit() for ch in fixed)
    assert S.dosing_summary(_stack(tmp_path, ldl=100)) == ""


# ── the personal dose-response (N-of-1) ─────────────────────────────────────────────────────────────────────────────

def _pts(*triples):
    return [{"date": d, "value": v, "dose_iu_per_day": dose} for d, v, dose in triples]


def test_two_points_give_an_exact_line_labelled_as_an_estimate_from_two_points():
    pr = V.personal_response(_pts(("2025-01-10", 15.0, 1000), ("2025-04-10", 25.0, 2000)))
    assert pr["status"] == "estimated" and pr["n_points"] == 2
    assert pr["slope_ng_ml_per_100_iu"] == 1.0 and pr["level_at_zero_dose_ng_ml"] == 5.0 and pr["ci95_ng_ml_per_100_iu"] is None
    assert pr["dose_for_target_iu_per_day"] == 2500 and pr["extrapolated"] is True
    assert pr["trial_slope_ng_ml_per_100_iu"] == pytest.approx(0.701, abs=0.001)
    assert pr["label"] == "Personal estimate from 2 dated 25(OH)D result(s) with a stated dose; not a trial result"
    assert "an estimate from 2 points" in pr["text"] and "no interval can be given" in pr["text"] and "against 0.70 in Heaney 2003" in pr["text"]


def test_three_points_give_an_interval():
    pr = V.personal_response(_pts(("2025-01-10", 15, 0), ("2025-04-10", 23, 1000), ("2025-08-10", 33, 2000)))
    assert pr["slope_ng_ml_per_100_iu"] == pytest.approx(0.9) and pr["level_at_zero_dose_ng_ml"] == pytest.approx(14.7, abs=0.05)
    lo, hi = pr["ci95_ng_ml_per_100_iu"]
    assert lo == pytest.approx(0.167, abs=0.002) and hi == pytest.approx(1.633, abs=0.002)        # t(0.975, 1 df) = 12.706
    assert pr["dose_for_target_iu_per_day"] == 1700 and pr["extrapolated"] is False and "inside the doses in your points" in pr["text"]
    assert "an estimate from 3 points" in pr["text"] and "95% interval" in pr["text"]


def test_the_estimate_needs_two_dated_results_that_each_state_a_dose():
    assert V.personal_response(None)["status"] == "not_estimable" and V.personal_response([])["text"] == ""
    one = V.personal_response(_pts(("2025-01-10", 15, 1000)))
    assert one["status"] == "not_estimable" and "found 1" in one["text"]
    # a point with no dose, no value, or no real date is not used, and a missing dose is NEVER filled in as zero
    messy = [{"date": "2025-01-10", "value": 15, "dose_iu_per_day": 1000}, {"date": "2025-04-10", "value": 25},
             {"date": "spring", "value": 20, "dose_iu_per_day": 2000}, {"date": "2025-06-10", "value": None, "dose_iu_per_day": 2000}]
    assert V.personal_response(messy)["n_points"] == 1


def test_equal_doses_cannot_give_a_dose_response():
    pr = V.personal_response(_pts(("2025-01-10", 15, 2000), ("2025-04-10", 25, 2000)))
    assert pr["status"] == "not_estimable" and "every stated dose is the same" in pr["reason"]


def test_a_level_that_does_not_rise_with_dose_is_reported_and_not_used():
    pr = V.personal_response(_pts(("2025-01-10", 20, 0), ("2025-04-10", 18, 1000)))
    assert pr["status"] == "no_rise" and "dose_for_target_iu_per_day" not in pr and "did not rise with dose" in pr["text"]


def test_a_fit_that_puts_the_unsupplemented_level_below_zero_is_not_used():
    pr = V.personal_response(_pts(("2025-01-10", 10, 1000), ("2025-04-10", 40, 2000)))
    assert pr["status"] == "implausible_fit" and "below zero" in pr["text"] and "dose_for_target_iu_per_day" not in pr


def _history_file(tmp_path, **top):
    return _write(tmp_path, sex="F", age=41, history=[
        {"date": "2025-01-10", "vitamin_d": 15, "d3_dose_iu_per_day": 1000},
        {"date": "2025-04-10", "vitamin_d": 18, "d3_dose_iu_per_day": 2000}], **top)


def test_the_personal_estimate_travels_from_the_file_to_the_card_beside_the_model_dose(tmp_path):
    br = bw.compare_bloodwork(_history_file(tmp_path), None)
    ctx = br["clinical"]["dosing_context"]["vitamin_d"]
    assert ctx["current_dose_iu_per_day"] == 2000 and [p["value"] for p in ctx["points"]] == [15.0, 18.0]
    card = _vd_card(S.build_supplement_stack(bloodwork_result=br, weight_kg=70, height_cm=172))
    assert card["dose_computation"]["current_dose"] == {"iu_per_day": 2000.0, "stated": True}
    pr = card["dose_computation"]["personal_response"]
    assert pr["status"] == "estimated" and pr["n_points"] == 2 and pr["slope_ng_ml_per_100_iu"] == pytest.approx(0.3)
    assert pr["dose_for_target_iu_per_day"] == 6000 and pr["extrapolated"] is True
    assert any("an estimate from 2 points" in line for line in card["dose_summary"])
    # beside, never replacing: the card's dose is still the model's (here capped), not the personal 6,000 IU
    assert card["dose"] == "4,000 IU (100 mcg) daily" and card["dose_computation"]["model"] == "ekwaru2014_bmi_class_curve_inverted"


def test_the_personal_estimate_is_shown_even_when_the_dose_itself_is_not_computed(tmp_path):
    card = _vd_card(S.build_supplement_stack(bloodwork_result=bw.compare_bloodwork(_history_file(tmp_path), None)))
    assert card["dose"] == "1,500-2,000 IU (37.5-50 mcg) daily" and card["dose_computation"]["computed"] is False
    assert any("an estimate from 2 points" in line for line in card["dose_summary"])


def test_a_history_entry_without_its_own_dose_is_not_given_the_top_level_one(tmp_path):
    p = _write(tmp_path, d3_dose_iu_per_day=3000, history=[
        {"date": "2025-01-10", "vitamin_d": 15, "d3_dose_iu_per_day": 1000}, {"date": "2025-04-10", "vitamin_d": 18}])
    ctx = bw.compare_bloodwork(p, None)["clinical"]["dosing_context"]["vitamin_d"]
    assert len(ctx["points"]) == 1 and ctx["n_results_without_dose"] == 1
    assert ctx["current_dose_iu_per_day"] == 3000                    # the latest entry states none, so the top-level current dose is it


def test_declared_units_are_applied_to_each_history_entry(tmp_path):
    p = _write(tmp_path, units={"vitamin_d": "nmol/L"}, history=[
        {"date": "2025-01-10", "vitamin_d": 37.4, "d3_dose_iu_per_day": 0}, {"date": "2025-04-10", "vitamin_d": 49.9, "d3_dose_iu_per_day": 1000}])
    br = bw.compare_bloodwork(p, None)
    pts = br["clinical"]["dosing_context"]["vitamin_d"]["points"]
    assert [round(x["value"], 1) for x in pts] == [15.0, 20.0]
    marker = next(m for sy in br["clinical"]["systems"] for m in sy["markers"] if m["id"] == "vitamin_d")
    assert marker["value"] == pytest.approx(20.0, abs=0.01) and marker["unit"] == "ng/mL"      # the current panel is converted too


def test_the_dose_key_is_context_not_a_lab(tmp_path):
    br = bw.compare_bloodwork(_history_file(tmp_path, d3_dose_iu_per_day=2000), None)
    assert not [k for k in br["clinical"]["unrecognized"] if "d3" in k or "dose" in k]
    flat = _write(tmp_path, "flat.json", vitamin_d=14, d3_dose_iu_per_day=2000)
    assert bw.load_bloodwork(flat) == {"vitamin_d": 14.0}             # never read as 25(OH)D, never a lab
    marker = next(m for sy in bw.compare_bloodwork(flat, None)["clinical"]["systems"] for m in sy["markers"] if m["id"] == "vitamin_d")
    assert marker["value"] == 14.0


def test_vitamin_d_joins_the_trajectory(tmp_path):
    tr = bw.compare_bloodwork(_history_file(tmp_path), None)["clinical"]["trajectory"]
    m = next(x for x in tr["metrics"] if x["key"] == "vitamin_d")
    assert m["first"] == 15 and m["last"] == 18 and m["improving"] and m["label"] == "25(OH)D"


def test_a_history_file_is_ingested_through_the_pipelines_door_too(tmp_path):
    """The pipeline hands compare_bloodwork an ingestion object, not a path; the history must survive that door (it used to be dropped)."""
    from core.bloodwork_ingest import ingest_bloodwork
    ing = ingest_bloodwork(_history_file(tmp_path))
    assert ing.labs()["vitamin_d"] == 18.0                          # the latest dated entry is the current panel
    br = bw.compare_bloodwork(ing, None, None, {"sex": "F", "age": 41})
    assert br["clinical"]["dosing_context"]["vitamin_d"]["current_dose_iu_per_day"] == 2000
    card = _vd_card(S.build_supplement_stack(bloodwork_result=br, weight_kg=60, height_cm=165))
    assert card["dose_computation"]["computed"] and card["dose_computation"]["personal_response"]["n_points"] == 2


def test_load_bloodwork_gives_the_latest_entry_of_a_history_file(tmp_path):
    assert bw.load_bloodwork(_history_file(tmp_path))["vitamin_d"] == 18.0


# ── B12: the 200-300 pg/mL band ─────────────────────────────────────────────────────────────────────────────────────

def _b12(tmp_path, v, **kw):
    return S.build_supplement_stack(bloodwork_result=_labs(tmp_path, vitamin_b12=v), **kw)


def test_below_200_is_still_a_product(tmp_path):
    res = _b12(tmp_path, 199.9)
    card = next(c for t in res["tiers"].values() for c in t if c.get("rule_id") == "lab_vitamin_b12")
    assert card["tier"] == S.TIER_RECOMMENDED and card["dose"] == "1,000 mcg daily by mouth" and res["n_supplements"] == 1


@pytest.mark.parametrize("v", [200.0, 250.0, 300.0])
def test_200_to_300_asks_for_methylmalonic_acid_instead_of_a_product(tmp_path, v):
    res = _b12(tmp_path, v)
    (card,) = [c for t in res["tiers"].values() for c in t if c.get("rule_id") == "lab_vitamin_b12_borderline"]
    assert card["tier"] == S.TIER_INDICATED and "methylmalonic acid (MMA)" in card["name"] and card["monthly_cost_usd"] == 0
    assert card["dose"] == "none until methylmalonic acid (MMA) is measured" and card["decision"] == "measure_before_product"
    assert card["evidence_tier"] == "measured_borderline" and card["measured"] == {"value": v, "unit": "pg/mL"}
    assert res["n_supplements"] == 0 and not any(c.get("rule_id") == "lab_vitamin_b12" for t in res["tiers"].values() for c in t)
    row = next(s for s in res["lab_status"] if s["marker"] == "vitamin_b12")
    assert row["state"] == "borderline" and row["band"] == [200.0, 300.0]
    text = card["reasoning"]
    assert "NICE NG239" in text and "180 to 350 ng/L" in text and "1.3.12" in text and "1.3.8" in text and "GenomeLens's choice" in text
    assert {s.get("pmid") for s in card["sources"]} >= {"28925645", "24942828"} and any("nice.org.uk/guidance/ng239" in s.get("url", "") for s in card["sources"])


def test_just_above_300_is_not_deficient_and_has_no_card(tmp_path):
    res = _b12(tmp_path, 300.1)
    assert not any(c.get("rule_id", "").startswith("lab_vitamin_b12") for t in res["tiers"].values() for c in t)
    assert next(s for s in res["lab_status"] if s["marker"] == "vitamin_b12")["state"] == "not_deficient"


def test_the_borderline_card_replaces_the_genotype_b12_product(tmp_path):
    snps = pd.DataFrame({"genotype": {"rs602662": "GG", "rs1801198": "GG"}})
    without = S.build_supplement_stack(snps_df=snps)
    assert any(r.get("product_id") == "methylcobalamin_b12" for t in S.POSITIVE_TIERS for r in without["tiers"][t])
    res = S.build_supplement_stack(snps_df=snps, bloodwork_result=_labs(tmp_path, vitamin_b12=250))
    assert not any(r.get("product_id") == "methylcobalamin_b12" for t in S.POSITIVE_TIERS for r in res["tiers"][t])
    assert any(r["product_id"] == "methylcobalamin_b12" and "methylmalonic" in r["superseded_by"] for r in res["superseded_by_labs"])
    row = next(r for r in res["genetic_suggestions"] if r["rule_id"] == "b12")
    assert "in the 200-300 band" in row["lab_result"] and "methylmalonic acid (MMA)" in row["lab_result"]


def test_the_borderline_state_is_worded_on_every_page(tmp_path):
    res = _b12(tmp_path, 250)
    full, classic = D.render_dashboard_html(res), S.render_classic_html(res)
    for html in (full, classic):
        assert "in the 200-300 band; measure methylmalonic acid (MMA) before any product" in html
        assert "250 pg/mL: not deficient" not in html
    assert "Borderline" in full and "Measured, borderline" in full


# ── iron: a clinician note, only from a verified trial, scoped to it ─────────────────────────────────────────────────

def test_low_ferritin_carries_the_alternate_day_note_scoped_to_its_trial(tmp_path):
    (card,) = S.lab_driven(_labs(tmp_path, ferritin=18))[0]
    note = card["clinician_note"]
    assert card["tier"] == S.TIER_INDICATED and card["dose"] == "set by a clinician" and "Clinician note:" in card["reasoning"]
    for needle in ("19 women with iron-deficiency anemia", "40-50% higher", "absorption, not hemoglobin", "long-term trials", "not a dose to start alone"):
        assert needle in note["text"], needle
    assert any(s.get("pmid") == "31413088" for s in card["sources"]) and any(s.get("pmid") == "25946282" for s in card["sources"])


def test_a_blocked_iron_card_shows_no_iron_dosing_note(tmp_path):
    (card,) = S.lab_driven(_labs(tmp_path, ferritin=18), blocks=["iron"])[0]
    assert card["tier"] == S.TIER_CAUTION and "clinician_note" not in card
    assert "alternate" not in card["reasoning"].lower() and "Clinician note" not in card["reasoning"]
    assert not any(s.get("pmid") == "31413088" for s in card["sources"])
    assert "alternate" not in S.LAB_RULES["ferritin"]["dose_note"].lower()          # kept out of dose_note, which a blocked card prints


# ── the three pages show the computed dose and its basis ─────────────────────────────────────────────────────────────

def _dosed_result(tmp_path):
    return S.build_supplement_stack(bloodwork_result=bw.compare_bloodwork(_history_file(tmp_path), None), weight_kg=70, height_cm=172)


def test_the_dashboard_prints_the_dose_the_basis_and_the_working_on_the_card(tmp_path):
    res = _dosed_result(tmp_path)
    html = D.render_dashboard_html(res)
    assert "4,000 IU (100 mcg) daily" in html and "Dose basis" in html and "How the dose was computed" in html
    for needle in ("PMID 25372709", "Ekwaru 2014", "observational", "PMID 12499343", "Computed need: about", "Cross-check (Heaney 2003 straight line)",
                   "an estimate from 2 points", "Current vitamin D dose: 2,000 IU/day (stated)"):
        assert needle in html, needle


def test_the_report_section_prints_a_short_dose_basis(tmp_path):
    html = D.render_report_section(_dosed_result(tmp_path))
    assert "4,000 IU (100 mcg) daily" in html and "Dose basis: computed from your 25(OH)D of 18 ng/mL" in html and "PMID 25372709" in html


def test_the_classic_page_prints_the_working_too(tmp_path):
    html = S.render_classic_html(_dosed_result(tmp_path))
    assert "How the dose was computed" in html and "Dose basis: Computed from your measured 25(OH)D" in html


def test_a_fixed_card_page_says_it_was_not_computed(tmp_path):
    res = S.build_supplement_stack(bloodwork_result=_labs(tmp_path, vitamin_d=14))
    html = D.render_dashboard_html(res)
    assert "Fixed Endocrine Society 2011 maintenance range" in html and "Dose not computed" in html and "NOT computed from your level" in html


def test_the_clinician_directed_vitamin_d_card_renders_its_working(tmp_path):
    p = _write(tmp_path, d3_dose_iu_per_day=5000, vitamin_d=15)
    res = S.build_supplement_stack(bloodwork_result=bw.compare_bloodwork(p, None), weight_kg=70, height_cm=172)
    html = D.render_dashboard_html(res)
    assert "clinician-directed repletion" in html and "How the dose was computed" in html


# ── the inputs: CLI, pipeline helper, the cloud gate ────────────────────────────────────────────────────────────────

def test_the_cli_takes_weight_and_height_with_bounds():
    import cli
    parser = cli.build_parser()
    a = parser.parse_args(["x.txt", "--weight-kg", "70.5", "--height-cm", "172"])
    assert (a.weight_kg, a.height_cm) == (70.5, 172.0)
    b = parser.parse_args(["x.txt"])
    assert (b.weight_kg, b.height_cm) == (None, None)
    for bad in (["--weight-kg", "5"], ["--weight-kg", "401"], ["--height-cm", "99"], ["--height-cm", "251"], ["--weight-kg", "nan"], ["--height-cm", "abc"]):
        with pytest.raises(SystemExit):
            parser.parse_args(["x.txt"] + bad)


def test_the_pipeline_helper_reads_both_values_and_only_those():
    import argparse

    import pipeline
    assert pipeline.stated_body_size(argparse.Namespace(weight_kg=70.5, height_cm=172.0)) == (70.5, 172.0)
    assert pipeline.stated_body_size(argparse.Namespace(weight_kg=None, height_cm=172.0)) == (None, 172.0)
    assert pipeline.stated_body_size(argparse.Namespace(weight_kg=70.5)) == (70.5, None)
    assert pipeline.stated_body_size(argparse.Namespace()) == (None, None)
    assert pipeline.stated_body_size(argparse.Namespace(weight_kg="junk", height_cm="172")) == (None, 172.0)


def test_the_pipeline_passes_the_helpers_values_to_the_stack_and_never_logs_them():
    import inspect

    import pipeline
    # The run's code: run_pipeline is a loop over its stage functions, in run order.
    src = "".join(inspect.getsource(stage) for stage in pipeline._STAGES)
    assert "_stated_w, _stated_h = stated_body_size(args)" in src
    assert "weight_kg=_stated_w" in src and "height_cm=_stated_h" in src
    log_lines = [ln for ln in src.splitlines() if "log(" in ln and ("weight" in ln.lower() or "height" in ln.lower() or "bmi" in ln.lower())]
    assert not log_lines, log_lines


def test_typed_body_size_is_personal_context_the_cloud_gate_refuses():
    from core import public_allowlist as PA
    files, deny = PA.inputs_from_args({"dna_file": "g.vcf", "weight_kg": 70.0, "height_cm": 172.0})
    assert len(deny) == 2 and all("personal health context" in d for d in deny)
    assert PA.inputs_from_args({"dna_file": "g.vcf", "weight_kg": None, "height_cm": None})[1] == []


def test_the_dosing_module_numbers_are_the_papers():
    assert V.NMOL_PER_NG == 2.496 and V.TARGET_NG_ML == 30.0 and V.UPPER_LIMIT_IU == 4000
    assert V.HEANEY_NMOL_PER_MCG == 0.70 and V.IU_PER_MCG == 40.0
    assert V._TABLE4[V.NORMAL][2000] == 99 and V._TABLE4[V.OVERWEIGHT][4000] == 107 and V._TABLE4[V.OBESE][10000] == 121
    assert V._RATE_0_TO_1000 == {V.NORMAL: 13.1, V.OVERWEIGHT: 11.5, V.OBESE: 8.6}
    assert math.isclose(V.NMOL_PER_NG, bw._SI_TO_US["vitamin_d"][1] ** -1, rel_tol=1e-3)        # the same factor the bloodwork loader uses


# ── page wording stays true now that one lab dose is computed ────────────────────────────────────────────────────────

def test_a_capped_card_sits_at_the_upper_limit_and_the_limit_section_says_near_not_over(tmp_path):
    res = _stack(tmp_path, weight=100, height=172, vitamin_d=14)
    row = next(u for u in res["intelligence"]["upper_limits"] if u["nutrient"] == "vitamin_d")
    assert row["stack_high"] == 4000 and row["ul"] == 4000 and row["status"] == "near"
    assert "food too" in row["note"]


def test_a_computed_card_does_not_claim_a_guideline_dose_or_an_unqualified_grade(tmp_path):
    res = _stack(tmp_path, weight=70, height=172, vitamin_d=14)
    card = _vd_card(res)
    gp = card["general_population_evidence"]
    assert gp["grade"] == "A" and gp["summary"].startswith("Grade A is for treating a measured deficiency; here the DOSE is model-computed")
    for page in (D.render_dashboard_html(res), S.render_classic_html(res)):
        assert "guideline-dosed" not in page
    assert "or, for vitamin D, computed from your level and BMI" in D.render_dashboard_html(res)
    assert "guideline-dosed" not in res["notes"] and "computed from your level and BMI" in res["notes"]
    assert "guideline-dosed" not in next(b for b in bw._BIOMARKERS if b["id"] == "vitamin_d")["low_action"]
