# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""HLA-B*58:01 and allopurinol: the ancestry strata, the gate and the per-carrier value (route 02, lane B, B13, 2026-11-24).

The inputs are Jutkowitz et al. 2017 (PMID 27916277), Tables 1 and 2, as printed. What the paper does not print (the number of patients switched to febuxostat and the cost of the
switch) is derived, and these tests pin the derivation and its internal check: the drug cost of switching one carrier comes out the same in all three groups although the inputs
differ twelvefold. Synthetic inputs only; no genome is read.

THE DRUG PRICE (2026-11-25, the coordinator's call under the standing delegation, from the project's price order: a US price first, a converted foreign price second, a labeled default last).
The base case prices the switch at today's US generic prices (CMS NADAC, 2026-11-18) over the time on febuxostat the tables imply; the paper's own 2016 brand prices ride on every row as the
labeled scenario `scenario_brand_febuxostat`. Before, the base case was the brand price and the generic price the scenario.
"""
from __future__ import annotations

import inspect

import pandas as pd
import pytest

import econ.health_economics as he
from core.person_attribute import (
    AttributeProvenance,
    PersonAttribute,
    model_default,
    observed,
    unknown,
)
from econ.comparator_admissibility import CHECKS, Admissibility, audit, classify
from econ.external_cea import EXTERNAL_CEAS
from econ.parameters import currency as cur
from econ.parameters.params import value as param_value
from econ.pathway import economic_refusal
from econ.pathways.pgx import hla_b5801_strata as H

EMPTY = pd.DataFrame(columns=["rsid", "chromosome", "position", "genotype"])
HLA = {"carrier_alleles": ["HLA-B*58:01"]}
PERSON = {"age": 55.0, "sex": "male"}
LAMBDA = param_value("wtp_per_qaly")
#: the labels `pipeline.common._resolve_ancestry` can return as an observation
PIPELINE_LABELS = ("Ashkenazi", "African", "East Asian", "South Asian", "Hispanic", "Mediterranean", "European")


def anc(label: str) -> PersonAttribute:
    return observed("ancestry", label, "matched in the ancestry result")


# ── the table is the paper's ───────────────────────────────────────────────

@pytest.mark.parametrize("sid, freq, prob, neg, inc, gain, icer", [
    ("white_hispanic", 0.007, 0.00026, 0.00004, 189.0, 0.0010, 183_720.0),
    ("african_american", 0.038, 0.00136, 0.00022, 454.0, 0.0054, 83_450.0),
    ("asian", 0.074, 0.00298, 0.00050, 750.0, 0.0117, 64_190.0),
])
def test_each_stratum_carries_the_papers_printed_inputs(sid, freq, prob, neg, inc, gain, icer):
    s = H.STRATA[sid]
    assert (s.carrier_frequency, s.sjs_ten_probability, s.risk_if_test_negative, s.incremental_cost_with_test, s.qaly_gain, s.icer) == (freq, prob, neg, inc, gain, icer)
    assert s.carrier_frequency_range[0] < s.carrier_frequency < s.carrier_frequency_range[1]
    assert s.sjs_ten_probability_range == pytest.approx((prob * 0.5, prob * 1.5))


def test_the_papers_one_over_n_risks_are_the_stated_probabilities():
    """The abstract says 1/3,846, 1/735 and 1/336 per initiator; Table 1 prints 0.00026, 0.00136 and 0.00298."""
    for sid, n in (("white_hispanic", 3846), ("african_american", 735), ("asian", 336)):
        assert H.STRATA[sid].sjs_ten_probability == pytest.approx(1 / n, rel=0.02)


# ── the derivation and its check ───────────────────────────────────────────

def test_the_per_carrier_figures_are_the_per_initiator_figures_over_the_carrier_frequency():
    ch = H.STRATA["white_hispanic"]
    assert ch.qaly_per_carrier == pytest.approx(0.0010 / 0.007)
    assert ch.net_extra_cost_per_carrier_2016 == pytest.approx((189.0 - 129.0) / 0.007)      # the test is removed: the genome supplies the type
    aa = H.STRATA["african_american"]
    assert aa.net_extra_cost_per_carrier_2016 == pytest.approx((454.0 - 129.0) / 0.038)


def test_switching_a_carrier_costs_the_same_in_drugs_in_every_group():
    """THE CHECK THAT PICKS THE READING. If the carriers are the patients switched, the drug cost of switching one is a property of the drugs, not of the group, so it must come out
    the same although the paper's inputs differ twelvefold. Reading the printed "risk if positive" instead would not reproduce the paper's own QALY gains."""
    gross = [s.gross_extra_drug_cost_per_carrier_2016 for s in H.STRATA.values()]
    assert max(gross) / min(gross) < 1.015
    assert min(gross) > 9_500 and max(gross) < 10_500
    # the QALYs lost per avoided event also agree across groups, and with the paper's own components:
    # 0.30 death x 13.22 remaining QALYs + 0.70 x 0.19 long-term complications x 13.22 x (1 - 0.68) + one acute month at 0.35 against about 0.7
    bottom_up = 0.30 * 13.22 + 0.70 * 0.19 * 13.22 * (1 - 0.68) + (0.7 - 0.35) / 12
    for s in H.STRATA.values():
        assert s.qaly_per_avoided_event == pytest.approx(bottom_up, rel=0.06)
    # the carrier avoids a SJS/TEN risk of about 3% in every group
    for s in H.STRATA.values():
        assert 0.029 < s.avoided_risk_per_carrier < 0.035


def test_the_printed_risk_if_positive_would_not_reproduce_the_papers_qaly_gain():
    """Why the printed 0.47% to 5.2% is not used: with the carrier frequency as the share switched it is short by 6.7 times in the White and Hispanic group."""
    ch = H.STRATA["white_hispanic"]
    per_initiator_from_printed_risk = ch.carrier_frequency * 0.00472 * ch.qaly_per_avoided_event
    assert per_initiator_from_printed_risk < ch.qaly_gain / 6.0


# ── the gate ───────────────────────────────────────────────────────────────

@pytest.mark.parametrize("label, sid", [("European", "white_hispanic"), ("Hispanic", "white_hispanic"), ("African", "african_american"),
                                        ("East Asian", "asian"), ("South Asian", "asian")])
def test_an_observed_ancestry_in_a_published_group_selects_its_stratum(label, sid):
    c = H.choose_stratum(anc(label))
    assert c.stratum is H.STRATA[sid] and c.ancestry_label == label
    assert H.choose_stratum({"value": label, "is_observation": True}).stratum is H.STRATA[sid]      # the dict form selects the same


@pytest.mark.parametrize("label", ["Ashkenazi", "Mediterranean", "Martian"])
def test_an_ancestry_the_paper_did_not_model_selects_nothing_and_borrows_no_figure(label):
    c = H.choose_stratum(anc(label))
    assert c.stratum is None and "no figure is borrowed from another group" in c.reason


def test_no_ancestry_or_a_defaulted_one_selects_nothing():
    assert "not passed" in H.choose_stratum(None).reason
    d = H.choose_stratum(model_default("ancestry", "European", "no population was established; not a claim about this person"))
    assert d.stratum is None and "not a claim about this person" in d.reason             # the default's own note says why
    assert H.choose_stratum(unknown("ancestry", "the call was ambiguous")).stratum is None
    assert H.choose_stratum({"value": "European", "is_observation": False}).stratum is None  # a mapped label that is not an observation


def test_the_gate_covers_every_label_the_pipeline_can_observe():
    """A label added to the pipeline's vocabulary without a decision here would fall through; this makes it a failure. Each is mapped or refused on purpose."""
    from pipeline.common import _resolve_ancestry
    for label in PIPELINE_LABELS:
        attr = _resolve_ancestry({"primary_population": label})
        assert attr.provenance is AttributeProvenance.OBSERVED and attr.value == label
        assert label in H.ANCESTRY_STRATUM or label in H.UNMODELED_LABELS
    assert not set(H.ANCESTRY_STRATUM) & set(H.UNMODELED_LABELS)


# ── the per-carrier value ──────────────────────────────────────────────────

@pytest.mark.parametrize("sid", list(H.STRATA))
def test_the_base_case_prices_the_switch_at_todays_generic_prices_over_the_time_on_febuxostat_the_tables_imply(sid):
    s = H.STRATA[sid]
    pc = H.per_carrier(s)
    years = s.gross_extra_drug_cost_per_carrier_2016 / (2213.0 - 72.0)               # the paper's brand-price premium: febuxostat 2,213 USD a year, allopurinol 72
    premium_now = (0.25702 - 0.05242) * 365.25                                        # CMS NADAC 2026-11-18, febuxostat 80 mg and allopurinol 300 mg, per tablet
    gross = years * premium_now
    avoided = cur.inflate_usd(s.avoided_cost_per_carrier_2016, 2016)
    assert pc["gross_extra_drug_cost_per_carrier"] == pytest.approx(gross, abs=0.01)
    assert pc["net_extra_cost_per_carrier"] == pytest.approx(gross - avoided, abs=0.01)
    assert pc["nmb_per_carrier"] == pytest.approx(s.qaly_per_carrier * LAMBDA - (gross - avoided), abs=0.01)
    assert pc["nmb_per_carrier"] > 0 and pc["price_year"] == 2026 and pc["source_price_year"] == 2016
    basis = pc["drug_price"]
    assert basis["id"] == H.GENERIC == "generic_nadac_2026" and basis["base_case"] is True and basis["price_year"] == 2026
    assert "NADAC" in basis["label"] and "2026-11-18" in basis["label"] and "derived, not read" in basis["time_on_febuxostat"]
    # at today's price the paper's own one-way range on the SJS/TEN probability no longer reaches zero: the sign no longer depends on that risk
    assert 0 < pc["nmb_range"]["low"] < pc["nmb_per_carrier"] < pc["nmb_range"]["high"] and pc["nmb_range"]["tier"] == "source_one_way_range"


def test_the_time_on_febuxostat_the_tables_imply_is_the_same_in_every_group():
    years = [H.payment_years(s) for s in H.STRATA.values()]
    assert max(years) / min(years) < 1.015 and all(4.6 < y < 4.7 for y in years)


@pytest.mark.parametrize("sid", list(H.STRATA))
def test_the_papers_own_brand_prices_are_a_labeled_scenario_and_are_the_old_base_case(sid):
    """What the base case was until 2026-11-25: the published gain at this engine's threshold less the cost restated from 2016 at the paper's brand prices."""
    s = H.STRATA[sid]
    sc = H.scenario_brand_febuxostat(s)
    want = s.qaly_per_carrier * LAMBDA - cur.inflate_usd(s.net_extra_cost_per_carrier_2016, 2016)
    assert sc["nmb_per_carrier"] == pytest.approx(want, abs=0.01)
    assert sc["nmb_per_carrier"] == pytest.approx(H.per_carrier(s, drug_price=H.BRAND)["nmb_per_carrier"])
    assert sc["nmb_per_carrier"] > 0 and sc["nmb_per_carrier"] < H.per_carrier(s)["nmb_per_carrier"] / 2
    # at the 2016 brand price the paper's own one-way range on the SJS/TEN probability straddles zero: there the sign depends on that risk
    assert sc["nmb_range"]["low"] < 0 < sc["nmb_range"]["high"]
    assert sc["price_ratio"] == pytest.approx(28.6, abs=0.1) and sc["premium_per_year_2016"] == 2213 - 72
    assert sc["drug_price"]["id"] == H.BRAND == "brand_2016" and sc["drug_price"]["base_case"] is False and "brand" in sc["drug_price"]["label"]
    assert "the paper, not today's market" in sc["assumes"]


def test_a_price_basis_that_is_not_one_of_the_two_is_refused_not_defaulted():
    with pytest.raises(ValueError, match="unknown drug price basis"):
        H.per_carrier(H.STRATA["asian"], drug_price="whatever")


def test_a_known_carrier_is_worth_about_the_same_in_every_group_though_testing_everyone_is_not():
    """The finding: the stratum changes the carrier frequency and so the ICER of testing everybody, not what a carrier gains."""
    nmb = {sid: H.per_carrier(s)["nmb_per_carrier"] for sid, s in H.STRATA.items()}
    assert max(nmb.values()) / min(nmb.values()) < 1.4
    verdict = {sid: H.per_carrier(s)["published"] for sid, s in H.STRATA.items()}
    assert [verdict[k]["cost_effective_at_the_papers_threshold"] for k in H.STRATA] == [False, True, True]
    assert [verdict[k]["cost_effective_at_this_engines_threshold"] for k in H.STRATA] == [False, True, True]
    assert "sunk cost" in verdict["white_hispanic"]["meaning"]


def test_the_cardiovascular_switch_harm_is_a_named_break_even_against_two_trials_that_disagree():
    nmb = H.per_carrier(H.STRATA["white_hispanic"])["nmb_per_carrier"]
    sc = H.scenario_cardiovascular_switch_harm(nmb)
    assert sc["breakeven_extra_death_probability"] == pytest.approx(nmb / (LAMBDA * 13.22), abs=1e-5)
    assert 0.010 < sc["breakeven_extra_death_probability"] < 0.014                       # at the generic price the value is about three times higher, so the harm that cancels it is too
    assert (H.CARES["all_cause_death_hr"], H.CARES["cardiovascular_death_hr"]) == (1.22, 1.34)
    assert (H.FAST["deaths_febuxostat"], H.FAST["deaths_allopurinol"]) == ((222, 3063), (263, 3065))
    assert "disagree" in sc["statement"] and "no harm is booked in either direction" in sc["statement"]
    assert "$" not in sc["statement"]


def test_the_start_probability_agrees_with_the_modeled_totals_own_age_table():
    """One source with the modeled total's allopurinol decision: the life-table figure for ten years sits within a tenth of that decision's tabulated age-40 and age-55 values."""
    from econ.totals.modeled_total import DECISIONS
    table = {(a, y): p for a, y, p in DECISIONS["allopurinol"].exposure_at}
    for age in (40.0, 55.0):
        got = H.start_probability(age, None)
        assert got["p_window"] == pytest.approx(table[(age, 10.0)], rel=0.1)
        assert got["p_window_discounted"] < got["p_window"] < got["p_lifetime"] and got["age_observed"]
    assert H.start_probability(None, None)["age_used"] == 55.0 and "a model default" in H.start_probability(None, None)["basis"]


def test_the_row_fields_reconcile_to_the_net_monetary_benefit():
    """The personal sheet nets avoided cost plus QALY value against spend; the row's three fields must give the figure the module reports."""
    v = H.valuation(H.choose_stratum(anc("African")), age=55, sex="female", typing_fee=170.0)
    # the row's QALY field is rounded to six places, which is worth up to six cents at this threshold
    assert v["outcome_value"] + v["qaly_gain"] * v["wtp_per_qaly"] - v["cost"] == pytest.approx(v["expected_nmb"], abs=0.1)
    assert v["expected_nmb_range"]["low"] < v["expected_nmb"] < v["expected_nmb_range"]["high"]
    assert 0 < v["p_start"] < 0.02
    assert H.valuation(H.choose_stratum(None)) is None


# ── the producer ───────────────────────────────────────────────────────────

def test_a_carrier_with_no_established_ancestry_is_reported_and_not_valued():
    for ancestry in (None, model_default("ancestry", "European", "no population was established by the ancestry module; not a claim about this person"),
                     anc("Ashkenazi")):
        (rec,) = he._hla_findings(HLA, ancestry=ancestry, person=PERSON)
        assert rec["valuation_state"] == "actionable_but_unvalued" and rec["registry_basis"] == "actionable-unvalued"
        assert rec["outcome_value"] is None and rec["qaly_gain"] is None and rec["intervention_cost"] is None
        assert "stratified by ancestry" in rec["not_valued_reason"] and "not a figure of zero" in rec["not_valued_reason"]
        assert rec["missing_parameters"] == list(H.MISSING_STRATUM and (H.MISSING_STRATUM,))
        assert economic_refusal(rec)


@pytest.mark.parametrize("label, sid", [("European", "white_hispanic"), ("African", "african_american"), ("East Asian", "asian")])
def test_a_carrier_in_a_published_stratum_is_valued_and_says_how(label, sid):
    (rec,) = he._hla_findings(HLA, ancestry=anc(label), person=PERSON)
    assert rec["valuation_state"] == "valued_in_ancestry_stratum" and rec["ancestry_stratum"] == sid
    assert rec["outcome_value"] > 0 and rec["intervention_cost"] > 0 and 0 < rec["qaly_gain"] < 0.01
    assert not rec.get("not_valued_reason") and economic_refusal(rec) is None
    assert rec["prevalence"] == H.STRATA[sid].carrier_frequency and rec["confidence"] == "moderate"
    assert rec["published_evaluation"] == "allopurinol_jutkowitz" and rec["published_evaluation"] in EXTERNAL_CEAS
    assert rec["canonical_benefit_id"] == "benefit:hla:HLA-B*58:01:allopurinol"
    full = rec["hla_stratified_valuation"]
    assert {"scenario_brand_febuxostat", "scenario_cardiovascular_switch_harm", "expected_nmb_range", "drug_price"} <= set(full)
    assert "scenario_generic_febuxostat" not in full and full["drug_price"]["id"] == "generic_nadac_2026" and full["scenario_brand_febuxostat"]["drug_price"]["id"] == "brand_2016"
    assert "generic" in rec["evidence"] and "NADAC" in rec["evidence"]                 # the row says which price its figure rests on, in words
    assert rec["expected_net_monetary_benefit"] == full["expected_nmb"]
    assert "$" not in rec["evidence"] and "PMID 27916277" in rec["evidence"]       # a rendered dollar sign must trace to a payload value


def test_the_value_follows_the_person_age_not_a_constant():
    young = he._hla_findings(HLA, ancestry=anc("European"), person={"age": 30.0, "sex": "male"})[0]
    older = he._hla_findings(HLA, ancestry=anc("European"), person={"age": 60.0, "sex": "male"})[0]
    assert older["qaly_gain"] > young["qaly_gain"] > 0
    assert he._hla_findings(HLA, ancestry=anc("European"), person=None)[0]["hla_stratified_valuation"]["start"]["age_observed"] is False


def test_the_other_two_hla_rows_stay_unvalued_whatever_the_ancestry():
    rows = he._hla_findings({"carrier_alleles": ["HLA-A*31:01", "HLA-B*15:02"]}, ancestry=anc("East Asian"), person=PERSON)
    assert {r["gene"] for r in rows} == {"HLA-A*31:01", "HLA-B*15:02"}
    for r in rows:
        assert r["valuation_state"] == "actionable_but_unvalued" and r["outcome_value"] is None
        assert "probability the drug is started" in " ".join(r["missing_parameters"])


def test_the_valued_row_reaches_the_findings_sheet_but_not_the_cohort_totals_until_the_ledger_credits_it():
    """It is a displayed per-finding value with its stratum on it. The cohort projection admits only rows the qualification layer credits, and this one is not credited."""
    base = he.analyze_health_economics({}, EMPTY, person=PERSON)
    with_row = he.analyze_health_economics({}, EMPTY, hla_result=HLA, person=PERSON, ancestry=anc("East Asian"))
    row = next(r for r in with_row["findings_with_economics"] if r["gene"] == "HLA-B*58:01")
    assert row["registry_basis"] == "curated" and row["outcome_value"] > 0 and row["ancestry_stratum"] == "asian"
    for block in ("payer_impact", "clinic_dashboard"):
        for k in ("total_cost", "total_benefit", "total_qalys", "n_findings"):
            assert (with_row[block].get(k) or 0) == (base[block].get(k) or 0), (block, k)       # an empty block omits a total, a projected one says 0 or None
    # without an ancestry the same genome carries the finding unvalued, as before
    none_row = next(r for r in he.analyze_health_economics({}, EMPTY, hla_result=HLA, person=PERSON)["findings_with_economics"] if r["gene"] == "HLA-B*58:01")
    assert none_row["registry_basis"] == "actionable-unvalued" and none_row["outcome_value"] is None


def test_the_producer_and_the_analyzer_take_the_ancestry():
    assert "ancestry" in inspect.signature(he._hla_findings).parameters
    assert "ancestry" in inspect.signature(he.analyze_health_economics).parameters


# ── the stage hands over an observation or nothing ─────────────────────────

def test_the_stage_refuses_a_suppressed_or_ambiguous_ancestry_call():
    from pipeline.stages.health_economics import _ancestry_for_economics as resolve
    assert resolve({"primary_population": "East Asian"}).is_observation
    assert resolve({"primary_population": "East Asian"}).value == "East Asian"
    sup = resolve({"primary_population": None, "ancestry_call_suppressed": True})
    amb = resolve({"primary_population": "European", "ambiguous": True})
    for attr in (sup, amb):
        assert not attr.is_observation and H.choose_stratum(attr).stratum is None
    assert "suppressed" in sup.note and "ambiguous" in amb.note
    # nothing from the ancestry module is the model's default, which the gate refuses
    for nothing in (None, {}):
        assert not resolve(nothing).is_observation and H.choose_stratum(resolve(nothing)).stratum is None


# ── the comparator registry ────────────────────────────────────────────────

def test_the_jutkowitz_evaluation_is_registered_and_may_not_promote_the_strongest_qualification():
    c = CHECKS["allopurinol_jutkowitz"]
    assert c.arm_id in EXTERNAL_CEAS and c.pathway == "allopurinol"
    assert "decision_problem" in c.structural_mismatches
    assert set(c.rebasable_mismatches) == {"drug_prices", "price_year"}
    assert classify("allopurinol_jutkowitz") is Admissibility.NOT_COMPARABLE
    assert "allopurinol_jutkowitz" not in audit()["may_promote_strongest"]
    assert audit()["arms_checked"] == 8
    assert "CARES" in c.note and "twenty-nine" in c.note and "opposite directions" in c.note
    assert "base case" in c.note and "named scenario" in c.note and "brand price" in c.note       # the price change is in the base case since 2026-11-25; the harm is the named break-even
