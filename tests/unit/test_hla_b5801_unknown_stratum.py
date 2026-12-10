# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A carrier whose ancestry stratum is not established sees each published stratum, labeled, and none of them is applied or booked (lane B, phase 3; the coordinator's call of 24 November 2026
on B13's question 3, under the standing delegation).

THE GAP. A B*58:01 carrier with no observed ancestry, a defaulted one, or one the paper did not model (Ashkenazi, Mediterranean) got a row that said "not valued" and nothing about what the published
analysis says. Jutkowitz 2017 is stratified by ancestry at source, so no group may be chosen for such a person, and none is: the row stays unvalued. But the three groups' figures are published and, at
today's generic febuxostat price, close to each other (about 107, 107 and 119 USD per person): a reader should see them, side by side and labeled, rather than a blank.

NOW: the unvalued row carries `published_strata_not_applied` (each group's label, carrier frequency, the carrier's value per start and per person, the drug price basis, `booked` False) and says so in
words; the row's own value fields stay None, so nothing downstream can read a figure from it. A carrier inside a published stratum is exactly as before, and the other HLA rows are untouched. SYNTHETIC
inputs only.
"""
from __future__ import annotations

import re

import pandas as pd
import pytest

import econ.health_economics as he
from core.person_attribute import AttributeProvenance, model_default, observed, unknown
from econ.pathway import economic_refusal
from econ.pathways.pgx import hla_b5801_strata as H
from econ.qualification import qualified_surface as QS

EMPTY = pd.DataFrame(columns=["rsid", "chromosome", "position", "genotype"])
HLA = {"carrier_alleles": ["HLA-B*58:01"]}
PERSON = {"age": 55.0, "sex": "male"}
SHORT = ("White and Hispanic", "African American", "Asian")


def anc(label):
    return observed("ancestry", label, "matched in the ancestry result")


#: every way a stratum can fail to be established: not passed, a model default, ambiguous, and two labels the paper did not model
UNKNOWN = {
    "not passed": None,
    "defaulted": model_default("ancestry", "European", "no population was established by the ancestry module; not a claim about this person"),
    "ambiguous": unknown("ancestry", "the call was ambiguous"),
    "Ashkenazi": anc("Ashkenazi"),
    "Mediterranean": anc("Mediterranean"),
}


def row(ancestry, person=PERSON):
    (rec,) = he._hla_findings(HLA, ancestry=ancestry, person=person)
    return rec


# ── the overview ────────────────────────────────────────────────────────────────────────────────

def test_the_overview_has_every_published_stratum_in_the_papers_order_each_labeled():
    shown = H.published_strata(age=55.0, sex="male", typing_fee=173.55)
    assert [r["stratum"] for r in shown["strata"]] == ["white_hispanic", "african_american", "asian"] == list(H.STRATA)
    assert [r["short_label"] for r in shown["strata"]] == list(SHORT)
    for r in shown["strata"]:
        s = H.STRATA[r["stratum"]]
        assert r["label"] == s.label and r["carrier_frequency"] == s.carrier_frequency
        assert r["applied_to_this_person"] is False and r["booked"] is False


def test_each_strata_figure_is_the_figure_that_group_would_carry_if_the_person_belonged_to_it():
    """Not a new calculation: the overview is the valuation of each stratum, side by side."""
    shown = H.published_strata(age=55.0, sex="male", typing_fee=173.55)
    for r in shown["strata"]:
        v = H.valuation(H.StratumChoice(H.STRATA[r["stratum"]], "x"), age=55.0, sex="male", typing_fee=173.55)
        assert r["expected_nmb"] == v["expected_nmb"] and r["nmb_per_carrier"] == v["per_carrier"]["nmb_per_carrier"]
        assert r["expected_nmb_range"] == v["expected_nmb_range"] and r["p_start"] == v["p_start"]
        assert r["drug_price"] == H.GENERIC, "the base case's price, labeled, never the brand scenario's"


def test_the_overview_is_applied_to_nobody_and_booked_nowhere_and_says_so():
    shown = H.published_strata()
    assert shown["booked"] is False and shown["applied_to_this_person"] is False
    assert "no group can be chosen" in shown["why"] and "27916277" in shown["source"]
    values = [r["expected_nmb"] for r in shown["strata"]]
    assert shown["expected_nmb_across_strata"] == {"low": min(values), "high": max(values)}
    assert shown["drug_price"]["id"] == H.GENERIC and "NADAC" in shown["drug_price"]["label"]
    assert shown["start"]["age_observed"] is False and shown["start"]["age_used"] == 55.0, "an unobserved age is the model's default and the overview says so"


def test_the_groups_are_close_to_each_other_per_person_which_is_what_the_overview_lets_a_reader_see():
    values = [r["expected_nmb"] for r in H.published_strata(age=55.0, sex="male", typing_fee=173.55)["strata"]]
    assert max(values) / min(values) < 1.2


# ── the row of a person whose stratum is not established ────────────────────────────────────────

@pytest.mark.parametrize("name", list(UNKNOWN))
def test_the_row_stays_unvalued_and_carries_each_published_stratum_unapplied(name):
    rec = row(UNKNOWN[name])
    for field in ("outcome_value", "qaly_gain", "intervention_cost"):
        assert rec[field] is None, f"{field}: a figure here would be read as this person's value"
    assert rec["valuation_state"] == "actionable_but_unvalued" and rec["registry_basis"] == "actionable-unvalued" and economic_refusal(rec)
    shown = rec["published_strata_not_applied"]
    assert [r["short_label"] for r in shown["strata"]] == list(SHORT)
    assert shown["booked"] is False and shown["applied_to_this_person"] is False
    for key in ("expected_net_monetary_benefit", "hla_stratified_valuation", "ancestry_stratum", "stratum_basis"):
        assert key not in rec, key


@pytest.mark.parametrize("name", list(UNKNOWN))
def test_the_reason_names_every_group_with_its_figure_and_says_none_is_applied_or_booked(name):
    rec = row(UNKNOWN[name])
    for text in (rec["not_valued_reason"], rec["econ_exclusion_reason"]):
        assert "not a figure of zero" in text and "stratified by ancestry" in text
        assert "For context only" in text and "none is applied to this person or booked in any total" in text
        for r in rec["published_strata_not_applied"]["strata"]:
            assert f"{r['expected_nmb']:,.0f} USD for {r['short_label']}" in text, "a figure in words traces to the payload's number"
        assert "$" not in text, "a rendered dollar sign must trace to a payload value; the paper's figures are written in USD"
        assert "generic febuxostat" in text and "chance of starting" in text


#: the parity audit's percentage pattern (`tools/audit/econ_parity.py`): every rendered percentage must trace to a canonical payload ratio
_PERCENT = re.compile(r"(?<![\w.])([<>]?)(\d+(?:\.\d+)?)\s?%")


@pytest.mark.parametrize("name", list(UNKNOWN))
def test_the_rows_text_renders_no_percentage_for_the_parity_audit_to_chase(name):
    """Found by the econ parity gates (11 tests failed on the first version): the sentence said "0.48% chance of starting", a rendered percentage that is in the payload as `p_start` but is not
    a canonical ratio, so the audit read it as an unmatched figure in report.html and the economics pages. The chance of starting stays in the payload; the words do not render it."""
    rec = row(UNKNOWN[name])
    for text in (rec["not_valued_reason"], rec["econ_exclusion_reason"]):
        assert not _PERCENT.search(text), _PERCENT.search(text).group(0)
    assert rec["published_strata_not_applied"]["strata"][0]["p_start"] > 0


@pytest.mark.parametrize("label", ["European", "African", "East Asian"])
def test_a_valued_rows_evidence_renders_no_percentage_either(label):
    """The same latent defect in B13's evidence sentence ("0.59% chance of starting within the horizon"): no scenario the audit runs carries a valued HLA row, so nothing failed, but a real report with one would."""
    rec = row(anc(label))
    assert not _PERCENT.search(rec["evidence"]) and rec["hla_stratified_valuation"]["p_start"] > 0


def test_the_overview_follows_the_persons_age_and_says_when_it_does_not_have_one():
    young = row(UNKNOWN["not passed"], {"age": 30.0, "sex": "male"})["published_strata_not_applied"]
    older = row(UNKNOWN["not passed"], {"age": 60.0, "sex": "male"})["published_strata_not_applied"]
    assert older["strata"][0]["p_start"] > young["strata"][0]["p_start"] > 0
    no_age = row(UNKNOWN["not passed"], None)
    assert no_age["published_strata_not_applied"]["start"]["age_observed"] is False
    assert "age 55" in no_age["not_valued_reason"] and "not this person's age" in no_age["not_valued_reason"]


# ── nothing downstream can read a figure from it ────────────────────────────────────────────────

def test_the_shown_figures_reach_no_total_and_no_ledger_credit():
    base = he.analyze_health_economics({}, EMPTY, person=PERSON)
    with_row = he.analyze_health_economics({}, EMPTY, hla_result=HLA, person=PERSON, ancestry=anc("Ashkenazi"))
    got = next(r for r in with_row["findings_with_economics"] if r["gene"] == "HLA-B*58:01")
    assert "published_strata_not_applied" in got and got["outcome_value"] is None
    for block in ("payer_impact", "clinic_dashboard"):
        for k in ("total_cost", "total_benefit", "total_qalys", "n_findings"):
            assert (with_row[block].get(k) or 0) == (base[block].get(k) or 0), (block, k)
    results = QS.QualifiedEconomics(QS.from_pgx_rows([got])).as_dict()["results"]
    assert results and all(r["additive"] is False and r["bookable"] is False and r["headline_eligible"] is False for r in results)


# ── what does not change ────────────────────────────────────────────────────────────────────────

@pytest.mark.parametrize("label, sid", [("European", "white_hispanic"), ("African", "african_american"), ("East Asian", "asian")])
def test_a_carrier_inside_a_published_stratum_is_valued_as_before_and_is_shown_no_other_group(label, sid):
    rec = row(anc(label))
    assert rec["valuation_state"] == "valued_in_ancestry_stratum" and rec["ancestry_stratum"] == sid and rec["outcome_value"] > 0
    assert "published_strata_not_applied" not in rec


def test_the_other_hla_rows_are_untouched():
    rows = he._hla_findings({"carrier_alleles": ["HLA-A*31:01", "HLA-B*15:02"]}, ancestry=None, person=PERSON)
    assert {r["gene"] for r in rows} == {"HLA-A*31:01", "HLA-B*15:02"}
    for r in rows:
        assert "published_strata_not_applied" not in r and "For context only" not in r["not_valued_reason"]


def test_the_premise_each_unknown_case_is_one_the_gate_refuses():
    """The cases above are exactly the ones `choose_stratum` leaves without a stratum, so the overview never sits beside a valued row."""
    for name, ancestry in UNKNOWN.items():
        assert H.choose_stratum(ancestry).stratum is None, name
    assert H.choose_stratum(anc("European")).stratum is not None
    assert unknown("ancestry", "x").provenance is not AttributeProvenance.OBSERVED
