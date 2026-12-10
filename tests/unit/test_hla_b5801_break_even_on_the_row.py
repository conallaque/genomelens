# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The valued HLA-B*58:01 row states the cardiovascular break-even at both drug prices, in words, and says it books nothing (lane B, the coordinator's ruling of 25 November 2026 under the standing delegation).

THE SENSITIVITY. The base case prices the switch at today's generic febuxostat, which makes a carrier's value about three times higher than at the paper's brand price. The one unmodeled change that points
down, febuxostat's cardiovascular mortality (CARES against FAST), therefore has to be larger to cancel it: 1.18 extra deaths per 100 carriers at the generic price against 0.38 at the brand price (White and
Hispanic). That is how much of the conclusion rests on the price, and it belongs on the row beside the value, not only in the payload. It is written as deaths per 100 carriers, not as a percentage: the econ
parity audit holds every rendered percentage to a canonical payload ratio, and a break-even is a derived figure. NO BOOKING CHANGES. SYNTHETIC inputs only.
"""
from __future__ import annotations

import re

import pytest

import econ.health_economics as he
from core.person_attribute import observed
from econ.pathway import economic_refusal
from econ.pathways.pgx import hla_b5801_strata as H
from tools.audit.econ_parity import _ratio_matches

HLA = {"carrier_alleles": ["HLA-B*58:01"]}
PERSON = {"age": 55.0, "sex": "male"}
LABELS = [("European", "white_hispanic"), ("African", "african_american"), ("East Asian", "asian")]


def row(label):
    (rec,) = he._hla_findings(HLA, ancestry=observed("ancestry", label, "matched in the ancestry result"), person=PERSON)
    return rec


def stated(text):
    """The two numbers the sentence states: (generic, brand), deaths per 100 carriers."""
    m = re.search(r"canceled by ([\d.]+) extra deaths per 100 carriers .*?at today's generic price \(([\d.]+) per 100 at the paper's brand price\)", text)
    assert m, text
    return float(m.group(1)), float(m.group(2))


@pytest.mark.parametrize("label, sid", LABELS)
def test_the_row_states_the_break_even_at_both_prices_and_the_numbers_match_the_payload(label, sid):
    rec = row(label)
    be = rec["hla_stratified_valuation"]["scenario_cardiovascular_switch_harm"]["breakeven_by_price"]
    generic, brand = stated(rec["evidence"])
    assert generic == pytest.approx(be[H.GENERIC] * 100, abs=0.005) and brand == pytest.approx(be[H.BRAND] * 100, abs=0.005)
    assert brand < generic, "the brand price makes the value smaller, so a smaller harm cancels it"
    # recomputed from the stratum, not read back from the same dict
    s = H.STRATA[sid]
    lam = rec["hla_stratified_valuation"]["wtp_per_qaly"]
    assert be[H.GENERIC] == pytest.approx(H.per_carrier(s)["nmb_per_carrier"] / (lam * 13.22), abs=1e-5)
    assert be[H.BRAND] == pytest.approx(H.per_carrier(s, drug_price=H.BRAND)["nmb_per_carrier"] / (lam * 13.22), abs=1e-5)


def test_the_white_and_hispanic_figures_are_the_ones_the_coordinator_ruled_on():
    generic, brand = stated(row("European")["evidence"])
    assert (generic, brand) == (1.18, 0.38)


@pytest.mark.parametrize("label, sid", LABELS)
def test_the_sentence_says_it_is_not_modeled_names_the_trials_and_says_it_books_nothing(label, sid):
    text = row(label)["evidence"]
    for words in ("Not modeled", "cardiovascular mortality", "CARES and FAST disagree", "extra deaths per 100 carriers", "today's generic price", "the paper's brand price", "this books nothing"):
        assert words in text, words


@pytest.mark.parametrize("label, sid", LABELS)
def test_the_row_text_holds_no_ratio_and_no_dollar_sign_the_parity_audit_would_chase(label, sid):
    """The audit's own scanner is the judge: a percentage, a multiplier, a ratio or an "N in M" in the rendered text would be an unanchored figure (11 econ parity tests failed on exactly that once)."""
    rec = row(label)
    assert list(_ratio_matches(rec["evidence"])) == []
    assert "$" not in rec["evidence"] and "%" not in rec["evidence"]


def test_the_payload_statement_carries_both_numbers_too_and_keeps_the_old_key():
    h = row("European")["hla_stratified_valuation"]["scenario_cardiovascular_switch_harm"]
    assert h["breakeven_extra_death_probability"] == h["breakeven_by_price"][H.GENERIC], "the old key is the generic one, as before"
    assert "1.18 extra deaths per 100 carriers" in h["statement"] and "0.38 at the paper's brand price" in h["statement"] and "no harm is booked in either direction" in h["statement"]
    assert "%" not in h["statement"]


def test_without_a_brand_figure_the_scenario_carries_only_the_generic_break_even():
    one = H.scenario_cardiovascular_switch_harm(18_000.0)
    assert set(one["breakeven_by_price"]) == {H.GENERIC} and "brand price" not in one["statement"]


@pytest.mark.parametrize("label, sid", LABELS)
def test_no_booking_changes_the_value_fields_are_the_modules_own_and_the_row_is_still_refused_nowhere_and_booked_nowhere(label, sid):
    rec = row(label)
    v = rec["hla_stratified_valuation"]
    assert rec["outcome_value"] == v["outcome_value"] and rec["qaly_gain"] == v["qaly_gain"] and rec["intervention_cost"] == v["cost"]
    assert rec["expected_net_monetary_benefit"] == v["expected_nmb"] and economic_refusal(rec) is None
    from econ.qualification import qualified_surface as QS
    results = QS.QualifiedEconomics(QS.from_pgx_rows([rec])).as_dict()["results"]
    assert results and all(r["additive"] is False and r["bookable"] is False and r["headline_eligible"] is False for r in results)
