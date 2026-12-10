# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The linked-evidence model reproduces v1's three hand-built chains exactly
and applies the project's tier rule (2026-10-01): an avoid-the-drug decision
may take E = 1 in the evidence tier; a dose change needs a measured E."""
from __future__ import annotations

import pytest

import econ.totals.modeled_total as MT
from econ.parameters import params as P
from econ.research.linked_evidence import (ASSUMED, AVOID_DRUG, AVOIDANCE, DOSE_CHANGE,
                                  MEASURED, UNKNOWN, Component, LinkedDecision,
                                  evaluate)


def _c(name, value, source="PMID:00000000", check="engine"):
    return Component(name, value, source, check)


def _clopidogrel_stroke():
    return LinkedDecision(
        key="clopidogrel_stroke", kind=AVOID_DRUG,
        risk=_c("90-day stroke on dual antiplatelet therapy", 0.046, "PMID:38533952"),
        effect_basis=MEASURED,
        effect=_c("relative reduction, ticagrelor in carriers", 1 - 0.77, "PMID:34708996"),
        qaly_per_event=_c("QALYs lost per recurrent stroke, case fatality inside",
                          3.4, "PMID:35656996", "agent"),
        event_cost_usd=_c("cost per stroke, 2023 USD", 99_950.0, "PMID:38181311"),
        cost_fraction=_c("marginal cost fraction", float(P.value("marginal_cost_fraction"))),
        switch_cost_usd=_c("ticagrelor price difference", 41.13 * MT.CPI_MEDICAL_CARE[2023]
                           / MT.CPI_MEDICAL_CARE[2026]),     # the 2026 NADAC price, carried to the row's 2023 dollars (D-038)
        switch_harm_qaly=_c("bleeding harm of the switch", 0.028 * 0.01),
        price_year=2023)


def _carbamazepine(check="engine"):
    return LinkedDecision(
        key="carbamazepine_b1502", kind=AVOID_DRUG,
        risk=_c("SJS/TEN per carrier on carbamazepine", 0.0299, "PMID:21428768", check),
        effect_basis=AVOIDANCE,
        qaly_per_event=_c("QALYs lost per case", 0.0814 * MT._QALE_DISC3[55],
                          "PMID:27039263"),
        event_cost_usd=_c("cost per admission", 30_990.0, "PMID:27039263"),
        # CPIC sends a carrier to a NON-aromatic anticonvulsant, which has no
        # HLA-B*15:02 association, so the alternative adds no harm of this kind.
        switch_harm_qaly=_c("harm of the non-aromatic alternative", 0.0,
                            "PMID:29392710"))


def _ryr1():
    return LinkedDecision(
        key="ryr1_anesthesia", kind=AVOID_DRUG,
        risk=_c("MH episodes per carrier per anesthetic", 1.70e-3, "PMID:29672336"),
        effect_basis=AVOIDANCE,
        qaly_per_event=_c("QALYs lost per episode", 0.055 * MT._QALE_DISC3[55],
                          "PMID:30550426"),
        switch_harm_qaly=_c("harm of non-triggering anesthesia", 0.0,
                            "PMID:30499100"))


@pytest.mark.parametrize("build", [_clopidogrel_stroke, _carbamazepine, _ryr1])
def test_reproduces_v1_hand_built_chain(build):
    d = build()
    r = evaluate(d)
    v1 = MT.DECISIONS[d.key]
    assert r["dqaly"] == pytest.approx(v1.dqaly, abs=1e-12)
    assert r["dcost_usd"] == pytest.approx(v1.dcost_usd, abs=1e-9)


def test_an_assumed_qaly_keeps_the_stroke_row_in_research():
    """The chain sat in research while its QALY was assumed (1.9); sourced at
    3.4 it moves out. The same arithmetic with the input assumed again must
    return to research. (The engine's own row stays in research: its QALY per
    extra minor bleed, 0.01, is still assumed.)"""
    d = _clopidogrel_stroke()
    assert evaluate(d)["tier"] == "evidence"
    from dataclasses import replace
    assumed = replace(d, qaly_per_event=Component(
        "QALYs lost per recurrent stroke", 3.4))
    r = evaluate(assumed)
    assert r["tier"] == "research"
    assert r["gaps"] == ("QALYs lost per recurrent stroke",)


def test_avoid_the_drug_with_sourced_parts_is_evidence():
    assert evaluate(_carbamazepine())["tier"] == "evidence"


def test_one_unsourced_part_moves_it_to_research():
    assert evaluate(_carbamazepine(check="lead"))["tier"] == "research"


def test_a_dose_change_cannot_claim_complete_avoidance():
    with pytest.raises(ValueError, match="avoid-the-drug"):
        LinkedDecision(key="x", kind=DOSE_CHANGE, risk=_c("r", 0.01),
                       effect_basis=AVOIDANCE, qaly_per_event=_c("q", 0.1))


def test_an_unmeasured_dose_change_has_headroom_and_a_threshold_but_no_value():
    d = LinkedDecision(key="x", kind=DOSE_CHANGE, risk=_c("excess events", 0.01),
                       effect_basis=UNKNOWN, qaly_per_event=_c("q", 0.1),
                       event_cost_usd=_c("cost", 10_000.0),
                       switch_cost_usd=_c("switch", 50.0))
    r = evaluate(d)
    assert r["value_usd"] is None and r["tier"] is None
    # 0.01 events x (0.1 QALY x the registered threshold + $10,000) - $50: 168.89 in 2026 dollars (150.00 at 100,000; only the QALY term
    # moves, x1.18891, the round $10,000 and $50 carry no year)
    assert r["headroom_usd"] == pytest.approx(0.01 * (0.1 * P.value("wtp_per_qaly") + 10_000) - 50.0)
    # at the threshold share the decision is worth exactly nothing
    t = r["threshold_effect"]
    at_t = evaluate(LinkedDecision(key="x", kind=DOSE_CHANGE, risk=d.risk,
                                   effect_basis=ASSUMED, effect=_c("E", t),
                                   qaly_per_event=d.qaly_per_event,
                                   event_cost_usd=d.event_cost_usd,
                                   switch_cost_usd=d.switch_cost_usd))
    assert at_t["value_usd"] == pytest.approx(0.0, abs=1e-9)
    assert at_t["tier"] == "research"


def test_the_switch_still_costs_something():
    d = LinkedDecision(key="x", kind=AVOID_DRUG, risk=_c("r", 0.001),
                       effect_basis=AVOIDANCE, qaly_per_event=_c("q", 0.1),
                       switch_harm_qaly=_c("none", 0.0),
                       switch_cost_usd=_c("expensive alternative", 5_000.0))
    assert evaluate(d)["value_usd"] < 0


def test_complete_avoidance_must_state_the_alternatives_own_harm():
    """The NSAID case: celecoxib is the LOWEST-risk NSAID, so switching a
    poor metabolizer off it raises their bleeding risk. A row that leaves the
    alternative's harm out would book that harm as a benefit."""
    with pytest.raises(ValueError, match="alternative's own harm"):
        LinkedDecision(key="nsaid", kind=AVOID_DRUG,
                       risk=_c("GI bleed on the index NSAID", 0.01),
                       effect_basis=AVOIDANCE, qaly_per_event=_c("q", 0.16))


def test_a_riskier_alternative_turns_the_value_negative():
    d = LinkedDecision(key="nsaid", kind=AVOID_DRUG,
                       risk=_c("GI bleed on celecoxib", 0.01),
                       effect_basis=AVOIDANCE, qaly_per_event=_c("q", 0.16),
                       switch_harm_qaly=_c("GI bleed on the replacement NSAID",
                                           0.01 * 2.5 * 0.16))
    assert evaluate(d)["value_usd"] < 0
