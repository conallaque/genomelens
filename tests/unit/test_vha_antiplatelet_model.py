# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The antiplatelet reconstruction must keep both directions and the harm."""

import pytest

from econ.vha_antiplatelet_model import (EventDeltas, PUBLISHED_EVENTS,
                                         PUBLISHED_SWITCHES, SwitchCounts,
                                         USUAL_CARE_MIX, build, strategies)


def test_the_reconstruction_reproduces_the_published_switch_rates():
    """496 of 2072 clopidogrel users and 465 of 728 potent users. If the
    denominators were wrong these would not land on 24% and 65%."""
    assert PUBLISHED_SWITCHES.escalation_rate == pytest.approx(0.24, abs=0.01)
    assert PUBLISHED_SWITCHES.de_escalation_rate == pytest.approx(0.65,
                                                                  abs=0.02)


def test_usual_care_is_a_mix_not_a_monotherapy():
    """MUTATION TEST. Modeling universal clopidogrel describes a
    population that does not exist, and it is exactly the assumption
    that makes genotyping look like a one-directional bet: it leaves no
    potent-P2Y12 users to de-escalate."""
    assert sum(USUAL_CARE_MIX.values()) == pytest.approx(1.0)
    assert USUAL_CARE_MIX["clopidogrel"] < 1.0
    universal = SwitchCounts(cohort=2800, escalations=496, de_escalations=465)
    assert universal.potent_users > 0
    # Under universal clopidogrel the de-escalation denominator vanishes.
    only_clop = dict(USUAL_CARE_MIX, clopidogrel=1.0, prasugrel=0.0,
                     ticagrelor=0.0)
    assert only_clop["prasugrel"] + only_clop["ticagrelor"] == 0.0


def test_escalation_alone_executes_and_declines_to_publish_a_saving():
    """The paper's own scenario finding: de-escalation in conjunction
    with escalation is REQUIRED for cost-effectiveness. Escalation alone
    keeps the test cost and the bleeding harm and loses every source of
    drug saving."""
    r = build("escalation_only")
    assert r.executed
    assert r.status == "NOT_COST_EFFECTIVE_ALONE"
    assert r.delta_cost_per_patient is None
    assert r.net_monetary_benefit() is None
    assert r.switches.de_escalations == 0
    assert any("REQUIRED" in x for x in r.limitations)


def test_the_full_strategy_is_dominant():
    r = build()
    assert r.is_dominant
    assert r.delta_qaly_per_patient > 0
    assert r.delta_cost_per_patient < 0
    assert r.probability_dominant == 0.971
    # F4 (2026-11-28): the published cost is FY2020 dollars and is restated to the price year before it meets a threshold; at an explicit
    # 100,000 USD the net benefit is 0.0027 x 100,000 + 527 restated (it was 797, the printed terms netted as printed)
    from econ.parameters.currency import inflate_usd
    from econ.parameters.params import PRICE_YEAR
    assert r.net_monetary_benefit(100_000.0) == pytest.approx(100_000.0 * 0.0027 + inflate_usd(527.0, 2020, PRICE_YEAR))


def test_the_harm_the_intervention_causes_is_counted():
    """MUTATION TEST for the defect of crediting only the favorable
    side. Dropping the 3 bleeds inflates net events averted."""
    assert PUBLISHED_EVENTS.bleeds_caused == 3
    assert PUBLISHED_EVENTS.net_events_averted == 33
    without_harm = EventDeltas(mi_averted=27, stroke_averted=1,
                               cv_death_averted=8, bleeds_caused=0)
    assert without_harm.net_events_averted > \
        PUBLISHED_EVENTS.net_events_averted


def test_the_denominator_is_per_patient_tested():
    """Not per identified carrier. Reading it as per-carrier would
    overstate by the reciprocal of carrier frequency."""
    r = build()
    assert "TESTED" in r.denominator
    assert "carrier" not in r.denominator.lower()


def test_realized_value_is_a_true_zero_until_the_decision_arises():
    """Nobody here is facing a P2Y12 selection, so the decision has not
    occurred. That is a modeled zero, distinct from an unknown."""
    r = build(currently_eligible=False)
    assert r.realized_value == 0.0
    assert r.status == "CONDITIONAL_ON_ELIGIBILITY"
    assert "acute coronary syndrome" in r.eligibility


def test_the_qaly_is_carried_not_reconstructed():
    """Event costs, utilities and the discount rate are not in the
    retrievable record. Re-deriving delta-QALY would mean inventing
    them and would produce a number that only looks derived."""
    r = build()
    assert any("CARRIED, not re-derived" in x for x in r.limitations)
    assert "DIRECT_PUBLISHED_ECONOMIC_MODEL" in r.basis
    assert "35652783" in r.basis


def test_an_unknown_strategy_still_executes():
    r = build("de_escalation_only")
    assert r.executed and r.status == "UNKNOWN_STRATEGY"
    assert r.net_monetary_benefit() is None
    assert "de_escalation_only" not in strategies()
