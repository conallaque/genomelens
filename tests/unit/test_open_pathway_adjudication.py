# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The five open pathways must each reach a terminal endpoint."""
from __future__ import annotations

import pytest

from econ.open_pathway_adjudication import (ADJUDICATIONS,
                                            OPEN_AT_SPRINT_START,
                                            Adjudication, AggregationRole,
                                            EffectVerdict, TerminalEndpoint,
                                            audit, still_open)


def test_the_sprint_started_with_exactly_five_open_pathways():
    assert len(OPEN_AT_SPRINT_START) == 5


def test_no_adjudicated_pathway_is_left_open():
    for a in ADJUDICATIONS.values():
        assert a.endpoint.is_closed


def test_a_numeric_endpoint_cannot_rest_on_an_unestablished_effect():
    """The effect question is upstream of the money question and
    decides it."""
    with pytest.raises(ValueError, match="upstream of the money question"):
        Adjudication(
            economic_pathway_id="x",
            endpoint=TerminalEndpoint.VALIDATED_CONDITIONAL_NUMERIC,
            effect_verdict=EffectVerdict.EFFECT_NOT_ESTABLISHED,
            aggregation_role=AggregationRole.PRIMARY,
            retires_blockers=(), blocker_dispositions={},
            monetisable_outcome="y",
            evidence=("e",), reasoning="r" * 100)


def test_a_refusal_must_be_specific():
    with pytest.raises(ValueError, match="a shrug, not an adjudication"):
        Adjudication(
            economic_pathway_id="x",
            endpoint=TerminalEndpoint.VALIDATED_REFUSAL,
            effect_verdict=EffectVerdict.EFFECT_NOT_ESTABLISHED,
            aggregation_role=AggregationRole.NON_AGGREGATABLE,
            retires_blockers=(), blocker_dispositions={},
            monetisable_outcome="none",
            evidence=("e",), reasoning="insufficient evidence")


def test_an_adjudication_without_evidence_is_refused():
    with pytest.raises(ValueError, match="is an opinion"):
        Adjudication(
            economic_pathway_id="x",
            endpoint=TerminalEndpoint.VALIDATED_REFUSAL,
            effect_verdict=EffectVerdict.EFFECT_NOT_ESTABLISHED,
            aggregation_role=AggregationRole.NON_AGGREGATABLE,
            retires_blockers=(), blocker_dispositions={},
            monetisable_outcome="none",
            evidence=(), reasoning="r" * 100)


# ── irinotecan: the blocker was stale, not open ──────────────────────

def test_irinotecan_closes_on_the_effect_question_not_on_cost():
    a = ADJUDICATIONS["benefit:pgx:irinotecan_dosing"]
    assert a.endpoint is TerminalEndpoint.VALIDATED_REFUSAL
    assert a.effect_verdict is EffectVerdict.EFFECT_NOT_ESTABLISHED
    # cost and utility are retired as MOOT, not as satisfied
    assert "COST" in a.retires_blockers
    assert "UTILITY" in a.retires_blockers
    assert "moot rather than outstanding" in a.reasoning


def test_irinotecan_names_what_would_reopen_it():
    a = ADJUDICATIONS["benefit:pgx:irinotecan_dosing"]
    assert any("Reopenable" in x for x in a.residual_limitations)


# ── warfarin: the outcome question decides the cost question ─────────

def test_warfarin_refuses_because_nothing_is_monetisable():
    a = ADJUDICATIONS["benefit:pgx:warfarin_dosing"]
    assert a.endpoint is TerminalEndpoint.VALIDATED_REFUSAL
    assert a.monetisable_outcome.startswith("none")
    assert "INR" in a.monetisable_outcome


def test_warfarin_records_that_a_shared_registry_creates_the_temptation():
    """The error becomes available exactly when the number does."""
    a = ADJUDICATIONS["benefit:pgx:warfarin_dosing"]
    assert "shared registry" in a.reasoning
    assert "non-significant" in a.reasoning


def test_warfarin_retires_cost_and_utility_without_satisfying_them():
    a = ADJUDICATIONS["benefit:pgx:warfarin_dosing"]
    assert set(a.retires_blockers) == {"COST", "UTILITY"}
    assert not a.endpoint.carries_a_number


# ── clopidogrel: one decision, two models ───────────────────────────

def test_clopidogrel_scenario_is_absorbed_not_counted_twice():
    a = ADJUDICATIONS["benefit:pgx:clopidogrel"]
    assert a.endpoint is TerminalEndpoint.ABSORBED_AS_ALTERNATE
    assert a.aggregation_role is AggregationRole.BENCHMARK_ALTERNATE
    assert not a.aggregation_role.enters_subtotal


def test_only_primary_roles_may_aggregate():
    assert AggregationRole.PRIMARY.enters_subtotal
    for r in (AggregationRole.BENCHMARK_ALTERNATE,
              AggregationRole.NON_AGGREGATABLE):
        assert not r.enters_subtotal


def test_clopidogrel_uncertainty_is_retired_by_a_published_result():
    """Not by inventing a distribution for the scenario arm."""
    a = ADJUDICATIONS["benefit:pgx:clopidogrel"]
    assert "UNCERTAINTY" in a.retires_blockers
    assert "inventing a distribution" in a.reasoning


# ── the sprint is not finished ───────────────────────────────────────

def test_every_formerly_open_pathway_is_now_adjudicated():
    """The closure invariant. This asserted two remaining, then one,
    and now none."""
    assert still_open() == ()


def test_the_audit_reports_full_closure():
    a = audit()
    assert a["open_at_sprint_start"] == 5
    assert a["adjudicated"] == 5
    assert a["still_open"] == ()


def test_hboc_closed_on_a_blocker_the_dashboard_had_fabricated():
    """Its UNCERTAINTY blocker was appended by our own derivation to
    any scenario row lacking another blocker. The row in fact carried
    published probabilistic uncertainty all along."""
    a = ADJUDICATIONS["benefit:monogenic:hboc_management"]
    assert a.endpoint is TerminalEndpoint.VALIDATED_SCENARIO_NUMERIC
    assert "UNCERTAINTY" in a.retires_blockers
    assert "artifact of our own" in a.reasoning.lower()
    assert "96.5%" in " ".join(a.evidence)


def test_hboc_real_limitation_is_structural_not_rebasable():
    """UK payer, 2021 GBP, 3.5% against a US 3% reference case, and a
    negative ratio that means dominance. None of that is a price-year
    problem."""
    a = ADJUDICATIONS["benefit:monogenic:hboc_management"]
    assert "not rebasable" in a.reasoning or "none of it is" in a.reasoning
    assert any("dominance, not a cost per QALY" in x
               for x in a.residual_limitations)


def test_hboc_will_not_double_count_against_brca1():
    a = ADJUDICATIONS["benefit:monogenic:hboc_management"]
    assert a.aggregation_role is AggregationRole.BENCHMARK_ALTERNATE
    assert not a.aggregation_role.enters_subtotal
    assert any("supersede" in x for x in a.residual_limitations)


def test_cftr_closes_as_cost_consequence_and_nothing_more():
    a = ADJUDICATIONS["benefit:reproductive:cftr_partner_screening"]
    assert a.endpoint is (
        TerminalEndpoint.VALIDATED_REPRODUCTIVE_COST_CONSEQUENCE_NUMERIC)
    assert a.endpoint.carries_a_number
    assert "testing cascade" in a.monetisable_outcome
    # no health outcome is monetized, and that is a principle rather
    # than a missing number
    assert "refused on principle" in a.reasoning
    assert "avoided affected birth" in a.reasoning


def test_cftr_reports_the_unpriced_counselling_as_a_lower_bound():
    """A component that cannot be priced is reported as UNPRICED, never
    as zero -- otherwise the cascade cost looks complete."""
    a = ADJUDICATIONS["benefit:reproductive:cftr_partner_screening"]
    assert any("UNPRICED rather than as zero" in x
               for x in a.residual_limitations)
    assert any("LOWER BOUND" in x for x in a.residual_limitations)


def test_cftr_records_that_nobody_actually_pays_these_rates():
    """Medicare administered rates used as a price proxy for a
    reproductive-age population that is not Medicare-eligible."""
    a = ADJUDICATIONS["benefit:reproductive:cftr_partner_screening"]
    assert any("not Medicare-eligible" in x for x in a.residual_limitations)


def test_cftr_transportability_was_retired_by_replacement_not_adjustment():
    """A foreign fee schedule is a different resource-and-price bundle,
    not the same one in another currency."""
    a = ADJUDICATIONS["benefit:reproductive:cftr_partner_screening"]
    assert "TRANSPORTABILITY" in a.retires_blockers
    assert any("REPLACEMENT, not adjustment" in e for e in a.evidence)


# ── moot is not satisfied ────────────────────────────────────────────

def test_every_retired_blocker_says_how_it_was_retired():
    from econ.open_pathway_adjudication import BlockerDisposition
    for a in ADJUDICATIONS.values():
        for b in a.retires_blockers:
            assert b in a.blocker_dispositions, (a.economic_pathway_id, b)
            assert isinstance(a.blocker_dispositions[b], BlockerDisposition)


def test_retiring_a_blocker_without_saying_how_is_refused():
    from econ.open_pathway_adjudication import BlockerDisposition
    with pytest.raises(ValueError, match="without saying HOW"):
        Adjudication(
            economic_pathway_id="x",
            endpoint=TerminalEndpoint.VALIDATED_REFUSAL,
            effect_verdict=EffectVerdict.EFFECT_NOT_ESTABLISHED,
            aggregation_role=AggregationRole.NON_AGGREGATABLE,
            retires_blockers=("COST",), blocker_dispositions={},
            monetisable_outcome="none", evidence=("e",),
            reasoning="r" * 100)


def test_most_retirements_were_moot_not_satisfied():
    """The portfolio did not acquire the evidence it was missing. Seven
    blockers became irrelevant because an upstream gate failed, and
    calling those 'resolved' would claim evidence we do not have."""
    a = audit()
    assert a["blocker_dispositions"]["MOOT_DOWNSTREAM"] > \
        a["blocker_dispositions"]["SATISFIED"]
    assert a["evidence_actually_obtained"] == 4


def test_only_cftr_and_clopidogrel_actually_gained_evidence():
    from econ.open_pathway_adjudication import BlockerDisposition as D
    gained = {p for p, a in ADJUDICATIONS.items()
              for d in a.blocker_dispositions.values()
              if d is D.SATISFIED}
    assert gained == {"benefit:reproductive:cftr_partner_screening",
                      "benefit:pgx:clopidogrel",
                      "benefit:pgx:irinotecan_dosing"}


def test_the_fabricated_blocker_is_recorded_as_never_a_blocker():
    """HBOC's uncertainty was a derivation artifact, not a gap that
    got filled. Labeling it SATISFIED would misreport our own bug as
    a research success."""
    from econ.open_pathway_adjudication import BlockerDisposition as D
    a = ADJUDICATIONS["benefit:monogenic:hboc_management"]
    assert a.blocker_dispositions["UNCERTAINTY"] is D.NEVER_A_BLOCKER


def test_the_gate_order_puts_effect_above_cost():
    """An upstream failure makes every gate below it moot."""
    from econ.open_pathway_adjudication import GATE_ORDER
    assert GATE_ORDER.index("CLINICAL_EFFECT") < GATE_ORDER.index("COST")
    assert GATE_ORDER.index("COST") < GATE_ORDER.index("UNCERTAINTY")
