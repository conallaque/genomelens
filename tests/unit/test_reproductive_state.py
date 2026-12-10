# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Reproductive context changes the decision pathway, not the price tag.

THE DEFECT THIS CLOSES. `core/clinical_state_context.py` can finally
represent "carrier, partner negative on a panel" -- the field whose absence
made a carrier result uninterpretable -- and nothing consumed it. A CFTR
carrier result therefore rendered identically for someone who is not planning
a pregnancy, someone actively planning with an untested partner, and someone
whose partner has already screened negative. Those are three different
clinical situations, one of which carries a decision that has to be made this
month, and the engine could not tell them apart.

The three states below are MUTUALLY EXCLUSIVE positions on ONE pathway
sharing ONE benefit id, exactly like `econ/expression_state.py`. A
longitudinal model moves between them; nothing ever sums them.

AND NO DOLLAR FIGURE MOVES. `econ/reproductive_canonical.py` records what
happened the last time this repo priced an averted CF birth: three tables,
$300,000, $300,000 and $7,718,929 for the same outcome. So the value of the
averted birth stays REFUSED in every state here, and the state machine is
still required to work. These tests assert on the returned objects, not on
docstrings.
"""
from __future__ import annotations

import inspect
import pathlib

import pytest

from core.clinical_state_context import (
    EMPTY_REPRODUCTIVE,
    ClinicalStateContext,
    PartnerTestingStatus,
    ReproductiveContext,
    ReproductivePlanning,
    TemporalContext,
)
from econ.reproductive_canonical import CFTR_RECORD
from econ.reproductive_state import (
    CFTR_REPRODUCTIVE_SPEC,
    REPRODUCTIVE_ARM,
    REPRODUCTIVE_BENEFICIARY,
    DecisionOpportunity,
    Inheritance,
    ReproductiveDecisionState,
    ReproductivePathwaySpec,
    RiskDirection,
    ValueStanding,
    resolve_reproductive_state,
    transition_demo,
)
from econ.value_of_knowing_earlier import MODELED
from tools.dev.pipeline_source import run_source

_TODAY = "2026-09-11"
_PANEL = "CFTR expanded panel (ACMG-23 minimum)"


def _ctx(rc: ReproductiveContext = EMPTY_REPRODUCTIVE) -> ClinicalStateContext:
    """One synthetic person. Only the reproductive modality ever varies."""
    return ClinicalStateContext(
        sample_id="SYN", age_years=31.0, sex="F", is_scenario=True,
        temporal=TemporalContext(analysis_date=_TODAY),
        reproductive=rc)


def _resolve(rc: ReproductiveContext = EMPTY_REPRODUCTIVE,
             spec: ReproductivePathwaySpec = CFTR_REPRODUCTIVE_SPEC):
    return resolve_reproductive_state(spec, _ctx(rc))


def _planning(partner: PartnerTestingStatus,
              panel: str = "") -> ReproductiveContext:
    return ReproductiveContext(planning=ReproductivePlanning.ACTIVELY_PLANNING,
                               partner_testing=partner, partner_panel=panel,
                               source="synthetic fixture")


# ══════════════════════════════════════════════════════════════════════════
# The three mandated transitions
# ══════════════════════════════════════════════════════════════════════════

def test_carrier_with_no_reproductive_context_is_future_and_conditional() -> None:
    """STATE 1. Never zero and never booked.

    A carrier result for someone whose plans nobody asked about is not
    worthless -- it is the single most re-triggerable finding in a genome.
    The honest output is a conditional value with its trigger named, which is
    what `ValueRealizationState.CONDITIONAL_ON_FAMILY_PLANNING` exists for.
    """
    r = _resolve()
    assert r.state is ReproductiveDecisionState.FUTURE_CONDITIONAL
    assert not r.decision.is_current
    assert r.decision is DecisionOpportunity.REVISIT_IF_PLANS_CHANGE

    v = r.value
    assert v.standing is ValueStanding.LATENT_FUTURE
    assert v.standing.rank > ValueStanding.NONE.rank, "not zero"
    assert v.realization.is_conditional
    assert not v.realization.bookable_as_present_value
    assert not v.bookable
    # "never zero" in the literal sense the repo means it: a null, not a 0.0.
    assert v.expected_present_value.value is None
    assert v.expected_present_value.status != MODELED
    assert v.expected_present_value.reason


def test_actively_planning_with_untested_partner_is_a_current_decision() -> None:
    """STATE 2. The same finding, and now something has to be decided."""
    r = _resolve(_planning(PartnerTestingStatus.NOT_TESTED))
    assert r.state is ReproductiveDecisionState.PARTNER_TESTING_INDICATED
    assert r.decision is DecisionOpportunity.OFFER_PARTNER_CARRIER_TESTING
    assert r.decision.is_current
    assert r.value.standing is ValueStanding.CURRENT_DECISION
    assert r.context.planning.decision_is_live
    assert r.context.partner_testing.testing_decision_available
    assert r.residual_risk.direction is RiskDirection.UNCHANGED


def test_partner_negative_on_a_named_panel_is_a_different_residual_state() -> None:
    """STATE 3. Reduced, and reduced is not eliminated."""
    r = _resolve(_planning(PartnerTestingStatus.NEGATIVE_ON_PANEL, _PANEL))
    untested = _resolve(_planning(PartnerTestingStatus.NOT_TESTED))

    assert r.state is ReproductiveDecisionState.RESIDUAL_RISK_AFTER_NEGATIVE_PANEL
    assert r.state is not untested.state
    assert r.residual_risk.direction is RiskDirection.REDUCED_NOT_ELIMINATED
    assert untested.residual_risk.direction is RiskDirection.UNCHANGED
    assert not r.residual_risk.eliminated
    assert r.residual_risk.panel_named and r.residual_risk.panel == _PANEL


# ══════════════════════════════════════════════════════════════════════════
# Unknown is not negative
# ══════════════════════════════════════════════════════════════════════════

def test_not_recorded_is_not_not_planning() -> None:
    """THE INVARIANT THE WHOLE CONTEXT LAYER IS BUILT ON.

    Silence is not a decision. Only a RECORDED "not planning" may support a
    negative conclusion; an unasked question may not.
    """
    unknown = _resolve(ReproductiveContext(
        planning=ReproductivePlanning.NOT_RECORDED))
    declared = _resolve(ReproductiveContext(
        planning=ReproductivePlanning.NOT_PLANNING, source="intake form"))

    assert unknown.state is not declared.state
    assert unknown.state is ReproductiveDecisionState.FUTURE_CONDITIONAL
    assert declared.state is ReproductiveDecisionState.NO_LIVE_DECISION

    assert not unknown.state.supports_negative_conclusion
    assert declared.state.supports_negative_conclusion

    # And the unknown state is not the cheaper one by default.
    assert unknown.value.standing.rank > declared.value.standing.rank
    # Neither is zero: plans change, and the finding does not.
    assert declared.value.standing.rank > ValueStanding.NONE.rank


def test_declined_and_pending_differ_from_not_tested() -> None:
    """Three unresolved partner statuses, three different next actions.

    `PartnerTestingStatus.testing_decision_available` is True for NOT_TESTED
    and PENDING and False for DECLINED, and collapsing the three would tell a
    couple awaiting a result to go and get tested.
    """
    not_tested = _resolve(_planning(PartnerTestingStatus.NOT_TESTED))
    pending = _resolve(_planning(PartnerTestingStatus.PENDING))
    declined = _resolve(_planning(PartnerTestingStatus.DECLINED))

    states = {not_tested.state, pending.state, declined.state}
    assert len(states) == 3, "three distinct decision states"
    assert pending.state is ReproductiveDecisionState.PARTNER_TESTING_IN_PROGRESS
    assert declined.state is ReproductiveDecisionState.PARTNER_TESTING_DECLINED

    decisions = {not_tested.decision, pending.decision, declined.decision}
    assert len(decisions) == 3
    assert pending.decision is DecisionOpportunity.AWAIT_PENDING_PARTNER_RESULT
    assert (declined.decision
            is DecisionOpportunity.REVISIT_DECLINED_PARTNER_TESTING)

    # None of the three resolves risk, so the prior still stands for all.
    for r in (not_tested, pending, declined):
        assert r.residual_risk.direction is RiskDirection.UNCHANGED
        assert not r.state.partner_status_resolved


# ══════════════════════════════════════════════════════════════════════════
# MORE DATA MUST BE ABLE TO REDUCE VALUE
# ══════════════════════════════════════════════════════════════════════════

def test_partner_negative_reduces_value_it_does_not_increase_it() -> None:
    """MANDATORY. A negative partner panel is information that makes the
    pathway worth LESS, and an engine that cannot go down is a sales sheet.

    The falsifiable form is arithmetic rather than a ranking someone chose:
    the prior P(partner carrier) is the registered ancestry-specific carrier
    frequency, the posterior is bounded ABOVE by that prior because a
    negative test cannot raise a carrier probability, and the posterior
    itself is refused because no panel detection rate is registered anywhere
    in this repo.
    """
    untested = _resolve(_planning(PartnerTestingStatus.NOT_TESTED))
    negative = _resolve(_planning(PartnerTestingStatus.NEGATIVE_ON_PANEL,
                                  _PANEL))

    # 1. the ordinal standing goes DOWN
    assert negative.value.standing.rank < untested.value.standing.rank
    assert negative.value.standing is ValueStanding.REDUCED_AFTER_PARTNER_NEGATIVE

    # 2. the probability that carries every component goes DOWN
    prior = negative.residual_risk.prior_partner_carrier
    bound = negative.residual_risk.posterior_upper_bound
    assert prior.status == MODELED
    assert prior.value == CFTR_RECORD.probability.partner_carrier
    assert bound.value == prior.value
    assert negative.residual_risk.bound_is_strict, "strictly below the prior"

    # 3. and the magnitude is REFUSED, not guessed
    posterior = negative.residual_risk.posterior_partner_carrier
    assert posterior.status != MODELED and posterior.value is None
    assert "detection rate" in posterior.reason.lower()

    # 4. nothing went up
    assert negative.value.expected_present_value.value is None
    assert untested.value.expected_present_value.value is None


def test_partner_negative_on_an_unnamed_panel_supports_no_residual_figure() -> None:
    """An unnamed panel is itself a finding.

    `ReproductiveContext.partner_panel` documents it: "a negative is only as
    good as its panel, and an unnamed panel cannot support a residual-risk
    figure". So the direction is not even REDUCED -- it is unassessable, and
    the current decision becomes getting hold of the report.
    """
    r = _resolve(_planning(PartnerTestingStatus.NEGATIVE_ON_PANEL, ""))
    rr = r.residual_risk

    assert not rr.panel_named
    assert rr.direction is RiskDirection.NOT_ASSESSABLE
    assert rr.direction is not RiskDirection.REDUCED_NOT_ELIMINATED
    assert not rr.bound_is_strict, "no reduction can be claimed"
    assert rr.posterior_partner_carrier.value is None
    assert any("panel" in f.lower() and "name" in f.lower() for f in r.findings)
    assert r.decision is DecisionOpportunity.IDENTIFY_PARTNER_PANEL
    assert r.decision.is_current

    # It must not read as MORE valuable than a properly named negative.
    named = _resolve(_planning(PartnerTestingStatus.NEGATIVE_ON_PANEL, _PANEL))
    assert r.value.standing.rank <= _resolve(
        _planning(PartnerTestingStatus.NOT_TESTED)).value.standing.rank
    assert named.state is r.state, "same canonical state, different assessment"


def test_residual_risk_is_never_eliminated_in_any_state() -> None:
    for partner in PartnerTestingStatus:
        r = _resolve(_planning(partner, _PANEL))
        assert not r.residual_risk.eliminated


# ══════════════════════════════════════════════════════════════════════════
# One benefit, one beneficiary, never additive
# ══════════════════════════════════════════════════════════════════════════

def test_one_benefit_id_is_preserved_across_all_three_states() -> None:
    """`econ/cross_modal.py` dedups on exact string equality over a tuple
    containing this id, so a second spelling shares no bucket and both
    survive. One clinical action -- partner carrier screening and the
    reproductive options that follow -- is one id in every state."""
    rs = transition_demo()
    assert len(rs) == 3
    assert {r.benefit_id for r in rs} == {
        "benefit:reproductive:cftr_partner_screening"}
    assert {r.value.benefit_id for r in rs} == {r.benefit_id for r in rs}
    # And the id is the one the existing ledger rows already book against. `build_ledger` builds those rows, and since
    # 2026-11-16 it lives in `econ/audit/frontier_ledger.py` (the frontier tool imports it), so read the file defining it.
    import tools.coverage_frontier_v5 as v5
    src = pathlib.Path(inspect.getsourcefile(v5.build_ledger)).read_text(encoding="utf-8")
    assert "benefit:reproductive:cftr_partner_screening" in src


def test_the_beneficiary_is_never_the_tested_individual() -> None:
    """`econ/value_mechanism.py` makes this structural: reproductive value
    has a different beneficiary and therefore does not aggregate."""
    for r in transition_demo():
        assert r.value.beneficiary == REPRODUCTIVE_BENEFICIARY
        assert r.value.beneficiary != "individual"
        assert r.value.analysis_arm == REPRODUCTIVE_ARM
        assert r.value.dedup_key == (r.benefit_id, REPRODUCTIVE_ARM,
                                     REPRODUCTIVE_BENEFICIARY)


def test_reproductive_value_is_never_additive_to_the_reference_case() -> None:
    """Hooked into the existing mechanism rather than re-declared.

    `ValueMechanism.REPRODUCTIVE.aggregates_into_individual_health` is the
    typed half; `pipeline.py`'s `"additive_to_reference_case": False` is the
    serialized half. Both must hold for every state, including the one where
    a partner has tested positive and the stakes are highest.
    """
    from econ.value_mechanism import ValueMechanism

    for partner in PartnerTestingStatus:
        for planning in ReproductivePlanning:
            r = _resolve(ReproductiveContext(planning=planning,
                                             partner_testing=partner,
                                             partner_panel=_PANEL))
            assert r.value.additive_to_reference_case is False
            assert r.as_dict()["additive_to_reference_case"] is False
            assert not ValueMechanism.REPRODUCTIVE.\
                aggregates_into_individual_health


def test_the_serialized_key_matches_the_one_pipeline_already_emits() -> None:
    """`tests/unit/test_separate_arms_render.py` asserts on that literal
    string, so a near-miss spelling here would be invisible to it."""
    assert "additive_to_reference_case" in _resolve().as_dict()
    src = run_source()
    assert '"additive_to_reference_case": False' in src


# ══════════════════════════════════════════════════════════════════════════
# No QALY, no life-year, no invented dollar
# ══════════════════════════════════════════════════════════════════════════

def test_no_qaly_or_life_year_is_manufactured_in_any_state() -> None:
    """Asserted on the returned objects, across the whole state space.

    `econ/reproductive_canonical.py` priced one averted CF birth at $300,000
    in two tables and $7,718,929 in a third. Averted-affected-birth QALYs are
    the contested construct at the center of that, so this module emits none.
    """
    for partner in PartnerTestingStatus:
        for planning in ReproductivePlanning:
            r = _resolve(ReproductiveContext(planning=planning,
                                             partner_testing=partner,
                                             partner_panel=_PANEL))
            v = r.value
            for q in (v.qalys, v.life_years, v.expected_present_value):
                assert q.value is None
                assert q.status != MODELED
                assert q.reason, "a refusal must say why"
            d = r.as_dict()
            assert d["value"]["qalys"]["value"] is None
            assert d["value"]["life_years"]["value"] is None


def test_the_value_type_refuses_to_hold_a_qaly_at_all() -> None:
    """Structural, not a convention someone can forget."""
    from econ.reproductive_state import ReproductiveValueStatement
    from econ.value_of_knowing_earlier import modeled, refused

    base = _resolve().value
    with pytest.raises(ValueError):
        ReproductiveValueStatement(
            benefit_id=base.benefit_id, standing=base.standing,
            realization=base.realization,
            expected_present_value=refused("no"),
            qalys=modeled(0.75, "made up"), life_years=refused("no"))
    with pytest.raises(ValueError):
        ReproductiveValueStatement(
            benefit_id=base.benefit_id, standing=base.standing,
            realization=base.realization,
            expected_present_value=modeled(812_000.0, "made up"),
            qalys=refused("no"), life_years=refused("no"))


def test_decision_costs_keep_their_evidence_tiers_and_are_not_summed() -> None:
    """`scenarios()` sets the house style: name what you count rather than
    scale an aggregate. $386.75 is a published cost and $400 is an uncited
    assumption; adding them launders the second into the first."""
    r = _resolve(_planning(PartnerTestingStatus.NOT_TESTED))
    comps = r.value.decision_cost_components
    assert comps, "the current decision has a registered cost"
    labels = {c.label for c in comps}
    assert "partner_carrier_screening" in labels
    tiers = {c.tier for c in comps}
    assert len(tiers) > 1, "tiers are carried, not blended"
    screening = next(c for c in comps if c.label == "partner_carrier_screening")
    assert screening.amount.status == MODELED
    assert "PMID:36789890" in screening.source_ids
    registered = next(c for c in CFTR_RECORD.decision_costs
                      if c.label == "partner_carrier_screening")
    # in the price year's dollars: the typed 2023 amount restated (review 2026-11-18, L2-03)
    assert screening.amount.value == registered.present_value(CFTR_RECORD.discount_rate_costs)
    assert not hasattr(r.value, "decision_cost_total")

    # No forward-looking screening cost once the partner has already screened.
    done = _resolve(_planning(PartnerTestingStatus.NEGATIVE_ON_PANEL, _PANEL))
    assert done.value.decision_cost_components == ()


# ══════════════════════════════════════════════════════════════════════════
# One pathway: exclusive states, never summed
# ══════════════════════════════════════════════════════════════════════════

def test_the_three_states_are_exclusive_positions_on_one_pathway() -> None:
    rs = transition_demo()
    assert len({r.state for r in rs}) == 3
    # One finding throughout: the contexts differ in the reproductive
    # modality and in nothing else.
    assert len({r.spec for r in rs}) == 1
    assert len({(c.sample_id, c.age_years, c.sex, c.genomic_findings)
                for c in (r.clinical_context for r in rs)}) == 1
    assert all(r.modality_changed == ("reproductive",) for r in rs[1:])


def test_states_are_not_summable() -> None:
    """No aggregate exists to be summed by accident."""
    rs = transition_demo()
    assert all(not r.value.bookable for r in rs)
    assert all(r.value.expected_present_value.value is None for r in rs)
    with pytest.raises(TypeError):
        sum(r.value for r in rs)  # type: ignore[misc]


def test_resolution_reports_every_required_column() -> None:
    """finding, context, canonical state, decision, comparator, value."""
    for r in transition_demo():
        d = r.as_dict()
        for key in ("finding", "context", "state", "decision",
                    "usual_care_comparator", "value", "residual_risk",
                    "benefit_id", "additive_to_reference_case", "reason"):
            assert key in d, key
        assert d["usual_care_comparator"], "a comparator is mandatory"
        assert d["reason"]


# ══════════════════════════════════════════════════════════════════════════
# Generic before specific
# ══════════════════════════════════════════════════════════════════════════

#: Deliberately synthetic and deliberately NOT a real gene. Registering a
#: real X-linked pathway would need a carrier frequency, and none is
#: registered in this repo -- inventing one under the banner of "generic
#: first" is the failure mode this fixture avoids.
_XL_SPEC = ReproductivePathwaySpec(
    pathway_id="pathway:synthetic:xl_demo",
    benefit_id="benefit:reproductive:synthetic_xl_demo",
    gene="SYNTHETIC-XL",
    condition="synthetic X-linked recessive condition",
    inheritance=Inheritance.X_LINKED,
    carrier_genotype_label="heterozygous carrier, synthetic fixture",
)


def test_x_linked_carrier_does_not_route_through_partner_testing() -> None:
    """A female X-linked carrier's sons are at risk whatever the partner
    carries, so 'test the partner' is the wrong action and a mechanism that
    emitted it would be wrong generically, not just for this fixture."""
    assert not Inheritance.X_LINKED.partner_status_determines_risk
    assert Inheritance.AUTOSOMAL_RECESSIVE.partner_status_determines_risk

    r = resolve_reproductive_state(_XL_SPEC,
                                   _ctx(_planning(PartnerTestingStatus.NOT_TESTED)))
    assert r.state is ReproductiveDecisionState.PARTNER_STATUS_NOT_DETERMINATIVE
    assert r.decision is DecisionOpportunity.REPRODUCTIVE_OPTIONS_COUNSELLING
    assert r.decision.is_current
    assert r.benefit_id == "benefit:reproductive:synthetic_xl_demo"


def test_a_pathway_with_no_registered_record_refuses_the_prior() -> None:
    """No canonical record, no carrier frequency, no number. The state
    machine still resolves -- which is the point."""
    r = resolve_reproductive_state(
        _XL_SPEC, _ctx(_planning(PartnerTestingStatus.NEGATIVE_ON_PANEL,
                                 "synthetic panel")))
    assert r.residual_risk.prior_partner_carrier.status != MODELED
    assert r.residual_risk.prior_partner_carrier.value is None
    assert r.state is not ReproductiveDecisionState.NOT_APPLICABLE


def test_absent_carrier_finding_is_not_applicable() -> None:
    r = resolve_reproductive_state(CFTR_REPRODUCTIVE_SPEC,
                                   _ctx(_planning(PartnerTestingStatus.NOT_TESTED)),
                                   carrier_finding_present=False)
    assert r.state is ReproductiveDecisionState.NOT_APPLICABLE
    assert r.decision is DecisionOpportunity.NONE
    assert not r.decision.is_current
    assert r.value.standing is ValueStanding.NONE
    assert r.residual_risk.direction is RiskDirection.NOT_ASSESSED


def test_the_prior_comes_from_the_canonical_record_not_a_new_table() -> None:
    """`econ/reproductive_canonical.py` collapsed three overlapping tables
    and its docstring says why. This module reads that record; it does not
    become a fourth."""
    r = _resolve(_planning(PartnerTestingStatus.NOT_TESTED))
    prior = r.residual_risk.prior_partner_carrier
    assert prior.value == CFTR_RECORD.probability.partner_carrier
    assert CFTR_RECORD.probability.partner_carrier_basis in prior.provenance

    import econ.reproductive_state as mod
    src = pathlib.Path(mod.__file__).read_text(encoding="utf-8")
    assert "0.04" not in src, "the frequency is read, never restated"
