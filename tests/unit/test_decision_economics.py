# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Decision-level economics: information sets, attribution, and fail-closed gaps."""

import random

import pytest

from econ.decision_economics import (Action, CandidateInformation, Decision,
                                     EconomicStatus, InformationSet, Valuation)
from econ.parameters import params as _params
from econ.value_kind import NonAdditiveError, ValueKind, total


def _val(v0, vg, vb, vgb):
    return Valuation({InformationSet.NONE: v0, InformationSet.GENOME: vg,
                      InformationSet.BLOODWORK: vb, InformationSet.BOTH: vgb})


# ── the attribution algebra ───────────────────────────────────────────────

def test_the_symmetric_attribution_adds_to_the_joint_value_identically():
    """Algebraic, not approximate. Averaging the two arrival orders makes the
    V(G) and V(B) terms cancel exactly, so this holds for every lattice --
    checked over random ones rather than a chosen example."""
    rng = random.Random(20260918)
    for _ in range(2000):
        v = _val(*(rng.uniform(-5_000, 5_000) for _ in range(4)))
        s = v.symmetric_attribution
        assert s["genome"] + s["bloodwork"] == \
            pytest.approx(v.joint_information_value, abs=1e-9)
        # And the figures a report would actually print must add up too.
        # `bloodwork` is computed as the residual, so the adding-up half is an
        # identity and proves nothing on its own; the load-bearing assertion is
        # that each displayed share is its exact share rounded. Without this,
        # doubling the genome share would still "add up" and still pass.
        shown = v.symmetric_attribution_for_display()
        assert shown["genome"] + shown["bloodwork"] == \
            pytest.approx(round(v.joint_information_value, 2), abs=1e-9)
        assert shown["genome"] == pytest.approx(round(s["genome"], 2), abs=1e-9)
        assert shown["bloodwork"] == pytest.approx(round(s["bloodwork"], 2),
                                                   abs=0.011)


def test_the_two_conditional_values_generally_do_not_add_to_the_joint_value():
    """Which is why they must never be summed. The shortfall is the interaction
    term, and it is reported rather than hidden."""
    v = _val(0.0, 100.0, 60.0, 150.0)
    assert v.iv_genome_given_bloodwork == 90.0
    assert v.iv_bloodwork_given_genome == 50.0
    assert v.joint_information_value == 150.0
    assert v.interaction == -10.0
    assert v.iv_genome_given_bloodwork + v.iv_bloodwork_given_genome != \
        v.joint_information_value


def test_conditionals_do_add_up_only_when_the_inputs_do_not_interact():
    """Positive control on the interaction term: build an additive lattice and
    it goes to zero, so a non-zero reading means something real."""
    v = _val(0.0, 100.0, 60.0, 160.0)
    assert v.interaction == 0.0
    assert v.symmetric_attribution == {"genome": 100.0, "bloodwork": 60.0}


def test_a_broken_symmetric_formula_would_violate_the_identity(monkeypatch):
    """Mutation control, and it must mutate something.

    This previously did arithmetic on the four constants the test itself
    supplied and never called `symmetric_attribution` at all -- so replacing
    that property's body with `{"genome": 0.0, "bloodwork": 0.0}` would have
    left it green. It now patches the real property and asserts the identity
    check above would catch it.
    """
    v = _val(0.0, 100.0, 60.0, 150.0)
    assert v.symmetric_attribution["genome"] + \
        v.symmetric_attribution["bloodwork"] == \
        pytest.approx(v.joint_information_value, abs=1e-9)

    # Keep only one arrival order instead of averaging the two.
    monkeypatch.setattr(
        type(v), "symmetric_attribution",
        property(lambda self: {
            "genome": self.v(InformationSet.GENOME) - self.v(InformationSet.NONE),
            "bloodwork": self.v(InformationSet.BLOODWORK) - self.v(InformationSet.NONE)}))
    broken = v.symmetric_attribution
    assert broken["genome"] + broken["bloodwork"] != \
        pytest.approx(v.joint_information_value, abs=1e-9), (
        "the one-order formula still adds up, so this lattice cannot "
        "distinguish the correct decomposition from a wrong one")


def test_an_incomplete_lattice_yields_no_attribution_rather_than_a_partial_one():
    v = Valuation({InformationSet.NONE: 0.0, InformationSet.GENOME: 100.0},
                  reasons={InformationSet.BOTH: "no bloodwork on record"})
    assert v.is_complete is False
    assert v.symmetric_attribution is None
    assert v.iv_genome_given_bloodwork is None
    assert v.interaction is None


# ── actions and pricing ───────────────────────────────────────────────────

def _decision(**kw):
    base = dict(
        decision_id="d", decision_name="test decision",
        candidate_actions=(Action("none", "do nothing", cost=0.0, qaly=0.0),
                           Action("act", "act", cost=500.0, qaly=0.02)),
        valuation=_val(0.0, 100.0, 60.0, 150.0))
    base.update(kw)
    return Decision(**base)


def test_a_fully_priced_action_set_yields_a_best_action_and_a_value():
    d = _decision()
    assert d.current_best_action.action_id == "act"
    # 0.02 QALY x the one threshold (118,891.36, 2026 dollars) - $500: 1,877.83 (was 1,500.00 at 100,000, x1.18891 on the QALY term only;
    # the $500 cost is a round assumption with no stated year and does not move)
    expected = round(0.02 * _params.value("wtp_per_qaly") - 500.0, 2)
    assert d.current_expected_nmb == expected == 1_877.83
    assert d.action_value == expected


def test_an_unsourced_cost_makes_the_whole_decision_unpriceable():
    """The HFE and reproductive failure mode. An action whose benefit is
    modeled and whose cost is missing must not be maximized over -- the
    unpriced option might have been the best one."""
    d = _decision(candidate_actions=(
        Action("none", "do nothing", cost=0.0, qaly=0.0),
        Action("treat", "phlebotomy", cost=0.0, qaly=0.2,
               unsourced_costs=("therapeutic phlebotomy cost",))),
        economic_status=EconomicStatus.ACTION_MODEL_INCOMPLETE,
        status_detail="phlebotomy cost unsourced")
    assert d.current_best_action is None
    assert d.current_expected_nmb is None
    assert d.action_value is None
    assert d.unsourced_costs == ("therapeutic phlebotomy cost",)


def test_an_unpriced_decision_emits_a_reasoned_claim_not_a_zero():
    d = _decision(candidate_actions=(
        Action("treat", "phlebotomy", cost=0.0, qaly=0.2,
               unsourced_costs=("therapeutic phlebotomy cost",)),),
        economic_status=EconomicStatus.ACTION_MODEL_INCOMPLETE,
        status_detail="phlebotomy cost unsourced")
    action_claim = [c for c in d.claims() if c.kind is ValueKind.ACTION_VALUE][0]
    assert action_claim.amount is None
    assert action_claim.status == "ACTION_MODEL_INCOMPLETE"
    assert "phlebotomy" in action_claim.reason


# ── the release-blocking invariant, through a real decision ───────────────

def test_a_decisions_own_action_and_information_value_cannot_be_summed():
    with pytest.raises(NonAdditiveError, match="same dollars"):
        total(_decision().claims())


def test_two_decisions_aggregate_without_complaint():
    claims = [c for c in _decision(decision_id="a").claims()
              if c.kind is ValueKind.ACTION_VALUE]
    claims += [c for c in _decision(decision_id="b").claims()
               if c.kind is ValueKind.INFORMATION_VALUE]
    # 1,877.83 (action value, was 1,500.00) + 150.00 (information value, a difference of the 0-100-60-150 fixture: no threshold in it)
    assert total(claims) == 1_877.83 + 150.0 == 2_027.83


# ── candidate information ─────────────────────────────────────────────────

def test_net_information_value_needs_every_term_and_will_not_assume_zero():
    """An unsourced downstream cost treated as zero is the precise error this
    module exists to prevent, so the net value stays None until it is known."""
    c = CandidateInformation("t", "panel", test_cost=300.0, evsi=1_000.0)
    assert c.expected_downstream_cost is None
    assert c.net_information_value is None
    priced = CandidateInformation("t", "panel", test_cost=300.0, evsi=1_000.0,
                                  expected_downstream_cost=200.0)
    assert priced.net_information_value == 500.0


def test_a_blocked_candidate_serialises_null_and_names_its_blocker():
    c = CandidateInformation(
        "ferritin", "repeat ferritin",
        status=EconomicStatus.NO_PREDICTIVE_DISTRIBUTION,
        blocker="no within-person variability term exists for ferritin")
    out = c.as_dict()
    assert out["evsi"] is None and out["net_information_value"] is None
    assert out["status"] == "no_predictive_distribution"
    assert "within-person" in out["blocker"]
    assert 0 not in (out["evsi"], out["net_information_value"])


def test_the_serialised_decision_never_emits_zero_for_an_unknown():
    d = _decision(candidate_actions=(
        Action("treat", "phlebotomy", cost=0.0, qaly=0.2,
               unsourced_costs=("cost",)),),
        economic_status=EconomicStatus.ACTION_MODEL_INCOMPLETE,
        status_detail="unsourced")
    out = d.as_dict()
    assert out["action_value_nmb"] is None
    assert out["current_expected_nmb"] is None
    assert out["economic_status"] == "action_model_incomplete"
    assert out["attribution_note"] is not None
