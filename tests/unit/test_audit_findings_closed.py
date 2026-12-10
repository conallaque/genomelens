# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Defects found by an external audit of this engine, each verified then fixed.

Every finding here was checked against the code or the primary source before
being acted on. Two audit claims were narrowed in the process and that is
recorded at the tests concerned, because an audit accepted wholesale is just
a different kind of unverified input.
"""

import random

import pytest

import econ.params as ep
import tools.coverage_frontier_v5 as f5
from econ.markov import budget_impact
from econ.value_mechanism import ValueMechanism

_LED = f5.build_ledger()


# ── F1: a guarantee that existed only in a docstring ──────────────────────

def test_individual_present_value_excludes_other_beneficiaries():
    """The module docstring promised `total_individual_present_value` since
    the file was created. It did not exist. The only total on offer summed
    every row regardless of who receives the money."""
    ind = _LED.total_individual_present_value()
    allsum = _LED.total_bookable()
    assert ind <= allsum
    assert ind == pytest.approx(sum(
        r.bookable for r in _LED.rows
        if r.mechanism.aggregates_into_individual_health), abs=0.01)


def test_the_two_totals_actually_differ(monkeypatch):
    """Anti-vacuity. If every bookable row were individual-health the guard
    would be untested.

    Built here rather than read from `_LED`. Since countervailing harms
    became a precondition for credit, every production row is harm-blocked
    and both totals are 0.0 -- which satisfies `>=` while testing nothing,
    the exact vacuity this guard exists to prevent. Abacavir is the one
    pathway whose opposing harms are modeled, so it is what a creditable
    row looks like today.
    """
    from econ.value_ledger import LedgerRow, ValueLedger
    from econ.value_mechanism import ValueRealizationState
    _harms_modelled(monkeypatch, "b:i", "b:r")
    led = ValueLedger()
    led.add(LedgerRow("b:i", (), "p",
                      ValueMechanism.PHARMACOGENOMIC, "individual",
                      ValueRealizationState.CURRENTLY_ACTIONABLE,
                      expected_present_value=125.0))
    led.add(LedgerRow("b:r", (), "p",
                      ValueMechanism.FAMILY_CASCADE, "relative",
                      ValueRealizationState.CURRENTLY_ACTIONABLE,
                      expected_present_value=4_000.0))
    assert led.total_bookable() > led.total_individual_present_value()


def test_every_ledger_row_stays_available_and_discloses_its_harm_state():
    """Countervailing harm is disclosed, not enforced.

    Two revisions of this gate withheld credit: the first for any pathway
    absent from the harm registry (12 of 13 rows), the second for the
    registered one-sided ones. Both suppressed real economic output --
    the value-of-information surface read as zero on a live run -- so the
    decision is that every row remains available and the limitation is
    reported on the row instead.

    The cost is real and this docstring is where it is recorded: a row
    marked `one_sided` books a benefit whose registered opposing harm is
    `modeled=False`, so the figure is one-directional by construction.
    `harm_registry_status` is what a consumer reads to know that.
    """
    assert _LED.rows, "no rows to check"
    for r in _LED.rows:
        assert r.harm_registry_status in {"modeled", "one_sided",
                                          "unassessed"}, r.economic_benefit_id
        # nothing is withheld on harm grounds any more: a bookable row books
        # its whole expected value, whatever its sign (clopidogrel's is
        # negative since 2026-10-14, once the drug-cost difference of
        # switching is counted)
        if r.expected_present_value and r.realization.bookable_as_present_value:
            assert r.bookable == r.expected_present_value, r.economic_benefit_id

    statuses = {r.harm_registry_status for r in _LED.rows}
    assert "one_sided" in statuses, (
        "no one-sided row left; this test no longer proves such a row books")
    assert _LED.total_bookable() != 0


def test_cross_arm_totals_report_the_gap_rather_than_implying_it():
    t = _LED.cross_arm_totals()
    assert t["excluded_from_individual"] == pytest.approx(
        t["all_arms_sum"] - t["individual_present_value"], abs=0.01)
    assert "not a figure any one party receives" in t["note"]


@pytest.mark.parametrize("mech", [m for m in ValueMechanism
                                  if not m.aggregates_into_individual_health])
def test_no_non_individual_mechanism_enters_the_individual_total(mech):
    """Cascade accrues to a relative, reproductive to prospective offspring,
    replacement testing to the payer. None is the sequenced person's money."""
    contributing = {r.mechanism for r in _LED.rows
                    if r.mechanism.aggregates_into_individual_health}
    assert mech not in contributing


# ── F8: a beta cannot exceed 1.0 ──────────────────────────────────────────

def test_celiac_qaly_loss_can_reach_its_declared_upper_bound():
    """It was dist=beta with high=1.5. A beta is bounded at 1.0, so the
    declared bound was unreachable by construction and the fitted shape
    parameters produced a U-shaped density piling mass at the extremes."""
    p = ep.PARAMS["qaly_loss_celiac"]
    assert p.dist == "gamma"
    rng = random.Random(7)
    draws = [ep.draw(rng, p) for _ in range(4000)]
    assert max(draws) > 1.0, "the declared range above 1.0 is still unreachable"
    assert sum(1 for d in draws if d > 1.0) > 100


def test_every_qaly_loss_parameter_uses_the_same_family():
    """The inconsistency is what showed this was a typo rather than a
    considered choice."""
    losses = [p for k, p in ep.PARAMS.items() if k.startswith("qaly_loss_")]
    assert losses
    assert {p.dist for p in losses} == {"gamma"}


# ── F15: an unclamped prior-year lookup ───────────────────────────────────

@pytest.mark.parametrize("horizon", [1, 3, 5, 8, 12])
def test_budget_impact_survives_a_horizon_beyond_the_uptake_curve(horizon):
    """The current-year lookup was clamped and the prior-year one was not,
    so any horizon past the curve raised IndexError."""
    assert budget_impact(horizon_years=horizon) is not None


# ── scope_citation: a reference that does not source the value ────────────

def test_an_assumption_may_carry_a_scope_reference_without_looking_sourced():
    """ACMG SF v3.3 (it superseded v3.2, 2026-11-23, A9) is a GENE LIST cited for two dollar values. It fixes
    which findings a cost applies to and contains no costs at all. The
    registry's own audit could not see this, because it marks a field
    resolvable whenever its entry carries a PMID and never asks whether a
    paper of that kind could hold a number of that kind."""
    p = ep.PARAMS["intervention_cost_monogenic"]
    assert p.tier == "assumption"
    assert p.sourced is False
    assert p.citation == "", "an assumption must not carry a value-citation"
    assert "40568962" in p.scope_citation          # v3.3's policy statement; v3.2's PMID 37347242 is named in the note as superseded
    assert "37347242" in p.scope_note
    assert "gene list" in p.scope_note.lower()


def test_a_search_tool_is_not_a_rate():
    """The CMS fee-schedule SEARCH PAGE was cited for $500 with no CPT code
    and no amount. Nobody can check a value against a search box."""
    p = ep.PARAMS["intervention_cost_standard"]
    assert p.tier == "assumption"
    assert p.citation == ""
    assert "SEARCH TOOL" in p.scope_note


def test_a_scope_citation_requires_a_note_saying_what_it_establishes():
    """Otherwise it decays back into a value-citation by implication."""
    bad = ep.Param(key="x", value=1.0, units="$", tier="assumption",
                   note="judgment", scope_citation="PMID:1")
    assert any("scope_note" in e for e in bad.validate())


def test_the_registry_still_validates_as_a_whole():
    problems = [e for p in ep.PARAMS.values() for e in p.validate()]
    assert not problems, problems


class _HarmComplete:
    """Stub pathway whose harms are modeled, for fixtures that test the
    ARITHMETIC of the ledger rather than the harm precondition itself.

    Declared explicitly so the exemption is visible. Abacavir is currently
    the only real pathway with modeled harms, and one benefit id cannot
    carry two mechanisms (`BenefitIdentityConflict`), so a two-arm
    creditable ledger cannot be built from production pathways at all.
    """

    def completeness(self):
        from econ.multi_outcome import Completeness
        return Completeness.MODEL_COMPLETE


def _harms_modelled(monkeypatch, *benefit_ids):
    import econ.multi_outcome as _mo
    monkeypatch.setattr(_mo, "PATHWAYS",
                        {**_mo.PATHWAYS,
                         **{b: _HarmComplete() for b in benefit_ids}})
