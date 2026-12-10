# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""36/36 means terminally adjudicated, not 36 dollar figures."""
from __future__ import annotations

import pytest

from econ.portfolio_closure import (EXPECTED_TOTAL, Blocker, ModelFamily,
                                    NON_TERMINAL, NextAction, Provenance,
                                    TerminalClass, audit, closure_rows,
                                    status)


def test_exactly_36_economic_pathways():
    assert len(closure_rows()) == EXPECTED_TOTAL
    assert status().total == EXPECTED_TOTAL


def test_the_matrix_is_generated_from_the_canonical_registry():
    """Not maintained beside it. A second hand-kept list is the drift
    this repository has already been bitten by twice."""
    from tools.validation_matrix import rows as canonical
    assert {r.finding_id for r in closure_rows()} == {
        r["finding_id"] for r in canonical()}


def test_no_duplicate_finding_id():
    ids = [r.finding_id for r in closure_rows()]
    assert len(ids) == len(set(ids))


def test_duplicate_economic_pathways_are_expected_and_counted():
    """Several findings legitimately share one economic pathway -- that
    is the point of pathway identity. It must be visible, not implicit."""
    d = status().duplicate_economic_pathways
    assert d, "pathway sharing should be explicit"
    assert sum(d.values()) <= EXPECTED_TOTAL


def test_all_36_are_terminal_and_none_unresolved():
    s = status()
    assert s.terminal == EXPECTED_TOTAL
    assert s.unresolved == 0


def test_no_terminal_unknown():
    for r in closure_rows():
        assert r.terminal_class.value not in NON_TERMINAL


def test_class_counts_reconcile_to_the_total():
    assert status().counts_reconcile


def test_every_terminal_class_is_in_the_canonical_taxonomy():
    valid = {t.value for t in TerminalClass}
    for r in closure_rows():
        assert r.terminal_class.value in valid


def test_legacy_status_names_are_reconciled_not_duplicated():
    """The registry's own longer name maps into the canonical class
    rather than creating an eighth one."""
    from econ.portfolio_closure import _LEGACY_TO_CANONICAL
    assert (_LEGACY_TO_CANONICAL["VALIDATED_NOT_ECONOMICALLY_APPLICABLE"]
            is TerminalClass.VALIDATED_NOT_APPLICABLE)
    assert len(TerminalClass) == 7


def test_terminal_rows_have_provenance():
    for r in closure_rows():
        assert isinstance(r.provenance, Provenance)


def test_refusals_are_specific_not_a_shrug():
    """'insufficient evidence' is not a refusal. Each must say what
    could not be established."""
    refusals = [r for r in closure_rows()
                if r.terminal_class is TerminalClass.VALIDATED_REFUSAL]
    assert refusals
    for r in refusals:
        assert len(r.refusal_reason) >= 40, r.finding_id


def test_no_row_has_a_defect():
    assert status().rows_with_defects == {}


def test_no_duplicate_economic_credit_identity_is_missing():
    for r in closure_rows():
        assert r.has_aggregation_identity, r.finding_id


def test_no_nmb_without_qaly_and_delta_cost():
    """NMB = WTP x dQALY - dCost. Without both terms it is some other
    construct wearing the name."""
    for r in closure_rows():
        if r.nmb_estimable:
            assert r.delta_qaly_estimable and r.delta_cost_estimable


def test_no_fake_zero_delta_life_years():
    """No pathway has a defensible survival gain yet. That is recorded
    as not-estimable, never as 0.0 -- a modeled zero and an absent
    estimate are different results."""
    assert audit()["delta_ly_estimable"] == 0


def test_every_blocker_has_a_next_action():
    for r in closure_rows():
        if r.blockers:
            assert r.next_actions, r.finding_id
            assert NextAction.NONE_TERMINAL not in r.next_actions


def test_no_generic_blocker_exists_in_the_taxonomy():
    """There is no 'needs more research' option."""
    names = {b.value for b in Blocker}
    assert not any("RESEARCH" in n or "MORE" in n or "OTHER" in n
                   for n in names)
    assert len(names) == 13


def test_every_pathway_maps_to_a_reusable_model_family():
    """Ten families, not thirty-six bespoke engines."""
    for r in closure_rows():
        assert isinstance(r.model_family, ModelFamily)


def test_an_unmapped_model_type_fails_loudly():
    from econ.portfolio_closure import _family
    with pytest.raises(ValueError, match="maps to no reusable family"):
        _family("SOMETHING_NEW")


def test_a_non_terminal_registry_status_is_refused():
    from econ.portfolio_closure import _terminal_class
    for bad in ("UNRESOLVED", "MODEL_GAP", "PARTIAL", "UNKNOWN"):
        with pytest.raises(ValueError, match="non-terminal"):
            _terminal_class(bad)


def test_the_lifetime_engine_is_not_forced_onto_everything():
    """Applying a lifetime survival model to an acute toxicity pathway
    would invent a mortality chain."""
    a = audit()
    assert 0 < a["lifetime_engine_applicable"] < EXPECTED_TOTAL
    assert not ModelFamily.PGX_ACUTE_TOXICITY.uses_the_lifetime_engine
    assert ModelFamily.LIFETIME_CANCER.uses_the_lifetime_engine


# ── terminal coverage is not numeric coverage ────────────────────────

def test_numeric_coverage_is_reported_separately_and_is_currently_zero():
    """Saying '36/36 validated' invites reading it as 36 monetary
    estimates. There are none yet."""
    s = status()
    assert s.terminal == 40  # was 38 before B17 split the CYP2D6 finding in two (batch 2 adds two rows), 36 before the DPYD production row (2026-10-15)
    assert s.numeric_coverage == 0
    assert s.numeric_coverage < s.terminal


def test_conditional_and_scenario_are_not_numeric_coverage():
    for t in (TerminalClass.VALIDATED_CONDITIONAL,
              TerminalClass.VALIDATED_SCENARIO,
              TerminalClass.VALIDATED_REFUSAL,
              TerminalClass.VALIDATED_NOT_APPLICABLE):
        assert not t.carries_a_numeric_economic_output
    for t in (TerminalClass.VALIDATED_NUMERIC,
              TerminalClass.VALIDATED_COMPOSED):
        assert t.carries_a_numeric_economic_output


# ── release is blocked by architecture, not only by rows ─────────────

def test_release_is_blocked_while_two_dedup_ledgers_disagree():
    """REGRESSION. The release condition originally reported READY
    while D15 was open: 36 terminal rows say nothing about whether the
    architecture beneath them double-counts."""
    s = status()
    # D15 IS NOW RESOLVED, AND RELEASE IS STILL BLOCKED -- which is the
    # point this test now makes. The original regression was that 36
    # terminal rows said nothing about the architecture beneath them.
    # The inverse over-claim is just as available: a correct
    # aggregation architecture says nothing about defects elsewhere,
    # and one boolean cannot carry both statements.
    assert not any("D15" in b for b in s.architectural_blockers), (
        "the D15 blocker should be retired once the canonical ledger is "
        "reachable AND the surface delegates to it")
    assert s.economic_aggregation_ready
    assert not s.release_ready
    assert s.architectural_blockers, (
        "release_ready must stay False for a NAMED reason, not silently")
    assert any("severe" in b for b in s.architectural_blockers)


def test_the_zero_invariants_all_hold():
    assert status().invariants_hold


def test_release_requires_invariants_and_architecture_together():
    s = status()
    assert s.terminal == EXPECTED_TOTAL and s.unresolved == 0
    assert s.invariants_hold
    # ...and it is STILL not release-ready, which is the point
    assert not s.release_ready
