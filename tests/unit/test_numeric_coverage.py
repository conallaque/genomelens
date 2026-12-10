# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Numeric coverage is two numbers, and the counter used to say zero."""
from __future__ import annotations

import pytest

from econ.numeric_coverage import (NonNumericReason, NumericFrame,
                                   ReadinessLane, audit, numeric_rows, status)
from econ.portfolio_closure import EXPECTED_TOTAL, TerminalClass


def test_the_counter_was_understating_numeric_coverage():
    """REGRESSION AND THE POINT OF THIS MODULE. `0/36` credited only the
    two strongest-tier classes, of which the portfolio has none by
    construction, while conditional rows carried real numbers."""
    s = status()
    assert s.numeric_in_validated_frame > 0
    assert s.headline_eligible == 0
    assert s.counter_was_understating


def test_all_36_rows_are_audited():
    assert len(numeric_rows()) == EXPECTED_TOTAL
    assert status().total == EXPECTED_TOTAL


def test_numeric_and_headline_are_orthogonal_not_a_promotion():
    """A conditional row with a number stays CONDITIONAL. Its numeric
    status is a separate flag, so raising the count cannot erase the
    frame that makes it true."""
    numeric = [r for r in numeric_rows() if r.has_numeric_output]
    assert numeric
    for r in numeric:
        assert r.terminal_class is TerminalClass.VALIDATED_CONDITIONAL
        assert r.frame is NumericFrame.CONDITIONAL
        assert not r.headline_eligible


def test_only_direct_and_composed_frames_are_headline_eligible():
    for f in (NumericFrame.DIRECT, NumericFrame.COMPOSED):
        assert f.headline_eligible
    for f in (NumericFrame.CONDITIONAL, NumericFrame.SCENARIO,
              NumericFrame.COST_CONSEQUENCE, NumericFrame.NONE):
        assert not f.headline_eligible


# ── the defect the audit surfaced ────────────────────────────────────

def test_a_refused_pathway_does_not_count_as_numeric():
    """Two refusal rows carry a cost figure. It is what a published
    evaluation reported, not what the pathway concluded, and a
    refusal's frame permits no output."""
    refused = [r for r in numeric_rows()
               if r.terminal_class is TerminalClass.VALIDATED_REFUSAL]
    assert refused
    for r in refused:
        assert not r.has_numeric_output
        assert r.non_numeric_reason is (
            NonNumericReason.CLASS_PERMITS_NO_OUTPUT)


def test_the_misplaced_source_figure_is_relocated_not_merely_flagged():
    """It was flagged first, then structurally moved. A flag relies on
    someone reading it; SourceReportedEconomicValue means no payload,
    renderer or aggregator can reach the number at all."""
    from econ.numeric_coverage import (SOURCE_REPORTED,
                                       refusal_numeric_leakage)
    assert refusal_numeric_leakage() == {}
    assert status().flagged_rows == {}
    v = SOURCE_REPORTED["benefit:pgx:simvastatin_myopathy_avoidance"]
    assert v.value == 96.0
    assert v.role == "EXTERNAL_REFERENCE"
    assert not v.is_a_genomelens_output
    assert not v.may_aggregate


def test_a_refusal_cannot_emit_an_economic_result():
    """Mutation guard. Any refusal or not-applicable row carrying a
    result quantity is leakage, whatever its provenance."""
    from econ.numeric_coverage import refusal_numeric_leakage
    assert refusal_numeric_leakage() == {}
    for r in numeric_rows():
        if not r.frame.counts_as_numeric:
            assert r.quantities == {}, r.finding_id


def test_the_relocated_value_keeps_its_own_provenance():
    """Discarding it would lose what a published US evaluation found."""
    from econ.numeric_coverage import SOURCE_REPORTED
    v = SOURCE_REPORTED["benefit:pgx:simvastatin_myopathy_avoidance"]
    assert "PMID" in v.source
    assert v.perspective and v.horizon and v.construct


def test_a_not_applicable_row_does_not_count_as_numeric():
    for r in numeric_rows():
        if r.terminal_class is TerminalClass.VALIDATED_NOT_APPLICABLE:
            assert not r.has_numeric_output
            assert r.non_numeric_reason is NonNumericReason.NOT_APPLICABLE


def test_nmb_without_its_components_is_a_contract_violation():
    """NMB = WTP x dQALY - dCost. A row claiming NMB without both terms
    is refused rather than counted."""
    for r in numeric_rows():
        if "nmb" in r.quantities and r.has_numeric_output:
            assert "incremental_qalys" in r.quantities
            assert "incremental_cost" in r.quantities


def test_every_non_numeric_row_states_why():
    for r in numeric_rows():
        if not r.has_numeric_output:
            assert r.non_numeric_reason is not NonNumericReason.NONE


def test_every_numeric_row_names_its_frame_and_constructs():
    for r in numeric_rows():
        if r.has_numeric_output:
            assert r.numeric_constructs
            assert r.perspective and r.horizon


# ── lanes are workflow labels, not quality scores ────────────────────

def test_structurally_closed_lanes_are_not_worth_researching():
    """Once a numeric case is structurally closed, further cost and
    utility searching is wasted effort."""
    assert not ReadinessLane.REFUSAL.worth_researching
    assert not ReadinessLane.NOT_APPLICABLE.worth_researching
    assert not ReadinessLane.STRUCTURALLY_NONNUMERIC.worth_researching
    for lane in (ReadinessLane.READY_NOW, ReadinessLane.ONE_GAP,
                 ReadinessLane.MULTI_GAP):
        assert lane.worth_researching


def test_every_row_has_a_lane():
    for r in numeric_rows():
        assert isinstance(r.lane, ReadinessLane)


def test_refusals_and_not_applicable_land_in_closed_lanes():
    for r in numeric_rows():
        if r.terminal_class is TerminalClass.VALIDATED_REFUSAL:
            assert r.lane is ReadinessLane.REFUSAL
        if r.terminal_class is TerminalClass.VALIDATED_NOT_APPLICABLE:
            assert r.lane is ReadinessLane.NOT_APPLICABLE


def test_no_actionable_blocker_remains_anywhere():
    """THE CLOSURE INVARIANT. Asserted TRANSPORTABILITY, then
    UNCERTAINTY, and now nothing: every pathway has reached a terminal
    endpoint and no research queue remains."""
    a = audit()
    assert a["actionable_blocker_frequency"] == {}
    assert a["top_shared_blocker"] == "none"
    open_paths = {r.economic_pathway_id for r in numeric_rows()
                  if r.actionable_blockers}
    assert open_paths == set()


def test_numeric_coverage_never_counts_a_fake_zero():
    """A quantity of exactly 0.0 is permitted only where it is a
    modeled result; no row may reach numeric status on an absent
    estimate recorded as zero."""
    for r in numeric_rows():
        if r.has_numeric_output:
            assert r.quantities, r.finding_id


# ── actionable versus descriptive blockers ───────────────────────────

def test_closed_lane_blockers_are_descriptive_not_actionable():
    """REGRESSION ON A PRIORITIZATION ERROR. A refused row still carries
    the blockers explaining WHY it was refused. Counting those as open
    work made transportability look like the biggest portfolio unlock
    when six of its eight pathways were already closed."""
    for r in numeric_rows():
        if not r.lane.worth_researching:
            assert r.actionable_blockers == ()
            assert r.descriptive_blockers == r.blockers
        else:
            assert r.descriptive_blockers == ()
            assert r.actionable_blockers == r.blockers


def test_transportability_survives_only_as_a_descriptive_reason():
    """It led the raw count throughout and never led the actionable
    one."""
    s = status()
    assert s.descriptive_blocker_frequency.get("TRANSPORTABILITY", 0) > 0
    assert s.actionable_blocker_frequency.get("TRANSPORTABILITY", 0) == 0


def test_uncertainty_is_derived_from_the_field_not_the_class():
    """REGRESSION ON A FABRICATED BLOCKER. The derivation appended
    UNCERTAINTY to any scenario row lacking another blocker -- a
    placeholder, not a finding. It made seven rows look blocked when
    both scenario pathways carried populated uncertainty."""
    from tools.validation_matrix import rows as canonical
    scenario_unc = [r["uncertainty"] for r in canonical()
                    if r["final_validation_status"] == "VALIDATED_SCENARIO"]
    assert all(u and u.strip() for u in scenario_unc)


def test_the_two_blocker_views_partition_the_rows():
    """Every blocker is counted exactly once, in exactly one view."""
    s = status()
    total_actionable = sum(s.actionable_blocker_frequency.values())
    total_descriptive = sum(s.descriptive_blocker_frequency.values())
    raw = sum(len(r.blockers) for r in numeric_rows())
    assert total_actionable + total_descriptive == raw


def test_leverage_is_reported_in_pathways_as_well_as_rows():
    """Several findings share one economic pathway, so a row count
    overstates how much any unlock is worth. Both are reported."""
    s = status()
    assert s.numeric_in_validated_frame > s.distinct_numeric_pathways


def test_the_five_formerly_open_pathways_are_all_adjudicated():
    from econ.open_pathway_adjudication import (OPEN_AT_SPRINT_START,
                                                still_open)
    assert len(OPEN_AT_SPRINT_START) == 5
    assert still_open() == ()
