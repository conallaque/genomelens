# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""One clinical event is credited once per beneficiary.

A finding legitimately appears on several ledger rows. CYP2C19 earns the
individual a health benefit AND saves the payer an assay fee; those accrue
to different people, are never summed, and are not a double count.

WITHIN one arm it is different. Two monetized rows naming the same finding
for the same beneficiary credit one prevented event twice, and the total
looks entirely ordinary while being wrong by the smaller of the two.

The reference case has a STRUCTURAL overlap that is not a monetary one:
CYP2C19 and HFE each pair with the diagnostic-odyssey row, which is blocked
and carries no value. That is fine today and would stop being fine the
moment the odyssey row became bookable, which is what this guard is for.
"""

import pytest

import tools.coverage_frontier_v5 as f5
from econ.value_ledger import LedgerRow, ValueLedger
from econ.value_mechanism import ValueMechanism, ValueRealizationState

_LED = f5.build_ledger()


def test_no_finding_is_monetised_twice_within_one_arm():
    collisions = _LED.monetised_finding_collisions()
    assert not collisions, (
        "one clinical event is credited more than once to the same "
        f"beneficiary: {collisions}")


def test_cross_beneficiary_reuse_is_not_flagged():
    """Anti-vacuity in the permissive direction. CYP2C19 really does appear
    in both the individual and payer arms, and the detector must not call
    that a collision or it would flag correct behavior."""
    arms = {r.beneficiary for r in _LED.rows
            for f in (r.findings or ()) if f == "pgx:CYP2C19"}
    assert len(arms) > 1, "vacuous: CYP2C19 no longer spans arms"
    assert not _LED.monetised_finding_collisions()


def test_the_structural_overlap_is_currently_unmonetised():
    """States the fact the guard depends on, so a change to it is visible."""
    unmonetized = {r.economic_benefit_id for r in _LED.rows
                   if r.expected_present_value is None
                   and r.payoff_if_triggered is None}
    assert "benefit:odyssey:carrier_panel" in unmonetized
    assert "benefit:hfe_hh1_management" in unmonetized


def test_the_detector_catches_a_real_within_arm_collision():
    """MUTATION IN TEST FORM. Build a ledger that double-credits one finding
    to one beneficiary and confirm the detector reports it -- otherwise the
    passing result above would prove nothing."""
    led = ValueLedger()
    for i in (1, 2):
        led.add(LedgerRow(
            economic_benefit_id=f"benefit:test:{i}",
            findings=("small:TEST:p.X1Y",),
            clinical_pathway="same decision, counted twice",
            mechanism=ValueMechanism.INDIVIDUAL_HEALTH,
            beneficiary="individual",
            realization=ValueRealizationState.CURRENTLY_ACTIONABLE,
            expected_present_value=1_000.0))
    found = led.monetised_finding_collisions()
    assert "individual" in found
    assert found["individual"]["small:TEST:p.X1Y"] == [
        "benefit:test:1", "benefit:test:2"]


def test_an_unmonetised_duplicate_is_not_a_collision():
    """A blocked row naming the same finding is structural, not monetary,
    and flagging it would turn a correct refusal into a false positive."""
    led = ValueLedger()
    led.add(LedgerRow(
        economic_benefit_id="benefit:test:paid", findings=("small:T:p.X1Y",),
        clinical_pathway="p", mechanism=ValueMechanism.INDIVIDUAL_HEALTH,
        beneficiary="individual",
        realization=ValueRealizationState.CURRENTLY_ACTIONABLE,
        expected_present_value=500.0))
    led.add(LedgerRow(
        economic_benefit_id="benefit:test:blocked", findings=("small:T:p.X1Y",),
        clinical_pathway="p", mechanism=ValueMechanism.DIAGNOSTIC_ODYSSEY,
        beneficiary="individual",
        realization=ValueRealizationState.UNMODELED,
        blocked_reason="no workup to avoid"))
    assert not led.monetised_finding_collisions()
