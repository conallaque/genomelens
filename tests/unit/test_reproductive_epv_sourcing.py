# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""P(planning a pregnancy), sourced -- and everything it moved downstream.

The reproductive arm was blocked on one parameter. NCHS Data Brief No. 260
(NSFG 2013-2015) reports that approximately 50% of US women aged 15-44
expected to have a child in the future, which is the horizon a once-per-life
partner-screening decision is taken over.

Booking it had three consequences, and two of them were caught by existing
guards rather than by design:

  * the row left the conditional-payoff total, correctly, so it is not
    counted twice -- which removed the prospective child's benefit from the
    only view that showed beneficiary arms;
  * the partner copy fell through to "was available to claim and was not
    claimed" about money that had just been claimed.

Both are fixed at the cause. The point of this file is that a pathway
becoming bookable must not cost the report its ability to say WHOSE benefit
it is, and must not turn a booking into a refusal in prose.
"""

import pytest

import tools.coverage_frontier_v5 as f5
from econ.partner_summary import build_partner_summary
from econ.report_payload import build_payload
from econ.reproductive_value import (P_PLANNING_PREGNANCY,
                                     P_PLANNING_PREGNANCY_SOURCE,
                                     P_PLANNING_PREGNANCY_VINTAGE_NOTE,
                                     P_PLANNING_WITHIN_2Y_BY_UNION,
                                     value_carrier_findings)

_REC = f5.build_ledger().conditional_payoff_reconciliation()
_ROW = next(r for r in f5.build_ledger().rows
            if "reproductive" in r.economic_benefit_id)


# ── the parameter ─────────────────────────────────────────────────────────

def test_the_conditioning_probability_is_sourced():
    assert P_PLANNING_PREGNANCY == 0.50
    assert "National Survey of Family Growth" in P_PLANNING_PREGNANCY_SOURCE
    assert "260" in P_PLANNING_PREGNANCY_SOURCE


def test_the_direction_of_the_remaining_error_is_recorded():
    """It multiplies a payoff, so an overstated probability overstates the
    expected value. Naming the direction is what stops a stale figure being
    read as a conservative one."""
    assert "HIGH" in P_PLANNING_PREGNANCY_VINTAGE_NOTE


def test_the_short_horizon_figures_are_carried_separately():
    """5% to 19% by union status. A caller reasoning over two years must not
    reach for the lifetime number."""
    assert P_PLANNING_WITHIN_2Y_BY_UNION["never_married_not_cohabiting"] == 0.05
    assert P_PLANNING_WITHIN_2Y_BY_UNION["married"] == 0.19
    assert max(P_PLANNING_WITHIN_2Y_BY_UNION.values()) < P_PLANNING_PREGNANCY


def test_the_expected_value_is_the_payoff_times_the_probability(monkeypatch):
    """The relation holds with the registered averting price and with another one, and both sides go None together when no price is registered, which is the only way a probability cannot
    silently manufacture a value out of a missing one."""
    r = value_carrier_findings(["CFTR"])
    assert r["total_nmb"] is not None and r["expected_value"] == pytest.approx(r["total_nmb"] * P_PLANNING_PREGNANCY, abs=0.01)
    import econ.reproductive_value as rvmod
    monkeypatch.setattr(rvmod, "AVERT_COST_USD", 20_000.0)
    r = value_carrier_findings(["CFTR"])
    assert r["expected_value"] == pytest.approx(r["total_nmb"] * P_PLANNING_PREGNANCY, abs=0.01)
    monkeypatch.setattr(rvmod, "AVERT_COST_USD", None)
    r = value_carrier_findings(["CFTR"])
    assert (r["total_nmb"] is None) == (r["expected_value"] is None) is True


# ── the row ───────────────────────────────────────────────────────────────

def test_the_row_books_again_and_what_unblocked_it_is_not_this_parameter():
    """WAS (until 2026-11-24): the row carried no payoff, because the cost of the pathway that averts an affected birth was unsourced.

    P(planning a pregnancy) is sourced and this file's subject is untouched. What unblocked the row is a different parameter entirely -- a sourced upper bound for the price of one use of the
    averting pathway (B11) -- and the distinction matters, because finding a newer NSFG figure would not have unblocked it. The booked figure is a LOWER BOUND."""
    assert _ROW.expected_present_value is not None and _ROW.payoff_if_triggered is not None
    assert _ROW.expected_present_value == pytest.approx(_ROW.payoff_if_triggered * P_PLANNING_PREGNANCY, abs=0.01)
    assert _ROW.trigger_probability == P_PLANNING_PREGNANCY
    assert _ROW.trigger_probability_source
    assert _ROW.blocked_reason == ""


def test_the_beneficiary_is_unchanged():
    """Booking it does not make it the sequenced person's money."""
    assert _ROW.beneficiary == "prospective_child"


def test_the_value_is_not_pooled_into_the_individual_total():
    """The error this prevents: a prospective child's averted disease summed
    into what the sequenced person's genome is worth to them."""
    from econ.value_ledger import GenomeAttributableValue
    gav = GenomeAttributableValue(f5.build_ledger())
    assert (gav.total_genome_attributable or 0.0) < 1_000.0


# ── visibility ────────────────────────────────────────────────────────────

def test_the_prospective_child_arm_is_visible_in_the_expected_value_view():
    """WHERE THE VALUE IS, which is the concern this test was written for: a bookable row must not vanish from the beneficiary breakdown. It is booked again, so it is in the expected-value
    view under its own beneficiary, flagged as not genome-attributable; the conditional view names it in `excluded` with the reason that it was booked there and is not counted twice."""
    ev = _REC["expected_value_arms"]["prospective_child"]
    assert any("reproductive" in b["economic_benefit_id"] for b in ev["benefits"])
    assert ev["subtotal"] > 0 and all(not b["genome_attributable"] for b in ev["benefits"])
    arm = _REC["arms"]["prospective_child"]
    assert any("reproductive" in e["economic_benefit_id"] for e in arm["excluded"])


def test_the_conditional_view_still_accounts_for_what_it_excluded():
    """The exclusion is accounted for by a named entry and a stated reason as well as a dollar figure: the row's payoff sits in `excluded_total`, because the row is booked in the
    expected-value view and counting it in both would count it twice."""
    arm = _REC["arms"]["prospective_child"]
    assert arm["subtotal"] == 0.0
    assert arm["excluded"], "the row left the breakdown entirely"
    assert arm["excluded_total"] == pytest.approx(_ROW.payoff_if_triggered, abs=0.01)
    assert arm["excluded_total"] > 0
    assert all(e["reason_excluded"].strip() for e in arm["excluded"])
    assert any("bookable" in e["reason_excluded"] for e in arm["excluded"])


def test_the_two_views_are_labelled_as_non_additive():
    assert "NOT additive" in _REC["expected_value_note"]


# ── the prose ─────────────────────────────────────────────────────────────

def test_a_payoff_outside_the_conditional_total_is_described_correctly():
    """THE FALSEHOOD THIS GUARD EXISTS FOR. A payoff sits outside the
    conditional total for opposite reasons, and collapsing them made the
    page say value 'was not claimed' about money it had just claimed.

    There are now THREE reasons, not two -- booked, withheld, or no payoff
    at all -- and the reproductive row moved from the first to the third.
    Each must reach its own sentence. The original binary is kept as the
    conditional it always was: IF a booked row exists it must not be called
    withheld, and IF the page says money was forgone there must be money
    that was forgone.
    """
    from report.partner_report import render_partner_report
    summary = build_partner_summary(build_payload())
    html = render_partner_report(summary)

    for r in summary.refusals:
        if r.get("booked_expected_value") is not None:
            assert not r["payoff_in_conditional_total"]

    if "was available to claim and was not claimed" in html:
        outside = [r for r in summary.refusals_shown
                   if r["withheld_payoff"] is not None
                   and not r["payoff_in_conditional_total"]
                   and r.get("booked_expected_value") is None]
        assert outside, (
            "the page says value was forgone, but every payoff outside the "
            "conditional total was booked, not withheld")


def test_a_booked_row_is_described_neither_as_withheld_nor_as_having_no_payoff():
    """THE FIRST STATE, restored by B11: the reproductive row books an expected value again, so the partner page must not give it the sentence written for a withheld figure ('available to
    claim and was not claimed') or the one written for a row with no figure ('No payoff claimed at any confidence')."""
    from report.partner_report import render_partner_report
    summary = build_partner_summary(build_payload())
    html = render_partner_report(summary)
    repro = [r for r in summary.refusals if "reproductive" in r["benefit_id"]]
    assert repro, "vacuous: the reproductive row left the refusal list"
    for r in repro:
        assert r["booked_expected_value"] is not None and not r["payoff_in_conditional_total"]
    assert "No payoff claimed at any confidence" not in html
