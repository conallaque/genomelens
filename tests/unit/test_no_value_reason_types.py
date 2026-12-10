# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Every unmonetized pathway carries a TYPE, not only a sentence.

The prose blockers are already specific. What was missing is a machine-
readable category, so a consumer can answer "how much of this is blocked on
evidence versus blocked on capability versus deliberately unpriced?" without
pattern-matching English -- a grouping that silently misclassifies whatever
sentence it has not seen.

The categories are not a severity ranking. An evidence gap and a principled
refusal are equally "no number", and ordering them would turn a refusal into
a backlog item.
"""

import pytest

from econ.no_value_reasons import NoValueReason, classify
from econ.report_payload import build_payload

_PAYLOAD = build_payload()
_BLOCKED = [f for f in _PAYLOAD.frontier if f.get("blocked")]


def test_every_blocked_frontier_row_is_classified():
    """An unclassified blocker is a visible gap. None must be present."""
    unclassified = [f["benefit_id"] for f in _BLOCKED
                    if f.get("no_value_reason") is None]
    assert not unclassified, unclassified


def test_an_unrecognised_reason_returns_none_rather_than_a_guess():
    """Bucketing an unknown blocker into the nearest category hides it."""
    assert classify("some blocker this module has never seen") is None
    assert classify("") is None


def test_the_categories_actually_discriminate():
    """Anti-vacuity: if everything landed in one bucket the type would carry
    no information.

    Counted across BOTH typed blockers. A row can be blocked on two
    independent questions -- the reproductive arm needs a cost per averted
    birth to have any figure, and separately needs a routine-care screening
    rate before any of it could be called genomic -- and typing only the
    first one dropped ATTRIBUTION_UNDECLARED out of this taxonomy entirely
    the moment a pricing blocker was added above it.
    """
    kinds = {f["no_value_reason"] for f in _BLOCKED}
    kinds |= {f["attribution_no_value_reason"] for f in _BLOCKED
              if f.get("attribution_no_value_reason")}
    assert len(kinds) >= 4


def test_a_second_blocker_on_one_row_is_typed_and_not_absorbed(monkeypatch):
    """`classify` types one string and `blocked` carries one. A row with two independent blockers must not be typed by whichever sorted first.

    Since 2026-11-24 (B11) the reproductive row has ONE blocker: the pricing one is resolved (a sourced upper bound for the price of acting) and only the attribution one stands, so the row
    is typed once and the two fields agree. The mechanism is held on a row that has two, which the module still produces when no averting price is registered."""
    rows = [f for f in _BLOCKED if f.get("attribution_no_value_reason")]
    assert rows, "vacuous: no row carries an attribution blocker"
    assert all(f["attribution_no_value_reason"] == NoValueReason.ATTRIBUTION_UNDECLARED.value for f in rows)
    import econ.reproductive_value as rvmod
    monkeypatch.setattr(rvmod, "AVERT_COST_USD", None)
    both = [f for f in build_payload().frontier if f.get("blocked") and f.get("attribution_no_value_reason")]
    assert both, "vacuous: no row carries two typed blockers"
    for f in both:
        assert f["no_value_reason"] != f["attribution_no_value_reason"]
    assert any(f["attribution_no_value_reason"]
               == NoValueReason.ATTRIBUTION_UNDECLARED.value for f in both)


def test_an_invalid_identity_is_not_an_evidence_gap():
    """The distinction that matters most. Sourcing a parameter does not make
    a tag proxy into a valid substitute for required typing -- classifying it
    as an evidence gap would put it on a research backlog it can never leave."""
    r = classify("NOT a valid substitute. This pipeline reaches HLA-B*57:01 "
                 "by TAG PROXY rather than direct typing")
    assert r is NoValueReason.IDENTITY_NOT_VALID
    assert r.closable_by_research is False


def test_a_person_specific_input_is_not_closable_by_research():
    """How many relatives someone can reach is a fact about one family."""
    r = classify("expected number of reachable relatives (a family size may "
                 "not be invented)")
    assert r is NoValueReason.NOT_PERSON_SPECIFIABLE
    assert r.closable_by_research is False


def test_an_unsourced_parameter_is_closable_by_research():
    r = classify("P(abacavir consideration | HIV diagnosis) [unsourced]")
    assert r is NoValueReason.EVIDENCE_GAP
    assert r.closable_by_research is True


def test_a_booked_row_with_open_attribution_is_its_own_category():
    """It HAS a value. What is missing is how much the genome added. Filing
    it as 'no value' would be wrong in both directions."""
    r = classify("EXPECTED VALUE BOOKED, GENOMIC ATTRIBUTION NOT DECLARED")
    assert r is NoValueReason.ATTRIBUTION_UNDECLARED


def test_structural_blockers_win_over_parameter_blockers():
    """A reason mentioning both a proxy and an unsourced parameter is a
    capability problem, not a research one -- sourcing the parameter would
    leave the proxy exactly as invalid."""
    r = classify("NOT a valid substitute ... and P(x) is unsourced")
    assert r is NoValueReason.IDENTITY_NOT_VALID


def test_the_payload_carries_the_research_closability_flag():
    for f in _BLOCKED:
        assert isinstance(f["closable_by_research"], bool)


def test_not_every_blocker_is_closable_by_research():
    """If they all were, the report would be describing a backlog rather
    than a set of principled limits."""
    assert any(f["closable_by_research"] is False for f in _BLOCKED)
