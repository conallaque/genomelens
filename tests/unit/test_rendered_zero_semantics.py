# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""$0 in the rendered report must mean a modeled zero, not a missing model.

Every other state -- unknown, not applicable, conditional, not modeled,
excluded -- has to survive from the model through the payload to the page as
something other than a dollar figure. The failure is silent by construction:
a pathway with no model and a pathway worth nothing both produce an empty
number, and only one of them is a finding.

This test runs the REAL renderer over the REAL payload rather than a
fixture, because the coercion this guards against happens in formatting, not
in the model. A unit test on the engine would pass while the page lied.
"""

import re

import pytest

from econ.report_payload import build_payload
from report.econ_report import render_econ_report

_PAYLOAD = build_payload()
_HTML = render_econ_report(_PAYLOAD)
_TEXT = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", _HTML))

#: Contexts in which a literal $0 is legitimate: a quantity the engine
#: actually computed as zero, or prose explaining why $0 is NOT shown. "a
#: modeled zero" is the payer arm when its only priced row is booked at
#: U = 0 (since 2026-10-14, when clopidogrel's health increment turned
#: negative); the renderer prints it only for a figure a row computed.
_LEGITIMATE_ZERO_CONTEXTS = ("Realized value today", "Showing $0 here would",
                             "a modeled zero")


def _zero_contexts():
    return [_TEXT[max(0, m.start() - 120):m.end() + 60]
            for m in re.finditer(r"\$0(?![\d.])", _TEXT)]


def test_every_rendered_zero_is_a_modelled_zero():
    """THE COERCION THIS PREVENTS: an unresolved pathway printed as $0,
    which reads as 'we modeled this and it is worth nothing'."""
    unexplained = [c for c in _zero_contexts()
                   if not any(k in c for k in _LEGITIMATE_ZERO_CONTEXTS)]
    assert not unexplained, (
        "a $0 appears in a context that is neither a computed zero nor an "
        "explanation of why zero is withheld:\n" + "\n".join(unexplained))


def test_the_realized_value_zero_is_genuinely_computed():
    """Anti-vacuity: if nothing ever rendered $0 this test would pass while
    checking nothing. One legitimate zero must be present."""
    assert any("Realized value today" in c for c in _zero_contexts())


def test_unresolved_states_reach_the_page_as_states_not_numbers():
    """24 'unresolved' mentions and 99 em-dashes in the reference render.
    The exact counts are not the invariant; their presence is."""
    low = _TEXT.lower()
    assert low.count("unresolved") > 0
    assert _TEXT.count("—") > 10, "typed absences render as em-dashes"


def test_conditional_and_excluded_are_distinguishable_on_the_page():
    """Three different reasons a pathway carries no expected value, and a
    reader has to be able to tell them apart."""
    low = _TEXT.lower()
    assert low.count("conditional") > 0
    assert low.count("excluded") > 0


def test_the_payload_carries_a_reason_for_every_excluded_row():
    """A row excluded without a reason is indistinguishable from an error."""
    rec = _PAYLOAD.reconciliation
    for arm in rec["arms"].values():
        for e in arm["excluded"]:
            assert e["reason_excluded"].strip(), e["economic_benefit_id"]


def test_a_blocked_ledger_row_never_carries_a_zero_expected_value():
    """None and 0.0 are different claims. Coercing the first to the second
    is the defect that motivated the whole disposition layer."""
    for row in _PAYLOAD.ledger_rows:
        if row.get("blocked_reason"):
            assert row.get("expected_present_value") in (None, ""), (
                f"{row['economic_benefit_id']} is blocked but carries an "
                "expected present value")


def test_the_headline_reconciles_to_its_own_components():
    assert _PAYLOAD.headline["reconciles"] is True
