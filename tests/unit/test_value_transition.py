# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A retraction is not a decrease, and more data is not more value.

The commercially attractive, epidemiologically false gradient in any
multimodal product is `more data = larger headline`. These tests pin the
five directions the brief requires, including the one nothing here could
previously express: a value that was reported and is now withdrawn.
"""
from __future__ import annotations

import pytest

from econ.value_transition import (TransitionResult, ValueTransition,
                                   classify_value_transition,
                                   monotonicity_audit)


def _t(**kw):
    base = dict(state_before="a", state_after="b",
                value_before=None, value_after=None)
    base.update(kw)
    return classify_value_transition(**base)


# ── the five directions ──────────────────────────────────────────────────

def test_a_value_can_increase() -> None:
    assert _t(value_before=100.0, value_after=200.0).transition \
        is ValueTransition.INCREASED


def test_a_value_can_decrease() -> None:
    """diagnosis already known -> genomic discovery value falls."""
    t = _t(value_before=9900.0, value_after=1800.0)
    assert t.transition is ValueTransition.DECREASED
    assert t.delta == -8100.0 and t.transition.reduces_headline


def test_a_value_can_be_unchanged() -> None:
    """Same state, same number: genuinely nothing happened."""
    assert _t(state_after="a", value_before=100.0, value_after=100.0
              ).transition is ValueTransition.UNCHANGED


def test_a_state_change_with_a_steady_value_is_not_unchanged() -> None:
    """Section 11's common case. Reporting it as UNCHANGED printed
    'nothing moved' beside a state transition it had just described."""
    t = _t(value_before=100.0, value_after=100.0)
    assert t.transition is ValueTransition.PATHWAY_RESOLVED
    assert "state moved" in t.reason


def test_a_pathway_can_resolve_without_any_number_moving() -> None:
    """Section 11: a context change may alter clinical state without
    enough evidence to alter the dollar value. That is acceptable."""
    t = _t(state_was_unresolved=True)
    assert t.transition is ValueTransition.PATHWAY_RESOLVED
    assert t.delta is None


def test_a_value_can_be_retracted() -> None:
    """THE HARD ONE. Normal HFE labs after a value was booked on the
    unresolved state."""
    t = _t(value_before=18_000.0, value_withdrawn=True)
    assert t.transition is ValueTransition.VALUE_RETRACTED
    assert t.transition.reduces_headline
    assert t.transition.is_bookable_after is False


# ── retraction is structurally distinct from a decrease to zero ─────────

def test_retraction_is_not_a_decrease_to_zero() -> None:
    """A decrease leaves a figure that can be summed. A retraction must
    not be summable at all."""
    zero = _t(value_before=18_000.0, value_after=0.0)
    gone = _t(value_before=18_000.0, value_withdrawn=True)
    assert zero.transition is ValueTransition.DECREASED
    assert zero.transition.is_bookable_after is True
    assert gone.transition is ValueTransition.VALUE_RETRACTED
    assert gone.transition.is_bookable_after is False


def test_a_missing_side_does_not_difference_to_zero() -> None:
    """A missing value differenced as 0.0 is how a retraction becomes a
    'no change' row in a summary table."""
    assert _t(value_before=18_000.0, value_withdrawn=True).delta is None
    assert _t(state_was_unresolved=True).delta is None


def test_retracting_a_value_that_never_existed_is_refused() -> None:
    with pytest.raises(ValueError, match="nothing can be retracted"):
        _t(value_withdrawn=True)


def test_a_vanishing_value_must_say_which_kind_it_is() -> None:
    """Inferring retraction from `value_after is None` would conflate a
    value that was never computable with one that is repudiated."""
    with pytest.raises(ValueError, match="without `value_withdrawn"):
        _t(value_before=100.0, value_after=None)


# ── unresolved is not unchanged ─────────────────────────────────────────

def test_data_that_fails_to_resolve_is_not_reported_as_unchanged() -> None:
    """'Unchanged' implies the data was uninformative. 'Still unresolved'
    says it was insufficient."""
    t = _t(state_is_unresolved=True)
    assert t.transition is ValueTransition.STILL_UNRESOLVED
    assert t.transition is not ValueTransition.UNCHANGED
    assert t.transition.is_bookable_after is False


def test_a_newly_computable_value_is_established_not_increased() -> None:
    t = _t(value_after=5_000.0)
    assert t.transition is ValueTransition.VALUE_ESTABLISHED
    assert t.transition.increases_headline


# ── the monotonicity audit ──────────────────────────────────────────────

def test_an_all_increasing_sequence_is_flagged() -> None:
    """Not proof of a bug, but the signature of one."""
    a = monotonicity_audit([_t(value_before=1.0, value_after=2.0),
                            _t(value_after=3.0)])
    assert a["monotonically_increasing"] is True
    assert a["contains_reduction"] is False
    assert "MONOTONIC" in a["verdict"] and "signature" in a["verdict"]


def test_a_mixed_sequence_passes() -> None:
    a = monotonicity_audit([
        _t(value_before=1.0, value_after=2.0),
        _t(value_before=9900.0, value_after=1800.0),
        _t(value_before=18_000.0, value_withdrawn=True),
        _t(state_was_unresolved=True)])
    assert a["monotonically_increasing"] is False
    assert a["contains_reduction"] and a["contains_retraction"]
    assert a["contains_state_change_without_value_change"]
    assert "NON-MONOTONIC" in a["verdict"]


def test_an_empty_sequence_is_not_called_monotonic() -> None:
    """Vacuous truth would let a product with no transitions claim it
    passed the check."""
    assert monotonicity_audit([])["monotonically_increasing"] is False


def test_the_audit_counts_every_class() -> None:
    a = monotonicity_audit([_t(value_after=1.0), _t(value_before=2.0,
                                                    value_after=1.0),
                            _t(state_is_unresolved=True)])
    assert (a["n_increases"], a["n_decreases"], a["n_neutral"]) == (1, 1, 1)
