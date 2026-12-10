# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""More data must be able to make the number smaller, or disappear.

THE FAILURE MODE THIS EXISTS TO PREVENT. A multimodal product has a natural
gradient toward `more data = larger headline number`, because every new
modality arrives as a new opportunity to book something. That gradient is
commercially attractive and epidemiologically false. Four of the five
transitions this repository cares about move the other way:

    a diagnosis already known      -> genomic DISCOVERY value falls, because
                                      there is nothing left to discover
    normal HFE iron studies        -> active-management value disappears
    strong family history          -> usual care would probably have found it,
                                      so the genomic increment shrinks
    partner tests negative         -> reproductive residual risk falls

and the fifth is the one nothing in this codebase could previously express:

    a value REPORTED on an unresolved state is RETRACTED when the state
    resolves the other way.

That last one is not a decrease. A decrease still leaves a number. Retraction
says the earlier figure should not have been relied on and is now withdrawn --
and a system that cannot distinguish those two will quietly keep a stale
number in a total. This module makes the distinction a type.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.value_transition` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.value_transition"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "value_transition", _sys.modules[__name__])

from dataclasses import dataclass
from enum import Enum


class ValueTransition(Enum):
    """What a context arrival did to a previously-reported value."""

    INCREASED = "increased"
    DECREASED = "decreased"
    UNCHANGED = "unchanged"

    PATHWAY_RESOLVED = "pathway_resolved"
    """Was unresolved, now has a state. The state moved even if no number
    did -- which Section 11 of the brief explicitly permits and which is the
    commonest honest outcome in a repository that refuses to invent effect
    sizes."""

    STILL_UNRESOLVED = "still_unresolved"
    """New data arrived and did not resolve the question. Reporting this as
    'unchanged' would imply the data was uninformative rather than
    insufficient."""

    VALUE_RETRACTED = "value_retracted"
    """A number was reported and no longer applies. NOT a decrease to zero:
    a decrease leaves a figure that can be summed, and this must not be."""

    VALUE_ESTABLISHED = "value_established"
    """No number before, a number now."""

    @property
    def increases_headline(self) -> bool:
        return self in (ValueTransition.INCREASED,
                        ValueTransition.VALUE_ESTABLISHED)

    @property
    def reduces_headline(self) -> bool:
        return self in (ValueTransition.DECREASED,
                        ValueTransition.VALUE_RETRACTED)

    @property
    def is_bookable_after(self) -> bool:
        """Whether a total may include this pathway AFTER the transition."""
        return self not in (ValueTransition.VALUE_RETRACTED,
                            ValueTransition.STILL_UNRESOLVED)


@dataclass(frozen=True)
class TransitionResult:
    transition: ValueTransition
    state_before: str
    state_after: str
    value_before: float | None
    value_after: float | None
    reason: str = ""
    triggering_modalities: tuple[str, ...] = ()

    @property
    def delta(self) -> float | None:
        """None whenever either side has no number. Deliberately not 0.0 --
        a missing value differenced as zero is how a retraction becomes a
        'no change' in a summary table."""
        if self.value_before is None or self.value_after is None:
            return None
        return self.value_after - self.value_before

    def as_dict(self) -> dict:
        return {"transition": self.transition.value,
                "state_before": self.state_before,
                "state_after": self.state_after,
                "value_before": self.value_before,
                "value_after": self.value_after,
                "delta": self.delta,
                "increases_headline": self.transition.increases_headline,
                "reduces_headline": self.transition.reduces_headline,
                "bookable_after": self.transition.is_bookable_after,
                "triggering_modalities": list(self.triggering_modalities),
                "reason": self.reason}


def classify_value_transition(
        *, state_before: str, state_after: str,
        value_before: float | None, value_after: float | None,
        state_was_unresolved: bool = False,
        state_is_unresolved: bool = False,
        value_withdrawn: bool = False,
        triggering_modalities: tuple[str, ...] = (),
        reason: str = "", tolerance: float = 1e-9) -> TransitionResult:
    """Classify one context arrival.

    `value_withdrawn` is an explicit input rather than something inferred
    from `value_after is None`. Inferring it would conflate two situations
    that need opposite handling: a value that was never computable (so there
    is nothing to withdraw) and a value that was reported and is now
    repudiated. Only the caller knows which happened.
    """
    def _r(t, why=""):
        return TransitionResult(t, state_before, state_after, value_before,
                                value_after, reason or why,
                                triggering_modalities)

    if value_withdrawn:
        if value_before is None:
            raise ValueError(
                "value_withdrawn=True with no prior value: nothing was "
                "reported, so nothing can be retracted")
        return _r(ValueTransition.VALUE_RETRACTED,
                  "a previously reported value no longer applies and must "
                  "not remain in any total")
    if state_is_unresolved:
        return _r(ValueTransition.STILL_UNRESOLVED,
                  "new data arrived and did not resolve the question")
    # `state_moved` is derived, not taken on trust from the caller. An
    # earlier version consulted only `state_was_unresolved`, so a row whose
    # clinical state changed while the tracked number held steady was
    # reported as UNCHANGED -- printing "nothing moved" directly beside a
    # state transition it had just described.
    state_moved = (state_before != state_after) or state_was_unresolved
    if value_before is None and value_after is None:
        return _r(ValueTransition.PATHWAY_RESOLVED if state_moved
                  else ValueTransition.UNCHANGED,
                  "the clinical state moved; no number was established "
                  "either side" if state_moved else "nothing moved")
    if value_before is None:
        return _r(ValueTransition.VALUE_ESTABLISHED,
                  "a value became computable")
    if value_after is None:
        raise ValueError(
            "a value disappeared without `value_withdrawn=True`; say "
            "explicitly whether it was retracted or was never established")
    d = value_after - value_before
    if abs(d) <= tolerance:
        return _r(ValueTransition.PATHWAY_RESOLVED if state_moved
                  else ValueTransition.UNCHANGED,
                  "the clinical state moved; the tracked value did not"
                  if state_moved else "value unchanged")
    return _r(ValueTransition.INCREASED if d > 0
              else ValueTransition.DECREASED,
              f"value moved by {d:+.4g}")


def _verdict(transitions, up, down, flat) -> str:
    """Three outcomes, not two.

    An earlier version returned NON-MONOTONIC whenever anything was neutral,
    so a run containing no monetary transitions at all reported the same
    reassuring verdict as a run that genuinely went both ways. A vacuous
    pass is worse than a warning.
    """
    if not transitions:
        return "NO TRANSITIONS — nothing was compared."
    if not up and not down:
        return ("NO QUANTITATIVE TRANSITIONS — every row moved state without "
                "moving a number. The direction claim is untested here: this "
                "is neither a pass nor a failure of the monotonicity check.")
    if not down:
        return ("MONOTONIC — every quantified modality increased the "
                "headline. This is the signature of a reporting layer that "
                "books something for every input, and must be explained.")
    return ("NON-MONOTONIC — additional modalities both raise and lower the "
            "headline, which is the expected behavior of a counterfactual "
            "model.")


def monotonicity_audit(transitions: list[TransitionResult]) -> dict:
    """Did stacking modalities only ever inflate the headline?

    The single check that distinguishes a genuinely multimodal engine from a
    reporting layer that books something for every new input. A sequence in
    which every transition increases is not proof of a bug -- but it is the
    signature of one, and a product making this claim must be able to show
    the sequence contains reductions.
    """
    up = [t for t in transitions if t.transition.increases_headline]
    down = [t for t in transitions if t.transition.reduces_headline]
    flat = [t for t in transitions
            if t.transition in (ValueTransition.UNCHANGED,
                                ValueTransition.PATHWAY_RESOLVED,
                                ValueTransition.STILL_UNRESOLVED)]
    return {
        "n_transitions": len(transitions),
        "n_increases": len(up), "n_decreases": len(down),
        "n_neutral": len(flat),
        "monotonically_increasing": bool(up) and not down,
        "no_quantitative_transitions": not up and not down,
        "contains_reduction": bool(down),
        "contains_retraction": any(
            t.transition is ValueTransition.VALUE_RETRACTED
            for t in transitions),
        "contains_state_change_without_value_change": any(
            t.transition is ValueTransition.PATHWAY_RESOLVED
            for t in transitions),
        "verdict": _verdict(transitions, up, down, flat),
    }
