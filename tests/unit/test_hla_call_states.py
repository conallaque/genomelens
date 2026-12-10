# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""An HLA negative is only a negative when the evidence could have found it.

`HlaTypingMethod` already recorded HOW an allele question was asked. Nothing
recorded the OUTCOME, so four different situations shared one representation:
a caller that ran and found nothing, a caller that ran and could not decide, a
caller that could not cover the locus, and a caller that never ran.

The asymmetry this encodes: a positive call is self-supporting -- finding
B*57:01 means it is there. A negative is not. "Not reported" is a clinical
negative only if the caller ran, had coverage, resolved to the field the
question needs, and hit no ambiguity.

PROXY_NEGATIVE deliberately does not qualify. Linkage disequilibrium decays
across populations, so a tag not validated in the person's ancestry is
evidence about linkage, not about the allele -- and the abacavir label asks
for typing rather than inference.
"""

import pytest

from core.hla_state import (HlaCallState as S, HlaTypingMethod as M,
                            state_is_consistent_with_method as consistent)


def test_exactly_one_state_is_a_clinical_negative():
    negatives = [s for s in S if s.is_clinically_negative]
    assert negatives == [S.CALLED_ABSENT_WITH_SUFFICIENT_EVIDENCE]


@pytest.mark.parametrize("state", [
    S.AMBIGUOUS, S.INSUFFICIENT_COVERAGE, S.CALLER_FAILURE,
    S.PROXY_NEGATIVE, S.NOT_TESTED,
])
def test_no_other_absence_shaped_state_is_a_negative(state):
    """Each of these looks like 'we did not find it' and none of them is."""
    assert not state.is_clinically_negative


def test_a_proxy_negative_is_not_a_clinical_negative():
    """Called out separately because it is the one most likely to be
    misread: it has a real measurement behind it, just not of the allele."""
    assert S.PROXY_NEGATIVE.is_positive_evidence is False
    assert S.PROXY_NEGATIVE.is_clinically_negative is False


def test_caller_failure_is_not_absence():
    """The worst outcome in the enum if flattened: the caller crashed and
    the report says the allele is not there."""
    assert not S.CALLER_FAILURE.is_clinically_negative


def test_both_positives_are_evidence_but_only_one_needs_no_confirmation():
    assert S.CALLED_PRESENT.is_positive_evidence
    assert S.PROXY_POSITIVE.is_positive_evidence
    assert not S.CALLED_PRESENT.requires_confirmatory_typing
    assert S.PROXY_POSITIVE.requires_confirmatory_typing


@pytest.mark.parametrize("state", [s for s in S if s is not S.CALLED_PRESENT])
def test_everything_short_of_a_direct_call_needs_confirmatory_typing(state):
    assert state.requires_confirmatory_typing


# ── method/state consistency ──────────────────────────────────────────────

def test_a_proxy_cannot_claim_a_direct_absence():
    """The forgery this blocks: a tag SNP recorded with the one state that
    is allowed to be read as a clinical negative."""
    assert not consistent(S.CALLED_ABSENT_WITH_SUFFICIENT_EVIDENCE, M.TAG_PROXY)
    assert not consistent(S.CALLED_PRESENT, M.TAG_PROXY)


def test_a_direct_caller_cannot_report_a_proxy_state():
    """The other direction: a direct call recorded as proxy evidence would
    understate it and could let a proxy supersede it."""
    assert not consistent(S.PROXY_POSITIVE, M.DIRECT)
    assert not consistent(S.PROXY_NEGATIVE, M.DIRECT)


def test_the_legitimate_pairings_are_accepted():
    """Anti-vacuity: the checker must not simply reject everything."""
    assert consistent(S.CALLED_PRESENT, M.DIRECT)
    assert consistent(S.AMBIGUOUS, M.DIRECT)
    assert consistent(S.PROXY_POSITIVE, M.TAG_PROXY)
    assert consistent(S.NOT_TESTED, M.UNTYPEABLE)


def test_imputation_cannot_report_insufficient_coverage():
    """Imputation is an inference over a panel. It has no reads to be short
    of, so borrowing a read-based failure mode would misdescribe it."""
    assert not consistent(S.INSUFFICIENT_COVERAGE, M.IMPUTED)
    assert consistent(S.AMBIGUOUS, M.IMPUTED)


def test_the_typing_method_enum_is_unchanged():
    """These states are ORTHOGONAL to method, not a replacement for it. A
    direct call that could not decide and a proxy that decided are different
    on both axes, and one axis cannot express that."""
    assert {m.value for m in M} == {
        "direct", "imputed", "tag_proxy", "untypeable"}
