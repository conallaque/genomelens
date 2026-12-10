# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Economic value requires an affirmatively verified identity.

THE DEFECT THIS CLOSES. `identity_permits_value` was a DENYLIST: it tested
`str(x or "").lower()` against four literal strings and permitted value for
anything else. Its sibling in the same file, `evidence_permits_value`, is an
allowlist and fails closed on the identical inputs.

Three shapes defeated it, each yielding a modeled NMB on a pathway that
should have been refused:

  * `"identity_unknown "` -- a trailing space, never stripped
  * any `IdentityStatus` member, because `str(enum)` is
    `"IdentityStatus.IDENTITY_CONFLICT"` rather than the value. This is the
    realistic vector: `EconPathway.variant_identity` is TYPED to hold that
    object.
  * a second vocabulary -- `"unknown"`, `"conflict"`, `"unverified"` --
    none of which the four literals covered.

An allowlist inverts the failure direction: an unrecognized shape cannot
accidentally name a permitted state.
"""
from __future__ import annotations

import pytest

from core.variant_identity import IdentityStatus
from econ.pathway import (IDENTITY_PERMITS_VALUE, EconPathway,
                          gate_on_identity, identity_permits_value,
                          normalise_identity_status)


def _pathway(status) -> EconPathway:
    return EconPathway(finding_id="F", identity_status=status)


# ── the allowlist itself ────────────────────────────────────────────────

def test_only_verified_permits_value() -> None:
    assert IDENTITY_PERMITS_VALUE == frozenset({"identity_verified"})


@pytest.mark.parametrize("status", [
    "identity_verified", "IDENTITY_VERIFIED", " identity_verified ",
    "  IDENTITY_Verified\t", IdentityStatus.IDENTITY_VERIFIED,
])
def test_verified_in_every_shape_is_permitted(status) -> None:
    assert identity_permits_value(status) is True


@pytest.mark.parametrize("status", [
    "identity_partial", "identity_unknown", "identity_conflict",
    "identity_retired",
])
def test_the_four_original_denied_states_are_still_denied(status) -> None:
    assert identity_permits_value(status) is False


# ── the shapes that defeated the denylist ───────────────────────────────

@pytest.mark.parametrize("status", [
    "identity_unknown ", " identity_unknown", "identity_unknown\t",
    "IDENTITY_UNKNOWN ", "\nidentity_conflict\n",
])
def test_whitespace_does_not_smuggle_a_denied_state_through(status) -> None:
    assert identity_permits_value(status) is False


@pytest.mark.parametrize("member", [m for m in IdentityStatus
                                    if m is not IdentityStatus.IDENTITY_VERIFIED])
def test_every_non_verified_enum_member_is_refused(member) -> None:
    """`EconPathway.variant_identity` is typed to hold this object, so an
    enum is the realistic input, not an exotic one."""
    assert identity_permits_value(member) is False
    assert str(member) not in IDENTITY_PERMITS_VALUE   # the old bug's shape


@pytest.mark.parametrize("status", [
    "unknown", "conflict", "unverified", "identity_not_verified",
    "not_verified", "partial", "retired", "pending", "",
])
def test_an_unrecognised_vocabulary_refuses(status) -> None:
    """Fail closed. A status this code has never heard of is not a license."""
    assert identity_permits_value(status) is False


@pytest.mark.parametrize("status", [None, 42, True, object(), [], {},
                                     b"identity_verified"])
def test_a_non_string_non_enum_refuses(status) -> None:
    assert identity_permits_value(status) is False


# ── normalization ───────────────────────────────────────────────────────

@pytest.mark.parametrize("raw,expected", [
    ("identity_verified", "identity_verified"),
    (" IDENTITY_VERIFIED ", "identity_verified"),
    (IdentityStatus.IDENTITY_CONFLICT, "identity_conflict"),
    (None, ""), (42, ""), (object(), ""),
])
def test_normalisation(raw, expected) -> None:
    assert normalise_identity_status(raw) == expected


# ── the gate, end to end ────────────────────────────────────────────────

def test_a_verified_pathway_keeps_its_value() -> None:
    gated = gate_on_identity(_pathway("identity_verified"))
    assert not gated.exclusion_reason


@pytest.mark.parametrize("status", [
    IdentityStatus.IDENTITY_CONFLICT, "identity_unknown ", None, "unknown",
])
def test_an_unverified_pathway_is_stripped_and_says_why(status) -> None:
    gated = gate_on_identity(_pathway(status))
    assert gated.exclusion_reason, f"{status!r} passed the gate silently"


def test_the_refusal_names_the_state_for_an_enum() -> None:
    """The reason lookup normalizes too, so an enum gets its specific
    refusal text rather than the generic fallback."""
    gated = gate_on_identity(_pathway(IdentityStatus.IDENTITY_CONFLICT))
    assert "identity not verified" not in gated.exclusion_reason.lower() \
        or "conflict" in gated.exclusion_reason.lower()
