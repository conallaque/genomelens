# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Action value and information value must never enter one total.

The brief calls this release-blocking, and it is the easiest error in the
subject to make: an intervention worth $10,000 that the genome selected can be
written up as $10,000 of action value plus $10,000 of genomic information value,
with both terms individually defensible and the total wrong by 100%.
"""

import itertools

import pytest

from econ.value_kind import (Additivity, NonAdditiveError, ValueClaim,
                             ValueKind, by_kind, check_additive, ruling, total)


def _claim(decision_id, kind, amount=1_000.0):
    return ValueClaim(decision_id, kind, amount)


# ── the release-blocking invariant ────────────────────────────────────────

def test_action_and_information_value_for_one_decision_cannot_be_summed():
    claims = [_claim("hfe", ValueKind.ACTION_VALUE, 10_000.0),
              _claim("hfe", ValueKind.INFORMATION_VALUE, 10_000.0)]
    with pytest.raises(NonAdditiveError, match="same dollars"):
        total(claims)


def test_the_same_two_kinds_from_different_decisions_are_additive():
    """The guard must key on decision identity. Refusing action value and
    information value globally would be useless -- two unrelated decisions may
    each contribute either kind."""
    assert total([_claim("hfe", ValueKind.ACTION_VALUE, 10_000.0),
                  _claim("pgx", ValueKind.INFORMATION_VALUE, 500.0)]) == 10_500.0


def test_two_decisions_may_both_contribute_action_value():
    assert total([_claim("a", ValueKind.ACTION_VALUE, 100.0),
                  _claim("b", ValueKind.ACTION_VALUE, 250.0)]) == 350.0


def test_replacement_cost_adds_to_both_action_and_information_value():
    """Avoided test fee and avoided adverse event are different dollars."""
    assert total([_claim("d", ValueKind.ACTION_VALUE, 100.0),
                  _claim("d", ValueKind.REPLACEMENT_COST, 50.0)]) == 150.0
    assert total([_claim("d", ValueKind.INFORMATION_VALUE, 100.0),
                  _claim("d", ValueKind.REPLACEMENT_COST, 50.0)]) == 150.0


def test_the_additivity_precondition_for_replacement_cost_holds():
    """That additivity is conditional, so the condition is checked here.

    It holds only while no information-value model internalises the test fee
    that `replacement_testing` books as avoided. If a PGx pathway ever acquires
    a test cost, `conditional_pgx_model` would charge for the same genotyping
    that the replacement arm credits as saved, and the two would stop being
    different dollars. Asserted against the live table rather than trusted.
    """
    from econ.value_of_information import PGX_CEA

    charging = {k: v for k, v in PGX_CEA.items()
                if v.get("cost") or v.get("intervention")}
    assert not charging, (
        "these PGx pathways now carry a test cost: "
        f"{sorted(charging)}. conditional_pgx_model builds its guided arm with "
        "testing_cost from that field, so the genotyping fee would be charged "
        "there AND credited as avoided by replacement_testing. The "
        "INFORMATION_VALUE + REPLACEMENT_COST ruling must become SAME_DOLLARS, "
        "or the fee must be removed from one side.")


@pytest.mark.parametrize("separate", [ValueKind.FAMILY_VALUE,
                                      ValueKind.REPRODUCTIVE_VALUE])
def test_other_beneficiaries_never_join_an_individual_total(separate):
    with pytest.raises(NonAdditiveError, match="own arm"):
        total([_claim("d", ValueKind.ACTION_VALUE), _claim("d", separate)])


def test_future_option_value_never_joins_a_current_action_total():
    with pytest.raises(NonAdditiveError):
        total([_claim("d", ValueKind.ACTION_VALUE),
               _claim("e", ValueKind.FUTURE_OPTION_VALUE)])


# ── the guard cannot go vacuous ───────────────────────────────────────────

def test_every_pair_of_kinds_has_an_explicit_ruling():
    """Exhaustive by construction. A new ValueKind cannot be added without
    deciding how it combines with every existing one -- which is the moment to
    think about it, rather than the moment it silently sums."""
    for a, b in itertools.combinations_with_replacement(list(ValueKind), 2):
        assert isinstance(ruling(a, b), Additivity)


def test_an_unruled_pair_raises_rather_than_defaulting_to_additive(monkeypatch):
    """Positive control for fail-closed. Remove a ruling and aggregation must
    refuse, not assume."""
    import econ.value_kind as vk

    pruned = dict(vk._PAIR_RULING)
    del pruned[frozenset((ValueKind.ACTION_VALUE, ValueKind.ACTION_VALUE))]
    monkeypatch.setattr(vk, "_PAIR_RULING", pruned)
    with pytest.raises(NonAdditiveError, match="no additivity ruling"):
        vk.total([_claim("a", ValueKind.ACTION_VALUE),
                  _claim("b", ValueKind.ACTION_VALUE)])


def test_flipping_the_ruling_to_additive_would_let_the_error_through(monkeypatch):
    """Mutation test. If SAME_DOLLARS were mistakenly recorded as ADDITIVE the
    $20,000 total would go through -- so the invariant test above is checking a
    live rule rather than an unreachable branch."""
    import econ.value_kind as vk

    mutated = dict(vk._PAIR_RULING)
    mutated[frozenset((ValueKind.ACTION_VALUE,
                       ValueKind.INFORMATION_VALUE))] = Additivity.ADDITIVE
    monkeypatch.setattr(vk, "_PAIR_RULING", mutated)
    assert vk.total([_claim("hfe", ValueKind.ACTION_VALUE, 10_000.0),
                     _claim("hfe", ValueKind.INFORMATION_VALUE, 10_000.0)]) \
        == 20_000.0, "the mutation did not change behavior, so the guard is inert"


# ── not-estimable is not zero ─────────────────────────────────────────────

def test_a_missing_value_must_carry_a_reason_and_is_not_zero():
    blocked = ValueClaim("hfe", ValueKind.ACTION_VALUE, None,
                         status="MISSING_PARAMETER",
                         reason="therapeutic phlebotomy cost is unsourced")
    assert blocked.amount is None and not blocked.is_estimated
    # It contributes nothing to a total, but it is not a zero in the report.
    assert total([blocked, _claim("x", ValueKind.ACTION_VALUE, 10.0)]) == 10.0
    assert by_kind([blocked])["action_value"]["total"] is None
    assert by_kind([blocked])["action_value"]["n_not_estimable"] == 1


def test_a_valueless_claim_without_a_reason_is_refused():
    with pytest.raises(ValueError, match="status and a reason"):
        ValueClaim("d", ValueKind.ACTION_VALUE, None)


def test_a_present_amount_cannot_carry_a_blocked_status():
    with pytest.raises(ValueError, match="must be modeled"):
        ValueClaim("d", ValueKind.ACTION_VALUE, 10.0,
                   status="MISSING_PARAMETER", reason="x")


def test_zero_and_none_do_not_report_the_same():
    computed_zero = by_kind([_claim("d", ValueKind.ACTION_VALUE, 0.0)])
    not_computed = by_kind([ValueClaim("d", ValueKind.ACTION_VALUE, None,
                                       status="NO_MODEL", reason="r")])
    assert computed_zero["action_value"]["total"] == 0.0
    assert not_computed["action_value"]["total"] is None


# ── the reporting shape ───────────────────────────────────────────────────

def test_by_kind_never_performs_an_illegal_addition():
    """Per-kind subtotals are always safe: each is internally additive, and
    nothing is summed across kinds. This is the shape a headline should use."""
    claims = [_claim("hfe", ValueKind.ACTION_VALUE, 10_000.0),
              _claim("hfe", ValueKind.INFORMATION_VALUE, 2_000.0),
              _claim("repro", ValueKind.REPRODUCTIVE_VALUE, 29_000.0)]
    with pytest.raises(NonAdditiveError):
        total(claims)                       # one number is impossible
    out = by_kind(claims)                   # several are not
    assert out["action_value"]["total"] == 10_000.0
    assert out["information_value"]["total"] == 2_000.0
    assert out["reproductive_value"]["total"] == 29_000.0
    assert out["future_option_value"]["total"] is None


def test_check_additive_ignores_unestimated_claims():
    """A blocked action value and a real information value for the same
    decision cannot collide, because there is no action figure to collide."""
    check_additive([
        ValueClaim("hfe", ValueKind.ACTION_VALUE, None,
                   status="MISSING_PARAMETER", reason="phlebotomy cost"),
        _claim("hfe", ValueKind.INFORMATION_VALUE, 2_000.0)])


# ── the guard's key must not be bypassable ────────────────────────────────

def test_a_stray_space_in_a_decision_id_cannot_defeat_the_guard():
    """`check_additive` decides "same decision" by string equality, so "hfe "
    and "hfe" were two decisions and the $10,000 + $10,000 total went straight
    through -- the precise error this module exists to prevent, reachable by
    one keystroke."""
    with pytest.raises(NonAdditiveError, match="same dollars"):
        total([ValueClaim("hfe ", ValueKind.ACTION_VALUE, 10_000.0),
               ValueClaim("hfe", ValueKind.INFORMATION_VALUE, 10_000.0)])


def test_an_empty_decision_id_is_refused_outright():
    with pytest.raises(ValueError, match="needs a decision_id"):
        ValueClaim("   ", ValueKind.ACTION_VALUE, 1.0)


@pytest.mark.parametrize("bad", [float("nan"), float("inf"), float("-inf")])
def test_non_finite_amounts_are_refused_rather_than_propagated(bad):
    """NaN traverses every subtotal silently and comes out the far end as a
    number-shaped nothing. A missing value is None with a reason."""
    with pytest.raises(ValueError):
        ValueClaim("d", ValueKind.ACTION_VALUE, bad)


def test_an_empty_total_is_none_and_agrees_with_by_kind():
    """`total` returned 0 while `by_kind` returned None for the same input --
    two functions in one file disagreeing about the distinction the file is
    written to defend."""
    assert total([]) is None
    blocked = ValueClaim("d", ValueKind.ACTION_VALUE, None,
                         status="NO_MODEL", reason="r")
    assert total([blocked]) is None
    assert by_kind([blocked])["action_value"]["total"] is None
