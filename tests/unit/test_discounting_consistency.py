# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Discounting is applied the same way on every branch of one sum.

Two defects, both one-directional and both inside figures this engine
publishes.

THE ANNUITY FACTOR was a half-correction: it added 0.5 at t=0 without
subtracting half the final discounted period. The trapezoidal form needs a
half weight at BOTH ends. The error runs +9.3% at 5 years to +1.0% at 30,
and the horizons actually used are 20, 25 and 30 -- so about a percent on
every discounted benefit, in a formula docs/METHODS.md publishes where a
reader could reproduce it and get a different number than the code.

THE PGx BRANCH applied neither the discount factor nor the marginal-cost
fraction, four lines above a COI branch that applied both, inside one sum.
`disc` was computed for both and used by only one. Both omissions ran the
same way, so PGx value was inflated relative to COI value and the pathway
MIX was distorted, not only the level.
"""

import pytest

from econ.value_of_information import (MARGINAL_COST_FRACTION, _annuity_pv,
                                       _finding_nmb)


def _naive(T, r):
    """The previous formula, for comparison."""
    return sum(1.0 / (1.0 + r) ** t for t in range(1, T + 1)) + 0.5


@pytest.mark.parametrize("T", [5, 10, 20, 25, 30])
def test_the_annuity_carries_a_half_weight_at_both_ends(T):
    r = 0.03
    expected = (0.5 + sum(1.0 / (1 + r) ** t for t in range(1, T + 1))
                - 0.5 / (1 + r) ** T)
    assert _annuity_pv(T, r) == pytest.approx(expected, abs=1e-9)


@pytest.mark.parametrize("T", [5, 10, 20, 25, 30])
def test_the_correction_reduces_the_factor(T):
    """One-directional: the missing terminal weight only ever overstated."""
    assert _annuity_pv(T, 0.03) < _naive(T, 0.03)


def test_the_overstatement_was_largest_at_short_horizons():
    """+9.3% at 5 years, +1.0% at 30. Worth stating because a reader might
    assume a discounting error grows with the horizon; this one shrinks."""
    five = _naive(5, 0.03) / _annuity_pv(5, 0.03) - 1
    thirty = _naive(30, 0.03) / _annuity_pv(30, 0.03) - 1
    assert five > thirty
    assert five == pytest.approx(0.0928, abs=0.002)


def test_a_zero_rate_is_just_the_horizon():
    assert _annuity_pv(10, 0.0) == 10


def test_a_zero_horizon_discounts_nothing():
    assert _annuity_pv(0, 0.03) == 0.0


# ── branch symmetry ───────────────────────────────────────────────────────

def _pgx(rate=0.03, **kw):
    """A PGx finding AS THE PIPELINE BUILDS IT -- with a horizon.

    The horizon key is load-bearing and its absence is the second half of
    this defect: `disc` is gated on the key being present, so a finding
    without one is not discounted at all however carefully the branch
    multiplies by the factor.
    """
    f = {"kind": "pgx", "pgx_key": "PGx-generic", "confidence": "moderate",
         "horizon": 20, "intervention": 100.0}
    f.update(kw)
    return _finding_nmb(f, 100_000.0, rate)[0]


def test_the_pgx_branch_is_now_discounted():
    assert _pgx(rate=0.0) > _pgx(rate=0.03) > _pgx(rate=0.08)


def test_a_pgx_finding_without_a_horizon_is_not_discounted_at_all():
    """The trap this documents: `disc` collapses to 1.0 when the key is
    missing, so the branch silently claims the value accrues today. Applying
    the factor was necessary and not sufficient."""
    bare = {"kind": "pgx", "pgx_key": "PGx-generic", "confidence": "moderate",
            "intervention": 100.0}
    assert _finding_nmb(bare, 100_000.0, 0.0)[0] == pytest.approx(
        _finding_nmb(bare, 100_000.0, 0.08)[0], abs=0.01)


def test_the_pipeline_gives_pgx_findings_a_horizon():
    """The fix that makes the branch fix matter."""
    import inspect

    import econ.value_of_information as voi
    src = inspect.getsource(voi)
    i = src.index('"kind": "pgx"')
    assert '"horizon"' in src[i:i + 1400]


def test_the_pgx_branch_applies_the_marginal_cost_fraction():
    """The COI branch four lines below applies it. An averted adverse drug
    reaction frees marginal cost exactly as an averted disease case does."""
    assert 0.0 < MARGINAL_COST_FRACTION < 1.0
    import inspect

    import econ.value_of_information as voi
    src = inspect.getsource(voi._finding_nmb)
    pgx_block = src[src.index('if f["kind"] == "pgx"'):src.index("else:")]
    # the fraction is the registry's, read once at the top of the function (A2, 2026-11-22)
    assert '_mcf = _econ_params.value("marginal_cost_fraction")' in src
    assert "_mcf" in pgx_block
    assert "* disc" in pgx_block


def test_both_branches_respond_to_the_discount_rate():
    """Anti-vacuity in the strongest form: if one branch ignored the rate,
    the two would not move together."""
    coi = {"kind": "coi", "coi_key": "Pathogenic", "p_event": 0.2,
           "rrr": 0.3, "qaly": 0.5, "confidence": "moderate", "horizon": 25,
           "intervention": 500.0}
    for f in (coi, {"kind": "pgx", "pgx_key": "PGx-generic",
                    "confidence": "moderate", "horizon": 20,
                    "intervention": 100.0}):
        low = _finding_nmb(f, 100_000.0, 0.0)[0]
        high = _finding_nmb(f, 100_000.0, 0.08)[0]
        assert high < low, f"{f['kind']} branch ignores the discount rate"
