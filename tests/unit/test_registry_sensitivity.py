# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""What may vary in a PSA, and what may not.

The tranche brief asked for a distinction this repository had blurred:
**fixed published coefficients** and **economic / treatment-effect
parameters** are not the same kind of number, and only the second kind
belongs in a sensitivity analysis.

* The 40 AHA PREVENT coefficients are point estimates from a fitted model,
  verified against Khan et al.'s supplemental Table S12.A. Perturbing one
  would not express uncertainty about the world, it would express a different
  model. They are correctly absent from the registry. (Their real
  uncertainty — published standard errors — was never retrieved, so it is
  not propagated at all. That is a stated gap, not a silent one.)
* `statin_rrr_primary` and `coi_mace` are estimates with intervals, and a
  result that does not move when they move is a result the PSA cannot see.

The defect these tests exist for: a hardcoded copy of a registered parameter
looks sourced, sits next to a comment naming its registry key, and silently
freezes the value. Measured in `health_economics.py`, zeroing
`statin_rrr_primary` left the booked avoided cost unchanged at $3,895.76.
"""
from __future__ import annotations

import inspect

import pytest

import econ.health_economics as he
import econ.lipid_pathways as lp
import econ.params as ep


# ── economic parameters must move the numbers that depend on them ────────

@pytest.mark.parametrize("accessor,key", [
    (lambda: lp.statin_rrr(), "statin_rrr_primary"),
    (lambda: lp.mace_cost(), "coi_mace"),
    (lambda: he._statin_rrr(), "statin_rrr_primary"),
    (lambda: he._mace_cost(), "coi_mace"),
    (lambda: he._mace_qaly(), "qaly_loss_mace"),
])
def test_an_override_reaches_the_accessor(accessor, key) -> None:
    """`ep.overridden` is what the PSA and the tornado use
    (econ/decision.py:79 and :218). An accessor it cannot reach is
    invisible to both."""
    declared = accessor()
    probe = declared + 1.0 if declared is not None else 1.0
    with ep.overridden({key: probe}):
        # a dollar parameter with a price year is read restated from it (D-039); the override is in its stored dollars
        assert accessor() == pytest.approx(ep.restate(probe, key)), (
            f"{key} override did not reach the accessor — this is a frozen "
            f"copy, not a registry read")
    assert accessor() == pytest.approx(declared), "override leaked"


def test_zeroing_the_treatment_effect_zeroes_the_effect() -> None:
    """The specific check the brief named. A booked quantity built on an
    RRR must vanish when the RRR does; if it does not, the RRR was
    decorative."""
    with ep.overridden({"statin_rrr_primary": 0.0}):
        assert he._statin_rrr() == 0.0
        assert lp.statin_rrr() == 0.0
        avoided = 0.05 * he._mace_cost() * he._statin_rrr()
        assert avoided == 0.0


def test_the_frozen_copies_are_no_longer_reachable() -> None:
    """A constant nobody reads yet is a trap for the next caller, so the
    check is that the NAME is gone, not that a literal is absent.

    Written the other way first — grepping the source for
    `"STATIN_RRR = 0.27"` — and it failed immediately, on the comment that
    explains the removal. Third time this tranche that a source-text
    assertion has measured the wrong thing.
    """
    assert not hasattr(lp, "STATIN_RRR"), "the frozen name is still exported"
    assert not hasattr(lp, "MACE_COST")
    # and what replaced them is a registry read, not a renamed literal
    for name in ("statin_rrr", "mace_cost"):
        fn = getattr(lp, name)
        assert callable(fn)
        assert "params" in inspect.getsource(fn), (
            f"{name} does not consult the registry")


# ── fixed published coefficients must NOT be swept ───────────────────────

def test_prevent_coefficients_are_not_registry_parameters() -> None:
    """Verified point estimates of a fitted model, not uncertain inputs.

    Sweeping one would not widen an interval; it would silently evaluate a
    DIFFERENT equation than the one Khan et al. published and this
    repository verified.
    """
    from wellness.bloodwork import _PREVENT_ASCVD_10YR as C
    coefficient_values = {round(v, 7) for sex in C for v in C[sex].values()}
    registered = {round(float(p.value), 7) for p in ep._REGISTRY}
    collisions = coefficient_values & registered
    assert not collisions, (
        f"a PREVENT coefficient is also a registered parameter: {collisions}")
    keys = {p.key for p in ep._REGISTRY}
    assert not [k for k in keys if "prevent" in k.lower()]


def test_the_unpropagated_coefficient_uncertainty_is_declared_not_hidden(
) -> None:
    """The honest half of the above: excluding the coefficients from PSA is
    right, and it also means their sampling uncertainty is nowhere. The
    chain link has to say so rather than implying a verified equation is a
    certain one."""
    from econ.prevent_chain import RISK_EQUATION, prevent_chain
    link = next(l for l in prevent_chain().links if l.name == RISK_EQUATION)
    assert "not" in link.uncertainty and "propagated" in link.uncertainty
