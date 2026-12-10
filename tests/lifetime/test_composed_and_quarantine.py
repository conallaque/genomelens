# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Composed mortality must show its equation; legacy paths must not qualify."""
from __future__ import annotations

import pytest

from econ.lifetime.composed_mortality import (DPYD_TREATMENT_RELATED_DEATH,
                                              ComponentEvidence,
                                              ComposedMortalityEffect,
                                              MortalityComponent)
from econ.mortality_semantics import MortalityEffectState


# ── A23: the decomposition is part of the result ─────────────────────

def test_a_composed_effect_needs_at_least_two_components():
    one = MortalityComponent("x", 0.5, "p", ComponentEvidence.MEASURED,
                             "src", "per carrier", 0.4, 0.6)
    with pytest.raises(ValueError, match="not a composition"):
        ComposedMortalityEffect("p", "x", (one,), "death")


def test_a_composed_effect_needs_a_stated_equation():
    c = MortalityComponent("x", 0.5, "p", ComponentEvidence.MEASURED,
                           "s", "d", 0.4, 0.6)
    with pytest.raises(ValueError, match="no stated equation"):
        ComposedMortalityEffect("p", "  ", (c, c), "death")


def test_the_registered_composition_exposes_every_part():
    d = DPYD_TREATMENT_RELATED_DEATH.decomposition()
    assert d["equation"]
    assert len(d["components"]) == 2
    for c in d["components"]:
        assert c["source"] and c["denominator"] and c["unit"]
    assert d["point_estimate"] == pytest.approx(0.023 * 0.90)


def test_one_assumption_caps_the_whole_product():
    """A24. Sampling the sourced factors does not upgrade the asserted
    one: the resulting interval describes the others."""
    e = DPYD_TREATMENT_RELATED_DEATH
    assert not e.permits_validated_numeric
    assert [c.name for c in e.assumption_components] == \
        ["dose_reduction_effect"]
    assert e.state is MortalityEffectState.MORTALITY_EFFECT_COMPOSED


def test_a_component_without_an_interval_blocks_psa():
    e = DPYD_TREATMENT_RELATED_DEATH
    assert not e.psa_ready
    assert [c.name for c in e.components_without_intervals] == \
        ["dose_reduction_effect"]


def test_a_fully_measured_composition_would_permit_numeric():
    """Proves the cap tracks the evidence rather than the label."""
    a = MortalityComponent("case_fatality", 0.02, "p",
                           ComponentEvidence.MEASURED, "s", "per carrier",
                           0.01, 0.03)
    b = MortalityComponent("effect", 0.5, "rr", ComponentEvidence.MEASURED,
                           "s", "per carrier", 0.3, 0.7)
    e = ComposedMortalityEffect("p", "a x b", (a, b), "death")
    assert e.permits_validated_numeric and e.psa_ready


def test_the_composed_state_still_never_headlines():
    """Even fully measured, COMPOSED is not a direct estimate."""
    s = MortalityEffectState.MORTALITY_EFFECT_COMPOSED
    assert s.permits_a_numeric_delta_ly
    assert not s.permits_a_headline_delta_ly


# ── A20: the legacy engine cannot produce a qualified life-year ──────

def test_the_legacy_markov_module_can_never_be_evidence_qualified():
    from econ import markov
    assert markov.LEGACY_LY_BASIS["registered"] is False
    assert "Gompertz" in markov.LEGACY_LY_BASIS["mortality_model"]
    res = markov.markov_cost_effectiveness()
    assert res["life_years_evidence_qualified"] is False
    markov.assert_not_evidence_qualified(res)


def test_the_canonical_engine_refuses_to_qualify_an_unregistered_default():
    from econ.engine import run_markov
    r = run_markov(start_age=50, annual_incidence=0.01, coi_cost=20_000,
                   disutility=0.1)
    assert r.evidence_qualified is False, (
        "an unregistered excess-mortality default must never back a "
        "survival claim")


def test_the_legacy_engine_cannot_qualify_on_its_integration_alone():
    """From the adversarial review: an evidence-tier mortality input and
    a clean run could both be satisfied while the life-years were still
    integrated by a weight vector that does not sum to the interval
    length. The convention is now a third required condition, and since
    this engine's convention is a literal it can never be met here."""
    from econ.engine import run_markov
    r = run_markov(start_age=50, annual_incidence=0.01, coi_cost=20_000,
                   disutility=0.1)
    assert r.integration_convention == "LEGACY_NONVALIDATED_INTEGRATION"
    assert not r.integration_validated
    assert not r.evidence_qualified
    assert r.to_dict()["integration_validated"] is False
