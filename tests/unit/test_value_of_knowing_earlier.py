# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The value of knowing earlier: null-vs-zero, timing, attribution.

Run 03 priced findings as though the alternative to knowing were never
knowing, and rendered unsupported quantities as 0. Both are corrected here,
and the tests are written so that the *refusals* are as load-bearing as the
calculations.
"""
from __future__ import annotations

import pytest

from econ.value_of_knowing_earlier import (Attribution, DiscoveryCounterfactual,
                                           HealthEffect, MODELED,
                                           NOT_APPLICABLE, Quantity, REFUSED,
                                           UNSUPPORTED, modeled,
                                           not_applicable, refused,
                                           unsupported)


# ── null is not zero ─────────────────────────────────────────────────────

def test_a_modelled_zero_is_a_real_claim() -> None:
    q = modeled(0.0, "intervention shown to have no survival effect")
    assert q.established and q.value == 0.0


def test_unsupported_must_not_carry_a_value() -> None:
    with pytest.raises(ValueError):
        Quantity(value=0.0, status=UNSUPPORTED, reason="x")


def test_modelled_must_carry_a_value() -> None:
    with pytest.raises(ValueError):
        Quantity(value=None, status=MODELED)


def test_every_non_modelled_status_requires_a_reason() -> None:
    for st in (UNSUPPORTED, REFUSED, NOT_APPLICABLE):
        with pytest.raises(ValueError):
            Quantity(status=st)


def test_the_three_refusal_kinds_are_distinguishable() -> None:
    assert unsupported("no evidence").status == UNSUPPORTED
    assert refused("phase unresolved").status == REFUSED
    assert not_applicable("no survival component").status == NOT_APPLICABLE
    for q in (unsupported("a"), refused("b"), not_applicable("c")):
        assert q.value is None and not q.established


# ── ΔLY and ΔQALY: separate channels, no imposed relationship ───────────

def _he(**kw):
    """Modeled effects need an explicit horizon and discount rate."""
    kw.setdefault("horizon_years", 30.0)
    kw.setdefault("discount_rate", 0.03)
    return HealthEffect(**kw)


def test_qaly_only_evidence_leaves_life_years_unsupported() -> None:
    h = _he(total_incremental_qalys=modeled(0.0105, "reference case"))
    assert h.total_incremental_qalys.established
    assert not h.incremental_life_years.established
    assert h.any_health_effect


def test_qalys_may_legitimately_exceed_life_years() -> None:
    """THE CORRECTED INVARIANT.

    An earlier version of this suite asserted ΔQALY <= ΔLY, reasoning that a
    utility weight cannot exceed 1. That guard rejected this engine's own
    output -- the Markov cross-check emits ΔLY 0.3218 with ΔQALY 0.4363 --
    because it conflated utility-per-year-LIVED (<= 1) with QALY gain from
    changing WHICH STATE those years are lived in (unbounded by ΔLY).

    Moving a year from Disease (0.68) to Well (0.90) gains 0.22 QALY with no
    life extension at all. Health economics imposes no relationship between
    the two, and a ratio guard false-positives on every morbidity-dominated
    pathway."""
    h = _he(incremental_life_years=modeled(0.3218),
            total_incremental_qalys=modeled(0.4363))
    assert h.total_incremental_qalys.value > h.incremental_life_years.value


def test_decomposition_must_add_up_when_both_components_modelled() -> None:
    with pytest.raises(ValueError, match="!="):
        _he(total_incremental_qalys=modeled(0.50),
            survival_qaly_gain=modeled(0.20),
            morbidity_qaly_gain=modeled(0.10))


def test_a_consistent_decomposition_is_accepted() -> None:
    h = _he(incremental_life_years=modeled(0.3218),
            total_incremental_qalys=modeled(0.4363),
            survival_qaly_gain=modeled(0.2863),
            morbidity_qaly_gain=modeled(0.1500))
    assert h.decomposition_established
    assert h.dominant_channel == "survival"


def test_morbidity_dominant_is_detected() -> None:
    h = _he(total_incremental_qalys=modeled(0.30),
            survival_qaly_gain=modeled(0.10),
            morbidity_qaly_gain=modeled(0.20))
    assert h.dominant_channel == "morbidity"


def test_decomposition_is_not_manufactured_from_a_total() -> None:
    """A source reporting only a total must NOT gain invented components."""
    h = _he(total_incremental_qalys=modeled(0.4363))
    assert not h.decomposition_established
    assert h.dominant_channel is None
    assert not h.survival_qaly_gain.established
    assert "does not decompose" in h.survival_qaly_gain.reason


# ── the invariants that ARE valid ────────────────────────────────────────

def test_negative_survival_requires_an_explicit_declaration() -> None:
    with pytest.raises(ValueError, match="survival_may_decrease"):
        _he(incremental_life_years=modeled(-0.2))


def test_a_declared_survival_tradeoff_is_allowed() -> None:
    h = _he(incremental_life_years=modeled(-0.2),
            total_incremental_qalys=modeled(0.4),
            survival_may_decrease=True)
    assert h.incremental_life_years.value == -0.2


def test_non_finite_values_are_refused() -> None:
    for bad in (float("inf"), float("nan")):
        with pytest.raises(ValueError, match="not finite"):
            _he(total_incremental_qalys=modeled(bad))


def test_a_modelled_effect_requires_an_explicit_horizon() -> None:
    with pytest.raises(ValueError, match="horizon_years"):
        HealthEffect(total_incremental_qalys=modeled(0.1), discount_rate=0.03)


def test_a_modelled_effect_requires_an_explicit_discount_rate() -> None:
    with pytest.raises(ValueError, match="discount_rate"):
        HealthEffect(total_incremental_qalys=modeled(0.1), horizon_years=30.0)


def test_an_unsupported_effect_needs_neither() -> None:
    assert HealthEffect().any_health_effect is False


@pytest.mark.parametrize("rng", [(-0.1, 1.0), (0.0, 1.2), (0.9, 0.2)])
def test_invalid_utility_ranges_are_refused(rng) -> None:
    with pytest.raises(ValueError):
        _he(total_incremental_qalys=modeled(0.1), utility_range=rng)


def test_synthetic_effects_are_flagged_as_such() -> None:
    h = _he(total_incremental_qalys=modeled(0.12), synthetic=True)
    assert h.as_dict()["synthetic"] is True


# ── discovery timing ─────────────────────────────────────────────────────

def _cf(**kw):
    base = dict(pathway_id="hfe:iron_overload")
    base.update(kw)
    return DiscoveryCounterfactual(**base)


def test_lead_time_requires_both_times() -> None:
    c = _cf()                                    # usual-care time unknown
    assert not c.expected_lead_time.established
    assert "usual-care" in c.expected_lead_time.reason


def test_lead_time_is_the_interval() -> None:
    c = _cf(usual_care_discovery_time=modeled(12.0, "symptom onset"),
            action_enabled_during_lead_time="start phlebotomy monitoring")
    assert c.expected_lead_time.value == 12.0


def test_lead_time_without_an_action_creates_no_opportunity() -> None:
    """Twelve years of warning is worth nothing if nothing can be done."""
    c = _cf(usual_care_discovery_time=modeled(12.0, "symptom onset"),
            action_enabled_during_lead_time="")
    assert c.expected_lead_time.established
    assert c.creates_opportunity is False


def test_zero_lead_time_creates_no_opportunity() -> None:
    c = _cf(usual_care_discovery_time=modeled(0.0, "found next week anyway"),
            action_enabled_during_lead_time="start monitoring")
    assert c.creates_opportunity is False


# ── attribution: the central correction ──────────────────────────────────

def test_unsourced_counterfactual_gives_null_not_the_total() -> None:
    """The single largest overstatement available to this product is
    reporting total management value as genomic value."""
    a = Attribution(pathway_id="p", management_nmb=modeled(50000.0))
    g = a.genomic_incremental_nmb
    assert not g.established and g.value is None
    assert "usual care never detects" in g.reason


def test_usual_care_that_finds_it_anyway_collapses_genomic_value() -> None:
    c = _cf(usual_care_discovery_time=modeled(0.5, "routine bloods"),
            usual_care_detection_probability=modeled(0.95),
            genomic_detection_probability=modeled(1.0),
            action_enabled_during_lead_time="earlier monitoring")
    a = Attribution(pathway_id="p", management_nmb=modeled(50000.0),
                    counterfactual=c)
    g = a.genomic_incremental_nmb
    assert g.established
    assert g.value == pytest.approx(2500.0)          # 50000 * (1 - 0.95)
    assert g.value < a.management_nmb.value / 10


def test_usual_care_that_rarely_finds_it_preserves_genomic_value() -> None:
    c = _cf(usual_care_discovery_time=modeled(15.0, "after organ damage"),
            usual_care_detection_probability=modeled(0.10),
            genomic_detection_probability=modeled(1.0),
            action_enabled_during_lead_time="surveillance and phlebotomy")
    a = Attribution(pathway_id="p", management_nmb=modeled(50000.0),
                    counterfactual=c)
    assert a.genomic_incremental_nmb.value == pytest.approx(45000.0)


def test_detection_without_an_available_action_is_worth_zero() -> None:
    """A MODELED zero, not a null: we know the answer and it is nil."""
    c = _cf(usual_care_discovery_time=modeled(20.0, "never, practically"),
            usual_care_detection_probability=modeled(0.0),
            genomic_detection_probability=modeled(1.0),
            action_enabled_during_lead_time="")
    a = Attribution(pathway_id="p", management_nmb=modeled(50000.0),
                    counterfactual=c)
    g = a.genomic_incremental_nmb
    assert g.established and g.value == 0.0
    assert "changes nothing" in g.provenance


def test_no_management_value_means_no_attributable_share() -> None:
    a = Attribution(pathway_id="p")
    assert not a.genomic_incremental_nmb.established


def test_genomic_value_never_exceeds_management_value() -> None:
    c = _cf(usual_care_discovery_time=modeled(30.0, "never"),
            usual_care_detection_probability=modeled(0.0),
            genomic_detection_probability=modeled(1.0),
            action_enabled_during_lead_time="act")
    a = Attribution(pathway_id="p", management_nmb=modeled(1000.0),
                    counterfactual=c)
    assert a.genomic_incremental_nmb.value <= a.management_nmb.value


def test_serialisation_keeps_status_and_reason() -> None:
    a = Attribution(pathway_id="p", management_nmb=modeled(100.0))
    d = a.as_dict()
    assert d["genomic_incremental_nmb"]["value"] is None
    assert d["genomic_incremental_nmb"]["status"] == UNSUPPORTED
    assert d["genomic_incremental_nmb"]["reason"]
    assert d["counterfactual_is_sourced"] is False


# ── attribution v1 must declare its own limitation ──────────────────────

def test_attribution_declares_its_model_version() -> None:
    a = Attribution(pathway_id="p")
    assert a.MODEL_VERSION == "v1-detection-differential"
    assert a.as_dict()["attribution_model_version"] == a.MODEL_VERSION


def test_lead_time_does_not_yet_affect_the_figure() -> None:
    """v1 attributes on detection probability ALONE. Two pathways with the
    same probabilities and wildly different lead times get the same answer.

    This test exists to make that limitation visible and to fail loudly when
    v2 fixes it — at which point it should be rewritten, not deleted."""
    def mk(lead):
        c = DiscoveryCounterfactual(
            pathway_id="p",
            usual_care_discovery_time=modeled(lead, "demo"),
            usual_care_detection_probability=modeled(0.5),
            genomic_detection_probability=modeled(1.0),
            action_enabled_during_lead_time="act")
        return Attribution(pathway_id="p", management_nmb=modeled(10000.0),
                           counterfactual=c)

    six_months, fifteen_years = mk(0.5), mk(15.0)
    assert (six_months.genomic_incremental_nmb.value
            == fifteen_years.genomic_incremental_nmb.value), (
        "v1 ignores lead time; if this now differs, v2 has landed")
    assert six_months.as_dict()["lead_time_used_in_attribution"] is False


def test_provenance_names_the_unused_lead_time() -> None:
    c = DiscoveryCounterfactual(
        pathway_id="p", usual_care_discovery_time=modeled(7.0, "demo"),
        usual_care_detection_probability=modeled(0.45),
        genomic_detection_probability=modeled(1.0),
        action_enabled_during_lead_time="phlebotomy")
    a = Attribution(pathway_id="p", management_nmb=modeled(18000.0),
                    counterfactual=c)
    prov = a.genomic_incremental_nmb.provenance
    assert "v1-detection-differential" in prov
    assert "NOT used in v1" in prov
