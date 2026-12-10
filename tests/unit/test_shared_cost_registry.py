# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""One reference year, one hospital index, and no silent zeros."""
from __future__ import annotations

import pytest

from econ.shared_cost_registry import (COSTS, INDEX_VALUES, REFERENCE_YEAR,
                                       UNPRICED, CostItem, Perspective,
                                       PriceIndex, SourceType, audit,
                                       costs_for, rebase)


def test_the_reference_year_is_the_latest_complete_one():
    """2026 has eight months and no annual average."""
    assert REFERENCE_YEAR == 2025
    for idx in PriceIndex:
        assert REFERENCE_YEAR in INDEX_VALUES[idx]
        assert 2026 not in INDEX_VALUES[idx]


def test_only_the_producer_index_is_for_hospital_costs():
    """CMS assigns hospital care to the hospital PPI and reserves CPI
    for consumer-facing categories. A CPI-based rebasing of a hospital
    cost is a category error that looks like diligence."""
    assert PriceIndex.PPI_HOSPITALS.appropriate_for_hospital_costs
    for idx in (PriceIndex.CPI_MEDICAL_CARE,
                PriceIndex.CPI_MEDICAL_SERVICES):
        assert not idx.appropriate_for_hospital_costs


def test_the_alternative_index_disagrees_about_the_year():
    a = audit()
    assert "2024" in a["alternative_index_note"]
    assert "do not align" in a["alternative_index_note"]


def test_the_reference_year_choice_states_its_rationale():
    assert "complete calendar year" in audit()["reference_year_rationale"]


# ── rebasing returns the transformation, not just the answer ─────────

def test_rebasing_preserves_the_whole_transformation():
    r = rebase(1000.0, 2022)
    for k in ("original_value", "original_price_year", "target_value",
              "target_price_year", "inflation_source", "factor",
              "index_from", "index_to", "currency"):
        assert k in r, k
    assert r["inflation_source"] == "PCU622110622110"


def test_rebasing_to_the_same_year_is_the_identity():
    r = rebase(1234.56, 2025)
    assert r["factor"] == pytest.approx(1.0)
    assert r["target_value"] == pytest.approx(1234.56)


def test_rebasing_a_year_with_no_published_average_is_refused():
    with pytest.raises(ValueError, match="no published annual average"):
        rebase(100.0, 2026)


def test_the_two_indices_give_materially_different_factors():
    """Which is why the index must be recorded, not assumed."""
    ppi = rebase(1000.0, 2021, index=PriceIndex.PPI_HOSPITALS)["factor"]
    cpi = rebase(1000.0, 2021, index=PriceIndex.CPI_MEDICAL_CARE)["factor"]
    assert abs(ppi - cpi) > 0.02


def test_an_administered_rate_may_not_be_deflated():
    """A fee schedule set for a forward year has no history to deflate
    to; deflating it would invent one."""
    for c in COSTS.values():
        if c.is_administered_rate:
            assert not c.may_be_deflated


# ── the registry's own integrity ────────────────────────────────────

def test_a_base_case_cost_must_carry_a_price_year():
    with pytest.raises(ValueError, match="needs a price year"):
        CostItem(cost_id="X", clinical_event="e", resource="r",
                 value=1.0, price_year=None,
                 perspective=Perspective.PAYER, source="s",
                 source_type=SourceType.PEER_REVIEWED, unit="u",
                 recurring=False, uncertainty="none",
                 serves_pathways=(), usable_base_case=True)


def test_an_unusable_cost_must_say_why():
    with pytest.raises(ValueError, match="state why it is not usable"):
        CostItem(cost_id="X", clinical_event="e", resource="r",
                 value=1.0, price_year=2025,
                 perspective=Perspective.PAYER, source="s",
                 source_type=SourceType.PEER_REVIEWED, unit="u",
                 recurring=False, uncertainty="none",
                 serves_pathways=(), usable_base_case=False)


def test_no_perspective_pools_with_another():
    """Hospital costs excluding physician fees, payer payments,
    administered rates and modeled constructions are four
    incompatible families."""
    for p in Perspective:
        assert p.may_pool_with == ()


def test_every_cost_names_the_pathways_it_serves():
    for c in COSTS.values():
        assert c.serves_pathways, c.cost_id


def test_scope_is_limited_to_the_open_pathways():
    """A general cost encyclopedia is a liability: every unused row is
    a value someone can reach for without checking its fit."""
    served = audit()["pathways_served"]
    assert served == ["benefit:reproductive:cftr_partner_screening"]


# ── unpriced resources are first-class, never zero ──────────────────

def test_unpriceable_resources_are_recorded_rather_than_omitted():
    """A component merely absent from a registry silently becomes
    zero."""
    assert "genetic_counselling_session" in UNPRICED
    assert "NO US PRICE EXISTS" in UNPRICED["genetic_counselling_session"]


def test_the_counselling_gap_explains_why_no_amount_may_be_computed():
    txt = UNPRICED["genetic_counselling_session"]
    assert "96040" in txt and "status N" in txt
    assert "fictitious" in txt


def test_cftr_has_its_cascade_components():
    items = costs_for("benefit:reproductive:cftr_partner_screening")
    assert len(items) == 4
    assert all(c.usable_base_case for c in items)
    assert all(c.price_year == 2026 for c in items)
