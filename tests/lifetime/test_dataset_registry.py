# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Role is assigned, not inferred; and there is exactly one authority."""
from __future__ import annotations

import pytest

from econ.lifetime.dataset_registry import (DATASETS, DatasetRole,
                                            EngineLayer,
                                            MortalityDataPolicy,
                                            ProvenanceTier, audit, get,
                                            production_dataset)


def test_exactly_one_production_authority_per_layer():
    """Two engines with different measure requirements legitimately need
    two authorities. The invariant is one PER LAYER, not one globally --
    forcing a single global authority made the loader and the registry
    disagree about the same file."""
    assert (production_dataset(EngineLayer.LIFETIME).dataset_id
            == "ssa_period_life_table_2023_TR2026")
    assert (production_dataset(EngineLayer.LEGACY_COHORT_ENGINE).dataset_id
            == "hmd_usa_mx_2015_via_darth")


def test_the_loader_and_the_registry_agree_about_the_same_file():
    """REGRESSION: the loader hardcoded PRODUCTION while the registry
    said VALIDATION_REFERENCE. Role now has one source of truth."""
    from econ.lifetime.mortality import dataset
    reg = DATASETS["ssa_period_life_table_2023_TR2026"]
    assert dataset().role.value == reg.role.value


def test_the_lifetime_table_meets_the_promotion_rule():
    d = DATASETS["ssa_period_life_table_2023_TR2026"]
    assert d.meets_promotion_rule
    assert d.unmet_promotion_conditions() == ()


def test_the_incumbent_is_blocked_on_something_a_vintage_cannot_fix():
    d = DATASETS["hmd_usa_mx_2015_via_darth"]
    assert d.unmet_promotion_conditions() == (
        "no external life-expectancy validation",)
    assert any("no life-expectancy column" in x for x in d.limitations)


def test_the_production_policy_does_not_admit_a_validation_reference():
    """Tested on the RULE rather than on whichever dataset happens to
    hold that role, so the guarantee survives a promotion. Both
    datasets are currently production for their own layer, so no
    dataset sits in this state -- which is exactly why the rule must be
    asserted directly instead of inferred from the registry's contents."""
    permitted = MortalityDataPolicy.PRODUCTION.permitted_roles
    assert DatasetRole.VALIDATION_REFERENCE not in permitted
    assert DatasetRole.LEGACY_REGRESSION not in permitted
    assert DatasetRole.SYNTHETIC not in permitted
    assert DatasetRole.PRODUCTION in permitted


def test_validation_policy_may_see_both():
    for did in DATASETS:
        assert get(did, MortalityDataPolicy.VALIDATION)


def test_no_policy_permits_a_fallback():
    for p in MortalityDataPolicy:
        assert not p.may_fall_back


def test_an_unknown_dataset_is_refused():
    with pytest.raises(KeyError):
        get("nope", MortalityDataPolicy.VALIDATION)


def test_populations_are_explicitly_distinguished():
    """The two tables describe different populations and must never be
    called interchangeable US mortality."""
    pops = {d.population for d in DATASETS.values()}
    assert pops == {"US_SSA_AREA_POPULATION_2023",
                    "US_RESIDENT_POPULATION_HMD_2015"}


def test_licence_uncertainty_is_not_overstated():
    ssa = DATASETS["ssa_period_life_table_2023_TR2026"]
    assert ssa.licence_status == (
        "US_GOVERNMENT_WORK_INFERRED_NOT_EXPLICITLY_VERIFIED")
    hmd = DATASETS["hmd_usa_mx_2015_via_darth"]
    assert "UNRESOLVED" in hmd.licence_status


def test_every_dataset_carries_a_checksum_and_limitations():
    for d in DATASETS.values():
        assert len(d.sha256) == 64, d.dataset_id
        assert d.limitations, d.dataset_id


def test_provenance_tiers_gate_production():
    assert ProvenanceTier.VERIFIED_PRIMARY_SOURCE.permits_production
    assert ProvenanceTier.VERIFIED_SECONDARY_SOURCE.permits_production
    assert not ProvenanceTier.UNKNOWN_ORIGIN.permits_production
    assert not ProvenanceTier.LIKELY_SOURCE_NOT_PROVEN.permits_production


def test_audit_names_one_authority_for_every_layer():
    a = audit()
    by_layer = a["production_authority_by_layer"]
    assert set(by_layer) == {l.value for l in EngineLayer}
    assert all(by_layer.values())
    # the incumbent still has an unclosable gap; the successor does not
    assert not a["meets_promotion_rule"]["hmd_usa_mx_2015_via_darth"]
    assert a["meets_promotion_rule"]["ssa_period_life_table_2023_TR2026"]
