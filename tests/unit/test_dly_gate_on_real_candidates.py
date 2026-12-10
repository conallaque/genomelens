# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""No candidate pathway may produce a ΔLY today, and the gate must say why.

This is a lock, not a milestone. It records the measured state of the
evidence base so that a future change which appears to unlock ΔLY has to
confront these assertions deliberately rather than drift past them.

Mapped from existing econ/params.py entries only -- no citation invented.
"""
from __future__ import annotations

import pytest

from econ.survival_evidence import (BASELINE_ALL_CAUSE,
                                    INTERVENTION_MORTALITY_EFFECT, LIFE_TABLE,
                                    PARTIAL, POST_EVENT_MORTALITY,
                                    RETROSPECTIVE_COHORT, SurvivalParam,
                                    TIER_DERIVED, TIER_PUBLISHED, UNSUPPORTED,
                                    evaluate_dly_readiness, register)

PATHWAYS = ("lynch:crc_surveillance", "hfe:iron_overload",
            "fh:ldlr_statin", "brca:rrso")


@pytest.fixture(scope="module", autouse=True)
def _seed():
    """Baseline mortality is real and shared; HFE's survival source is the
    only one in the registry."""
    for pw in PATHWAYS:
        register(SurvivalParam(
            parameter_id=f"gatetest|{pw}|baseline", pathway_id=pw,
            measure_type=BASELINE_ALL_CAUSE, estimate=0.00175,
            unit="annual hazard", source="data/LifeTable_USA_Mx_2015.csv",
            provenance_tier=TIER_PUBLISHED, study_design=LIFE_TABLE,
            age_range=(0, 110), uncertainty=(0.0015, 0.0020)))
    register(SurvivalParam(
        parameter_id="gatetest|hfe|interv_mort",
        pathway_id="hfe:iron_overload",
        measure_type=INTERVENTION_MORTALITY_EFFECT, estimate=0.70,
        unit="relative risk reduction",
        source="Niederau 1996 Gastroenterology", pmid="PMID:8613000",
        provenance_tier=TIER_DERIVED, study_design=RETROSPECTIVE_COHORT,
        applicability_limitations=(
            "survival normalization in a clinically ascertained cohort, not "
            "a randomized mortality reduction"),
        uncertainty=(0.50, 0.85)))


@pytest.mark.parametrize("pathway", PATHWAYS)
def test_no_candidate_may_compute_a_defensible_dly(pathway) -> None:
    assert evaluate_dly_readiness(pathway)["may_compute_dly"] is False


@pytest.mark.parametrize("pathway", PATHWAYS)
def test_post_event_mortality_is_the_universal_blocker(pathway) -> None:
    """Missing for every candidate. It is one of only two channels through
    which earlier treatment can extend life."""
    assert POST_EVENT_MORTALITY in evaluate_dly_readiness(pathway)["missing"]


def test_lynch_has_the_best_evidence_and_the_least_registered() -> None:
    r = evaluate_dly_readiness("lynch:crc_surveillance")
    assert r["status"] == UNSUPPORTED
    assert INTERVENTION_MORTALITY_EFFECT in r["missing"]


def test_hfe_is_closest_but_still_blocked() -> None:
    r = evaluate_dly_readiness("hfe:iron_overload")
    assert r["status"] == PARTIAL
    assert r["may_compute_dly"] is False
    assert any("ascertainment" in c for c in r["concerns"]), (
        "the one survival source is clinic-ascertained and must be flagged")


def test_the_gate_names_what_is_missing_machine_readably() -> None:
    r = evaluate_dly_readiness("lynch:crc_surveillance")
    assert isinstance(r["missing"], list) and r["missing"]
    assert r["reason"].startswith("missing required survival evidence")


def test_a_real_life_table_backs_baseline_mortality() -> None:
    """Not a Gompertz approximation: the vendored CDC table."""
    from econ.engine import life_table
    t = life_table("Male")
    assert len(t) > 100 and t[40] > 0 and t[80] > t[40], (
        "mortality must rise with age")
