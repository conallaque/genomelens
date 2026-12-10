# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Chronological age is a required PhenoAge input and must be checked.

A SURVIVING MUTANT FOUND THIS. Disabling the age-missing gate --
`if age is None: missing.append("chronological_age")` replaced with `pass`
-- left all 101 phenoage and hormone-provenance tests passing. Every one of
the eight call sites passes a literal age of 40; not one passes None. The
branch worked and nothing asserted it.

Levine PhenoAge takes nine biomarkers AND chronological age. Without the
age there is no equation to evaluate, so an absent age is an absent
required input exactly like an absent albumin.
"""
from __future__ import annotations

import pytest

from core.marker_provenance import MarkerValue, Provenance
from wellness.phenoage_provenance import (PHENOAGE_INPUTS, PHENOAGE_MEASURED,
                                          PHENOAGE_UNAVAILABLE,
                                          phenoage_with_provenance)


def _measured(cid: str, value: float) -> MarkerValue:
    return MarkerValue(canonical_id=cid, original_label=cid, value=value,
                       unit="", provenance=Provenance.MEASURED)


#: Physiologically ordinary values for all nine inputs, so the ONLY thing
#: under test is the age.
_PANEL = {
    "albumin": 4.4, "creatinine": 0.9, "fasting_glucose": 92.0,
    "crp": 1.0, "lymphocyte_pct": 30.0, "mcv": 90.0, "rdw": 13.0,
    "alp": 62.0, "wbc": 6.0,
}


@pytest.fixture()
def full_panel() -> dict:
    return {cid: _measured(cid, v) for cid, v in _PANEL.items()}


def test_the_panel_fixture_really_is_complete(full_panel) -> None:
    """Guards the tests below: if the fixture were short an input, they
    would pass for the wrong reason."""
    assert set(full_panel) == {cid for cid, _label in PHENOAGE_INPUTS}


def test_a_complete_panel_with_an_age_computes(full_panel) -> None:
    result = phenoage_with_provenance(full_panel, 40.0)
    assert result["status"] == PHENOAGE_MEASURED
    assert result["phenotypic_age"] is not None
    assert result["missing_inputs"] == []


def test_a_complete_panel_with_no_age_is_unavailable(full_panel) -> None:
    """THE MUTANT. Nine measured biomarkers and no age is not a PhenoAge."""
    result = phenoage_with_provenance(full_panel, None)
    assert result["status"] == PHENOAGE_UNAVAILABLE
    assert result["phenotypic_age"] is None
    assert "chronological_age" in result["missing_inputs"]


def test_the_missing_age_is_named_not_just_counted(full_panel) -> None:
    result = phenoage_with_provenance(full_panel, None)
    assert result["missing_inputs"] == ["chronological_age"], (
        "the age is the only thing absent, so it must be the only thing "
        f"listed: {result['missing_inputs']}")


def test_no_value_is_estimated_without_an_age(full_panel) -> None:
    result = phenoage_with_provenance(full_panel, None)
    assert result["phenotypic_age"] is None
    assert result["age_acceleration"] is None
    assert result["available"] is False


@pytest.mark.parametrize("age", [0, 0.0])
def test_age_zero_is_not_silently_treated_as_absent(full_panel, age) -> None:
    """`if age is None` and `if not age` are different tests, and zero is
    the input that separates them. A neonate is not an absent age."""
    result = phenoage_with_provenance(full_panel, age)
    assert "chronological_age" not in result["missing_inputs"], (
        "age 0 was treated as missing; the gate is testing falsiness "
        "rather than absence")


def test_an_age_with_an_incomplete_panel_still_reports_both(
        full_panel) -> None:
    """Both kinds of missing input are reported together, not one masking
    the other."""
    del full_panel["crp"]
    result = phenoage_with_provenance(full_panel, None)
    assert result["status"] == PHENOAGE_UNAVAILABLE
    assert set(result["missing_inputs"]) == {"crp", "chronological_age"}


def test_a_synthetic_input_does_not_rescue_a_missing_age(
        full_panel) -> None:
    """Test mode is about provenance, not about completeness."""
    full_panel["crp"] = MarkerValue(
        canonical_id="crp", original_label="crp", value=1.0, unit="",
        provenance=Provenance.SYNTHETIC_TEST_INPUT)
    result = phenoage_with_provenance(full_panel, None)
    assert result["status"] == PHENOAGE_UNAVAILABLE
    assert "chronological_age" in result["missing_inputs"]
