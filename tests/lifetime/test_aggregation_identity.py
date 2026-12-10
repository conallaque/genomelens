# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""PART C. One health outcome is credited once, and a result that
cannot be deduplicated is refused rather than admitted."""
from __future__ import annotations

import pytest

from econ.lifetime.outputs import (DuplicateEconomicCredit,
                                   MissingEconomicIdentity, LifeYearsResult,
                                   Perspective, Provenance, ValidationStatus,
                                   aggregate)
from econ.mortality_semantics import MortalityEffectState


def _r(cid, intervention="", outcome=""):
    return LifeYearsResult(
        counterfactual_id=cid, perspective=Perspective.HEALTHCARE_PAYER,
        time_horizon="lifetime", discount_rate=0.03,
        validation_status=ValidationStatus.VALIDATED_NUMERIC,
        provenance=Provenance(mortality_dataset_id="d",
                              mortality_measure="QX_ANNUAL_PROBABILITY",
                              mortality_sha256="abc",
                              mortality_dataset_year="2023"),
        delta_undiscounted=0.5,
        mortality_effect_state=(
            MortalityEffectState.MORTALITY_EFFECT_ESTABLISHED),
        intervention_id=intervention, clinical_outcome_id=outcome)


def test_a_result_without_an_identity_cannot_be_aggregated():
    """A MISSING identity and a REPEATED identity are different defects
    with different fixes -- supply the pair, versus decide which record
    is PRIMARY. They therefore raise different exceptions; this
    assertion previously accepted the duplicate-credit exception for
    both, which made the two indistinguishable to a caller."""
    with pytest.raises(MissingEconomicIdentity, match="cannot be checked"):
        aggregate([_r("x")])


def test_missing_identity_is_not_reported_as_duplicate_credit():
    with pytest.raises(Exception) as exc:
        aggregate([_r("x")])
    assert not isinstance(exc.value, DuplicateEconomicCredit)


def test_two_genomic_routes_to_one_outcome_are_refused():
    """The concrete case: an MI averted by lipid-lowering must not be
    credited once for a monogenic finding and again for a polygenic
    one."""
    a = _r("fh_pathway", "lipid_lowering_therapy", "ascvd_event")
    b = _r("prs_pathway", "lipid_lowering_therapy", "ascvd_event")
    with pytest.raises(DuplicateEconomicCredit, match="credited once"):
        aggregate([a, b])


def test_distinct_outcomes_aggregate():
    a = _r("fh", "lipid_lowering_therapy", "ascvd_event")
    b = _r("brca", "enhanced_screening", "breast_cancer")
    assert len(aggregate([a, b])) == 2


def test_the_same_outcome_via_a_different_intervention_is_permitted():
    """Different interventions against one outcome are genuinely
    separable; it is the shared clinical decision that collides."""
    a = _r("x", "enhanced_screening", "breast_cancer")
    b = _r("y", "risk_reducing_surgery", "breast_cancer")
    assert len(aggregate([a, b])) == 2


def test_the_ledger_clusters_on_the_same_pair_this_result_now_carries():
    """Why the gate is placed here: the ledger already keyed on
    (intervention, outcome); results never supplied it."""
    from econ.double_counting import LEDGER, clusters
    e = LEDGER[0]
    assert hasattr(e, "intervention") and hasattr(e, "outcome")
    # The ledger's own cluster key is exactly this pair, as strings, so
    # an archetype can supply an id the ledger already recognizes
    # instead of inventing a parallel vocabulary.
    key = next(iter(clusters()))
    assert isinstance(key, tuple) and len(key) == 2
    assert _r("x", *key).aggregation_identity == key
