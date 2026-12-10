# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The scorecard must select on architecture value, not on value."""
from __future__ import annotations

import pytest

from econ.lifetime.archetype_scorecard import (CANDIDATES,
                                               IMPLEMENTATION_ORDER,
                                               MortalityEvidenceClass, SELECTED,
                                               Score, audit, candidate,
                                               selected)


def test_one_archetype_per_class():
    assert {c.klass for c in selected()} == {"PGx", "Cancer",
                                             "Cardiovascular"}
    assert len(SELECTED) == 3


def test_the_three_exercise_distinct_model_structures():
    """The selection criterion. Three models of the same shape would
    exercise one code path three times."""
    assert len(audit()["distinct_model_types"]) == 3


def test_every_candidate_states_what_would_force_refusal():
    for c in CANDIDATES:
        assert c.forces_refusal_if.strip(), c.candidate_id
        assert c.what_it_tests.strip(), c.candidate_id
        assert c.recommendation.strip(), c.candidate_id


def test_every_candidate_lists_missing_evidence():
    """A candidate with no recorded gaps has not been scored honestly."""
    for c in CANDIDATES:
        assert c.missing_evidence, c.candidate_id


def test_no_selected_archetype_presumes_a_positive_result():
    """B22. Every selected pathway must have a refusal path stated."""
    for c in selected():
        assert c.forces_refusal_if
        assert any("refus" in o.lower() or "composed" in o.lower()
                   or "conditional" in o.lower() or "scenario" in o.lower()
                   for o in c.expected_outputs), c.candidate_id


def test_the_selected_pgx_pathway_is_composed_not_direct():
    assert (candidate("dpyd_fluoropyrimidine").mortality_class
            is MortalityEvidenceClass.COMPOSED_MORTALITY_EVIDENCE)


def test_the_selected_cancer_pathway_has_direct_mortality_evidence():
    assert (candidate("brca1").mortality_class
            is MortalityEvidenceClass.DIRECT_MORTALITY_EVIDENCE)


def test_brca2_was_not_rejected_merely_for_a_weaker_estimate():
    """B9. The stated reason must be evidence structure, not direction."""
    r = candidate("brca2").recommendation
    assert "not because its estimate is less favorable" in r


def test_abacavir_was_not_rejected_for_producing_no_life_years():
    """B4. A zero or unavailable life-year result is a legitimate
    architecture outcome, so it cannot be the grounds for rejection."""
    c = candidate("abacavir_hla_b5701")
    assert c.intervention_effect is Score.STRONG
    assert "HOLD" in c.recommendation
    assert "invent" in c.recommendation


def test_the_deferred_pgx_candidate_does_not_assume_an_unfound_source():
    """A referenced evaluation we did not retrieve is NOT_RETRIEVED, not
    assumed to exist."""
    c = candidate("tca_cyp2d6_cyp2c19")
    assert any("NOT_RETRIEVED" in m for m in c.missing_evidence)
    assert c.external_validation is Score.ABSENT


def test_implementation_order_covers_the_selection_and_is_not_pgx_first():
    ids = [cid for cid, _ in IMPLEMENTATION_ORDER]
    assert set(ids) == set(SELECTED)
    assert ids[0] == "brca1"
    for _, why in IMPLEMENTATION_ORDER:
        assert len(why) > 80, "each rank needs a stated rationale"


def test_absent_is_used_where_retrieval_returned_nothing():
    """ABSENT and WEAK are different claims and must not be blurred."""
    assert candidate("abacavir_hla_b5701").utility_evidence is Score.ABSENT
    assert candidate("palb2").mortality_evidence is Score.ABSENT
    assert candidate("brca1").mortality_evidence is Score.MODERATE
