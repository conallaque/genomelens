# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The survival evidence gate, and low-risk vs low-coverage.

Two defects this addresses:

* The registry holds 72 parameters and ZERO for baseline mortality, excess
  mortality, intervention-effect-on-mortality, competing risk or age/sex
  stratification. Any ΔLY built today rests on hardcoded defaults
  (`engine.py:767 excess_mortality_rr=1.5`, `markov.py:97
  excess_mortality_rate=0.035`), neither of which appears in `params.py`.
* Run 03's 0.0105-QALY headline reads as "low-risk genome" when it actually
  reflects 8 of 332 findings having any health-effect model at all.
"""
from __future__ import annotations

import pytest

from econ.model_coverage import (BROAD, LIMITED, MODELLED_LOW_VALUE,
                                 MODELLED_MATERIAL_VALUE, ModelCoverage,
                                 NO_ELEVATED_RISK, PATHWAY_UNRESOLVED,
                                 RISK_NOT_MODELLED, classify_finding,
                                 phrase_headline, run03_measured)
from econ.survival_evidence import (BASELINE_ALL_CAUSE, EVENT_INCIDENCE,
                                    INTERVENTION_MORTALITY_EFFECT,
                                    LIFE_TABLE, PARTIAL, PENETRANCE,
                                    POST_EVENT_MORTALITY, PROSPECTIVE_COHORT,
                                    READY, RANDOMIZED, REQUIRED_FOR_DLY,
                                    RETROSPECTIVE_COHORT,
                                    SurvivalEvidenceError, SurvivalParam,
                                    TIER_ASSUMPTION, TIER_PUBLISHED,
                                    UNSUPPORTED, evaluate_dly_readiness,
                                    register, require_ready)


def _p(pid, measure, **kw):
    base = dict(parameter_id=pid, pathway_id="test:path", measure_type=measure,
                estimate=0.05, unit="per year", source="Smith 2020",
                provenance_tier=TIER_PUBLISHED, study_design=PROSPECTIVE_COHORT,
                pmid="PMID:123", uncertainty=(0.03, 0.07))
    base.update(kw)
    return SurvivalParam(**base)


# ── the schema refuses unattributed evidence ─────────────────────────────

def test_a_published_claim_needs_a_citation() -> None:
    with pytest.raises(SurvivalEvidenceError, match="citation"):
        SurvivalParam(parameter_id="x", pathway_id="p",
                      measure_type=BASELINE_ALL_CAUSE, estimate=0.01,
                      unit="per year", source="", provenance_tier=TIER_PUBLISHED,
                      study_design=LIFE_TABLE)


def test_an_assumption_must_state_its_basis() -> None:
    with pytest.raises(SurvivalEvidenceError, match="basis"):
        SurvivalParam(parameter_id="y", pathway_id="p",
                      measure_type=BASELINE_ALL_CAUSE, estimate=0.01,
                      unit="per year", source="guess",
                      provenance_tier=TIER_ASSUMPTION,
                      study_design="expert_assumption")


def test_unknown_measure_types_are_refused() -> None:
    with pytest.raises(SurvivalEvidenceError, match="measure_type"):
        _p("z", "mortality_vibes")


def test_inverted_uncertainty_is_refused() -> None:
    with pytest.raises(SurvivalEvidenceError, match="inverted"):
        _p("w", BASELINE_ALL_CAUSE, uncertainty=(0.9, 0.1))


# ── tier and study design are ORTHOGONAL ─────────────────────────────────

def test_published_tier_does_not_imply_transportable() -> None:
    """The Niederau problem: a published, clinically-ascertained cohort
    applied to a presymptomatic genomic population."""
    p = _p("a", POST_EVENT_MORTALITY, provenance_tier=TIER_PUBLISHED,
           study_design=RETROSPECTIVE_COHORT)
    assert p.provenance_tier == TIER_PUBLISHED
    assert p.ascertainment_risk is True
    assert p.transportable_to_presymptomatic is False


def test_a_randomized_source_is_transportable_by_default() -> None:
    assert _p("b", INTERVENTION_MORTALITY_EFFECT,
              study_design=RANDOMIZED).transportable_to_presymptomatic is True


def test_declared_limitations_block_transportability() -> None:
    p = _p("c", PENETRANCE, study_design=RANDOMIZED,
           applicability_limitations="derived in an affected-family cohort")
    assert p.transportable_to_presymptomatic is False


# ── the gate ─────────────────────────────────────────────────────────────

def test_an_empty_pathway_is_unsupported() -> None:
    r = evaluate_dly_readiness("nothing:registered")
    assert r["status"] == UNSUPPORTED
    assert set(r["missing"]) == set(REQUIRED_FOR_DLY)
    assert r["may_compute_dly"] is False


def test_a_partially_evidenced_pathway_is_partial_not_ready() -> None:
    for i, m in enumerate((BASELINE_ALL_CAUSE, EVENT_INCIDENCE, PENETRANCE)):
        register(_p(f"partial_{i}", m, pathway_id="pw:partial"))
    r = evaluate_dly_readiness("pw:partial")
    assert r["status"] == PARTIAL
    assert INTERVENTION_MORTALITY_EFFECT in r["missing"]
    assert r["may_compute_dly"] is False


def test_a_complete_pathway_is_ready() -> None:
    for i, m in enumerate(REQUIRED_FOR_DLY):
        register(_p(f"full_{i}", m, pathway_id="pw:full"))
    r = evaluate_dly_readiness("pw:full")
    assert r["status"] == READY and r["may_compute_dly"] is True
    assert r["missing"] == []


def test_an_assumption_tier_input_blocks_computation() -> None:
    """Complete but not defensible: assumption-tier cannot drive a ΔLY."""
    for i, m in enumerate(REQUIRED_FOR_DLY):
        kw = dict(pathway_id="pw:assumed")
        if m == INTERVENTION_MORTALITY_EFFECT:
            kw.update(provenance_tier=TIER_ASSUMPTION,
                      study_design="expert_assumption",
                      transformation="placeholder")
        register(_p(f"assumed_{i}", m, **kw))
    r = evaluate_dly_readiness("pw:assumed")
    assert r["status"] == READY, "all concepts present"
    assert r["may_compute_dly"] is False, "but not defensible"
    assert any("assumption-tier" in c for c in r["concerns"])


def test_require_ready_raises_rather_than_falling_back() -> None:
    with pytest.raises(SurvivalEvidenceError):
        require_ready("nothing:registered")


# ── low value is not low risk ────────────────────────────────────────────

def test_the_four_states_are_distinct() -> None:
    assert classify_finding(risk_elevated=False, has_economic_model=False,
                            inputs_complete=False,
                            modelled_value=None) == NO_ELEVATED_RISK
    assert classify_finding(risk_elevated=True, has_economic_model=False,
                            inputs_complete=False,
                            modelled_value=None) == RISK_NOT_MODELLED
    assert classify_finding(risk_elevated=True, has_economic_model=True,
                            inputs_complete=False,
                            modelled_value=None) == PATHWAY_UNRESOLVED
    assert classify_finding(risk_elevated=True, has_economic_model=True,
                            inputs_complete=True,
                            modelled_value=10.0) == MODELLED_LOW_VALUE


def test_unassessed_risk_is_never_reported_as_no_risk() -> None:
    """`risk_elevated=None` means nobody looked. That is not reassurance."""
    s = classify_finding(risk_elevated=None, has_economic_model=False,
                         inputs_complete=False, modelled_value=None)
    assert s == PATHWAY_UNRESOLVED and s != NO_ELEVATED_RISK


def test_material_value_is_distinguished_from_low_value() -> None:
    assert classify_finding(risk_elevated=True, has_economic_model=True,
                            inputs_complete=True,
                            modelled_value=50_000.0) == MODELLED_MATERIAL_VALUE


# ── coverage bands and the headline sentence ─────────────────────────────

def test_run03_is_limited_coverage() -> None:
    c = run03_measured()
    assert c.status == LIMITED
    assert c.full_coverage == 0.0
    assert c.pathways_with_dly_support == 0


def test_the_headline_cannot_be_read_as_a_risk_statement() -> None:
    c = run03_measured()
    h = phrase_headline(0.0105, c)
    assert "currently model end to end" in h
    assert "MODEL COVERAGE IS LIMITED" in h
    assert "does not indicate a low-risk genome" in h
    assert "only adds" not in h, "the rejected phrasing must not reappear"


def test_no_modelled_gain_is_not_reported_as_zero_benefit() -> None:
    h = phrase_headline(None, run03_measured())
    assert "No modeled health gain is available" in h
    assert "no pathway reached a complete health-effect model" in h


def test_broad_coverage_requires_full_valuation_not_mere_contact() -> None:
    """8 of 332 findings touching economics must not read as broad."""
    touched = ModelCoverage(findings_interpreted=332,
                            pathways_with_qaly_support=300,
                            pathways_fully_valued=0)
    assert touched.status == LIMITED


def test_the_interpretation_rule_is_carried_in_the_payload() -> None:
    d = run03_measured().describe()
    assert "does not mean a low-risk genome" in d["interpretation_rule"]
    assert d["model_coverage_status"] == LIMITED
