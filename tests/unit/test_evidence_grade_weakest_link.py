# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Evidence grades: per parameter, by source genre, and the weakest link wins.

`econ/audit/evidence_grade.py` replaced a two-boolean grader that let one
guideline citation stand as evidence for six different parameters. The rules
it states and these tests hold: a model default and a missing source are
EXPLORATORY; a source outside the genre that can supply a parameter is no
evidence of it (EXPLORATORY, not LOW); an in-genre source is LOW, or MODERATE
with a reported interval; and a model's grade is its weakest dimension, never
an average. Synthetic grades, plus the live PGx exposure registry read through
`grade_pgx_pathway`.
"""
from __future__ import annotations

import pytest

from econ.audit.evidence_grade import (
    SOURCE_GENRES,
    Dimension,
    DimensionGrade,
    Grade,
    ModelGrade,
    grade_parameter,
    grade_pgx_pathway,
)
from econ.methods.exposure_semantics import PRX_SEMANTICS, Provenance

# The four parameters the curated PGx rows source from a dosing guideline,
# which can supply what to do given a genotype and none of these.
_GUIDELINE_CITED = (Dimension.COMPARATOR_EVIDENCE, Dimension.INTERVENTION_EFFECT,
                    Dimension.COST_EVIDENCE, Dimension.UTILITY_EVIDENCE)


# ── grading one parameter ─────────────────────────────────────────────────

def test_a_model_default_is_exploratory_however_well_sourced_it_looks() -> None:
    g = grade_parameter("fee_schedule", Dimension.COST_EVIDENCE,
                        is_model_default=True, has_uncertainty=True)
    assert g.grade is Grade.EXPLORATORY
    assert "model default" in g.rationale


def test_a_parameter_with_no_source_is_exploratory() -> None:
    g = grade_parameter(None, Dimension.UTILITY_EVIDENCE, has_uncertainty=True)
    assert g.grade is Grade.EXPLORATORY
    assert g.genre_matches is False


def test_a_source_outside_its_genre_is_no_evidence_rather_than_weak_evidence() -> None:
    """A dosing guideline cited for an adverse-event cost does not grade LOW:
    it is evidence for something else, so the cost is ungraded."""
    g = grade_parameter("clinical_guideline", Dimension.COST_EVIDENCE,
                        has_uncertainty=True)
    assert g.grade is Grade.EXPLORATORY
    assert g.genre_matches is False
    assert "evidence for something else" in g.rationale
    # the same guideline is in genre for the parameter it can supply
    assert grade_parameter("clinical_guideline",
                           Dimension.CLINICAL_ACTIONABILITY).grade is Grade.LOW


def test_an_in_genre_source_is_low_without_an_interval_and_moderate_with_one() -> None:
    bare = grade_parameter("fee_schedule", Dimension.COST_EVIDENCE)
    with_interval = grade_parameter("fee_schedule", Dimension.COST_EVIDENCE,
                                    has_uncertainty=True)
    assert bare.grade is Grade.LOW and bare.genre_matches
    assert with_interval.grade is Grade.MODERATE and with_interval.genre_matches


@pytest.mark.parametrize("dimension", list(Dimension))
def test_every_dimension_has_a_genre_that_can_earn_it_a_grade(dimension) -> None:
    """A grade that cannot be assigned is not a grade: each dimension names at
    least one source genre, and every named genre grades above EXPLORATORY."""
    genres = SOURCE_GENRES.get(dimension, ())
    assert genres, f"{dimension.value} names no source genre"
    for genre in genres:
        assert grade_parameter(genre, dimension).grade is not Grade.EXPLORATORY


# ── the weakest link ──────────────────────────────────────────────────────

def _all_dimensions(grade_for) -> ModelGrade:
    return ModelGrade(tuple(DimensionGrade(d, grade_for(d), "synthetic", "synthetic")
                            for d in Dimension))


def test_one_exploratory_dimension_holds_the_whole_model_down() -> None:
    """Seven well-sourced dimensions do not average away one invented input."""
    mg = _all_dimensions(lambda d: Grade.EXPLORATORY
                         if d is Dimension.EXPOSURE_EVIDENCE else Grade.MODERATE)
    assert mg.overall is Grade.EXPLORATORY
    assert mg.binding_constraint.dimension is Dimension.EXPOSURE_EVIDENCE
    d = mg.as_dict()
    assert d["overall"] == "EXPLORATORY"
    assert d["binding_constraint"]["dimension"] == "exposure_evidence"


def test_the_binding_constraint_always_carries_the_overall_grade() -> None:
    """With two dimensions tied at the bottom, either may be named; what is
    fixed is that the named one is as weak as the model."""
    weak = (Dimension.COST_EVIDENCE, Dimension.UTILITY_EVIDENCE)
    mg = _all_dimensions(lambda d: Grade.LOW if d in weak else Grade.HIGH)
    assert mg.overall is Grade.LOW
    assert mg.binding_constraint.dimension in weak
    assert mg.binding_constraint.grade is mg.overall


def test_the_weakest_grade_follows_the_evidence_order() -> None:
    assert Grade.weakest([Grade.HIGH, Grade.LOW, Grade.MODERATE]) is Grade.LOW
    assert Grade.weakest([Grade.HIGH]) is Grade.HIGH
    assert [g.rank for g in (Grade.EXPLORATORY, Grade.LOW, Grade.MODERATE,
                             Grade.HIGH)] == [0, 1, 2, 3]


def test_a_model_with_no_graded_dimension_is_exploratory() -> None:
    mg = ModelGrade(())
    assert mg.overall is Grade.EXPLORATORY
    assert mg.binding_constraint is None
    assert mg.as_dict()["binding_constraint"] is None


def test_a_missing_source_is_not_reported_as_a_genre_mismatch() -> None:
    """A mismatch is a cited source outside its genre; an absent source is a
    different gap, and listing it as a mismatch would misdirect the research."""
    mg = ModelGrade((
        grade_parameter("clinical_guideline", Dimension.COST_EVIDENCE),
        grade_parameter(None, Dimension.EXTERNAL_VALIDATION),
        grade_parameter("utility_study", Dimension.UTILITY_EVIDENCE),
    ))
    assert [d.dimension for d in mg.genre_mismatches] == [Dimension.COST_EVIDENCE]
    assert mg.as_dict()["genre_mismatches"] == ["cost_evidence"]


# ── live PGx pathways, graded from the registries ─────────────────────────

@pytest.mark.parametrize("pathway", sorted(PRX_SEMANTICS))
def test_a_live_pgx_pathway_grades_no_better_than_its_registered_inputs(pathway) -> None:
    mg = grade_pgx_pathway(pathway)
    assert {d.dimension for d in mg.dimensions} == set(Dimension), \
        "every dimension is graded, so none can be skipped to flatter the model"
    assert mg.overall is Grade.EXPLORATORY
    assert set(_GUIDELINE_CITED) <= {d.dimension for d in mg.genre_mismatches}
    exposure = next(d for d in mg.dimensions
                    if d.dimension is Dimension.EXPOSURE_EVIDENCE)
    assert exposure.grade is Grade.EXPLORATORY
    if PRX_SEMANTICS[pathway].provenance is Provenance.MODEL_DEFAULT:
        assert "model default" in exposure.rationale


def test_a_pathway_missing_from_the_exposure_registry_is_graded_as_a_default() -> None:
    mg = grade_pgx_pathway("synthetic_pathway_not_in_any_registry")
    exposure = next(d for d in mg.dimensions
                    if d.dimension is Dimension.EXPOSURE_EVIDENCE)
    assert exposure.grade is Grade.EXPLORATORY
    assert "model default" in exposure.rationale
    assert mg.overall is Grade.EXPLORATORY
