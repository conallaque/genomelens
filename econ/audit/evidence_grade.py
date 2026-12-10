# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Grade a model on its WEAKEST component, per parameter, not per citation.

WHAT WAS WRONG WITH THE OLD GRADER. It was two booleans:

    def _grade(has_source, exposure_sourced):
        if not has_source: return "EXPLORATORY"
        return "MODERATE" if exposure_sourced else "LOW"

Every row in `PGX_ECONOMICS` carries a non-empty `src`, so `has_source`
was always true and EXPLORATORY was unreachable -- a grade that cannot be
assigned is not a grade. Worse, `bool(src)` cannot see SOURCE-GENRE
MISMATCH: a CPIC guideline is the right source for what to do given a
genotype and cannot be the source of an adverse-event cost, a QALY
decrement, or a prescribing probability. One citation string was being
counted as evidence for six different parameters, only one of which it
actually supports.

The p_rx audit made this concrete: 8 of 8 exposure probabilities are
round order-of-magnitude defaults with no per-parameter citation, while
every one of those pathways was grading LOW or MODERATE on the strength
of a guideline citation that says nothing about exposure.

THE RULE HERE IS THE WEAKEST LINK, and it is deliberately unflattering.
A decision model is a product of its parameters; one invented input makes
the output invented regardless of how well sourced the rest is. Averaging
dimension grades would let five good citations hide one fabrication,
which is the specific failure this replaces.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.evidence_grade` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.evidence_grade"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "evidence_grade", _sys.modules[__name__])

from dataclasses import dataclass
from enum import Enum


class Grade(str, Enum):
    """Ordered worst to best so `min` is the weakest-link rule."""

    EXPLORATORY = "EXPLORATORY"
    LOW = "LOW"
    MODERATE = "MODERATE"
    HIGH = "HIGH"

    @property
    def rank(self) -> int:
        return {"EXPLORATORY": 0, "LOW": 1,
                "MODERATE": 2, "HIGH": 3}[self.value]

    @classmethod
    def weakest(cls, grades) -> "Grade":
        gs = list(grades)
        return min(gs, key=lambda g: g.rank) if gs else cls.EXPLORATORY


class Dimension(str, Enum):
    """The eight axes a model is graded on, each independently."""

    GENOMIC_CONFIDENCE = "genomic_confidence"
    CLINICAL_ACTIONABILITY = "clinical_actionability"
    COMPARATOR_EVIDENCE = "comparator_evidence"
    INTERVENTION_EFFECT = "intervention_effect_evidence"
    COST_EVIDENCE = "cost_evidence"
    UTILITY_EVIDENCE = "utility_evidence"
    EXPOSURE_EVIDENCE = "exposure_evidence"
    EXTERNAL_VALIDATION = "external_validation"


#: Which source GENRES can legitimately supply which parameter. A source
#: outside its genre is not weak evidence, it is evidence for something
#: else, and the distinction is the point.
SOURCE_GENRES: dict[Dimension, tuple[str, ...]] = {
    Dimension.CLINICAL_ACTIONABILITY: ("clinical_guideline", "drug_label"),
    Dimension.COMPARATOR_EVIDENCE: ("published_cea", "randomised_trial",
                                    "practice_survey"),
    Dimension.INTERVENTION_EFFECT: ("randomised_trial", "meta_analysis",
                                    "observational_study"),
    Dimension.COST_EVIDENCE: ("fee_schedule", "claims_analysis",
                              "cost_of_illness", "published_cea"),
    Dimension.UTILITY_EVIDENCE: ("utility_study", "hta", "published_cea"),
    Dimension.EXPOSURE_EVIDENCE: ("survey", "claims_analysis",
                                  "utilization_database"),
    Dimension.EXTERNAL_VALIDATION: ("published_cea", "randomised_trial"),
    Dimension.GENOMIC_CONFIDENCE: ("variant_database", "caller_validation"),
}


@dataclass(frozen=True)
class DimensionGrade:
    """One axis, its grade, and why."""

    dimension: Dimension
    grade: Grade
    source_genre: str | None
    rationale: str

    @property
    def genre_matches(self) -> bool:
        """False when a source is cited for a parameter it cannot supply."""
        if self.source_genre is None:
            return False
        return self.source_genre in SOURCE_GENRES.get(self.dimension, ())


def grade_parameter(source_genre: str | None, dimension: Dimension,
                    *, is_model_default: bool = False,
                    has_uncertainty: bool = False) -> DimensionGrade:
    """Grade one parameter from what actually backs it.

    A model default is EXPLORATORY however plausible it looks -- a round
    number is a decision, not a measurement. A genre mismatch is also
    EXPLORATORY rather than LOW, because citing a guideline for a cost is
    not weaker evidence of the cost, it is no evidence of it.
    """
    if is_model_default:
        return DimensionGrade(
            dimension, Grade.EXPLORATORY, source_genre,
            "registered as a model default with no per-parameter citation")
    if source_genre is None:
        return DimensionGrade(dimension, Grade.EXPLORATORY, None,
                              "no source recorded")
    provisional = DimensionGrade(dimension, Grade.HIGH, source_genre, "")
    if not provisional.genre_matches:
        return DimensionGrade(
            dimension, Grade.EXPLORATORY, source_genre,
            f"source genre '{source_genre}' cannot supply "
            f"{dimension.value}; it is evidence for something else")
    return DimensionGrade(
        dimension, Grade.MODERATE if has_uncertainty else Grade.LOW,
        source_genre,
        "sourced in genre, with a reported interval" if has_uncertainty
        else "sourced in genre, no reported uncertainty")


@dataclass(frozen=True)
class ModelGrade:
    """A model's eight dimension grades and the weakest-link overall."""

    dimensions: tuple[DimensionGrade, ...]

    @property
    def overall(self) -> Grade:
        return Grade.weakest(d.grade for d in self.dimensions)

    @property
    def binding_constraint(self) -> DimensionGrade | None:
        """WHICH dimension holds the model down. The actionable output:
        it names the one parameter worth researching next."""
        if not self.dimensions:
            return None
        return min(self.dimensions, key=lambda d: d.grade.rank)

    @property
    def genre_mismatches(self) -> tuple[DimensionGrade, ...]:
        return tuple(d for d in self.dimensions
                     if d.source_genre and not d.genre_matches)

    def as_dict(self) -> dict:
        b = self.binding_constraint
        return {
            "overall": self.overall.value,
            "binding_constraint": (None if b is None else
                                   {"dimension": b.dimension.value,
                                    "grade": b.grade.value,
                                    "rationale": b.rationale}),
            "genre_mismatches": [d.dimension.value
                                 for d in self.genre_mismatches],
            "dimensions": {d.dimension.value: d.grade.value
                           for d in self.dimensions},
        }


def grade_pgx_pathway(pathway: str) -> ModelGrade:
    """Grade a live PGx pathway from what the repository actually holds.

    Deliberately reads the registries rather than taking a caller's word,
    so a pathway cannot be graded better than its inputs.
    """
    from econ.methods.exposure_semantics import PRX_SEMANTICS, Provenance

    prx = PRX_SEMANTICS.get(pathway)
    exposure_is_default = (prx is None
                           or prx.provenance is Provenance.MODEL_DEFAULT)

    return ModelGrade((
        grade_parameter("variant_database", Dimension.GENOMIC_CONFIDENCE),
        grade_parameter("clinical_guideline",
                        Dimension.CLINICAL_ACTIONABILITY),
        # The curated rows cite a guideline for every field. For these
        # four that is a genre mismatch, which the old grader could not
        # express because it only asked whether a string was non-empty.
        grade_parameter("clinical_guideline", Dimension.COMPARATOR_EVIDENCE),
        grade_parameter("clinical_guideline", Dimension.INTERVENTION_EFFECT),
        grade_parameter("clinical_guideline", Dimension.COST_EVIDENCE),
        grade_parameter("clinical_guideline", Dimension.UTILITY_EVIDENCE),
        grade_parameter(None, Dimension.EXPOSURE_EVIDENCE,
                        is_model_default=exposure_is_default),
        grade_parameter(None, Dimension.EXTERNAL_VALIDATION),
    ))
