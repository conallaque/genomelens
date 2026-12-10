# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Context changes recompute state without reinterpreting the genome.

THE PRODUCT CLAIM UNDER TEST. Genomic value is dynamic even though the genome
is not. Proving that requires showing value moves when ONLY a mutable modality
moves -- which is impossible to demonstrate if the pipeline reinterprets the
genome at the same moment, because then nobody can say which input did it.
"""
from __future__ import annotations

import pytest

from core.clinical_measurement import (MeasurementSet,
                                       measurement_from_lab_value)
from core.clinical_state_context import (ClinicalStateContext, Diagnosis,
                                         DiagnosisStatus, Medication,
                                         MedicationStatus, TemporalContext)
from core.contextual_recompute import (ContextualPathway, RecomputeError,
                                       assert_genome_untouched,
                                       recompute_contextual_state)
from econ.expression_state import HFE_SPEC, resolve_expression

_HFE = ContextualPathway(
    "pathway:hfe", frozenset({"genome", "labs", "diagnoses"}),
    lambda c: resolve_expression(HFE_SPEC, c).state.value,
    benefit_id="benefit:hfe_hh1_management")
_PGX = ContextualPathway(
    "pathway:pgx", frozenset({"genome", "medications"}),
    lambda c: c.medication_status("clopidogrel").value)
_REPRO = ContextualPathway(
    "pathway:repro", frozenset({"genome", "reproductive"}),
    lambda c: c.reproductive.planning.value)

_ALL = [_HFE, _PGX, _REPRO]


def _base() -> ClinicalStateContext:
    return ClinicalStateContext(
        sample_id="SYN-1", sex="M", age_years=48.0,
        genomic_findings=("HFE C282Y/C282Y",),
        temporal=TemporalContext(analysis_date="2026-09-11"))


def _iron(**kv) -> MeasurementSet:
    return MeasurementSet(
        tuple(measurement_from_lab_value(k, v, timestamp="2026-06-01")
              for k, v in kv.items()), sex="M")


# ── selective recomputation ──────────────────────────────────────────────

def test_only_pathways_depending_on_the_changed_modality_recompute() -> None:
    old = _base()
    new = old.with_modality(labs=_iron(ferritin=920.0, transferrin_sat=71.0))
    r = recompute_contextual_state(old, new, _ALL)
    assert r.changed_modalities == ("labs",)
    assert r.recomputed_ids == ("pathway:hfe",)
    assert set(r.reused_ids) == {"pathway:pgx", "pathway:repro"}


def test_value_changes_without_reinterpreting_the_genome() -> None:
    """THE HEADLINE CLAIM."""
    old = _base()
    new = old.with_modality(labs=_iron(ferritin=920.0, transferrin_sat=71.0))
    r = recompute_contextual_state(old, new, _ALL)
    assert r.genome_reinterpreted is False
    assert old.genomic_findings == new.genomic_findings
    hfe = next(p for p in r.pathways if p.pathway_id == "pathway:hfe")
    assert hfe.state_before == "expression_unresolved"
    assert hfe.state_after == "biochemical_expression"
    assert hfe.state_changed is True


def test_an_unchanged_context_recomputes_nothing() -> None:
    ctx = _base()
    r = recompute_contextual_state(ctx, ctx, _ALL)
    assert r.is_noop and r.recomputed_ids == ()


def test_recomputed_is_not_the_same_as_changed() -> None:
    """A ferritin that confirms what was believed triggers a recomputation
    and moves nothing. Reporting that as a change manufactures churn."""
    old = _base().with_modality(labs=_iron(ferritin=900.0))
    new = old.with_modality(labs=_iron(ferritin=950.0))
    r = recompute_contextual_state(old, new, _ALL)
    hfe = next(p for p in r.pathways if p.pathway_id == "pathway:hfe")
    assert hfe.recomputed is True and hfe.state_changed is False


def test_two_modalities_moving_recompute_both_dependents() -> None:
    old = _base()
    new = old.with_modality(
        labs=_iron(ferritin=920.0),
        medications=(Medication("clopidogrel", MedicationStatus.ACTIVE),))
    r = recompute_contextual_state(old, new, _ALL)
    assert set(r.changed_modalities) == {"labs", "medications"}
    assert set(r.recomputed_ids) == {"pathway:hfe", "pathway:pgx"}


def test_a_diagnosis_change_recomputes_the_lab_pathway_too() -> None:
    """HFE declares a dependency on diagnoses because organ involvement
    outranks biochemistry. A dependency tracker that watched only labs would
    have missed it."""
    old = _base().with_modality(labs=_iron(ferritin=120.0))
    new = old.with_modality(diagnoses=(
        Diagnosis("hepatic cirrhosis", DiagnosisStatus.ACTIVE),))
    r = recompute_contextual_state(old, new, _ALL)
    hfe = next(p for p in r.pathways if p.pathway_id == "pathway:hfe")
    assert hfe.state_after == "organ_involvement"
    assert hfe.triggering_modalities == ("diagnoses",)


def test_force_recomputes_everything() -> None:
    ctx = _base()
    r = recompute_contextual_state(ctx, ctx, _ALL, force=True)
    assert len(r.recomputed_ids) == 3


# ── the guards ───────────────────────────────────────────────────────────

def test_a_genome_change_is_a_reanalysis_and_is_refused() -> None:
    old = _base()
    with pytest.raises(RecomputeError, match="reanalysis"):
        assert_genome_untouched(
            old, old.with_modality(genomic_findings=("something else",)))


def test_two_different_people_cannot_be_diffed() -> None:
    a, b = _base(), _base().with_modality(sample_id="SYN-2")
    with pytest.raises(RecomputeError, match="different people"):
        recompute_contextual_state(a, b, _ALL)


def test_a_pathway_cannot_declare_an_unknown_modality() -> None:
    with pytest.raises(RecomputeError, match="unknown modality"):
        ContextualPathway("bad", frozenset({"horoscope"}), lambda c: None)


def test_a_pathway_must_declare_at_least_one_dependency() -> None:
    """Declaring none means nothing could ever invalidate it."""
    with pytest.raises(RecomputeError, match="no dependencies"):
        ContextualPathway("bad", frozenset(), lambda c: None)


def test_an_unknown_context_field_is_refused_not_ignored() -> None:
    with pytest.raises(ValueError, match="unknown context field"):
        _base().with_modality(bloodtype="O+")


# ── temporal ─────────────────────────────────────────────────────────────

def test_the_analysis_date_alone_can_change_staleness() -> None:
    """One blood draw must not be timeless. Same labs, later analysis."""
    labs = MeasurementSet(
        (measurement_from_lab_value("ferritin", 120.0,
                                    timestamp="2025-06-01"),
         measurement_from_lab_value("transferrin_sat", 28.0,
                                    timestamp="2025-06-01")), sex="M")
    early = _base().with_modality(
        labs=labs, temporal=TemporalContext(analysis_date="2025-08-01"))
    late = early.with_modality(
        temporal=TemporalContext(analysis_date="2027-08-01"))
    assert resolve_expression(HFE_SPEC, early).markers_stale == ()
    assert resolve_expression(HFE_SPEC, late).markers_stale != ()


def test_an_explicit_analysis_date_makes_the_result_reproducible() -> None:
    """Without one, staleness silently means 'as of whenever this ran'."""
    assert TemporalContext(analysis_date="2026-09-11").analysis_date_explicit
    assert not TemporalContext().analysis_date_explicit


# ── an absent diagnosis is a silence until someone looked ────────────────

def test_an_absent_diagnosis_is_not_a_verified_absence() -> None:
    """The exact analogue of `FamilyHistory.history_taken`, which diagnoses
    were missing: an empty tuple could not distinguish 'no problem list was
    available' from 'a list was reviewed and this is not on it'."""
    from core.use_context import Tristate
    ctx = _base()
    assert ctx.diagnosis_absence_is_verified("type 2 diabetes") is False
    reviewed = ctx.with_modality(problem_list_reviewed=Tristate.YES)
    assert reviewed.diagnosis_absence_is_verified("type 2 diabetes") is True


def test_a_recorded_diagnosis_is_verified_whatever_its_status() -> None:
    ctx = _base().with_modality(diagnoses=(
        Diagnosis("type 2 diabetes", DiagnosisStatus.RULED_OUT),))
    assert ctx.diagnosis_absence_is_verified("type 2 diabetes") is True
    assert ctx.establishes_disease("type 2 diabetes") is False


def test_an_unknown_status_diagnosis_does_not_verify_anything() -> None:
    """A bare string lifted from the old context carries status UNKNOWN,
    which is a record that someone wrote the word down — not a finding."""
    ctx = _base().with_modality(diagnoses=(
        Diagnosis("type 2 diabetes", DiagnosisStatus.UNKNOWN),))
    assert ctx.diagnosis_absence_is_verified("type 2 diabetes") is False
