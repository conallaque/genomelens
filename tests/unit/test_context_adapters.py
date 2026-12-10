# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Adapters translate. They do not infer, default, or reassure.

The defect this guards against: an adapter that maps an absent field to the
negative member. A medication list that omits a drug does not say the person
is not taking it; a problem list without diabetes does not rule diabetes out.
Most real exports cannot distinguish "asked and negative" from "never asked",
so UNKNOWN is the only honest default.
"""
from __future__ import annotations

import pytest

from core.clinical_state_context import (DiagnosisStatus,
                                         FamilyHistoryStrength,
                                         MedicationStatus,
                                         PartnerTestingStatus, Relation)
from core.context_adapters import (ADAPTER_CONTRACT, AdapterError,
                                   DictContextAdapter, ModalityAdapter)
from core.use_context import Tristate

A = DictContextAdapter("test-source")


def test_a_full_bundle_populates_every_modality() -> None:
    ctx = A.adapt({
        "sample_id": "SYN", "demographics": {"age_years": 48, "sex": "M"},
        "genomic_findings": ["HFE C282Y/C282Y"],
        "labs": [{"marker": "ferritin", "value": 920, "date": "2026-06-01"}],
        "medications": [{"ingredient": "clopidogrel", "status": "active"}],
        "diagnoses": [{"condition": "type 2 diabetes", "status": "active"}],
        "vitals": [{"kind": "systolic_bp", "value": 148}],
        "family_history": [{"condition": "colorectal cancer",
                            "relation": "father", "age_at_diagnosis": 44}],
        "reproductive": {"planning": "actively_planning"},
    })
    assert len(ctx.present_modalities) == 7


# ── absence never becomes a negative ─────────────────────────────────────

def test_an_omitted_medication_is_not_recorded_not_never_taken() -> None:
    ctx = A.adapt({"medications": [{"ingredient": "aspirin",
                                    "status": "active"}]})
    assert ctx.medication_status("clopidogrel") is \
        MedicationStatus.NOT_RECORDED
    assert ctx.medication_status("clopidogrel") is not \
        MedicationStatus.NEVER_TAKEN


def test_an_omitted_diagnosis_is_unknown_not_ruled_out() -> None:
    ctx = A.adapt({"diagnoses": [{"condition": "asthma",
                                  "status": "active"}]})
    assert ctx.diagnosis_status("diabetes") is DiagnosisStatus.UNKNOWN
    assert ctx.diagnosis_status("diabetes") is not DiagnosisStatus.RULED_OUT


def test_an_absent_status_field_is_not_recorded() -> None:
    ctx = A.adapt({"medications": [{"ingredient": "warfarin"}]})
    assert ctx.medication_status("warfarin") is MedicationStatus.NOT_RECORDED


def test_an_empty_family_history_without_a_flag_is_not_a_negative() -> None:
    """An empty list cannot say whether anyone asked."""
    ctx = A.adapt({"family_history": []})
    assert ctx.family_history.history_taken is Tristate.UNKNOWN
    assert ctx.family_history_strength("colorectal cancer") is \
        FamilyHistoryStrength.NOT_RECORDED


def test_an_empty_family_history_WITH_the_flag_is_a_negative() -> None:
    """Only an explicit 'a history was taken' supports reassurance."""
    ctx = A.adapt({"family_history": [], "family_history_taken": True})
    assert ctx.family_history.history_taken is Tristate.YES
    assert ctx.family_history_strength("colorectal cancer") is \
        FamilyHistoryStrength.CONFIRMED_ABSENT


def test_an_unmeasured_marker_is_absent_not_normal() -> None:
    ctx = A.adapt({"labs": [{"marker": "ferritin", "value": 120}]})
    assert ctx.labs.latest("transferrin_sat") is None
    assert ctx.labs.has("ferritin") and not ctx.labs.has("transferrin_sat")


# ── unmapped tokens refuse rather than default ───────────────────────────

def test_an_unmapped_medication_token_raises() -> None:
    with pytest.raises(AdapterError, match="unmapped medication status"):
        A.medications([{"ingredient": "x", "status": "maybe-ish"}])


def test_an_unmapped_diagnosis_token_raises() -> None:
    with pytest.raises(AdapterError, match="unmapped diagnosis status"):
        A.diagnoses([{"condition": "x", "status": "sort-of"}])


def test_the_refusal_explains_why_defaulting_is_wrong() -> None:
    with pytest.raises(AdapterError, match="not 'recorded as absent'"):
        A.medications([{"ingredient": "x", "status": "???"}])


def test_a_malformed_lab_row_raises_rather_than_being_skipped() -> None:
    with pytest.raises(AdapterError, match="not translatable"):
        A.labs([{"marker": "ferritin", "value": "high"}])


# ── translation is faithful ──────────────────────────────────────────────

def test_timestamps_are_preserved_verbatim() -> None:
    """An undated lab stays undated. It does not become today."""
    ctx = A.adapt({"labs": [{"marker": "ferritin", "value": 120}]})
    m = ctx.labs.latest("ferritin")
    assert m.timestamp is None and m.measured_on is None
    assert m.is_stale() is None, "undated is not fresh and not stale"


def test_source_provenance_survives_translation() -> None:
    ctx = A.adapt({"medications": [{"ingredient": "clopidogrel",
                                    "status": "active"}]})
    assert ctx.medications[0].source == "test-source"


def test_synonyms_map_onto_one_canonical_member() -> None:
    for token in ("active", "current", "on"):
        assert A.medications([{"ingredient": "d", "status": token}])[0].status \
            is MedicationStatus.ACTIVE
    for token in ("mum", "mom", "mother"):
        assert A.family_history([{"condition": "c", "relation": token}]
                                ).entries[0].relation is Relation.MOTHER


def test_a_partner_negative_maps_to_the_panel_qualified_member() -> None:
    """`NEGATIVE_ON_PANEL`, never a bare 'negative': a negative is only as
    good as its panel."""
    r = A.reproductive({"partner_testing": "negative"})
    assert r.partner_testing is PartnerTestingStatus.NEGATIVE_ON_PANEL


def test_historical_and_active_do_not_collapse() -> None:
    meds = A.medications([{"ingredient": "a", "status": "completed"},
                          {"ingredient": "b", "status": "active"}])
    assert meds[0].status is MedicationStatus.HISTORICAL
    assert not meds[0].status.in_play and meds[1].status.in_play


# ── the boundary holds ───────────────────────────────────────────────────

def test_the_adapter_satisfies_the_protocol() -> None:
    assert isinstance(A, ModalityAdapter)


def test_no_core_or_econ_module_imports_an_adapter() -> None:
    """One-way boundary: nothing downstream may learn a source format."""
    import pathlib
    root = pathlib.Path(__file__).resolve().parents[2]
    from tools.dev.econ_sources import econ_module_files
    offenders = [
        p.relative_to(root)
        for p in [*(root / "core").glob("*.py"), *econ_module_files()]
        if p.name != "context_adapters.py"
        and "context_adapters" in p.read_text()]
    assert offenders == [], f"adapters leaked into {offenders}"


def test_the_contract_is_stated_in_the_module() -> None:
    assert "Never to the\n     negative member" in ADAPTER_CONTRACT
    assert "one-way" in ADAPTER_CONTRACT.lower()
