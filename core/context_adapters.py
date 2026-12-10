# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Translate the outside world into `ClinicalStateContext`, one direction only.

WHY THIS BOUNDARY EXISTS. The moment a domain rule learns that a medication
list arrives as FHIR `MedicationStatement.status == "active"`, that rule is
married to FHIR. The next source -- an Epic flat export, an Apple Health
dump, a lab PDF, a patient questionnaire -- either gets a parallel rule or
gets coerced into FHIR's vocabulary, and both are how a domain model rots.

This module is therefore ONE-WAY and THIN. Adapters translate an external
payload into the canonical typed objects and do nothing else: no clinical
inference, no defaulting, no normalization that could change meaning. Every
rule about what a state MEANS lives in `core/clinical_state_context.py` and
its consumers, which import no adapter and know no source format.

THE RULE ADAPTERS MUST NOT BREAK, and the one that is easy to break. An
absent field maps to the UNKNOWN/NOT_RECORDED member, never to the negative
one. A medication list that omits a drug does not say the person is not
taking it; a problem list without diabetes does not rule diabetes out; a lab
panel without ferritin is not a normal ferritin. Most real-world exports
cannot distinguish "asked and negative" from "never asked", so the honest
default is UNKNOWN and an adapter must only emit a negative when its source
genuinely encodes one.

WHAT IS IMPLEMENTED HERE. A protocol, and a reference adapter over plain
Python dicts -- enough to define the contract, exercise it in tests, and
build synthetic bundles. Real EHR/lab/wearable ingestion is deliberately NOT
implemented: writing a FHIR adapter against no FHIR sample would encode
guesses about a format this repo cannot currently test against.
"""
from __future__ import annotations

from typing import Any, Protocol, runtime_checkable

from core.clinical_measurement import (MeasurementSet,
                                       measurement_from_lab_value)
from core.clinical_state_context import (ClinicalStateContext, Diagnosis,
                                         DiagnosisStatus, FamilyHistory,
                                         FamilyHistoryEntry, Medication,
                                         MedicationStatus,
                                         PartnerTestingStatus, Relation,
                                         ReproductiveContext,
                                         ReproductivePlanning, TemporalContext,
                                         VitalSign, VitalsSet)
from core.use_context import Tristate


class AdapterError(Exception):
    """A source payload that cannot be translated without guessing."""


@runtime_checkable
class ModalityAdapter(Protocol):
    """One external format, one modality.

    Deliberately narrow. A single adapter per (source, modality) pair means a
    lab vendor changing its CSV header touches one class, and it means an
    adapter cannot quietly grow into a clinical rule engine.
    """

    modality: str
    source_name: str

    def adapt(self, payload: Any) -> Any:
        """Translate. Raise `AdapterError` rather than guessing."""
        ...


# ── mapping tables, kept as DATA so a new source adds rows not branches ──

#: Source token -> canonical status. Unmapped tokens raise; they do not fall
#: through to a default, because the plausible defaults are all negatives.
MEDICATION_STATUS_TOKENS = {
    "active": MedicationStatus.ACTIVE,
    "current": MedicationStatus.ACTIVE,
    "on": MedicationStatus.ACTIVE,
    "contemplated": MedicationStatus.CONTEMPLATED,
    "proposed": MedicationStatus.CONTEMPLATED,
    "planned": MedicationStatus.CONTEMPLATED,
    "intended": MedicationStatus.CONTEMPLATED,
    "historical": MedicationStatus.HISTORICAL,
    "completed": MedicationStatus.HISTORICAL,
    "past": MedicationStatus.HISTORICAL,
    "stopped": MedicationStatus.DISCONTINUED,
    "discontinued": MedicationStatus.DISCONTINUED,
    "never": MedicationStatus.NEVER_TAKEN,
    "never-taken": MedicationStatus.NEVER_TAKEN,
    "unknown": MedicationStatus.NOT_RECORDED,
    "": MedicationStatus.NOT_RECORDED,
}

DIAGNOSIS_STATUS_TOKENS = {
    "active": DiagnosisStatus.ACTIVE,
    "confirmed": DiagnosisStatus.ACTIVE,
    "history": DiagnosisStatus.HISTORY,
    "history-of": DiagnosisStatus.HISTORY,
    "inactive": DiagnosisStatus.HISTORY,
    "resolved": DiagnosisStatus.RESOLVED,
    "remission": DiagnosisStatus.RESOLVED,
    "suspected": DiagnosisStatus.SUSPECTED,
    "provisional": DiagnosisStatus.SUSPECTED,
    "differential": DiagnosisStatus.SUSPECTED,
    "refuted": DiagnosisStatus.RULED_OUT,
    "ruled-out": DiagnosisStatus.RULED_OUT,
    "entered-in-error": DiagnosisStatus.RULED_OUT,
    "unknown": DiagnosisStatus.UNKNOWN,
    "": DiagnosisStatus.UNKNOWN,
}

RELATION_TOKENS = {r.value: r for r in Relation} | {
    "mum": Relation.MOTHER, "mom": Relation.MOTHER,
    "dad": Relation.FATHER,
    "brother": Relation.SIBLING, "sister": Relation.SIBLING,
    "son": Relation.CHILD, "daughter": Relation.CHILD,
    "aunt": Relation.AUNT_UNCLE, "uncle": Relation.AUNT_UNCLE,
    "grandmother": Relation.GRANDPARENT,
    "grandfather": Relation.GRANDPARENT,
}

PLANNING_TOKENS = {p.value: p for p in ReproductivePlanning} | {
    "trying": ReproductivePlanning.ACTIVELY_PLANNING,
    "thinking-about-it": ReproductivePlanning.CONSIDERING,
    "done": ReproductivePlanning.COMPLETED,
}

PARTNER_TOKENS = {p.value: p for p in PartnerTestingStatus} | {
    "negative": PartnerTestingStatus.NEGATIVE_ON_PANEL,
    "untested": PartnerTestingStatus.NOT_TESTED,
    "refused": PartnerTestingStatus.DECLINED,
}


def _token(table: dict, raw: Any, *, field: str, source: str):
    """Map a source token, or refuse. Never default to a negative."""
    key = str(raw if raw is not None else "").strip().lower()
    if key in table:
        return table[key]
    raise AdapterError(
        f"{source}: unmapped {field} token {raw!r}. Add it to the mapping "
        f"table — an unmapped token must not fall through to a default, "
        f"because every plausible default here is a negative and 'not "
        f"recorded' is not 'recorded as absent'.")


# ── the reference adapter: plain dicts ───────────────────────────────────

class DictContextAdapter:
    """Build a `ClinicalStateContext` from plain nested dicts.

    The reference implementation and the one synthetic bundles use. It
    demonstrates the contract every future adapter must meet; it is not a
    claim that any real source emits this shape.
    """

    modality = "all"

    def __init__(self, source_name: str = "dict") -> None:
        self.source_name = source_name

    # each modality is separable, so a partial payload is legitimate
    def labs(self, rows: list[dict] | None, *, sex: str | None = None
             ) -> MeasurementSet:
        if not rows:
            return MeasurementSet(sex=sex)
        out = []
        for r in rows:
            try:
                out.append(measurement_from_lab_value(
                    r["marker"], float(r["value"]),
                    unit=r.get("unit", ""), timestamp=r.get("date"),
                    source=r.get("source", self.source_name)))
            except (KeyError, TypeError, ValueError) as exc:
                raise AdapterError(
                    f"{self.source_name}: lab row {r!r} is not "
                    f"translatable ({exc})") from exc
        return MeasurementSet(tuple(out), sex=sex, source=self.source_name)

    def medications(self, rows: list[dict] | None
                    ) -> tuple[Medication, ...]:
        return tuple(Medication(
            ingredient=r["ingredient"],
            status=_token(MEDICATION_STATUS_TOKENS, r.get("status"),
                          field="medication status", source=self.source_name),
            dose=r.get("dose", ""), route=r.get("route", ""),
            start_date=r.get("start_date"), end_date=r.get("end_date"),
            indication=r.get("indication", ""),
            source=r.get("source", self.source_name)) for r in (rows or []))

    def diagnoses(self, rows: list[dict] | None) -> tuple[Diagnosis, ...]:
        return tuple(Diagnosis(
            condition=r["condition"],
            status=_token(DIAGNOSIS_STATUS_TOKENS, r.get("status"),
                          field="diagnosis status", source=self.source_name),
            onset_date=r.get("onset_date"),
            resolved_date=r.get("resolved_date"),
            code=r.get("code", ""), code_system=r.get("code_system", ""),
            source=r.get("source", self.source_name)) for r in (rows or []))

    def vitals(self, rows: list[dict] | None) -> VitalsSet:
        return VitalsSet(tuple(VitalSign(
            kind=r["kind"], value=float(r["value"]), unit=r.get("unit", ""),
            timestamp=r.get("date"),
            source=r.get("source", self.source_name))
            for r in (rows or [])), source=self.source_name)

    def family_history(self, rows: list[dict] | None, *,
                       history_taken: bool | None = None) -> FamilyHistory:
        # `history_taken=None` means the SOURCE did not say whether anyone
        # asked -- which is exactly the case an empty list cannot express on
        # its own, and the difference between "no family history" and "no
        # family history taken".
        return FamilyHistory(
            entries=tuple(FamilyHistoryEntry(
                condition=r["condition"],
                relation=_token(RELATION_TOKENS, r.get("relation", "unknown"),
                                field="relation", source=self.source_name),
                age_at_diagnosis=(None if r.get("age_at_diagnosis") is None
                                  else float(r["age_at_diagnosis"])),
                source=r.get("source", self.source_name))
                for r in (rows or [])),
            history_taken=(Tristate.UNKNOWN if history_taken is None else
                           Tristate.YES if history_taken else Tristate.NO),
            source=self.source_name)

    def reproductive(self, payload: dict | None) -> ReproductiveContext:
        p = payload or {}
        return ReproductiveContext(
            planning=_token(PLANNING_TOKENS, p.get("planning", "not_recorded"),
                            field="planning", source=self.source_name),
            partner_testing=_token(
                PARTNER_TOKENS, p.get("partner_testing", "not_recorded"),
                field="partner testing", source=self.source_name),
            partner_panel=p.get("partner_panel", ""),
            gestational_weeks=p.get("gestational_weeks"),
            source=self.source_name)

    def adapt(self, payload: dict) -> ClinicalStateContext:
        d = payload.get("demographics", {})
        sex = d.get("sex", "unknown")
        return ClinicalStateContext(
            sample_id=payload.get("sample_id", ""),
            age_years=d.get("age_years"), sex=sex,
            birth_year=d.get("birth_year"), ancestry=d.get("ancestry", ""),
            genomic_findings=tuple(payload.get("genomic_findings", ())),
            genome_assay=payload.get("genome_assay", ""),
            labs=self.labs(payload.get("labs"),
                           sex=sex[:1].upper() if sex else None),
            medications=self.medications(payload.get("medications")),
            diagnoses=self.diagnoses(payload.get("diagnoses")),
            vitals=self.vitals(payload.get("vitals")),
            family_history=self.family_history(
                payload.get("family_history"),
                history_taken=payload.get("family_history_taken")),
            reproductive=self.reproductive(payload.get("reproductive")),
            temporal=TemporalContext(
                analysis_date=payload.get("analysis_date"),
                context_asserted_at=payload.get("context_asserted_at"),
                genome_reported_at=payload.get("genome_reported_at")),
            is_scenario=bool(payload.get("is_scenario", False)),
            context_source=payload.get("context_source", self.source_name),
            notes=payload.get("notes", ""))


# ── what future adapters must satisfy, stated once ──────────────────────

ADAPTER_CONTRACT = """
Every adapter, whatever the source:

  1. Translates only. No clinical inference, no risk scoring, no imputation.
  2. Maps an absent field to the UNKNOWN / NOT_RECORDED member. Never to the
     negative member. Emit a negative only when the source genuinely encodes
     "asked and absent".
  3. Refuses unmapped tokens with AdapterError rather than defaulting.
  4. Preserves timestamps verbatim. A lab with no date stays undated; it does
     not become today.
  5. Preserves the source string, so provenance survives translation.
  6. Is one-way. Nothing downstream imports an adapter, and no adapter
     imports a pathway, an economic model or a resolver.

Planned, not implemented: FHIR R4 (Observation / MedicationStatement /
Condition / FamilyMemberHistory), HL7v2 ORU lab feeds, CSV lab exports,
Apple HealthKit and wearable vitals, and structured patient questionnaires
for family and reproductive history. Each becomes a class here; none of them
changes anything in core/ or econ/.
"""
