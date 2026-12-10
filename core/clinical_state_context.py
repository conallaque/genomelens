# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""One canonical multimodal context: everything true about a person, typed.

WHY THIS IS A SUPERSET AND NOT A REPLACEMENT. `core/use_context.py` already
carries demographics, medications, a `MeasurementSet` of labs and a handful of
Tristate circumstances, and `econ/gateway.py::resolve_economic_pathway` already
consumes it. Replacing it would mean rewriting the one place where context
actually changes an economic answer. So this module composes: it holds a
`ClinicalUseContext`-compatible core and adds the four modalities that were
missing entirely, then converts back with `to_use_context()` so every existing
caller keeps working unchanged.

WHAT WAS ACTUALLY MISSING, measured against `use_context.ClinicalUseContext`:

    diagnoses            tuple[str, ...] -- a bare string. No active/history/
                         resolved, no onset date. "diabetes" in that tuple
                         cannot distinguish a current diagnosis from one
                         resolved fifteen years ago, and those imply opposite
                         usual-care counterfactuals.
    vitals               absent entirely
    family history       absent entirely
    reproductive         family_planning and pregnant, but no partner testing
                         status -- so the single most valuable carrier
                         decision could not be represented
    temporal             measurements are dated; nothing records the date the
                         ANALYSIS was run, so staleness had no reference point
    medications          current/contemplated/past, but no dose, route or
                         start/end dates

THE INVARIANT EVERY FIELD OBEYS. Unknown is not negative. A missing ferritin
is not a normal ferritin; an unrecorded family history is not an absent family
history; a drug nobody wrote down is not a drug nobody takes. Each modality
below therefore distinguishes "not recorded" from "recorded as absent", and
only the second may support a negative conclusion.

TEMPORAL ASYMMETRY, which is the reason this object exists at all. The genome
is fixed; every other modality here changes. That makes GENOMIC VALUE DYNAMIC
even though the genome is not: the same C282Y homozygote is worth one thing
with no iron studies and another with a normal ferritin drawn last month, and
worth something different again when that ferritin is four years old. A
context object that could not express "when" would quietly treat one blood
draw as timeless.
"""
from __future__ import annotations

from dataclasses import dataclass, field, replace
from datetime import date
from enum import Enum

from core.clinical_measurement import EMPTY_MEASUREMENTS, MeasurementSet
from core.use_context import (ClinicalUseContext, MedicationExposure,
                              Tristate)

# ══════════════════════════════════════════════════════════════════════════
# Diagnoses
# ══════════════════════════════════════════════════════════════════════════


class DiagnosisStatus(Enum):
    """A diagnosis is not a label; it is a label with a tense.

    The distinction drives the usual-care counterfactual directly. Someone
    ALREADY DIAGNOSED with hemochromatosis is under surveillance, so a
    genomic finding tells the care system nothing it does not know -- high
    management need, near-zero incremental DISCOVERY value. Someone whose
    diagnosis RESOLVED is back in the undiagnosed population for discovery
    purposes. Collapsing these to a string made both look identical.
    """

    ACTIVE = "active"
    HISTORY = "history"
    RESOLVED = "resolved"
    SUSPECTED = "suspected"
    RULED_OUT = "ruled_out"
    UNKNOWN = "unknown"

    @property
    def is_current(self) -> bool:
        return self is DiagnosisStatus.ACTIVE

    @property
    def known_to_care_system(self) -> bool:
        """Whether clinicians have already encountered this condition.

        SUSPECTED counts: a workup is open, so usual care is already looking
        and the genomic discovery advantage is correspondingly smaller.
        """
        return self in (DiagnosisStatus.ACTIVE, DiagnosisStatus.HISTORY,
                        DiagnosisStatus.RESOLVED, DiagnosisStatus.SUSPECTED)

    @property
    def is_recorded(self) -> bool:
        """Whether anyone established this condition's status either way.

        FOUND BY THE STATE-COLLAPSE AUDIT. `UNKNOWN` and `RULED_OUT` were
        identical on every predicate — `known_to_care_system` False,
        `establishes_disease` False, `is_current` False — so "nobody asked"
        and "asked, and excluded" were indistinguishable to any consumer
        that did not read `status` directly. Only the second may support a
        negative conclusion.
        """
        return self is not DiagnosisStatus.UNKNOWN

    @property
    def establishes_disease(self) -> bool:
        """Whether the condition is ESTABLISHED, as opposed to merely on
        someone's radar.

        `known_to_care_system` was doing both jobs and they are not the same
        question. A SUSPECTED cirrhosis means a workup is open -- which does
        shrink the genomic discovery advantage -- but it is NOT established
        organ damage, and a ladder that treated it as such would move someone
        to the most severe state on the strength of a differential
        diagnosis. RULED_OUT is excluded for the obvious reason and
        RESOLVED is included: a resolved cirrhosis still happened.
        """
        return self in (DiagnosisStatus.ACTIVE, DiagnosisStatus.HISTORY,
                        DiagnosisStatus.RESOLVED)


@dataclass(frozen=True)
class Diagnosis:
    """One condition and the person's current relationship to it."""

    condition: str
    status: DiagnosisStatus = DiagnosisStatus.UNKNOWN
    onset_date: str | None = None
    resolved_date: str | None = None
    code: str = ""
    code_system: str = ""
    source: str = ""

    def age_at_onset(self, birth_year: int | None) -> float | None:
        if birth_year is None or not self.onset_date:
            return None
        try:
            return float(int(self.onset_date[:4]) - birth_year)
        except ValueError:
            return None

    def as_dict(self) -> dict:
        return {"condition": self.condition, "status": self.status.value,
                "onset_date": self.onset_date,
                "resolved_date": self.resolved_date,
                "code": self.code, "code_system": self.code_system,
                "known_to_care_system": self.status.known_to_care_system,
                "establishes_disease": self.status.establishes_disease,
                "source": self.source}


# ══════════════════════════════════════════════════════════════════════════
# Vitals
# ══════════════════════════════════════════════════════════════════════════

#: Vitals this object recognizes. Deliberately small and deliberately NOT
#: carrying risk coefficients: a BMI is a measurement, and turning it into an
#: absolute risk requires a validated equation this repo does not have.
VITAL_KINDS = ("systolic_bp", "diastolic_bp", "bmi", "weight_kg",
               "height_cm", "heart_rate", "waist_cm", "temperature_c")


@dataclass(frozen=True)
class VitalSign:
    """One dated physiological measurement.

    Structurally a sibling of `ClinicalMeasurement` rather than a subclass:
    vitals have no laboratory reference-range catalog behind them, and
    pretending they do would invent an interpretation.
    """

    kind: str
    value: float
    unit: str = ""
    timestamp: str | None = None
    source: str = ""

    @property
    def recognized(self) -> bool:
        return self.kind in VITAL_KINDS

    @property
    def measured_on(self) -> date | None:
        if not self.timestamp:
            return None
        try:
            return date.fromisoformat(self.timestamp[:10])
        except ValueError:
            return None

    def as_dict(self) -> dict:
        return {"kind": self.kind, "value": self.value, "unit": self.unit,
                "timestamp": self.timestamp, "recognized": self.recognized,
                "source": self.source}


@dataclass(frozen=True)
class VitalsSet:
    """Vitals for one person, repeated values kept.

    WHAT THIS DOES NOT DO. It does not convert a blood pressure into a
    cardiovascular risk. `genomic relative risk != absolute clinical risk`,
    and bridging that gap needs a validated absolute-risk equation
    (Framingham, ASCVD, QRISK) with its own coefficients, calibration
    population and citation. None is registered here, so this layer carries
    the measurement and declares the bridge UNAVAILABLE rather than
    manufacturing coefficients.
    """

    vitals: tuple[VitalSign, ...] = ()
    source: str = ""

    @property
    def is_empty(self) -> bool:
        return not self.vitals

    def all_of(self, kind: str) -> tuple[VitalSign, ...]:
        hits = [v for v in self.vitals if v.kind == kind]
        return tuple(sorted(hits, key=lambda v: (v.measured_on is None,
                                                 v.measured_on or date.min)))

    def latest(self, kind: str) -> VitalSign | None:
        """None means NOT MEASURED. Never a default value."""
        hits = self.all_of(kind)
        return hits[-1] if hits else None

    def has(self, kind: str) -> bool:
        return bool(self.all_of(kind))

    def as_dict(self) -> dict:
        return {"n": len(self.vitals),
                "kinds": sorted({v.kind for v in self.vitals}),
                "unrecognized": sorted({v.kind for v in self.vitals
                                        if not v.recognized})}


EMPTY_VITALS = VitalsSet()


# ══════════════════════════════════════════════════════════════════════════
# Family history
# ══════════════════════════════════════════════════════════════════════════


class Relation(Enum):
    """Degree matters more than the exact relationship, so it is derived."""

    MOTHER = "mother"
    FATHER = "father"
    SIBLING = "sibling"
    CHILD = "child"
    GRANDPARENT = "grandparent"
    AUNT_UNCLE = "aunt_uncle"
    NIECE_NEPHEW = "niece_nephew"
    HALF_SIBLING = "half_sibling"
    COUSIN = "cousin"
    OTHER = "other"
    UNKNOWN = "unknown"

    @property
    def degree(self) -> int | None:
        """1st / 2nd / 3rd degree. None when the relation is unrecorded."""
        return {
            Relation.MOTHER: 1, Relation.FATHER: 1, Relation.SIBLING: 1,
            Relation.CHILD: 1,
            Relation.GRANDPARENT: 2, Relation.AUNT_UNCLE: 2,
            Relation.NIECE_NEPHEW: 2, Relation.HALF_SIBLING: 2,
            Relation.COUSIN: 3,
        }.get(self)


@dataclass(frozen=True)
class FamilyHistoryEntry:
    """One affected relative."""

    condition: str
    relation: Relation = Relation.UNKNOWN
    age_at_diagnosis: float | None = None
    deceased_from_condition: Tristate = Tristate.UNKNOWN
    source: str = ""

    @property
    def early_onset(self) -> bool | None:
        """Under 50 at diagnosis. None when the age was not recorded.

        50 is the threshold the referral criteria this product's users will
        meet in clinic use (and the one most syndrome-specific criteria
        share). It is a REFERRAL threshold, not an effect size -- it changes
        who gets screened, which is exactly the counterfactual channel.
        """
        if self.age_at_diagnosis is None:
            return None
        return self.age_at_diagnosis < 50.0

    def as_dict(self) -> dict:
        return {"condition": self.condition, "relation": self.relation.value,
                "degree": self.relation.degree,
                "age_at_diagnosis": self.age_at_diagnosis,
                "early_onset": self.early_onset,
                "deceased_from_condition":
                    self.deceased_from_condition.value,
                "source": self.source}


class FamilyHistoryStrength(Enum):
    """QUALITATIVE, and deliberately so.

    Family history changes the usual-care counterfactual: a man whose father
    and brother both had colorectal cancer before 50 is already in a
    surveillance program, so a genomic finding tells his care system less
    than the same finding in someone with no family history. That direction
    is well established. The MAGNITUDE is not registered anywhere in this
    repo, and inventing "strong family history reduces genomic incremental
    value by 40%" would be exactly the kind of number this codebase exists to
    refuse. So the strength is a structural pedigree classification -- how
    many relatives, how close, how young -- and the quantitative effect stays
    unresolved until a sourced parameter exists.
    """

    NOT_RECORDED = "not_recorded"
    """Nobody asked. NOT the same as no family history."""

    CONFIRMED_ABSENT = "confirmed_absent"
    """Explicitly asked and explicitly negative. This one may support a
    negative conclusion; NOT_RECORDED may not."""

    WEAK = "weak"
    MODERATE = "moderate"
    STRONG = "strong"

    @property
    def is_known(self) -> bool:
        return self is not FamilyHistoryStrength.NOT_RECORDED

    @property
    def elevates_usual_care_suspicion(self) -> bool:
        return self in (FamilyHistoryStrength.MODERATE,
                        FamilyHistoryStrength.STRONG)


@dataclass(frozen=True)
class FamilyHistory:
    """A pedigree, and whether it was actually taken."""

    entries: tuple[FamilyHistoryEntry, ...] = ()
    history_taken: Tristate = Tristate.UNKNOWN
    """Whether anyone asked. An empty `entries` with UNKNOWN here means no
    history was taken; with NO it means a history was taken and was negative.
    Those are different facts and only the second is reassuring."""

    source: str = ""

    def entries_for(self, condition: str) -> tuple[FamilyHistoryEntry, ...]:
        """Matched on containment in either direction, as `medication()`
        does -- 'colorectal cancer' should find 'colorectal cancer, sigmoid'
        but must not fuzzy-match 'breast cancer'."""
        want = (condition or "").strip().lower()
        if not want:
            return ()
        return tuple(e for e in self.entries
                     if (h := e.condition.strip().lower())
                     and (h == want or want in h or h in want))

    def strength_for(self, condition: str) -> FamilyHistoryStrength:
        """Structural pedigree classification. No effect sizes involved.

        STRONG   two or more affected relatives, or one first-degree relative
                 diagnosed young -- the pattern that triggers a referral.
        MODERATE one first-degree relative at any age.
        WEAK     second- or third-degree relatives only.
        """
        hits = self.entries_for(condition)
        if not hits:
            return (FamilyHistoryStrength.CONFIRMED_ABSENT
                    if self.history_taken is Tristate.YES
                    else FamilyHistoryStrength.NOT_RECORDED)
        first = [e for e in hits if e.relation.degree == 1]
        if len(hits) >= 2 or any(e.early_onset for e in first):
            return FamilyHistoryStrength.STRONG
        if first:
            return FamilyHistoryStrength.MODERATE
        return FamilyHistoryStrength.WEAK

    @property
    def is_empty(self) -> bool:
        return not self.entries and not self.history_taken.is_known

    def as_dict(self) -> dict:
        return {"history_taken": self.history_taken.value,
                "n_entries": len(self.entries),
                "entries": [e.as_dict() for e in self.entries],
                "conditions": sorted({e.condition for e in self.entries})}


EMPTY_FAMILY_HISTORY = FamilyHistory()


# ══════════════════════════════════════════════════════════════════════════
# Reproductive context
# ══════════════════════════════════════════════════════════════════════════


class ReproductivePlanning(Enum):
    NOT_RECORDED = "not_recorded"
    NOT_PLANNING = "not_planning"
    CONSIDERING = "considering"
    ACTIVELY_PLANNING = "actively_planning"
    PREGNANT = "pregnant"
    COMPLETED = "completed"

    @property
    def is_recorded(self) -> bool:
        """FOUND BY THE STATE-COLLAPSE AUDIT. `NOT_RECORDED` and
        `NOT_PLANNING` were both simply `decision_is_live=False`, so an
        unasked question looked like a declined one — and a carrier finding
        would have been filed as permanently irrelevant to someone nobody
        had spoken to."""
        return self is not ReproductivePlanning.NOT_RECORDED

    @property
    def decision_is_live(self) -> bool:
        """Whether a reproductive decision is actually on the table.

        CONSIDERING counts and NOT_RECORDED does not: the whole point is that
        silence is not a decision.
        """
        return self in (ReproductivePlanning.CONSIDERING,
                        ReproductivePlanning.ACTIVELY_PLANNING,
                        ReproductivePlanning.PREGNANT)


class PartnerTestingStatus(Enum):
    """The field whose absence made carrier results uninterpretable.

    A carrier finding in one partner is a RISK only in combination with the
    other partner's status. Without this field the engine could represent
    "carrier" but not "carrier, partner negative" -- and those two states
    differ by roughly two orders of magnitude in residual risk.
    """

    NOT_RECORDED = "not_recorded"
    NOT_TESTED = "not_tested"
    DECLINED = "declined"
    PENDING = "pending"
    NEGATIVE_ON_PANEL = "negative_on_panel"
    """Tested and negative FOR THE VARIANTS ON THAT PANEL. Residual risk is
    reduced, never eliminated -- panel coverage is not complete coverage, and
    this enum name says so on purpose."""

    POSITIVE = "positive"

    @property
    def is_recorded(self) -> bool:
        """FOUND BY THE STATE-COLLAPSE AUDIT. `NOT_RECORDED` and
        `NOT_TESTED` agreed on `is_resolved` and
        `testing_decision_available`, so "we never asked about the partner"
        read the same as "the partner is confirmed untested". The second
        supports offering a test; the first supports asking a question."""
        return self is not PartnerTestingStatus.NOT_RECORDED

    @property
    def is_resolved(self) -> bool:
        return self in (PartnerTestingStatus.NEGATIVE_ON_PANEL,
                        PartnerTestingStatus.POSITIVE)

    @property
    def testing_decision_available(self) -> bool:
        """Whether partner testing is a decision someone could act on now."""
        return self in (PartnerTestingStatus.NOT_RECORDED,
                        PartnerTestingStatus.NOT_TESTED,
                        PartnerTestingStatus.PENDING)


@dataclass(frozen=True)
class ReproductiveContext:
    planning: ReproductivePlanning = ReproductivePlanning.NOT_RECORDED
    partner_testing: PartnerTestingStatus = PartnerTestingStatus.NOT_RECORDED
    partner_panel: str = ""
    """Which panel the partner was screened on. A negative is only as good as
    its panel, and an unnamed panel cannot support a residual-risk figure."""

    gestational_weeks: float | None = None
    prior_affected_child: Tristate = Tristate.UNKNOWN
    consanguinity: Tristate = Tristate.UNKNOWN
    source: str = ""

    @property
    def is_empty(self) -> bool:
        return (self.planning is ReproductivePlanning.NOT_RECORDED
                and self.partner_testing is PartnerTestingStatus.NOT_RECORDED)

    def as_dict(self) -> dict:
        return {"planning": self.planning.value,
                "decision_is_live": self.planning.decision_is_live,
                "partner_testing": self.partner_testing.value,
                "partner_panel": self.partner_panel,
                "partner_resolved": self.partner_testing.is_resolved,
                "gestational_weeks": self.gestational_weeks,
                "prior_affected_child": self.prior_affected_child.value,
                "consanguinity": self.consanguinity.value}


EMPTY_REPRODUCTIVE = ReproductiveContext()


# ══════════════════════════════════════════════════════════════════════════
# Medications — the existing exposure, plus the fields it lacked
# ══════════════════════════════════════════════════════════════════════════


class MedicationStatus(Enum):
    NOT_RECORDED = "not_recorded"
    ACTIVE = "active"
    CONTEMPLATED = "contemplated"
    HISTORICAL = "historical"
    DISCONTINUED = "discontinued"
    NEVER_TAKEN = "never_taken"

    @property
    def is_current(self) -> bool:
        return self is MedicationStatus.ACTIVE

    @property
    def in_play(self) -> bool:
        """A prescribing decision is live RIGHT NOW.

        HISTORICAL is deliberately excluded. A drug someone took in 2019 does
        not make a PGx result currently actionable; it makes it relevant
        CONTEXT, and possibly explains a past adverse event. Collapsing the
        two would let any historical exposure book present-tense value.
        """
        return self in (MedicationStatus.ACTIVE,
                        MedicationStatus.CONTEMPLATED)

    @property
    def ever_exposed(self) -> bool:
        return self in (MedicationStatus.ACTIVE, MedicationStatus.HISTORICAL,
                        MedicationStatus.DISCONTINUED)

    @property
    def is_recorded(self) -> bool:
        """Whether anybody actually established this drug's status.

        FOUND BY AUDIT, and it is the gap this whole module exists to
        prevent. `NOT_RECORDED` and `NEVER_TAKEN` differ as enum members,
        but every existing predicate put them in the same bucket:
        `in_play` False, `ever_exposed` False, `is_current` False. So the
        two states were distinguishable only by reading `status` directly —
        which the PGx layer does, but nothing forced it to, and a consumer
        asking the natural boolean questions would have treated "nobody
        asked" as "asked and negative".

        Only a recorded absence can support a negative conclusion.
        """
        return self is not MedicationStatus.NOT_RECORDED

    @property
    def absence_is_verified(self) -> bool:
        """Positively established as not being taken, now or ever."""
        return self in (MedicationStatus.NEVER_TAKEN,
                        MedicationStatus.HISTORICAL,
                        MedicationStatus.DISCONTINUED)


@dataclass(frozen=True)
class Medication:
    """One drug with the dose, route and dates `MedicationExposure` lacked."""

    ingredient: str
    status: MedicationStatus = MedicationStatus.NOT_RECORDED
    dose: str = ""
    route: str = ""
    start_date: str | None = None
    end_date: str | None = None
    indication: str = ""
    source: str = ""

    def to_exposure(self) -> MedicationExposure:
        """Lossless-enough conversion for the existing gateway.

        The gateway asks three questions -- current, contemplated, past -- and
        this maps onto them exactly. Dose and route are dropped because
        nothing downstream consumes them yet; they are retained on this object
        so that a dose-dependent pathway does not have to re-plumb the model.
        """
        s = self.status
        return MedicationExposure(
            drug=self.ingredient,
            current=(Tristate.YES if s.is_current else
                     Tristate.NO if s in (MedicationStatus.NEVER_TAKEN,
                                          MedicationStatus.HISTORICAL,
                                          MedicationStatus.DISCONTINUED)
                     else Tristate.UNKNOWN),
            contemplated=(Tristate.YES
                          if s is MedicationStatus.CONTEMPLATED else
                          Tristate.NO if s in (MedicationStatus.NEVER_TAKEN,
                                               MedicationStatus.HISTORICAL,
                                               MedicationStatus.DISCONTINUED)
                          else Tristate.UNKNOWN),
            past=(Tristate.YES if s.ever_exposed else
                  Tristate.NO if s is MedicationStatus.NEVER_TAKEN
                  else Tristate.UNKNOWN),
            indication=self.indication, source=self.source)

    def as_dict(self) -> dict:
        return {"ingredient": self.ingredient, "status": self.status.value,
                "dose": self.dose, "route": self.route,
                "start_date": self.start_date, "end_date": self.end_date,
                "in_play": self.status.in_play,
                "ever_exposed": self.status.ever_exposed,
                "indication": self.indication, "source": self.source}


# ══════════════════════════════════════════════════════════════════════════
# Temporal context
# ══════════════════════════════════════════════════════════════════════════


@dataclass(frozen=True)
class TemporalContext:
    """When the analysis is being run, and when the context was asserted.

    Without an explicit analysis date, staleness silently means "stale as of
    whenever this code happened to execute", which makes a stored result
    irreproducible: the same bundle re-run a year later reclassifies a fresh
    ferritin as stale and changes the answer with no input change.
    """

    analysis_date: str | None = None
    context_asserted_at: str | None = None
    genome_reported_at: str | None = None

    @property
    def as_of(self) -> date:
        """The reference date for every staleness question. Falls back to
        today, and `analysis_date_explicit` records that it did."""
        if self.analysis_date:
            try:
                return date.fromisoformat(self.analysis_date[:10])
            except ValueError:
                pass
        return date.today()

    @property
    def analysis_date_explicit(self) -> bool:
        return bool(self.analysis_date)

    def as_dict(self) -> dict:
        return {"analysis_date": self.analysis_date,
                "analysis_date_explicit": self.analysis_date_explicit,
                "as_of": self.as_of.isoformat(),
                "context_asserted_at": self.context_asserted_at,
                "genome_reported_at": self.genome_reported_at}


# ══════════════════════════════════════════════════════════════════════════
# The canonical object
# ══════════════════════════════════════════════════════════════════════════

#: Modality names, used by the coverage funnel and the recomputation
#: contract. Genome is listed first and separately because it is the only
#: one that does not change.
MODALITIES = ("genome", "labs", "medications", "diagnoses", "vitals",
              "family_history", "reproductive")

#: Modalities that can change between analyses. Everything except the genome.
MUTABLE_MODALITIES = tuple(m for m in MODALITIES if m != "genome")


@dataclass(frozen=True)
class ClinicalStateContext:
    """Everything known about one person, across every modality.

    Composed, not monolithic: labs remain a `MeasurementSet`, medications
    remain convertible to `MedicationExposure`, and `to_use_context()` hands
    the existing economic gateway exactly the object it already expects.
    """

    sample_id: str = ""

    # ── demographics ────────────────────────────────────────────────────
    age_years: float | None = None
    sex: str = "unknown"
    birth_year: int | None = None
    ancestry: str = ""

    # ── genome (fixed) ──────────────────────────────────────────────────
    genomic_findings: tuple = ()
    """Verified findings. Typed loosely on purpose: several finding classes
    exist (`core/genomic_finding.py`, `core/findings.py`) and this object
    must not force a migration to use the other six modalities."""

    genome_assay: str = ""

    # ── mutable modalities ──────────────────────────────────────────────
    labs: MeasurementSet = EMPTY_MEASUREMENTS
    medications: tuple[Medication, ...] = ()
    diagnoses: tuple[Diagnosis, ...] = ()
    problem_list_reviewed: Tristate = Tristate.UNKNOWN
    """Whether a problem list was actually consulted.

    The exact analogue of `FamilyHistory.history_taken`, and it was missing:
    an empty `diagnoses` tuple could not distinguish "no problem list was
    available" from "a problem list was reviewed and this condition is not on
    it". Only the second supports a negative, and without this flag every
    absent diagnosis was an ASSUMED absence wearing the same face as a
    verified one -- the precise failure this module's own unknown-is-not-
    negative invariant exists to prevent."""
    vitals: VitalsSet = EMPTY_VITALS
    family_history: FamilyHistory = EMPTY_FAMILY_HISTORY
    reproductive: ReproductiveContext = EMPTY_REPRODUCTIVE

    temporal: TemporalContext = field(default_factory=TemporalContext)

    # ── provenance ──────────────────────────────────────────────────────
    is_scenario: bool = False
    """Hypothetical. Carried through to `ClinicalUseContext.is_scenario`, so
    anything resolved against it is SCENARIO_ONLY and cannot be booked."""

    context_source: str = ""
    notes: str = ""

    # ── modality presence, which is NOT modality content ────────────────
    def has_modality(self, name: str) -> bool:
        """Whether this modality has any content at all.

        The question every coverage calculation needs and that a truthiness
        check gets wrong: an empty `MeasurementSet` is falsey but means
        "no labs drawn", which is a real, reportable state.
        """
        return {
            "genome": bool(self.genomic_findings),
            "labs": not self.labs.is_empty,
            "medications": bool(self.medications),
            "diagnoses": bool(self.diagnoses),
            "vitals": not self.vitals.is_empty,
            "family_history": not self.family_history.is_empty,
            "reproductive": not self.reproductive.is_empty,
        }.get(name, False)

    @property
    def present_modalities(self) -> tuple[str, ...]:
        return tuple(m for m in MODALITIES if self.has_modality(m))

    @property
    def missing_modalities(self) -> tuple[str, ...]:
        return tuple(m for m in MODALITIES if not self.has_modality(m))

    @property
    def is_genome_only(self) -> bool:
        """The consumer-genomics default: a genome and no clinical record."""
        return self.present_modalities in ((), ("genome",))

    # ── typed lookups ───────────────────────────────────────────────────
    def medication(self, ingredient: str) -> Medication | None:
        want = (ingredient or "").strip().lower()
        if not want:
            return None
        for m in self.medications:
            have = m.ingredient.strip().lower()
            if have == want or want in have or have in want:
                return m
        return None

    def medication_status(self, ingredient: str) -> MedicationStatus:
        m = self.medication(ingredient)
        return m.status if m else MedicationStatus.NOT_RECORDED

    def diagnosis(self, condition: str) -> Diagnosis | None:
        want = (condition or "").strip().lower()
        if not want:
            return None
        for d in self.diagnoses:
            have = d.condition.strip().lower()
            if have == want or want in have or have in want:
                return d
        return None

    def diagnosis_status(self, condition: str) -> DiagnosisStatus:
        d = self.diagnosis(condition)
        return d.status if d else DiagnosisStatus.UNKNOWN

    def diagnosis_absence_is_verified(self, condition: str) -> bool:
        """Whether 'no such diagnosis' is a FINDING or merely a silence."""
        d = self.diagnosis(condition)
        if d is not None:
            return d.status is not DiagnosisStatus.UNKNOWN
        return self.problem_list_reviewed.is_yes

    def establishes_disease(self, condition: str) -> bool:
        """Established disease, as distinct from a condition under workup."""
        d = self.diagnosis(condition)
        return bool(d and d.status.establishes_disease)

    def known_to_care_system(self, condition: str) -> bool:
        """Whether the care system has already encountered this condition.

        The single most important question for the discovery counterfactual:
        if the answer is yes, GenomeLens is not discovering anything.
        """
        d = self.diagnosis(condition)
        return bool(d and d.status.known_to_care_system)

    def family_history_strength(self, condition: str) -> FamilyHistoryStrength:
        return self.family_history.strength_for(condition)

    # ── the bridge to the existing gateway ──────────────────────────────
    def to_use_context(self) -> ClinicalUseContext:
        """Hand the existing economic gateway the object it already takes.

        Everything `ClinicalUseContext` can represent is carried across. The
        four new modalities have no slot there and are NOT flattened into
        one -- squeezing a pedigree into `diagnoses` would make a relative's
        cancer look like the person's own. Consumers that need them take the
        `ClinicalStateContext` directly.
        """
        rc = self.reproductive
        return ClinicalUseContext(
            sample_id=self.sample_id,
            age_years=self.age_years,
            sex=self.sex,
            medications=tuple(m.to_exposure() for m in self.medications),
            # Only conditions the person actually has: SUSPECTED and RULED_OUT
            # are not diagnoses for gating purposes.
            diagnoses=tuple(d.condition for d in self.diagnoses
                            if d.status in (DiagnosisStatus.ACTIVE,
                                            DiagnosisStatus.HISTORY,
                                            DiagnosisStatus.RESOLVED)),
            measurements=self.labs,
            family_planning=(Tristate.YES if rc.planning.decision_is_live else
                             Tristate.NO
                             if rc.planning is ReproductivePlanning.NOT_PLANNING
                             else Tristate.UNKNOWN),
            pregnant=(Tristate.YES
                      if rc.planning is ReproductivePlanning.PREGNANT else
                      Tristate.NO if rc.planning in (
                          ReproductivePlanning.NOT_PLANNING,
                          ReproductivePlanning.CONSIDERING)
                      else Tristate.UNKNOWN),
            is_scenario=self.is_scenario,
            context_source=self.context_source or "ClinicalStateContext",
            notes=self.notes)

    @classmethod
    def from_use_context(cls, ctx: ClinicalUseContext
                         ) -> "ClinicalStateContext":
        """Lift an existing context. Lossy only where the old object was:
        its bare diagnosis strings arrive with status UNKNOWN, because a
        string never carried one."""
        return cls(
            sample_id=ctx.sample_id, age_years=ctx.age_years, sex=ctx.sex,
            labs=ctx.measurements,
            medications=tuple(
                Medication(ingredient=m.drug,
                           status=(MedicationStatus.ACTIVE if m.current.is_yes
                                   else MedicationStatus.CONTEMPLATED
                                   if m.contemplated.is_yes
                                   else MedicationStatus.HISTORICAL
                                   if m.past.is_yes
                                   else MedicationStatus.NOT_RECORDED),
                           indication=m.indication, source=m.source)
                for m in ctx.medications),
            diagnoses=tuple(Diagnosis(condition=d,
                                      status=DiagnosisStatus.UNKNOWN,
                                      source="lifted from ClinicalUseContext")
                            for d in ctx.diagnoses),
            reproductive=ReproductiveContext(
                planning=(ReproductivePlanning.PREGNANT if ctx.pregnant.is_yes
                          else ReproductivePlanning.ACTIVELY_PLANNING
                          if ctx.family_planning.is_yes
                          else ReproductivePlanning.NOT_RECORDED)),
            is_scenario=ctx.is_scenario, context_source=ctx.context_source,
            notes=ctx.notes)

    # ── controlled mutation, for the recomputation contract ─────────────
    def with_modality(self, **changes) -> "ClinicalStateContext":
        """Return a new context with one or more modalities replaced.

        Frozen dataclass plus explicit replacement, so a context change is
        always a new object with a diffable predecessor rather than an
        in-place edit nobody can audit.
        """
        unknown = set(changes) - {f for f in self.__dataclass_fields__}
        if unknown:
            raise ValueError(f"unknown context field(s): {sorted(unknown)}")
        return replace(self, **changes)

    def modality_diff(self, other: "ClinicalStateContext") -> tuple[str, ...]:
        """Which modalities differ. Drives selective recomputation."""
        return tuple(m for m in MODALITIES
                     if getattr(self, _FIELD_FOR[m]) !=
                     getattr(other, _FIELD_FOR[m]))

    def as_dict(self) -> dict:
        return {
            "sample_id": self.sample_id, "age_years": self.age_years,
            "sex": self.sex, "ancestry": self.ancestry,
            "n_genomic_findings": len(self.genomic_findings),
            "labs": {"n": len(self.labs.measurements),
                     "markers": sorted({m.biomarker_id
                                        for m in self.labs.measurements})},
            "medications": [m.as_dict() for m in self.medications],
            "diagnoses": [d.as_dict() for d in self.diagnoses],
            "problem_list_reviewed": self.problem_list_reviewed.value,
            "vitals": self.vitals.as_dict(),
            "family_history": self.family_history.as_dict(),
            "reproductive": self.reproductive.as_dict(),
            "temporal": self.temporal.as_dict(),
            "present_modalities": list(self.present_modalities),
            "missing_modalities": list(self.missing_modalities),
            "is_genome_only": self.is_genome_only,
            "is_scenario": self.is_scenario,
            "context_source": self.context_source,
        }


_FIELD_FOR = {"genome": "genomic_findings", "labs": "labs",
              "medications": "medications", "diagnoses": "diagnoses",
              "vitals": "vitals", "family_history": "family_history",
              "reproductive": "reproductive"}

EMPTY_STATE_CONTEXT = ClinicalStateContext(
    context_source="no clinical record supplied")
"""The default, named so that passing it looks deliberate."""
