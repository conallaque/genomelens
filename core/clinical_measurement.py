# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""One canonical laboratory measurement, adapted from the existing bloodwork
feature rather than replacing it.

`wellness/bloodwork.py` already holds the biomarker catalog GenomeLens uses:
~90 markers with units, aliases, sex-specific clinical and optimal ranges,
critical bounds, derived markers (transferrin saturation among them) and a
classifier. That layer works and it renders the bloodwork report. What it does
NOT have is any structural output -- it produces HTML rows and, for a handful
of markers, a genotype-aware English sentence. Nothing economic consumes it.

So this module adapts; it does not duplicate. The catalog, the sex-specific
ranges and `classify_clinical` remain the single source of truth and are
imported from `wellness.bloodwork`. What is added here is the part economics
needs: an identified, timestamped, provenance-carrying measurement object, and
a set that can answer "was this marker measured at all?" separately from "was
it normal?".

That separation is the whole point. `analyze_clinical_bloodwork` only ever
builds rows for markers that were supplied, so an unmeasured ferritin is
simply absent from its output -- which is correct, and this module must
preserve it rather than let absence decay into a reassuring normal.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from datetime import date
from enum import Enum


# ── staleness policy ───────────────────────────────────────────────────────
STALE_AFTER_DAYS = 365
"""How old a measurement may be and still describe the CURRENT state.

DECLARED ASSUMPTION, NOT A SOURCED PARAMETER. Iron-study monitoring intervals
in hemochromatosis guidance are usually expressed as "annually" for
non-expressing C282Y homozygotes, which is where 365 comes from, but the
number is a policy choice about how long GenomeLens will call a value current
-- not a clinical claim. It is named and importable so a reviewer can change
it in one place and see every state that moves.
"""

UNDATED_IS_NEVER_CURRENT = True
"""An undated value cannot be shown to be current, so it never resolves to a
confirmed biochemical state. It resolves to INSUFFICIENT.

The existing input format is the reason this matters: a bloodwork JSON
snapshot carries no date at all -- only `history` entries have one. Treating
undated snapshots as current would make staleness unfalsifiable for the
common input.
"""


class MeasurementQuality(Enum):
    """Whether the value can be used, kept separate from what it says."""

    USABLE = "usable"
    UNRECOGNIZED_BIOMARKER = "unrecognized_biomarker"
    """Not in the catalog, so no reference range exists and no interpretation
    is possible. Deliberately not an error: the existing loader collects these
    as `unrecognized` and keeps going."""

    NON_NUMERIC = "non_numeric"
    UNIT_UNCONVERTIBLE = "unit_unconvertible"


@dataclass(frozen=True)
class Interpretation:
    """A value read against its own reference range."""

    status: str
    """One of the existing classifier's keys: critical_high, critical_low,
    high, low, borderline, optimal."""

    reference_low: float | None
    reference_high: float | None
    optimal_low: float | None
    optimal_high: float | None
    sex_used: str | None
    """Which sex-specific range was applied, or None if the unisex range was.
    Recorded because ferritin's clinical high is 400 ng/mL for men and 200 for
    women -- reading a woman's 300 against the male range calls it normal."""

    @property
    def is_high(self) -> bool:
        return self.status in ("high", "critical_high")

    @property
    def is_low(self) -> bool:
        return self.status in ("low", "critical_low")

    @property
    def within_reference(self) -> bool:
        """Inside the clinical range. `borderline` and `optimal` both are --
        borderline means inside clinical but outside optimal, which is NOT an
        abnormal result."""
        return self.status in ("optimal", "borderline")


@dataclass(frozen=True)
class ClinicalMeasurement:
    """One biomarker value, identified and dated."""

    biomarker_id: str
    value: float
    unit: str = ""
    normalized_unit: str = ""
    timestamp: str | None = None
    """ISO 8601 date. None means UNDATED, which is not the same as recent."""

    source: str = ""
    specimen_context: str = ""
    """Fasting state, specimen type, assay -- whatever the source declared.
    Free text because the existing input format does not structure it."""

    quality: MeasurementQuality = MeasurementQuality.USABLE
    provenance: str = ""

    @property
    def measured_on(self) -> date | None:
        if not self.timestamp:
            return None
        try:
            return date.fromisoformat(self.timestamp[:10])
        except ValueError:
            return None

    def age_in_days(self, as_of: date | None = None) -> int | None:
        """None when undated or unparseable -- never 0, which would read as
        'measured today'."""
        d = self.measured_on
        if d is None:
            return None
        return ((as_of or date.today()) - d).days

    def is_stale(self, as_of: date | None = None) -> bool | None:
        """True/False when dated, None when the question cannot be answered."""
        age = self.age_in_days(as_of)
        return None if age is None else age > STALE_AFTER_DAYS

    def interpret(self, sex: str | None = None) -> Interpretation | None:
        """Read against the catalog's own ranges. None if uninterpretable."""
        if self.quality is not MeasurementQuality.USABLE:
            return None
        from core.biomarkers import (_BM_BY_ID, _ranges_for,
                                        classify_clinical)
        bm = _BM_BY_ID.get(self.biomarker_id)
        if bm is None:
            return None
        s = (sex or "").upper()[:1] or None
        (clo, chi), (olo, ohi) = _ranges_for(bm, s)
        applied = s if (s and bm.get("sex") and s in bm["sex"]) else None
        return Interpretation(classify_clinical(self.value, bm, s),
                              clo, chi, olo, ohi, applied)


@dataclass(frozen=True)
class MeasurementSet:
    """Every measurement known about one person, with temporal semantics.

    Repeated measurements of the same biomarker are KEPT, not averaged. The
    brief is explicit that serial values must not be collapsed unless
    clinically justified, and iron studies are a case where the trend is the
    clinical object: a single ferritin above range is an inflammatory
    non-event surprisingly often, whereas a rising ferritin with a high
    transferrin saturation is the hemochromatosis picture.
    """

    measurements: tuple[ClinicalMeasurement, ...] = ()
    sex: str | None = None
    age: float | None = None
    source: str = ""

    @property
    def is_empty(self) -> bool:
        return not self.measurements

    def all_of(self, biomarker_id: str) -> tuple[ClinicalMeasurement, ...]:
        """Every measurement of one marker, oldest first. Undated values sort
        last: without a date they cannot be placed in the series."""
        hits = [m for m in self.measurements
                if m.biomarker_id == biomarker_id
                and m.quality is MeasurementQuality.USABLE]
        return tuple(sorted(hits, key=lambda m: (m.measured_on is None,
                                                 m.measured_on or date.min)))

    def latest(self, biomarker_id: str) -> ClinicalMeasurement | None:
        """The most recent measurement, or None if never measured.

        None means NOT MEASURED. Every caller must map it to a missing state
        and not to a normal one.
        """
        hits = self.all_of(biomarker_id)
        return hits[-1] if hits else None

    def has(self, biomarker_id: str) -> bool:
        return bool(self.all_of(biomarker_id))

    def trend(self, biomarker_id: str) -> str:
        """'rising' / 'falling' / 'flat' / 'single' / 'absent'.

        Two dated points minimum. Deliberately coarse -- this reports the
        direction the existing feature already tracks for ferritin and does
        not attempt a rate.
        """
        dated = [m for m in self.all_of(biomarker_id)
                 if m.measured_on is not None]
        if not dated:
            return "absent" if not self.has(biomarker_id) else "single"
        if len(dated) < 2:
            return "single"
        first, last = dated[0].value, dated[-1].value
        if last > first:
            return "rising"
        return "falling" if last < first else "flat"


EMPTY_MEASUREMENTS = MeasurementSet()


def measurement_from_lab_value(biomarker_id: str, value: float, *,
                               unit: str = "", timestamp: str | None = None,
                               source: str = "", specimen_context: str = "",
                               provenance: str = "") -> ClinicalMeasurement:
    """Build one canonical measurement, resolving aliases via the catalog.

    Alias resolution is the existing `_ALIAS_TO_ID` map, so "hgb", "hb" and
    "hemoglobin" land on the same id here exactly as they do in the report.
    """
    from core.biomarkers import _ALIAS_TO_ID, _BM_BY_ID, _normalize_key
    key = _normalize_key(biomarker_id)
    # Alias map first, then the catalog by id. Both are needed: the existing
    # module registers DERIVED markers (transferrin saturation, non-HDL,
    # FIB-4) into `_BM_BY_ID` only and gives them no aliases, because they are
    # computed rather than supplied. Resolving through `_ALIAS_TO_ID` alone
    # therefore marked transferrin saturation -- the one marker the HFE
    # pathway most needs -- as an unrecognized biomarker.
    canonical = _ALIAS_TO_ID.get(key) or (key if key in _BM_BY_ID else None)
    quality = (MeasurementQuality.USABLE if canonical
               else MeasurementQuality.UNRECOGNIZED_BIOMARKER)
    try:
        v = float(value)
    except (TypeError, ValueError):
        return ClinicalMeasurement(canonical or key, 0.0, unit=unit,
                                   timestamp=timestamp, source=source,
                                   quality=MeasurementQuality.NON_NUMERIC,
                                   provenance=provenance)
    bm = _BM_BY_ID.get(canonical or "", {})
    return ClinicalMeasurement(canonical or key, v, unit=unit or bm.get("unit", ""),
                               normalized_unit=bm.get("unit", ""),
                               timestamp=timestamp, source=source,
                               specimen_context=specimen_context,
                               quality=quality, provenance=provenance)


def measurement_set_from_series(history: list, *, sex: str | None = None,
                                age: float | None = None,
                                source: str = "", provenance: str = ""
                                ) -> MeasurementSet:
    """Adapt the existing `history` input shape into dated measurements.

    `wellness.bloodwork.compare_bloodwork` already accepts a list of
    timepoint dicts, each with a `date` and that visit's labs, and uses it to
    draw trajectories. This reads the same shape so serial panels reach the
    economic layer with their dates intact -- and so that DERIVED markers are
    computed per timepoint by the existing code rather than being lost, which
    is what happens if a caller assembles measurements by hand.
    """
    out: list[ClinicalMeasurement] = []
    for i, entry in enumerate(history):
        if not isinstance(entry, dict):
            continue
        ts = entry.get("date") or entry.get("Date")
        labs = {k: v for k, v in entry.items() if k not in ("date", "Date")}
        one = measurement_set_from_labs(labs, sex=sex, age=age,
                                        timestamp=ts, source=source,
                                        provenance=provenance)
        out.extend(one.measurements)
    return MeasurementSet(tuple(out), sex=sex, age=age, source=source)


def measurement_set_from_labs(labs: dict, *, sex: str | None = None,
                              age: float | None = None,
                              timestamp: str | None = None,
                              source: str = "", provenance: str = ""
                              ) -> MeasurementSet:
    """Adapt an already-loaded bloodwork dict into canonical measurements.

    Takes the OUTPUT of the existing `load_bloodwork` (or any equivalent
    dict), so unit conversion, alias collapsing and null-dropping have already
    happened in the code that owns them. Derived markers the catalog knows how
    to compute -- transferrin saturation from iron and TIBC -- are computed by
    the existing `compute_derived_markers` rather than reimplemented, because
    transferrin saturation is exactly the marker the HFE pathway needs and
    reimplementing 100*iron/TIBC here would be a second definition of it.
    """
    from core.biomarkers import compute_derived_markers, _ALIAS_TO_ID
    clean = {k: v for k, v in labs.items()
             if not str(k).startswith("_") and k != "age"}
    vals: dict[str, float] = {}
    for k, v in clean.items():
        cid = _ALIAS_TO_ID.get(k)
        if cid is None:
            continue
        try:
            vals[cid] = float(v)
        except (TypeError, ValueError):
            continue
    meta = {"sex": sex or "", "age": age}
    derived = compute_derived_markers(vals, meta)
    out = [measurement_from_lab_value(k, v, timestamp=timestamp, source=source,
                                      provenance=provenance)
           for k, v in {**vals, **derived}.items()]
    return MeasurementSet(tuple(out), sex=sex,
                          age=age if age is not None else labs.get("age"),
                          source=source)
