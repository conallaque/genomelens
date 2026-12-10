# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""What is true about the person, so value is not assumed into existence.

WHY THIS EXISTS. Most genomic findings are worth something only under a
clinical circumstance that may or may not arise. A CYP2C19 poor-metabolizer
result matters when clopidogrel is on the table; HLA-B*57:01 matters when
abacavir is; a carrier result matters when someone is planning a pregnancy.
Without a place to record whether that circumstance holds, an engine has two
options, and both are wrong:

  * assume it holds -- which turns a genotype frequency into an assumed
    prescription and books value for a drug nobody is taking;
  * assume it does not -- which throws away real option value and reports a
    genome as worth nothing because today is quiet.

The existing engine takes the first option through `p_rx`, a population
prescription probability. That is defensible for a POPULATION model and is not
a statement about an individual. This object is what lets the difference be
stated rather than blurred.

EVERY FIELD DEFAULTS TO UNKNOWN. Not to False. "No medication recorded" and
"confirmed not taking this medication" are different, and only the second can
support a negative. Sex defaults unknown for the same reason it does in
`GenotypeObservation`: on chrX, guessing it invents a genotype.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from enum import Enum

from core.clinical_measurement import EMPTY_MEASUREMENTS, MeasurementSet


class Tristate(Enum):
    """Yes / no / not recorded, kept distinct.

    A boolean would collapse the last two, and the whole point of this module
    is that absence of information is not information.
    """

    YES = "yes"
    NO = "no"
    UNKNOWN = "unknown"

    @property
    def is_known(self) -> bool:
        return self is not Tristate.UNKNOWN

    @property
    def is_yes(self) -> bool:
        return self is Tristate.YES


@dataclass(frozen=True)
class MedicationExposure:
    """One drug and the person's relationship to it."""

    drug: str
    current: Tristate = Tristate.UNKNOWN
    contemplated: Tristate = Tristate.UNKNOWN
    """A prescribing decision that is actually pending -- the moment a PGx
    result is worth the most, and distinct from already taking the drug."""

    past: Tristate = Tristate.UNKNOWN
    indication: str = ""
    source: str = ""

    @property
    def in_play(self) -> bool:
        """Whether a prescribing decision is live for this drug."""
        return self.current.is_yes or self.contemplated.is_yes

    @property
    def established_absent(self) -> bool:
        """Positively recorded as not in play -- not merely unrecorded."""
        return (self.current is Tristate.NO
                and self.contemplated is Tristate.NO)


@dataclass(frozen=True)
class ClinicalUseContext:
    """The circumstances that decide whether a finding's value is live.

    Passed to the economic gateway. Where a required field is UNKNOWN the
    gateway returns a CONDITIONAL result naming the missing circumstance,
    rather than either booking or discarding the value.
    """

    sample_id: str = ""
    age_years: float | None = None
    sex: str = "unknown"
    ploidy_known: bool = False

    medications: tuple[MedicationExposure, ...] = ()
    diagnoses: tuple[str, ...] = ()
    procedures_planned: tuple[str, ...] = ()

    measurements: MeasurementSet = EMPTY_MEASUREMENTS
    """Current phenotype: laboratory values, structured and
    provenance-preserving.

    A `MeasurementSet` rather than a dict of numbers, because the questions
    the economic layer has to ask of labs are not answerable from a bare
    value: was this marker measured at all, when, how many times, and against
    which sex-specific reference range. An empty set means NOTHING WAS
    MEASURED -- never that everything was normal.
    """

    symptomatic: Tristate = Tristate.UNKNOWN
    """Gates diagnostic-odyssey value. An asymptomatic incidental finding
    avoids no workup, because none was going to be ordered."""

    presenting_problem: str = ""
    family_planning: Tristate = Tristate.UNKNOWN
    pregnant: Tristate = Tristate.UNKNOWN
    surgery_planned: Tristate = Tristate.UNKNOWN
    screening_eligible: Tristate = Tristate.UNKNOWN

    is_scenario: bool = False
    """This context is HYPOTHETICAL -- a what-if, a test fixture, an
    illustrative bundle -- not a record of the person.

    It exists because the obvious way to exercise a conditional pathway is to
    assert every trigger at once, and the figure that falls out of "this
    person is simultaneously on clopidogrel, abacavir, thiopurines and
    5-fluorouracil" is not a coverage number. Anything resolved against a
    scenario context is marked SCENARIO_ONLY, which is not bookable as
    present value, so an exploratory fixture cannot leak into a total."""

    context_source: str = ""
    notes: str = ""

    @property
    def has_measurements(self) -> bool:
        return not self.measurements.is_empty

    @property
    def measurement_sex(self) -> str | None:
        """Sex for reference-range selection, preferring the context's own.

        Ferritin's clinical ceiling is 400 ng/mL for men and 200 for women in
        the existing catalog, so getting this wrong silently reclassifies
        iron overload as normal.
        """
        s = (self.sex or "").upper()[:1]
        return s if s in ("M", "F") else self.measurements.sex

    def measured(self, biomarker_id: str) -> bool:
        return self.measurements.has(biomarker_id)

    def medication(self, drug: str) -> MedicationExposure | None:
        """Find a recorded exposure by drug name, matched loosely.

        Loose matching because a context may record "clopidogrel" while a
        pathway names "clopidogrel (Plavix)". Matching is on containment in
        either direction and is deliberately not fuzzy beyond that -- a near
        miss should fail and be reported, not silently bind the wrong drug.
        """
        want = (drug or "").strip().lower()
        if not want:
            return None
        for m in self.medications:
            have = m.drug.strip().lower()
            if have == want or want in have or have in want:
                return m
        return None

    def drug_in_play(self, drug: str) -> Tristate:
        m = self.medication(drug)
        if m is None:
            return Tristate.UNKNOWN
        if m.in_play:
            return Tristate.YES
        if m.established_absent:
            return Tristate.NO
        return Tristate.UNKNOWN

    def has_diagnosis(self, needle: str) -> bool:
        n = (needle or "").strip().lower()
        return any(n and n in d.lower() for d in self.diagnoses)

    @property
    def is_empty(self) -> bool:
        """Whether anything at all is recorded.

        The common case for a consumer-genomics report: a genome and no
        clinical record. It must produce conditional results, not zero.
        """
        return not (self.medications or self.diagnoses
                    or self.procedures_planned
                    or self.measurements.measurements
                    or self.symptomatic.is_known
                    or self.family_planning.is_known
                    or self.age_years is not None)

    def as_dict(self) -> dict:
        return {"sample_id": self.sample_id, "age_years": self.age_years,
                "sex": self.sex, "ploidy_known": self.ploidy_known,
                "medications": [{"drug": m.drug, "current": m.current.value,
                                 "contemplated": m.contemplated.value,
                                 "indication": m.indication}
                                for m in self.medications],
                "diagnoses": list(self.diagnoses),
                "procedures_planned": list(self.procedures_planned),
                "symptomatic": self.symptomatic.value,
                "family_planning": self.family_planning.value,
                "pregnant": self.pregnant.value,
                "surgery_planned": self.surgery_planned.value,
                "screening_eligible": self.screening_eligible.value,
                "is_empty": self.is_empty,
                "is_scenario": self.is_scenario,
                "n_measurements": len(self.measurements.measurements),
                "measured_markers": sorted(
                    {m.biomarker_id for m in self.measurements.measurements}),
                "context_source": self.context_source}


EMPTY_CONTEXT = ClinicalUseContext(
    context_source="no clinical record supplied")
"""The default. Named so that passing it is visible in a call site rather
than looking like an oversight."""
