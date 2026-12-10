# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Where a laboratory number came from, carried with the number.

THE DEFECT THIS PREVENTS. A bloodwork panel arrives as `{marker: value}`.
Once flattened, a synthetic software-test input and a measured clinical
result are indistinguishable -- the same float, the same key. Any consumer
downstream treats both as a measurement, because the structure offers it no
way to tell. A biological age computed partly from test fixtures would be
reported as a biological age.

So origin travels WITH the value, and the only way back to a flat dict is a
projection that names which origins it accepts.

PROVENANCE IS DETERMINED FROM DOCUMENT CONTENT, NEVER FROM CONTEXT. Not the
filename, not the file path, not the patient name, not the page number, not
whether a page looks like a laboratory report, and not whether a value looks
plausible. A number is synthetic when the source says so in words. Absent
that, origin is UNKNOWN -- which is honest, and which is NOT a synonym for
measured.
"""
from __future__ import annotations

from dataclasses import dataclass, field, replace
from enum import Enum


class Provenance(str, Enum):
    """How a value came to exist. Ordered loosely by how much weight it bears."""

    MEASURED = "measured"
    """A real laboratory measurement of this person."""

    SYNTHETIC_TEST_INPUT = "synthetic_test_input"
    """A fabricated value the SOURCE DOCUMENT EXPLICITLY DECLARES as a test
    input. Never inferred from appearance, position or plausibility."""

    DERIVED = "derived"
    """Computed from other values by a stated formula -- a calculated free
    testosterone, a ratio. Reproducible from its inputs."""

    GENETIC_PREDICTION = "genetic_prediction"
    """An expectation from genotype. NOT a measurement of anything, and it
    may never be projected into clinical analysis; see `to_legacy_dict`."""

    MISSING = "missing"
    """Known to be absent. Distinct from UNKNOWN: we looked and it is not
    there, as opposed to we cannot tell what this is."""

    UNKNOWN = "unknown"
    """Present but unattributable. The honest default when a document gives
    no provenance evidence either way. Must never be silently promoted."""


#: Origins a canonical clinical interpretation may consume. Deliberately
#: narrow: a measurement, or a value computed from measurements.
CLINICAL_ORIGINS = frozenset({Provenance.MEASURED, Provenance.DERIVED})

#: Origins that may NEVER reach a clinical projection under any allowlist.
#: A genotype is not a laboratory result and no combination of flags makes
#: it one.
NEVER_CLINICAL = frozenset({Provenance.GENETIC_PREDICTION})


class ProvenanceViolation(RuntimeError):
    """An illegal origin transformation was attempted."""


@dataclass(frozen=True)
class MarkerValue:
    """One laboratory datum with everything needed to defend it.

    `value`/`unit` are normalized; `original_value`/`original_unit` are what
    the document said. Both are kept because a unit conversion that discards
    its input cannot be audited, and because the source's own reference
    interval is expressed in the source's own units.
    """

    canonical_id: str
    original_label: str
    value: float | None
    unit: str
    provenance: Provenance
    original_value: float | None = None
    original_unit: str = ""
    reference_low: float | None = None
    reference_high: float | None = None
    source_file: str = ""
    source_page: int | None = None
    parser_confidence: float = 1.0
    #: Free testosterone by direct immunoassay and by equilibrium dialysis are
    #: not the same quantity and must not share a reference interval. Kept
    #: verbatim when the document states one.
    assay_method: str = ""
    #: Verbatim sentence from the source that established a non-default
    #: provenance. Empty for MEASURED, which is the absence of a synthetic
    #: declaration rather than a positive claim.
    provenance_evidence: str = ""
    notes: tuple[str, ...] = field(default_factory=tuple)

    @property
    def has_source_range(self) -> bool:
        return self.reference_low is not None or self.reference_high is not None

    def laboratory_status(self) -> str:
        """Normal/low/high AGAINST THE SOURCE'S OWN INTERVAL.

        The source laboratory's interval is authoritative for this call.
        GenomeLens's preferred or "optimal" window is a separate question
        and is reported separately; conflating them would present a
        research target as a disease threshold.
        """
        if self.value is None:
            return "unavailable"
        if not self.has_source_range:
            return "no_source_range"
        if self.reference_low is not None and self.value < self.reference_low:
            return "below_source_range"
        if self.reference_high is not None and self.value > self.reference_high:
            return "above_source_range"
        return "within_source_range"

    def as_dict(self) -> dict:
        return {
            "canonical_id": self.canonical_id,
            "original_label": self.original_label,
            "value": self.value,
            "unit": self.unit,
            "original_value": self.original_value,
            "original_unit": self.original_unit,
            "reference_low": self.reference_low,
            "reference_high": self.reference_high,
            "laboratory_status": self.laboratory_status(),
            "provenance": self.provenance.value,
            "provenance_evidence": self.provenance_evidence,
            "assay_method": self.assay_method,
            "source_file": self.source_file,
            "source_page": self.source_page,
            "parser_confidence": self.parser_confidence,
            "notes": list(self.notes),
        }


def to_legacy_dict(markers, *, allow=CLINICAL_ORIGINS) -> dict[str, float]:
    """Flatten to `{id: value}` for consumers that predate provenance.

    THE ALLOWLIST IS THE POINT. Flattening is where provenance dies, so the
    caller must state which origins it is entitled to see. A pathway test
    may legitimately ask for SYNTHETIC_TEST_INPUT; a clinical interpretation
    may not, and asking for GENETIC_PREDICTION raises regardless of what
    else is permitted -- a genotype cannot become a laboratory result by
    passing through a dict.
    """
    allow = frozenset(allow)
    illegal = allow & NEVER_CLINICAL
    if illegal:
        raise ProvenanceViolation(
            f"{sorted(p.value for p in illegal)} may never be projected into a "
            f"value dictionary. A genetic expectation is a direction, not a "
            f"concentration; see MarkerValue.provenance.")
    out: dict[str, float] = {}
    for m in markers:
        if m.provenance in allow and m.value is not None:
            out[m.canonical_id] = float(m.value)
    return out


def partition(markers) -> dict[str, list]:
    """Group by origin, so a report can say what it is standing on."""
    buckets: dict[str, list] = {p.value: [] for p in Provenance}
    for m in markers:
        buckets[m.provenance.value].append(m.canonical_id)
    return {k: sorted(v) for k, v in buckets.items() if v}


def predicted_marker(canonical_id: str, direction: str, *, source: str) -> MarkerValue:
    """A genotype-derived EXPECTATION. Carries no number, by construction.

    `value=None` is not an oversight. A GWAS effect size describes a shift in
    a population mean; it does not estimate this person's concentration, and
    a field able to hold that estimate is a field someone will eventually
    fill. The direction lives in `notes`, where nothing arithmetic reads it.
    """
    if direction not in ("higher", "lower", "unclear"):
        raise ValueError(f"direction must be higher/lower/unclear, got {direction!r}")
    return MarkerValue(
        canonical_id=canonical_id, original_label=f"{canonical_id} (genotype expectation)",
        value=None, unit="", provenance=Provenance.GENETIC_PREDICTION,
        provenance_evidence=source,
        notes=(f"expected_direction={direction}",
               "Directional prior only. Not a measurement and not an estimate "
               "of this person's concentration."))
