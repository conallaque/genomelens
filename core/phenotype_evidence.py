# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Laboratory/phenotype evidence as its own axis.

GenomeLens already keeps four evidence questions apart: can the assay see it
(capability), is it the variant we think it is (identity), was it observed
(genomic evidence), and does the state warrant action (clinical/actionability).
This adds a fifth that none of those can answer: is the pathway EXPRESSING
right now?

The axis has to be separate because genotype and phenotype are independent
observations of one pathway and they fail independently. A C282Y homozygote
with a normal ferritin still has the genotype; the genotype has simply not
expressed biochemically yet, which is a different clinical situation from
either a negative genotype or an untested one -- and a different economic
situation, because it points at surveillance rather than treatment.

The rule that follows, and the one this module exists to enforce: a normal
laboratory result does not invalidate a verified genotype. It resolves what
the genotype is doing today. Only where the biology actually requires it --
an enzyme-activity assay that directly measures the function a variant is
predicted to impair -- may a normal result override a genotype call, and that
has to be declared per pathway rather than assumed.
"""

from __future__ import annotations

from dataclasses import dataclass
from datetime import date
from enum import Enum

from core.clinical_measurement import (ClinicalMeasurement, MeasurementSet,
                                       UNDATED_IS_NEVER_CURRENT)


class PhenotypeState(Enum):
    """What the laboratory evidence says about current expression."""

    NOT_REQUIRED = "not_required"
    """This pathway does not need phenotype evidence. A PGx star allele
    changes a dosing decision whether or not any lab was drawn, so demanding
    one would manufacture a blocker."""

    BIOCHEMICALLY_CONFIRMED = "biochemically_confirmed"
    """The markers this pathway named are abnormal in the predicted
    direction. The pathway is expressing now."""

    SUPPORTIVE = "supportive"
    """Consistent with expression but short of the pathway's own confirmatory
    threshold -- one of two required markers abnormal, or a borderline value.
    Deliberately not CONFIRMED: it must not license a treatment pathway."""

    BIOCHEMICALLY_NORMAL = "biochemically_normal"
    """The markers were measured, are current, and are within range. The
    genotype stands; it is not expressing biochemically today. This is the
    state that should route to surveillance rather than to treatment."""

    CONFLICTING = "conflicting"
    """The named markers disagree with each other -- a high ferritin with a
    normal transferrin saturation is the classic case, since inflammation and
    fatty liver raise ferritin without iron loading. Not confirmation, and
    not normal either."""

    MISSING = "missing"
    """Never measured. NOT the same as normal, and this is the invariant the
    whole module is built around. The existing bloodwork feature only ever
    builds rows for markers that were supplied, so absence is already
    represented as absence upstream; the job here is to keep it that way."""

    STALE = "stale"
    """Measured, but too long ago to describe the current state under the
    declared staleness policy."""

    INSUFFICIENT = "insufficient"
    """Present but unusable for this question: undated (so it cannot be shown
    to be current), or only part of a required panel was drawn."""

    @property
    def is_confirmatory(self) -> bool:
        return self is PhenotypeState.BIOCHEMICALLY_CONFIRMED

    @property
    def resolves_current_expression(self) -> bool:
        """Whether this state answers "is it expressing now?" at all.

        MISSING, STALE and INSUFFICIENT do not. They are unresolved, and a
        pathway resting on them cannot be called currently actionable OR
        currently quiescent.
        """
        return self in (PhenotypeState.NOT_REQUIRED,
                        PhenotypeState.BIOCHEMICALLY_CONFIRMED,
                        PhenotypeState.SUPPORTIVE,
                        PhenotypeState.BIOCHEMICALLY_NORMAL,
                        PhenotypeState.CONFLICTING)

    @property
    def is_unresolved(self) -> bool:
        return not self.resolves_current_expression


@dataclass(frozen=True)
class PhenotypeRequirement:
    """What one pathway needs from the laboratory, declared per pathway.

    Pathway-specific by construction. There is no global "abnormal labs raise
    value" rule anywhere in this design, because there is no such clinical
    rule: a high ALT means something for a liver pathway and nothing for a
    thiopurine dosing decision.
    """

    confirmatory: tuple[str, ...] = ()
    """Biomarker ids whose abnormality confirms expression."""

    supporting: tuple[str, ...] = ()
    """Consistent-with markers that cannot confirm on their own."""

    require_all_confirmatory: bool = True
    """Whether every confirmatory marker must be abnormal. Iron overload
    wants ferritin AND transferrin saturation, because either alone is
    routinely abnormal for unrelated reasons."""

    direction: str = "high"
    """Which way abnormal has to go: 'high', 'low', or 'either'."""

    normal_result_negates_genotype: bool = False
    """Whether a normal result overrides the genotype call. Almost always
    False. True only where the assay measures the impaired function directly
    -- and no pathway in GenomeLens currently sets it, because the enzyme
    assays that would justify it are not in the biomarker catalog."""

    rationale: str = ""

    @property
    def is_required(self) -> bool:
        return bool(self.confirmatory or self.supporting)


@dataclass(frozen=True)
class PhenotypeEvidence:
    """The resolved laboratory axis for one pathway."""

    state: PhenotypeState
    reason: str = ""
    markers_used: tuple[str, ...] = ()
    markers_missing: tuple[str, ...] = ()
    values: tuple[tuple[str, float, str], ...] = ()
    """(biomarker_id, value, status) for what was actually read -- so a report
    can show the evidence rather than assert a conclusion."""

    oldest_timestamp: str | None = None
    trend: str = ""

    @property
    def confirms_expression(self) -> bool:
        return self.state.is_confirmatory


def resolve_phenotype_evidence(req: PhenotypeRequirement,
                               measurements: MeasurementSet,
                               *, sex: str | None = None,
                               as_of: date | None = None
                               ) -> PhenotypeEvidence:
    """Read one pathway's named markers out of a measurement set.

    Order matters and is the point: unresolved states are decided BEFORE any
    value is read, so a missing panel can never fall through into a
    reassuring answer.
    """
    if not req.is_required:
        return PhenotypeEvidence(PhenotypeState.NOT_REQUIRED,
                                 "this pathway needs no laboratory evidence")

    wanted = tuple(req.confirmatory) + tuple(req.supporting)
    sx = sex or measurements.sex

    # 1. NEVER MEASURED. Checked first and by membership, not by value, so
    #    absence cannot decay into normality.
    missing = tuple(b for b in wanted if not measurements.has(b))
    if len(missing) == len(wanted):
        return PhenotypeEvidence(
            PhenotypeState.MISSING,
            f"none of {', '.join(wanted)} has been measured",
            markers_missing=missing)

    got = {b: measurements.latest(b) for b in wanted
           if measurements.has(b)}

    # 2. UNDATED. Cannot be shown to be current.
    if UNDATED_IS_NEVER_CURRENT and any(m.measured_on is None
                                        for m in got.values()):
        undated = [b for b, m in got.items() if m.measured_on is None]
        return PhenotypeEvidence(
            PhenotypeState.INSUFFICIENT,
            f"undated: {', '.join(sorted(undated))} carries no date, so it "
            f"cannot be shown to describe the current state",
            markers_used=tuple(sorted(got)), markers_missing=missing)

    # 3. STALE under the declared policy.
    stale = [b for b, m in got.items() if m.is_stale(as_of)]
    if stale:
        oldest = min(got.values(), key=lambda m: m.measured_on or date.min)
        return PhenotypeEvidence(
            PhenotypeState.STALE,
            f"{', '.join(sorted(stale))} is older than the declared "
            f"staleness window",
            markers_used=tuple(sorted(got)), markers_missing=missing,
            oldest_timestamp=oldest.timestamp)

    # 4. INCOMPLETE confirmatory panel.
    conf_missing = [b for b in req.confirmatory if b not in got]
    if req.require_all_confirmatory and conf_missing:
        return PhenotypeEvidence(
            PhenotypeState.INSUFFICIENT,
            f"partial panel: {', '.join(conf_missing)} not measured, and this "
            f"pathway requires every confirmatory marker",
            markers_used=tuple(sorted(got)),
            markers_missing=tuple(conf_missing))

    # 5. Now, and only now, read the values.
    def _abnormal(m: ClinicalMeasurement) -> bool | None:
        i = m.interpret(sx)
        if i is None:
            return None
        if req.direction == "high":
            return i.is_high
        if req.direction == "low":
            return i.is_low
        return i.is_high or i.is_low

    read = []
    for b, m in sorted(got.items()):
        i = m.interpret(sx)
        read.append((b, m.value, i.status if i else "uninterpretable"))
    vals = tuple(read)
    oldest = min(got.values(), key=lambda m: m.measured_on or date.min)
    trend = measurements.trend(req.confirmatory[0]) if req.confirmatory else ""

    conf = {b: _abnormal(got[b]) for b in req.confirmatory if b in got}
    if any(v is None for v in conf.values()):
        return PhenotypeEvidence(
            PhenotypeState.INSUFFICIENT,
            "a confirmatory marker could not be interpreted against a "
            "reference range",
            markers_used=tuple(sorted(got)), values=vals,
            oldest_timestamp=oldest.timestamp)

    n_abn = sum(1 for v in conf.values() if v)
    supp_abn = [b for b in req.supporting
                if b in got and _abnormal(got[b])]

    if conf and n_abn == len(conf):
        return PhenotypeEvidence(
            PhenotypeState.BIOCHEMICALLY_CONFIRMED,
            f"every confirmatory marker is abnormal ({req.direction})",
            markers_used=tuple(sorted(got)), markers_missing=missing,
            values=vals, oldest_timestamp=oldest.timestamp, trend=trend)

    if conf and n_abn:
        # Some abnormal, some not. Two markers of one process disagreeing is
        # informative in itself, and is not a partial confirmation.
        return PhenotypeEvidence(
            PhenotypeState.CONFLICTING,
            f"{n_abn} of {len(conf)} confirmatory markers abnormal; the "
            f"named markers disagree",
            markers_used=tuple(sorted(got)), markers_missing=missing,
            values=vals, oldest_timestamp=oldest.timestamp, trend=trend)

    if supp_abn:
        return PhenotypeEvidence(
            PhenotypeState.SUPPORTIVE,
            f"supporting marker(s) abnormal ({', '.join(supp_abn)}) with "
            f"confirmatory markers in range",
            markers_used=tuple(sorted(got)), markers_missing=missing,
            values=vals, oldest_timestamp=oldest.timestamp, trend=trend)

    return PhenotypeEvidence(
        PhenotypeState.BIOCHEMICALLY_NORMAL,
        "the named markers are current and within their reference ranges; "
        "the genotype stands and is not expressing biochemically today",
        markers_used=tuple(sorted(got)), markers_missing=missing,
        values=vals, oldest_timestamp=oldest.timestamp, trend=trend)
