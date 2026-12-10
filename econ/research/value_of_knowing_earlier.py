# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The value of knowing earlier: health effect, discovery timing, attribution.

WHY THIS EXISTS. GenomeLens prices findings as though the alternative to
knowing is never knowing. It is not. The realistic alternative is usual care
discovering the same thing later -- sometimes next week, sometimes after
irreversible damage, sometimes never. The economically relevant quantity is
what can change in that interval, not the total value of treating the
condition.

Three consequences follow, and each is a defect class in the current engine:

* A finding usual care would catch next week has near-zero genomic
  incremental value, however serious the condition.
* A finding usual care catches only after organ damage has a large one.
* A finding discovered early that changes nothing anyone would do has zero
  genomic health value despite perfect detection.

Detection is not value. Detection that changes a decision inside the lead
time is value.

DESIGN RULE THROUGHOUT: unsupported is `None` with a reason, never `0.0`.
A zero is a modeled claim that the effect is nil; a null is an admission
that nothing is established. Run 03 conflated them, and every unpriced
finding read as a worthless one.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.value_of_knowing_earlier` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.value_of_knowing_earlier"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "value_of_knowing_earlier", _sys.modules[__name__])

from dataclasses import dataclass, field

import math


def _finite(v) -> bool:
    try:
        return math.isfinite(float(v))
    except (TypeError, ValueError):
        return False


# ── status vocabulary for any quantity ───────────────────────────────────
MODELED = "modeled"
"""A real estimate with evidence behind it."""

UNSUPPORTED = "unsupported"
"""No evidence establishes this quantity. Value MUST be None."""

NOT_APPLICABLE = "not_applicable"
"""The quantity is meaningless for this pathway (e.g. survival effect for a
purely diagnostic-cost pathway). Value MUST be None."""

REFUSED = "refused"
"""Evidence exists but a gate declined to price it -- unresolved phase,
missing context. Value MUST be None."""


@dataclass(frozen=True)
class Quantity:
    """A number that knows whether it is a number.

    `value=0.0, status=MODELED` and `value=None, status=UNSUPPORTED` are
    different claims and must never render the same way.
    """

    value: float | None = None
    status: str = UNSUPPORTED
    reason: str = ""
    provenance: str = ""

    def __post_init__(self) -> None:
        if self.status == MODELED and self.value is None:
            raise ValueError("a modeled quantity must carry a value")
        if self.status != MODELED and self.value is not None:
            raise ValueError(
                f"status {self.status!r} must carry value None, got "
                f"{self.value!r} -- an unsupported quantity is not a zero")
        if self.status != MODELED and not self.reason:
            raise ValueError(f"status {self.status!r} requires a reason")

    @property
    def established(self) -> bool:
        return self.status == MODELED

    def as_dict(self) -> dict:
        return {"value": self.value, "status": self.status,
                "reason": self.reason, "provenance": self.provenance}


def modeled(value: float, provenance: str = "") -> Quantity:
    return Quantity(value=float(value), status=MODELED, provenance=provenance)


def unsupported(reason: str) -> Quantity:
    return Quantity(status=UNSUPPORTED, reason=reason)


def refused(reason: str) -> Quantity:
    return Quantity(status=REFUSED, reason=reason)


def not_applicable(reason: str) -> Quantity:
    return Quantity(status=NOT_APPLICABLE, reason=reason)


# ── health effect: survival and morbidity are SEPARATE channels ─────────
@dataclass(frozen=True)
class HealthEffect:
    """Survival and quality effects, never derived from one another.

    THE INVARIANT THAT WAS WRONG. An earlier version asserted
    `incremental_qalys <= incremental_life_years`, reasoning that a utility
    weight cannot exceed 1. It rejected this engine's own output -- the
    Markov cross-check emits ΔLY 0.3218 against ΔQALY 0.4363 -- because it
    conflated two different quantities:

        utility per year LIVED                       <= 1, always
        QALY gain from changing WHICH STATE           unbounded by ΔLY
        those years are lived in

    Moving a year from Disease (utility 0.68) to Well (0.90) gains 0.22 QALY
    with no life extension at all. Health economics requires no relationship
    between ΔLY and ΔQALY, and imposing one false-positives on every
    morbidity-dominated pathway -- which is most preventive medicine.

    What IS worth validating is the decomposition:

        total_incremental_qalys = survival_qaly_gain + morbidity_qaly_gain

    and only when the source model actually reports both components. A model
    that emits a single total must say so rather than have components
    invented for it.
    """

    incremental_life_years: Quantity = field(default_factory=lambda: unsupported(
        "no pathway-specific survival model"))
    total_incremental_qalys: Quantity = field(
        default_factory=lambda: unsupported("no pathway-specific utility model"))
    survival_qaly_gain: Quantity = field(default_factory=lambda: unsupported(
        "source model does not decompose the QALY gain"))
    """QALYs from living longer."""
    morbidity_qaly_gain: Quantity = field(default_factory=lambda: unsupported(
        "source model does not decompose the QALY gain"))
    """QALYs from living better -- avoided time in a lower-utility state."""
    horizon_years: float | None = None
    discount_rate: float | None = None
    utility_range: tuple[float, float] | None = None
    """The valid utility bounds of the source model, if declared."""
    survival_may_decrease: bool = False
    """Set only when the modeled intervention genuinely trades survival for
    quality (e.g. palliative choices). Otherwise a negative ΔLY is a bug."""
    basis: str = ""
    synthetic: bool = False
    """True for demonstration values that are not independently sourced."""

    def __post_init__(self) -> None:
        ly = self.incremental_life_years
        tot = self.total_incremental_qalys
        sur, mor = self.survival_qaly_gain, self.morbidity_qaly_gain

        # 1. finiteness
        for name, q in (("incremental_life_years", ly),
                        ("total_incremental_qalys", tot),
                        ("survival_qaly_gain", sur),
                        ("morbidity_qaly_gain", mor)):
            if q.established and not _finite(q.value):
                raise ValueError(f"{name} is not finite: {q.value!r}")

        # 2. survival cannot go backwards unless that is the modeled claim
        if ly.established and ly.value < 0 and not self.survival_may_decrease:
            raise ValueError(
                f"incremental_life_years is negative ({ly.value}) without "
                f"survival_may_decrease set; an intervention that shortens "
                f"life must say so explicitly")

        # 3. decomposition must add up WHEN BOTH COMPONENTS ARE MODELED
        if sur.established and mor.established:
            implied = sur.value + mor.value
            if tot.established and abs(tot.value - implied) > 1e-6:
                raise ValueError(
                    f"total_incremental_qalys ({tot.value}) != "
                    f"survival ({sur.value}) + morbidity ({mor.value}) = "
                    f"{implied}")

        # 4. a declared utility range must actually bound the components
        if self.utility_range is not None:
            lo, hi = self.utility_range
            if not (lo <= hi):
                raise ValueError(f"invalid utility_range {self.utility_range}")
            if not (0.0 <= lo and hi <= 1.0):
                raise ValueError(
                    f"utility_range {self.utility_range} outside [0, 1]")

        # 5. a modeled effect needs an explicit horizon and discount rate --
        #    an undiscounted, unbounded QALY gain is not interpretable
        if tot.established or ly.established:
            if self.horizon_years is None:
                raise ValueError("a modeled health effect requires an "
                                 "explicit horizon_years")
            if self.discount_rate is None:
                raise ValueError("a modeled health effect requires an "
                                 "explicit discount_rate")

    # ── derived, never stored ───────────────────────────────────────────
    @property
    def decomposition_established(self) -> bool:
        return (self.survival_qaly_gain.established
                and self.morbidity_qaly_gain.established)

    @property
    def dominant_channel(self) -> str | None:
        """"survival", "morbidity", or None when not decomposed."""
        if not self.decomposition_established:
            return None
        s, m = self.survival_qaly_gain.value, self.morbidity_qaly_gain.value
        if s == m:
            return "balanced"
        return "survival" if s > m else "morbidity"

    @property
    def any_health_effect(self) -> bool:
        return (self.incremental_life_years.established
                or self.total_incremental_qalys.established)

    def as_dict(self) -> dict:
        return {
            "incremental_life_years": self.incremental_life_years.as_dict(),
            "total_incremental_qalys": self.total_incremental_qalys.as_dict(),
            "survival_qaly_gain": self.survival_qaly_gain.as_dict(),
            "morbidity_qaly_gain": self.morbidity_qaly_gain.as_dict(),
            "decomposition_established": self.decomposition_established,
            "dominant_channel": self.dominant_channel,
            "horizon_years": self.horizon_years,
            "discount_rate": self.discount_rate,
            "basis": self.basis, "synthetic": self.synthetic,
        }


# ── discovery timing: the core mechanism ─────────────────────────────────
@dataclass(frozen=True)
class DiscoveryCounterfactual:
    """When would usual care have found this, and what changes in between?

    Times are expected-time-to-discovery in years, not calendar ages: the
    model does not require a date of birth and most evidence is expressed as
    a delay rather than an age.
    """

    pathway_id: str
    genomic_discovery_time: Quantity = field(
        default_factory=lambda: modeled(0.0, "available at sequencing"))
    usual_care_discovery_time: Quantity = field(
        default_factory=lambda: unsupported(
            "no usual-care discovery model for this pathway"))
    genomic_detection_probability: Quantity = field(
        default_factory=lambda: unsupported("not established"))
    usual_care_detection_probability: Quantity = field(
        default_factory=lambda: unsupported("not established"))
    usual_care_trigger: str = ""
    """What would eventually prompt discovery -- symptoms, routine bloods,
    family history, an event. Naming it is what makes the estimate auditable."""
    genomic_trigger: str = "genome sequenced"
    action_enabled_during_lead_time: str = ""
    """The decision that becomes possible in T1 -> T2. If this is empty, the
    lead time creates no value however long it is."""
    evidence: str = ""
    uncertainty: str = ""
    provenance: str = ""

    @property
    def expected_lead_time(self) -> Quantity:
        """Years gained. UNSUPPORTED unless both times are established."""
        g, u = self.genomic_discovery_time, self.usual_care_discovery_time
        if not (g.established and u.established):
            return unsupported(
                "lead time requires both a genomic and a usual-care "
                "discovery time; at least one is not established")
        return modeled(max(0.0, u.value - g.value),
                        provenance=self.provenance)

    @property
    def creates_opportunity(self) -> bool:
        """Lead time alone is not value -- something must be actionable."""
        lt = self.expected_lead_time
        return bool(lt.established and lt.value > 0
                    and self.action_enabled_during_lead_time.strip())

    def as_dict(self) -> dict:
        return {
            "pathway_id": self.pathway_id,
            "genomic_discovery_time": self.genomic_discovery_time.as_dict(),
            "usual_care_discovery_time": self.usual_care_discovery_time.as_dict(),
            "genomic_detection_probability":
                self.genomic_detection_probability.as_dict(),
            "usual_care_detection_probability":
                self.usual_care_detection_probability.as_dict(),
            "expected_lead_time": self.expected_lead_time.as_dict(),
            "usual_care_trigger": self.usual_care_trigger,
            "genomic_trigger": self.genomic_trigger,
            "action_enabled_during_lead_time":
                self.action_enabled_during_lead_time,
            "creates_opportunity": self.creates_opportunity,
            "evidence": self.evidence, "uncertainty": self.uncertainty,
            "provenance": self.provenance,
        }


# ── attribution: management value vs genomic incremental value ───────────
@dataclass(frozen=True)
class Attribution:
    """Splits the value of acting from the value of knowing early.

    Treating a condition may be worth $50,000. If usual care would have found
    it anyway within months, the genome's contribution is a fraction of that.
    Reporting the $50,000 as genomic value is the single largest overstatement
    available to this product.
    """

    #: ATTRIBUTION MODEL v1 — SIMPLIFIED, and the limitation is structural.
    #:
    #: v1 attributes on DETECTION PROBABILITY ALONE:
    #:
    #:     genomic_incremental = management_nmb x p_genomic x (1 - p_usual)
    #:
    #: `expected_lead_time` is computed, carried and reported, but it does
    #: NOT enter this formula. Two pathways with identical detection
    #: probabilities and lead times of six months and fifteen years currently
    #: receive the same attribution, which is wrong: the value of knowing
    #: early is mostly a function of what accrues during the interval.
    #:
    #: A complete model (v2) needs, at minimum:
    #:     - WHEN usual care detects, not only whether
    #:     - whether treatment remains equally effective when started later
    #:     - event risk during the lead-time interval
    #:     - irreversible morbidity accumulated before detection
    #:     - the survival consequence of delayed treatment start
    #:
    #: The timing fields are deliberately present and populated so v2 can be
    #: built without re-plumbing. Until then every figure this produces is a
    #: DETECTION-DIFFERENTIAL estimate and must be labeled as one.
    MODEL_VERSION = "v1-detection-differential"

    pathway_id: str
    management_nmb: Quantity = field(default_factory=lambda: unsupported(
        "no management value modeled"))
    counterfactual: DiscoveryCounterfactual | None = None
    method: str = ""
    uncertainty: str = ""
    provenance: str = ""

    @property
    def counterfactual_is_sourced(self) -> bool:
        c = self.counterfactual
        return bool(c and c.usual_care_detection_probability.established
                    and c.usual_care_discovery_time.established)

    @property
    def genomic_incremental_nmb(self) -> Quantity:
        """NEVER the total, never zero-by-default.

        Unsourced counterfactual -> UNSUPPORTED. Falling back to the total
        management value would assert that usual care never finds anything,
        which is false for almost every condition worth modeling.
        """
        if not self.management_nmb.established:
            return unsupported("management value is not established, so no "
                               "share of it can be attributed")
        if not self.counterfactual_is_sourced:
            return unsupported(
                "no sourced usual-care discovery counterfactual; the genomic "
                "share of management value cannot be established. Reporting "
                "the total here would assert that usual care never detects "
                "this condition.")
        c = self.counterfactual
        if not c.creates_opportunity:
            return modeled(0.0, provenance=(
                "lead time creates no actionable decision, so earlier "
                "knowledge changes nothing"))
        p_usual = c.usual_care_detection_probability.value
        p_gen = c.genomic_detection_probability.value \
            if c.genomic_detection_probability.established else 1.0
        # The share of management value attributable to knowing early is the
        # probability that genomic detection happens AND usual care would not
        # have delivered the same decision in time.
        share = max(0.0, p_gen * (1.0 - p_usual))
        lt = c.expected_lead_time
        lt_note = (f"lead time {lt.value:g}y NOT used in v1"
                   if lt.established else "lead time unresolved")
        return modeled(self.management_nmb.value * share,
                        provenance=(f"{self.MODEL_VERSION}; "
                                    f"p_genomic={p_gen}, p_usual={p_usual}; "
                                    f"{lt_note}"))

    def as_dict(self) -> dict:
        return {"pathway_id": self.pathway_id,
                "management_nmb": self.management_nmb.as_dict(),
                "genomic_incremental_nmb":
                    self.genomic_incremental_nmb.as_dict(),
                "counterfactual_is_sourced": self.counterfactual_is_sourced,
                "counterfactual": (self.counterfactual.as_dict()
                                   if self.counterfactual else None),
                "method": self.method,
                "attribution_model_version": self.MODEL_VERSION,
                "lead_time_used_in_attribution": False,
                "uncertainty": self.uncertainty,
                "provenance": self.provenance}
