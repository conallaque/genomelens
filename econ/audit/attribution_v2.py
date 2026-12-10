# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Attribution v2: the value of knowing earlier, computed from TIME.

WHY v2 EXISTS. v1 attributes on detection probability alone:

    genomic_incremental = management_nmb x p_genomic x (1 - p_usual)

Lead time is computed and displayed but never enters that arithmetic, so two
pathways with identical detection probabilities and lead times of six months
and fifteen years receive the same attribution. That is wrong in the exact
place the product thesis lives: the value of knowing early is mostly a
function of what accrues during the interval.

v2 replaces the scalar with two simulated trajectories:

    A  GENOMIC      discovery at T1, intervention from T1
    B  USUAL CARE   usual-care hazard until T2, intervention from T2
                    (and never, for the fraction usual care misses)

    ΔLY    = LY_A    - LY_B
    ΔQALY  = QALY_A  - QALY_B
    ΔCost  = Cost_A  - Cost_B
    NMB    = λ·ΔQALY - ΔCost

Lead time is never valued directly. It creates value only through the events
it changes, and if the intervention does nothing then a fifteen-year lead
produces ΔLY = 0 and the model says so.

DETECTION PROBABILITY AND DETECTION TIMING ARE SEPARATE INPUTS. A pathway
with p(detection)=0.90 can still be valuable if usual care detects very late;
a pathway with p=0.40 can be worth little if nothing is actionable before
symptoms. Collapsing them into one scalar was v1's defining limitation.

v1 IS NOT REPLACED. Both remain available so their answers can be compared.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.attribution_v2` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.attribution_v2"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "attribution_v2", _sys.modules[__name__])

import math
from dataclasses import dataclass, field

from econ.research.value_of_knowing_earlier import (HealthEffect, Quantity, modeled,
                                           unsupported)
from econ.parameters.params import value as _param_value

MODEL_VERSION = "v2-lead-time-attribution"

# ── how a usual-care discovery time is expressed ─────────────────────────
FIXED_TIME = "fixed_time"
EXPECTED_TIME = "expected_time"
HAZARD_BASED = "hazard_based"


@dataclass(frozen=True)
class InterventionEffect:
    """What starting treatment actually does. All optional and explicit.

    An intervention with no modeled effect yields no value however early it
    starts -- which is the correct answer for most incidental findings.
    """

    event_rate_ratio: float | None = None
    """Multiplier on the annual event hazard once treatment starts.
    0.7 = a 30% relative reduction. None = no modeled effect on events."""
    utility_while_treated: float | None = None
    utility_with_event: float | None = None
    utility_well: float | None = None
    annual_cost: float = 0.0
    """Cost of being on treatment, per year."""
    event_cost: float = 0.0
    """One-off cost when the event occurs."""
    mortality_after_event: float | None = None
    """Annual excess mortality once the event has occurred. This is the ONLY
    channel through which earlier treatment can produce a survival gain in
    this model: fewer events -> less excess mortality -> more life-years."""
    provenance: str = ""
    source_tier: str = "unresolved"


@dataclass(frozen=True)
class DiscoveryModel:
    """When, and whether, each route finds the condition."""

    genomic_discovery_time: float = 0.0
    usual_care_discovery_time: float | None = None
    usual_care_detection_probability: float | None = None
    genomic_detection_probability: float = 1.0
    timing_basis: str = EXPECTED_TIME
    provenance: str = ""

    @property
    def lead_time(self) -> float | None:
        if self.usual_care_discovery_time is None:
            return None
        return max(0.0, self.usual_care_discovery_time
                   - self.genomic_discovery_time)

    @property
    def complete(self) -> bool:
        return (self.usual_care_discovery_time is not None
                and self.usual_care_detection_probability is not None)


@dataclass(frozen=True)
class TrajectoryResult:
    life_years: float
    qalys: float
    cost: float
    events: float


def _simulate(*, horizon: float, discount: float, baseline_hazard: float,
              treat_from: float | None, eff: InterventionEffect,
              cycles_per_year: int = 1) -> TrajectoryResult:
    """One annual-cycle trajectory.

    Deliberately simple and legible: a three-state well / post-event / dead
    process with an annual cycle and a half-cycle correction. Anything more
    elaborate would imply precision the inputs do not carry.
    """
    u_well = eff.utility_well if eff.utility_well is not None else 1.0
    u_event = (eff.utility_with_event
               if eff.utility_with_event is not None else u_well)
    excess = eff.mortality_after_event or 0.0

    p_well, p_event, ly, qaly, cost, events = 1.0, 0.0, 0.0, 0.0, 0.0, 0.0
    n = int(round(horizon * cycles_per_year))
    dt = 1.0 / cycles_per_year
    for i in range(n):
        t = i * dt
        disc = 1.0 / ((1.0 + discount) ** t)
        on_treatment = treat_from is not None and t >= treat_from

        hz = baseline_hazard * dt
        if on_treatment and eff.event_rate_ratio is not None:
            hz *= eff.event_rate_ratio

        # half-cycle correction on occupancy
        alive = p_well + p_event
        half = 0.5 if i in (0, n - 1) else 1.0
        ly += alive * dt * disc * half
        qaly += (p_well * u_well + p_event * u_event) * dt * disc * half
        if on_treatment:
            cost += p_well * eff.annual_cost * dt * disc

        new_events = p_well * hz
        events += new_events
        cost += new_events * eff.event_cost * disc
        deaths = p_event * excess * dt
        p_well -= new_events
        p_event += new_events - deaths
    return TrajectoryResult(life_years=ly, qalys=qaly, cost=cost,
                            events=events)


@dataclass(frozen=True)
class AttributionV2:
    """Genomic incremental value from two simulated trajectories."""

    pathway_id: str
    discovery: DiscoveryModel
    effect: InterventionEffect
    baseline_event_hazard: float | None = None
    horizon_years: float = 30.0
    discount_rate: float = 0.03
    wtp_per_qaly: float = _param_value("wtp_per_qaly")
    synthetic: bool = True
    notes: str = ""
    _cache: dict = field(default_factory=dict, compare=False, repr=False)

    MODEL_VERSION = MODEL_VERSION

    # ── gating ──────────────────────────────────────────────────────────
    @property
    def computable(self) -> tuple[bool, str]:
        if self.baseline_event_hazard is None:
            return False, "no baseline event hazard for this pathway"
        if not self.discovery.complete:
            return False, ("usual-care discovery time and detection "
                           "probability are both required")
        if self.effect.event_rate_ratio is None:
            return False, ("no modeled intervention effect on the event "
                           "rate; earlier treatment would change nothing")
        return True, ""

    def _run(self) -> dict:
        if "r" in self._cache:
            return self._cache["r"]
        ok, why = self.computable
        if not ok:
            self._cache["r"] = {"ok": False, "why": why}
            return self._cache["r"]
        d, e = self.discovery, self.effect
        common = dict(horizon=self.horizon_years, discount=self.discount_rate,
                      baseline_hazard=self.baseline_event_hazard, eff=e)

        # A — genomic: treatment starts at discovery
        a = _simulate(treat_from=d.genomic_discovery_time, **common)

        # B — usual care: a detected arm starting at T2, and a never-detected
        # arm that is never treated. Weighted by detection probability.
        p = d.usual_care_detection_probability
        b_det = _simulate(treat_from=d.usual_care_discovery_time, **common)
        b_miss = _simulate(treat_from=None, **common)
        b = TrajectoryResult(
            life_years=p * b_det.life_years + (1 - p) * b_miss.life_years,
            qalys=p * b_det.qalys + (1 - p) * b_miss.qalys,
            cost=p * b_det.cost + (1 - p) * b_miss.cost,
            events=p * b_det.events + (1 - p) * b_miss.events)

        # genomic detection is not always certain either
        g = d.genomic_detection_probability
        a_eff = TrajectoryResult(
            life_years=g * a.life_years + (1 - g) * b.life_years,
            qalys=g * a.qalys + (1 - g) * b.qalys,
            cost=g * a.cost + (1 - g) * b.cost,
            events=g * a.events + (1 - g) * b.events)

        r = {"ok": True, "A": a_eff, "B": b,
             "d_ly": a_eff.life_years - b.life_years,
             "d_qaly": a_eff.qalys - b.qalys,
             "d_cost": a_eff.cost - b.cost,
             "d_events": a_eff.events - b.events}
        r["nmb"] = self.wtp_per_qaly * r["d_qaly"] - r["d_cost"]
        self._cache["r"] = r
        return r

    # ── outputs ─────────────────────────────────────────────────────────
    def _q(self, key: str, survival: bool = False) -> Quantity:
        r = self._run()
        if not r["ok"]:
            return unsupported(r["why"])
        lt = self.discovery.lead_time
        return modeled(r[key], provenance=(
            f"{MODEL_VERSION}; lead_time={lt:g}y, "
            f"p_usual={self.discovery.usual_care_detection_probability}, "
            f"horizon={self.horizon_years:g}y, "
            f"discount={self.discount_rate}"
            + ("; SYNTHETIC" if self.synthetic else "")))

    @property
    def incremental_life_years(self) -> Quantity:
        return self._q("d_ly", survival=True)

    @property
    def incremental_qalys(self) -> Quantity:
        return self._q("d_qaly")

    @property
    def incremental_cost(self) -> Quantity:
        return self._q("d_cost")

    @property
    def events_averted(self) -> Quantity:
        r = self._run()
        return (modeled(-r["d_events"]) if r["ok"]
                else unsupported(r["why"]))

    @property
    def genomic_incremental_nmb(self) -> Quantity:
        return self._q("nmb")

    def health_effect(self) -> HealthEffect:
        """ΔLY and ΔQALY as an auditable HealthEffect.

        Survival/morbidity decomposition is left UNSUPPORTED: this model
        produces a combined QALY difference and does not separate the two
        channels, and manufacturing a split would be exactly the invention
        the HealthEffect contract forbids.
        """
        ly, q = self.incremental_life_years, self.incremental_qalys
        if not (ly.established or q.established):
            return HealthEffect()
        return HealthEffect(
            incremental_life_years=ly, total_incremental_qalys=q,
            horizon_years=self.horizon_years,
            discount_rate=self.discount_rate,
            basis=MODEL_VERSION, synthetic=self.synthetic)

    def as_dict(self) -> dict:
        lt = self.discovery.lead_time
        return {
            "pathway_id": self.pathway_id,
            "attribution_model_version": MODEL_VERSION,
            "lead_time_used_in_attribution": True,
            "lead_time_years": lt,
            "usual_care_detection_probability":
                self.discovery.usual_care_detection_probability,
            "timing_basis": self.discovery.timing_basis,
            "incremental_life_years": self.incremental_life_years.as_dict(),
            "incremental_qalys": self.incremental_qalys.as_dict(),
            "incremental_cost": self.incremental_cost.as_dict(),
            "events_averted": self.events_averted.as_dict(),
            "genomic_incremental_nmb": self.genomic_incremental_nmb.as_dict(),
            "horizon_years": self.horizon_years,
            "discount_rate": self.discount_rate,
            "synthetic": self.synthetic,
            "intervention_provenance": self.effect.provenance,
            "intervention_source_tier": self.effect.source_tier,
            "notes": self.notes,
        }
