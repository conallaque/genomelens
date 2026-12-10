# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Linked-evidence value of a pharmacogenomic decision (2026-10-01).

When no study reports the value of a test-guided decision, HTA practice
builds it from its parts. This module is that arithmetic, written once:

    averted = risk x E
    dQALY   = averted x qaly_per_event - switch_harm_qaly
    dCost   = switch_cost - averted x event_cost x cost_fraction
    value   = dQALY x wtp - dCost          (per carrier, per start)

`risk` is the event probability per carrier per start that the decision
acts on, and E is the share of it the alternative removes.

TIER (project policy, 2026-10-01). An AVOID_DRUG decision may take E = 1 in
the evidence tier: not giving the drug removes the harm the genotype
confers on that drug, provided `risk` is that genotype-attributable risk.
A DOSE_CHANGE decision reaches the evidence tier only with a measured E.
Either way every component must be sourced, and the alternative's own cost
and harm still count. Headroom (E = 1) and the threshold E (the share at
which the value is zero) are research outputs and never enter a total.

THE ALTERNATIVE IS NOT AUTOMATICALLY SAFER, and an avoid-the-drug row that
forgets this books a harm as a benefit. CYP2C9 and the NSAIDs is the case
that forces the point: celecoxib sits in the LOWEST gastrointestinal-risk
band, so moving a poor metabolizer off it onto naproxen or ibuprofen raises
their bleeding risk. A complete-avoidance decision must therefore state the
alternative's own harm -- `switch_harm_qaly` -- even when that harm is zero,
and a sourced zero is a different claim from an omission.

v1 built three decisions this way by hand -- clopidogrel after stroke,
carbamazepine with HLA-B*15:02, malignant hyperthermia -- and the tests
require this module to reproduce them exactly.
"""
from __future__ import annotations

from dataclasses import dataclass

from econ.parameters import params as ep

AVOID_DRUG = "avoid_drug"
DOSE_CHANGE = "dose_change"
KINDS = (AVOID_DRUG, DOSE_CHANGE)

MEASURED = "measured"
AVOIDANCE = "avoidance"
ASSUMED = "assumed"
UNKNOWN = "unknown"
EFFECT_BASES = (MEASURED, AVOIDANCE, ASSUMED, UNKNOWN)

SOURCED_CHECKS = ("claude", "agent", "engine")


def _wtp() -> float:
    """The engine's value of a QALY, from the parameter registry."""
    return float(ep.value("wtp_per_qaly"))


@dataclass(frozen=True)
class Component:
    """One input with its source. An empty source means assumed."""

    name: str
    value: float
    source: str = ""
    check: str = "assumed"

    @property
    def sourced(self) -> bool:
        return bool(self.source) and self.check in SOURCED_CHECKS


@dataclass(frozen=True)
class LinkedDecision:
    key: str
    kind: str
    risk: Component
    effect_basis: str
    qaly_per_event: Component
    effect: Component | None = None
    event_cost_usd: Component | None = None
    cost_fraction: Component | None = None
    switch_cost_usd: Component | None = None
    switch_harm_qaly: Component | None = None
    price_year: int | None = None

    def __post_init__(self):
        if self.kind not in KINDS:
            raise ValueError(f"{self.key}: kind {self.kind!r} not in {KINDS}")
        if self.effect_basis not in EFFECT_BASES:
            raise ValueError(f"{self.key}: effect basis {self.effect_basis!r}")
        if self.effect_basis == AVOIDANCE and self.kind != AVOID_DRUG:
            raise ValueError(f"{self.key}: complete avoidance is only "
                             f"available to an avoid-the-drug decision")
        if self.effect_basis in (MEASURED, ASSUMED) and self.effect is None:
            raise ValueError(f"{self.key}: a {self.effect_basis} effect needs "
                             f"its value")
        # The alternative's own harm is stated, never left out: see the
        # NSAID case in the module docstring. A sourced zero is a claim.
        if self.effect_basis == AVOIDANCE and self.switch_harm_qaly is None:
            raise ValueError(f"{self.key}: complete avoidance must state the "
                             f"alternative's own harm, even if it is zero")

    def components(self) -> tuple[Component, ...]:
        return tuple(c for c in (self.risk, self.effect, self.qaly_per_event,
                                 self.event_cost_usd, self.cost_fraction,
                                 self.switch_cost_usd, self.switch_harm_qaly)
                     if c is not None)


def _v(c: Component | None, default: float = 0.0) -> float:
    return default if c is None else float(c.value)


def _at(d: LinkedDecision, e: float) -> tuple[float, float, float]:
    averted = _v(d.risk) * e
    dq = averted * _v(d.qaly_per_event) - _v(d.switch_harm_qaly)
    dc = (_v(d.switch_cost_usd)
          - averted * _v(d.event_cost_usd) * _v(d.cost_fraction, 1.0))
    return dq, dc, dq * _wtp() - dc


def evaluate(d: LinkedDecision) -> dict:
    """Value at E where E is known, plus headroom and the threshold E."""
    e = {MEASURED: _v(d.effect), AVOIDANCE: 1.0, ASSUMED: _v(d.effect),
         UNKNOWN: None}[d.effect_basis]
    gaps = tuple(c.name for c in d.components() if not c.sourced)
    out = {"key": d.key, "kind": d.kind, "effect_basis": d.effect_basis,
           "effect": e, "gaps": gaps, "price_year": d.price_year,
           "dqaly": None, "dcost_usd": None, "value_usd": None, "tier": None}
    if e is not None:
        dq, dc, v = _at(d, e)
        evidence = (not gaps and (d.effect_basis == MEASURED
                                  or d.effect_basis == AVOIDANCE))
        out.update(dqaly=dq, dcost_usd=dc, value_usd=v,
                   tier="evidence" if evidence else "research")
    # headroom and threshold: what the decision could be worth, and the
    # share of the risk the switch must remove for it to pay. Research only.
    per_unit = (_v(d.risk) * (_v(d.qaly_per_event) * _wtp()
                              + _v(d.event_cost_usd) * _v(d.cost_fraction, 1.0)))
    out["headroom_usd"] = _at(d, 1.0)[2]
    cost_of_switch = _v(d.switch_cost_usd) + _v(d.switch_harm_qaly) * _wtp()
    out["threshold_effect"] = (cost_of_switch / per_unit) if per_unit > 0 else None
    return out
