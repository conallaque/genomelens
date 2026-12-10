# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The DPYD composed treatment-related mortality, for a genome with a DPYD decreased-function result.

Layer: L2 economics. Phase 9 family B0. `econ/lifetime/composed_mortality.py` registers one composed mortality effect: deaths
averted per DPYD carrier given a fluoropyrimidine at a genotype-guided reduced dose, the product of a MEASURED case fatality
(Sharma 2021, with its interval) and an ASSUMED dose-reduction effect that no concurrent comparison has observed. The module's rule
is that a composed effect may execute and may never headline, so the row shows the product with both components and their
evidence beside it, and no interval for the product (one component has none, so the product cannot be sampled).

The row is typed as a lifetime result (`econ.lifetime.outputs.LifeYearsResult`, composed mortality state) with NO life-year
number: no sourced conversion of an averted death into life-years is registered for this pathway, and an empty result is not a
zero. Its validation status is a scenario, so `headline_only` refuses it by construction, and the registry checks that it does.

Applicability is production's own reading: the row applies when the engine priced a DPYD dosing decision (`dpyd` or
`dpyd_breast`) for this genome. It is conditional on a fluoropyrimidine being given, and it never reaches the main report: it is
a probability, not an economic value.
"""
from __future__ import annotations

from collections.abc import Mapping
from typing import Any

from econ.adapters.facts import RunFacts
from econ.adapters.rows import (
    CONDITIONAL,
    PROBABILITY,
    Adapter,
    Applicability,
    Budget,
    Detail,
    ResearchRow,
    grade,
)

KEY = "lifetime.dpyd_composed_mortality"
SOURCE = "econ.lifetime.composed_mortality"
MODULES = ("econ.lifetime.composed_mortality", "econ.lifetime.outputs", "econ.lifecourse.status")
PRODUCTION_DECISIONS = ("dpyd", "dpyd_breast")


def _production_rows(mt: Mapping[str, Any]) -> list[dict]:
    out = []
    for lst in ("decisions", "conditional", "alternatives", "held_values"):
        for r in mt.get(lst) or ():
            key = str((r or {}).get("decision_base") or (r or {}).get("decision") or "")
            if isinstance(r, dict) and key.removesuffix("_after_10y") in PRODUCTION_DECISIONS:
                out.append(r)
    return out


def _applies(facts: RunFacts) -> Applicability:
    if _production_rows(facts.modeled_total):
        return Applicability(True)
    return Applicability(False, "this genome has no DPYD decreased-function result: the engine priced no fluoropyrimidine (DPYD) "
                                "dosing decision for it")


def _component(c: Any) -> Detail:
    ci = f"; 95% interval {c.ci_low:g} to {c.ci_high:g}" if c.has_interval else "; no interval"
    note = f" {c.note}" if c.note else ""
    return Detail(c.name.replace("_", " "), f"{c.value:g} ({c.evidence.value.lower()}; {c.unit}){ci}. Source: {c.source}.{note}")


def _typed(e: Any) -> Any:
    """The effect as a typed lifetime result with no life-year number (a composed effect may run and may never headline)."""
    from econ.lifetime.outputs import LifeYearsResult, Perspective, Provenance, ValidationStatus
    from econ.parameters.params import value
    from econ.research.mortality_semantics import MortalityEffectState
    return LifeYearsResult(
        counterfactual_id="dpyd_fluoropyrimidine_composed_mortality", perspective=Perspective.HEALTHCARE_PAYER,
        time_horizon="one fluoropyrimidine course", discount_rate=value("discount_rate"),
        validation_status=ValidationStatus.VALIDATED_SCENARIO,
        provenance=Provenance(effect_sources=tuple(c.source for c in e.components)),
        delta_undiscounted=None, delta_discounted=None,
        mortality_effect_state=MortalityEffectState.MORTALITY_EFFECT_COMPOSED,
        notes=("life-years not modeled: no sourced conversion of an averted treatment-related death to life-years is registered",),
        intervention_id="dpyd_genotype_guided_dosing", clinical_outcome_id="fluoropyrimidine_treatment_related_death")


def _figures(texts: list[str]) -> tuple[float, ...]:
    """Every money, QALY or percentage figure these texts print (`econ.lifecourse.claims`), so the row records what it shows."""
    from econ.lifecourse.claims import extract_figures
    out = []
    for f in extract_figures("\n".join(texts)):
        digits = "".join(ch for ch in f["text"] if ch.isdigit() or ch == ".").strip(".")
        if digits:
            out.append(float(digits))
    return tuple(out)


def _compute(_facts: RunFacts, _budget: Budget) -> list[ResearchRow]:
    from econ.lifetime import composed_mortality as cm
    e = cm.DPYD_TREATMENT_RELATED_DEATH
    comps = [_component(c) for c in e.components]
    assumed = ", ".join(c.name.replace("_", " ") for c in e.assumption_components)
    equation = " x ".join(f"{c.value:g}" for c in e.components)
    caveat = (f"Composed, not measured: one component ({assumed}) is an assumption, so the product caps at a scenario and, by "
              "the module's rule, may never headline. Conditional on a fluoropyrimidine being given; the engine prices the DPYD "
              "dosing decision itself in section B of the economics.")
    life = Detail("Life-years", "not modeled: no sourced conversion of an averted treatment-related death to life-years is "
                                "registered for this pathway, so the life-year result is empty, not zero")
    g = grade(KEY)
    texts = [caveat, *(d.text for d in comps), life.text]
    return [ResearchRow(
        adapter=KEY, source_module=SOURCE, model_key="lifetime:dpyd_composed_mortality",
        label="DPYD carrier: treatment-related deaths averted if a fluoropyrimidine is given (composed)", genes=("DPYD",),
        quantity=PROBABILITY, status=CONDITIONAL, value=round(e.point_estimate, 6),
        units="treatment-related deaths averted per DPYD carrier given a fluoropyrimidine at a genotype-guided reduced dose",
        interval_kind="none: the dose-reduction component has no interval, so the product cannot be sampled",
        caveat=caveat, basis=f"{e.equation.replace('_', ' ')}: {equation} = {e.point_estimate:.4g}",
        sources=("PMID 34506675", "PMID 41902937"), model_grade=g["line"], model_grade_level=g["level"], main_report=False,
        modules=MODULES, modules_used=MODULES, details=(*comps, life),
        display=(("value", f"{e.point_estimate:.4g} per carrier given a fluoropyrimidine"),),
        figures=(round(e.point_estimate, 6), *_figures(texts)), lifetime_result=_typed(e))]


ADAPTERS = (
    Adapter(key=KEY, tier="research", title="DPYD composed treatment-related mortality", modules=MODULES, applies=_applies,
            compute=_compute),
)
