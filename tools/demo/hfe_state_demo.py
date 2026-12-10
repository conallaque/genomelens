#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Core-thesis demo: one genome, four bloodwork states, four different values.

SYNTHETIC DATA ONLY. No personal bloodwork is read.

The point is not the dollar figures. It is that the genotype is IDENTICAL in
all four rows and the economic conclusion is not, because the clinical state
is not. That is the GenomeLens thesis in one table:

    genomic risk only  !=  early biological expression  !=  established disease

and the value of knowing early collapses as usual care closes the gap.

These four states are MUTUALLY EXCLUSIVE states of one pathway, not four
benefits. They share one benefit id, one beneficiary and one pathway owner;
a longitudinal model would move between them, never sum them.

Usage:  python3 tools/hfe_state_demo.py [--json]
"""
from __future__ import annotations
# Restructure Phase 6: `tools.hfe_state_demo` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.hfe_state_demo"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "hfe_state_demo", _sys.modules[__name__])

import json
import sys

sys.path.insert(0, ".")

from core.clinical_measurement import MeasurementSet, measurement_from_lab_value
from core.clinical_state_context import (ClinicalStateContext, Diagnosis,
                                         DiagnosisStatus, TemporalContext)
from econ.methods.expression_state import (HFE_SPEC, ExpressionState,
                                   resolve_expression)
from econ.research.value_of_knowing_earlier import (Attribution, DiscoveryCounterfactual,
                                           HealthEffect, modeled,
                                           not_applicable, refused,
                                           unsupported)

# ── the four contexts, differing in LABS ALONE ──────────────────────────
# This is the part that used to be missing. The four states below were four
# hand-written strings; nothing read a measurement, so the demo could claim
# behavior the engine did not have and no production path could reach it.
# Now each state is RESOLVED from a `ClinicalStateContext` by the same
# `resolve_expression` production would call, and the contexts differ in
# exactly one field. Identical genotype, identical age, identical sex.

ANALYSIS_DATE = "2026-09-11"
DRAWN_ON = "2026-06-01"


def _person(**changes) -> ClinicalStateContext:
    """One synthetic 48-year-old male C282Y homozygote. SYNTHETIC ONLY."""
    base = ClinicalStateContext(
        sample_id="SYNTHETIC-HFE-DEMO", age_years=48.0, sex="M",
        genomic_findings=(GENOTYPE_FINDING,),
        temporal=TemporalContext(analysis_date=ANALYSIS_DATE),
        is_scenario=True,
        context_source="synthetic demonstration bundle — not a real person")
    return base.with_modality(**changes) if changes else base


def _iron(**markers) -> MeasurementSet:
    return MeasurementSet(
        tuple(measurement_from_lab_value(k, v, timestamp=DRAWN_ON)
              for k, v in markers.items()), sex="M")


GENOTYPE_FINDING = "HFE C282Y/C282Y (rs1800562 A/A)"

CONTEXTS = {
    "A": _person(),
    "B": _person(labs=_iron(ferritin=120.0, transferrin_sat=28.0)),
    "C": _person(labs=_iron(ferritin=920.0, transferrin_sat=71.0)),
    "D": _person(labs=_iron(ferritin=210.0, transferrin_sat=33.0),
                 diagnoses=(Diagnosis("hepatic cirrhosis",
                                      DiagnosisStatus.ACTIVE,
                                      source="synthetic demo"),)),
}

RESOLUTIONS = {k: resolve_expression(HFE_SPEC, v) for k, v in CONTEXTS.items()}

# Canonical spelling, matching `econ/hfe_iron_pathways.py::BENEFIT_ID`. This
# demo previously carried `benefit:hfe:iron_overload` -- a SECOND id for the
# same clinical action. Dedup throughout this repo is exact string equality on
# a tuple containing the benefit id, so two spellings share no bucket and both
# survive: precisely the failure mode `econ/cross_modal.py` documents, where
# one HFE homozygote booked $1,560 twice because the carrier table and the
# interaction table spelled the same genotype differently.
BENEFIT_ID = "benefit:hfe_hh1_management"
BENEFICIARY = "individual"
PATHWAY_OWNER = "metabolic"
GENOTYPE = HFE_SPEC.genotype_label

# Management value of treating iron overload once identified. One number,
# shared by every state: what differs between states is how much of it is
# attributable to having known early. Registry-tier placeholder -- this demo
# exists to exercise the architecture, not to publish a figure.
MANAGEMENT_NMB = 18_000.0
MANAGEMENT_PROVENANCE = "SYNTHETIC demo value — NOT a published estimate"


def _labs_of(key: str) -> str:
    """Describe the iron studies from the RESOLUTION, never from a literal.

    A hand-written "TSAT normal, ferritin normal" beside a context that
    happens to hold different numbers is a demo that lies, and it lies in the
    direction of whatever the author expected. Deriving the string means the
    two cannot disagree.
    """
    r = RESOLUTIONS[key]
    if not r.markers_measured:
        return "none drawn"
    parts = [f"{m} {'ELEVATED' if m in r.markers_abnormal else 'normal'}"
             for m in r.markers_measured]
    if r.markers_missing:
        parts.append(f"{', '.join(r.markers_missing)} not measured")
    return "; ".join(parts)


def _state_a():
    """Genotype known, no iron studies. The information-value case."""
    cf = DiscoveryCounterfactual(
        pathway_id="hfe:A:genotype_only",
        usual_care_discovery_time=unsupported(
            "without iron studies there is no basis for when usual care "
            "would notice; ferritin is not a routine test"),
        usual_care_detection_probability=unsupported("not established"),
        genomic_detection_probability=modeled(1.0, "C282Y directly typed"),
        usual_care_trigger="incidental ferritin, or symptoms decades later",
        action_enabled_during_lead_time="order iron studies (TSAT, ferritin)",
        evidence="genotype only", uncertainty="wide")
    return dict(
        state="A — genetically at risk, expression unresolved",
        labs=_labs_of("A"),
        clinical_state=RESOLUTIONS["A"].state.value,
        usual_care="may never be investigated without a prompt",
        decision="order iron studies to resolve expression",
        health=HealthEffect(
            incremental_life_years=unsupported(
                "no survival model applies before expression is known"),
            total_incremental_qalys=unsupported(
                "no utility model applies before expression is known")),
        attribution=Attribution(
            pathway_id="hfe:A:genotype_only",
            management_nmb=unsupported(
                "nothing to manage yet; the actionable item is a test, not a "
                "treatment"),
            counterfactual=cf,
            method="value-of-information, not treatment value"),
        note="The value here is INFORMATION value — resolving expression — "
             "not treatment value. Pricing this as treatment would be the "
             "classic genotype-to-dollars error.")


def _state_b():
    """Normal iron studies. Not currently expressing."""
    cf = DiscoveryCounterfactual(
        pathway_id="hfe:B:not_expressing",
        genomic_discovery_time=modeled(0.0, "available now"),
        usual_care_discovery_time=modeled(
            10.0, "expression, if it develops, typically becomes apparent "
                  "on routine bloods over a decade (demo assumption)"),
        usual_care_detection_probability=modeled(
            0.60, "demo assumption: most eventual expression is caught"),
        genomic_detection_probability=modeled(1.0, "directly typed"),
        usual_care_trigger="routine bloods showing rising ferritin",
        action_enabled_during_lead_time="periodic iron monitoring so that "
                                        "expression is caught at onset",
        evidence="normal TSAT and ferritin", uncertainty="moderate")
    return dict(
        state="B — not currently expressing",
        labs=_labs_of("B"),
        clinical_state=RESOLUTIONS["B"].state.value,
        usual_care="no action; may detect later if ferritin rises",
        decision="scheduled monitoring rather than treatment",
        health=HealthEffect(
            incremental_life_years=unsupported(
                "no survival effect from monitoring alone"),
            total_incremental_qalys=unsupported(
                "monitoring utility effect not modeled for this demo")),
        attribution=Attribution(
            pathway_id="hfe:B:not_expressing",
            management_nmb=unsupported(
                "no treatment is indicated in this state"),
            counterfactual=cf,
            method="future option value"),
        note="Future option value, not current value. The genome buys a "
             "monitoring schedule, not a treatment.")


def _state_c():
    """Biochemical expression. The active intervention case."""
    cf = DiscoveryCounterfactual(
        pathway_id="hfe:C:biochemical",
        genomic_discovery_time=modeled(0.0, "available now"),
        usual_care_discovery_time=modeled(
            7.0, "demo assumption: biochemical overload is commonly found "
                 "years after onset, often incidentally"),
        usual_care_detection_probability=modeled(
            0.45, "demo assumption: under half are found before symptoms"),
        genomic_detection_probability=modeled(1.0, "genotype + labs"),
        usual_care_trigger="incidental abnormal LFTs, fatigue workup",
        action_enabled_during_lead_time="start therapeutic phlebotomy before "
                                        "organ deposition",
        evidence="elevated TSAT and ferritin with a high-risk genotype",
        uncertainty="moderate")
    return dict(
        state="C — biochemical expression",
        labs=_labs_of("C"),
        clinical_state=RESOLUTIONS["C"].state.value,
        usual_care="often found years later, incidentally",
        decision="therapeutic phlebotomy now",
        health=HealthEffect(
            incremental_life_years=unsupported(
                "pathway-specific survival model not yet promoted "
                "(see the run-level Markov cross-check)"),
            total_incremental_qalys=modeled(
                0.12, "SYNTHETIC placeholder for avoided symptomatic years"),
            horizon_years=30.0, discount_rate=0.03,
            basis="utility_only; decomposition not available",
            synthetic=True),
        attribution=Attribution(
            pathway_id="hfe:C:biochemical",
            management_nmb=modeled(MANAGEMENT_NMB, MANAGEMENT_PROVENANCE),
            counterfactual=cf,
            method="detection-differential"),
        note="This is where knowing early is worth the most: treatment is "
             "indicated, it is cheap, and usual care is slow.")


def _state_d():
    """Organ involvement. Later, and worth less to have known early."""
    cf = DiscoveryCounterfactual(
        pathway_id="hfe:D:organ_involvement",
        genomic_discovery_time=modeled(0.0, "available now"),
        usual_care_discovery_time=modeled(
            0.5, "organ findings prompt investigation quickly"),
        usual_care_detection_probability=modeled(
            0.90, "demo assumption: symptomatic organ disease is investigated"),
        genomic_detection_probability=modeled(1.0, "genotype + labs + organ"),
        usual_care_trigger="hepatic or cardiac presentation",
        action_enabled_during_lead_time="marginally earlier phlebotomy and "
                                        "hepatology referral",
        evidence="biochemical expression plus organ-marker abnormality",
        uncertainty="wide")
    return dict(
        state="D — possible organ involvement",
        labs=_labs_of("D"),
        clinical_state=RESOLUTIONS["D"].state.value,
        usual_care="investigated promptly once symptomatic",
        decision="urgent phlebotomy and specialist referral",
        health=HealthEffect(
            incremental_life_years=unsupported(
                "survival benefit depends on damage already accrued; not "
                "modeled"),
            total_incremental_qalys=refused(
                "organ-involvement utility requires staging this demo does "
                "not have"),
            basis="refused"),
        attribution=Attribution(
            pathway_id="hfe:D:organ_involvement",
            management_nmb=modeled(MANAGEMENT_NMB, MANAGEMENT_PROVENANCE),
            counterfactual=cf,
            method="detection-differential"),
        note="THE COUNTER-INTUITIVE ROW. The disease is most severe here, "
             "and the value of the GENOME is lowest — usual care finds "
             "symptomatic organ disease anyway. Severity is not genomic "
             "value.")


STATES = [_state_a(), _state_b(), _state_c(), _state_d()]


def _q(q):
    if q is None:
        return "—"
    if q.established:
        return f"{q.value:,.4g}"
    return f"[{q.status}]"


def render_table() -> str:
    out = []
    out.append("=" * 78)
    out.append("GENOMELENS CORE THESIS — ONE GENOME, FOUR BLOODWORK STATES")
    out.append("=" * 78)
    out.append(f"  genotype (constant): {GENOTYPE}")
    out.append(f"  benefit id:          {BENEFIT_ID}   (ONE id, four states)")
    out.append(f"  beneficiary:         {BENEFICIARY}")
    out.append("  states are MUTUALLY EXCLUSIVE — never summed")
    out.append("  SYNTHETIC DATA. Dollar figures are registry placeholders.")
    out.append("")
    for s in STATES:
        a, h, cf = s["attribution"], s["health"], s["attribution"].counterfactual
        out.append("-" * 78)
        out.append(f"{s['state']}")
        out.append(f"  labs                     {s['labs']}")
        out.append(f"  canonical clinical state {s['clinical_state']}")
        out.append(f"  usual care would         {s['usual_care']}")
        out.append(f"  decision enabled         {s['decision']}")
        out.append(f"  usual-care discovery     "
                   f"{_q(cf.usual_care_discovery_time)} y   "
                   f"p={_q(cf.usual_care_detection_probability)}")
        out.append(f"  expected lead time       {_q(cf.expected_lead_time)} y")
        out.append(f"  creates opportunity      {cf.creates_opportunity}")
        out.append(f"  ΔLY                      "
                   f"{_q(h.incremental_life_years)}")
        out.append(f"  ΔQALY                    {_q(h.total_incremental_qalys)}")
        out.append(f"  management NMB           {_q(a.management_nmb)}")
        out.append(f"  GENOMIC INCREMENTAL NMB  "
                   f"{_q(a.genomic_incremental_nmb)}")
        if not a.genomic_incremental_nmb.established:
            out.append(f"     why unresolved        "
                       f"{a.genomic_incremental_nmb.reason[:60]}")
        out.append(f"  note                     {s['note']}")
    out.append("-" * 78)
    out.append("READ THE C→D ROW PAIR. Severity rises; genomic value FALLS,")
    out.append("because usual care closes the discovery gap. Detection is not")
    out.append("value — detection that changes a decision in time is value.")
    out.append("=" * 78)
    return "\n".join(out)


def as_json() -> dict:
    return {
        "demo": "hfe_genome_x_bloodwork",
        "synthetic": True,
        "genotype": GENOTYPE,
        "benefit_id": BENEFIT_ID,
        "beneficiary": BENEFICIARY,
        "pathway_owner": PATHWAY_OWNER,
        "states_are_mutually_exclusive": True,
        "additive": False,
        "states": [{
            "state": s["state"], "labs": s["labs"],
            "clinical_state": s["clinical_state"],
            "decision": s["decision"],
            "health_effect": s["health"].as_dict(),
            "attribution": s["attribution"].as_dict(),
            "note": s["note"],
        } for s in STATES],
    }


if __name__ == "__main__":
    if "--json" in sys.argv:
        print(json.dumps(as_json(), indent=2))
    else:
        print(render_table())


# The four states are positions on ONE ladder. If they ever stop sharing a
# benefit id, a longitudinal model could sum two of them.
assert {r.benefit_id for r in RESOLUTIONS.values()} == {BENEFIT_ID}, (
    "the four HFE states must share exactly one benefit id")
assert len({r.state for r in RESOLUTIONS.values()}) == 4, (
    "the four contexts must resolve to four DISTINCT states, or the demo "
    "is not demonstrating anything")
