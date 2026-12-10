# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Stage 17 of 29: per-finding health economics.

Layer: L4 orchestration. The stage body is unchanged from the single-function pipeline; see `pipeline/__init__.py` for the run order."""
from __future__ import annotations

from typing import TYPE_CHECKING

from pipeline.common import (
    _resolve_ancestry, analyze_health_economics, log,
)
from pipeline.context import RunContext

if TYPE_CHECKING:
    from econ.contracts import EconomicsResult


def economics_rows(economics_result: EconomicsResult | None) -> list:
    """The per-finding rows of `econ.contracts.EconomicsResult` (key `findings_with_economics`).

    The consistency gate below reads these. It once read a key named "findings", which the producer never writes, so
    the gate always saw no rows and could not catch an economics row that monetizes APOE against the report.
    """
    return list((economics_result or {}).get("findings_with_economics") or [])


def _ancestry_for_economics(ancestry_result):
    """The person's ancestry for a value that is stratified by it, observed only when the call was made and names one population.

    A suppressed call (a marker panel, a shallow input) and an ambiguous one (the top two populations within 0.15) establish no stratum, so they are returned as unknown rather
    than as the label of the larger share; a call the ancestry module did not make at all falls to `_resolve_ancestry`'s model default, which the economics refuses to use."""
    from core.person_attribute import unknown

    res = ancestry_result if hasattr(ancestry_result, "get") else {}
    if res.get("ancestry_call_suppressed"):
        return unknown("ancestry", "the ancestry call was suppressed for this input, so no stratum is established")
    if res.get("ambiguous"):
        return unknown("ancestry", "the ancestry call is ambiguous between two populations, so no single stratum is established")
    return _resolve_ancestry(ancestry_result)


def run(ctx: RunContext):
    """Stage 17 of 29: per-finding health economics.

    Reads: addiction_genetics_result, ancestry_result, apoe_state, bloodwork_result, carrier_result, clinical_variants_result, detox_result, economics_result, expanded_pgs_result, family_planning_result, gut_health_result, hla_result, immunogenetics_result, interactions_result, metal_oxidative_result, mr_result, neurochemistry_result, phewas_result, qc_result, snps_df, tier1_summary, top_drugs_result, urologic_result, wellness_result.
    Writes: economics_result.
    """
    args = ctx.args
    if "addiction_genetics_result" in ctx:
        addiction_genetics_result = ctx.addiction_genetics_result
    if "ancestry_result" in ctx:
        ancestry_result = ctx.ancestry_result
    if "apoe_state" in ctx:
        apoe_state = ctx.apoe_state
    if "bloodwork_result" in ctx:
        bloodwork_result = ctx.bloodwork_result
    if "carrier_result" in ctx:
        carrier_result = ctx.carrier_result
    if "clinical_variants_result" in ctx:
        clinical_variants_result = ctx.clinical_variants_result
    if "detox_result" in ctx:
        detox_result = ctx.detox_result
    if "economics_result" in ctx:
        economics_result = ctx.economics_result
    if "expanded_pgs_result" in ctx:
        expanded_pgs_result = ctx.expanded_pgs_result
    if "family_planning_result" in ctx:
        family_planning_result = ctx.family_planning_result
    if "gut_health_result" in ctx:
        gut_health_result = ctx.gut_health_result
    if "hla_result" in ctx:
        hla_result = ctx.hla_result
    if "immunogenetics_result" in ctx:
        immunogenetics_result = ctx.immunogenetics_result
    if "interactions_result" in ctx:
        interactions_result = ctx.interactions_result
    if "metal_oxidative_result" in ctx:
        metal_oxidative_result = ctx.metal_oxidative_result
    if "mr_result" in ctx:
        mr_result = ctx.mr_result
    if "neurochemistry_result" in ctx:
        neurochemistry_result = ctx.neurochemistry_result
    if "phewas_result" in ctx:
        phewas_result = ctx.phewas_result
    if "qc_result" in ctx:
        qc_result = ctx.qc_result
    if "snps_df" in ctx:
        snps_df = ctx.snps_df
    if "tier1_summary" in ctx:
        tier1_summary = ctx.tier1_summary
    if "top_drugs_result" in ctx:
        top_drugs_result = ctx.top_drugs_result
    if "urologic_result" in ctx:
        urologic_result = ctx.urologic_result
    if "wellness_result" in ctx:
        wellness_result = ctx.wellness_result

    # ── Health economics (runs AFTER all analysis modules for maximum coverage) ──
    if analyze_health_economics is not None:
        try:
            from wellness.life_stage_playbook import resolve_age as _resolve_age_he
            economics_result = analyze_health_economics(
                tier1_summary, snps_df,
                expanded_pgs_result=expanded_pgs_result,
                hla_result=hla_result,
                carrier_result=carrier_result,
                interactions_result=interactions_result,
                addiction_result=addiction_genetics_result,
                metal_oxidative_result=metal_oxidative_result,
                mr_result=mr_result,
                neurochemistry_result=neurochemistry_result,
                urologic_result=urologic_result,
                clinical_variants_result=clinical_variants_result,
                phewas_result=phewas_result,
                immunogenetics_result=immunogenetics_result,
                wellness_result=wellness_result,
                detox_result=detox_result,
                family_planning_result=family_planning_result,
                top_drugs_result=top_drugs_result,
                    gut_health_result=gut_health_result,
                # OBSERVED sex and age only, the same values VOI receives.
                person={"sex": (qc_result or {}).get("inferred_sex"),
                        "age": _resolve_age_he(getattr(args, "age", None),
                                               bloodwork_result)},
                ancestry=_ancestry_for_economics(ancestry_result))
            log(f"  Health economics: {economics_result.get('n_findings', 0)} findings "
                f"with modeled ROI")
        except Exception as e:
            log(f"  WARNING: Health economics module failed: {e}")

    # ── CROSS-ARTIFACT CONSISTENCY GATE ──────────────────────────────────
    # Run 02 shipped three mutually exclusive APOE claims from one genome:
    # "not determined" in the report, silence in FHIR, and a monetized e4
    # carrier in economics. Every artifact validated on its own; nothing
    # compared them. This is that comparison, and it fails CLOSED -- a
    # contradictory bundle must not reach a reader.
    try:
        from core.artifact_consistency import (APOE_KEY, apoe_assertions,
                                               apoe_canonical, enforce)
        _claims = {APOE_KEY: apoe_canonical(apoe_state)}
        _asserts = apoe_assertions(
            economics_findings=economics_rows(economics_result))
        enforce(_claims, _asserts, log=log)
    except ImportError:
        pass
    ctx.save(locals(), ("economics_result",))
