# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Stage 14 of 29: family planning, reproductive risk costs, immunogenetics.

Layer: L4 orchestration. The stage body is unchanged from the single-function pipeline; see `pipeline/__init__.py` for the run order."""
from __future__ import annotations

from typing import TYPE_CHECKING

from pipeline.common import (
    _resolve_ancestry, analyze_family_planning, analyze_immunogenetics, log,
)
from pipeline.context import RunContext

if TYPE_CHECKING:
    from wellness.contracts import ImmunogeneticsResult


def run(ctx: RunContext):
    """Stage 14 of 29: family planning, reproductive risk costs, immunogenetics.

    Reads: ancestry_result, carrier_result, family_planning_result, mt_result, qc_result, snps_df, tier1_results.
    Writes: ancestral_story_result, family_planning_result, immunogenetics_result, reproductive_risk_costs.
    """
    if "ancestry_result" in ctx:
        ancestry_result = ctx.ancestry_result
    if "carrier_result" in ctx:
        carrier_result = ctx.carrier_result
    if "family_planning_result" in ctx:
        family_planning_result = ctx.family_planning_result
    if "mt_result" in ctx:
        mt_result = ctx.mt_result
    if "qc_result" in ctx:
        qc_result = ctx.qc_result
    if "snps_df" in ctx:
        snps_df = ctx.snps_df
    if "tier1_results" in ctx:
        tier1_results = ctx.tier1_results
    if analyze_family_planning is not None:
        try:
            _fp_ancestry = _resolve_ancestry(ancestry_result)
            family_planning_result = analyze_family_planning(
                carrier_result=carrier_result,
                tier1_results=tier1_results,
                mt_result=mt_result,
                snps_df=snps_df,
                inferred_sex=(qc_result or {}).get("inferred_sex"),
                ancestry=_fp_ancestry.value,
            )
            if family_planning_result.get("available"):
                log(f"  Family planning: {family_planning_result['n_recessive']} recessive · "
                    f"{family_planning_result['n_dominant']} dominant · mtDNA "
                    f"sex-gate = {family_planning_result['mtdna']['sex']}")
        except Exception as e:
            log(f"  WARNING: Family-planning module failed: {e}")

    # ── A cost on every identified reproductive risk (project, 2026-10-21) ──
    # One row per carrier or affected finding the Reproductive section lists, labeled "Hypothetical, based on assumptions" where
    # an input is assumed; per pregnancy, for a prospective child, never in any total (econ/reproductive_risk_costs.py).
    reproductive_risk_costs: dict | None = None
    if carrier_result:
        try:
            from econ.pathways.reproductive.reproductive_risk_costs import reproductive_risk_costs as _rrc
            _rr_anc = _resolve_ancestry(ancestry_result)
            reproductive_risk_costs = _rrc(carrier_result, ancestry=_rr_anc.value,
                                           ancestry_provenance=_rr_anc.provenance.value,
                                           sex=(qc_result or {}).get("inferred_sex") or "")
            log(f"  Reproductive risks costed: {len(reproductive_risk_costs['rows'])} of "
                f"{reproductive_risk_costs['n_identified']} identified (hypothetical, based on assumptions; not in any total)")
        except Exception as _rre:
            log(f"  WARNING: reproductive risk costs failed: {_rre}")

    # ── Immunogenetics (viral/bacterial/parasitic resistance + selection) ──
    immunogenetics_result: ImmunogeneticsResult | None = None
    if analyze_immunogenetics is not None:
        try:
            immunogenetics_result = analyze_immunogenetics(snps_df)
            if immunogenetics_result.get("available"):
                log(f"  Immunogenetics: {immunogenetics_result['n_findings']} findings "
                    f"({immunogenetics_result['n_protective']} protective, "
                    f"{immunogenetics_result['n_susceptible']} susceptible)")
        except Exception as e:
            log(f"  WARNING: Immunogenetics module failed: {e}")

    # ── Ancestral Story (template narrative; AI-enhanced if AI enabled) ──
    ancestral_story_result: dict | None = None
    ctx.save(locals(), ("ancestral_story_result", "family_planning_result", "immunogenetics_result", "reproductive_risk_costs",))
