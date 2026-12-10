# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Stage 19 of 29: local-model interpretation: the batched engine, or tier 2, cross-category synthesis and per-module AI.

Layer: L4 orchestration. The stage body is unchanged from the single-function pipeline; see `pipeline/__init__.py` for the run order."""
from __future__ import annotations

from pipeline.common import (
    INTERPRETATION_FLAG_ENV, ai_interpret_modules, batched_interpretation_enabled, cross_category_synthesis, log,
    run_batched_interpretation, tier2_analysis,
)
from pipeline.context import RunContext


def run(ctx: RunContext):
    """Stage 19 of 29: local-model interpretation: the batched engine, or tier 2, cross-category synthesis and per-module AI.

    Reads: addiction_genetics_result, ai_results, apoe_genotype, blood_type_result, bloodwork_result, carrier_result, clinical_variants_result, cross_cat, deep_ancestry_result, environmental_optimization_result, exec_summary, failed_categories, family_planning_result, hla_result, holistic_synthesis_result, immunogenetics_result, interactions_result, interp_result, module_ai, module_context, neurochemistry_result, novel_variants_result, output_path, pgx_result, polygenic_traits_result, prs_result, tier1_results, voi_result.
    Writes: ai_results, cross_cat, exec_summary, failed_categories, interp_result, module_ai.
    """
    args = ctx.args
    if "addiction_genetics_result" in ctx:
        addiction_genetics_result = ctx.addiction_genetics_result
    if "ai_results" in ctx:
        ai_results = ctx.ai_results
    if "apoe_genotype" in ctx:
        apoe_genotype = ctx.apoe_genotype
    if "blood_type_result" in ctx:
        blood_type_result = ctx.blood_type_result
    if "bloodwork_result" in ctx:
        bloodwork_result = ctx.bloodwork_result
    if "carrier_result" in ctx:
        carrier_result = ctx.carrier_result
    if "clinical_variants_result" in ctx:
        clinical_variants_result = ctx.clinical_variants_result
    if "cross_cat" in ctx:
        cross_cat = ctx.cross_cat
    if "deep_ancestry_result" in ctx:
        deep_ancestry_result = ctx.deep_ancestry_result
    if "environmental_optimization_result" in ctx:
        environmental_optimization_result = ctx.environmental_optimization_result
    if "exec_summary" in ctx:
        exec_summary = ctx.exec_summary
    if "failed_categories" in ctx:
        failed_categories = ctx.failed_categories
    if "family_planning_result" in ctx:
        family_planning_result = ctx.family_planning_result
    if "hla_result" in ctx:
        hla_result = ctx.hla_result
    if "holistic_synthesis_result" in ctx:
        holistic_synthesis_result = ctx.holistic_synthesis_result
    if "immunogenetics_result" in ctx:
        immunogenetics_result = ctx.immunogenetics_result
    if "interactions_result" in ctx:
        interactions_result = ctx.interactions_result
    if "interp_result" in ctx:
        interp_result = ctx.interp_result
    if "module_ai" in ctx:
        module_ai = ctx.module_ai
    if "module_context" in ctx:
        module_context = ctx.module_context
    if "neurochemistry_result" in ctx:
        neurochemistry_result = ctx.neurochemistry_result
    if "novel_variants_result" in ctx:
        novel_variants_result = ctx.novel_variants_result
    if "output_path" in ctx:
        output_path = ctx.output_path
    if "pgx_result" in ctx:
        pgx_result = ctx.pgx_result
    if "polygenic_traits_result" in ctx:
        polygenic_traits_result = ctx.polygenic_traits_result
    if "prs_result" in ctx:
        prs_result = ctx.prs_result
    if "tier1_results" in ctx:
        tier1_results = ctx.tier1_results
    if "voi_result" in ctx:
        voi_result = ctx.voi_result
    if not args.no_ai and batched_interpretation_enabled():
        log(f"Interpretation: BATCHED engine ({INTERPRETATION_FLAG_ENV} set); "
            f"legacy tier-2 AI skipped")
        try:
            from interpret.transport import make_model_call
            # Not None here: it is imported with batched_interpretation_enabled, whose stand-in returns False when
            # that import fails (pipeline/common.py); mypy cannot tie the two names together.
            interp_result = run_batched_interpretation(  # type: ignore[misc]
                output_dir=output_path.parent,
                model=args.model,
                call=make_model_call(args.model),
                log=log,
                tier1_results=tier1_results,
                pgx_result=pgx_result,
                carrier_result=carrier_result,
                hla_result=hla_result,
                prs_result=prs_result,
                interactions_result=interactions_result,
                neurochemistry_result=neurochemistry_result,
                deep_ancestry_result=deep_ancestry_result,
                blood_type_result=blood_type_result,
                polygenic_traits_result=polygenic_traits_result,
                environmental_optimization_result=environmental_optimization_result,
            )
            log(f"  Interpretation run: {interp_result['run_dir']}")
            if not interp_result["complete"]:
                # Surfaced, not swallowed. The banner the renderer emits says
                # so on the page as well, so an incomplete run cannot look
                # like a complete one to a reader either.
                log("  WARNING: interpretation did not fully reconcile; see "
                    "manifest.json in the run directory")
        except Exception as e:
            # An interpretation failure must not take the analysis down, and
            # must not be written anywhere as if it were content.
            log(f"  WARNING: batched interpretation failed: {e}")
    elif not args.no_ai:
        log(f"Starting Tier 2 AI analysis (model: {args.model}) ...")
        try:
            ai_results, exec_summary, failed_categories = tier2_analysis(
                tier1_results, apoe_genotype, model=args.model,
                module_context=module_context,
            )
            log("  AI analysis complete.")
            # Cross-Category Interactions synthesis (now module-aware).
            try:
                cross_cat = cross_category_synthesis(
                    tier1_results, model=args.model, module_context=module_context)
            except Exception as e:
                log(f"  WARNING: cross-category synthesis failed: {e}")
                cross_cat = None
            # AI on ALL tiers — a per-module AI interpretation for each module
            # section (skippable with --no-module-ai for a faster run).
            if not getattr(args, "no_module_ai", False):
                try:
                    module_ai = ai_interpret_modules(
                        model=args.model, log=log,
                        bloodwork_result=bloodwork_result,
                        immunogenetics_result=immunogenetics_result,
                        neurochemistry_result=neurochemistry_result,
                        addiction_genetics_result=addiction_genetics_result,
                        deep_ancestry_result=deep_ancestry_result,
                        blood_type_result=blood_type_result,
                        family_planning_result=family_planning_result,
                        polygenic_traits_result=polygenic_traits_result,
                        environmental_optimization_result=environmental_optimization_result,
                        holistic_synthesis_result=holistic_synthesis_result,
                        clinical_variants_result=clinical_variants_result,
                        novel_variants_result=novel_variants_result,
                        voi_result=voi_result,
                    )
                    log(f"  Per-module AI: {len(module_ai)} module interpretations generated")
                except Exception as e:
                    log(f"  WARNING: per-module AI failed: {e}")
        except ConnectionError as e:
            log(f"  ERROR: {e}")
            log("  Generating Tier 1-only report.")
            args.no_ai = True
        except Exception as e:
            log(f"  ERROR during AI analysis: {e}")
            log("  Generating report with partial results.")
    else:
        log("Skipping AI analysis (--no-ai)")
    ctx.save(locals(), ("ai_results", "cross_cat", "exec_summary", "failed_categories", "interp_result", "module_ai",))
