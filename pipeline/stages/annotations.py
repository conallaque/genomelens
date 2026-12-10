# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Stage 15 of 29: ancestral story, PharmGKB annotations, top-drugs screen.

Layer: L4 orchestration. The stage body is unchanged from the single-function pipeline; see `pipeline/__init__.py` for the run order."""
from __future__ import annotations

from pipeline.common import (
    ArtifactKind, analyze_ancestral_story, analyze_pharmgkb_clinical, analyze_top_drugs, log, open_for_write,
    os,
)
from pipeline.context import RunContext


def run(ctx: RunContext):
    """Stage 15 of 29: ancestral story, PharmGKB annotations, top-drugs screen.

    Reads: addiction_genetics_result, ancestral_story_result, ancestry_result, bloodwork_result, carrier_result, clinical_variants_result, deep_ancestry_result, detox_result, expanded_pgs_result, family_planning_result, genetic_age_result, hla_result, immunogenetics_result, interactions_result, metal_oxidative_result, mr_result, mt_result, neurochemistry_result, novel_variants_result, pgx_result, phewas_result, qc_result, roh_result, snps_df, tier1_summary, urologic_result, wellness_result, y_result.
    Writes: ancestral_story_result, pharmgkb_result, reproductive_econ, substitution_econ, top_drugs_result.
    """
    args = ctx.args
    if "addiction_genetics_result" in ctx:
        addiction_genetics_result = ctx.addiction_genetics_result
    if "ancestral_story_result" in ctx:
        ancestral_story_result = ctx.ancestral_story_result
    if "ancestry_result" in ctx:
        ancestry_result = ctx.ancestry_result
    if "bloodwork_result" in ctx:
        bloodwork_result = ctx.bloodwork_result
    if "carrier_result" in ctx:
        carrier_result = ctx.carrier_result
    if "clinical_variants_result" in ctx:
        clinical_variants_result = ctx.clinical_variants_result
    if "deep_ancestry_result" in ctx:
        deep_ancestry_result = ctx.deep_ancestry_result
    if "detox_result" in ctx:
        detox_result = ctx.detox_result
    if "expanded_pgs_result" in ctx:
        expanded_pgs_result = ctx.expanded_pgs_result
    if "family_planning_result" in ctx:
        family_planning_result = ctx.family_planning_result
    if "genetic_age_result" in ctx:
        genetic_age_result = ctx.genetic_age_result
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
    if "mt_result" in ctx:
        mt_result = ctx.mt_result
    if "neurochemistry_result" in ctx:
        neurochemistry_result = ctx.neurochemistry_result
    if "novel_variants_result" in ctx:
        novel_variants_result = ctx.novel_variants_result
    if "pgx_result" in ctx:
        pgx_result = ctx.pgx_result
    if "phewas_result" in ctx:
        phewas_result = ctx.phewas_result
    if "qc_result" in ctx:
        qc_result = ctx.qc_result
    if "roh_result" in ctx:
        roh_result = ctx.roh_result
    if "snps_df" in ctx:
        snps_df = ctx.snps_df
    if "tier1_summary" in ctx:
        tier1_summary = ctx.tier1_summary
    if "urologic_result" in ctx:
        urologic_result = ctx.urologic_result
    if "wellness_result" in ctx:
        wellness_result = ctx.wellness_result
    if "y_result" in ctx:
        y_result = ctx.y_result
    if analyze_ancestral_story is not None:
        try:
            ancestral_story_result = analyze_ancestral_story(
                y_result=y_result, mt_result=mt_result,
                deep_ancestry_result=deep_ancestry_result,
                immunogenetics_result=immunogenetics_result,
                ancestry_result=ancestry_result,
                model=args.model,
                use_ai=not args.no_ai,
            )
            if ancestral_story_result.get("available"):
                mode = "AI-enhanced" if ancestral_story_result.get("ai_used") else "template"
                log(f"  Ancestral story: {mode} narrative built with "
                    f"{len(ancestral_story_result['template']['chapters'])} chapters")
        except Exception as e:
            log(f"  WARNING: Ancestral-story module failed: {e}")

    # ── ClinPGx/PharmGKB clinical-variant annotations for typed rsIDs ──
    pharmgkb_result: dict | None = None
    if analyze_pharmgkb_clinical is not None:
        try:
            pharmgkb_result = analyze_pharmgkb_clinical(snps_df)
            if pharmgkb_result.get("available"):
                log(f"  PharmGKB annotations: {pharmgkb_result['n_typed_variants']} typed "
                    f"positions ({pharmgkb_result['n_high']} high-evidence), "
                    f"{pharmgkb_result['n_drugs']} drugs")
        except Exception as e:
            log(f"  WARNING: PharmGKB clinical module failed: {e}")

    # ── Top-prescribed-drugs pharmacogenomic screen ──
    top_drugs_result: dict | None = None
    if analyze_top_drugs is not None:
        try:
            top_drugs_result = analyze_top_drugs(snps_df, pgx_result)
            if top_drugs_result.get("available"):
                log(f"  Top-drugs screen: {top_drugs_result['n_screened']} drugs "
                    f"({top_drugs_result['n_actionable']} genotype-actionable, "
                    f"{top_drugs_result['n_with_pgx']} with PGx data)")
        except Exception as e:
            log(f"  WARNING: Top-drugs screen failed: {e}")

    # ── Dev affordance: snapshot the economics inputs for offline model work ──
    # Set GENOMELENS_ECON_SNAPSHOT=/abs/path.pkl to capture every module result
    # that feeds the economic model, so the econ layer can be iterated on (and
    # its numbers diffed) without re-running the whole genome pipeline. Never on
    # by default; the snapshot is genotype-derived, so it must be written
    # outside the repo.
    _econ_snap = os.environ.get("GENOMELENS_ECON_SNAPSHOT")
    if _econ_snap:
        try:
            import pickle as _pickle
            with open_for_write(
                    _econ_snap, "wb",
                    writer_id="pipeline.econ_snapshot",
                    artifact_kind=ArtifactKind.RUN_DIAGNOSTIC) as _fh:
                _pickle.dump({
                    "tier1_summary": tier1_summary,
                    "expanded_pgs_result": expanded_pgs_result,
                    "hla_result": hla_result,
                    "carrier_result": carrier_result,
                    "interactions_result": interactions_result,
                    "addiction_result": addiction_genetics_result,
                    "metal_oxidative_result": metal_oxidative_result,
                    "mr_result": mr_result,
                    "neurochemistry_result": neurochemistry_result,
                    "urologic_result": urologic_result,
                    "clinical_variants_result": clinical_variants_result,
                    "phewas_result": phewas_result,
                    "immunogenetics_result": immunogenetics_result,
                    "wellness_result": wellness_result,
                    "detox_result": detox_result,
                    "family_planning_result": family_planning_result,
                    "top_drugs_result": top_drugs_result,
                    "novel_variants_result": novel_variants_result,
                    "genetic_age_result": genetic_age_result,
                    "roh_result": roh_result,
                    "bloodwork_result": bloodwork_result,
                    "qc_result": qc_result,
                }, _fh)
            log(f"  [dev] economics inputs snapshotted -> {_econ_snap}")
        except Exception as _se:
            log(f"  [dev] economics snapshot failed: {_se}")

    # ── Two arms reported beside the individual's cost-utility result ─────
    # Neither is summed into the reference case, and both say so in their own
    # payload. They answer questions the utility model cannot.
    reproductive_econ = None
    substitution_econ = None
    ctx.save(locals(), ("ancestral_story_result", "pharmgkb_result", "reproductive_econ", "substitution_econ", "top_drugs_result",))
