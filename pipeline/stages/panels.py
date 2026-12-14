# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Stage 11 of 29: metals, detox, urologic, gut, deep ancestry, ancient DNA, blood type, neurochemistry, addiction, traits, environment.

Layer: L4 orchestration. The stage body is unchanged from the single-function pipeline, except the ancient-DNA comparison,
moved here from stage 27 on 2026-10-30 so the main report can show it; see `pipeline/__init__.py` for the run order."""
from __future__ import annotations

from typing import TYPE_CHECKING

from pipeline.common import (
    analyze_addiction_genetics, analyze_ancient_dna, analyze_blood_type, analyze_deep_ancestry, analyze_detox,
    analyze_environmental_optimization, analyze_gut_health, analyze_metal_oxidative, analyze_neurochemistry,
    analyze_polygenic_traits, analyze_urologic, log,
)
from pipeline.context import RunContext

if TYPE_CHECKING:
    from wellness.contracts import NeurochemistryResult


def run(ctx: RunContext):
    """Stage 11 of 29: metals, detox, urologic, gut, deep ancestry, ancient DNA, blood type, neurochemistry, addiction, traits, environment.

    Reads: detected_build, mt_result, read_source, sample_identity, snps_df, tier1_path, y_result.
    Writes: addiction_genetics_result, ancient_dna_result, blood_type_result, clinical_variants_result, deep_ancestry_result, detox_result, economics_result, environmental_optimization_result, gut_health_result, metal_oxidative_result, neurochemistry_result, polygenic_traits_result, tnrc18_result, urologic_result.
    """
    args = ctx.args
    detected_build = ctx.detected_build if "detected_build" in ctx else None
    if "mt_result" in ctx:
        mt_result = ctx.mt_result
    read_source = ctx.read_source if "read_source" in ctx else None
    read_identity = (ctx.sample_identity or {}).get("verdict") if "sample_identity" in ctx else None
    if "snps_df" in ctx:
        snps_df = ctx.snps_df
    if "tier1_path" in ctx:
        tier1_path = ctx.tier1_path
    if "y_result" in ctx:
        y_result = ctx.y_result
    log(f"  Tier 1 results saved: {tier1_path}")

    # ── Health economics runs AFTER all analysis modules (wired below) ──
    economics_result: dict | None = None

    # ── Metal handling / oxidative-defense / neurodegeneration panel ──
    metal_oxidative_result: dict | None = None
    if analyze_metal_oxidative is not None:
        try:
            metal_oxidative_result = analyze_metal_oxidative(snps_df)
            log(f"  Metal/oxidative panel: "
                f"{metal_oxidative_result.get('n_predictions', 0)} findings")
        except Exception as e:
            log(f"  WARNING: Metal/oxidative module failed: {e}")

    # ── Detoxification & environmental resilience (smoke / PAH / metals) ──
    detox_result: dict | None = None
    if analyze_detox is not None:
        try:
            detox_result = analyze_detox(snps_df)
            if detox_result.get("available"):
                sr = detox_result.get("smoke_resilience", {})
                log(f"  Detoxification: {detox_result.get('n_findings', 0)} findings; "
                    f"smoke-resilience tier = {sr.get('tier', '?')}")
        except Exception as e:
            log(f"  WARNING: Detoxification module failed: {e}")

    # ── Urologic & genitourinary panel (OAB, BPH, prostate, stones, testis) ──
    urologic_result: dict | None = None
    if analyze_urologic is not None:
        try:
            urologic_result = analyze_urologic(snps_df)
            if urologic_result.get("available"):
                log(f"  Urologic panel: {urologic_result.get('n_findings', 0)} "
                    f"findings across {len(urologic_result.get('categories', []))} "
                    f"categories ({urologic_result.get('n_flagged', 0)} flagged)")
        except Exception as e:
            log(f"  WARNING: Urologic module failed: {e}")

    # ── Gut health (lactase, secretor, celiac HLA tags, DAO, NOD2/IL23R) ──
    # THE MODULE THAT NEVER RAN. gut_health.py has existed with a registry
    # consistency test and no caller, so 327 lines of analysis produced nothing
    # in any report and could not reach the economic model no matter how the
    # economics were wired. Its celiac haplotype call is the one trait with a
    # costable action behind it.
    gut_health_result: dict | None = None
    if analyze_gut_health is not None:
        try:
            gut_health_result = analyze_gut_health(snps_df)
            log(f"  Gut health: {gut_health_result.get('n_predictions', 0)} "
                f"predictions across "
                f"{len(gut_health_result.get('categories', []))} categories")
        except Exception as e:
            log(f"  WARNING: Gut-health module failed: {e}")

    # ── Deep ancestry (Neanderthal + ancient-pop + N/S Europe + timelines) ──
    deep_ancestry_result: dict | None = None
    if analyze_deep_ancestry is not None:
        try:
            deep_ancestry_result = analyze_deep_ancestry(
                snps_df, y_result=y_result, mt_result=mt_result, build=detected_build)
            if deep_ancestry_result.get("available"):
                nea = (deep_ancestry_result.get("neanderthal") or {})
                log(f"  Deep ancestry: Neanderthal ~{nea.get('approx_pct','?')}% "
                    f"({nea.get('tier','?')}), ancient-pop top = "
                    f"{(deep_ancestry_result.get('ancient_populations') or {}).get('top','?')}")
            _archaic = deep_ancestry_result.get("archaic_sprime")        # only when the optional archaic-segment pack is installed
            if _archaic is not None:
                log("  Archaic-segment pack: " + (f"{_archaic['n_archaic_alleles']:,} archaic-matching alleles at {_archaic['n_sites_read']:,} sites read"
                                                  if _archaic.get("available") else str(_archaic.get("reason", "not read"))))
                _gm = _archaic.get("genome_match") or {}
                if _gm.get("available"):                                  # the split by sequenced archaic genome (a table of format 2)
                    _g = _gm["groups"]
                    log("    by archaic genome (alleles): Altai Neanderthal only " + f"{_g['neanderthal_only']['n_archaic_alleles']:,}, Altai Denisovan only "
                        f"{_g['denisovan_only']['n_archaic_alleles']:,}, both {_g['both']['n_archaic_alleles']:,}, neither or not comparable "
                        f"{_g['neither']['n_archaic_alleles'] + _g['not_comparable']['n_archaic_alleles']:,} (neither {_g['neither']['n_archaic_alleles']:,})")
                elif _gm:
                    log(f"    {_gm.get('reason', '')}")
        except Exception as e:
            log(f"  WARNING: Deep-ancestry module failed: {e}")

    # ── Ancient DNA (family lines vs Viking-age and Celtic-speaking Iron Age genomes) ──
    # Made here, beside deep ancestry, so the main report's Ancient DNA section and stage 27's page show one result.
    # A novelty comparison: nothing in the economics reads it.
    ancient_dna_result: dict | None = None
    if analyze_ancient_dna is not None:
        try:
            ancient_dna_result = analyze_ancient_dna(snps_df, y_result=y_result, mt_result=mt_result,
                                                     read_source=read_source, read_identity=read_identity)
        except Exception as e:
            log(f"  WARNING: ancient-DNA comparison failed: {e}")

    # ── Blood type (ABO + Rh + secretor) ──
    blood_type_result: dict | None = None
    if analyze_blood_type is not None:
        try:
            blood_type_result = analyze_blood_type(snps_df)
            if blood_type_result.get("available"):
                log(f"  Blood type: {blood_type_result.get('combined') or '—'} "
                    f"({blood_type_result['abo']['genotype']}) · "
                    f"{blood_type_result['secretor'].get('secretor_status','?')}")
        except Exception as e:
            log(f"  WARNING: Blood-type module failed: {e}")

    # ── Neurochemistry (COMT axis + composite phenotype recommendations) ──
    neurochemistry_result: NeurochemistryResult | None = None
    if analyze_neurochemistry is not None:
        try:
            neurochemistry_result = analyze_neurochemistry(snps_df)
            if neurochemistry_result.get("available"):
                c = neurochemistry_result["composite"]
                log(f"  Neurochemistry: COMT {c['comt_class']} · MAOA {c['maoa_class']} · "
                    f"BDNF {c['bdnf_class']}")
        except Exception as e:
            log(f"  WARNING: Neurochemistry module failed: {e}")

    # ── Holistic Synthesis is computed near the end (needs upstream outputs) ──

    # ── Addiction genetics (alcohol/opioid/nicotine/cannabis susceptibility) ──
    addiction_genetics_result: dict | None = None
    if analyze_addiction_genetics is not None:
        try:
            addiction_genetics_result = analyze_addiction_genetics(snps_df)
            if addiction_genetics_result.get("available"):
                c = addiction_genetics_result["composite"]
                log(f"  Addiction genetics: {addiction_genetics_result['n_findings']} findings · "
                    f"alcohol tier: {c['alcohol_tier']} · overall: {c['overall_tier']}")
        except Exception as e:
            log(f"  WARNING: Addiction-genetics module failed: {e}")

    # ── Trait genetics (genotype-level single-variant traits) ──
    polygenic_traits_result: dict | None = None
    if analyze_polygenic_traits is not None:
        try:
            polygenic_traits_result = analyze_polygenic_traits(snps_df)
            if polygenic_traits_result.get("available"):
                log(f"  Trait genetics: {polygenic_traits_result['n_findings']} "
                    f"single-variant trait calls")
        except Exception as e:
            log(f"  WARNING: Trait-genetics module failed: {e}")

    # ── TNRC18 rs117910193 novelty marker (single-variant genotype read-out) ──
    tnrc18_result: dict | None = None
    try:
        from risk.tnrc18_marker import analyze_tnrc18_marker
        tnrc18_result = analyze_tnrc18_marker(snps_df)
        if tnrc18_result.get("available"):
            log(f"  TNRC18 marker (rs117910193): {tnrc18_result['genotype_oriented']} "
                f"→ {tnrc18_result['marker']}")
        else:
            log("  TNRC18 marker (rs117910193): not typed in this file")
    except Exception as e:
        log(f"  WARNING: TNRC18 marker module failed: {e}")

    # ── Environmental optimization (light / exercise / vitamin-D × latitude) ──
    environmental_optimization_result: dict | None = None
    if analyze_environmental_optimization is not None:
        try:
            environmental_optimization_result = analyze_environmental_optimization(
                snps_df, latitude=getattr(args, "latitude", 40.0))
            if environmental_optimization_result.get("available"):
                ex = (environmental_optimization_result.get("exercise") or {})
                log(f"  Environmental optimization: exercise lean = "
                    f"{ex.get('lean','n/a')} · latitude "
                    f"{environmental_optimization_result['latitude_assumed']:.0f}°")
        except Exception as e:
            log(f"  WARNING: Environmental-optimization module failed: {e}")

    # ── Clinical variants (Phase 2 — ClinVar P/LP screen; VCF input only) ──
    clinical_variants_result: dict | None = None
    ctx.save(locals(), ("addiction_genetics_result", "ancient_dna_result", "blood_type_result", "clinical_variants_result", "deep_ancestry_result", "detox_result", "economics_result", "environmental_optimization_result", "gut_health_result", "metal_oxidative_result", "neurochemistry_result", "polygenic_traits_result", "tnrc18_result", "urologic_result",))
