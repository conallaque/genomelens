# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Stage 20 of 29: life-stage playbook, per-finding verdicts, personal economics, keratoconus, allergy.

Layer: L4 orchestration. The stage body is unchanged from the single-function pipeline; see `pipeline/__init__.py` for the run order."""
from __future__ import annotations

from typing import TYPE_CHECKING

from pipeline.common import analyze_life_stage_playbook, analyze_personal_economics, log
from pipeline.context import RunContext

if TYPE_CHECKING:
    from econ.contracts import PersonalEconomics


def _tryptase(read_source) -> dict | None:
    """The pooled read-depth estimate of TPSAB1 and TPSB2 (G3 H-31), or None without an alignment. Estimated and not validated."""
    if read_source is None:
        return None
    from core.tryptase_reads import estimate
    return estimate(read_source)


def run(ctx: RunContext):
    """Stage 20 of 29: life-stage playbook, per-finding verdicts, personal economics, keratoconus, allergy.

    Reads: read_source, addiction_genetics_result, apoe_genotype, bloodwork_result, carrier_result, clinical_variants_result, detected_build, economics_result, expanded_pgs_result, family_planning_result, genetic_age_result, hla_from_reads, hla_result, holistic_synthesis_result, immunogenetics_result, interactions_result, mr_result, neurochemistry_result, phewas_result, qc_result, snps_df, voi_result, wellness_result.
    Writes: allergy_result, keratoconus_assessment, life_stage_playbook_result, personal_econ.
    """
    args = ctx.args
    if "addiction_genetics_result" in ctx:
        addiction_genetics_result = ctx.addiction_genetics_result
    if "apoe_genotype" in ctx:
        apoe_genotype = ctx.apoe_genotype
    if "bloodwork_result" in ctx:
        bloodwork_result = ctx.bloodwork_result
    if "carrier_result" in ctx:
        carrier_result = ctx.carrier_result
    if "clinical_variants_result" in ctx:
        clinical_variants_result = ctx.clinical_variants_result
    if "detected_build" in ctx:
        detected_build = ctx.detected_build
    if "economics_result" in ctx:
        economics_result = ctx.economics_result
    if "expanded_pgs_result" in ctx:
        expanded_pgs_result = ctx.expanded_pgs_result
    if "family_planning_result" in ctx:
        family_planning_result = ctx.family_planning_result
    if "genetic_age_result" in ctx:
        genetic_age_result = ctx.genetic_age_result
    if "hla_from_reads" in ctx:
        hla_from_reads = ctx.hla_from_reads
    if "hla_result" in ctx:
        hla_result = ctx.hla_result
    if "holistic_synthesis_result" in ctx:
        holistic_synthesis_result = ctx.holistic_synthesis_result
    if "immunogenetics_result" in ctx:
        immunogenetics_result = ctx.immunogenetics_result
    if "interactions_result" in ctx:
        interactions_result = ctx.interactions_result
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
    if "voi_result" in ctx:
        voi_result = ctx.voi_result
    if "wellness_result" in ctx:
        wellness_result = ctx.wellness_result
    # ── Life-stage playbook (runs AFTER holistic_synthesis — needs leverage) ──
    life_stage_playbook_result: dict | None = None
    if analyze_life_stage_playbook is not None:
        try:
            # Age priority: --age flag, else bloodwork labs age; see resolve_age.
            from wellness.life_stage_playbook import resolve_age
            _age = resolve_age(getattr(args, "age", None), bloodwork_result)
            life_stage_playbook_result = analyze_life_stage_playbook(
                age=_age,
                holistic_synthesis_result=holistic_synthesis_result,
                immunogenetics_result=immunogenetics_result,
                addiction_genetics_result=addiction_genetics_result,
                neurochemistry_result=neurochemistry_result,
                family_planning_result=family_planning_result,
                tier1_results={"apoe_genotype": apoe_genotype},
            )
            log(f"  Life-stage playbook: current decade = "
                f"{life_stage_playbook_result.get('current_decade') or 'unknown (no age)'}")
        except Exception as e:
            log(f"  WARNING: Life-stage-playbook module failed: {e}")

    # COMPUTED BEFORE THE REPORT, so the main report and the payload build
    # their canonical economic set from the same arguments. The renderer
    # used to pass economics_result in this slot, so its ledger could not
    # hold the personal-sheet items the payload carried.
    # ONE VERDICT PER FINDING (audit 2026-09-27): the per-finding rows were
    # written before the modeled total existed; rewrite them from it before
    # the personal economics, the ledger and the reports read them
    try:
        from econ.qualification.per_finding_reconcile import reconcile as _pf_reconcile
        _pf = _pf_reconcile(economics_result,
                            (voi_result or {}).get("modeled_total"))
        if _pf.get("reconciled"):
            log(f"  Per-finding verdicts from the modeled total: "
                f"{_pf['reconciled']} row(s)")
    except Exception as _pf_e:
        log(f"  WARNING: Per-finding reconciliation module failed: {_pf_e}")
    personal_econ: PersonalEconomics | None = None
    if analyze_personal_economics is not None:
        try:
            personal_econ = analyze_personal_economics(
                economics_result=economics_result,
                bloodwork_result=bloodwork_result,
                genetic_age_result=genetic_age_result,
                meta={"sex": (qc_result or {}).get("inferred_sex")},
                carrier_result=carrier_result, hla_result=hla_result,
                interactions_result=interactions_result,
                expanded_pgs_result=expanded_pgs_result,
                addiction_result=addiction_genetics_result,
                neurochemistry_result=neurochemistry_result,
                mr_result=mr_result,
                clinical_variants_result=clinical_variants_result,
                family_planning_result=family_planning_result,
                phewas_result=phewas_result,
                wellness_result=wellness_result)
        except Exception as _peo:
            log(f"  WARNING: personal economics failed: {_peo}")

    # ── Keratoconus / brittle cornea syndrome: the person's assessment (reporting only, nothing priced; 2026-10-13) ──
    keratoconus_assessment: dict | None = None
    try:
        from econ.pathways.eye.keratoconus_wgs import person_assessment as _kc_assess
        from wellness.life_stage_playbook import resolve_age as _resolve_age_kc
        keratoconus_assessment = _kc_assess(expanded_pgs_result, clinical_variants_result,
                                            _resolve_age_kc(getattr(args, "age", None), bloodwork_result))
        log(f"  Keratoconus assessment: {keratoconus_assessment['level']} "
            f"(brittle cornea {keratoconus_assessment['brittle_cornea']['state']}, "
            f"polygenic {keratoconus_assessment['polygenic']['state']})")
    except Exception as _kce:
        log(f"  WARNING: keratoconus assessment failed: {_kce}")

    # ── Allergies & hypersensitivity genetics: a tiered evidence registry read against this genome (reporting only; 2026-10-14) ──
    # A failure prints a stub section that says so: an absent section reads as "nothing to report".
    allergy_result: dict | None = None
    allergy_gene_result: dict | None = None
    try:
        from risk import allergy_genetics as _alg
        from core import genome_input as _agi
        if _agi.looks_like_vcf(args.dna_file):
            allergy_gene_result = _alg.screen_allergy_genes(
                args.dna_file, detected_build, inferred_sex=(qc_result or {}).get("inferred_sex"),
                assay_scope=getattr(args, "assay_scope", "UNKNOWN"), log=log)
        _hla_t, _cn_t, _typing_problems = _alg.load_typing_inputs(getattr(args, "hla_typing", None), getattr(args, "copy_number", None))
        if _hla_t is None and hla_from_reads:
            _hla_t = _alg.allergy_hla_typing(hla_from_reads)       # class I and, beside it, the class II alleles (G3 L6)
        for _tp in _typing_problems:
            log(f"  WARNING: {_tp}. Continuing WITHOUT it: the allergy section will say it could not assess what that input would have answered.")
        allergy_result = _alg.analyze_allergy_genetics(
            snps_df, sex=(qc_result or {}).get("inferred_sex"), build=detected_build,
            gene_result=allergy_gene_result, hla_typing=_hla_t, copy_number=_cn_t,
            ancestry_groups=[g.strip() for g in str(getattr(args, "ancestry", None) or "").split(",") if g.strip()] or None,
            vcf_path=(args.dna_file if _agi.looks_like_vcf(args.dna_file) else None), log=log,
            read_source=(ctx.read_source if "read_source" in ctx else None),
            tryptase_estimate=_tryptase(ctx.read_source if "read_source" in ctx else None))
    except Exception as _ale:
        log(f"  WARNING: allergy genetics failed: {_ale}")
        try:
            from risk import allergy_genetics as _alg2
            allergy_result = _alg2.unavailable(f"the module failed ({type(_ale).__name__})")
        except Exception as _ue:
            log(f"  WARNING: the allergy section's 'unavailable' notice could not be built either ({type(_ue).__name__}: {_ue}); the section is omitted")
            allergy_result = None
    ctx.save(locals(), ("allergy_result", "keratoconus_assessment", "life_stage_playbook_result", "personal_econ",))
