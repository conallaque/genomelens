# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Stage 13 of 29: supplement stack; novel-variant predictors.

Layer: L4 orchestration. The stage body is unchanged from the single-function pipeline; see `pipeline/__init__.py` for the run order."""
from __future__ import annotations

from typing import TYPE_CHECKING

from pipeline.common import (
    _treatable_log, analyze_novel_variants, build_supplement_stack, intake_drugs, log, stated_body_size,
)
from pipeline.context import RunContext

if TYPE_CHECKING:
    from risk.contracts import FamilyPlanningResult


def run(ctx: RunContext):
    """Stage 13 of 29: supplement stack; novel-variant predictors.

    Reads: bloodwork_result, carrier_result, clinical_variants_result, detected_build, gene_detection_result, pgx_result, phewas_result, qc_result, snps_df, supplement_result, tier1_results, wellness_result.
    Writes: family_planning_result, novel_variants_result, supplement_result, voi_result.
    """
    args = ctx.args
    if "bloodwork_result" in ctx:
        bloodwork_result = ctx.bloodwork_result
    if "carrier_result" in ctx:
        carrier_result = ctx.carrier_result
    if "clinical_variants_result" in ctx:
        clinical_variants_result = ctx.clinical_variants_result
    if "detected_build" in ctx:
        detected_build = ctx.detected_build
    if "gene_detection_result" in ctx:
        gene_detection_result = ctx.gene_detection_result
    if "pgx_result" in ctx:
        pgx_result = ctx.pgx_result
    if "phewas_result" in ctx:
        phewas_result = ctx.phewas_result
    if "qc_result" in ctx:
        qc_result = ctx.qc_result
    if "snps_df" in ctx:
        snps_df = ctx.snps_df
    if "supplement_result" in ctx:
        supplement_result = ctx.supplement_result
    if "tier1_results" in ctx:
        tier1_results = ctx.tier1_results
    if "wellness_result" in ctx:
        wellness_result = ctx.wellness_result

    # ── Supplement stack (after gene detection: CYP24A1/HFE/G6PD/BTD safety cards read whole-gene results) ──
    if build_supplement_stack is not None:
        try:
            log("Building personalized supplement stack ...")
            safety_detection_result = None
            try:
                from core import genome_input as _sgi
                if _sgi.looks_like_vcf(args.dna_file):
                    from wellness.supplement_safety import screen_safety_genes
                    safety_detection_result = screen_safety_genes(
                        args.dna_file, detected_build,
                        inferred_sex=(qc_result or {}).get("inferred_sex"),
                        assay_scope=getattr(args, "assay_scope", "UNKNOWN"), log=log)
            except Exception as e:
                # The genes are then REFUSED on the page (never shown as clear); the failure is named here.
                log(f"  WARNING: Supplement safety screen (CYP24A1/BTD) failed: {e}")
            _stated_w, _stated_h = stated_body_size(args)
            supplement_result = build_supplement_stack(
                snps_df=snps_df,
                pgx_result=pgx_result,
                wellness_result=wellness_result,
                carrier_result=carrier_result,
                phewas_result=phewas_result,
                tier1_results=tier1_results,
                bloodwork_result=bloodwork_result,
                gene_detection_result=gene_detection_result,
                safety_detection_result=safety_detection_result,
                inferred_sex=(qc_result or {}).get("inferred_sex"),
                # stated at intake (names never logged); the stack-intelligence layer checks them against each product
                # --medications feeds the PGx review too; the stack checks it with --current-drugs
                current_drugs=intake_drugs(getattr(args, "current_drugs", None)) + intake_drugs(getattr(args, "medications", None)),
                planned_drugs=intake_drugs(getattr(args, "planned_drugs", None)),
                # the OBSERVED age only (--age); never a default, so an age-dependent upper limit is not guessed
                age=(lambda a: float(a) if str(a).replace(".", "", 1).isdigit() else None)(getattr(args, "age", None)),
                # typed body size: it gives the BMI that doses the vitamin D lab card (never logged)
                weight_kg=_stated_w,
                height_cm=_stated_h,
            )
            _bb = (supplement_result.get("stack_summary") or {}).get("by_basis", {})
            log(f"  Supplements: {supplement_result.get('n_supplements', 0)} items "
                f"(~${supplement_result.get('total_estimated_cost_usd_monthly', 0)}/mo: "
                f"{_bb.get('measured_lab', {}).get('n', 0)} from measured labs, "
                f"{_bb.get('genotype_association', {}).get('n', 0)} genotype-association, labeled); "
                f"{supplement_result.get('n_avoid', 0)} avoid; "
                f"{(supplement_result.get('rule_loci') or {}).get('read', 0)}/{(supplement_result.get('rule_loci') or {}).get('total', 0)} "
                "rule loci read; safety: "
                + ", ".join(f"{g} {s['state']}" for g, s in supplement_result.get("safety", {}).items()
                            if s.get("group") != "treatable")
                + _treatable_log(supplement_result.get("safety", {})))
            from wellness.supplements import dosing_summary as _dosing_summary
            _dose_line = _dosing_summary(supplement_result)
            if _dose_line:                                # states and the BMI source only: no weight, height, BMI or level
                log(f"  Vitamin D dose: {_dose_line}")
            from wellness.supplement_economics import log_line as _econ_log_line
            log("  Supplement economics: " + _econ_log_line(supplement_result.get("economics")))
            _intel = supplement_result.get("intelligence") or {}
            if _intel.get("status") == "ok":
                _ul = [u for u in _intel.get("upper_limits", []) if u.get("status") in ("near", "over")]
                log(f"  Supplement intelligence: {len(_intel.get('schedule', {}).get('slots', []))} schedule slot(s), "
                    f"{len(_intel.get('drug_interactions', []))} drug interaction(s) with stated drugs, "
                    f"{len(_ul)} nutrient(s) near/over the upper limit")
            else:
                log(f"  Supplement intelligence: {_intel.get('status', 'absent')} ({_intel.get('reason', '')})")
            # states only (no values): which of your labs the supplement rules could evaluate, so "0 items" is explained
            log("  Supplement lab checks: " + ", ".join(f"{r['marker']} {r['state']}" for r in supplement_result.get("lab_status", []))
                + ("" if bloodwork_result else " (no bloodwork result reached this step)"))
        except Exception as e:
            log(f"  WARNING: Supplements module failed: {e}")
            # report.html still gets the section, saying it failed: an absent section reads as "nothing to report"
            supplement_result = {"status": "failed", "reason": f"the supplement step failed ({type(e).__name__})"}

    # ── Novel/rare variants (Phase 3 — computational predictor screen; VCF only) ──
    novel_variants_result: dict | None = None
    if analyze_novel_variants is not None:
        try:
            from core import genome_input as _gi3
            if _gi3.looks_like_vcf(args.dna_file):
                novel_variants_result = analyze_novel_variants(
                    args.dna_file, detected_build,
                    clinvar_result=clinical_variants_result,
                    inferred_sex=(qc_result or {}).get("inferred_sex"),
                    commercial_safe=getattr(args, "commercial_safe", False),
                    log=log)
                if novel_variants_result.get("available"):
                    preds = [p["name"] for p in novel_variants_result.get("predictors_used", [])]
                    # "N frequency unresolved" WITHOUT SAYING WHY READS AS A
                    # PROPERTY OF THE VARIANTS. With no gnomAD table
                    # installed every variant is unresolvable, and the line
                    # reported "150 predicted damaging · 0 rare/absent with
                    # frequency evidence · 150 frequency unresolved" -- which
                    # invites the reading that 150 variants were looked up and
                    # came back uninformative. Nothing was looked up. The
                    # result already carries `frequency_screen_performed`;
                    # this line simply ignored it.
                    if novel_variants_result.get("screen_counted") is False:        # ledger E-873: a zero here is not a result
                        log(f"  Novel variants (predicted): THE SCREEN COULD NOT COUNT "
                            f"({novel_variants_result.get('n_queried', 0):,} carried variants queried, "
                            f"{novel_variants_result.get('n_table_rows_met', 0):,} predictor-table rows met, "
                            f"{novel_variants_result.get('n_unrecognized_class', 0):,} with a class name not recognized) · "
                            f"no damaging count is given · predictors {preds}")
                    elif (not novel_variants_result.get("frequency_screen_performed")
                          and any(str(x).startswith("gnomAD") for x in novel_variants_result.get("dropped_build_mismatch") or ())):
                        # ledger E-872: a GRCh38 table IS installed and was refused for the genome's build; "no gnomAD table installed" would be untrue here
                        log(f"  Novel variants (predicted): "
                            f"{novel_variants_result['n_predicted_damaging']} predicted damaging · "
                            f"rarity untested: {novel_variants_result.get('frequency_screen_reason')} · "
                            f"predictors {preds}")
                    elif not novel_variants_result.get("frequency_screen_performed"):
                        log(f"  Novel variants (predicted): "
                            f"{novel_variants_result['n_predicted_damaging']} "
                            f"predicted damaging · frequency screen NOT "
                            f"performed (no gnomAD table installed), so "
                            f"rarity is untested rather than unresolved · "
                            f"predictors {preds}")
                    else:
                        log(f"  Novel variants (predicted): "
                            f"{novel_variants_result['n_predicted_damaging']} predicted damaging · "
                            f"{novel_variants_result['n_rare_or_absent_with_evidence']} "
                            f"rare/absent with frequency evidence · "
                            f"{novel_variants_result['n_frequency_unresolved']} "
                            f"frequency unresolved · predictors {preds}")
                else:
                    log(f"  Novel variants: {novel_variants_result.get('reason','n/a')}")
        except Exception as e:
            log(f"  WARNING: Novel-variants module failed: {e}")

    voi_result: dict | None = None
    # (VOI + health economics moved below, after all analysis modules)

    # ── Family planning (reproductive genetics — needs carrier + mt + sex) ──
    family_planning_result: FamilyPlanningResult | None = None
    ctx.save(locals(), ("family_planning_result", "novel_variants_result", "supplement_result", "voi_result",))
