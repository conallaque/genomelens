# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Stage 22 of 29: the main HTML report; then the supplement section, the CIViC evidence section (when that optional pack is installed), the batched interpretation and the reader-text pass are edited into its text before it is written.

Layer: L4 orchestration. The stage body is unchanged from the single-function pipeline; see `pipeline/__init__.py` for the run order."""
from __future__ import annotations

from core.ai_warning import add_to_batched
from pipeline.common import (
    ArtifactKind, _provenance_path, build_html_report, emit_json, emit_text, log, write_failed_categories,
)
from pipeline.context import RunContext
from report.reader_text import reader_text as _reader_text


def _with_civic_section(html: str, report_mode: str, gene_detection_result, snps_df) -> str:
    """The report with CIViC's germline evidence for the variants read in this file (an optional local pack, `core/evidence_packs.py`) as one section before the closing tag, as the
    supplement section is. It is looked up here and stored nowhere. With the pack not installed nothing is read from the file and the report is as it was; a report mode without the
    condition detection section does not hold it; a failure is logged and the report is written without it."""
    from report.assemble import mode_holds
    if not mode_holds(report_mode, "gene_detection"):
        return html
    try:
        from report import evidence_context as _evc
        return _evc.inject_file_evidence(html, _evc.file_evidence_html(_evc.file_matches(gene_detection_result, snps_df)))
    except Exception as e:
        log(f"  WARNING: CIViC evidence section failed: {e}")
        return html


def _with_civic_drug_actions(values, gene_detection_result, snps_df):
    """`values` plus the CIViC drug-response entries for the level A or B items this file's matches hold (`econ.research.drug_action_econ`). The pack not installed, or no match, leaves `values` as it was; a failure is logged."""
    try:
        from econ.pathways.read_scan_value import with_civic_drug_actions
        from econ.research.drug_action_econ import civic_assessments
        from report import evidence_context as _evc
        matches = _evc.file_matches(gene_detection_result, snps_df)
        return with_civic_drug_actions(values, civic_assessments(matches), log) if matches else values
    except Exception as e:
        log(f"  WARNING: the CIViC drug-response values failed: {e}")
        return values


def _read_scan_values(values, pgx_result, args, qc_result, bloodwork_result, roh_result, clinical_variants_result):
    """The read-scan values this report sums into the calculated total, as the run left them plus two entries added here.

    E-840: the VCF's MT-RNR1 call, valued. Owner 2026-12-13: the ROH-adjusted family-planning value, a term of the calculated total only, and only when the run identifies a recessive carrier
    finding or a homozygous recessive finding inside a long run of homozygosity. It is built by the same function that builds the "Other modeled values" row (`roh_relatedness_value.assess`),
    so the two are one figure."""
    from econ.pathways.read_scan_value import person_for_values, with_callset_mtrnr1, with_roh_family_planning
    from econ.pathways.reproductive import roh_relatedness_value as roh_fp
    from report.roh_context import family_planning_triggers
    values = with_callset_mtrnr1(values, pgx_result, person_for_values(args, qc_result, bloodwork_result), log)
    return with_roh_family_planning(values, roh_fp.assess(roh_result, family_planning_triggers(clinical_variants_result, roh_result)), log)


def run(ctx: RunContext):
    """Stage 22 of 29: the main HTML report; then the supplement section, the CIViC evidence section (when that optional pack is installed), the batched interpretation and the reader-text pass are edited into its text before it is written.

    Reads: addiction_genetics_result, ai_results, allergy_result, ancestral_story_result, ancestry_result, ancient_dna_result, apoe_genotype, blood_type_result, bloodwork_result, carrier_result, clinical_variants_result, counseling_result, cross_cat, deep_ancestry_result, detected_build, detox_result, economics_result, environmental_optimization_result, exec_summary, expanded_pgs_result, failed_categories, family_planning_result, gene_detection_result, genetic_age_result, hla_result, holistic_synthesis_result, immunogenetics_result, imputation_info, intelligence_markers_result, interactions_result, interp_result, keratoconus_assessment, life_stage_playbook_result, local_ancestry_result, medications_result, metal_oxidative_result, module_ai, mr_result, mt_result, neurochemistry_result, novel_variants_result, output_path, personal_econ, pgx_result, pgx_sim_result, pharmcat_result, pharmgkb_result, phewas_result, polygenic_traits_result, prs_result, qc_result, read_findings_result, read_scan_values, references_used, reproductive_econ, reproductive_result, reproductive_risk_costs, research_econ_result, roh_result, snps_df, substitution_econ, supplement_result, tier1_results, tnrc18_result, top_drugs_result, traits_result, urologic_result, voi_result, wellness_result, y_result.
    Writes: econ_gate_errors, econ_payload, read_scan_values.
    """
    args = ctx.args
    if "addiction_genetics_result" in ctx:
        addiction_genetics_result = ctx.addiction_genetics_result
    if "ai_results" in ctx:
        ai_results = ctx.ai_results
    if "allergy_result" in ctx:
        allergy_result = ctx.allergy_result
    if "ancestral_story_result" in ctx:
        ancestral_story_result = ctx.ancestral_story_result
    if "ancestry_result" in ctx:
        ancestry_result = ctx.ancestry_result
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
    if "counseling_result" in ctx:
        counseling_result = ctx.counseling_result
    if "cross_cat" in ctx:
        cross_cat = ctx.cross_cat
    if "deep_ancestry_result" in ctx:
        deep_ancestry_result = ctx.deep_ancestry_result
    ancient_dna_result = ctx.ancient_dna_result if "ancient_dna_result" in ctx else None
    read_findings_result = ctx.read_findings_result if "read_findings_result" in ctx else None
    read_scan_values = ctx.read_scan_values if "read_scan_values" in ctx else None
    if "detox_result" in ctx:
        detox_result = ctx.detox_result
    if "economics_result" in ctx:
        economics_result = ctx.economics_result
    if "environmental_optimization_result" in ctx:
        environmental_optimization_result = ctx.environmental_optimization_result
    if "exec_summary" in ctx:
        exec_summary = ctx.exec_summary
    if "expanded_pgs_result" in ctx:
        expanded_pgs_result = ctx.expanded_pgs_result
    if "failed_categories" in ctx:
        failed_categories = ctx.failed_categories
    if "family_planning_result" in ctx:
        family_planning_result = ctx.family_planning_result
    if "gene_detection_result" in ctx:
        gene_detection_result = ctx.gene_detection_result
    if "genetic_age_result" in ctx:
        genetic_age_result = ctx.genetic_age_result
    if "hla_result" in ctx:
        hla_result = ctx.hla_result
    if "holistic_synthesis_result" in ctx:
        holistic_synthesis_result = ctx.holistic_synthesis_result
    if "immunogenetics_result" in ctx:
        immunogenetics_result = ctx.immunogenetics_result
    if "imputation_info" in ctx:
        imputation_info = ctx.imputation_info
    if "interactions_result" in ctx:
        interactions_result = ctx.interactions_result
    if "interp_result" in ctx:
        interp_result = ctx.interp_result
    if "keratoconus_assessment" in ctx:
        keratoconus_assessment = ctx.keratoconus_assessment
    if "life_stage_playbook_result" in ctx:
        life_stage_playbook_result = ctx.life_stage_playbook_result
    if "local_ancestry_result" in ctx:
        local_ancestry_result = ctx.local_ancestry_result
    if "medications_result" in ctx:
        medications_result = ctx.medications_result
    if "metal_oxidative_result" in ctx:
        metal_oxidative_result = ctx.metal_oxidative_result
    if "module_ai" in ctx:
        module_ai = ctx.module_ai
    if "mr_result" in ctx:
        mr_result = ctx.mr_result
    if "mt_result" in ctx:
        mt_result = ctx.mt_result
    if "neurochemistry_result" in ctx:
        neurochemistry_result = ctx.neurochemistry_result
    if "novel_variants_result" in ctx:
        novel_variants_result = ctx.novel_variants_result
    if "output_path" in ctx:
        output_path = ctx.output_path
    if "personal_econ" in ctx:
        personal_econ = ctx.personal_econ
    if "pgx_result" in ctx:
        pgx_result = ctx.pgx_result
    if "pgx_sim_result" in ctx:
        pgx_sim_result = ctx.pgx_sim_result
    if "pharmgkb_result" in ctx:
        pharmgkb_result = ctx.pharmgkb_result
    if "phewas_result" in ctx:
        phewas_result = ctx.phewas_result
    if "polygenic_traits_result" in ctx:
        polygenic_traits_result = ctx.polygenic_traits_result
    if "prs_result" in ctx:
        prs_result = ctx.prs_result
    if "qc_result" in ctx:
        qc_result = ctx.qc_result
    if "references_used" in ctx:
        references_used = ctx.references_used
    if "reproductive_econ" in ctx:
        reproductive_econ = ctx.reproductive_econ
    if "reproductive_result" in ctx:
        reproductive_result = ctx.reproductive_result
    if "reproductive_risk_costs" in ctx:
        reproductive_risk_costs = ctx.reproductive_risk_costs
    research_econ_result = ctx.research_econ_result if "research_econ_result" in ctx else None
    if "roh_result" in ctx:
        roh_result = ctx.roh_result
    if "substitution_econ" in ctx:
        substitution_econ = ctx.substitution_econ
    if "supplement_result" in ctx:
        supplement_result = ctx.supplement_result
    if "tier1_results" in ctx:
        tier1_results = ctx.tier1_results
    if "tnrc18_result" in ctx:
        tnrc18_result = ctx.tnrc18_result
    intelligence_markers_result = None
    if "intelligence_markers_result" in ctx:
        intelligence_markers_result = ctx.intelligence_markers_result
    if "top_drugs_result" in ctx:
        top_drugs_result = ctx.top_drugs_result
    if "traits_result" in ctx:
        traits_result = ctx.traits_result
    if "urologic_result" in ctx:
        urologic_result = ctx.urologic_result
    if "voi_result" in ctx:
        voi_result = ctx.voi_result
    if "wellness_result" in ctx:
        wellness_result = ctx.wellness_result
    if "y_result" in ctx:
        y_result = ctx.y_result

    read_scan_values = _read_scan_values(read_scan_values, pgx_result, args, qc_result, bloodwork_result, roh_result, clinical_variants_result)
    read_scan_values = _with_civic_drug_actions(read_scan_values, gene_detection_result, ctx.snps_df if "snps_df" in ctx else None)
    log("Generating HTML report ...")
    # HOW MUCH OF THE REPORT TO WRITE (external review, 2026-11-24, P1-4): the sections of one report mode; the comprehensive report is the default
    from core.report_modes import DEFAULT_MODE as _DEFAULT_MODE
    from report.assemble import mode_holds as _mode_holds
    report_mode = getattr(args, "report_mode", None) or _DEFAULT_MODE
    html = build_html_report(
        keratoconus_assessment=keratoconus_assessment,
        allergy_result=allergy_result,
        personal_econ=personal_econ,
        # The two arms reported beside the reference case. They were computed
        # and logged for several runs before being rendered, which meant the
        # figures existed only in a terminal line -- present in the pipeline
        # and absent from the report anyone actually reads.
        reproductive_econ=reproductive_econ,
        reproductive_risk_costs=reproductive_risk_costs,
        substitution_econ=substitution_econ,
        tier1_results=tier1_results,
        apoe_genotype=apoe_genotype,
        ai_results=ai_results,
        exec_summary=exec_summary,
        dna_filepath=_provenance_path(args),
        no_ai=args.no_ai,
        model=args.model,
        y_result=y_result,
        mt_result=mt_result,
        cross_cat_synthesis=cross_cat,
        qc_result=qc_result,
        prs_result=prs_result,
        pgx_result=pgx_result,
        pharmcat_result=ctx.pharmcat_result if "pharmcat_result" in ctx else None,
        interactions_result=interactions_result,
        carrier_result=carrier_result,
        traits_result=traits_result,
        counseling_result=counseling_result,
        references_used=references_used,
        imputation_info=imputation_info,
        expanded_pgs_result=expanded_pgs_result,
        ancestry_result=ancestry_result,
        medications_result=medications_result,
        wellness_result=wellness_result,
        hla_result=hla_result,
        roh_result=roh_result,
        bloodwork_result=bloodwork_result,
        local_ancestry_result=local_ancestry_result,
        phewas_result=phewas_result,
        mr_result=mr_result,
        genetic_age_result=genetic_age_result,
        pgx_sim_result=pgx_sim_result,
        reproductive_result=reproductive_result,
        economics_result=economics_result,
        pharmgkb_result=pharmgkb_result,
        top_drugs_result=top_drugs_result,
        metal_oxidative_result=metal_oxidative_result,
        detox_result=detox_result,
        urologic_result=urologic_result,
        deep_ancestry_result=deep_ancestry_result,
        ancient_dna_result=ancient_dna_result,
        read_findings_result=read_findings_result,
        read_scan_values=read_scan_values,
        blood_type_result=blood_type_result,
        immunogenetics_result=immunogenetics_result,
        ancestral_story_result=ancestral_story_result,
        neurochemistry_result=neurochemistry_result,
        holistic_synthesis_result=holistic_synthesis_result,
        addiction_genetics_result=addiction_genetics_result,
        family_planning_result=family_planning_result,
        polygenic_traits_result=polygenic_traits_result,
        tnrc18_result=tnrc18_result,
        intelligence_markers_result=intelligence_markers_result,
        environmental_optimization_result=environmental_optimization_result,
        life_stage_playbook_result=life_stage_playbook_result,
        clinical_variants_result=clinical_variants_result,
        gene_detection_result=gene_detection_result,
        novel_variants_result=novel_variants_result,
        voi_result=voi_result,
        module_ai=module_ai,
        # the research models and the model audit (stage 21): the main report's "Other modeled values" block and its appendix
        research_econ_result=research_econ_result,
        supplements_in_report=bool(supplement_result) and _mode_holds(report_mode, "supplements"),  # written in just below
        report_mode=report_mode, genome_build=ctx.detected_build if "detected_build" in ctx else "",   # B8: the input's build
    )
    # The page a run OPENS is report.html: the supplement stack must render there, not only in supplements.html.
    if supplement_result and _mode_holds(report_mode, "supplements"):
        try:
            from wellness.supplements import inject_report_section as _inject_supp
            html = _inject_supp(html, supplement_result)
        except Exception as e:
            log(f"  WARNING: Supplement section in the main report failed: {e}")

    # A --output path in a directory that does not exist used to surface as a
    # bare FileNotFoundError traceback from open(), after the whole analysis had
    # already run — on a whole genome that is minutes of work discarded at the
    # last write. Create the parent instead; the user named the path, so the
    # intent is unambiguous.
    # BATCHED INTERPRETATION REACHES THE PAGE HERE.
    #
    # Pure presentation over structured output: the fragment is built from
    # the run's schema-validated checkpoints, with no model call, no
    # re-derivation from raw findings, and no parsing of failure prose. A
    # failed interpretation renders as "Interpretation unavailable for this
    # finding" while remaining INTERPRETATION_FAILED in the manifest.
    if interp_result is not None and _mode_holds(report_mode, "batched_interpretation"):
        try:
            from report.batched_interpretation import (
                CSS as _BI_CSS, render_batched_sections)
            _frag = add_to_batched(render_batched_sections(interp_result))     # the AI warning at the top of the block (E-985)
            _style = f"<style>{_BI_CSS}</style>"
            if "</body>" in html:
                html = html.replace("</body>", _style + _frag + "</body>", 1)
            else:
                html = html + _style + _frag
            log("  Batched interpretation rendered into the report")
        except Exception as e:
            # The report still ships. A rendering failure must not silently
            # look like an absence of findings, so it is logged loudly.
            log(f"  WARNING: batched interpretation render failed: {e}")

    html = _with_civic_section(html, report_mode, gene_detection_result, ctx.snps_df if "snps_df" in ctx else None)
    html = _reader_text(html)
    emit_text(output_path, html, writer_id="pipeline.main_report",
              artifact_kind=ArtifactKind.HTML_REPORT)

    log(f"  Report saved: {output_path}")

    # The screen's full result, machine-readable, beside the report (same trust as the report it accompanies).
    if gene_detection_result is not None:
        emit_json(output_path.parent / "gene_detection.json", gene_detection_result, indent=2, default=str,
                  writer_id="pipeline.gene_detection", artifact_kind=ArtifactKind.JSON_PAYLOAD)
    if keratoconus_assessment is not None:
        emit_json(output_path.parent / "keratoconus.json", keratoconus_assessment, indent=2, default=str,
                  writer_id="pipeline.keratoconus", artifact_kind=ArtifactKind.JSON_PAYLOAD)
    if allergy_result is not None:
        emit_json(output_path.parent / "allergy.json", allergy_result, indent=2, default=str,
                  writer_id="pipeline.allergy", artifact_kind=ArtifactKind.JSON_PAYLOAD)

    # Persist the list of categories whose AI didn't fully succeed (always
    # overwrites — an empty list means the last run was clean) so the user
    # can re-run just those via `python analyze.py --retry-failed`.
    if not args.no_ai:
        write_failed_categories(
            failed_categories,
            model=args.model,
            report_path=output_path,
            dna_file=args.dna_file,
        )

    # ── Report consistency gate ─────────────────────────────────────────────
    # ERROR -> no PDF. A contradiction published as a polished document is worse
    # than no document: the polish is what makes it convincing. Warnings and
    # info findings never block — a valid but conceptually different number is
    # not an error, and suppressing those would train the gate to be ignored.
    #
    # personal_econ is computed here rather than at its rendering site further
    # down, because the gate has to run before the first PDF is written and the
    # per-finding net-cash identity cannot be checked without it. The rendering
    # block below reuses this value instead of recomputing it.
    econ_gate_errors: list[dict] = []
    econ_payload = None
    ctx.save(locals(), ("econ_gate_errors", "econ_payload", "read_scan_values",))
