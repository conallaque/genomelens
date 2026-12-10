#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""
DNA Analysis Tool — Local, Privacy-First
Two-tier analysis: deterministic SNP lookup + local Ollama AI interpretation.
Usage: python analyze.py /path/to/raw_dna_file.csv [--no-ai] [--model MODEL]
"""

import datetime
import json
import re
import os
import sys
import time
from collections import defaultdict
from pathlib import Path

# The entry point. Everything this file used to define now lives in the layer it belongs to (see
# ARCHITECTURE.md); it is re-exported here so `analyze.X` keeps working for tools and tests.
from pipeline.modules import (
    PROFESSIONAL_MODULES_LOADED, analyze_addiction_genetics, analyze_ancestral_story, analyze_ancestry,
    analyze_blood_type, analyze_clinical_variants, analyze_deep_ancestry, analyze_detox,
    analyze_environmental_optimization, analyze_exercise, analyze_expanded_pgs, analyze_family_planning,
    analyze_gene_detection, analyze_genetic_age, analyze_gut_health, analyze_health_economics, analyze_hla,
    analyze_holistic_synthesis, analyze_immunogenetics, analyze_life_stage_playbook, analyze_local_ancestry,
    analyze_medications, analyze_metal_oxidative, analyze_mr, analyze_mt_haplogroup, analyze_multi_person,
    analyze_neurochemistry, analyze_novel_variants, analyze_nutrition, analyze_personal_economics,
    analyze_phewas, analyze_polygenic_traits, analyze_reproductive, analyze_urologic,
    analyze_value_of_information, analyze_wellness, analyze_y_haplogroup, build_carrier_report,
    build_emergency_card, build_personalized_plan, build_supplement_stack, clinical_marker_value,
    compare_bloodwork, detect_roh, diff_runs, export_fhir, generate_narrative_report, html_to_pdf,
    imputation_available, impute_genotypes, pdf_backend_available, render_bloodwork_html, render_carrier_html,
    render_chromosome_painting_svg, render_diff_text, render_economic_analysis_html, render_exercise_html,
    render_ideogram_svg, render_multi_person_html, render_nutrition_html, render_plan_html,
    render_supplements_html, run_chat, simulate_pgx, smart_html_to_pdf, weasyprint_available,
)
import pipeline.modules as _modules

# Bound only when its guarded import succeeded (or, for _MODULE_LOAD_ERROR, failed), as before.
for _name in (
        "_MODULE_LOAD_ERROR", "analyze_carriers", "analyze_pgx", "analyze_polygenic_scores",
        "collect_references_used", "detect_interactions", "evaluate_counseling_triggers", "get_reference",
        "level_class", "predict_traits", "run_qc",
):
    if hasattr(_modules, _name):
        globals()[_name] = getattr(_modules, _name)
from core.artifact_emission import ArtifactKind, emit_json, emit_text
from core.console import log
from core.paths import SCRIPT_DIR
from core.version import REPORT_VERSION
from core.categories import CATEGORY_ORDER, build_category_map
from core.tier1 import (
    APOE_INFO, DB_PATH, REF_ORIENTATION_CRITICAL_CATEGORIES, curated_row_is_orientable, determine_apoe,
    load_snp_database, parse_dna_file, tier1_lookup,
)
from core.ollama import AI_NUM_CTX, OLLAMA_MODEL, OLLAMA_URL, call_ollama, strip_reasoning
from interpret.legacy.categories import (
    AI_BATCH_MAX, AI_BATCH_MIN, CATEGORY_PROMPTS, FAILED_CATEGORIES_PATH, _build_category_prompt,
    _run_category_ai_with_batching, _split_evenly, _split_into_batches, cross_category_synthesis,
    retry_failed_categories, tier2_analysis, write_failed_categories,
)
from interpret.legacy.module_ai import (
    _AI_GUARDRAILS, _MODULE_AI_SPECS, _SAFE_NUMS, _build_module_context, _extract_numbers, _ground_ai_output,
    ai_interpret_modules,
)


# ── HTML helpers ──────────────────────────────────────────────────────────────

# ── Renderers ────────────────────────────────────────────────────────────────
# V8 extraction — the 3 038 lines that previously lived here (md_to_html,
# significance_badge, risk_indicator, Y_ANCIENT_DNA_REFS, 23 build_*_html
# functions, and build_html_report) now live in renderers.py.
#
# An eager re-export from this module was the source of a hard circular-
# import deadlock when analyze.py runs as a script — renderers needs
# analyze's CATEGORY_ORDER / APOE_INFO / build_category_map at module-load
# time, and `from renderers import …` here would re-enter analyze before
# those names existed in the second-load. Internal callers
# (pipeline.run_pipeline) now import directly from renderers; the
# back-compat shim below is a *lazy* attribute hook so legacy external
# code doing `from analyze import build_html_report` still works without
# the eager-load cycle.
_RENDERER_NAMES = frozenset({
    "Y_ANCIENT_DNA_REFS", "_cat_id", "_esc", "_patch_ai_section_in_html",
    "md_to_html", "risk_indicator", "significance_badge",
    "build_ancestry_html", "build_carrier_html", "build_counseling_html",
    "build_expanded_pgs_html", "build_genetic_age_html", "build_hla_html",
    "build_html_report", "build_imputation_html", "build_interactions_html",
    "build_economics_html",
    "build_local_ancestry_html", "build_medications_html", "build_mr_html",
    "build_mtdna_html", "build_pgx_html", "build_pgx_sim_html",
    "build_phewas_html", "build_prs_html", "build_qc_html",
    "build_references_html", "build_reproductive_html", "build_roh_html",
    "build_traits_html", "build_wellness_html",
    "build_ydna_ancient_block", "build_ydna_html",
})


def __getattr__(name):
    """Lazy back-compat: resolve renderer names on first access only."""
    if name in _RENDERER_NAMES:
        from report import renderers
        return getattr(renderers, name)
    raise AttributeError(f"module 'analyze' has no attribute {name!r}")



# ── Main ──────────────────────────────────────────────────────────────────────

def main(argv=None) -> None:
    # V7: parser lives in cli.py — this lets the parser be tested and the
    # `dna-analyze` console-script entry point use a small, focused module.
    from cli import build_parser
    parser = build_parser()
    args = parser.parse_args(argv)
    # An installed copy runs only with GENOMELENS_HOME set (core/paths.py): it never keeps a person's data in its install
    # folder. A checkout is unaffected. After parsing, so --help still works.
    from core.paths import require_home
    require_home()

    _ls = getattr(args, "licensed_sources", None)
    if _ls == "on" and getattr(args, "commercial_safe", False):
        log("ERROR: --licensed-sources on and --commercial-safe contradict each other: one admits non-commercial data, the other forbids it.")
        sys.exit(2)
    if _ls in ("on", "off"):
        os.environ["GENOMELENS_BUILD"] = "personal" if _ls == "on" else "commercial"
    if os.environ.get("GENOMELENS_BUILD", "commercial").strip().lower() in ("research", "personal", "noncommercial"):
        log("Licensed sources: ON (personal, non-commercial use). This report includes data licensed CC BY-SA / no-sale (for example the drug-gene guideline database). "
            "Do not sell, publish or share it commercially.")
    from core.sv_calls import check_explicit_paths
    _bad = check_explicit_paths({"--cnv-vcf": getattr(args, "cnv_vcf", None), "--sv-vcf": getattr(args, "sv_vcf", None),
                                 "--smn-calls": getattr(args, "smn_calls", None),
                                 "--hla-typing": getattr(args, "hla_typing", None), "--copy-number": getattr(args, "copy_number", None)})
    if _bad:
        # An optional input that is not there must not stop a run that can otherwise finish: say so loudly, drop it, and carry on. The report then reads small variants only
        # (the urologic and condition sections say "deletions not assessed"), which is exactly what it can honestly claim without the file.
        for line in _bad:
            log(f"WARNING: {line} Continuing WITHOUT it: "
                + ("no SMN1 copy number will be read in this run." if line.startswith("--smn-calls")
                   else "no HLA typing will be used, so HLA-associated drug hypersensitivity is reported as not assessable." if line.startswith("--hla-typing")
                   else "no validated copy-number result will be used, so copy-number conditions are reported as not assessable." if line.startswith("--copy-number")
                   else "no copy-number or structural calls will be read in this run."))
        if getattr(args, "cnv_vcf", None) and not os.path.exists(args.cnv_vcf):
            args.cnv_vcf = None
        if getattr(args, "sv_vcf", None) and not os.path.exists(args.sv_vcf):
            args.sv_vcf = None
        if getattr(args, "smn_calls", None) and not os.path.exists(args.smn_calls):
            args.smn_calls = None
        if getattr(args, "hla_typing", None) and not os.path.exists(args.hla_typing):
            args.hla_typing = None
        if getattr(args, "copy_number", None) and not os.path.exists(args.copy_number):
            args.copy_number = None
    # A run from reads (core/fastq_input.py): an R1 FASTQ is aligned and then called; an alignment given as the main input
    # (lane B's B4, 2026-11-23) is called. Either way the pipeline then runs on the variant file with the alignment
    # attached as --bam, so a --bam given as well would be dropped without a word: refused instead.
    from core import fastq_input as _fq
    main_input = getattr(args, "dna_file", None)
    prepare = _fq.prepare if _fq.is_fastq(main_input) else _fq.prepare_from_bam if _fq.is_alignment(main_input) else None
    if prepare is not None and getattr(args, "bam", None) and os.path.abspath(args.bam) != os.path.abspath(main_input):
        log(f"ERROR: {os.path.basename(main_input)} is a run from reads, which attaches the alignment it calls from, so "
            f"--bam {os.path.basename(args.bam)} would be ignored. Drop --bam, or give the variant file as the main input "
            "with --bam.")
        sys.exit(2)
    if prepare is not None:
        try:
            args = prepare(args, log=log)
        except _fq.FastqInputError as e:
            log(f"ERROR: {e}")
            sys.exit(2)

    # V8: orchestration body lives in pipeline.run_pipeline.
    # analyze.main() is now a thin shim — parser + delegation.
    from pipeline import run_pipeline
    rc = run_pipeline(args)
    if rc:
        sys.exit(rc)

if __name__ == "__main__":
    main()
