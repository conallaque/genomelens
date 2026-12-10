# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Restructure Phase 7: the group each standalone tool moves into (`tools/<group>/<name>.py`). The builders group is not named
`build`, because `.gitignore` ignores every `build/` directory.

Layer: outside the product (developer tooling). Read by `tools/dev/move_modules.py --tools-group GROUP`. Each old
`tools/<name>.py` becomes an alias, so `python -m tools.<name>`, `python tools/<name>.py` and `import tools.<name>` keep
working. The aliases already at the top of `tools/` (`compare`, `multi_person`, `cohort_simulator`) point into the
product and stay where they are.
"""

DESCRIPTION = {
    "builders": "Builders and refreshers: regenerate the vendored data and registries under data/ from their sources.",
    "audit": "Audits: measure and classify what the engine produces (coverage, ledgers, validation tables, PMIDs).",
    "dev": "Repository integrity and restructure tooling: ratchets, mutation gates, the privacy guard, reachability.",
    "release": "Release and readiness: build the commercial and public trees, preflight a personal run.",
    "demo": "Synthetic people, cohorts and demos (never a real person's data).",
    "benchmark": "Benchmarks against public truth sets and published models.",
    "research": "One-off research analyses and dossiers behind specific modeling decisions.",
    "run": "Utilities used alongside a run: chat, Q&A, FASTQ to BAM, lab PDFs.",
}

GROUPS = {
    "builders": [
        "add_pediatric_condition", "allergy_inventory", "build_allele_reconciliation", "build_allergy_registry",
        "build_gene_detection_data", "build_mt_reference", "build_nhanes_lipid_prior", "build_pediatric_age_rules",
        "build_pediatric_citations", "build_pediatric_models", "build_pgs_af_sidecar", "build_roh_backbone",
        "build_rsid_coordinates", "build_urologic_conditions", "build_urologic_hpo", "compile_urologic_evidence",
        "install_pinned_tool", "merge_pediatric_dossier", "pin_ssa_life_table", "refresh_clinvar_variants",
        "refresh_dbsnp_alleles", "refresh_rsid_map", "resolve_multiallelic_intent", "sync_pediatric_wiring",
        "uro_readings",
    ],
    "audit": [
        "ai_contribution", "audit_coordinate_quality", "audit_research_grade", "classify_benefit_ids",
        "classify_carrier_pathways", "classify_ref_alt_swaps", "coverage_frontier_v2", "coverage_frontier_v3",
        "coverage_frontier_v4", "coverage_frontier_v5", "d15_ledger_audit", "dependency_licences", "econ_gates",
        "econ_large_values", "econ_parity", "economic_coverage_frontier", "economic_numeric_coverage",
        "economics_backlog", "economics_dossier", "partner_disclosure_scan", "portfolio_closure",
        "reconcile_carrier_economics", "two_layer_reconciliation", "validation_matrix", "verify_pediatric_research",
        "verify_pmids",
    ],
    "dev": ["mutation_gate", "phenoage_mutation_gate", "privacy_guard", "production_reachability"],
    "release": [
        "build_case_result", "build_commercial_release", "build_public_benchmark_package", "capture_public_screenshot",
        "personal_readiness", "personal_run_preflight", "synthetic_release_candidate",
    ],
    "demo": [
        "couple_genotypes", "couple_screen", "disposition_fixture", "econ_reference_scenario", "hfe_state_demo",
        "lifecourse_archetypes", "make_synthetic_allergy_wgs", "monetization_panel", "multimodal_benchmark", "run_pilot", "synthetic_cohort",
    ],
    "benchmark": [
        "hg002_array", "hg002_concordance", "hg002_truth", "integration_benchmark", "lynch_published_check",
        "lynch_published_fixture", "validate_hard_genes", "validate_roh_backbone", "wgs_parity",
    ],
    "research": [
        "ai_claude_pass", "archetype_scorecard", "blocked_pathway_dossier", "brca1_background_bias",
        "cea_excel_export", "keratoconus_impact", "literature_dossier", "mortality_sensitivity",
        "pediatric_col2a1_yield", "pediatric_gate_lists", "pediatric_hfe_report", "pediatric_scenario_harms",
        "pediatric_stickler_col2a1_analysis", "proposal_ledger", "rank_pediatric_assumptions",
        "ryr1_worked_comparison",
    ],
    "run": ["bloodwork_from_pdf", "chat", "fastq_to_bam", "interactive", "pdf_text"],
}

#: Batches, in the order they move (dev last: the commit hook runs tools.privacy_guard).
ORDER = ("research", "benchmark", "demo", "builders", "audit", "release", "run", "dev")
