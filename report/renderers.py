# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Re-export shim: the report section builders now live in `report/pages/`, `report/components/` and
`report/assemble.py`.

Layer: L3 presentation. Restructure Phase 4a moved every function and constant that was defined here, verbatim, into
those modules. This module keeps `from report.renderers import X` and `report.renderers.X` working for every name it
used to provide. New code should import from the module that defines the name (see `report/README.md`).
"""

# ruff: noqa: F401  (every import here is a re-export)
from __future__ import annotations

from report.components.shared import (
    APOE_INFO, CATEGORY_ORDER, POOLED_NMB_ID, Path, REPORT_VERSION, VOI_ID, _ILLUSTRATIVE_ATTR,
    build_category_map, build_gene_detection_html, build_stamp, build_urologic_detection_html,
    carries_risk_copies, claim_qualified, datetime, dosage_sort_key, level_class, math, ordinal, re,
    render_chromosome_painting_svg, render_ideogram_svg, unresolved_dosage_count,
)
from report.components.html import (
    _CONF_LABELS, _allele, _bar, _cat_id, _completeness, _confidence_badge, _confidence_words, _draw_band,
    _esc, _fmt_qaly, _local_inference_sentence, _never_false_zero, _patch_ai_section_in_html,
    _prepend_ai_interpretation, _privacy_statement, _th, md_to_html, risk_indicator, significance_badge,
)
from report.pages.haplogroups import (
    Y_ANCIENT_DNA_REFS, build_mtdna_html, build_ydna_ancient_block, build_ydna_html,
)
from report.pages.qc import (
    _panel_callability_html, _sex_provenance, build_qc_html,
)
from report.pages.polygenic import (
    BIOAGE_MODEL_ID, _absolute_risk_html, build_biological_age_html, build_expanded_pgs_html,
    build_genetic_age_html, build_mr_html, build_phewas_html, build_polygenic_traits_html, build_prs_html,
    build_traits_html,
)
from report.pages.pgx import (
    _build_drug_database_html, _build_novelty_panels_html, _drug_list_caveat_html, build_interactions_html,
    build_medications_html, build_pgx_html, build_pgx_sim_html, build_pharmgkb_html, build_top_drugs_html,
)
from report.pages.carrier import (
    _EVIDENCE_LABEL, _evidence_cell, _evidence_phrase, _negative_basis, build_carrier_html,
    build_counseling_html,
)
from report.pages.clinical import (
    _GENE_STATE_LABEL, _WATCH_SHOWN, _gene_status_html, _literature_dossier_html, _watch_stars,
    _watchlist_html, build_clinical_variants_html, build_imputation_html, build_keratoconus_html,
    build_novel_variants_html, build_references_html,
)
from report.pages.ancestry import (
    _build_crosscheck_html, build_ancestral_story_html, build_ancestry_html, build_blood_type_html,
    build_deep_ancestry_html, build_local_ancestry_html,
)
from report.pages.roh import (
    _roh_empty_row, _roh_params_html, _roh_stats_html, _roh_table_caption, build_roh_html,
)
from report.pages.wellness import (
    _DETOX_IMPACT_STYLE, build_addiction_genetics_html, build_detox_html,
    build_environmental_optimization_html, build_hla_html, build_holistic_synthesis_html,
    build_immunogenetics_html, build_life_stage_playbook_html, build_metal_oxidative_html,
    build_neurochemistry_html, build_urologic_html, build_wellness_html,
)
from report.pages.family import (
    _ancestry_basis, _fp_cost_line, _repro_basis_prose, _repro_gene_cell, _repro_headline,
    _reproductive_cost_html, build_family_planning_html, build_reproductive_html, build_separate_arms_html,
)
from report.pages.economics.pooled import (
    _assumption_dominance_note, _ceac_svg, _render_decision_layer, _render_plain_summary,
    _render_pooled_economics, _render_wgs_decision,
)
from report.pages.economics.voi import (
    _build_personalized_voi_html, build_voi_html,
)
from report.pages.economics.categories import (
    CANONICAL_ECON_SLOT, PERSON_NMB_NOTE, PERSON_VALUE_TEXT, _cat_get, _null_evidence, _null_health,
    _plain_status, _pooled_horizon_note, economic_category_badge, economic_category_parts, has_payer_cost,
    person_cost_terms, person_perspective_sum_note, qualified_headline_parts, render_economic_categories,
    strict_test_label,
)
from report.pages.economics.summary import (
    render_canonical_economic_summary, render_modeled_total_section,
)
from report.pages.economics.tables import (
    _econ_disposition_cell, _pgx_qualification_html, _qualification_cell, build_economics_html,
    build_finding_routing_html, build_qualified_economics_html, economic_entity_key,
)
from report.assemble import (
    build_html_report,
)


# The modules that were `report/renderers.py`, in order. Checks that read the renderer's source text (tests, and
# `core.personal_readiness`) read these: this shim's own text would let an absence check pass without looking.
SOURCE_MODULES = (
    "report.components.shared",
    "report.components.html",
    "report.pages.haplogroups",
    "report.pages.qc",
    "report.pages.polygenic",
    "report.pages.pgx",
    "report.pages.carrier",
    "report.pages.clinical",
    "report.pages.ancestry",
    "report.pages.roh",
    "report.pages.wellness",
    "report.pages.family",
    "report.pages.economics.pooled",
    "report.pages.economics.voi",
    "report.pages.economics.categories",
    "report.pages.economics.summary",
    "report.pages.economics.tables",
    "report.components.report_css",
    "report.assemble",
)


def source_files():
    """The files that were `report/renderers.py`, in `SOURCE_MODULES` order."""
    import importlib
    return [Path(importlib.import_module(m).__file__) for m in SOURCE_MODULES]


def source_text() -> str:
    """The source of every module that was `report/renderers.py`, joined in `SOURCE_MODULES` order."""
    return "".join(p.read_text(encoding="utf-8") for p in source_files())
