# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The guarded import of every analysis module the pipeline calls (moved verbatim from `analyze.py`).

Layer: L4 orchestration (it imports the analysis, economics and report layers). An optional module that
cannot be imported leaves its names as `None`, so a missing optional dependency degrades one section
instead of stopping the run. `PROFESSIONAL_MODULES_LOADED` says whether the core analysis modules loaded;
`_MODULE_LOAD_ERROR` exists only when they did not.
"""
# ruff: noqa: F401  (every import here is used by the pipeline through this module)

from typing import TYPE_CHECKING

# Re-exported, not used in this module: pipeline.py imports the whole module
# surface from analyze. An unused-import autofix removed this line and the
# pipeline stopped starting, while all 749 tests still passed — the suite
# imports the modules directly and never exercises the facade.
from ancestry.y_haplogroup import analyze_y_haplogroup

#: Every guarded import below that failed: {module: "ErrorType: message"}. A guard keeps a missing optional extra
#: (a PDF backend, a third-party library) from stopping the run, but it must not hide a broken module of this
#: program: stage 1 logs each entry, and `tests/unit/test_guarded_imports.py` fails when one of this program's own
#: modules is in it. Before 2026-11-14 a failure here left the names as `None` and said nothing.
IMPORT_FAILURES: dict[str, str] = {}


def _failed(exc: ImportError) -> None:
    """Record a guarded import that failed (the module it named, or the error's text when it names none)."""
    IMPORT_FAILURES[getattr(exc, "name", None) or str(exc)] = f"{type(exc).__name__}: {exc}"


if TYPE_CHECKING:
    # For mypy only (these lines never run): each name that a failed import below leaves as None, typed as its
    # function or None. mypy types a name from its first binding. Without these lines that is the import inside
    # the `try`, so mypy would treat the name as always callable and pass a call made without a None check.
    from collections.abc import Callable

    import ancestry.ancient_dna
    import ancestry.deep
    import ancestry.local
    import ancestry.mt_haplogroup
    import ancestry.pca
    import ancestry.story
    import core.emergency_card
    import core.fhir_export
    import core.imputation
    import core.pdf_export
    import econ.totals.health_economics
    import econ.voi.value_of_information
    import pgx.hla
    import pgx.medications
    import pgx.simulation
    import report.compare
    import report.multi_person
    import report.narrative
    import report.pages.ancient_dna
    import report.pages.economics.personal_sheet
    import report.personalized_plan
    import risk.clinical_variants
    import risk.family_planning
    import risk.gene_detection
    import risk.mendelian_randomization
    import risk.novel_variants
    import risk.pgs_catalog
    import risk.phewas
    import risk.polygenic_traits
    import risk.reproductive
    import risk.roh
    import tools.run.chat
    import wellness.addiction_genetics
    import wellness.blood_type
    import wellness.bloodwork
    import wellness.core
    import wellness.detox
    import wellness.environmental_optimization
    import wellness.exercise
    import wellness.genetic_age
    import wellness.gut_health
    import wellness.holistic_synthesis
    import wellness.immunogenetics
    import wellness.life_stage_playbook
    import wellness.metal_oxidative
    import wellness.neurochemistry
    import wellness.nutrition
    import wellness.supplements
    import wellness.urologic

    def _optional[**P, R](function: Callable[P, R]) -> Callable[P, R] | None:
        """`function`, typed as possibly None: a name that a guarded import may leave as None."""
        return function

    analyze_mt_haplogroup = _optional(ancestry.mt_haplogroup.analyze_mt_haplogroup)
    imputation_available = _optional(core.imputation.imputation_available)
    impute_genotypes = _optional(core.imputation.impute_genotypes)
    analyze_expanded_pgs = _optional(risk.pgs_catalog.analyze_expanded_pgs)
    analyze_ancestry = _optional(ancestry.pca.analyze_ancestry)
    html_to_pdf = _optional(core.pdf_export.html_to_pdf)
    smart_html_to_pdf = _optional(core.pdf_export.smart_html_to_pdf)
    analyze_medications = _optional(pgx.medications.analyze_medications)
    analyze_family_planning = _optional(risk.family_planning.analyze_family_planning)
    build_carrier_report = _optional(risk.family_planning.build_carrier_report)
    render_carrier_html = _optional(risk.family_planning.render_carrier_html)
    run_chat = _optional(tools.run.chat.run_chat)
    diff_runs = _optional(report.compare.diff_runs)
    render_diff_text = _optional(report.compare.render_diff_text)
    analyze_wellness = _optional(wellness.core.analyze_wellness)
    analyze_hla = _optional(pgx.hla.analyze_hla)
    detect_roh = _optional(risk.roh.detect_roh)
    render_ideogram_svg = _optional(risk.roh.render_ideogram_svg)
    analyze_local_ancestry = _optional(ancestry.local.analyze_local_ancestry)
    render_chromosome_painting_svg = _optional(ancestry.local.render_chromosome_painting_svg)
    analyze_phewas = _optional(risk.phewas.analyze_phewas)
    analyze_mr = _optional(risk.mendelian_randomization.analyze_mr)
    analyze_genetic_age = _optional(wellness.genetic_age.analyze_genetic_age)
    simulate_pgx = _optional(pgx.simulation.simulate_pgx)
    analyze_reproductive = _optional(risk.reproductive.analyze_reproductive)
    build_emergency_card = _optional(core.emergency_card.build_emergency_card)
    generate_narrative_report = _optional(report.narrative.generate_narrative_report)
    clinical_marker_value = _optional(wellness.bloodwork.clinical_marker_value)
    compare_bloodwork = _optional(wellness.bloodwork.compare_bloodwork)
    render_bloodwork_html = _optional(wellness.bloodwork.render_bloodwork_html)
    build_supplement_stack = _optional(wellness.supplements.build_supplement_stack)
    render_supplements_html = _optional(wellness.supplements.render_supplements_html)
    analyze_exercise = _optional(wellness.exercise.analyze_exercise)
    render_exercise_html = _optional(wellness.exercise.render_exercise_html)
    analyze_nutrition = _optional(wellness.nutrition.analyze_nutrition)
    render_nutrition_html = _optional(wellness.nutrition.render_nutrition_html)
    export_fhir = _optional(core.fhir_export.export_fhir)
    build_personalized_plan = _optional(report.personalized_plan.build_personalized_plan)
    render_plan_html = _optional(report.personalized_plan.render_plan_html)
    analyze_health_economics = _optional(econ.totals.health_economics.analyze_health_economics)
    analyze_personal_economics = _optional(econ.totals.health_economics.analyze_personal_economics)
    render_economic_analysis_html = _optional(report.pages.economics.personal_sheet.render_economic_analysis_html)
    analyze_metal_oxidative = _optional(wellness.metal_oxidative.analyze_metal_oxidative)
    analyze_detox = _optional(wellness.detox.analyze_detox)
    analyze_urologic = _optional(wellness.urologic.analyze_urologic)
    analyze_gut_health = _optional(wellness.gut_health.analyze_gut_health)
    analyze_deep_ancestry = _optional(ancestry.deep.analyze_deep_ancestry)
    analyze_blood_type = _optional(wellness.blood_type.analyze_blood_type)
    analyze_immunogenetics = _optional(wellness.immunogenetics.analyze_immunogenetics)
    analyze_ancestral_story = _optional(ancestry.story.analyze_ancestral_story)
    analyze_ancient_dna = _optional(ancestry.ancient_dna.analyze_ancient_dna)
    render_ancient_dna_html = _optional(report.pages.ancient_dna.render_ancient_dna_html)
    analyze_neurochemistry = _optional(wellness.neurochemistry.analyze_neurochemistry)
    analyze_holistic_synthesis = _optional(wellness.holistic_synthesis.analyze_holistic_synthesis)
    analyze_addiction_genetics = _optional(wellness.addiction_genetics.analyze_addiction_genetics)
    analyze_polygenic_traits = _optional(risk.polygenic_traits.analyze_polygenic_traits)
    analyze_environmental_optimization = _optional(wellness.environmental_optimization.analyze_environmental_optimization)
    analyze_life_stage_playbook = _optional(wellness.life_stage_playbook.analyze_life_stage_playbook)
    analyze_clinical_variants = _optional(risk.clinical_variants.analyze_clinical_variants)
    analyze_gene_detection = _optional(risk.gene_detection.analyze_gene_detection)
    analyze_novel_variants = _optional(risk.novel_variants.analyze_novel_variants)
    analyze_value_of_information = _optional(econ.voi.value_of_information.analyze_value_of_information)
    analyze_multi_person = _optional(report.multi_person.analyze_multi_person)
    render_multi_person_html = _optional(report.multi_person.render_multi_person_html)


try:
    from ancestry.mt_haplogroup import analyze_mt_haplogroup
except ImportError as _exc:
    _failed(_exc)
    analyze_mt_haplogroup = None

# Professional-grade analysis modules
try:
    from core.qc import run_qc
    from core.references import collect_references_used, get_reference, level_class
    from pgx.core import analyze_pgx
    from pgx.interactions import detect_interactions
    from report.counseling import evaluate_counseling_triggers
    from risk.carrier import analyze_carriers
    from risk.prs import analyze_polygenic_scores
    from risk.traits import predict_traits
    PROFESSIONAL_MODULES_LOADED = True
except ImportError as _e:
    _failed(_e)
    PROFESSIONAL_MODULES_LOADED = False
    _MODULE_LOAD_ERROR = str(_e)

# v3 modules (graceful degradation when missing)
try:
    from core.imputation import imputation_available, impute_genotypes
except ImportError as _exc:
    _failed(_exc)
    impute_genotypes = None
    imputation_available = None
try:
    from risk.pgs_catalog import analyze_expanded_pgs
except ImportError as _exc:
    _failed(_exc)
    analyze_expanded_pgs = None
try:
    from ancestry.pca import analyze_ancestry
except ImportError as _exc:
    _failed(_exc)
    analyze_ancestry = None
try:
    from core.pdf_export import (
        html_to_pdf,
        pdf_backend_available,
        smart_html_to_pdf,
        weasyprint_available,
    )
except ImportError as _exc:
    _failed(_exc)
    html_to_pdf = None
    smart_html_to_pdf = None
    def weasyprint_available() -> bool:
        return False
    def pdf_backend_available() -> bool:
        return False
try:
    from pgx.medications import analyze_medications
except ImportError as _exc:
    _failed(_exc)
    analyze_medications = None
try:
    from risk.family_planning import (
        analyze_family_planning,
        build_carrier_report,
        render_carrier_html,
    )
except ImportError as _exc:
    _failed(_exc)
    build_carrier_report = None
    render_carrier_html = None
    analyze_family_planning = None
try:
    from tools.run.chat import run_chat
except ImportError as _exc:
    _failed(_exc)
    run_chat = None
try:
    from report.compare import diff_runs, render_diff_text
except ImportError as _exc:
    _failed(_exc)
    diff_runs = None
    render_diff_text = None
try:
    from wellness.core import analyze_wellness
except ImportError as _exc:
    _failed(_exc)
    analyze_wellness = None

# V5 modules
try:
    from pgx.hla import analyze_hla
except ImportError as _exc:
    _failed(_exc)
    analyze_hla = None
try:
    from risk.roh import detect_roh, render_ideogram_svg
except ImportError as _exc:
    _failed(_exc)
    detect_roh = None
    render_ideogram_svg = None
try:
    from ancestry.local import analyze_local_ancestry, render_chromosome_painting_svg
except ImportError as _exc:
    _failed(_exc)
    analyze_local_ancestry = None
    render_chromosome_painting_svg = None
try:
    from risk.phewas import analyze_phewas
except ImportError as _exc:
    _failed(_exc)
    analyze_phewas = None
try:
    from risk.mendelian_randomization import analyze_mr
except ImportError as _exc:
    _failed(_exc)
    analyze_mr = None
try:
    from wellness.genetic_age import analyze_genetic_age
except ImportError as _exc:
    _failed(_exc)
    analyze_genetic_age = None
try:
    from pgx.simulation import simulate_pgx
except ImportError as _exc:
    _failed(_exc)
    simulate_pgx = None
try:
    from risk.reproductive import analyze_reproductive
except ImportError as _exc:
    _failed(_exc)
    analyze_reproductive = None
try:
    from core.emergency_card import build_emergency_card
except ImportError as _exc:
    _failed(_exc)
    build_emergency_card = None
try:
    from report.narrative import generate_narrative_report
except ImportError as _exc:
    _failed(_exc)
    generate_narrative_report = None
try:
    from wellness.bloodwork import (clinical_marker_value, compare_bloodwork,
                                    render_bloodwork_html)
except ImportError as _exc:
    _failed(_exc)
    clinical_marker_value = None
    compare_bloodwork = None
    render_bloodwork_html = None
try:
    from wellness.supplements import build_supplement_stack, render_supplements_html
except ImportError as _exc:
    _failed(_exc)
    build_supplement_stack = None
    render_supplements_html = None
try:
    from wellness.exercise import analyze_exercise, render_exercise_html
except ImportError as _exc:
    _failed(_exc)
    analyze_exercise = None
    render_exercise_html = None
try:
    from wellness.nutrition import analyze_nutrition, render_nutrition_html
except ImportError as _exc:
    _failed(_exc)
    analyze_nutrition = None
    render_nutrition_html = None
try:
    from core.fhir_export import export_fhir
except ImportError as _exc:
    _failed(_exc)
    export_fhir = None
try:
    from report.personalized_plan import build_personalized_plan, render_plan_html
except ImportError as _exc:
    _failed(_exc)
    build_personalized_plan = None
    render_plan_html = None
try:
    from econ.totals.health_economics import analyze_health_economics
except ImportError as _exc:
    _failed(_exc)
    analyze_health_economics = None
try:
    from econ.totals.health_economics import analyze_personal_economics
except ImportError as _exc:
    _failed(_exc)
    analyze_personal_economics = None
try:
    from report.pages.economics.personal_sheet import render_economic_analysis_html
except ImportError as _exc:
    _failed(_exc)
    render_economic_analysis_html = None
try:
    from wellness.metal_oxidative import analyze_metal_oxidative
except ImportError as _exc:
    _failed(_exc)
    analyze_metal_oxidative = None
try:
    from wellness.detox import analyze_detox
except ImportError as _exc:
    _failed(_exc)
    analyze_detox = None
try:
    from wellness.urologic import analyze_urologic
except ImportError as _exc:
    _failed(_exc)
    analyze_urologic = None
try:
    from wellness.gut_health import analyze_gut_health
except ImportError as _exc:
    _failed(_exc)
    analyze_gut_health = None
try:
    from ancestry.deep import analyze_deep_ancestry
except ImportError as _exc:
    _failed(_exc)
    analyze_deep_ancestry = None
try:
    from wellness.blood_type import analyze_blood_type
except ImportError as _exc:
    _failed(_exc)
    analyze_blood_type = None
try:
    from wellness.immunogenetics import analyze_immunogenetics
except ImportError as _exc:
    _failed(_exc)
    analyze_immunogenetics = None
try:
    from ancestry.story import analyze_ancestral_story
except ImportError as _exc:
    _failed(_exc)
    analyze_ancestral_story = None
try:
    from ancestry.ancient_dna import analyze_ancient_dna
    from report.pages.ancient_dna import render_ancient_dna_html
except ImportError as _exc:
    _failed(_exc)
    analyze_ancient_dna = None
    render_ancient_dna_html = None
try:
    from wellness.neurochemistry import analyze_neurochemistry
except ImportError as _exc:
    _failed(_exc)
    analyze_neurochemistry = None
try:
    from wellness.holistic_synthesis import analyze_holistic_synthesis
except ImportError as _exc:
    _failed(_exc)
    analyze_holistic_synthesis = None
try:
    from wellness.addiction_genetics import analyze_addiction_genetics
except ImportError as _exc:
    _failed(_exc)
    analyze_addiction_genetics = None
try:
    from risk.polygenic_traits import analyze_polygenic_traits
except ImportError as _exc:
    _failed(_exc)
    analyze_polygenic_traits = None
try:
    from wellness.environmental_optimization import analyze_environmental_optimization
except ImportError as _exc:
    _failed(_exc)
    analyze_environmental_optimization = None
try:
    from wellness.life_stage_playbook import analyze_life_stage_playbook
except ImportError as _exc:
    _failed(_exc)
    analyze_life_stage_playbook = None
try:
    from risk.clinical_variants import analyze_clinical_variants
except ImportError as _exc:
    _failed(_exc)
    analyze_clinical_variants = None
try:
    from risk.gene_detection import analyze_gene_detection
except ImportError as _exc:
    _failed(_exc)
    analyze_gene_detection = None
try:
    from risk.novel_variants import analyze_novel_variants
except ImportError as _exc:
    _failed(_exc)
    analyze_novel_variants = None
try:
    from econ.voi.value_of_information import analyze_value_of_information
except ImportError as _exc:
    _failed(_exc)
    analyze_value_of_information = None
try:
    from report.multi_person import analyze_multi_person, render_multi_person_html
except ImportError as _exc:
    _failed(_exc)
    analyze_multi_person = None
    render_multi_person_html = None
