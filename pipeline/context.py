# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""`RunContext`: how values travel from one pipeline stage to a later one."""
from __future__ import annotations

from typing import TYPE_CHECKING, Any

if TYPE_CHECKING:
    import argparse
    from pathlib import Path

    import pandas as pd

    from ancestry.contracts import AncestryResult, MtResult, YResult
    from core.apoe_state import APOEState
    from core.contracts import QcResult, Tier1Row
    from econ.contracts import (
        EconomicsResult,
        PersonalEconomics,
        ResearchEconomicsResult,
        VoiResult,
    )
    from pgx.contracts import HlaResult, InteractionsResult, PgxResult
    from report.payload import EconomicsReportPayload
    from risk.contracts import (
        CarrierResult,
        ClinicalVariantsResult,
        FamilyPlanningResult,
        PhewasResult,
        PrsResult,
    )
    from wellness.contracts import BloodworkResult, ImmunogeneticsResult, NeurochemistryResult


class RunContext:
    """Values one pipeline stage produces and a later stage reads (see `run_pipeline`).

    A stage loads a name only if an earlier stage saved it, so a stage that reads a name no earlier stage assigned
    still fails with the same `UnboundLocalError` the single-function pipeline raised.

    The annotations below name every value a stage saves, with its contract where it has one (`CONNECTIONS.md`,
    `*/contracts.py`). `dict[str, Any]` means the value's keys have no contract yet; `Any` means its type has not been
    established (it was `None` on the synthetic run the types were taken from, 2026-11-14). They are annotations only:
    they create no attributes, so a value exists on the context only once a stage has saved it. `tests/structure/test_run_context_annotations.py` keeps the
    list equal to the values the stages save.
    """

    args: argparse.Namespace
    # values with a typed contract
    ancestry_result: AncestryResult | None
    bloodwork_result: BloodworkResult | None
    carrier_result: CarrierResult | None
    clinical_variants_result: ClinicalVariantsResult | None
    economics_result: EconomicsResult | None
    family_planning_result: FamilyPlanningResult | None
    hla_result: HlaResult | None
    immunogenetics_result: ImmunogeneticsResult | None
    interactions_result: InteractionsResult | None
    mt_result: MtResult | None
    neurochemistry_result: NeurochemistryResult | None
    personal_econ: PersonalEconomics | None
    pgx_result: PgxResult | None
    pharmcat_result: dict | None        # core/pharmcat_calls.py::PharmcatRun.as_dict(): the PharmCAT second opinion, display only
    phewas_result: PhewasResult | None
    prs_result: PrsResult | None
    qc_result: QcResult | None
    research_econ_result: ResearchEconomicsResult | None
    snps_df: pd.DataFrame
    tier1_results: list[Tier1Row]
    voi_result: VoiResult | None
    y_result: YResult
    # values typed by their runtime shape, with no contract of their keys yet
    addiction_genetics_result: dict[str, Any] | None
    ai_results: dict[str, Any]
    allergy_result: dict[str, Any] | None
    ancestral_story_result: dict[str, Any] | None
    ancient_dna_result: dict[str, Any] | None
    apoe_genotype: str | None
    apoe_state: APOEState | None
    blood_type_result: dict[str, Any] | None
    chip_scan: Any
    counseling_result: dict[str, Any] | None
    cross_cat: Any
    cyp2d6_from_reads: Any
    database: dict[str, dict[str, Any]]
    deep_ancestry_result: dict[str, Any] | None
    detected_build: str
    detox_result: dict[str, Any] | None
    econ_gate_errors: list[Any]
    econ_payload: EconomicsReportPayload | None
    environmental_optimization_result: dict[str, Any] | None
    evidence_provenance: Any
    evidence_reader: Any
    exec_summary: Any
    exercise_result: dict[str, Any] | None
    expanded_pgs_result: dict[str, Any] | None
    failed_categories: list[Any]
    file_format: str
    file_label: str
    gene_detection_result: Any
    genetic_age_result: dict[str, Any] | None
    gut_health_result: dict[str, Any] | None
    hla_from_reads: Any
    smn_from_reads: Any
    holistic_synthesis_result: dict[str, Any] | None
    intelligence_markers_result: dict[str, Any] | None
    imputation_info: Any
    interp_result: Any
    keratoconus_assessment: dict[str, Any] | None
    life_stage_playbook_result: dict[str, Any] | None
    local_ancestry_result: dict[str, Any] | None
    medications_result: Any
    metal_oxidative_result: dict[str, Any] | None
    mito_scan: Any
    module_ai: dict[str, Any]
    module_context: str
    mr_result: dict[str, Any] | None
    msg: Any
    novel_variants_result: Any
    nutrition_result: dict[str, Any] | None
    output_path: Path
    partner_artifacts: Any
    performed_from_reads: set[Any]
    pgx_sim_result: dict[str, Any] | None
    pharmgkb_result: dict[str, Any] | None
    polygenic_traits_result: dict[str, Any] | None
    read_findings_result: dict[str, Any] | None
    read_scan_values: dict[str, Any] | None
    read_source: Any
    references_used: list[dict[str, Any]] | None
    repeat_scan: Any
    reproductive_econ: dict[str, Any] | None
    reproductive_result: dict[str, Any] | None
    reproductive_risk_costs: dict[str, Any] | None
    roh_result: dict[str, Any] | None
    sample_identity: Any
    substitution_econ: dict[str, Any] | None
    supplement_result: dict[str, Any] | None
    tier1_path: Path
    tier1_summary: dict[str, Any] | None
    tnrc18_result: dict[str, Any] | None
    top_drugs_result: dict[str, Any] | None
    traits_result: dict[str, Any] | None
    urologic_result: dict[str, Any] | None
    vcf_profile: Any
    wellness_result: dict[str, Any] | None

    def __init__(self, args):
        self.args = args

    def __contains__(self, name):
        return name in self.__dict__

    def save(self, scope, names):
        for name in names:
            if name in scope:
                setattr(self, name, scope[name])
