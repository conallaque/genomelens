# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Stage 21 of 29: research models and the model audit, shown beside their reasons and never in a total or headline; partner records.

Layer: L4 orchestration. Builds the run's `RunFacts` (`econ/adapters/facts.py`), every mutable value copied, and runs the
research-model and model-audit adapters (`econ/adapters/registry.py`), each in its own handler, so a failing model becomes a
"not computed" row with its reason and never stops the run. It runs after the modeled total (stage 18) and the personal
economics (stage 20) exist and before the report is rendered (stage 22); nothing earlier reads what it saves, so no total,
headline or AI prompt can contain a research value. The partner records (`partner_artifacts`) travel apart from the result.
See `pipeline/__init__.py` for the run order."""
from __future__ import annotations

import time
from typing import TYPE_CHECKING, Any

from pipeline.common import clinical_marker_value, intake_drugs, log
from pipeline.context import RunContext

if TYPE_CHECKING:
    from collections.abc import Mapping

    from econ.contracts import ResearchEconomicsResult

#: the measured markers the research models may read (None where not drawn): the lab keys stage 18 passes to the
#: value-of-information module, with eGFR and hemoglobin, which it passes apart or not at all
LAB_KEYS = ("total_cholesterol", "hdl", "ldl", "triglycerides", "systolic_bp", "hba1c", "fasting_glucose", "ferritin",
            "transferrin_sat", "iron", "tibc", "apob", "lp_a", "alt", "fib4", "egfr", "hemoglobin")


def _age(args: Any, voi_result: Mapping[str, Any] | None, bloodwork_result: Any) -> tuple[float | None, bool, str]:
    """(age, whether it is the person's, its provenance): the value-of-information module's record first, else the stated age."""
    rec = ((voi_result or {}).get("person_inputs") or {}).get("age") or {}
    if isinstance(rec, dict) and rec.get("value") is not None:
        return float(rec["value"]), bool(rec.get("is_observation")), str(rec.get("provenance") or "")
    from wellness.life_stage_playbook import resolve_age
    a = resolve_age(getattr(args, "age", None), bloodwork_result)
    stated = getattr(args, "age_source", None)
    return (float(a) if a is not None else None), a is not None and not stated, str(stated or ("stated" if a is not None else ""))


def _clinical_state(*, sex: Any, age: float | None, observed: bool, ancestry: str, labs: Mapping[str, Any],
                    current: list[str], planned: list[str], input_type: str) -> Any:
    """The run's `ClinicalStateContext`, built here, at the orchestration layer, by the reference adapter
    (`core.context_adapters.DictContextAdapter`), so no econ module learns a source format. Only what the run measured or was told
    goes in: the sex when it is "male" or "female", the age only when it is the person's (not a model default), the labs that
    were drawn, the stated current and planned drugs. Diagnoses, family history and the reproductive context are not recorded by
    a run, so they stay NOT_RECORDED or UNKNOWN, never negative."""
    from core.context_adapters import DictContextAdapter
    payload = {
        "demographics": {"sex": sex if sex in ("male", "female") else "unknown", "age_years": age if observed else None,
                         "ancestry": ancestry or ""},
        "labs": [{"marker": k, "value": x} for k, x in sorted(labs.items()) if isinstance(x, int | float)
                 and not isinstance(x, bool)],
        "medications": ([{"ingredient": d, "status": "active"} for d in current]
                        + [{"ingredient": d, "status": "planned"} for d in planned]),
        "genome_assay": input_type,
    }
    return DictContextAdapter(source_name="genomelens-run").adapt(payload)


def _facts(args: Any, v: dict[str, Any]) -> Any:
    """The `RunFacts` of this run, from the values the stage read (`v`)."""
    from core import genome_input
    from core.input_provenance import current as provenance
    from econ.adapters.facts import callable_genes, facts_from_run
    pgx = v.get("pgx_result") or {}
    cv = v.get("clinical_variants_result") or {}
    qc = v.get("qc_result") or {}
    voi = v.get("voi_result") or {}
    anc = v.get("ancestry_result") or {}
    age, observed, source = _age(args, voi, v.get("bloodwork_result"))
    cmv = clinical_marker_value if clinical_marker_value is not None else (lambda *_a, **_k: None)
    labs = {k: cmv(v.get("bloodwork_result"), k) for k in LAB_KEYS}
    current_drugs = intake_drugs(getattr(args, "current_drugs", None))
    planned_drugs = intake_drugs(getattr(args, "planned_drugs", None))
    input_type = "wgs" if genome_input.looks_like_vcf(args.dna_file) else "chip"
    try:
        state = _clinical_state(sex=qc.get("inferred_sex"), age=age, observed=observed,
                                ancestry=str(anc.get("primary_population") or ""), labs=labs, current=current_drugs,
                                planned=planned_drugs, input_type=input_type)
    except Exception as e:      # the models that read it then say it is missing; the rest run
        log(f"  WARNING: the run's clinical state was not built ({type(e).__name__}: {e}); research models see none")
        state = None
    return facts_from_run(
        sex=qc.get("inferred_sex"), sex_context=qc.get("sex_context"), age=age, age_is_observation=observed, age_source=source,
        build=str(v.get("detected_build") or ""),
        input_type=input_type, clinical_state=state,
        ancestry=str(anc.get("primary_population") or ""), pgx_per_gene=pgx.get("per_gene") or {},
        pgx_actionable=pgx.get("actionable_findings") or (), hla=v.get("hla_result"),
        clinical_findings=cv.get("findings") or (), gene_status=cv.get("gene_status") or (), carrier=v.get("carrier_result"),
        tier1_hits=v.get("tier1_results") or (), prs=v.get("prs_result"), modeled_total=voi.get("modeled_total") or {},
        cascade=voi.get("cascade_value"), economics_result=v.get("economics_result"), personal_econ=v.get("personal_econ"),
        substitution_econ=v.get("substitution_econ"), reproductive_econ=v.get("reproductive_econ"),
        labs=labs, current_drugs=current_drugs, planned_drugs=planned_drugs,
        available_genes=callable_genes(pgx.get("per_gene"), cv.get("gene_status")), snps_df=v.get("snps_df"),
        seed=getattr(args, "seed", None), publishable=bool(provenance().publishable))


def _with_roh_family_planning(result: Any, read: Mapping[str, Any]) -> Any:
    """The ROH-adjusted family-planning row (owner, 2026-12-13), added to "Other modeled values" when this run identifies a recessive carrier finding or a homozygous recessive finding inside a
    long run of homozygosity. Built by the one function the calculated total also uses (`roh_relatedness_value.assess`), so the row and the total term are the same figure. Its failure leaves the
    result as it was. ROH not assessed gives a not-computed row with the reason, never a figure."""
    try:
        from econ.adapters.registry import _untraced
        from econ.pathways.reproductive import roh_relatedness_value as RV
        from report.roh_context import family_planning_triggers
        roh_result = read.get("roh_result")
        fp = RV.assess(roh_result, family_planning_triggers(read.get("clinical_variants_result"), roh_result))
        row = RV.research_row(fp)
        if row is None:
            return result
        if row.status != "not_computed" and _untraced(row):
            log(f"  WARNING: the ROH family-planning row prints a figure it does not record ({_untraced(row)[:3]}); not shown")
            return result
        d = RV.research_row_dict(fp)
        key = "not_computed" if row.status == "not_computed" else "rows"
        return {**result, key: [*(result.get(key) or ()), d]}
    except Exception as e:
        log(f"  WARNING: the ROH family-planning row was not built ({type(e).__name__}: {e})")
        return result


def _with_civic_drug_actions(result: Any, read: Mapping[str, Any]) -> Any:
    """One "Other modeled values" row for each level A or B CIViC drug-response item this file matches (`econ.research.drug_action_econ`): the treatment's net benefit as context, the genome's
    value as acting against not acting, and an expected value only where a cited chance of the cancer exists (that value is a term of the calculated total, never of the engine total). An
    item with no registered cost-effectiveness result is a not-computed row. The pack not installed, or no match, leaves the result as it was; a failure is logged and does the same."""
    try:
        from econ.adapters.registry import _untraced
        from econ.research import drug_action_econ as DA
        from report import evidence_context as _evc
        matches = _evc.file_matches(read.get("gene_detection_result"), read.get("snps_df"))
        if not matches:
            return result
        rows, not_computed = list(result.get("rows") or ()), list(result.get("not_computed") or ())
        for a in DA.civic_assessments(matches):
            r = DA.civic_research_row(a)
            if r.status != "not_computed" and _untraced(r):
                log(f"  WARNING: a CIViC drug-response row prints a figure it does not record ({_untraced(r)[:3]}); not shown")
                continue
            (not_computed if r.status == "not_computed" else rows).append(DA.civic_research_row_dict(a))
        return {**result, "rows": rows, "not_computed": not_computed}
    except Exception as e:
        log(f"  WARNING: the CIViC drug-response rows were not built ({type(e).__name__}: {e})")
        return result


def _failed(e: Exception) -> ResearchEconomicsResult:
    """The result when the stage itself failed: no row but one not-computed row naming the failure (its type only), so the main
    report's "Other modeled values" block still renders, and says why it is empty."""
    return {"schema": "research_econ/1", "rows": [], "not_applicable": [], "model_notes": [], "audits": [],
            "not_computed": [{"adapter": "registry", "source_module": "econ.adapters.registry", "model_key": "registry",
                              "label": "Research-model registry", "status": "not_computed",
                              "reason": f"the research-model stage failed ({type(e).__name__})",
                              "modules": ["econ.adapters.registry"], "modules_used": []}],
            "modules_used": [], "timings": {}, "budget_seconds": 30.0, "elapsed_seconds": 0.0}


def run(ctx: RunContext):
    """Stage 21 of 29: research models and the model audit, shown beside their reasons and never in a total or headline; partner records.

    Reads: ancestry_result, bloodwork_result, carrier_result, clinical_variants_result, detected_build, economics_result, gene_detection_result, hla_result, personal_econ, pgx_result, prs_result, qc_result, reproductive_econ, roh_result, snps_df, substitution_econ, tier1_results, voi_result.
    Writes: partner_artifacts, research_econ_result.
    """
    args = ctx.args
    read: dict[str, Any] = {}
    if "ancestry_result" in ctx:
        read["ancestry_result"] = ctx.ancestry_result
    if "bloodwork_result" in ctx:
        read["bloodwork_result"] = ctx.bloodwork_result
    if "carrier_result" in ctx:
        read["carrier_result"] = ctx.carrier_result
    if "clinical_variants_result" in ctx:
        read["clinical_variants_result"] = ctx.clinical_variants_result
    if "detected_build" in ctx:
        read["detected_build"] = ctx.detected_build
    if "economics_result" in ctx:
        read["economics_result"] = ctx.economics_result
    if "gene_detection_result" in ctx:
        read["gene_detection_result"] = ctx.gene_detection_result
    if "hla_result" in ctx:
        read["hla_result"] = ctx.hla_result
    if "personal_econ" in ctx:
        read["personal_econ"] = ctx.personal_econ
    if "pgx_result" in ctx:
        read["pgx_result"] = ctx.pgx_result
    if "prs_result" in ctx:
        read["prs_result"] = ctx.prs_result
    if "qc_result" in ctx:
        read["qc_result"] = ctx.qc_result
    if "reproductive_econ" in ctx:
        read["reproductive_econ"] = ctx.reproductive_econ
    if "roh_result" in ctx:
        read["roh_result"] = ctx.roh_result
    if "snps_df" in ctx:
        read["snps_df"] = ctx.snps_df
    if "substitution_econ" in ctx:
        read["substitution_econ"] = ctx.substitution_econ
    if "tier1_results" in ctx:
        read["tier1_results"] = ctx.tier1_results
    if "voi_result" in ctx:
        read["voi_result"] = ctx.voi_result

    research_econ_result: ResearchEconomicsResult | None = None
    partner_artifacts: Any = None
    t0 = time.monotonic()
    try:
        # imported here, not at module level: a broken adapter file must not stop `import pipeline`
        from econ.adapters import registry
        from econ.adapters.rows import Budget
        facts = _facts(args, read)
        research_econ_result = registry.run_all(facts, budget=Budget(seconds=30.0, max_draws=10_000), log=log)
        partner_artifacts = registry.run_partner(facts, log=log)
        research_econ_result = _with_roh_family_planning(research_econ_result, read)
        research_econ_result = _with_civic_drug_actions(research_econ_result, read)
        n = registry.counts(research_econ_result)
        log(f"  Research models: {n['values']} values, {n['not_applicable']} not applicable, {n['not_computed']} not computed; "
            f"model audit: {n['audits']} entries ({time.monotonic() - t0:.1f} s; shown beside their reasons, never in a total)")
    except Exception as e:      # the stage itself: the reports still show the block, with one row saying why it is empty
        log(f"  WARNING: research models not computed ({type(e).__name__}: {e}); the reports say so")
        research_econ_result = _failed(e)
    ctx.save(locals(), ("partner_artifacts", "research_econ_result",))
