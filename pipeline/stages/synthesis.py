# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Stage 18 of 29: stated drug intake; value of information; holistic cross-panel synthesis; module context.

Layer: L4 orchestration. The stage body is unchanged from the single-function pipeline; see `pipeline/__init__.py` for the run order."""
from __future__ import annotations

from typing import TYPE_CHECKING

from pipeline.common import (
    Path, _age_attribute, _build_module_context, analyze_holistic_synthesis, analyze_value_of_information,
    clinical_marker_value, intake_drugs, intake_list, log,
)
from pipeline.context import RunContext

if TYPE_CHECKING:
    from typing import Any


def run(ctx: RunContext):
    """Stage 18 of 29: stated drug intake; value of information; holistic cross-panel synthesis; module context.

    Reads: addiction_genetics_result, ancestry_result, apoe_genotype, blood_type_result, bloodwork_result, clinical_variants_result, deep_ancestry_result, detox_result, economics_result, environmental_optimization_result, family_planning_result, genetic_age_result, immunogenetics_result, mt_result, neurochemistry_result, novel_variants_result, pgx_result, polygenic_traits_result, prs_result, qc_result, read_findings_result, roh_result, tier1_results, voi_result, y_result.
    Writes: ai_results, cross_cat, exec_summary, failed_categories, holistic_synthesis_result, interp_result, module_ai, module_context, read_scan_values, voi_result.
    """
    args = ctx.args
    if "addiction_genetics_result" in ctx:
        addiction_genetics_result = ctx.addiction_genetics_result
    if "ancestry_result" in ctx:
        ancestry_result = ctx.ancestry_result
    if "apoe_genotype" in ctx:
        apoe_genotype = ctx.apoe_genotype
    if "blood_type_result" in ctx:
        blood_type_result = ctx.blood_type_result
    if "bloodwork_result" in ctx:
        bloodwork_result = ctx.bloodwork_result
    if "clinical_variants_result" in ctx:
        clinical_variants_result = ctx.clinical_variants_result
    if "deep_ancestry_result" in ctx:
        deep_ancestry_result = ctx.deep_ancestry_result
    if "detox_result" in ctx:
        detox_result = ctx.detox_result
    if "economics_result" in ctx:
        economics_result = ctx.economics_result
    if "environmental_optimization_result" in ctx:
        environmental_optimization_result = ctx.environmental_optimization_result
    if "family_planning_result" in ctx:
        family_planning_result = ctx.family_planning_result
    if "genetic_age_result" in ctx:
        genetic_age_result = ctx.genetic_age_result
    if "immunogenetics_result" in ctx:
        immunogenetics_result = ctx.immunogenetics_result
    if "mt_result" in ctx:
        mt_result = ctx.mt_result
    if "neurochemistry_result" in ctx:
        neurochemistry_result = ctx.neurochemistry_result
    if "novel_variants_result" in ctx:
        novel_variants_result = ctx.novel_variants_result
    if "pgx_result" in ctx:
        pgx_result = ctx.pgx_result
    if "polygenic_traits_result" in ctx:
        polygenic_traits_result = ctx.polygenic_traits_result
    if "prs_result" in ctx:
        prs_result = ctx.prs_result
    if "qc_result" in ctx:
        qc_result = ctx.qc_result
    read_findings_result = ctx.read_findings_result if "read_findings_result" in ctx else None
    if "roh_result" in ctx:
        roh_result = ctx.roh_result
    if "tier1_results" in ctx:
        tier1_results = ctx.tier1_results
    if "voi_result" in ctx:
        voi_result = ctx.voi_result
    if "y_result" in ctx:
        y_result = ctx.y_result

    # ── Value of Information (health economics — runs for chip AND WGS) ──
    if analyze_value_of_information is not None:
        try:
            from core import genome_input as _gi4
            _input_type = "wgs" if _gi4.looks_like_vcf(args.dna_file) else "chip"
            # ── who this run is about, for the decision layer ──────────
            # `analyze_value_of_information` has accepted a `person` since it
            # was written and NOTHING EVER PASSED ONE, so every
            # person-dependent decision resolved against an empty dict. The
            # HFE management ceiling is the visible casualty: `breakeven`
            # needs sex because Allen 2008 is 28.4% in men against 1.2% in
            # women, so with no sex the report could print only the reason
            # there was no figure, never the figure.
            #
            # Sex is the QC module's MEASURED inference, not an assumption.
            # Its third state -- no sex-chromosome data in the input -- is a
            # sentence, not "male"/"female", and passes through unrecognized
            # to `clinical_absolute_for_sex`, which dict-looks-up and returns
            # None rather than pooling across a 24-fold difference. So an
            # autosomal-only chip degrades to the blocked case it was in
            # before rather than being guessed at.
            #
            # FERRITIN IS DELIBERATELY NOT THREADED, and not for want of a
            # value -- bloodwork carries one. `induction_course` buckets
            # `baseline_ferritin` at 1000 and reads Mousavi 2015, whose
            # cohort is C282Y homozygotes UNDERGOING DEPLETION to SF<50
            # ug/L. Both of its strata presume a loaded patient starting a
            # course. A routine panel reporting 180 ng/mL -- inside this
            # repo's own 30-400 clinical range -- is not that population, and
            # nothing in `induction_course` gates on loading, so passing it
            # would divide the ceiling by a course the person has no reason
            # to run. That is the population transfer `ORGAN_INVOLVEMENT` is
            # already blocked for. Sex alone yields the ceiling total; the
            # per-session split waits for a sourced iron-loading gate.
            #
            # ALSO NOT CARRYING `pgx_phenotypes` or `current_medications`.
            # Those flip five decisions from unpriced to priced, which moves
            # the by-kind subtotals, the additivity guard's inputs and the
            # headline reconciliation. A different change, a different blast
            # radius.
            #
            # AGE, BLOOD PRESSURE AND KIDNEY FUNCTION are threaded because
            # the lipid-panel EVSI pathway needs exactly these three beside
            # sex, and without them it returns its blocked state on every
            # live run -- a complete, validated, oracle-checked pathway that
            # no report could reach. All three are MEASURED: age from the
            # explicit flag or the labs, systolic BP and eGFR from the
            # clinical panel (eGFR itself CKD-EPI-derived from creatinine).
            # Each is None when it was not drawn, and the candidate then
            # names which input is missing rather than assuming one.
            from wellness.life_stage_playbook import resolve_age as _ra
            _cmv = (clinical_marker_value if clinical_marker_value is not None
                    else lambda *_a, **_k: None)
            _person: dict[str, Any]
            _person = {
                "sex": (qc_result or {}).get("inferred_sex"),
                "sex_context": (qc_result or {}).get("sex_context"),
                # genes the PGx caller typed at >= 1 defining variant: a joint
                # decision (warfarin) is priced only with all its genes called
                "pgx_called": sorted(
                    g for g, r in ((pgx_result or {}).get("per_gene") or {}).items()
                    if (r or {}).get("callable_variants")),
                "age": _ra(getattr(args, "age", None), bloodwork_result),
                # WHERE THE AGE CAME FROM (2026-09-27). `--age` is the person's
                # self-report; `--age-source` declares it an assumption stated
                # for the run (one demonstration age for every sample), which
                # makes every age-dependent value research. Carried to VOI's
                # person_inputs and to the modeled total, so one age and one
                # provenance reach every page.
                "age_attribute": _age_attribute(
                    getattr(args, "age", None),
                    getattr(args, "age_source", None), bloodwork_result),
                "sbp": _cmv(bloodwork_result, "systolic_bp"),
                "egfr": _cmv(bloodwork_result, "egfr"),
                # Stated at intake. Counts are logged, never the names.
                "planned_drugs": intake_drugs(getattr(args, "planned_drugs", None)),
                "current_drugs": intake_drugs(getattr(args, "current_drugs", None)),
                # Findings the person says they already know (--already-known): names are stated, never logged
                "already_known": intake_list(getattr(args, "already_known", None)),
                # MEASURED values only, for the genome x lab gates (CAD score
                # statin band, HFE iron): None where not drawn.
                "labs": {k: _cmv(bloodwork_result, k) for k in (
                    "total_cholesterol", "hdl", "ldl", "triglycerides",
                    "systolic_bp", "hba1c", "fasting_glucose", "ferritin",
                    "transferrin_sat", "iron", "tibc", "apob", "lp_a", "alt", "fib4")},
            }
            # STATED PERSON FACTS the pooled cohort equations need, read
            # only from an explicit key in a JSON bloodwork file ("smoker",
            # "bp_treated": true/false; "race": "white"/"black"). Absent keys
            # stay unknown and the gate spans both values; nothing defaults.
            _bwp = str(getattr(args, "bloodwork", "") or "")
            if _bwp.lower().endswith(".json"):
                try:
                    import json as _json
                    _raw = _json.loads(Path(_bwp).read_text())
                    for _k in ("smoker", "bp_treated"):
                        if isinstance(_raw.get(_k), bool):
                            _person["labs"][_k] = _raw[_k]
                    if str(_raw.get("race", "")).lower() in ("white", "black"):
                        _person["labs"]["race"] = str(_raw["race"]).lower()
                except (OSError, ValueError, AttributeError):     # unreadable file, not JSON, or JSON that is not an object
                    pass
            if _person["planned_drugs"] or _person["current_drugs"]:
                log(f"  Intake: {len(_person['planned_drugs'])} planned, "
                    f"{len(_person['current_drugs'])} current drug(s) stated")
            voi_result = analyze_value_of_information(
                economics_result=economics_result,
                clinical_variants_result=clinical_variants_result,
                novel_variants_result=novel_variants_result,
                genetic_age_result=genetic_age_result,
                roh_result=roh_result,
                ancestry_result=ancestry_result,
                person=_person,
                input_type=_input_type, log=log,
                seed=getattr(args, "seed", None))
            if voi_result.get("available"):
                from econ.qualification.qualified_surface import voi_state as _voi_state
                log(f"  Value of Information ({_input_type}): "
                    f"{_voi_state(voi_result)['statement']}")
                try:
                    from econ.methods import cohort_simulator as _cs
                    from wellness.life_stage_playbook import resolve_age as _resolve_age
                    _pa = _resolve_age(getattr(args, "age", None), bloodwork_result)
                    voi_result["personalized"] = _cs.personalize_for_report(
                        voi_result, age=float(_pa or 40.0))
                    if voi_result["personalized"].get("available"):
                        _p = voi_result["personalized"]
                        log(f"    Personalized: efficient choice = "
                            f"{_p['frontier']['recommended_strategy']} · "
                            f"{_p['population_percentile']}th population percentile")
                except Exception as _pe:
                    log(f"    (personalized panel skipped: {_pe})")
                _cp = voi_result.get("carrier_panel_prior") or {}
                if _cp.get("available"):
                    log(f"    Carrier-panel prior (ROH): "
                        f"{_cp['recommendation']}")
            else:
                log(f"  Value of Information: {voi_result.get('reason', 'n/a')}")
        except Exception as e:
            log(f"  WARNING: Value-of-Information module failed: {e}")

    # ── What GenomeLens calculates for each read-scan finding (decision D-041; econ/pathways/read_scan_value.py): beside the reason no
    #    published anchor prices it, never in the evidence-supported total. Empty for a run with no alignment. ──
    read_scan_values: dict = {"entries": []}
    if read_findings_result:
        try:
            from econ.pathways.read_scan_value import value_read_findings
            _voi = locals().get("voi_result") or {}          # unset when the value-of-information module did not run
            read_scan_values = value_read_findings(read_findings_result, _voi.get("modeled_total") if isinstance(_voi, dict) else None,
                                                   locals().get("_person"))
            if read_scan_values["entries"]:
                log(f"  Read-scan findings valued on GenomeLens's assumptions: {len(read_scan_values['entries'])} entr"
                    f"{'y' if len(read_scan_values['entries']) == 1 else 'ies'} (shown beside their reasons, never in the evidence-supported total)")
        except Exception as e:
            log(f"  WARNING: read-scan values failed ({type(e).__name__}: {e}); the findings stay unvalued")

    ai_results: dict[str, str] = {}
    # ── Holistic Synthesis — computed BEFORE the AI block so its Genome
    #    Leverage Score can frame the executive summary + synthesis prompts. ──
    holistic_synthesis_result: dict | None = None
    if analyze_holistic_synthesis is not None:
        try:
            _sex = (qc_result or {}).get("inferred_sex")
            holistic_synthesis_result = analyze_holistic_synthesis(
                tier1_results={
                    "apoe_genotype": apoe_genotype,
                    "prs_summary": {p: r for p, r in
                                    ((prs_result or {}).get("panels") or {}).items()},
                    "variants": tier1_results,
                },
                bloodwork_result=bloodwork_result,
                immunogenetics_result=immunogenetics_result,
                neurochemistry_result=neurochemistry_result,
                deep_ancestry_result=deep_ancestry_result,
                ancestry_result=ancestry_result,
                prs_result=prs_result,
                pgx_result=pgx_result,
                meta={"sex": _sex, "smoker": False},
            )
            if holistic_synthesis_result.get("available"):
                gl = holistic_synthesis_result.get("genome_leverage") or {}
                log(f"  Holistic synthesis: {holistic_synthesis_result['n_insights']} "
                    f"cross-panel insights · Genome Leverage {gl.get('score','?')}/100 "
                    f"({gl.get('tier','?')})")
        except Exception as e:
            log(f"  WARNING: Holistic synthesis failed: {e}")

    # ── Shared module-context digest fed to every whole-report AI call ──
    module_context = ""
    try:
        module_context = _build_module_context(
            bloodwork_result=bloodwork_result,
            immunogenetics_result=immunogenetics_result,
            neurochemistry_result=neurochemistry_result,
            addiction_genetics_result=addiction_genetics_result,
            deep_ancestry_result=deep_ancestry_result,
            blood_type_result=blood_type_result,
            family_planning_result=family_planning_result,
            polygenic_traits_result=polygenic_traits_result,
            environmental_optimization_result=environmental_optimization_result,
            holistic_synthesis_result=holistic_synthesis_result,
            detox_result=detox_result,
            ancestry_result=ancestry_result,
            clinical_variants_result=clinical_variants_result,
            novel_variants_result=novel_variants_result,
            voi_result=voi_result,
            y_result=y_result,
            mt_result=mt_result,
        )
    except Exception as e:
        log(f"  WARNING: module-context digest failed: {e}")

    exec_summary: str | None = None
    cross_cat: str | None = None
    failed_categories: list[dict] = []
    module_ai: dict[str, str] = {}

    # THE GATE THAT ACTUALLY MATTERS.
    #
    # An earlier revision of this flag gated only `narrative_report.html`,
    # while the AI that reaches report.html -- tier2_analysis,
    # cross_category_synthesis, ai_interpret_modules -- ran here
    # unconditionally. So with the flag ON, BOTH interpretation paths ran:
    # the batched engine wrote a run directory nobody read, and the legacy
    # path still rendered its output, including its `*AI analysis
    # unavailable: ...*` placeholders, into the report a reader sees. The
    # module docstring claimed "ONE PATH, NEVER BOTH" and the structural
    # test asserted the shape of a gate that did not control the sink.
    #
    # With the flag on, the legacy AI is skipped entirely. report.html
    # therefore carries no AI narrative sections in that mode, because the
    # batched engine's output is not rendered yet -- which is the honest
    # state of an opt-in flag whose renderer is still to come, and is why
    # the default remains legacy.
    interp_result = None
    ctx.save(locals(), ("ai_results", "cross_cat", "exec_summary", "failed_categories", "holistic_synthesis_result", "interp_result", "module_ai", "module_context", "read_scan_values", "voi_result",))
