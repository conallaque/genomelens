# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Stage 27 of 29: master dashboard, longevity plan, FHIR export, compare.

Layer: L4 orchestration. The stage body is unchanged from the single-function pipeline; see `pipeline/__init__.py` for the run order."""
from __future__ import annotations

from pipeline.common import (
    ArtifactKind, ArtifactSensitivity, Path, _render_longevity_html, _stamp_html, build_personalized_plan,
    diff_runs, emit_json, emit_text, export_fhir, json, log, render_diff_text, render_plan_html,
)
from pipeline.context import RunContext


def run(ctx: RunContext):
    """Stage 27 of 29: master dashboard, longevity plan, FHIR export, compare.

    Reads: apoe_genotype, bloodwork_result, carrier_result, exercise_result, file_label, hla_result, nutrition_result, output_path, pgx_result, phewas_result, qc_result, supplement_result.
    Writes: nothing later stages read.
    """
    args = ctx.args
    if "apoe_genotype" in ctx:
        apoe_genotype = ctx.apoe_genotype
    if "bloodwork_result" in ctx:
        bloodwork_result = ctx.bloodwork_result
    if "carrier_result" in ctx:
        carrier_result = ctx.carrier_result
    if "exercise_result" in ctx:
        exercise_result = ctx.exercise_result
    if "file_label" in ctx:
        file_label = ctx.file_label
    if "hla_result" in ctx:
        hla_result = ctx.hla_result
    if "nutrition_result" in ctx:
        nutrition_result = ctx.nutrition_result
    if "output_path" in ctx:
        output_path = ctx.output_path
    if "pgx_result" in ctx:
        pgx_result = ctx.pgx_result
    if "phewas_result" in ctx:
        phewas_result = ctx.phewas_result
    if "qc_result" in ctx:
        qc_result = ctx.qc_result
    if "supplement_result" in ctx:
        supplement_result = ctx.supplement_result

    # Master dashboard — synthesizes all V6 outputs into one page
    if build_personalized_plan is not None and render_plan_html is not None:
        try:
            plan = build_personalized_plan(
                supplement_result=supplement_result,
                exercise_result=exercise_result,
                nutrition_result=nutrition_result,
                bloodwork_result=bloodwork_result,
                phewas_result=phewas_result,
            )
            plan_path = output_path.parent / "personalized_plan.html"
            # its routine lines record no evidence tier: the page says so once
            from report.evidence_banners import with_lifestyle_line
            emit_text(
                plan_path,
                _stamp_html(with_lifestyle_line(render_plan_html(plan, file_label=file_label,
                                 report_link=output_path.name))),
                writer_id="pipeline.personalized_plan",
                artifact_kind=ArtifactKind.HTML_REPORT)
            log(f"  Master plan dashboard saved: {plan_path}")
        except Exception as e:
            log(f"  WARNING: Personalized plan failed: {e}")

    # ── Longevity composite & year-long integrated plan ──
    try:
        from wellness.longevity import integrated_longevity_plan
        if nutrition_result and nutrition_result.get("status") == "ok" \
                and exercise_result and exercise_result.get("status") == "ok":
            integrated = integrated_longevity_plan(nutrition_result, exercise_result)
            long_path = output_path.parent / "longevity.html"
            # the actions and floors record no evidence tier: the page says so once
            from report.evidence_banners import with_lifestyle_line
            emit_text(long_path,
                      _stamp_html(with_lifestyle_line(_render_longevity_html(integrated, file_label))),
                      writer_id="pipeline.longevity",
                      artifact_kind=ArtifactKind.HTML_REPORT)
            log(f"  Longevity composite + year-long plan saved: {long_path}")
    except Exception as e:
        log(f"  WARNING: Longevity composite failed: {e}")

    # ── V6: FHIR clinical export ──
    if args.fhir:
        if export_fhir is None:
            log("  FHIR export skipped: module not available")
        else:
            try:
                fhir_path = output_path.parent / "fhir_bundle.json"
                summary = export_fhir(
                    out_path=fhir_path,
                    pgx_result=pgx_result,
                    carrier_result=carrier_result,
                    hla_result=hla_result,
                    apoe_genotype=apoe_genotype,
                    inferred_sex=(qc_result or {}).get("inferred_sex"),
                    file_label=file_label,
                )
                log(f"  FHIR R4 bundle saved: {fhir_path} "
                    f"(PGx={summary['n_pgx_observations']}, "
                    f"Carrier={summary['n_carrier_observations']}, "
                    f"HLA={summary['n_hla_observations']}, "
                    f"APOE={'yes' if summary['apoe_included'] else 'no'})")
            except Exception as e:
                log(f"  WARNING: FHIR export failed: {e}")

    # ── v3: optional Compare vs previous run ──
    if args.compare:
        if diff_runs is None or render_diff_text is None:
            log("  Compare skipped: module not loaded")
        else:
            prev = Path(args.compare)
            curr = output_path.parent / "tier1_results.json"
            if not prev.exists():
                log(f"  Compare: previous file not found: {prev}")
            else:
                log(f"Generating changelog ({prev} -> current) ...")
                d = diff_runs(prev, curr)
                # VARIANT WATCH: the previous run's snapshot sits beside its tier1_results.json; the diff says which changes are
                # ClinVar's own reclassifications and which are this program's (risk/variant_watch.py)
                _vw_prev, _vw_curr = prev.parent / "variant_watch.json", output_path.parent / "variant_watch.json"
                if _vw_prev.exists() and _vw_curr.exists():
                    try:
                        from risk import variant_watch as _vw
                        d["variant_watch"] = _vw.diff(json.loads(_vw_prev.read_text()), json.loads(_vw_curr.read_text()))
                    except Exception as e:
                        log(f"  Variant watch diff skipped: {e}")
                print()
                print(render_diff_text(d))
                if d.get("variant_watch"):
                    from risk import variant_watch as _vw
                    print(_vw.render_text(d["variant_watch"]))
                # Save JSON form alongside
                changelog_path = output_path.parent / "changelog.json"
                emit_json(
                    changelog_path, d, indent=2, default=str,
                    writer_id="pipeline.changelog",
                    artifact_kind=ArtifactKind.RUN_DIAGNOSTIC,
                    sensitivity=ArtifactSensitivity.MAY_CONTAIN_GENOMIC_OR_HEALTH)
                log(f"  Changelog saved: {changelog_path}")

    log("=" * 60)
