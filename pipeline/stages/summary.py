# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Stage 29 of 29: console summary; optional chat; exit code.

Layer: L4 orchestration. The stage body is unchanged from the single-function pipeline; see `pipeline/__init__.py` for the run order.
Since 2026-11-22 it first writes the run index, `run_index.html` and `run_manifest.json` (`report/run_index.py`): every file
this run wrote into the main report's folder, linked from one page and listed for programs. It runs last so every other stage
has written its files; a failure is logged and never stops the run."""
from __future__ import annotations

from pathlib import Path

from core.version import REPORT_VERSION
from pipeline.common import (
    ArtifactKind,
    _biological_age_summary_line,
    _stamp_html,
    emit_json,
    emit_text,
    log,
    run_chat,
)
from pipeline.context import RunContext


def write_run_index(output_path: Path, report_mode: str = "comprehensive") -> Path | None:
    """Write `run_index.html` and `run_manifest.json` beside the main report; the index's path, or None when not written.

    The list is this process's emission ledger, cut to the files under the report's folder (`report.run_index`), so it names
    what this run wrote and nothing else that happens to be in the folder."""
    try:
        from core import build_stamp
        from core.artifact_emission import emission_records
        from report import run_index as ri
        folder = Path(output_path).parent
        outputs, elsewhere = ri.outputs_written(folder, emission_records())
        manifest = ri.build_manifest(outputs, main_report=Path(output_path).name, elsewhere=elsewhere,
                                     report_version=REPORT_VERSION, build=build_stamp.build_stamp()["marker"],
                                     report_mode=report_mode)
        emit_json(folder / "run_manifest.json", manifest, indent=2,
                  writer_id="pipeline.run_manifest", artifact_kind=ArtifactKind.JSON_PAYLOAD)
        index_path = folder / "run_index.html"
        emit_text(index_path, _stamp_html(ri.render_index_html(manifest)),
                  writer_id="pipeline.run_index", artifact_kind=ArtifactKind.HTML_REPORT)
        return index_path
    except Exception as e:      # never BaseException: an emission refusal (EmissionDenied) still propagates
        log(f"  WARNING: run index not written: {e}")
        return None


def run(ctx: RunContext):
    """Stage 29 of 29: console summary; optional chat; exit code.

    Reads: addiction_genetics_result, ancestry_result, apoe_genotype, blood_type_result, bloodwork_result, carrier_result, clinical_variants_result, deep_ancestry_result, detox_result, economics_result, environmental_optimization_result, family_planning_result, holistic_synthesis_result, immunogenetics_result, interactions_result, mt_result, neurochemistry_result, novel_variants_result, output_path, pgx_result, polygenic_traits_result, prs_result, tier1_results, traits_result, urologic_result, voi_result, y_result.
    Writes: nothing later stages read.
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
    if "carrier_result" in ctx:
        carrier_result = ctx.carrier_result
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
    if "holistic_synthesis_result" in ctx:
        holistic_synthesis_result = ctx.holistic_synthesis_result
    if "immunogenetics_result" in ctx:
        immunogenetics_result = ctx.immunogenetics_result
    if "interactions_result" in ctx:
        interactions_result = ctx.interactions_result
    if "mt_result" in ctx:
        mt_result = ctx.mt_result
    if "neurochemistry_result" in ctx:
        neurochemistry_result = ctx.neurochemistry_result
    if "novel_variants_result" in ctx:
        novel_variants_result = ctx.novel_variants_result
    if "output_path" in ctx:
        output_path = ctx.output_path
    if "pgx_result" in ctx:
        pgx_result = ctx.pgx_result
    if "polygenic_traits_result" in ctx:
        polygenic_traits_result = ctx.polygenic_traits_result
    if "prs_result" in ctx:
        prs_result = ctx.prs_result
    if "tier1_results" in ctx:
        tier1_results = ctx.tier1_results
    if "traits_result" in ctx:
        traits_result = ctx.traits_result
    if "urologic_result" in ctx:
        urologic_result = ctx.urologic_result
    if "voi_result" in ctx:
        voi_result = ctx.voi_result
    if "y_result" in ctx:
        y_result = ctx.y_result
    index_path = write_run_index(output_path, getattr(args, "report_mode", None) or "comprehensive")
    log(f"Done! Open {output_path} in your browser.")
    if index_path is not None:
        log(f"Every file from this run: {index_path}")
    if apoe_genotype:
        log(f"APOE Genotype:    {apoe_genotype}")
    log(f"Y-DNA Haplogroup: {y_result.get('haplogroup_path', 'Unknown')}")
    if mt_result:
        from ancestry.mt_haplogroup import reported_mt_haplogroup
        log(f"mtDNA Haplogroup: {reported_mt_haplogroup(mt_result) or 'Unknown'}")
    log(_biological_age_summary_line(bloodwork_result,
                                     bool(getattr(args, "bloodwork", None))))
    risk_count = len([r for r in tier1_results
                      if (r["risk_copies"] or 0) > 0])
    log(f"Variants matched: {len(tier1_results)} | Risk alleles found: {risk_count}")
    log("=" * 60)

    # ── v3: optional Chat REPL ── (never with --no-ai: closure pass 2026-09-28)
    if args.chat and getattr(args, "no_ai", False):
        log("Chat skipped: --no-ai")
    elif args.chat:
        if run_chat is None:
            log("Chat module not available")
        else:
            run_chat(
                model=args.model,
                tier1_path=output_path.parent / "tier1_results.json",
                pgx_result=pgx_result, prs_result=prs_result,
                traits_result=traits_result, carrier_result=carrier_result,
                interactions_result=interactions_result,
                ancestry_result=ancestry_result,
                bloodwork_result=bloodwork_result,
                detox_result=detox_result,
                urologic_result=urologic_result,
                deep_ancestry_result=deep_ancestry_result,
                blood_type_result=blood_type_result,
                immunogenetics_result=immunogenetics_result,
                neurochemistry_result=neurochemistry_result,
                addiction_genetics_result=addiction_genetics_result,
                holistic_synthesis_result=holistic_synthesis_result,
                clinical_variants_result=clinical_variants_result,
                novel_variants_result=novel_variants_result,
                voi_result=voi_result,
                polygenic_traits_result=polygenic_traits_result,
                environmental_optimization_result=environmental_optimization_result,
                family_planning_result=family_planning_result,
                economics_result=economics_result,
                y_result=y_result,
                mt_result=mt_result,
            )

    return 0
