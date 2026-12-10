# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Stage 5 of 29: second-genome comparison; optional imputation.

Layer: L4 orchestration. The stage body is unchanged from the single-function pipeline; see `pipeline/__init__.py` for the run order."""
from __future__ import annotations

from pipeline.common import (
    ArtifactKind, Path, analyze_multi_person, emit_text, imputation_available, impute_genotypes, log,
    parse_dna_file, render_multi_person_html,
)
from pipeline.context import RunContext


def run(ctx: RunContext):
    """Stage 5 of 29: second-genome comparison; optional imputation.

    Reads: snps_df.
    Writes: imputation_info, snps_df.
    """
    args = ctx.args
    if "snps_df" in ctx:
        snps_df = ctx.snps_df

    # ── Optional two-genome comparison (--compare-genome) ──
    if getattr(args, "compare_genome", None) and analyze_multi_person is not None \
            and render_multi_person_html is not None:
        try:
            log(f"Comparing against second genome: {args.compare_genome}")
            other_df = parse_dna_file(args.compare_genome)
            mp_result = analyze_multi_person(
                snps_df, other_df,
                label_a="You", label_b="Second genome")
            rel = mp_result["relationship"]
            log(f"  Relationship estimate: {rel['degree']} "
                f"(kinship φ={mp_result['king']['kinship']}, "
                f"{mp_result['king']['n_shared_snps']:,} shared SNPs, "
                f"{rel['confidence']} confidence)")
            # The destination is authorized rather than assumed. The
            # comment that stood here claimed a "gitignored filename",
            # which is false whenever --output points outside the repo,
            # and this artifact carries a second person's kinship data.
            out_dir = Path(args.output).resolve().parent
            comp_path = out_dir / "genome_comparison.html"
            emit_text(comp_path, render_multi_person_html(mp_result),
                      writer_id="pipeline.genome_comparison",
                      artifact_kind=ArtifactKind.HTML_REPORT)
            log(f"  Wrote {comp_path}")
        except Exception as e:
            log(f"  WARNING: Genome comparison failed: {e}")

    # ── Optional imputation step ──
    imputation_info: dict | None = None
    if args.impute:
        if impute_genotypes is None or imputation_available is None:
            log("ERROR: imputation module not available")
        else:
            log("Imputation requested. Checking Beagle setup ...")
            ok, reason = imputation_available()
            log(f"  {reason}")
            if ok:
                snps_df, imputation_info = impute_genotypes(
                    snps_df, args.dna_file,
                    min_r2=args.impute_min_r2,
                )
                if imputation_info.get("from_cache"):
                    log(f"  Loaded cached imputation: "
                        f"{imputation_info['n_chip']:,} chip + "
                        f"{imputation_info['n_imputed']:,} imputed")
                else:
                    log(f"  Imputation complete: "
                        f"{imputation_info['n_chip']:,} chip + "
                        f"{imputation_info['n_imputed']:,} imputed")
            else:
                log("  Proceeding without imputation.")

    # `apoe_state` is the ONE authoritative APOE claim for this run. Every
    # artifact -- report, economics, FHIR, narrative, summaries, payloads --
    # reads it. `apoe_genotype` is the display string derived from it, kept so
    # existing consumers need no signature change; nothing may re-derive APOE
    # from raw genotypes. See core/apoe_state.py and the cross-artifact gate.
    # Record HOW this run executed before anything renders a privacy claim.
    # Run 02's report asserted "All analysis runs entirely on your local
    # machine" while interpretation went to gpt-oss:120b-cloud.
    # Declared INPUT provenance (personal / public_benchmark / synthetic).
    # Never inferred from a filename: a benchmark genome's filename
    # claimed public status while its header carried no public-cohort
    # identifier at all.
    try:
        from core import input_provenance as _inprov
        _inprov.record(_inprov.from_env())
    except Exception as _e:
        log(f"  WARNING: recording the input's provenance failed ({type(_e).__name__}: {_e}); the run's provenance record is incomplete")

    try:
        from core import execution_provenance as _prov
        _prov.record(_prov.detect(
            getattr(args, "model", None),
            interpretation_used=not getattr(args, "no_ai", False)))
    except Exception as _e:
        log(f"  WARNING: recording the run's execution provenance failed ({type(_e).__name__}: {_e}); the run's provenance record is incomplete")
    ctx.save(locals(), ("imputation_info", "snps_df",))
