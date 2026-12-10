# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Stage 12 of 29: ClinVar clinical variants; gene detection.

Layer: L4 orchestration. The stage body is unchanged from the single-function pipeline; see `pipeline/__init__.py` for the run order."""
from __future__ import annotations

from core.read_phasing import make_phase_reader
from pipeline.common import (
    _read_smn_input, _read_sv_inputs, _write_variant_watch, analyze_clinical_variants, analyze_gene_detection,
    log,
)
from pipeline.context import RunContext
from risk.contracts import ClinicalVariantsResult


def _whole_gene_depth(read_source, log) -> dict | None:
    """The read-depth screen of the whole-gene deletions (HNF1B 17q12, WT1 11p13, DBT, LRIG2, GREB1L) when an alignment is attached (G3 W-02 / H-08 / H-15 / L7); None without one."""
    if read_source is None:
        return None
    from core import gene_depth
    out = {g: gene_depth.gene_copy_state(read_source, g) for g in gene_depth.NAMED}
    log("  Whole-gene read-depth screen: " + ", ".join(f"{g} {d['ratio']:.2f}" if "ratio" in d else f"{g} not assessable" for g, d in out.items()))
    return out


def _research_score(snps_df, vcf_path, build):
    """The research-only cognitive-test score (project, 2026-11-12), scored outside the expanded-PGS panels so it never
    reaches a headline, a tier, the economics or the PGS cache; None when scoring itself failed."""
    try:
        from risk.pgs_catalog import score_research_panel
        score = score_research_panel("cognitive_ability", snps_df, vcf_path=vcf_path, build=build)
        res = score["result"]
        log(f"  Research-only cognitive-test score ({score['pgs_id']}): "
            + (f"percentile {res['percentile']:.0f}, {res['coverage']['pct_callable']}% of variants used"
               if res.get("status") == "computed" else f"not computed ({res.get('reason')})"))
        return score
    except Exception as e:
        log(f"  WARNING: research-only cognitive-test score failed: {e}")
        return None


def _intelligence_markers(dna_file, clinical_variants_result, tier1_results, build, read_source, sample_identity,
                          sex, snps_df, commercial_safe=False):
    """The "Biological intelligence markers" result, or None when the section failed (logged)."""
    try:
        from core import genome_input as _imi
        from risk.intelligence_markers import analyze_intelligence_markers, chip_genotypes
        is_vcf = _imi.looks_like_vcf(dna_file)
        result = analyze_intelligence_markers(
            clinical_variants_result, tier1_results, vcf_path=(dna_file if is_vcf else None), build=build,
            read_source=read_source, read_identity=(sample_identity or {}).get("verdict"), sex=sex,
            research_score=_research_score(snps_df, dna_file if is_vcf else None, build),
            rsid_genotypes={} if is_vcf else chip_genotypes(snps_df),      # a VCF is read by position instead
            scan_rare=True, commercial_safe=commercial_safe)
        reads = result["reads"]
        log(f"  Biological intelligence markers: {len(result['genes'])} genes · {result['n_findings']} ClinVar "
            f"finding(s) in them · ClinVar screen {result['screen'].replace('_', ' ')} · reads "
            + (f"checked ({result['n_read_observed']} disease allele(s) seen)"
               if reads.get("available") else f"not checked ({reads.get('reason')})"))
        return result
    except Exception as e:
        log(f"  WARNING: Intelligence-markers section failed: {e}")
        return None


def _state_structural_calls(clinical_variants_result: ClinicalVariantsResult, sv_files, log) -> None:
    """The provider's structural-variant calls, stated on the ACMG page (risk/acmg_structural.py, G3 H-08); nothing when the clinical-variants result is not available or no event overlaps."""
    if clinical_variants_result.get("available"):
        from risk.acmg_structural import structural_summary
        summary = structural_summary(sv_files)
        if summary:
            clinical_variants_result["structural"] = summary
            log(f"  Structural calls on the ACMG page: {summary['n_events']} events, {len(summary['hits'])} overlapping an ACMG SF gene")


def _log_clinical_variants(result: ClinicalVariantsResult, log) -> None:
    """The one-line summary of the ClinVar screen in the run log, or why there is none."""
    if result.get("available"):
        log(f"  Clinical variants (ClinVar): {result['n_plp']} "
            f"P/LP · {result['n_actionable']} actionable · "
            f"{result['n_carrier']} carrier · "
            f"{result['n_affected']} affected-consistent · "
            f"{result['n_scanned']:,} records screened, "
            f"{result.get('n_indel_alleles_screened', 0):,} of their alleles insertions or deletions")
    else:
        log(f"  Clinical variants: {result.get('reason', 'n/a')}")


def run(ctx: RunContext):
    """Stage 12 of 29: ClinVar clinical variants; gene detection.

    Reads: clinical_variants_result, detected_build, output_path, qc_result, read_source, sample_identity, smn_from_reads, snps_df, tier1_results.
    Writes: clinical_variants_result, gene_detection_result, intelligence_markers_result.
    """
    args = ctx.args
    if "clinical_variants_result" in ctx:
        clinical_variants_result = ctx.clinical_variants_result
    if "detected_build" in ctx:
        detected_build = ctx.detected_build
    if "output_path" in ctx:
        output_path = ctx.output_path
    if "qc_result" in ctx:
        qc_result = ctx.qc_result
    tier1_results = None
    if "tier1_results" in ctx:
        tier1_results = ctx.tier1_results
    read_source = None
    if "read_source" in ctx:
        read_source = ctx.read_source
    sample_identity = None
    if "sample_identity" in ctx:
        sample_identity = ctx.sample_identity
    smn_from_reads = None
    if "smn_from_reads" in ctx:
        smn_from_reads = ctx.smn_from_reads
    snps_df = None
    if "snps_df" in ctx:
        snps_df = ctx.snps_df
    _sv_files = None
    if analyze_clinical_variants is not None:
        try:
            from core import genome_input as _gi
            if _gi.looks_like_vcf(args.dna_file):
                clinical_variants_result = analyze_clinical_variants(
                    args.dna_file, detected_build,
                    inferred_sex=(qc_result or {}).get("inferred_sex"), x_copies=(qc_result or {}).get("x_copies"), log=log,
                    assay_scope=getattr(args, "assay_scope", "UNKNOWN"),
                    # two heterozygous P/LP variants in a recessive gene: phase from the attached alignment's reads when there is one (core/read_phasing.py)
                    phase_reader=make_phase_reader(args.bam, reference=getattr(args, "reference", None)) if getattr(args, "bam", None) else None,
                    # known pathogenic ACMG sites the file leaves unread are read from the alignment (risk/variant_watch.py)
                    read_source=read_source, read_identity=(sample_identity or {}).get("verdict"))
                # G3 H-08: the provider's structural-variant calls, read once, are stated on the ACMG page and handed on to the condition pages below (risk/acmg_structural.py)
                _sv_files = _read_sv_inputs(args, log)
                _state_structural_calls(clinical_variants_result, _sv_files, log)
                _log_clinical_variants(clinical_variants_result, log)
                # SMN1 DOSAGE (2026-10-13): the SMA registry value prices a child's lone SMN1 point-mutation allele only when the SMN
                # caller shows one SMN1 copy; carried on the result only when a file was read, so a run without one is unchanged
                _smn = _read_smn_input(args, log, from_reads=smn_from_reads) if clinical_variants_result.get("available") else None
                if _smn:
                    clinical_variants_result["copy_number"] = _smn
                if clinical_variants_result.get("available"):
                    _write_variant_watch(clinical_variants_result, detected_build, qc_result, output_path, log)
        except Exception as e:
            log(f"  WARNING: Clinical-variants module failed: {e}")

    # ── Gene-detection screen (condition-level detail on the genes behind each condition; VCF input only) ──
    gene_detection_result: dict | None = None
    if analyze_gene_detection is not None:
        try:
            from core import genome_input as _gdi
            if _gdi.looks_like_vcf(args.dna_file):
                _sv_files = _sv_files if _sv_files is not None else _read_sv_inputs(args, log)
                _depth = _whole_gene_depth(ctx.read_source if "read_source" in ctx else None, log)
                gene_detection_result = analyze_gene_detection(
                    args.dna_file, detected_build,
                    inferred_sex=(qc_result or {}).get("inferred_sex"),
                    assay_scope=getattr(args, "assay_scope", "UNKNOWN"), log=log, section="all", sv_files=_sv_files, gene_depth=_depth)
                if gene_detection_result.get("available"):
                    _uro = [c for c in gene_detection_result["conditions"].values() if c.get("section") == "urologic"]
                    for _cid, _c in gene_detection_result["conditions"].items():
                        if _c.get("section") == "urologic" and _c["status"] in ("none_detected", "small_variants_only"):
                            continue                                  # the urologic block is long; its clean results are summarized below
                        log(f"  Gene detection ({_c['short']}): {_c['status'].replace('_', ' ')} · "
                            f"{_c['n_variants']} variant(s) read · {_c['n_pathogenic']} pathogenic")
                    if _uro:
                        log(f"  Urologic gene screen: {len(_uro)} conditions read · "
                            f"{sum(1 for c in _uro if c['status'] in ('pathogenic_detected', 'genotype_detected'))} with a finding · "
                            f"{sum(1 for c in _uro if c['status'] == 'not_assessed')} not fully assessed")
                else:
                    log(f"  Gene detection: {gene_detection_result.get('reason', 'n/a')}")
        except Exception as e:
            # A screen that could not run must say so on the page. Logging alone left the section simply absent, and an absent
            # section reads as "nothing to report".
            log(f"  WARNING: Gene-detection module failed: {e}")
            gene_detection_result = {"available": False, "assay_scope": "UNKNOWN", "assay_scope_note": "", "negative_note": "",
                                     "reason": f"The screen failed while running ({type(e).__name__}), so nothing here says anything "
                                               "about these genes."}
    # ── Biological intelligence markers (the project's 38 genes; joins the ClinVar result above to the gene table) ──
    intelligence_markers_result = _intelligence_markers(
        args.dna_file, clinical_variants_result if "clinical_variants_result" in locals() else None, tier1_results,
        detected_build if "detected_build" in locals() else None, read_source, sample_identity,
        (qc_result or {}).get("inferred_sex") if "qc_result" in locals() else None, snps_df,
        commercial_safe=getattr(args, "commercial_safe", False))
    ctx.save(locals(), ("clinical_variants_result", "gene_detection_result", "intelligence_markers_result",))
