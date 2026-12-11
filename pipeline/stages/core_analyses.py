# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Stage 7 of 29: QC, drug-gene (PGx) calls, drug interactions, carrier screen, polygenic scores, traits, counseling triggers, references; PGS Catalog panels, reconciliation.

Layer: L4 orchestration. The stage body is unchanged from the single-function pipeline; see `pipeline/__init__.py` for the run order."""
from __future__ import annotations

from typing import TYPE_CHECKING

from pipeline.common import (
    PROFESSIONAL_MODULES_LOADED, _MODULE_LOAD_ERROR, _provenance_path, _with_original_identity,
    analyze_carriers, analyze_expanded_pgs, analyze_pgx, analyze_polygenic_scores, collect_references_used,
    detect_interactions, evaluate_counseling_triggers, log, predict_traits, resolve_stated_sex, run_qc,
)
from pipeline.context import RunContext

if TYPE_CHECKING:
    from typing import Literal


def run(ctx: RunContext):
    """Stage 7 of 29: QC, drug-gene (PGx) calls, drug interactions, carrier screen, polygenic scores, traits, counseling triggers, references; PGS Catalog panels, reconciliation.

    Reads: apoe_genotype, carrier_result, counseling_result, cyp2d6_from_reads, database, detected_build, evidence_reader, file_format, hla_from_reads, interactions_result, pgx_result, prs_result, qc_result, read_source, references_used, snps_df, tier1_results, traits_result, vcf_profile.
    Writes: ancestry_result, carrier_result, counseling_result, expanded_pgs_result, interactions_result, medications_result, pgx_result, pharmcat_result, prs_result, qc_result, references_used, traits_result.
    """
    args = ctx.args
    if "apoe_genotype" in ctx:
        apoe_genotype = ctx.apoe_genotype
    if "carrier_result" in ctx:
        carrier_result = ctx.carrier_result
    if "counseling_result" in ctx:
        counseling_result = ctx.counseling_result
    if "cyp2d6_from_reads" in ctx:
        cyp2d6_from_reads = ctx.cyp2d6_from_reads
    if "hla_from_reads" in ctx:
        hla_from_reads = ctx.hla_from_reads
    if "database" in ctx:
        database = ctx.database
    if "detected_build" in ctx:
        detected_build = ctx.detected_build
    if "evidence_reader" in ctx:
        evidence_reader = ctx.evidence_reader
    if "file_format" in ctx:
        file_format = ctx.file_format
    if "interactions_result" in ctx:
        interactions_result = ctx.interactions_result
    if "pgx_result" in ctx:
        pgx_result = ctx.pgx_result
    if "prs_result" in ctx:
        prs_result = ctx.prs_result
    if "qc_result" in ctx:
        qc_result = ctx.qc_result
    if "references_used" in ctx:
        references_used = ctx.references_used
    if "snps_df" in ctx:
        snps_df = ctx.snps_df
    if "tier1_results" in ctx:
        tier1_results = ctx.tier1_results
    if "traits_result" in ctx:
        traits_result = ctx.traits_result
    vcf_profile = ctx.vcf_profile if "vcf_profile" in ctx else None

    if PROFESSIONAL_MODULES_LOADED:
        log("Running professional-grade analyses ...")
        try:
            # Pass the callset so domain callability can ask whether a
            # position was sequenced, not merely whether an rsID survived
            # annotation. On a gVCF those are different questions and only
            # the first one is meaningful.
            _qc_is_vcf = False
            try:
                from core import genome_input as _gi_qc
                _qc_is_vcf = _gi_qc.looks_like_vcf(args.dna_file)
            except ImportError:     # looks_like_vcf catches its own read errors
                _qc_is_vcf = False
            # Whole-genome input only: on a chip, a row the chip did not assay is simply absent, and listing hundreds
            # of them would bury the few a genome file genuinely cannot be checked for.
            _unplaced: list = []
            if _qc_is_vcf:
                try:
                    from core.tier1 import curated_rows_without_position
                    _unplaced = curated_rows_without_position(database, snps_df)
                except Exception as _e:
                    log(f"  WARNING: listing the curated rows with no genome position failed ({type(_e).__name__}: {_e}); the QC page cannot say which were not checked")
                    _unplaced = []
            qc_result = run_qc(
                snps_df, filepath=args.dna_file,
                tier1_match_count=len(tier1_results),
                # a chip export is named by its kind, not by the company whose layout the parser recognized (the console line's rule)
                file_format=(file_format if _qc_is_vcf or str(args.dna_file).lower().endswith(
                    (".bam", ".cram", ".fastq", ".fq", ".fastq.gz", ".fq.gz")) else "consumer DNA chip file"),
                db_size=len(database),
                vcf_path=(args.dna_file if _qc_is_vcf else ""),
                build=(detected_build if _qc_is_vcf else ""),
                tier1_unplaced=_unplaced,
                vcf_profile=(vcf_profile if _qc_is_vcf else None),
            )
            if _provenance_path(args) != args.dna_file:
                qc_result = _with_original_identity(qc_result, _provenance_path(args), args.dna_file, getattr(args, "sample", None))
            _cg = qc_result.get("callable_genome") or {}
            log(f"  QC: {qc_result['grade']} (record call rate {qc_result['callability_pct']}%, "
                f"avg domain coverage {qc_result['average_domain_callability']}%"
                + (f", callable genome {_cg['pct']}%" if _cg.get("pct") is not None else
                   f", callable genome not measured: {_cg['reason']}" if _cg.get("reason") else "") + ")")
            _rs = ctx.read_source if "read_source" in ctx else None
            _kar = None
            if _rs is not None and callable(getattr(_rs, "karyotype", None)):
                _cc = (qc_result or {}).get("sex_calls_counts") or {}
                _xc = int(_cc.get("x_called", 0))
                _kar = _rs.karyotype(x_het_fraction=(_cc.get("x_het", 0) / _xc if _xc else None), x_het_called=_xc)
            qc_result = resolve_stated_sex(qc_result, getattr(args, "sex", None),
                                           log, getattr(args, "sex_source", None), karyotype=_kar)
        except Exception as e:
            log(f"  WARNING: QC failed: {e}")
        try:
            prs_result = analyze_polygenic_scores(
                snps_df,
                sex=(qc_result["inferred_sex"] if qc_result else None),
            )
            n_high = sum(1 for p in prs_result["panels"].values()
                         if p["result"].get("tier") in ("Elevated", "High"))
            log(f"  PRS: {len(prs_result['panels'])} panels, {n_high} elevated/high tier")
        except Exception as e:
            log(f"  WARNING: PRS failed: {e}")
        try:
            pgx_result = analyze_pgx(snps_df, cyp2d6_read_call=cyp2d6_from_reads, hla_direct_typing=hla_from_reads)
            log(f"  PGx: {pgx_result['n_genes_tested']} genes, "
                f"{pgx_result['n_actionable_findings']} actionable drug findings, "
                f"{pgx_result.get('n_database_findings', 0)} drug-database matches")
            # The ClinVar table has warned when it goes stale since it shipped;
            # the drug database never did, because it carried no date to check.
            _fresh = pgx_result.get("drug_database_freshness") or {}
            if _fresh.get("stale"):
                log(f"  {_fresh['message']} Refresh is MANUAL -- "
                    "see data/drug_database.json provenance.refresh")
            elif _fresh.get("available") is False:
                log(f"  Drug database age unknown: {_fresh.get('reason', '')}")
        except Exception as e:
            log(f"  WARNING: PGx failed: {e}")
        # PharmCAT as a second opinion on the drug-gene calls (core/pharmcat_calls.py, 2026-12-04): display only, never read by pgx/ or a recommendation.
        pharmcat_result = None
        try:
            import tempfile as _tf_pc
            from pathlib import Path as _Path_pc

            from core.pharmcat_calls import run_pharmcat
            _pc = run_pharmcat(args.dna_file, detected_build if "detected_build" in ctx else None,
                               _Path_pc(_tf_pc.gettempdir()) / "genomelens-callers", reference=getattr(args, "reference", None))
            pharmcat_result = _pc.as_dict()
            log(f"  PharmCAT second opinion: {len(_pc.genes)} genes called (PharmCAT {_pc.pharmcat_version})" if _pc.usable else f"  PharmCAT second opinion: {_pc.reason}")
        except Exception as _pe:
            pharmcat_result = {"status": "failed", "reason": f"failed: {type(_pe).__name__}"}
            log(f"  WARNING: the PharmCAT second opinion failed ({type(_pe).__name__}); the GenomeLens calls stand")
        try:
            interactions_result = detect_interactions(snps_df)
            log(f"  Compound interactions: {interactions_result['n_findings']} findings")
        except Exception as e:
            log(f"  WARNING: Interactions module failed: {e}")
        try:
            carrier_result = analyze_carriers(snps_df, evidence_reader=evidence_reader)
            log(f"  Carrier status: {carrier_result['n_affected']} affected, "
                f"{carrier_result['n_carriers']} carriers, "
                f"{carrier_result['n_untested']} untested")
            if evidence_reader is not None:
                _es: dict[str, int] = {}
                _b: Literal["affected", "carriers", "not_carriers", "unresolved", "untestable"]
                for _b in ("affected", "carriers", "not_carriers",
                           "unresolved", "untestable"):
                    for _r in carrier_result.get(_b) or ():
                        _st = _r.get("evidence_state")
                        if _st:
                            _es[_st] = _es.get(_st, 0) + 1
                if _es:
                    log("  Carrier evidence states: "
                        + ", ".join(f"{v} {k}" for k, v in sorted(_es.items())))
        except Exception as e:
            log(f"  WARNING: Carrier module failed: {e}")
        try:
            traits_result = predict_traits(snps_df)
            log(f"  Traits: {traits_result['n_predictions']} predictions, "
                f"{traits_result['n_not_tested']} not tested")
        except Exception as e:
            log(f"  WARNING: Traits failed: {e}")
        try:
            references_used = collect_references_used(tier1_results)
            log(f"  References: {len(references_used)} cataloged variants matched")
        except Exception as e:
            log(f"  WARNING: References failed: {e}")
        try:
            counseling_result = evaluate_counseling_triggers(
                tier1_results=tier1_results,
                apoe_genotype=apoe_genotype or "",
                pgx_results=pgx_result or {"actionable_findings": []},
                prs_results=prs_result or {"panels": {}},
                carrier_results=carrier_result or {"affected": []},
                interactions_results=interactions_result or {"findings": []},
            )
            log(f"  Counseling triggers: {counseling_result['n_triggers']}")
        except Exception as e:
            log(f"  WARNING: Counseling module failed: {e}")
    else:
        log(f"Professional modules NOT loaded ({_MODULE_LOAD_ERROR}); using core analysis only.")

    # ── v3 modules: expanded PGS Catalog + ancestry PCA + medications ──
    expanded_pgs_result: dict | None = None
    ancestry_result: dict | None = None
    medications_result: dict | None = None

    if analyze_expanded_pgs is not None:
        try:
            log("Running expanded PGS Catalog panels ...")
            # COORDINATE JOIN FOR WHOLE GENOMES. Pass the callset and its
            # build so PGS can match on position instead of rsID. On a gVCF the
            # rsID join silently selects for non-reference sites — hom-ref
            # calls carry no rsID — which biased every score upward. A chip
            # export has no VCF path here and keeps the rsID path, which is
            # correct for it.
            _is_vcf = False
            try:
                from core import genome_input as _gi_pgs
                _is_vcf = _gi_pgs.looks_like_vcf(args.dna_file)
            except ImportError:     # looks_like_vcf catches its own read errors
                _is_vcf = False
            # A public input's score is reused when a cohort is re-run
            # (core.pgs_cache; off unless the runner enables it).
            from core import pgs_cache as _pgs_cache
            _pgs_cp = _pgs_cache.cache_path(
                args.dna_file if _is_vcf else None,
                detected_build if _is_vcf else None,
                (qc_result or {}).get("inferred_sex"), log=log)
            expanded_pgs_result = _pgs_cache.load(_pgs_cp)
            if expanded_pgs_result is not None:
                log(f"  Expanded PGS reused from the public-input cache "
                    f"({_pgs_cp.name[:12]})")
            else:
                expanded_pgs_result = analyze_expanded_pgs(
                    snps_df, sex=(qc_result or {}).get("inferred_sex"),
                    vcf_path=(args.dna_file if _is_vcf else None),
                    build=(detected_build if _is_vcf else None),
                )
                if expanded_pgs_result.get("available"):
                    _pgs_cache.store(_pgs_cp, expanded_pgs_result)
            if expanded_pgs_result.get("available"):
                hf = expanded_pgs_result.get("headline_findings", [])
                log(f"  Expanded PGS: {expanded_pgs_result['n_panels']} panels, "
                    f"{len(hf)} elevated/high tier")
            else:
                log(f"  Expanded PGS not available: {expanded_pgs_result.get('reason','')}")
        except Exception as e:
            log(f"  WARNING: Expanded PGS failed: {e}")

    # CROSS-MODULE RECONCILIATION. Both scoring modules answer for the same
    # seven conditions and their answers were printed side by side with nothing
    # marking a disagreement. Run it where both results exist, and log the
    # divergences — a check that is computed and never surfaced is the same
    # defect as no check at all.
    prs_pgs_reconciliation: list[dict] = []
    if prs_result and expanded_pgs_result:
        try:
            from risk.pgs_catalog import attach_reconciliation, reconcile_prs_pgs
            prs_pgs_reconciliation = reconcile_prs_pgs(
                prs_result, expanded_pgs_result)
            # ON THE CARDS, NOT ONLY IN THE LOG (HV-25): each comparison rides on the two panels it compares.
            attach_reconciliation(prs_result, expanded_pgs_result, prs_pgs_reconciliation)
            _div = [r for r in prs_pgs_reconciliation if r["divergent"]]
            log(f"  PRS/PGS reconciliation: {len(prs_pgs_reconciliation)} "
                f"condition(s) scored by both, {len(_div)} divergent")
            for r in _div:
                log(f"    DIVERGENT {r['condition']}: curated "
                    f"{r['curated_percentile']}th ({r['curated_tier']}) vs "
                    f"catalog {r['catalog_percentile']}th "
                    f"({r['catalog_tier']}) — gap {r['percentile_gap']}")
        except Exception as e:
            log(f"  WARNING: PRS/PGS reconciliation failed: {e}")
    ctx.save(locals(), ("ancestry_result", "carrier_result", "counseling_result", "expanded_pgs_result", "interactions_result", "medications_result", "pgx_result", "pharmcat_result", "prs_result", "qc_result", "references_used", "traits_result",))
