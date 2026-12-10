# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Stage 3 of 29: attach BAM/CRAM; CYP2D6, HLA, repeat expansions, mitochondrial DNA, clonal hematopoiesis and SMN1/SMN2 from the reads.

Layer: L4 orchestration. The stage body is unchanged from the single-function pipeline; see `pipeline/__init__.py` for the run order."""
from __future__ import annotations

from pipeline.common import (
    Path, log,
)
from pipeline.context import RunContext

#: Said, in the log and on the sample-identity record, when the variant file was called from the attached alignment.
SAME_READS_NOTE = ("the variant calls were made from these same reads, so the reads agree with them by construction: this "
                   "confirms the calling, not whose genome it is")


def _identity_line(sample_identity: dict) -> str:
    """The run-log line for a sample-identity verdict (2026-11-23, lane B, B4; handed over by lane D, D1). An inconclusive
    verdict can rest on no evaluable site at all, so its concordance is None; formatting that as a percentage raised, and
    the handler logged the check as failed while the verdict itself reached the page correctly."""
    conc, n = sample_identity.get("concordance"), int(sample_identity.get("n_evaluable") or 0)
    how = (f"{conc:.1%} of {n:,} non-reference genotypes corroborated by the reads" if conc is not None
           else "no non-reference genotype in the variant file could be evaluated in the reads")
    return f"  Sample identity: {sample_identity.get('verdict')} ({how})"


def _karyotype_of(read_source):
    """The sex-chromosome call the calibrated alignment's X and Y depth gives (`core.sex_karyotype`), or None when there is no alignment or the call could not be made."""
    fn = getattr(read_source, "karyotype", None)
    try:
        return fn() if callable(fn) else None
    except Exception as e:                                       # a call that could not be made must not stop the run, and says why in the log
        log(f"  Sex-chromosome copy number from the depth not available ({type(e).__name__}: {e})")
        return None


def run(ctx: RunContext):
    """Stage 3 of 29: attach BAM/CRAM; CYP2D6, HLA, repeat expansions, mitochondrial DNA, clonal hematopoiesis and SMN1/SMN2 from the reads.

    Reads: detected_build, read_source.
    Writes: chip_scan, cyp2d6_from_reads, hla_from_reads, mito_scan, performed_from_reads, read_findings_result, read_source, repeat_scan, sample_identity, smn_from_reads.
    """
    args = ctx.args
    if "detected_build" in ctx:
        detected_build = ctx.detected_build
    if "read_source" in ctx:
        read_source = ctx.read_source
    if getattr(args, "bam", None):
        try:
            from core.reads import ReadSource
            read_source = ReadSource(args.bam,
                                     reference_fasta=getattr(args, "reference", None),
                                     expect_build=detected_build)
            _h = read_source.header_summary()
            log(f"Alignment attached: {_h['path']} "
                f"({_h['bytes'] / 1e9:.1f} GB {_h['format']}, "
                f"{_h['n_contigs']:,} contigs, {_h['build']})")
            if _h["contig_naming"] == "chr-prefixed":
                # Recorded, not silently normalized: a provider shipping a
                # chr-prefixed BAM beside an unprefixed VCF is routine, and the
                # translation is applied on every query.
                log(f"  Contig naming differs from the VCF "
                    f"(chr-prefixed; mito is {_h['mito_contig']}) — "
                    f"translated per query.")
            try:
                _bl = read_source.calibrate()
                log(f"  Baseline depth calibrated from control windows: "
                    f"{_bl:.1f}x — loci are gated relative to this, so the "
                    f"threshold travels with the file rather than being "
                    f"assumed.")
            except Exception as _ce:
                # Without a baseline, gating falls back to absolute depth and
                # MQ. Degraded, not fatal.
                log(f"  WARNING: depth calibration failed ({_ce}); read-level "
                    f"gates will use absolute thresholds only.")

            # Same build, same contigs, same coordinates — and possibly a
            # different person. Nothing above this line can tell, and if the
            # pair is wrong then every read-level result is evidence about
            # somebody else's genome.
            try:
                from core import genome_input as _gi_bam
                if _gi_bam.looks_like_vcf(args.dna_file):
                    _sc = read_source.verify_sample_identity(args.dna_file)
                    sample_identity = _sc.as_dict()
                    # CALLS MADE FROM THESE SAME READS (2026-11-23, lane B, B4). A FASTQ or BAM-only run calls its variant
                    # file from the alignment it then attaches, so the reads agree with the calls by construction: the check
                    # still runs (it catches a calling fault) but it cannot say whose genome this is, and a disagreement is a
                    # calling problem, not a sample swap.
                    _same_reads = bool(getattr(args, "calls_from_reads", False))
                    if _same_reads:
                        sample_identity.update(calls_from_same_reads=True, establishes_identity=False,
                                               note=SAME_READS_NOTE)
                    if sample_identity["verdict"] == "mismatch" and not _same_reads:
                        log("")
                        log("  SAMPLE MISMATCH — refusing to use this "
                            "alignment.")
                        log(f"    The reads corroborate only "
                            f"{sample_identity['concordance']:.1%} of the non-reference "
                            f"genotypes in the VCF, across "
                            f"{sample_identity['n_evaluable']} sites.")
                        log("    Measured reference points: ~96% for one "
                            "person's reads against their own calls, ~80% for "
                            "two unrelated genomes.")
                        log("    This looks like a BAM and a VCF from "
                            "different people. Re-run without --bam to "
                            "analyze the calls alone.")
                        log("")
                        raise SystemExit(2)
                    log(_identity_line(sample_identity))
                    if sample_identity["verdict"] == "inconclusive":
                        log("    Not enough overlapping called sites to "
                            "confirm the pair; read-level findings are "
                            "reported with that caveat.")
                    if _same_reads:
                        log(f"    {SAME_READS_NOTE[0].upper()}{SAME_READS_NOTE[1:]}."
                            + (" They disagree here, which points at the calling." if
                               sample_identity["verdict"] == "mismatch" else ""))
            except SystemExit:
                raise
            except Exception as _se:
                log(f"  WARNING: sample-identity check failed: {_se}")
        except SystemExit:
            raise
        except Exception as _e:
            log("")
            log(f"  ALIGNMENT REFUSED — {_e}")
            log("")
            raise SystemExit(2)

    # ── Read-level callers on the attached alignment (2026-10-20) ────────
    # Pinned, permissively licensed tools (core/external_callers.py), each run only when installed. A tool that cannot run leaves its
    # gene "not assessed", never negative. HLA class I typed by T1K from the reads becomes this run's HLA typing when no --hla-typing
    # file was given, and only then is the HLA class I assay counted in the replacement cost.
    hla_from_reads = None
    performed_from_reads: set = set()
    cyp2d6_from_reads = None
    if read_source is not None:
        try:
            import tempfile as _tf_d6
            from core.cyp2d6_cyrius import call_cyp2d6 as _call_d6
            cyp2d6_from_reads = _call_d6(args.bam, Path(_tf_d6.gettempdir()) / "genomelens-callers",
                                         reference=getattr(args, "reference", None))
            if cyp2d6_from_reads.usable:
                performed_from_reads.add("81226")
                log(f"  CYP2D6 called from the reads (Cyrius {cyp2d6_from_reads.provenance.get('tag')}): {cyp2d6_from_reads.diplotype}; copy number and "
                    f"hybrids resolved; filter {cyp2d6_from_reads.filter or 'none'}")
            else:
                log(f"  CYP2D6 from the reads: {cyp2d6_from_reads.status.replace('_', ' ')} "
                    f"({cyp2d6_from_reads.reason}); the SNV-based CYP2D6 result stands")
        except Exception as _de:
            cyp2d6_from_reads = None
            log(f"  WARNING: CYP2D6 calling from the reads failed ({type(_de).__name__}); the SNV-based result stands")
    if read_source is not None and not getattr(args, "hla_typing", None):
        try:
            import tempfile as _tf_hla
            from core.hla_t1k import CLASS_I as _HLA_I
            from core.hla_t1k import hla_input_from_typing as _hla_input
            from core.hla_t1k import type_hla as _type_hla
            _ht = _type_hla(args.bam, Path(_tf_hla.gettempdir()) / "genomelens-callers",
                            reference=getattr(args, "reference", None))
            if _ht.status == "called":
                _conf = {g: pr for g, pr in _ht.genes.items()
                         if g in _HLA_I and pr and all(a is not None and a.confident for a in pr)}
                _hin = _hla_input(_ht)
                if _conf and _hin:
                    hla_from_reads = _hin                      # class I in `alleles` as always; class II beside it, read by the allergy section only (G3 L6)
                if set(_conf) == set(_HLA_I):
                    performed_from_reads.add("81379")
                log(f"  HLA class I typed from the reads (T1K {_ht.provenance.get('tag')}): "
                    f"{len(_conf)} of {len(_HLA_I)} genes with confident alleles"
                    + ("" if len(_conf) == len(_HLA_I) else "; the others are reported as not assessed")
                    + (f"; class II: {len((_hin or {}).get('class_ii_alleles') or []) // 2} genes with confident alleles, read by the allergy section" if _conf and _hin else ""))
            else:
                log(f"  HLA typing from the reads: not assessed ({_ht.reason})")
        except Exception as _he:
            log(f"  WARNING: HLA typing from the reads failed ({type(_he).__name__}); HLA stays not assessed")

    # ── Repeat expansions, mitochondrial DNA and clonal hematopoiesis from the same alignment (2026-11-07; pipeline/read_scans.py).
    # Each is a pinned tool behind a typed adapter; one that cannot run is "not assessed", never negative, and never stops the run.
    from econ.pathways.testing.test_substitution import performed_from_scans
    from pipeline.read_scans import price_read_findings, run_read_scans
    from risk.read_findings import build as _build_read_findings
    _scans = run_read_scans(args, read_source, log)
    repeat_scan, mito_scan, chip_scan = _scans["repeat_scan"], _scans["mito_scan"], _scans["chip_scan"]
    # SMN1 and SMN2 from the reads (2026-11-24, lane B, B15): the engine's reading of the pinned caller's call, or None when the provider's own file is used, the tool could not run, or
    # there is no alignment. Stage 12 reads the provider's file first and this second (`pipeline.common._read_smn_input`).
    smn_from_reads = _scans["smn_scan"].engine_reading() if _scans["smn_scan"] is not None else None
    read_findings_result = price_read_findings(_build_read_findings(repeat_scan, mito_scan, chip_scan, _scans.get("gba_scan"), _scans.get("hba_scan"), _scans.get("pms2_scan"), karyotype=_karyotype_of(read_source), structural_scan=_scans.get("structural_scan")))
    if read_source is not None:
        from core.repeat_insert_size import attach_to_read_findings
        attach_to_read_findings(read_findings_result, read_source)       # G3 D-A-516: MAOA-uVNTR and 5-HTTLPR from insert sizes, labeled Estimated
    performed_from_reads |= performed_from_scans(repeat_scan, mito_scan)       # the assays these scans actually answered (replacement-cost arm)

    # ── Whole-genome VCF: back-fill curated registry positions the rsID reader
    #    dropped, and profile what the file contains that we can't yet interpret.
    vcf_profile = None
    ctx.save(locals(), ("sample_identity", "cyp2d6_from_reads", "hla_from_reads", "performed_from_reads", "read_source", "repeat_scan", "mito_scan", "chip_scan", "read_findings_result", "smn_from_reads",))
