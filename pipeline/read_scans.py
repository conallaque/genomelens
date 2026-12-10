# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The read-level scans run on an attached alignment after CYP2D6 and HLA: repeat expansions, mitochondrial DNA, clonal hematopoiesis, with no provider file the SMN1 and SMN2 copy numbers, and
(P1.3, 2026-11-30) the in-house readers of GBA1/GBAP1, HBA2/HBA1 and PMS2/PMS2CL on a GRCh38 alignment. 2026-11-07.

Layer: L4 orchestration. Called by stage 3 (`pipeline/stages/reads.py`) with the attached `ReadSource`. Each scan is a pinned, permissively licensed external
caller behind an adapter that returns a typed result (`core/repeat_eh.py`, `core/mito_reads.py`, `core/chip_reads.py`); a scan that cannot run (tool or
Java or reference missing, a tool failure, no reads) comes back as `not_assessed` with its reason and never as a negative, and one scan failing never stops
the others or the run. The sex the reads measure (X depth) goes to the repeat caller, which needs it for X-linked loci.
"""
from __future__ import annotations

import tempfile
from collections.abc import Callable
from pathlib import Path
from typing import Any


def _work() -> Path:
    return Path(tempfile.gettempdir()) / "genomelens-callers"


def run_repeat_scan(args: Any, read_source: Any, log: Callable[[str], None]):
    """Repeat expansions at every catalog locus, or None when the scan itself could not start."""
    try:
        from core.repeat_eh import call_repeats, sex_from_ploidy
        from core.sex_karyotype import sex_for_repeats
        _kar = getattr(read_source, "karyotype", None)
        # the X copy number the depth measured sets the X loci's ploidy (two or three copies are diploid-or-more, one is hemizygous); a property of the reads, then --sex
        sex = (sex_for_repeats(_kar()) if callable(_kar) else None) or sex_from_ploidy(getattr(read_source, "sex_ploidy", None)) or getattr(args, "sex", None)
        scan = call_repeats(args.bam, _work(), sex=sex, slice_reference=getattr(args, "reference", None))
    except Exception as e:                                       # one scan failing must not stop the run
        log(f"  WARNING: repeat-expansion scan failed ({type(e).__name__}); repeats stay not assessed")
        return None
    if scan.usable:
        n_ok = sum(1 for c in scan.calls if c.status.carries_a_count)
        log(f"  Repeat expansions scanned (ExpansionHunter {scan.provenance.get('tag')}): {len(scan.calls)} loci, "
            f"{n_ok} with a repeat count; sex {scan.sex or 'not determined'}; coverage {scan.coverage or 0:.0f}x")
    else:
        log(f"  Repeat expansions: not assessed ({scan.reason})")
    return scan


def run_mito_scan(args: Any, read_source: Any, log: Callable[[str], None]):
    """Mitochondrial variants, haplogroup and contamination check, or None when the scan itself could not start."""
    try:
        from core.mito_reads import call_mito
        scan = call_mito(args.bam, _work(), reference=getattr(args, "reference", None))
    except Exception as e:
        log(f"  WARNING: mitochondrial scan failed ({type(e).__name__}); mtDNA stays not assessed")
        return None
    if scan.usable:
        n_het = sum(1 for v in scan.variants if not v.homoplasmic)
        log(f"  Mitochondrial DNA scanned (mutserve {scan.provenance.get('mutserve')}): {len(scan.variants)} variants "
            f"({n_het} heteroplasmic), mean depth {scan.mean_depth}x, haplogroup {scan.haplogroup or 'not named'}, "
            f"contamination {scan.contamination or 'not checked'}")
    else:
        log(f"  Mitochondrial DNA: not assessed ({scan.reason})")
    return scan


def run_chip_scan(args: Any, read_source: Any, log: Callable[[str], None]):
    """Clonal-hematopoiesis driver variants in blood DNA, or None when the scan itself could not start."""
    try:
        from core.chip_reads import call_chip
        scan = call_chip(args.bam, _work(), slice_reference=getattr(args, "reference", None))
    except Exception as e:
        log(f"  WARNING: clonal-hematopoiesis scan failed ({type(e).__name__}); CHIP stays not assessed")
        return None
    if scan.usable:
        limit = f"{scan.min_detectable_vaf:.0%}" if scan.min_detectable_vaf else "unknown"
        log(f"  Clonal hematopoiesis scanned (Mutect2, {scan.n_genes} genes): {len(scan.findings)} driver variant(s) in clones above about {limit} of blood cells; "
            f"median depth {scan.median_depth or 0:.0f}x")
    else:
        log(f"  Clonal hematopoiesis: not assessed ({scan.reason})")
    return scan


def provider_smn_file(args: Any) -> str | None:
    """The provider's DRAGEN SMN caller output for this sample (`--smn-calls`, else `<prefix>.smn.tsv` / `.targeted.json` beside the variant file), or None.

    It is the person's own caller output and stage 12 reads it as before; the reads are then not run through a second SMN caller."""
    path = getattr(args, "smn_calls", None)
    if path:
        return str(path)
    dna = getattr(args, "dna_file", None)
    if not dna:                                                  # a run from reads alone has no variant file, so there is no file beside it
        return None
    try:
        from core.smn_calls import smn_sibling_path
        return smn_sibling_path(dna) or None
    except (TypeError, ValueError, OSError):                     # a path that cannot be read is "no file"; the file route logs its own problems
        return None


def run_smn_scan(args: Any, read_source: Any, log: Callable[[str], None]):
    """SMN1 and SMN2 copy numbers from the reads (the pinned SMNCopyNumberCaller, core/smn_calls.py), or None when the scan did not run.

    Not run when the provider gave a DRAGEN SMN file: that is the person's own caller output and is read in stage 12. A tool that cannot run is `not_assessed`, never a normal copy
    number; a tool that declines, or whose own coverage check fails, is `no_call` and is passed on as a no-call."""
    if provider_smn_file(args):
        log("  SMN1 and SMN2: the provider's DRAGEN SMN caller file is used; the reads are not run through a second caller")
        return None
    try:
        from core.smn_calls import call_smn
        scan = call_smn(args.bam, _work(), reference=getattr(args, "reference", None))
    except Exception as e:
        log(f"  WARNING: SMN scan failed ({type(e).__name__}); SMN1 stays not assessed")
        return None
    if scan.status == "called" and scan.call is not None:
        c = scan.call
        log(f"  SMN1 and SMN2 read from the reads ({c.caller}): SMN1 {c.smn1_cn}, SMN2 {c.smn2_cn}, exon 7-8 deleted copies {c.smn2_delta78_cn}; "
            f"median depth {scan.qc.get('median_depth')}x, coverage MAD {scan.qc.get('coverage_mad')}")
    elif scan.status == "no_call":
        log(f"  SMN1 and SMN2 from the reads: no call ({scan.reason}); SMN1 copy number stays unknown")
    else:
        log(f"  SMN1 and SMN2 from the reads: not assessed ({scan.reason})")
    return scan


def run_structural_scan(args: Any, read_source: Any, log: Callable[[str], None]):
    """Whole-gene deletions counted from read depth (core/structural_alleles.py), as {gene: StructuralCall}, or None when the scan did not run.

    Each call is labeled "Calculated from read depth" and carries its confidence; a locus that cannot be counted is `not_assessed`, never a normal copy number."""
    try:
        from core.structural_alleles import call_structural
        calls = call_structural(args.bam, getattr(args, "reference", None))
    except Exception as e:
        log(f"  WARNING: structural copy-number scan failed ({type(e).__name__}); those loci stay not assessed")
        return None
    for g, c in calls.items():
        if c.status == "called":
            log(f"  {g} {c.detail.get('feature')} from read depth: {c.copies} copies of the window, {c.deleted_copies} carrying the deletion ({c.confidence} confidence)")
        else:
            log(f"  {g} {c.detail.get('feature') or ''} from read depth: {c.status.replace('_', ' ')} ({c.reason})")
    return calls


def _hard_gene_modules() -> tuple[tuple[str, Any, Callable[..., Any], str], ...]:
    """The hard-gene readers (P1.3, 2026-11-30): in-house, clean-room readers on core/paralog_pooled.py, run in this order after the pinned tools, as (key, module, its call, words)."""
    from core import gba_reads, hba_reads, pms2_reads
    return (("gba_scan", gba_reads, gba_reads.call_gba, "GBA1 and GBAP1"), ("hba_scan", hba_reads, hba_reads.call_hba, "HBA2 and HBA1"),
            ("pms2_scan", pms2_reads, pms2_reads.call_pms2, "PMS2 and PMS2CL"))


def _not_assessed(mod: Any, reason: str):
    """A reader's own not-assessed call, so the report says why and never reads it as normal."""
    from core import paralog_pooled as P
    pair = P.load_pair(mod.PAIR_KEY)
    return mod.interpret(P.PooledCall("not_assessed", reason, pair.gene, pair.paralog, None, None, None, None, None, None, 0, len(pair.sites), (), (), ()))


def run_hard_gene_scans(args: Any, read_source: Any, log: Callable[[str], None]) -> dict:
    """GBA1/GBAP1, HBA2/HBA1 and PMS2/PMS2CL from the reads (core/gba_reads.py, core/hba_reads.py, core/pms2_reads.py), each {key: call or None}.

    The readers' sites are written per build (GRCh38, and GRCh37 lifted by `tools/builders/build_grch37_paralog_sites.py`, ledger E-946), so an alignment the header does not show to be one of those is not read: each reader comes back `not_assessed` with that reason, never a count at the wrong
    place. A reader that fails comes back `not_assessed` with the failure named, and never stops the others or the run."""
    build = str(getattr(read_source, "build", "unknown") or "unknown").lower()
    out: dict = {}
    for key, mod, call_fn, words in _hard_gene_modules():
        try:
            if build not in ("grch38", "grch37"):
                why = "the alignment's genome build could not be read from its header, and this reader's sites are written for GRCh38 and GRCh37 only"
                out[key] = _not_assessed(mod, why)
                log(f"  {words} from the reads: not assessed ({why})")
                continue
            call = call_fn(args.bam, _work(), reference=getattr(args, "reference", None), build=build)
        except Exception as e:                                   # one reader failing must not stop the run
            no_table = isinstance(e, KeyError) and build == "grch37"          # a pair whose lift to GRCh37 failed has no table: not run, never read at GRCh38 positions
            log(f"  WARNING: the {words} reader {'has no GRCh37 site table' if no_table else 'failed'} ({type(e).__name__}); it stays not assessed")
            try:
                out[key] = _not_assessed(mod, "this reader has no GRCh37 site table, so it was not run on GRCh37" if no_table else f"the reader failed on this alignment ({type(e).__name__})")
            except Exception:                                    # the site table itself could not load: nothing to say beyond the log line
                out[key] = None
            continue
        out[key] = call
        p = call.pooled
        if call.status == "called" and p is not None:
            log(f"  {words} read from the reads (in-house pooled paralog reader): {p.gene} {p.gene_cn}, {p.paralog} {p.paralog_cn}"
                + (f", {p.total_cn} copies in all" if p.total_cn is not None else "") + f"; {p.sites_used} of {p.sites_total} sites used, {len(p.tracts)} run(s)")
        else:
            log(f"  {words} from the reads: {call.status.replace('_', ' ')} ({call.reason})")
    return out


def price_read_findings(result: dict) -> dict:
    """Put the CLFS price of the clinical confirmation on every finding that needs one (an abnormal repeat, a pathogenic mitochondrial variant, a clonal-hematopoiesis driver).

    The price is a cost of the next step, from the CMS Clinical Laboratory Fee Schedule (econ/pathways/testing/test_substitution.py reads data/econ/read_assay_rates.json). It is not a
    benefit and is added to no total. The benefit GenomeLens calculates for each finding, on its own assumptions, is econ/pathways/read_scan_value.py's (decision D-041),
    computed after the economics and shown beside the finding, never in the evidence-supported total."""
    if not result or not result.get("available"):
        return result
    from econ.pathways.testing.test_substitution import confirmation_cost_for
    for row in (result.get("repeats") or {}).get("rows", []):
        if row["flag"] == "attention":
            row["confirmation"] = confirmation_cost_for("repeat", row["gene"])
    mito = result.get("mito") or {}
    for f in mito.get("findings", []):
        f["confirmation"] = confirmation_cost_for("mito")
    chip = result.get("chip") or {}
    for f in chip.get("findings", []):
        f["confirmation"] = confirmation_cost_for("chip")
    for g in (result.get("hard_genes") or {}).get("genes") or ():       # P1.3: the clinical test that confirms a hard-gene reading
        g["confirmation"] = confirmation_cost_for(g["confirm_kind"]) if g.get("confirm_kind") else None
    if result.get("karyotype"):                                         # RC9: the blood karyotype that confirms a sex-chromosome constitution read from the depth
        from risk import karyotype_finding
        result["karyotype"] = karyotype_finding.build(result["karyotype"]["call"], confirmation_cost_for("karyotype"))
    return result


def run_read_scans(args: Any, read_source: Any, log: Callable[[str], None]) -> dict:
    """The scans in a fixed order. Returns {"repeat_scan": ..., "mito_scan": ..., "chip_scan": ..., "smn_scan": ..., "structural_scan": ..., "gba_scan": ..., "hba_scan": ..., "pms2_scan": ...}; any of them may be None."""
    out = {"repeat_scan": None, "mito_scan": None, "chip_scan": None, "smn_scan": None, "structural_scan": None, "gba_scan": None, "hba_scan": None, "pms2_scan": None}
    if read_source is None or not getattr(args, "bam", None):
        return out
    out["repeat_scan"] = run_repeat_scan(args, read_source, log)
    out["mito_scan"] = run_mito_scan(args, read_source, log)
    out["chip_scan"] = run_chip_scan(args, read_source, log)
    out["smn_scan"] = run_smn_scan(args, read_source, log)
    out["structural_scan"] = run_structural_scan(args, read_source, log)
    out |= run_hard_gene_scans(args, read_source, log)
    return out
