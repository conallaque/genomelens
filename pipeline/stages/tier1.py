# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Stage 6 of 29: tier-1 lookup, APOE, Y-DNA and mtDNA haplogroups.

Layer: L4 orchestration. The stage body is unchanged from the single-function pipeline; see `pipeline/__init__.py` for the run order."""
from __future__ import annotations

from pipeline.common import (
    analyze_mt_haplogroup, analyze_y_haplogroup, log, tier1_lookup,
)
from typing import Any

from ancestry.contracts import MtResult
from pipeline.context import RunContext


def run(ctx: RunContext):
    """Stage 6 of 29: tier-1 lookup, APOE, Y-DNA and mtDNA haplogroups.

    Reads: database, mito_scan, read_source, snps_df.
    Writes: apoe_genotype, apoe_state, carrier_result, counseling_result, interactions_result, mt_result, pgx_result, prs_result, qc_result, references_used, tier1_results, traits_result, y_result.
    """
    if "database" in ctx:
        database = ctx.database
    if "snps_df" in ctx:
        snps_df = ctx.snps_df
    read_source = ctx.read_source if "read_source" in ctx else None
    mito_scan = ctx.mito_scan if "mito_scan" in ctx else None

    tier1_results, apoe_state = tier1_lookup(snps_df, database)
    if read_source is not None:
        from core.tier1_reads import attach_reads_to_no_calls, read_genotypes
        # G3 L16: a curated locus the callset left without a genotype is COUNTED from the reads where they clear the house rules (depth, allele-fraction bands, alternate-read floor);
        # the lookup runs again with those genotypes, and a locus below the rules stays a no-call carrying the reads' statement.
        counted = read_genotypes(tier1_results, read_source)
        if counted:
            tier1_results, apoe_state = tier1_lookup(snps_df, database, read_genotypes=counted)
            log(f"  Counted from the reads for {len(counted)} curated locus/loci the callset left without a genotype")
        from core.indel_no_call_estimates import attach_estimates_to_no_calls
        attach_estimates_to_no_calls(tier1_results, read_source)          # the read evidence beside the five indel rows that stay no-calls, labeled Estimated, the call unchanged
        n_read = attach_reads_to_no_calls(tier1_results, read_source)
        if n_read:
            log(f"  Reads stated for {n_read} curated locus/loci still without a genotype")
    apoe_genotype = apoe_state.genotype

    # Y-DNA haplogroup analysis
    log("Analyzing Y-DNA haplogroup ...")
    y_result = analyze_y_haplogroup(snps_df)
    log(f"  {y_result['message']}")

    # mtDNA haplogroup analysis (maternal lineage)
    mt_result: MtResult | None = None
    if analyze_mt_haplogroup is not None:
        log("Analyzing mtDNA haplogroup ...")
        try:
            mt_call = analyze_mt_haplogroup(snps_df)
            if read_source is not None:
                mt_call = _with_reads(mt_call, read_source, mito_scan)
            mt_result = mt_call
            log(f"  {mt_call.get('message', 'mtDNA analysis complete')}")
        except Exception as e:
            log(f"  WARNING: mtDNA analysis failed: {e}")
            mt_result = None
    else:
        log("mtDNA module not available — skipping maternal-lineage analysis")

    # ── Professional-grade analyses ──
    qc_result: dict | None = None
    prs_result: dict | None = None
    pgx_result: dict | None = None
    interactions_result: dict | None = None
    carrier_result: dict | None = None
    traits_result: dict | None = None
    counseling_result: dict | None = None
    references_used: list[dict] | None = None
    ctx.save(locals(), ("apoe_genotype", "apoe_state", "carrier_result", "counseling_result", "interactions_result", "mt_result", "pgx_result", "prs_result", "qc_result", "references_used", "tier1_results", "traits_result", "y_result",))


def _with_reads(mt_result: MtResult, read_source: Any, mito_scan: Any) -> MtResult:
    """The maternal lineage when an alignment is attached (decision D-040): the reads' call where the variant file could make
    none, and the read scan's whole-genome haplogroup beside it (`ancestry.mt_haplogroup.combine_with_reads`)."""
    from ancestry.ancient_dna_reads import mt_from_reads
    from ancestry.mt_haplogroup import combine_with_reads
    reads_result = mt_from_reads(read_source) if mt_result.get("status") == "no_data" else None
    full = None
    # Why the read scan named no haplogroup, said on the page when it did not (2026-11-12).
    if mito_scan is None:
        scan_reason = "the mitochondrial scan could not start"
    elif not getattr(mito_scan, "usable", False):
        scan_reason = getattr(mito_scan, "reason", "") or "the mitochondrial scan was not assessed"
    else:
        scan_reason = None
    if mito_scan is not None and getattr(mito_scan, "usable", False) and mito_scan.haplogroup:
        prov = mito_scan.provenance or {}
        full = {"haplogroup": mito_scan.haplogroup, "quality": mito_scan.haplogroup_quality,
                "tool": f"HaploGrep 3 {prov.get('haplogrep3', '')}".strip(), "tree": prov.get("tree", ""),
                "contamination": mito_scan.contamination, "mean_depth": mito_scan.mean_depth}
    return combine_with_reads(mt_result, reads_result, full, scan_reason)

