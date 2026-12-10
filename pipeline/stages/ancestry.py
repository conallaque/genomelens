# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Stage 8 of 29: ancestry estimation.

Layer: L4 orchestration. The stage body is unchanged from the single-function pipeline; see `pipeline/__init__.py` for the run order."""
from __future__ import annotations

from pipeline.common import (
    analyze_ancestry, log,
)
from pipeline.context import RunContext


def run(ctx: RunContext):
    """Stage 8 of 29: ancestry estimation.

    Reads: ancestry_result, mt_result, snps_df, y_result.
    Writes: ancestry_result.
    """
    if "ancestry_result" in ctx:
        ancestry_result = ctx.ancestry_result
    if "mt_result" in ctx:
        mt_result = ctx.mt_result
    if "snps_df" in ctx:
        snps_df = ctx.snps_df
    if "y_result" in ctx:
        y_result = ctx.y_result

    if analyze_ancestry is not None:
        try:
            log("Running ancestry estimation ...")
            # Pass the Y-DNA / mtDNA calls so the estimate can be cross-checked
            # against the deep paternal/maternal lineages (a small autosomal
            # panel that contradicts them is flagged, not trusted at face value).
            ancestry_result = analyze_ancestry(snps_df, y_result=y_result,
                                               mt_result=mt_result)
            if ancestry_result.get("available"):
                if ancestry_result.get("ancestry_call_suppressed"):
                    log("  Ancestry: no call — fallback marker panel is too small / "
                        "selection-confounded to classify ancestry (install the 1000G "
                        "PCA reference for a real call); trait markers shown instead.")
                else:
                    primary = ancestry_result.get("primary_population", "?")
                    conf = ancestry_result.get("confidence", "?")
                    amb = " [ambiguous]" if ancestry_result.get("ambiguous") else ""
                    log(f"  Ancestry: best match {primary} "
                        f"({conf} confidence{amb}; "
                        f"{ancestry_result.get('n_aims_independent', 0)}/"
                        f"{ancestry_result.get('n_aims_expected', '?')} markers)")
            else:
                log(f"  Ancestry: {ancestry_result.get('reason','unavailable')}")
        except Exception as e:
            log(f"  WARNING: Ancestry module failed: {e}")
    ctx.save(locals(), ("ancestry_result",))
