# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Stage 9 of 29: medication review.

Layer: L4 orchestration. The stage body is unchanged from the single-function pipeline; see `pipeline/__init__.py` for the run order."""
from __future__ import annotations

from pipeline.common import (
    analyze_medications, log,
)
from pipeline.context import RunContext


def run(ctx: RunContext):
    """Stage 9 of 29: medication review.

    Reads: medications_result, pgx_result.
    Writes: medications_result, wellness_result.
    """
    args = ctx.args
    if "medications_result" in ctx:
        medications_result = ctx.medications_result
    if "pgx_result" in ctx:
        pgx_result = ctx.pgx_result

    if args.medications and analyze_medications is not None:
        drugs = [d.strip() for d in args.medications.split(",") if d.strip()]
        if drugs:
            log(f"Running medication review for {len(drugs)} drugs ...")
            try:
                medications_result = analyze_medications(drugs, pgx_result or {})
                log(f"  Medications: {medications_result['n_known']} cataloged, "
                    f"{medications_result['n_unknown']} unknown")
            except Exception as e:
                log(f"  WARNING: Medications module failed: {e}")

    # ── V4: wellness predictions ──
    wellness_result: dict | None = None
    ctx.save(locals(), ("medications_result", "wellness_result",))
