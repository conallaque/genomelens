# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Stage 28 of 29: the ancient-DNA novelty page.

Layer: L4 orchestration. Writes `ancient_dna.html` beside the main report from the comparison stage 11 made
(`ancestry/ancient_dna.py`: the Y-DNA and mtDNA calls of stage 6 and a gene-level marker panel against Viking-age
Scandinavians and Celtic-speaking Iron Age Europeans, reading the alignment stage 3 attached when `--bam` was given).
A page for fun and education; since 2026-10-30 the main report also shows its family-line part, in an Ancient DNA
section after Deep Ancestry. Nothing in it reaches the economics; see `pipeline/__init__.py` for the run order."""
from __future__ import annotations

from pipeline.common import (
    ArtifactKind, _stamp_html, emit_text, log, render_ancient_dna_html,
)
from pipeline.context import RunContext


def run(ctx: RunContext):
    """Stage 28 of 29: the ancient-DNA novelty page.

    Reads: ancient_dna_result, file_label, output_path.
    Writes: nothing later stages read.
    """
    ancient_dna_result = ctx.ancient_dna_result if "ancient_dna_result" in ctx else None
    if "file_label" in ctx:
        file_label = ctx.file_label
    if "output_path" in ctx:
        output_path = ctx.output_path

    if ancient_dna_result is not None and render_ancient_dna_html is not None:
        try:
            page_path = output_path.parent / "ancient_dna.html"
            emit_text(page_path, _stamp_html(render_ancient_dna_html(ancient_dna_result, file_label=file_label)),
                      writer_id="pipeline.ancient_dna",
                      artifact_kind=ArtifactKind.HTML_REPORT)
            log(f"  Ancient-DNA page saved: {page_path}")
        except Exception as e:
            log(f"  WARNING: ancient-DNA page failed: {e}")
