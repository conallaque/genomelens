# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Stage 25 of 29: supplements, exercise, nutrition and bloodwork pages.

Layer: L4 orchestration. The stage body is unchanged from the single-function pipeline; see `pipeline/__init__.py` for the run order."""
from __future__ import annotations

from pipeline.common import (
    ArtifactKind, _stamp_html, emit_text, log, render_bloodwork_html, render_exercise_html,
    render_nutrition_html, render_supplements_html,
)
from pipeline.context import RunContext


def run(ctx: RunContext):
    """Stage 25 of 29: supplements, exercise, nutrition and bloodwork pages.

    Reads: bloodwork_result, exercise_result, file_label, nutrition_result, output_path, supplement_result.
    Writes: nothing later stages read.
    """
    if "bloodwork_result" in ctx:
        bloodwork_result = ctx.bloodwork_result
    if "exercise_result" in ctx:
        exercise_result = ctx.exercise_result
    if "file_label" in ctx:
        file_label = ctx.file_label
    if "nutrition_result" in ctx:
        nutrition_result = ctx.nutrition_result
    if "output_path" in ctx:
        output_path = ctx.output_path
    if "supplement_result" in ctx:
        supplement_result = ctx.supplement_result

    if supplement_result and render_supplements_html is not None:
        try:
            supp_path = output_path.parent / "supplements.html"
            emit_text(supp_path, _stamp_html(render_supplements_html(supplement_result, file_label=file_label)),
                      writer_id="pipeline.supplements",
                      artifact_kind=ArtifactKind.HTML_REPORT)
            log(f"  Supplements page saved: {supp_path}")
        except Exception as e:
            log(f"  WARNING: Supplements HTML failed: {e}")

    if exercise_result and render_exercise_html is not None:
        try:
            ex_path = output_path.parent / "exercise.html"
            # the exercise lines record no evidence tier: the page says so once
            from report.evidence_banners import with_lifestyle_line
            emit_text(ex_path, _stamp_html(with_lifestyle_line(render_exercise_html(exercise_result, file_label=file_label))),
                      writer_id="pipeline.exercise",
                      artifact_kind=ArtifactKind.HTML_REPORT)
            log(f"  Exercise page saved: {ex_path}")
        except Exception as e:
            log(f"  WARNING: Exercise HTML failed: {e}")

    if nutrition_result and render_nutrition_html is not None:
        try:
            nu_path = output_path.parent / "nutrition.html"
            # the genotype-led diet lines carry no grade of their own
            from report.evidence_banners import with_nutrition_banner
            emit_text(nu_path, _stamp_html(with_nutrition_banner(render_nutrition_html(nutrition_result, file_label=file_label))),
                      writer_id="pipeline.nutrition",
                      artifact_kind=ArtifactKind.HTML_REPORT)
            log(f"  Nutrition page saved: {nu_path}")
        except Exception as e:
            log(f"  WARNING: Nutrition HTML failed: {e}")

    if bloodwork_result and render_bloodwork_html is not None:
        try:
            bw_path = output_path.parent / "bloodwork.html"
            emit_text(bw_path, _stamp_html(render_bloodwork_html(bloodwork_result, file_label=file_label)),
                      writer_id="pipeline.bloodwork",
                      artifact_kind=ArtifactKind.HTML_REPORT)
            log(f"  Bloodwork comparison saved: {bw_path}")
        except Exception as e:
            log(f"  WARNING: Bloodwork HTML failed: {e}")
