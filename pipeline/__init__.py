# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""GenomeLens pipeline: one run of the analysis, as an ordered list of stages.

Layer: L4 orchestration. `run_pipeline(args)` is the entry point (`cli.main` -> `analyze.main` ->
`run_pipeline`). The run is `_STAGES`: each stage is the `run(ctx)` function of a module in
`pipeline/stages/`, its docstring states what it reads and writes, and values travel between stages
in a `RunContext` (`pipeline/context.py`). Shared imports and helpers live in `pipeline/common.py`.
"""
import argparse

# Names other modules and tests import from `pipeline`.
from pipeline.common import (
    _biological_age_summary_line, _build_consolidated_econ_page, _read_smn_input, _resolve_ancestry,
    _stamp_html, bloodwork_meta, intake_drugs, log, parse_dna_file, resolve_stated_sex, stated_body_size,
)
from pipeline.context import RunContext
from pipeline.stages import (
    setup, intake, reads, vcf, compare_impute, tier1, core_analyses, ancestry, medications, wellness, panels, clinical,
    supplements_novel, family, annotations, separate_arms, health_economics, synthesis, interpretation,
    personal_results, research_economics, render, consistency, documents, pages, economic_outputs, dashboard, ancient_dna,
    summary,
)

# The run, in order. See ARCHITECTURE.md for what each stage does.
_STAGES = (
    setup.run,
    intake.run,
    reads.run,
    vcf.run,
    compare_impute.run,
    tier1.run,
    core_analyses.run,
    ancestry.run,
    medications.run,
    wellness.run,
    panels.run,
    clinical.run,
    supplements_novel.run,
    family.run,
    annotations.run,
    separate_arms.run,
    health_economics.run,
    synthesis.run,
    interpretation.run,
    personal_results.run,
    research_economics.run,
    render.run,
    consistency.run,
    documents.run,
    pages.run,
    economic_outputs.run,
    dashboard.run,
    ancient_dna.run,
    summary.run,
)


def run_pipeline(args: argparse.Namespace) -> int:
    """Run the whole analysis for parsed command-line arguments; return the exit code.

    The run is the ordered list of stage functions in `_STAGES` (see ARCHITECTURE.md). Each stage reads
    what earlier stages produced from a `RunContext` and saves what later stages need; its docstring lists
    both. A stage returns an exit code only to stop the run early.
    """
    ctx = RunContext(args)
    for stage in _STAGES:
        # One line per stage, the stage's own title ("Stage 5 of 29: ..."), so a run's log says how far it got; the local
        # web page reads the last one as the run's progress (tools/run/web.py).
        log(stage_title(stage))
        exit_code: int | None = stage(ctx)
        if exit_code is not None:
            return exit_code
    return 0


def stage_title(stage) -> str:
    """The first line of a stage module's docstring: "Stage N of M: what it does"."""
    import sys
    doc = (sys.modules[stage.__module__].__doc__ or "").strip()
    return doc.splitlines()[0] if doc else stage.__module__
