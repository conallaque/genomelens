# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The production entry point, behind a feature flag.

ONE PATH, NEVER BOTH. `pipeline.py` chooses legacy or batched and runs
exactly one of them; there is no mode in which both feed production output.
Two interpretations of one genome reaching one report is worse than either
alone, because nothing downstream could say which it was looking at.

Default is LEGACY until parity is demonstrated. The flag is read from the
environment following the existing `GENOMELENS_ECON_SNAPSHOT` convention
(read in `pipeline/stages/annotations.py`).

THE PARITY GAP (D7c, 2026-11-23). Decided by the coordinator on the project's delegation: legacy stays the default until
the batched path covers what legacy covers, because a report must not lose what it contains. Each legacy AI output, the
results it reads, and what the batched run does with them. `LEGACY_PARITY` holds the same rows, and
`tests/unit/test_interpretation_parity.py` derives each row's coverage from the code and fails when one stops matching,
so the gap cannot change unnoticed. The rows marked none, partial or built are the work list for extending the batched path.

Six states, each derived from the code and never declared by hand: "covered" (the interpretation stage passes every result
the output reads and the batched path interprets each), "partial" (it passes some), "built" (the batched path can interpret
the result, as a unit, when it is passed, and the stage does not pass it yet: the step left is one keyword in
`pipeline/stages/interpretation.py`), "owned" (D15: the output's decisions are interpreted, one finding at a time, by a
batched section that owns them and that the stage feeds, so a second note over the same findings would interpret each twice;
`OWNED_BY` names the section and a test derives that it runs in production), "by design" (D15: the batched run does not
produce the output on purpose, and a test reads the rule that stops it; `BY_DESIGN`), and "none".

The default stays legacy until `tools/benchmark/batched_parity_gate.py` passes: every row covered, owned or by design, and the
measured violation rate of the batched module notes no worse than the legacy ones checked the same way (D15, 2026-11-23).

    legacy AI output                          reads                               batched path
    per-category texts                        tier1_results                       covered (per finding, no category text)
    executive summary                         tier1_results, module digest        by design (the front page states it from the engine's numbers)
    cross-category synthesis                  tier1_results, module digest        owned (the global synthesis)
    narrative report                          every result                        by design (skipped under batched)
    module note: clinical-variants            clinical_variants_result            owned (section clinical_variants)
    module note: novel-variants               novel_variants_result               by design (fixed engine text, no model prose)
    module note: holistic-synthesis           holistic_synthesis_result           owned (the global synthesis)
    module note: immunogenetics               immunogenetics_result               owned (section risk_susceptibility)
    module note: neurochemistry               neurochemistry_result               covered (section module_notes)
    module note: addiction-genetics           addiction_genetics_result           owned (section pharmacogenomics)
    module note: deep-ancestry                deep_ancestry_result                covered (section module_notes)
    module note: blood-type                   blood_type_result                   covered (section module_notes)
    module note: family-planning              family_planning_result              owned (section carrier_reproductive)
    module note: polygenic-traits             polygenic_traits_result             covered (section module_notes)
    module note: environmental-optimization   environmental_optimization_result   covered (section module_notes)
    module note: value-of-information         voi_result                          by design (no currency in model prose)
"""
from __future__ import annotations

import os
import resource
import sys
import time
from pathlib import Path

from .batching import new_run_id, plan_batches
from .budget import EstimatorCalibration, TokenBudget
from .candidates import UNSUPPORTED_SECTIONS, extract_all
from .engine import run_section
from .progress import RunProgress, RunState
from .reconcile import Section as _Section
from .reconcile import reconcile_section, reconciliation_report
from .runstore import CoverageLedger, RunStore, build_manifest
from .sections import (NO_PRODUCER_SECTIONS, SECTION_SPECS, Section,
                       section_is_supported)
from .workunits import WorkUnitLedger
from .synthesis import run_global_synthesis

FLAG_ENV = "GENOMELENS_BATCHED_INTERPRETATION"
RUNS_DIRNAME = "analysis_runs"

#: The parity gap, row by row (D7c; the table in the module docstring): each legacy AI output -> (the results it reads,
#: its coverage on the batched path, what the batched run does instead). Coverage is "covered" when the production
#: batched run reads every result the output reads, "partial" when it reads some, "built" when the engine can interpret
#: the result once the stage passes it, and "none" when it reads none or the output is not produced. The test derives
#: coverage from the code; a row is edited only when the code changes.
_BUILT_NOTE = "a note is made for it in the module_notes section whenever the result is passed to the run"
#: Rows with no second text on the batched path because a section already interprets the same decisions (D15): row -> (the
#: batched section that owns them, or "global_synthesis"; why). A test derives that the section is supported, that it has an
#: extractor, and that the production stage passes the result that extractor reads.
OWNED_BY: dict[str, tuple[str, str]] = {
    "module note: clinical-variants": (
        "clinical_variants", "every clinical finding is interpreted there one unit at a time, behind the identity gate; a "
        "note over the same findings would interpret each of them twice"),
    "module note: immunogenetics": (
        "risk_susceptibility", "its decisions are routed to the risk section (interpret.ownership maps the route "
        "immunogenetics to risk_susceptibility)"),
    "module note: addiction-genetics": (
        "pharmacogenomics", "its flags are medication decisions, which the pharmacogenomics section owns (route pgx)"),
    "module note: family-planning": (
        "carrier_reproductive", "its carrier findings are the carrier section's (routes carrier and reproductive)"),
    "module note: holistic-synthesis": (
        "global_synthesis", "a synthesis across the other modules; the batched run's global synthesis reads every "
        "section's summary and relates them"),
    "cross-category synthesis": (
        "global_synthesis", "the batched run's global synthesis relates the sections' findings to each other as structured "
        "observations tied to finding ids (phenotype interactions, overlapping interpretations, one variant in several contexts), "
        "checked by the truth envelope: the job the legacy cross-category prose does, in a form that can be checked"),
}
#: Rows the batched run does not produce on purpose (D15), each with the rule that stops it; a test reads the rule.
BY_DESIGN: dict[str, str] = {
    "narrative report": "the documents stage skips the narrative when batched owns interpretation: one path, never both",
    "module note: value-of-information": "the batched schema rejects any currency in model prose (interpret.schema.MONEY); "
                                         "the value of information is shown by the economics pages, from the engine",
    "executive summary": "the batched synthesis returns cross-section observations and never a summary (an unknown kind is a parse "
                         "failure, interpret.synthesis), and the report's front page states what matters first from the engine's own numbers; "
                         "a summary is the text a model is least able to be checked on, so no model writes one (the owner's decision, 2026-11-27)",
    "module note: novel-variants": "the engine writes each unclassified variant's interpretation as fixed text that states the prediction method "
                                   "and its limit (risk.novel_variants), and the batched schema has no way to say 'predicted, never established', "
                                   "so a model adds no prose about a variant the engine has not classified (the owner's decision, 2026-11-27)",
}
ACCEPTED_STATES = ("covered", "owned", "by design")

LEGACY_PARITY: dict[str, tuple[tuple[str, ...], str, str]] = {
    "per-category texts": (("tier1_results",), "covered",
                           "the clinical_variants section interprets the same tier-1 findings, one unit at a time, "
                           "with no per-category text"),
    "executive summary": (("tier1_results", "module digest"), "by design", BY_DESIGN["executive summary"]),
    "cross-category synthesis": (("tier1_results", "module digest"), "owned", OWNED_BY["cross-category synthesis"][1]),
    "narrative report": (("every result",), "by design", BY_DESIGN["narrative report"]),
    "module note: clinical-variants": (("clinical_variants_result",), "owned",
                                       OWNED_BY["module note: clinical-variants"][1]),
    "module note: novel-variants": (("novel_variants_result",), "by design", BY_DESIGN["module note: novel-variants"]),
    "module note: holistic-synthesis": (("holistic_synthesis_result",), "owned",
                                        OWNED_BY["module note: holistic-synthesis"][1]),
    "module note: immunogenetics": (("immunogenetics_result",), "owned", OWNED_BY["module note: immunogenetics"][1]),
    "module note: neurochemistry": (("neurochemistry_result",), "covered", _BUILT_NOTE),
    "module note: addiction-genetics": (("addiction_genetics_result",), "owned",
                                        OWNED_BY["module note: addiction-genetics"][1]),
    "module note: deep-ancestry": (("deep_ancestry_result",), "covered", _BUILT_NOTE),
    "module note: blood-type": (("blood_type_result",), "covered", _BUILT_NOTE),
    "module note: family-planning": (("family_planning_result",), "owned", OWNED_BY["module note: family-planning"][1]),
    "module note: polygenic-traits": (("polygenic_traits_result",), "covered", _BUILT_NOTE),
    "module note: environmental-optimization": (("environmental_optimization_result",), "covered", _BUILT_NOTE),
    "module note: value-of-information": (("voi_result",), "by design", BY_DESIGN["module note: value-of-information"]),
}


def parity_remaining() -> list[str]:
    """The rows that are not yet covered, owned or by design: what is left before the default can change."""
    return [label for label, row in LEGACY_PARITY.items() if row[1] not in ACCEPTED_STATES]


#: The default when the flag is unset. LEGACY until `tools/benchmark/batched_parity_gate.py` passes; a test ties this constant
#: to the gate's verdict in both directions, so it cannot be flipped early or left behind (D15, 2026-11-23).
BATCHED_BY_DEFAULT = False


def batched_interpretation_enabled() -> bool:
    """The flag decides when it is set ("1", "true", "yes", "on" for batched; "0", "false", "no", "off" for legacy); unset, the
    default is `BATCHED_BY_DEFAULT`, which stays legacy until the parity gate passes."""
    raw = os.environ.get(FLAG_ENV, "").strip().lower()
    if raw in ("1", "true", "yes", "on"):
        return True
    if raw in ("0", "false", "no", "off"):
        return False
    return BATCHED_BY_DEFAULT


def _peak_rss_mb() -> float:
    v = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    # ru_maxrss is BYTES on macOS and KILOBYTES on Linux. Normalizing is not
    # pedantry: read raw, the two platforms differ by a factor of 1000.
    return v / 1e6 if sys.platform == "darwin" else v / 1e3


def run_batched_interpretation(
    *,
    output_dir: Path,
    model: str,
    call=None,
    synthesis_call=None,
    budget: TokenBudget | None = None,
    run_id: str | None = None,
    log=None,
    resume: bool = True,
    **results,
) -> dict:
    """Interpret one analysis, section by section, resumably.

    `call` is injected so this is testable without a model; production
    supplies the `call_ollama`-backed adapter from `interpret.transport`,
    which carries the streaming idle guard, keep_alive, 5xx backoff and the
    single AI_NUM_CTX.

    Returns a result dict carrying the manifest, the reconciliation and the
    synthesis. Raises nothing for an interpretation failure: a failure is a
    recorded state, and the caller decides what to render.
    """
    _log = log or (lambda *a, **k: None)
    t0 = time.time()
    budget = budget or TokenBudget()
    run_id = run_id or new_run_id()
    store = RunStore(root=Path(output_dir) / RUNS_DIRNAME, run_id=run_id,
                     model_id=model)
    progress = RunProgress(run_id=run_id, log=_log)
    progress.log = _log
    coverage = CoverageLedger()
    work = WorkUnitLedger()
    calibration = EstimatorCalibration()

    _log(f"Batched interpretation: run {run_id} (model {model})")
    _log("  Preparing genomic data")

    units_by_section = extract_all(**results)
    unsupported_ids = {s.value for s in UNSUPPORTED_SECTIONS}

    # Declare the denominator BEFORE any model call, so a section cannot
    # look complete by having asked for less.
    for sid, units in units_by_section.items():
        for u in units:
            coverage.declare(u.finding_ids, section=sid)
            # Deliberate exclusions are declared AND immediately given
            # their terminal state: an exclusion that is never declared is
            # invisible, and one that is declared but never marked would
            # show up as missing. Both are silent losses wearing different
            # clothes.
            coverage.declare([f for f, _ in u.excluded_finding_ids],
                             section=sid)
            for fid, reason in u.excluded_finding_ids:
                coverage.mark_excluded(fid, reason, section=sid)

    summaries = []
    attempts_all = []
    section_reports = {}

    # ROUTE OWNERSHIP, made a production input.
    #
    # `_check_route_ownership` was dead code: `owned_finding_ids` was never
    # passed, so it returned [] unconditionally and the case it exists for
    # -- the carrier panel detecting HLA-B*57:01 while the PGx route owns
    # abacavir avoidance -- could not be detected in any real run.
    #
    # One genomic finding may legitimately appear in several sections
    # (`clinical_contexts` is a tuple for that reason). What may not happen
    # is one clinical DECISION being claimed independently by two routes.
    # Ownership is therefore per (section, finding): a section owns the
    # findings its own extractor produced for it.
    owned_by_section = {
        sid: {f for u in units for f in u.finding_ids}
        for sid, units in units_by_section.items()
    }

    for section in Section:
        sid = section.value
        if sid in NO_PRODUCER_SECTIONS:
            # declared in the taxonomy, deliberately not in the production
            # set: no analysis emits it, so there is nothing to reconcile
            continue
        units = units_by_section.get(sid, [])
        spec = SECTION_SPECS[section]

        if sid in unsupported_ids or not section_is_supported(section):
            for u in units:
                for fid in u.finding_ids:
                    coverage.mark_unsupported(
                        fid, spec.unsupported_reason or "not assessed",
                        section=sid)
            progress.mark_unsupported(sid, spec.title)
            # FULL finding ids below, not a capped sample.
            # `deterministic_cross_section_facts` iterates this tuple to find
            # one variant carrying meaning in two sections -- the GBA case
            # the taxonomy is built on -- so capping it here made the
            # motivating example undetectable by the mechanism built to
            # detect it. The PROMPT is capped separately, in
            # build_synthesis_prompt, which is where a cap belongs.
            summaries.append(reconcile_section(
                section, coverage=coverage, interpretations=[], units=units,
                batches_expected=0, batches_seen=0,
                headline_finding_ids=tuple(
                    f for u in units for f in u.finding_ids)))
            continue

        if not units:
            continue

        interpretable = [u for u in units if u.finding_ids]
        batches = plan_batches(interpretable, budget, run_id, sid, model)
        for b in batches:
            work.plan(b.batch_id, sid)
        progress.add_section(sid, spec.title, len(batches))
        stale: set[str] = set()
        todo, completed = (store.resume_plan(batches, stale_out=stale)
                           if resume else (batches, {}))
        for bid in stale:
            work.mark_stale(bid)
        if stale:
            _log(f"  {spec.title}: {len(stale)} checkpoint(s) refused -- "
                 f"membership changed since they were written; re-running")
        if completed:
            _log(f"  {spec.title}: reusing {len(completed)} checkpointed "
                 f"batch(es)")

        if call is None:
            # Nothing to interpret with. Every finding is accounted for as
            # failed, with a reason -- not dropped, and not left pending.
            # `todo`, not `batches`: iterating every batch overwrote
            # checkpointed interpretations back to failed and discarded a
            # prior run's successful work.
            for b in todo:
                for fid in b.finding_ids:
                    coverage.mark_failed(fid, "no model call configured",
                                         section=sid)
                work.mark_failed(b.batch_id)
                progress.batch_failed(sid, len(b.finding_ids))
            for bid, cached in completed.items():
                for row in cached.get("interpretations", []):
                    if row.get("finding_id"):
                        coverage.mark_interpreted(row["finding_id"], bid,
                                                  section=sid)
                work.mark_resumed(bid)
            res_interps, res_attempts = [], []
        else:
            res = run_section(sid, batches, call, coverage=coverage,
                              store=store, calibration=calibration,
                              completed=completed, work=work,
                              progress=progress.hook())
            res_interps, res_attempts = res.interpretations, res.attempts
            for a in res_attempts:
                if a.status.value == "interpretation_failed":
                    progress.batch_failed(sid)
                elif a.status.value == "completed":
                    progress.batch_done(sid, reused=(a.attempts == 0))
            section_reports[sid] = res.describe()
            attempts_all.extend(res_attempts)

        progress.section_finished(sid)
        summaries.append(reconcile_section(
            section, coverage=coverage, interpretations=res_interps,
            units=units, batches_expected=len(batches),
            owned_finding_ids=owned_by_section.get(sid),
            # identities, not events: see interpret/workunits.py
            batches_seen=work.counts_for(sid)["resolved"],
            stale_checkpoints=work.counts_for(sid)["stale_rejected"],
            unresolved_units=work.counts_for(sid)["unresolved"],
            headline_finding_ids=tuple(
                f for u in units for f in u.finding_ids)))

    progress.stage("Reconciliation", RunState.RUNNING)
    recon = reconciliation_report(summaries)
    store.save_reconciliation(recon)
    for s in summaries:
        store.save_section_summary(s.section_id, s.as_dict())
    progress.stage("Reconciliation",
                   RunState.COMPLETE if recon["complete"] else RunState.FAILED)

    progress.stage("Global synthesis", RunState.RUNNING)
    synth = run_global_synthesis(
        summaries, coverage.distinct_findings, call=synthesis_call)
    progress.stage("Global synthesis",
                   RunState.COMPLETE if synth["status"] in
                   ("completed", "not_requested") else RunState.FAILED)

    # THE GOVERNING INVARIANT, ASSERTED -- not merely reported.
    #
    # `verify()` existed with no production caller, so the one hard check in
    # the system ran only in tests. It is called here and its failure is
    # recorded as a first-class manifest field rather than raised: this is
    # an optional subsystem and must not take an analysis down, but a run
    # that cannot account for its candidates must say so in the artifact
    # that outlives it, and must not report itself complete.
    coverage_error = ""
    try:
        coverage.verify()
    except Exception as exc:            # CoverageError
        coverage_error = str(exc)
        _log(f"  COVERAGE FAILURE: {coverage_error}")

    manifest = build_manifest(
        run_id=run_id, model_id=model, budget=budget.describe(),
        coverage=coverage, attempts=attempts_all, sections=section_reports,
        timings={"seconds": round(time.time() - t0, 2),
                 "peak_rss_mb": round(_peak_rss_mb(), 1)},
        estimator=calibration.describe())
    manifest["reconciliation"] = {k: v for k, v in recon.items()
                                  if k != "sections"}
    manifest["synthesis_status"] = synth["status"]
    manifest["run_status"] = recon["run_status"]
    manifest["coverage_complete"] = (recon["coverage_complete"]
                                     and not coverage_error)
    manifest["interpretation_success_count"] = \
        recon["interpretation_success_count"]
    manifest["interpretation_failure_count"] = \
        recon["interpretation_failure_count"]
    manifest["coverage_error"] = coverage_error
    manifest["progress"] = progress.as_dict()
    manifest["work_units"] = work.describe()
    manifest["flag"] = FLAG_ENV
    store.save_manifest(manifest)

    _log("  Interpretation summary:")
    progress.emit_render()
    cov = coverage.describe()
    _log(f"  Coverage: {cov['accounted_for']} of {cov['candidates']} "
         f"(section, finding) pairs accounted for; "
         f"{cov['unaccounted']} missing")
    _log(f"  Interpretation: {recon['run_status'].upper()} -- "
         f"{recon['interpretation_success_count']} succeeded, "
         f"{recon['interpretation_failure_count']} failed")

    return {
        "run_id": run_id,
        "run_dir": str(store.dir),
        # WHICH checkpoint files this run stands behind. The renderer reads
        # the run directory, and a file on disk is not evidence the current
        # run produced or accepted it.
        "authoritative_batches": sorted(store.authoritative),
        "manifest": manifest,
        "reconciliation": recon,
        "synthesis": synth,
        "coverage": cov,
        "summaries": [s.as_dict() for s in summaries],
        "interpretations_by_section": section_reports,
        "coverage_error": coverage_error,
        # COVERAGE: nothing was lost. Requires the assertion to have PASSED,
        # not just the counters to look right -- the stale-checkpoint case
        # produced a phantom interpretation for a finding that was never
        # declared, and the counters balanced while verify() would have
        # raised.
        "coverage_complete": (recon["coverage_complete"]
                              and cov["unaccounted"] == 0
                              and not coverage_error),
        # OUTCOME: whether interpretation actually worked.
        "run_status": recon["run_status"],
        "interpretation_success_count": recon["interpretation_success_count"],
        "interpretation_failure_count": recon["interpretation_failure_count"],
        # `complete` is the CONJUNCTION, and it is what a caller should test
        # before describing a run as a finished successful interpretation. A
        # coverage-complete run in which nothing was interpreted is not one.
        "complete": (recon["coverage_complete"]
                     and cov["unaccounted"] == 0
                     and not coverage_error
                     and recon["run_status"] != "failed"),
    }
