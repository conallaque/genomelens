# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Orchestration: retry once, then split, and never lose a finding.

The recovery order is the brief's, and the order matters:

    attempt
      -> model or schema failure?
        -> retry ONCE          (a transient stall should not resize a batch
                                that was correctly budgeted)
        -> still failing?
          -> split in half at UNIT boundaries
          -> recurse on the children
            -> irreducible single unit still failing?
              -> mark INTERPRETATION_FAILED, keep the finding, keep the
                 error, CONTINUE THE RUN

The last line is the one that distinguishes this from what it replaces.
`analyze.py` returns the string `*AI analysis unavailable: {e}*` as the
interpretation and renders it; `report/narrative.py` did the same with
`*Narrative generation failed: ...*` on every single run. A failed
interpretation is not a finding, is not a zero, and is not prose. It is a
recorded failure attached to a retained finding.
"""
from __future__ import annotations

import time
from dataclasses import dataclass, field
from typing import Callable

from .batching import (BatchAttempt, BatchStatus, InterpretationBatch,
                       split_batch)
from .budget import EstimatorCalibration
from .runstore import CoverageLedger, RunStore
from .workunits import WorkUnitLedger
from .schema import SchemaValidationError, parse_interpretations
from .truth_envelope import TruthViolation as _TruthViolation

#: A callable that sends one batch to the model and returns
#: (raw_text, actual_prompt_tokens_or_None). Injected so the engine is
#: testable without a model and so the transport stays replaceable.
ModelCall = Callable[[InterpretationBatch], tuple[str, int | None]]


@dataclass
class SectionResult:
    section_id: str
    interpretations: list[dict] = field(default_factory=list)
    attempts: list[BatchAttempt] = field(default_factory=list)
    failed_finding_ids: list[str] = field(default_factory=list)

    def describe(self) -> dict:
        return {
            "section_id": self.section_id,
            "interpreted": len(self.interpretations),
            "batches": len(self.attempts),
            "failed_findings": len(self.failed_finding_ids),
            "retries": sum(max(0, a.attempts - 1) for a in self.attempts),
            "splits": sum(1 for a in self.attempts
                          if a.status is BatchStatus.SPLIT),
        }


def run_batch_with_recovery(
    batch: InterpretationBatch,
    call: ModelCall,
    *,
    coverage: CoverageLedger,
    store: RunStore | None = None,
    calibration: EstimatorCalibration | None = None,
    result: SectionResult | None = None,
    work: WorkUnitLedger | None = None,
    max_retries: int = 1,
    _depth: int = 0,
) -> SectionResult:
    """Interpret one batch, recovering by retry then split.

    Returns the accumulating SectionResult. Every finding the batch covers
    leaves this function with a terminal state recorded in `coverage`.
    """
    res = result if result is not None else SectionResult(batch.section_id)
    t0 = time.time()
    last_error = ""
    last_raw = ""

    # RE-RUNNING A BATCH WITHDRAWS ITS PREVIOUS OUTPUT. Anything an earlier
    # execution left on disk for this id -- including the split children of
    # a failed attempt -- is no longer what this run stands behind. Without
    # this, a child that succeeded last time and fails this time renders
    # BOTH an interpreted card and a failure card for one finding, which
    # needs no data change at all: only a model that succeeds once and
    # fails once.
    if store is not None:
        store.supersede(batch.batch_id)

    for attempt in range(max_retries + 1):
        batch.retry_count = attempt
        batch.status = BatchStatus.RUNNING
        try:
            raw, actual_tokens = call(batch)
            # The model answers with OPAQUE work ids (see work_ids.py); a
            # canonical finding id is never shown to it. Validate against the
            # tokens actually issued, then map back deterministically. No
            # fuzzy matching: an unmappable token is a protocol failure, not
            # a hint, because attaching an interpretation to the wrong variant
            # is worse than failing the batch.
            import dataclasses as _dc

            from .work_ids import WorkIdError, WorkIdMap
            _ids = WorkIdMap(batch.finding_ids)
            try:
                parsed = parse_interpretations(raw, _ids.work_ids)
            except SchemaValidationError:
                # CONSERVATIVE RECOVERY, structural only. Run 02 lost 21
                # findings to `not JSON` on a 116B model -- fences, envelopes
                # and prose around an otherwise complete answer. Recovery
                # unwraps; it never authors clinical text, never repairs a
                # truncated response and never chooses between conflicting
                # objects. Anything recovered still faces the full schema,
                # identity and coverage checks below, and an ambiguous read
                # propagates the original failure.
                import json as _json

                from .response_recovery import RecoveryAmbiguous, recover_json
                try:
                    _rec, _how = recover_json(raw)
                except RecoveryAmbiguous:
                    raise
                if _rec is None:
                    raise
                parsed = parse_interpretations(_json.dumps(_rec),
                                               _ids.work_ids)
            try:
                parsed = [_dc.replace(
                    _item, finding_id=_ids.to_finding(_item.finding_id))
                    for _item in parsed]
            except WorkIdError as _exc:
                raise SchemaValidationError(str(_exc)) from None
            # THE TRUTH ENVELOPE, ENFORCED PER FINDING (D7, 2026-11-23). Each
            # interpretation is checked against what its unit deterministically
            # allows -- presence, absence, how the locus was typed -- before it
            # is accepted. A contradiction fails the attempt like a schema
            # failure: retried once, then split until the finding at fault is
            # alone, then withheld with the reason. It is never rendered.
            # Reconciliation used to count these after the fact, by which time
            # the prose was already in the run.
            from .truth_envelope import enforce_for_unit
            _units = {f: u for u in batch.units for f in u.finding_ids}
            for _item in parsed:
                enforce_for_unit(_units[_item.finding_id], _item.finding_id,
                                 _item.as_dict())
        except SchemaValidationError as exc:
            last_error = f"schema: {exc}"
            # Keep the raw text. Run 02 recorded only the parser's error
            # string, so 21 `not JSON` failures could not be classified
            # afterwards -- the evidence needed to fix them had been thrown
            # away. Bounded so a runaway response cannot bloat the artifact.
            last_raw = str(locals().get("raw") or "")[:4000]
            continue
        except _TruthViolation as exc:
            last_error = f"truth: {exc}"
            last_raw = str(locals().get("raw") or "")[:4000]
            continue
        except Exception as exc:  # transport, timeout, model error
            last_error = f"{type(exc).__name__}: {exc}"
            last_raw = str(locals().get("raw") or "")[:4000]
            continue

        # success
        batch.status = BatchStatus.COMPLETED
        batch.completed_at = time.time()
        if calibration is not None and actual_tokens:
            # total, not payload-only: see
            # InterpretationBatch.instruction_tokens
            calibration.record(batch.estimated_total_tokens, actual_tokens)
        rows = [p.as_dict() for p in parsed]
        res.interpretations.extend(rows)
        for p in parsed:
            coverage.mark_interpreted(p.finding_id, batch.batch_id,
                                      section=batch.section_id)
        if store is not None:
            store.save_batch(batch, rows)
        if work is not None:
            work.mark_executed(batch.batch_id)
        res.attempts.append(BatchAttempt(
            batch_id=batch.batch_id, status=BatchStatus.COMPLETED,
            attempts=attempt + 1,
            estimated_input_tokens=batch.estimated_input_tokens,
            actual_prompt_tokens=actual_tokens,
            seconds=round(time.time() - t0, 2)))
        return res

    # retries exhausted
    #
    # FAILURE-CLASS-AWARE RECOVERY. Run 02 performed 191 splits and 224
    # retries against 37 terminal failures, NONE of which were size-related:
    # 16 were identity echo and 21 were malformed JSON. Bisecting a batch
    # does not change how a model formats a document or echoes an id, so the
    # generic "failure -> bisect" policy multiplied cost without addressing a
    # single root cause. Splitting is reserved for classes where a smaller
    # batch is a plausible remedy.
    from .response_recovery import classify_failure as _classify
    _fclass = ("truth_violation" if last_error.startswith("truth:")
               else _classify(last_raw, last_error) if last_raw
               else "transport_or_refusal")
    #: Splitting serves TWO purposes: reducing size, and ISOLATING which
    #: finding in a batch is poisoned. Isolation is genuinely useful -- one
    #: refused finding must not cost the other seven -- so size-independent
    #: classes may still split, but only shallowly. Run 02 reached depth 6
    #: and still failed at the leaf 37 times; past a couple of levels,
    #: bisection has stopped isolating and is just multiplying model calls.
    #: `truncated_string` and `delimiter_or_truncated_array` are OUTPUT-size
    #: failures: the model ran past its output ceiling mid-document. Fewer
    #: findings per call means a shorter document, so splitting is a real
    #: remedy for them -- measured, not assumed (a 3-finding batch truncated
    #: at a flat 1,200-token cap while a 1-finding batch parsed cleanly).
    #: `truth_violation` splits at any depth for ISOLATION: one contradicting
    #: finding must not withhold the interpretations of the rest.
    _SPLITTABLE_ANY_DEPTH = {"context_overflow", "request_too_large",
                             "timeout", "transport_or_refusal", "other",
                             "truncated_string",
                             "delimiter_or_truncated_array", "truth_violation"}
    _ISOLATION_DEPTH_LIMIT = 2
    _may_split = (_fclass in _SPLITTABLE_ANY_DEPTH
                  or _depth < _ISOLATION_DEPTH_LIMIT)
    if not batch.is_irreducible and not _may_split:
        batch.status = BatchStatus.INTERPRETATION_FAILED
        batch.error = f"{last_error} [class={_fclass}; not size-related, "
        batch.error += "split would not address the cause]"
        batch.completed_at = time.time()
        for fid in batch.finding_ids:
            coverage.mark_failed(fid, batch.error, section=batch.section_id)
            res.failed_finding_ids.append(fid)
        if store is not None:
            store.save_failure(batch, batch.error, raw=last_raw)
        if work is not None:
            work.mark_failed(batch.batch_id)
        res.attempts.append(BatchAttempt(
            batch_id=batch.batch_id,
            status=BatchStatus.INTERPRETATION_FAILED,
            attempts=max_retries + 1, error=batch.error,
            estimated_input_tokens=batch.estimated_input_tokens,
            seconds=round(time.time() - t0, 2)))
        return res

    if batch.is_irreducible:
        # A single clinically dependent unit that fails alone. It is NOT
        # split (that would break the group), NOT dropped, and NOT rendered
        # as prose. The findings survive with the error.
        batch.status = BatchStatus.INTERPRETATION_FAILED
        # Carry the failure class on EVERY terminal path, not only the
        # policy short-circuit: a run's failures are only actionable if each
        # one says what kind of failure it was.
        batch.error = f"{last_error} [class={_fclass}]"
        last_error = batch.error
        batch.completed_at = time.time()
        for fid in batch.finding_ids:
            coverage.mark_failed(fid, last_error,
                                 section=batch.section_id)
            res.failed_finding_ids.append(fid)
        if store is not None:
            store.save_failure(batch, last_error, raw=last_raw)
        if work is not None:
            work.mark_failed(batch.batch_id)
        res.attempts.append(BatchAttempt(
            batch_id=batch.batch_id,
            status=BatchStatus.INTERPRETATION_FAILED,
            attempts=max_retries + 1, error=last_error,
            estimated_input_tokens=batch.estimated_input_tokens,
            seconds=round(time.time() - t0, 2)))
        return res

    batch.status = BatchStatus.SPLIT
    batch.error = last_error
    res.attempts.append(BatchAttempt(
        batch_id=batch.batch_id, status=BatchStatus.SPLIT,
        attempts=max_retries + 1, error=last_error,
        estimated_input_tokens=batch.estimated_input_tokens,
        seconds=round(time.time() - t0, 2)))
    children = split_batch(batch)
    if work is not None:
        # a split parent is subdivided work, never additional work: its
        # resolution is defined entirely by its children
        work.mark_split(batch.batch_id, [c.batch_id for c in children])
    for child in children:
        run_batch_with_recovery(
            child, call, coverage=coverage, store=store,
            calibration=calibration, result=res, work=work,
            max_retries=max_retries, _depth=_depth + 1)
    return res


def run_section(
    section_id: str,
    batches: list[InterpretationBatch],
    call: ModelCall,
    *,
    coverage: CoverageLedger,
    store: RunStore | None = None,
    calibration: EstimatorCalibration | None = None,
    completed: dict[str, dict] | None = None,
    work: WorkUnitLedger | None = None,
    progress: Callable[[str, int, int], None] | None = None,
) -> SectionResult:
    """Run one section's batches sequentially.

    Sequential by default: the local inference server serves one model at a
    time and parallel requests contend for the same weights and the same
    unified memory. Concurrency is a caller's decision, not this module's
    assumption.

    `completed` carries checkpoints from a previous run; those batches are
    skipped and their interpretations reused, which is what makes a crash at
    batch 37 resume at 37.
    """
    res = SectionResult(section_id)
    done = completed or {}
    for i, batch in enumerate(batches, start=1):
        if progress:
            progress(section_id, i, len(batches))
        cached = done.get(batch.batch_id)
        if cached:
            rows = cached.get("interpretations", [])
            res.interpretations.extend(rows)
            for row in rows:
                fid = row.get("finding_id")
                if fid:
                    coverage.mark_interpreted(fid, batch.batch_id,
                                              section=batch.section_id)
            if work is not None:
                work.mark_resumed(batch.batch_id)
            res.attempts.append(BatchAttempt(
                batch_id=batch.batch_id, status=BatchStatus.COMPLETED,
                attempts=0, estimated_input_tokens=0, seconds=0.0))
            continue
        run_batch_with_recovery(
            batch, call, coverage=coverage, store=store,
            calibration=calibration, result=res, work=work)
    return res
