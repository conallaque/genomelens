# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Checkpointing, resume, and the coverage invariant.

THE GAP THIS FILLS. The legacy tier-2 path persists only FAILURES, and only after the
whole tier-2 block finishes: `write_failed_categories` is called from
`pipeline/stages/render.py`, while successful interpretations live in memory
(`ai_results`, `exec_summary`, `cross_cat`, `module_ai`) until report.html
is written. So a crash or Ctrl-C at 95% writes no checkpoint at all and
loses every completed category. `ai_interpret_modules` failures are not even
recorded as failures. Resume exists only as `--retry-failed`, which re-runs
failures and cannot skip completed work because completed work was never
saved.

THE LOAD-BEARING INVARIANT is coverage, not batching. Every candidate
finding must end in exactly one terminal state --

    interpreted | interpretation_failed | unsupported

-- and those must sum to the candidate count. That assertion is what would
have caught `high[:20]` silently discarding 4,980 of 5,000 findings, and it
is checked here as a hard failure rather than logged. A run that cannot
account for every candidate is a broken run, however much prose it
produced.
"""
from __future__ import annotations

import json
import time
from dataclasses import dataclass, field
from pathlib import Path
from core.artifact_emission import ArtifactKind, emit_json

from .batching import BatchStatus, InterpretationBatch
from .workunits import batch_membership_hash

MANIFEST_NAME = "manifest.json"
RECONCILIATION_NAME = "reconciliation.json"


class CoverageError(AssertionError):
    """Candidates are unaccounted for. Never downgraded to a warning."""


@dataclass
class CoverageLedger:
    """Terminal state per (section, finding) pair.

    KEYED ON THE PAIR, NOT THE FINDING, and that is a clinical requirement
    rather than bookkeeping taste. Sections are a VIEW over a finding's
    `clinical_contexts`, not a partition of findings -- one genomic event can
    carry several clinical meanings, and `core/genomic_finding.py:281-285`
    records why a single label is unacceptable: GBA N370S is a Gaucher
    carrier allele AND a Parkinson's susceptibility allele, so "a single
    clinical label would suppress one of them."

    So the same finding legitimately appears in two sections and needs TWO
    interpretations, one per clinical meaning. Keying coverage on the
    finding alone would let the second section's interpretation overwrite
    the first and still report complete -- losing exactly the meaning the
    repo refuses to lose.

    Deliberately not a counter. Knowing that 4,980 findings went missing is
    useful; knowing WHICH ones is what lets a run be fixed.
    """

    candidates: set[str] = field(default_factory=set)
    """Keys of the form "section::finding_id"."""
    interpreted: dict[str, str] = field(default_factory=dict)
    failed: dict[str, str] = field(default_factory=dict)
    unsupported: dict[str, str] = field(default_factory=dict)
    excluded: dict[str, str] = field(default_factory=dict)
    """Deliberately not interpreted, WITH a stated reason. The fourth
    terminal state, and the one that needs the most discipline: a route that
    does not own a pathway must still account for the finding it declined,
    or 'excluded' becomes indistinguishable from 'forgotten'. An exclusion
    without a reason is refused at verify()."""

    @staticmethod
    def key(finding_id: str, section: str = "") -> str:
        return f"{section}::{finding_id}" if section else finding_id

    def declare(self, finding_ids, section: str = "") -> None:
        """Register candidates BEFORE interpretation, so the denominator is
        fixed by the deterministic layer and cannot be quietly shrunk by
        whatever the model happened to answer."""
        self.candidates.update(self.key(f, section) for f in finding_ids)

    def mark_interpreted(self, finding_id: str, batch_id: str,
                         section: str = "") -> None:
        k = self.key(finding_id, section)
        self._clear(k)
        self.interpreted[k] = batch_id

    def mark_failed(self, finding_id: str, error: str,
                    section: str = "") -> None:
        k = self.key(finding_id, section)
        self._clear(k)
        self.failed[k] = error

    def mark_unsupported(self, finding_id: str, reason: str,
                         section: str = "") -> None:
        """A modality GenomeLens does not support. Explicitly not a negative
        finding and not a zero -- `EvidenceStatus.permits_negative_claim`
        exists to enforce that, and an UNSUPPORTED section must be built
        from the capability record rather than from an empty finding list,
        or a model will read the emptiness as a reassuring negative."""
        k = self.key(finding_id, section)
        self._clear(k)
        self.unsupported[k] = reason

    def mark_excluded(self, finding_id: str, reason: str,
                      section: str = "") -> None:
        """Account for a finding this section deliberately does not
        interpret -- e.g. the carrier route detected HLA-B*57:01 but the PGx
        route owns abacavir avoidance, so interpreting it twice would
        double-count one clinical decision."""
        if not str(reason or "").strip():
            raise ValueError(
                f"excluding {finding_id!r} requires a reason; an unexplained "
                f"exclusion is a silent omission with better manners")
        k = self.key(finding_id, section)
        self._clear(k)
        self.excluded[k] = reason

    def _clear(self, k: str) -> None:
        self.interpreted.pop(k, None)
        self.failed.pop(k, None)
        self.unsupported.pop(k, None)
        self.excluded.pop(k, None)

    @property
    def distinct_findings(self) -> set[str]:
        """Findings irrespective of section, for reporting."""
        return {k.split("::", 1)[-1] for k in self.candidates}

    @property
    def unaccounted(self) -> set[str]:
        return (self.candidates - set(self.interpreted)
                - set(self.failed) - set(self.unsupported)
                - set(self.excluded))

    def verify(self) -> None:
        """Hard check. Raises rather than logs."""
        extra = (set(self.interpreted) | set(self.failed)
                 | set(self.unsupported) | set(self.excluded)
                 ) - self.candidates
        if extra:
            raise CoverageError(
                f"{len(extra)} finding(s) have a terminal state but were "
                f"never declared as candidates: {sorted(extra)[:5]}")
        if self.unaccounted:
            miss = sorted(self.unaccounted)
            raise CoverageError(
                f"{len(self.unaccounted)} of {len(self.candidates)} "
                f"candidate findings reached no terminal state: {miss[:5]}"
                f"{' ...' if len(miss) > 5 else ''}")

    def describe(self) -> dict:
        return {
            "candidates": len(self.candidates),
            "interpreted": len(self.interpreted),
            "interpretation_failed": len(self.failed),
            "unsupported": len(self.unsupported),
            "excluded": len(self.excluded),
            "unaccounted": len(self.unaccounted),
            "accounted_for": (len(self.interpreted) + len(self.failed)
                              + len(self.unsupported) + len(self.excluded)),
            "complete": not self.unaccounted,
            "distinct_findings": len(self.distinct_findings),
            "failed_ids": sorted(self.failed)[:20],
            # The error text, not just the count. A failed interpretation is
            # the system-of-record error state, so its metadata has to leave
            # the ledger -- otherwise the only thing a caller can report is
            # that something went wrong, which is how failures end up
            # rendered as prose instead of as failures.
            "failures": [{"key": k, "error": v}
                         for k, v in sorted(self.failed.items())[:50]],
            "unsupported_reasons": sorted(set(self.unsupported.values()))[:10],
            # THE REASONS, NOT JUST THE COUNT -- the same argument as
            # `failures` above. Exporting only `len(self.excluded)` meant
            # every run showed an unexplained "N excluded" in its banner
            # with nothing on the page to substantiate it, and the
            # renderer had no data channel to fix that with.
            #
            # Not truncated. An exclusion is bounded by the number of
            # findings, and one of these carries the statement that a
            # named drug-hypersensitivity allele was never typed.
            "exclusions": [{"key": k, "reason": v}
                           for k, v in sorted(self.excluded.items())],
        }


@dataclass
class RunStore:
    """A resumable run directory.

    Layout follows the brief, and the payload shape of the existing
    `failed_categories.json` (timestamp / model / failed[]) so the two read
    alike:

        <root>/<run_id>/
            manifest.json
            sections/<section_id>/<batch_id>.json
            failures/<batch_id>.json
            section_summaries/<section_id>.json
            reconciliation.json
    """

    root: Path
    run_id: str
    model_id: str
    prompt_version: str = "1"
    schema_version: str = "interp-1"

    #: Batch ids this run either WROTE or deliberately REUSED. A
    #: checkpoint file on disk is not evidence that the current run stands
    #: behind it: a superseded split child, or a stale-rejected parent
    #: whose re-run split, both linger with nothing to overwrite them. The
    #: run must be able to say which files are authoritative, because
    #: `report/batched_interpretation.py` renders from these files and a
    #: leftover one renders a phantom or a stale interpretation.
    authoritative: set = field(default_factory=set)

    def __post_init__(self) -> None:
        self.dir.mkdir(parents=True, exist_ok=True)
        (self.dir / "sections").mkdir(exist_ok=True)
        (self.dir / "failures").mkdir(exist_ok=True)
        (self.dir / "section_summaries").mkdir(exist_ok=True)

    @property
    def dir(self) -> Path:
        return Path(self.root) / self.run_id

    def _batch_path(self, batch: InterpretationBatch) -> Path:
        d = self.dir / "sections" / batch.section_id
        d.mkdir(parents=True, exist_ok=True)
        return d / f"{batch.batch_id}.json"

    # ── checkpointing ────────────────────────────────────────────────────
    def save_batch(self, batch: InterpretationBatch,
                   interpretations: list[dict]) -> Path:
        """Persist a COMPLETED batch immediately.

        Written per batch, not at the end of the run: that is the whole
        difference between resuming near 95% and restarting at zero.
        """
        p = self._batch_path(batch)
        emit_json(p, {
            "batch": batch.describe(),
            "model_id": self.model_id,
            "prompt_version": self.prompt_version,
            "schema_version": self.schema_version,
            # WHAT the batch contained, not merely where it sat. Batch ids
            # are positional, so the id alone cannot tell a resumed run that
            # membership changed underneath it.
            "membership_hash": batch_membership_hash(batch, self.model_id),
            "saved_at": time.time(),
            "interpretations": interpretations,
        }, indent=1, writer_id="runstore.batch",
            artifact_kind=ArtifactKind.INTERPRETATION_RUNSTORE)
        self.authoritative.add(batch.batch_id)
        return p

    def save_failure(self, batch: InterpretationBatch, error: str,
                     raw: str = "") -> Path:
        """Persist a failed batch WITH the raw response that caused it.

        Run 02 stored only the parser's error string. That made 21 `not JSON`
        failures undiagnosable after the fact: the shape of the bad response
        -- fence, envelope, prose, truncation -- had been discarded. `raw` is
        bounded, and `failure_class` is recorded so retry/split policy can be
        driven by failure shape rather than by a single generic bucket.
        """
        try:
            from .response_recovery import classify_failure
            failure_class = classify_failure(raw, error)
        except (ImportError, AttributeError):
            failure_class = "other"
        p = self.dir / "failures" / f"{batch.batch_id}.json"
        emit_json(p, {
            "batch": batch.describe(),
            "error": error,
            "failure_class": failure_class,
            "raw_response": (raw or "")[:4000],
            "raw_truncated": len(raw or "") > 4000,
            "model_id": self.model_id,
            "timestamp": time.time(),
        }, indent=1, writer_id="runstore.failure",
            artifact_kind=ArtifactKind.INTERPRETATION_RUNSTORE)
        return p

    def save_section_summary(self, section_id: str, summary: dict) -> Path:
        p = self.dir / "section_summaries" / f"{section_id}.json"
        emit_json(p, summary, indent=1,
                  writer_id="runstore.section_summary",
                  artifact_kind=ArtifactKind.INTERPRETATION_RUNSTORE)
        return p

    def save_manifest(self, manifest: dict) -> Path:
        p = self.dir / MANIFEST_NAME
        emit_json(p, manifest, indent=1, writer_id="runstore.manifest",
                  artifact_kind=ArtifactKind.INTERPRETATION_RUNSTORE)
        return p

    def save_reconciliation(self, data: dict) -> Path:
        p = self.dir / RECONCILIATION_NAME
        emit_json(p, data, indent=1, writer_id="runstore.reconciliation",
                  artifact_kind=ArtifactKind.INTERPRETATION_RUNSTORE)
        return p

    # ── resume ───────────────────────────────────────────────────────────
    def completed_batches(self) -> dict[str, dict]:
        """Completed batches that are STILL VALID for this run.

        Compatibility is checked, not assumed: a checkpoint written by a
        different model, prompt version or schema version is not reusable,
        because reusing it would silently mix outputs from two different
        interpreters in one report.
        """
        out: dict[str, dict] = {}
        base = self.dir / "sections"
        if not base.exists():
            return out
        for p in sorted(base.rglob("*.json")):
            try:
                d = json.loads(p.read_text(encoding="utf-8"))
            except (json.JSONDecodeError, OSError):
                continue  # a torn write from a crash: redo the batch
            if (d.get("model_id") != self.model_id
                    or d.get("prompt_version") != self.prompt_version
                    or d.get("schema_version") != self.schema_version):
                continue
            bid = (d.get("batch") or {}).get("batch_id")
            if bid and isinstance(d.get("interpretations"), list):
                out[bid] = d
        return out

    def supersede(self, batch_id: str) -> None:
        """Withdraw a batch id and every descendant of it.

        Re-running a batch invalidates whatever its previous execution
        left behind, including split children from that execution -- a
        parent that succeeds whole still orphans the children of its
        earlier failed attempt.
        """
        self.authoritative -= {b for b in self.authoritative
                               if b == batch_id
                               or b.startswith(f"{batch_id}.")}

    def resume_plan(self, planned: list[InterpretationBatch],
                    stale_out: set | None = None
                    ) -> tuple[list[InterpretationBatch], dict[str, dict]]:
        """(batches still to run, reusable checkpoints FOR THIS PLAN).

        The returned checkpoints are filtered to the planned batch ids.
        Returning every checkpoint in the run made a caller planning
        section B see section A's completed batches: on a fresh run it
        logged "reusing 1 checkpointed batch" before anything had been
        resumed, and it inflated `batches_seen`, which is the input to
        reconciliation's missing-batch check. A resume count that overstates
        itself is worse than no count, because it hides a dropped batch.
        """
        done = self.completed_batches()
        relevant: dict[str, dict] = {}
        for b in planned:
            cached = done.get(b.batch_id)
            if cached is None:
                # never run, or run and superseded: either way this run
                # does not stand behind anything already on disk for it
                self.supersede(b.batch_id)
                continue
            want = batch_membership_hash(b, self.model_id)
            got = cached.get("membership_hash")
            if got != want:
                # SAME ID, DIFFERENT CONTENTS. Reusing this would emit an
                # interpretation for a finding the analysis no longer holds
                # -- a phantom -- while the counters balanced. Refuse it and
                # re-run; record the rejection so a resumed run that quietly
                # re-did work is still visible.
                if stale_out is not None:
                    stale_out.add(b.batch_id)
                # The rejected file STAYS ON DISK. If the re-run splits, it
                # writes to `<id>.1`/`<id>.2` and never overwrites `<id>`,
                # so the stale parent would still be rendered -- the guard
                # firing correctly at the resume layer and being defeated
                # at the render layer.
                self.supersede(b.batch_id)
                continue
            relevant[b.batch_id] = cached
            self.authoritative.add(b.batch_id)
        todo = [b for b in planned if b.batch_id not in relevant]
        return todo, relevant

    @staticmethod
    def latest_run(root: Path) -> str | None:
        runs = [p.name for p in Path(root).glob("run-*") if p.is_dir()]
        return sorted(runs)[-1] if runs else None


def build_manifest(*, run_id: str, model_id: str, budget: dict,
                   coverage: CoverageLedger, attempts: list,
                   sections: dict, timings: dict,
                   estimator: dict | None = None) -> dict:
    """The run manifest, including the coverage assertion's own result.

    `coverage.complete` is recorded so the manifest itself states whether
    every candidate was accounted for. A manifest that says False is the
    signal; it is not tidied away.
    """
    from collections import Counter
    status_counts = Counter(
        (a.status.value if isinstance(a.status, BatchStatus) else a.status)
        for a in attempts)
    est = [a.estimated_input_tokens for a in attempts
           if a.estimated_input_tokens]
    return {
        "run_id": run_id,
        "model_id": model_id,
        "created_at": time.time(),
        "budget": budget,
        "coverage": coverage.describe(),
        "batches": {
            "total": len(attempts),
            "by_status": dict(status_counts),
            "retries": sum(max(0, a.attempts - 1) for a in attempts),
            "splits": status_counts.get(BatchStatus.SPLIT.value, 0),
            "average_estimated_tokens": (
                round(sum(est) / len(est)) if est else 0),
            "max_estimated_tokens": max(est) if est else 0,
        },
        "sections": sections,
        "timings": timings,
        "token_estimator": estimator or {},
    }
