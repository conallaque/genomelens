# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Adaptive batching, and the failure recovery that makes it safe.

WHAT ALREADY EXISTED, and what did not. `analyze.py` has a per-category
batcher (`_run_category_ai_with_batching`, :856) that splits a category into
groups of AI_BATCH_MAX=8 and halves on TimeoutError down to AI_BATCH_MIN=2.
That adaptive split is real and this module keeps its shape. Three things it
does not do, and this module does:

  1. It batches by COUNT. Eight findings can be eight short PGx rows or
     eight long clinical variants with untruncated summaries; the token load
     differs by an order of magnitude. Batching here is by ESTIMATED TOKENS
     against an explicit budget.

  2. It retries only on TimeoutError, and only by splitting. The brief's
     order is retry once, THEN split -- a transient stall should not halve a
     batch that was correctly sized.

  3. On any non-timeout exception it returns the string
     `*AI analysis unavailable: {e}*` AS THE INTERPRETATION, which then
     renders into the report. That is the defect this engine exists to
     remove: a failed interpretation must stay a failure. It is recorded as
     INTERPRETATION_FAILED against the findings it covered, and those
     findings are retained with their error. Never dropped, never silently
     converted to "no finding", never turned into prose a reader could
     mistake for an answer.
"""
from __future__ import annotations

import time
import uuid
from dataclasses import dataclass, field
from enum import Enum

from .budget import TokenBudget, estimate_tokens


class BatchStatus(str, Enum):
    PENDING = "pending"
    RUNNING = "running"
    COMPLETED = "completed"
    SPLIT = "split"
    """Superseded by children. Not a failure and not a success: its findings
    are accounted for by its children, never by the parent."""
    INTERPRETATION_FAILED = "interpretation_failed"
    """Irreducible. A single finding that could not be interpreted even
    alone. The finding survives, with its error attached."""


@dataclass
class InterpretationUnit:
    """The atomic, non-splittable unit of interpretation.

    A unit may hold SEVERAL findings, and the point of the type is that a
    batcher may never separate them. Two variants of one star-allele
    diplotype, the two markers a phenotype requires together, a compound
    heterozygous pair -- splitting any of those changes the clinical
    answer, so token pressure is not allowed to do it.

    If one unit alone exceeds the budget, it is still sent alone: an
    oversized clinically-coherent unit is a reportable condition, not a
    license to break it apart.
    """

    unit_id: str
    section_id: str
    finding_ids: tuple[str, ...]
    payload: str
    """Rendered, already-normalized text for these findings. Deterministic
    software builds this; the model only interprets it."""
    grouping_reason: str = ""
    """Why these findings are inseparable. Recorded so a reviewer can see
    the clinical claim behind the grouping."""
    decision_id: str = ""
    """The canonical CLINICAL DECISION this unit interprets, where the
    repository declares one -- e.g. `benefit:hla:HLA-B*57:01:abacavir`.

    Empty for the ordinary case. Two routes can observe one decision under
    different finding ids (the carrier panel calls HLA-B*57:01
    `small:HLA-B*57:01 (proxy):rs2395029:...`, the HLA route calls it
    `hla:HLA-B*57:01`), so ownership can only be resolved on this."""
    owner_route: str = ""
    """Which route OWNS the decision, per the capability declaration. For
    every drug-associated HLA allele this is `pgx`, not `hla`."""
    may_report_presence: bool = False
    may_report_absence: bool = True
    """What the pipeline's coverage can support for this unit.

    PRESENCE DEFAULTS TO FALSE, and that is a deliberate asymmetry.
    A live census found 50 of 50 production units inheriting the old
    permissive default: only the HLA route ever set either flag, so a
    validator gated on `may_report_presence` would have reported zero
    unsupported presence claims because nothing ever said "you may not" --
    a zero produced by not looking, which is the error this repository
    keeps finding in its own counts. An allowlist makes the omission
    visible instead: a producer that declares nothing gets no authority,
    and the guard fires rather than the count staying quietly at zero.

    `may_report_absence` keeps its permissive default for now. Flipping it
    changes what `_check_absence_claims` does on a suite that is currently
    green, and that is a separate defect with its own evidence (that
    function reads the SECTION flag and ignores this per-unit one).

    Carried per UNIT, not per section, because it is per allele: every HLA
    call here is a tag proxy or untypeable, and `HLA-B*15:02` has no tag at
    all. A live local model reproducibly wrote a reassuring absence claim
    into the HLA section, which the validator correctly refused -- so the
    fix is to TELL the model what it may say, and keep the validator as the
    second line."""
    capability: str = ""
    """How this finding was determined, where the producer knows -- one of
    `direct`, `imputed`, `tag_proxy`, `untypeable` (`core.hla_state`).

    Separate from `may_report_presence` because they answer different
    questions. A tag proxy MAY support "you carry this" and may never
    support "this was directly typed": the demonstrated failure was a
    report saying *"Direct HLA typing confirmed this definitively"* over a
    single linked SNP. Presence authority alone cannot see that sentence.

    Empty means the producer does not know, and the method check is then
    skipped rather than guessed at.
    """
    coverage_note: str = ""
    """Plain-language statement of the coverage limit, put in front of the
    model rather than left implicit."""
    grounding: str = ""
    """The text every figure in an interpretation of this unit must come from (D7c extension). A module note states
    figures the legacy path checked (`interpret.legacy.module_ai._ground_ai_output`); the batched path checks them
    against this text. Empty means the unit is not checked for figures."""
    excluded_finding_ids: tuple[tuple[str, str], ...] = ()
    """(finding_id, reason) pairs whose DATA belongs in this unit's payload
    but which must not be interpreted as findings in their own right.

    The case this exists for: `resolve_sample` marks a compound's
    contributing alleles `superseded_by` the compound state, precisely so
    one condition is not valued twice while also being mislabeled. HbS and
    HbC together are HbSC disease -- one condition needing one pathway, not
    two carrier findings. The contributors still have to travel WITH the
    compound (their absence from its context would make the compound
    unreadable), so they stay in the payload and are accounted for as
    EXCLUDED with a reason rather than interpreted."""

    @property
    def estimated_tokens(self) -> int:
        return estimate_tokens(self.payload, structured=True)

    def __post_init__(self) -> None:
        if not self.finding_ids and not self.excluded_finding_ids:
            raise ValueError(f"unit {self.unit_id} covers no findings")


@dataclass
class InterpretationBatch:
    """One bounded interpretation request."""

    run_id: str
    section_id: str
    batch_id: str
    units: tuple[InterpretationUnit, ...]
    schema_version: str = "interp-1"
    max_output_tokens: int = 1200
    instruction_tokens: int = 0
    """The instruction overhead this batch was budgeted against.

    Recorded so estimator calibration compares like with like: Ollama's
    `prompt_eval_count` measures the WHOLE prompt, while
    `estimated_input_tokens` measures only the unit payloads. Comparing
    those directly puts the ratio permanently below 1.0 and fires the
    "estimator understated the prompt" warning on every healthy batch --
    training a reader to ignore the one signal that matters."""
    retry_count: int = 0
    parent_batch_id: str | None = None
    status: BatchStatus = BatchStatus.PENDING
    created_at: float = field(default_factory=time.time)
    completed_at: float | None = None
    model_id: str = ""
    prompt_version: str = "1"
    error: str = ""

    @property
    def finding_ids(self) -> tuple[str, ...]:
        out: list[str] = []
        for u in self.units:
            out.extend(u.finding_ids)
        return tuple(out)

    @property
    def source_record_ids(self) -> tuple[str, ...]:
        return tuple(u.unit_id for u in self.units)

    @property
    def estimated_input_tokens(self) -> int:
        return sum(u.estimated_tokens for u in self.units)

    @property
    def estimated_total_tokens(self) -> int:
        """Payloads PLUS instruction overhead -- the figure comparable to
        Ollama's `prompt_eval_count`."""
        return self.estimated_input_tokens + self.instruction_tokens

    @property
    def is_irreducible(self) -> bool:
        """A batch of one unit cannot be split further without breaking a
        clinically dependent group."""
        return len(self.units) <= 1

    def describe(self) -> dict:
        return {
            "run_id": self.run_id,
            "section_id": self.section_id,
            "batch_id": self.batch_id,
            "schema_version": self.schema_version,
            "finding_ids": list(self.finding_ids),
            "source_record_ids": list(self.source_record_ids),
            "estimated_input_tokens": self.estimated_input_tokens,
            "max_output_tokens": self.max_output_tokens,
            "instruction_tokens": self.instruction_tokens,
            "estimated_total_tokens": self.estimated_total_tokens,
            "retry_count": self.retry_count,
            "parent_batch_id": self.parent_batch_id,
            "status": self.status.value,
            "created_at": self.created_at,
            "completed_at": self.completed_at,
            "model_id": self.model_id,
            "prompt_version": self.prompt_version,
            "error": self.error,
            "n_units": len(self.units),
        }


def plan_batches(units: list[InterpretationUnit], budget: TokenBudget,
                 run_id: str, section_id: str,
                 model_id: str = "") -> list[InterpretationBatch]:
    """Pack units into batches by estimated token load.

    First-fit in the order given, so callers control adjacency: related
    units arriving together stay together. A unit larger than the whole
    budget gets a batch to itself rather than being broken -- see
    InterpretationUnit.
    """
    batches: list[InterpretationBatch] = []
    current: list[InterpretationUnit] = []
    current_tokens = 0
    limit = budget.usable_input_tokens

    def flush() -> None:
        nonlocal current, current_tokens
        if current:
            batches.append(InterpretationBatch(
                run_id=run_id, section_id=section_id,
                batch_id=f"{section_id}-{len(batches) + 1:04d}",
                units=tuple(current),
                max_output_tokens=budget.output_tokens_for(
                    sum(len(u.finding_ids) for u in current)),
                instruction_tokens=budget.reserved_instruction_tokens,
                model_id=model_id))
            current = []
            current_tokens = 0

    # Batches are bounded by BOTH input and output capacity. Input alone
    # packed ~165 findings into one 7,000-token batch whose answer would need
    # ~69,000 output tokens: unanswerable by construction, so it failed and
    # bisected every time. See TokenBudget.max_findings_per_batch.
    max_findings = budget.max_findings_per_batch()

    def _n_findings(group) -> int:
        return sum(len(x.finding_ids) for x in group)

    for u in units:
        t = u.estimated_tokens
        if current and (current_tokens + t > limit
                        or _n_findings(current) + len(u.finding_ids)
                        > max_findings):
            flush()
        current.append(u)
        current_tokens += t
        if current_tokens >= limit or _n_findings(current) >= max_findings:
            flush()
    flush()
    return batches


def split_batch(batch: InterpretationBatch) -> list[InterpretationBatch]:
    """Halve a batch, preserving unit integrity.

    Splitting happens at UNIT boundaries only. A unit is never divided, so a
    batch of one unit cannot be split at all -- `is_irreducible` says so and
    the caller must stop.
    """
    if batch.is_irreducible:
        raise ValueError(
            f"batch {batch.batch_id} holds a single clinically dependent "
            f"unit and cannot be split further")
    mid = len(batch.units) // 2
    halves = (batch.units[:mid], batch.units[mid:])
    out = []
    for i, half in enumerate(halves, start=1):
        out.append(InterpretationBatch(
            run_id=batch.run_id, section_id=batch.section_id,
            batch_id=f"{batch.batch_id}.{i}", units=half,
            schema_version=batch.schema_version,
            max_output_tokens=batch.max_output_tokens,
            instruction_tokens=batch.instruction_tokens,
            parent_batch_id=batch.batch_id,
            model_id=batch.model_id, prompt_version=batch.prompt_version))
    return out


@dataclass
class BatchAttempt:
    """One record of what happened, for the manifest."""

    batch_id: str
    status: BatchStatus
    attempts: int
    error: str = ""
    estimated_input_tokens: int = 0
    actual_prompt_tokens: int | None = None
    seconds: float = 0.0


def new_run_id() -> str:
    return f"run-{time.strftime('%Y%m%dT%H%M%S')}-{uuid.uuid4().hex[:6]}"
