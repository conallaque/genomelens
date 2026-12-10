# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Canonical work-unit accounting, and checkpoint membership identity.

TWO DEFECTS THIS FILE EXISTS TO CLOSE, both found by adversarial review of
the previous revision.

FIRST, `batches_seen` COUNTED EVENTS, NOT WORK. It was
`len(completed) + len([terminal attempts])`, which double-counted a resumed
batch (the engine appends a COMPLETED attempt for a reused checkpoint AND
the caller added `len(completed)`) and multiplied a split batch (a parent
plus each recursive child contributed its own attempt). With
`_check_missing_batches` testing `seen >= expected`, any run containing a
split or a resume carried enough slack to hide a genuinely dropped batch --
and `missing_batch` is CRITICAL, the one severity that blocks completion.
Measured: one split turned 1 planned batch into `batches_seen == 2`.

So accounting here is over IDENTITIES, not counts. A planned batch is the
unit of expected work. It is RESOLVED when it completed, failed
irreducibly, or split into children that are themselves all resolved. A
split parent is never additional work; it is work that was subdivided.

SECOND, BATCH IDS ARE POSITIONAL. `plan_batches` names them
`f"{section}-{n:04d}"`, so `clinical_variants-0001` means "whatever landed
first this time". If a variant is re-annotated away between runs -- a
ClinVar refresh, a coordinate fix -- the same id denotes different
findings, and a checkpoint written for the old membership was reused for
the new batch. Demonstrated: it emitted an interpretation for a finding
that no longer existed in the analysis while the run reported itself
complete.

A checkpoint is therefore keyed on a MEMBERSHIP HASH over the batch's
canonical contents, not on its position.
"""
from __future__ import annotations

import hashlib
import json
from dataclasses import dataclass, field
from enum import Enum


def membership_hash(*, section_id: str, finding_ids, unit_ids,
                    grouping_reasons=(), payloads=(),
                    prompt_version: str = "1",
                    schema_version: str = "interp-1",
                    model_id: str = "") -> str:
    """A deterministic identity for what a batch actually contains.

    THE PAYLOADS ARE PART OF THE IDENTITY, and leaving them out was a real
    hole. Hashing only the ids meant a finding could keep its id while its
    CONTENT changed -- a re-annotated variant whose genotype went A/G to G/G
    and whose significance dropped from high to moderate -- and the stale
    checkpoint was reused. Demonstrated: zero model calls, zero stale
    rejections, and the reader served an interpretation written for a
    genotype the person does not have. That is worse than a phantom
    finding, because it looks entirely plausible.

    Everything that would change the meaning of a cached answer is now in
    the digest: the section, the exact finding set, the units they were
    grouped into, the grouping claim, THE RENDERED CONTENT of each unit,
    and the three compatibility fields. Sorted, so batch order cannot
    change the hash; JSON-encoded, so no separator can be forged by a value
    containing the separator; payloads digested individually so a large
    batch does not make the key unwieldy.
    """
    payload_digests = sorted(
        hashlib.sha256(str(p).encode("utf-8")).hexdigest()[:16]
        for p in payloads)
    payload = json.dumps({
        "section_id": section_id,
        "finding_ids": sorted(map(str, finding_ids)),
        "unit_ids": sorted(map(str, unit_ids)),
        "grouping_reasons": sorted(map(str, grouping_reasons)),
        "payload_digests": payload_digests,
        "prompt_version": prompt_version,
        "schema_version": schema_version,
        "model_id": model_id,
    }, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()[:32]


def batch_membership_hash(batch, model_id: str = "") -> str:
    """`membership_hash` for an InterpretationBatch."""
    return membership_hash(
        section_id=batch.section_id,
        finding_ids=batch.finding_ids,
        unit_ids=batch.source_record_ids,
        grouping_reasons=[u.grouping_reason for u in batch.units],
        payloads=[u.payload for u in batch.units],
        prompt_version=batch.prompt_version,
        schema_version=batch.schema_version,
        model_id=model_id or batch.model_id)


class WorkUnitState(str, Enum):
    PLANNED = "planned"
    EXECUTED = "executed"
    """A model call was made and the answer validated."""
    RESUMED = "resumed"
    """Satisfied by a compatible checkpoint; no model call."""
    SPLIT = "split"
    """Subdivided. Resolution depends entirely on the children."""
    FAILED = "failed"
    """Irreducible: could not be interpreted even alone."""


@dataclass
class WorkUnitLedger:
    """Which planned batches are resolved, by identity.

    `planned` is fixed before any model call, exactly as the coverage
    denominator is, so a section cannot look finished by planning less.
    """

    planned: dict[str, str] = field(default_factory=dict)
    """planned batch id -> section id"""
    executed: set[str] = field(default_factory=set)
    resumed: set[str] = field(default_factory=set)
    failed: set[str] = field(default_factory=set)
    split_parents: set[str] = field(default_factory=set)
    children: dict[str, set[str]] = field(default_factory=dict)
    """parent batch id -> child batch ids"""
    stale_rejected: set[str] = field(default_factory=set)
    """Checkpoints refused because their membership hash did not match.
    Counted because a nonzero value means the run re-did work rather than
    trusting a stale answer -- which is correct, and worth being able to
    see."""

    # ── recording ────────────────────────────────────────────────────────
    def plan(self, batch_id: str, section_id: str) -> None:
        self.planned[batch_id] = section_id

    def mark_executed(self, batch_id: str) -> None:
        self.executed.add(batch_id)

    def mark_resumed(self, batch_id: str) -> None:
        self.resumed.add(batch_id)

    def mark_failed(self, batch_id: str) -> None:
        self.failed.add(batch_id)

    def mark_split(self, parent_id: str, child_ids) -> None:
        self.split_parents.add(parent_id)
        self.children.setdefault(parent_id, set()).update(map(str, child_ids))

    def mark_stale(self, batch_id: str) -> None:
        self.stale_rejected.add(batch_id)

    # ── resolution ───────────────────────────────────────────────────────
    def is_resolved(self, batch_id: str, _seen=None) -> bool:
        """A batch is resolved directly, or through all of its children.

        Recursive because a child may itself have split. `_seen` guards
        against a cycle that should be impossible but would hang if it
        were not.
        """
        seen = _seen if _seen is not None else set()
        if batch_id in seen:
            return False
        seen.add(batch_id)
        if batch_id in self.executed or batch_id in self.resumed \
                or batch_id in self.failed:
            return True
        kids = self.children.get(batch_id)
        if kids:
            return all(self.is_resolved(k, seen) for k in kids)
        return False

    def unresolved(self, section_id: str | None = None) -> set[str]:
        return {b for b, sid in self.planned.items()
                if (section_id is None or sid == section_id)
                and not self.is_resolved(b)}

    # ── reporting ────────────────────────────────────────────────────────
    def counts_for(self, section_id: str) -> dict:
        """Per-section accounting, over identities.

        `terminal_units` counts PLANNED batches that resolved -- never the
        execution events that resolved them, so a split contributes one and
        a resume contributes one.
        """
        planned = {b for b, sid in self.planned.items() if sid == section_id}
        return {
            "planned": len(planned),
            "resolved": sum(1 for b in planned if self.is_resolved(b)),
            "unresolved": len(self.unresolved(section_id)),
            "executed": len(planned & self.executed),
            "resumed": len(planned & self.resumed),
            "failed": len(planned & self.failed),
            "split_parents": len(planned & self.split_parents),
            "terminal_children": len({
                c for p in (planned & self.split_parents)
                for c in self.children.get(p, set())}),
            "stale_rejected": len(planned & self.stale_rejected),
        }

    def describe(self) -> dict:
        return {
            "planned": len(self.planned),
            "resolved": sum(1 for b in self.planned if self.is_resolved(b)),
            "unresolved": sorted(self.unresolved())[:10],
            "executed": len(self.executed),
            "resumed": len(self.resumed),
            "failed": len(self.failed),
            "split_parents": len(self.split_parents),
            "stale_rejected": len(self.stale_rejected),
            "note": ("resolved counts PLANNED batches that reached a "
                     "terminal outcome, directly or through all of their "
                     "children; a split parent is subdivided work, not "
                     "additional work"),
        }
