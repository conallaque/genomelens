# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Context changed. Recompute what depends on it -- and nothing else.

Status: used by tools only; not on the production path (`validation/production_reachability.json`).

WHY THIS EXISTS. GenomeLens's core claim is that genomic value is DYNAMIC even
though the genome is not. The same C282Y homozygote is worth one thing with no
iron studies, another with a normal ferritin drawn last month, and something
different again when that ferritin turns four years old. Every one of those
transitions is a context change with an unchanged genome.

The naive implementation re-runs the whole pipeline. That is wrong for three
separate reasons, and the third is the serious one:

  * cost -- WGS interpretation took 16.3 minutes and 332 findings in the last
    benchmark run; re-deriving all of it because a ferritin arrived is absurd;
  * reproducibility -- an LLM-backed interpretation step is not guaranteed to
    return byte-identical findings on a second pass, so a "context update"
    would silently perturb genomic conclusions that did not change;
  * ATTRIBUTION -- if the genome is reinterpreted at the same moment labs
    arrive, nobody can say which input moved the answer. The product's entire
    thesis is a counterfactual between two trajectories, and it cannot be
    demonstrated by a process that changes two things at once.

So recomputation is SELECTIVE and the selection is declared, not inferred.
Each pathway states which modalities it reads; a modality that did not change
cannot invalidate a pathway that depends only on it; and the genome is never
re-read here at all. `genome_reinterpreted` is returned on every result so
that the claim "value changed without touching the genome" is an assertion the
caller can check rather than a promise in a docstring.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Callable

from core.clinical_state_context import (MODALITIES, MUTABLE_MODALITIES,
                                         ClinicalStateContext)


class RecomputeError(Exception):
    """A recomputation that cannot be performed honestly."""


@dataclass(frozen=True)
class ContextualPathway:
    """One thing whose state depends on context, and on WHICH context.

    `depends_on` is declared rather than discovered. A dependency tracker that
    inferred reads at runtime would be correct only for the code paths a given
    input happened to exercise -- so a pathway that reads medications only
    when a lab is abnormal would look medication-independent until the day it
    mattered.
    """

    pathway_id: str
    depends_on: frozenset[str]
    resolve: Callable[[ClinicalStateContext], Any]
    benefit_id: str = ""

    def __post_init__(self) -> None:
        unknown = set(self.depends_on) - set(MODALITIES)
        if unknown:
            raise RecomputeError(
                f"{self.pathway_id}: unknown modality/modalities "
                f"{sorted(unknown)}; known: {list(MODALITIES)}")
        if not self.depends_on:
            raise RecomputeError(
                f"{self.pathway_id}: declares no dependencies, so nothing "
                f"could ever invalidate it — declare at least 'genome'")


@dataclass(frozen=True)
class PathwayRecomputation:
    """What happened to one pathway when the context moved."""

    pathway_id: str
    benefit_id: str
    recomputed: bool
    state_before: Any = None
    state_after: Any = None
    triggering_modalities: tuple[str, ...] = ()
    reason: str = ""

    @property
    def state_changed(self) -> bool:
        """Recomputed is not the same as changed. A ferritin that arrives and
        confirms what was already believed triggers a recomputation and moves
        nothing -- and reporting that as a change would manufacture churn."""
        return self.recomputed and self.state_before != self.state_after

    def as_dict(self) -> dict:
        return {"pathway_id": self.pathway_id, "benefit_id": self.benefit_id,
                "recomputed": self.recomputed,
                "state_changed": self.state_changed,
                "state_before": _render(self.state_before),
                "state_after": _render(self.state_after),
                "triggering_modalities": list(self.triggering_modalities),
                "reason": self.reason}


@dataclass(frozen=True)
class RecomputeResult:
    """The whole context transition, auditable."""

    changed_modalities: tuple[str, ...]
    pathways: tuple[PathwayRecomputation, ...] = ()
    genome_reinterpreted: bool = False
    """Always False from this function. Returned anyway so that the product
    claim is a value a test can assert on, not a docstring promise."""

    @property
    def recomputed_ids(self) -> tuple[str, ...]:
        return tuple(p.pathway_id for p in self.pathways if p.recomputed)

    @property
    def reused_ids(self) -> tuple[str, ...]:
        return tuple(p.pathway_id for p in self.pathways if not p.recomputed)

    @property
    def changed_ids(self) -> tuple[str, ...]:
        return tuple(p.pathway_id for p in self.pathways if p.state_changed)

    @property
    def is_noop(self) -> bool:
        return not self.changed_modalities

    def as_dict(self) -> dict:
        return {"changed_modalities": list(self.changed_modalities),
                "genome_reinterpreted": self.genome_reinterpreted,
                "n_recomputed": len(self.recomputed_ids),
                "n_reused": len(self.reused_ids),
                "n_state_changed": len(self.changed_ids),
                "recomputed": list(self.recomputed_ids),
                "reused": list(self.reused_ids),
                "state_changed": list(self.changed_ids),
                "pathways": [p.as_dict() for p in self.pathways]}


def _render(state: Any) -> Any:
    """Best-effort serialization without demanding a common base class."""
    if state is None or isinstance(state, (str, int, float, bool)):
        return state
    for attr in ("as_dict", "value"):
        got = getattr(state, attr, None)
        if callable(got):
            return got()
        if got is not None:
            return got
    return repr(state)


def recompute_contextual_state(
        old: ClinicalStateContext, new: ClinicalStateContext,
        pathways: list[ContextualPathway], *,
        previous_states: dict[str, Any] | None = None,
        force: bool = False) -> RecomputeResult:
    """Recompute exactly the pathways whose declared modalities moved.

    `previous_states` supplies the cached state for pathways that are not
    recomputed. Where it is absent for a reused pathway, the result records
    None rather than silently re-running -- a cache miss is not a reason to
    reinterpret, it is a reason to say the previous state is unknown.
    """
    if old.sample_id and new.sample_id and old.sample_id != new.sample_id:
        raise RecomputeError(
            f"refusing to diff two different people: {old.sample_id!r} vs "
            f"{new.sample_id!r}")

    changed = old.modality_diff(new)
    prev = dict(previous_states or {})
    out: list[PathwayRecomputation] = []

    for pw in pathways:
        triggers = tuple(m for m in changed if m in pw.depends_on)
        if not triggers and not force:
            out.append(PathwayRecomputation(
                pw.pathway_id, pw.benefit_id, recomputed=False,
                state_before=prev.get(pw.pathway_id),
                state_after=prev.get(pw.pathway_id),
                reason=(f"depends on {sorted(pw.depends_on)}; "
                        f"changed: {list(changed) or 'nothing'}")))
            continue
        before = prev.get(pw.pathway_id)
        if before is None:
            # No cached predecessor: resolve against the OLD context so the
            # before/after pair is a genuine comparison rather than a
            # comparison against absence.
            before = pw.resolve(old)
        out.append(PathwayRecomputation(
            pw.pathway_id, pw.benefit_id, recomputed=True,
            state_before=before, state_after=pw.resolve(new),
            triggering_modalities=triggers,
            reason=(f"forced" if force and not triggers
                    else f"{', '.join(triggers)} changed")))

    return RecomputeResult(changed_modalities=changed, pathways=tuple(out),
                           genome_reinterpreted=False)


def assert_genome_untouched(old: ClinicalStateContext,
                            new: ClinicalStateContext) -> None:
    """Refuse a 'context update' that also moved the genome.

    Two things changing at once destroys the attribution this product sells.
    If a genuine reanalysis is intended it is a new analysis, not a context
    update, and the caller should say so.
    """
    if old.genomic_findings != new.genomic_findings:
        raise RecomputeError(
            "genomic findings differ between the two contexts: this is a "
            "reanalysis, not a context update, and the two must not be "
            "conflated — value attribution requires one input to move")


#: The modalities a context update may legitimately touch.
CONTEXT_UPDATE_MODALITIES = frozenset(MUTABLE_MODALITIES)
