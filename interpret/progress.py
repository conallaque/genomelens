# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Run-level progress, wired to the engine's existing hook.

A large interpretation job must be legible while it runs, and one failed
batch must not read as a dead run. Two rules follow from that:

  A FAILED BATCH DOES NOT FAIL THE RUN. The section keeps going, the batch's
  findings are recorded as INTERPRETATION_FAILED, and the display shows the
  failure alongside continuing progress. `analyze.py`'s behavior of writing
  `*AI analysis unavailable*` into the output is what this replaces -- a
  failure has to be visible as a failure, not as content.

  UNSUPPORTED IS A STATE, NOT ZERO PROGRESS. A section with no production
  producer is not 0/0 pending forever; it is UNSUPPORTED and done.

Rendering goes through the repository's single `log()` (`core.console.log`, which the
pipeline stages import through `pipeline/common.py`), following the injectable-logger convention used by
`ai_interpret_modules(model, log=None)`.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from enum import Enum


class RunState(str, Enum):
    PREPARING = "PREPARING"
    RUNNING = "RUNNING"
    COMPLETE = "COMPLETE"
    FAILED = "FAILED"
    UNSUPPORTED = "UNSUPPORTED"
    RESUMED = "RESUMED"


@dataclass
class SectionProgress:
    section_id: str
    title: str
    state: RunState = RunState.PREPARING
    batches_total: int = 0
    batches_done: int = 0
    batches_failed: int = 0
    findings_failed: int = 0
    batches_reused: int = 0
    """Skipped because a compatible checkpoint existed. Counted separately
    so a resumed run does not look like a suspiciously fast one."""

    def render(self, width: int = 24) -> str:
        label = self.title[:width].ljust(width)
        if self.state is RunState.UNSUPPORTED:
            return f"{label} UNSUPPORTED"
        if self.state is RunState.PREPARING:
            return f"{label} pending"
        counts = f"{self.batches_done} / {self.batches_total}"
        extra = []
        if self.batches_reused:
            extra.append(f"{self.batches_reused} resumed")
        if self.batches_failed:
            extra.append(f"{self.batches_failed} failed")
        if self.findings_failed:
            extra.append(f"{self.findings_failed} findings unresolved")
        suffix = f"   ({', '.join(extra)})" if extra else ""
        return f"{label} {counts}{suffix}"

    def as_dict(self) -> dict:
        return {"section_id": self.section_id, "title": self.title,
                "state": self.state.value, "batches_total": self.batches_total,
                "batches_done": self.batches_done,
                "batches_failed": self.batches_failed,
                "batches_reused": self.batches_reused,
                "findings_failed": self.findings_failed}


@dataclass
class RunProgress:
    """Progress across sections plus the post-interpretation stages."""

    run_id: str
    sections: dict[str, SectionProgress] = field(default_factory=dict)
    stages: dict[str, RunState] = field(default_factory=lambda: {
        "Reconciliation": RunState.PREPARING,
        "Global synthesis": RunState.PREPARING,
        "Economics": RunState.PREPARING,
        "Report": RunState.PREPARING,
    })
    log: object | None = None
    """Injectable logger, matching `ai_interpret_modules(model, log=None)`.
    Annotated so it is a real dataclass field: unannotated, it was a class
    attribute and the constructor rejected it."""

    def _emit(self, msg: str) -> None:
        if self.log:
            self.log(msg)

    def add_section(self, section_id: str, title: str, batches_total: int,
                    state: RunState = RunState.PREPARING) -> SectionProgress:
        sp = SectionProgress(section_id=section_id, title=title,
                             batches_total=batches_total, state=state)
        self.sections[section_id] = sp
        return sp

    def mark_unsupported(self, section_id: str, title: str,
                         reason: str = "") -> None:
        sp = self.add_section(section_id, title, 0, RunState.UNSUPPORTED)
        sp.state = RunState.UNSUPPORTED
        self._emit(f"  {title}: UNSUPPORTED"
                   + (f" -- {reason}" if reason else ""))

    def batch_started(self, section_id: str, index: int, total: int) -> None:
        sp = self.sections.get(section_id)
        if sp is None:
            sp = self.add_section(section_id, section_id, total)
        sp.state = RunState.RUNNING
        sp.batches_total = max(sp.batches_total, total)

    def batch_done(self, section_id: str, *, reused: bool = False) -> None:
        sp = self.sections.get(section_id)
        if sp is None:
            return
        sp.batches_done += 1
        if reused:
            sp.batches_reused += 1
            sp.state = RunState.RESUMED
        elif sp.state is not RunState.RESUMED:
            sp.state = RunState.RUNNING

    def batch_failed(self, section_id: str, findings_failed: int = 0) -> None:
        """A failed batch advances the run. It does not end it."""
        sp = self.sections.get(section_id)
        if sp is None:
            return
        sp.batches_done += 1
        sp.batches_failed += 1
        sp.findings_failed += findings_failed
        # deliberately NOT RunState.FAILED: the section continues, and the
        # failure is surfaced in the render rather than halting anything
        if sp.state is not RunState.RESUMED:
            sp.state = RunState.RUNNING

    def section_finished(self, section_id: str) -> None:
        sp = self.sections.get(section_id)
        if sp is None:
            return
        if sp.batches_total and sp.batches_failed >= sp.batches_total:
            sp.state = RunState.FAILED
        else:
            sp.state = RunState.COMPLETE

    def stage(self, name: str, state: RunState) -> None:
        self.stages[name] = state
        self._emit(f"  {name}: {state.value}")

    def render(self) -> str:
        lines = [sp.render() for sp in self.sections.values()]
        for name, st in self.stages.items():
            label = name[:24].ljust(24)
            lines.append(f"{label} "
                         + ("pending" if st is RunState.PREPARING
                            else st.value.lower()))
        return "\n".join(lines)

    def emit_render(self) -> None:
        for line in self.render().splitlines():
            self._emit("  " + line)

    def as_dict(self) -> dict:
        return {"run_id": self.run_id,
                "sections": [sp.as_dict() for sp in self.sections.values()],
                "stages": {k: v.value for k, v in self.stages.items()}}

    def hook(self):
        """A callable matching the engine's `progress` signature."""
        def _p(section_id: str, index: int, total: int) -> None:
            self.batch_started(section_id, index, total)
        return _p
