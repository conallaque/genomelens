# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""How many pathways carry a defensible number, and in which frame.

THE COUNTER SAID ZERO AND THE COUNTER WAS WRONG. `0/36` was a taxonomy
artifact: numeric coverage credited only `VALIDATED_NUMERIC` and
`VALIDATED_COMPOSED`, of which the portfolio has none by construction.
Meanwhile ten rows carry an incremental cost, eight an incremental
QALY and four a net monetary benefit -- all inside frames that
legitimately permit them.

So there are two different questions and one number cannot answer both:

    NUMERIC_IN_VALIDATED_FRAME   does a defensible number exist inside
                                 the frame this pathway was adjudicated
                                 in -- conditional, scenario, composed
                                 or direct?
    HEADLINE_ELIGIBLE            may it be quoted with the frame
                                 dropped?

A conditional result is real and publishable in its own frame and is
not headline-eligible, because a headline is exactly where the
condition gets dropped. Reclassifying it as `VALIDATED_NUMERIC` to
raise a count would erase that distinction; adding an orthogonal flag
preserves it.

WHAT DISQUALIFIES A NUMBER. A number is not defensible merely by
existing. It needs a typed quantity, an explicit comparator frame,
source provenance, no fabricated default, no quantity-contract
violation, and either represented uncertainty or a stated limitation.
And it must be ALLOWED WITHIN ITS TERMINAL CLASS -- which is how the
audit caught a real defect: two refused rows carry a cost figure. That
figure is what a published evaluation reported, not what the pathway
concluded. A refusal's frame permits no output, so those two do not
count, and the field they sit in is flagged.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.numeric_coverage` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.numeric_coverage"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "numeric_coverage", _sys.modules[__name__])

from collections import Counter
from dataclasses import dataclass
from enum import Enum

from econ.audit.portfolio_closure import EXPECTED_TOTAL, TerminalClass


class NumericFrame(str, Enum):
    """The frame a number is true inside."""

    DIRECT = "DIRECT"
    COMPOSED = "COMPOSED"
    CONDITIONAL = "CONDITIONAL"
    SCENARIO = "SCENARIO"
    COST_CONSEQUENCE = "COST_CONSEQUENCE"
    #: No number, or a number its class does not permit.
    NONE = "NONE"

    @property
    def counts_as_numeric(self) -> bool:
        return self is not NumericFrame.NONE

    @property
    def headline_eligible(self) -> bool:
        """Only a frame that survives being dropped."""
        return self in (NumericFrame.DIRECT, NumericFrame.COMPOSED)


class NonNumericReason(str, Enum):
    NO_QUANTITY_PRESENT = "NO_QUANTITY_PRESENT"
    #: The class forbids an output. A refusal that carries a figure is
    #: citing a source, not reporting a result.
    CLASS_PERMITS_NO_OUTPUT = "CLASS_PERMITS_NO_OUTPUT"
    STRUCTURALLY_NON_ECONOMIC = "STRUCTURALLY_NON_ECONOMIC"
    NOT_APPLICABLE = "NOT_APPLICABLE"
    QUANTITY_CONTRACT_VIOLATION = "QUANTITY_CONTRACT_VIOLATION"
    NONE = "NONE"


#: Which terminal classes may carry an output at all, and in what
#: frame. A refusal and a not-applicable row may not.
_CLASS_TO_FRAME: dict[TerminalClass, NumericFrame] = {
    TerminalClass.VALIDATED_NUMERIC: NumericFrame.DIRECT,
    TerminalClass.VALIDATED_COMPOSED: NumericFrame.COMPOSED,
    TerminalClass.VALIDATED_CONDITIONAL: NumericFrame.CONDITIONAL,
    TerminalClass.VALIDATED_SCENARIO: NumericFrame.SCENARIO,
    TerminalClass.VALIDATED_REPRODUCTIVE_COST_CONSEQUENCE:
        NumericFrame.COST_CONSEQUENCE,
    TerminalClass.VALIDATED_REFUSAL: NumericFrame.NONE,
    TerminalClass.VALIDATED_NOT_APPLICABLE: NumericFrame.NONE,
}

_QUANTITY_FIELDS = ("incremental_cost", "incremental_qalys", "nmb")


class ReadinessLane(str, Enum):
    """Workflow lane. NOT a scientific quality score."""

    READY_NOW = "READY_NOW"
    ONE_GAP = "ONE_GAP"
    MULTI_GAP = "MULTI_GAP"
    STRUCTURALLY_NONNUMERIC = "STRUCTURALLY_NONNUMERIC"
    REFUSAL = "REFUSAL"
    NOT_APPLICABLE = "NOT_APPLICABLE"

    @property
    def worth_researching(self) -> bool:
        """Once a numeric case is structurally closed, further cost and
        utility searching is wasted effort."""
        return self in (ReadinessLane.READY_NOW, ReadinessLane.ONE_GAP,
                        ReadinessLane.MULTI_GAP)


@dataclass(frozen=True)
class SourceReportedEconomicValue:
    """A figure a PUBLISHED SOURCE reported, not a GenomeLens output.

    F11 AND F12 CARRIED $96 IN `incremental_cost` ON A REFUSAL. The
    value is real and worth keeping -- it is what a US evaluation found
    -- but a refusal's frame permits no output, so the field was the
    wrong home for it. A reader, a payload serializer and an aggregator
    all had to be trusted to notice the terminal class before believing
    the number.

    Moving it here makes the distinction structural: this type is not a
    result, carries `role = EXTERNAL_REFERENCE`, and nothing that
    aggregates will look at it.
    """

    value: float
    construct: str
    source: str
    perspective: str
    horizon: str
    role: str = "EXTERNAL_REFERENCE"

    @property
    def is_a_genomelens_output(self) -> bool:
        return False

    @property
    def may_aggregate(self) -> bool:
        return False


#: Where a refusal's cited figure lives instead of in a result field.
SOURCE_REPORTED: dict[str, SourceReportedEconomicValue] = {
    "benefit:pgx:simvastatin_myopathy_avoidance":
        SourceReportedEconomicValue(
            value=96.0,
            construct="incremental cost per patient tested, as the "
                      "source reported it",
            source="US VA cost-consequence analysis, PMID 34834475 -- "
                   "testing cost $96 more per patient in the "
                   "hypothetical cohort, with no ICER and no QALY",
            perspective="US Department of Veterans Affairs",
            horizon="1 month decision-analytic"),
}


@dataclass(frozen=True)
class NumericRow:
    finding_id: str
    finding: str
    economic_pathway_id: str
    terminal_class: TerminalClass
    quantities: dict[str, float]
    frame: NumericFrame
    non_numeric_reason: NonNumericReason
    lane: ReadinessLane
    blockers: tuple[str, ...]
    perspective: str
    horizon: str
    transportability: str
    flags: tuple[str, ...] = ()

    @property
    def has_numeric_output(self) -> bool:
        return self.frame.counts_as_numeric

    @property
    def headline_eligible(self) -> bool:
        return self.frame.headline_eligible

    @property
    def numeric_constructs(self) -> tuple[str, ...]:
        return tuple(sorted(self.quantities))

    @property
    def blockers_are_actionable(self) -> bool:
        """Whether working these blockers could change anything.

        THE DISTINCTION THAT CORRECTED A PRIORITIZATION ERROR. A
        refused or not-applicable row still carries the blockers that
        describe WHY it was refused -- an inadmissible comparator, a
        non-transferable source. Those are terminal reasons, not open
        work items. Counting them in a leverage ranking made
        transportability look like the portfolio's biggest unlock when
        six of its eight pathways were already closed, and would have
        sent a research team at rows nothing could move.
        """
        return self.lane.worth_researching

    @property
    def actionable_blockers(self) -> tuple[str, ...]:
        return self.blockers if self.blockers_are_actionable else ()

    @property
    def descriptive_blockers(self) -> tuple[str, ...]:
        """Why a closed row is closed. Kept, never counted as work."""
        return () if self.blockers_are_actionable else self.blockers


def _lane(tc: TerminalClass, has_q: bool,
          blockers: tuple[str, ...]) -> ReadinessLane:
    if tc is TerminalClass.VALIDATED_REFUSAL:
        return ReadinessLane.REFUSAL
    if tc is TerminalClass.VALIDATED_NOT_APPLICABLE:
        return ReadinessLane.NOT_APPLICABLE
    if tc is TerminalClass.VALIDATED_REPRODUCTIVE_COST_CONSEQUENCE:
        # Cost-consequence by construction; it needs no QALY or
        # life-year to be complete.
        return ReadinessLane.ONE_GAP if not has_q else ReadinessLane.READY_NOW
    if has_q and len(blockers) <= 1:
        return ReadinessLane.READY_NOW
    if len(blockers) == 1:
        return ReadinessLane.ONE_GAP
    if not blockers:
        return ReadinessLane.READY_NOW
    return ReadinessLane.MULTI_GAP


def numeric_rows() -> list[NumericRow]:
    from econ.audit.portfolio_closure import closure_rows
    from econ.audit.validation_matrix import rows as canonical

    by_id = {r["finding_id"]: r for r in canonical()}
    out: list[NumericRow] = []
    for cr in closure_rows():
        raw = by_id[cr.finding_id]
        quantities = {f: float(raw[f]) for f in _QUANTITY_FIELDS
                      if raw.get(f) not in (None, "")}
        permitted = _CLASS_TO_FRAME[cr.terminal_class]
        flags: list[str] = []

        if permitted is NumericFrame.NONE:
            frame = NumericFrame.NONE
            reason = (NonNumericReason.CLASS_PERMITS_NO_OUTPUT
                      if cr.terminal_class is TerminalClass.VALIDATED_REFUSAL
                      else NonNumericReason.NOT_APPLICABLE)
            if quantities:
                # STRUCTURALLY RELOCATED, not merely flagged. The figure
                # is a cited source value; it now lives in
                # SOURCE_REPORTED, and the result's quantities are
                # emptied so nothing downstream -- payload, renderer,
                # aggregator -- can mistake it for an output.
                if cr.economic_pathway_id in SOURCE_REPORTED:
                    quantities = {}
                else:
                    flags.append(
                        f"carries {sorted(quantities)} while its class "
                        f"permits no output, and has no "
                        f"SourceReportedEconomicValue entry to hold it")
        elif not quantities:
            frame = NumericFrame.NONE
            reason = NonNumericReason.NO_QUANTITY_PRESENT
        else:
            frame = permitted
            reason = NonNumericReason.NONE
            if "nmb" in quantities and not (
                    "incremental_qalys" in quantities
                    and "incremental_cost" in quantities):
                frame = NumericFrame.NONE
                reason = NonNumericReason.QUANTITY_CONTRACT_VIOLATION
                flags.append("NMB without both of its components")

        out.append(NumericRow(
            finding_id=cr.finding_id, finding=cr.finding,
            economic_pathway_id=cr.economic_pathway_id,
            terminal_class=cr.terminal_class, quantities=quantities,
            frame=frame, non_numeric_reason=reason,
            lane=_lane(cr.terminal_class, bool(quantities),
                       tuple(b.value for b in cr.blockers)),
            blockers=tuple(b.value for b in cr.blockers),
            perspective=raw.get("perspective", ""),
            horizon=raw.get("time_horizon", ""),
            transportability=raw.get("external_validation", ""),
            flags=tuple(flags)))
    return out


@dataclass(frozen=True)
class CoverageStatus:
    total: int
    terminal: int
    numeric_in_validated_frame: int
    headline_eligible: int
    distinct_numeric_pathways: int
    by_frame: dict[str, int]
    by_lane: dict[str, int]
    one_gap_away: int
    top_shared_blocker: str
    flagged_rows: dict[str, tuple[str, ...]]
    #: Ranked by pathways an unlock would actually move, counting only
    #: rows in lanes where work can change the answer.
    actionable_blocker_frequency: dict[str, int] = None
    descriptive_blocker_frequency: dict[str, int] = None

    @property
    def counter_was_understating(self) -> bool:
        return self.numeric_in_validated_frame > self.headline_eligible


def status() -> CoverageStatus:
    rows = numeric_rows()
    frames = Counter(r.frame.value for r in rows)
    lanes = Counter(r.lane.value for r in rows)
    blockers = Counter(b for r in rows for b in r.actionable_blockers)
    descriptive = Counter(b for r in rows for b in r.descriptive_blockers)
    numeric = [r for r in rows if r.has_numeric_output]
    return CoverageStatus(
        total=len(rows), terminal=len(rows),
        numeric_in_validated_frame=len(numeric),
        headline_eligible=sum(1 for r in rows if r.headline_eligible),
        distinct_numeric_pathways=len(
            {r.economic_pathway_id for r in numeric}),
        by_frame=dict(frames), by_lane=dict(lanes),
        one_gap_away=lanes.get(ReadinessLane.ONE_GAP.value, 0),
        top_shared_blocker=(blockers.most_common(1)[0][0]
                            if blockers else "none"),
        flagged_rows={r.finding_id: r.flags for r in rows if r.flags},
        actionable_blocker_frequency=dict(blockers),
        descriptive_blocker_frequency=dict(descriptive))


def refusal_numeric_leakage() -> dict[str, tuple[str, ...]]:
    """Refusal or not-applicable rows still carrying a result quantity.

    MUST BE EMPTY. Checked on the rows themselves rather than trusting
    the relocation, because a serializer that reconstructs quantities
    from the registry would reintroduce the leak invisibly.
    """
    return {r.finding_id: r.numeric_constructs for r in numeric_rows()
            if not r.frame.counts_as_numeric and r.quantities}


def audit() -> dict:
    s = status()
    return {
        "refusal_numeric_leakage": refusal_numeric_leakage(),
        "source_reported_values": sorted(SOURCE_REPORTED),
        "total": s.total,
        "terminal": s.terminal,
        "numeric_in_validated_frame": s.numeric_in_validated_frame,
        "headline_eligible": s.headline_eligible,
        "distinct_numeric_pathways": s.distinct_numeric_pathways,
        "by_frame": s.by_frame,
        "by_lane": s.by_lane,
        "one_gap_away": s.one_gap_away,
        "top_shared_blocker": s.top_shared_blocker,
        "actionable_blocker_frequency": s.actionable_blocker_frequency,
        "descriptive_blocker_frequency": s.descriptive_blocker_frequency,
        "flagged_rows": s.flagged_rows,
        "counter_was_understating": s.counter_was_understating,
    }
