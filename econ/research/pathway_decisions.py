# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A decided comparator and attribution status for every row.

THE TARGET IS 36 DECISIONS, NOT 36 ESTABLISHMENTS. A row whose
comparator is UNESTABLISHED with a named reason is decided; a row whose
comparator was never asked about is not. The difference is invisible in
a count of established dimensions, which is why it needs its own
vocabulary.

WHY BOTH LAYERS EXIST AND MUST NOT BE COLLAPSED.

    disposition     what the engine DOES with the pathway
    qualification   how strongly the evidence SUPPORTS the result

A row can sit at disposition REFUSED and qualification UNRESOLVED
without contradiction: the engine has decided not to book it, and the
evidence layer is reporting which dimension is weakest. Reporting one as
if it were the other is what makes the two totals look inconsistent when
they are both correct.

WHAT THIS SESSION LEARNED THE HARD WAY, twice, and encoded here:

  A comparator that EXISTS does not qualify a quantity taken against a
  DIFFERENT counterfactual. Matching a published arm to a pathway made
  ten rows bookable; the arm is real and the number is real, and they
  difference different baselines. The curated figure differences "same
  drug, no genotype"; the registered arm differences a different drug
  strategy or testing policy. One does not certify the other, and the
  registered arm can point the opposite way -- one carries a published
  ratio far above any threshold, so used incrementally it yields a
  NEGATIVE net benefit while certifying a positive figure.

  An attribution refusal belongs to a PATHWAY, never to a gene. A
  risk-equation chain being structurally void says nothing about
  whether the same genes support a diagnosis, cascade screening, or a
  treatment-intensity decision. Keying the refusal on the gene silently
  suppressed all three.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.pathway_decisions` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.pathway_decisions"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "pathway_decisions", _sys.modules[__name__])

from dataclasses import dataclass
from enum import Enum


class ComparatorStatus(str, Enum):
    ESTABLISHED = "ESTABLISHED"
    """A usual-care arm is registered AND the quantity is incremental
    against it."""

    QUANTITY_INCREMENTAL_AGAINST_A_DIFFERENT_ARM = \
        "QUANTITY_INCREMENTAL_AGAINST_A_DIFFERENT_ARM"
    """An arm exists for this pathway and the reported figure is a
    difference against a DIFFERENT counterfactual. Named precisely
    because the earlier name -- "not incremental" -- asserted something
    measurement showed to be false, and a wrong name outlives the
    comment that explains it."""

    NOT_APPLICABLE = "NOT_APPLICABLE"
    """No clinical outcome is at stake, so there is nothing to compare."""

    REFUSED_BY_PATHWAY_LOGIC = "REFUSED_BY_PATHWAY_LOGIC"
    """The pathway itself is refused, so a comparator would not change
    the result."""

    UNESTABLISHED = "UNESTABLISHED"
    """No arm is registered for this pathway."""

    @property
    def is_decided(self) -> bool:
        """All of them. An UNESTABLISHED with a reason IS a decision."""
        return True

    @property
    def permits_a_value(self) -> bool:
        return self is ComparatorStatus.ESTABLISHED


@dataclass(frozen=True)
class RowDecision:
    """One row's decided position on both dimensions."""

    economic_pathway_id: str
    comparator: ComparatorStatus
    comparator_reason: str
    attribution: str
    attribution_reason: str
    disposition: str
    qualification: str

    @property
    def layers_agree_on_bookability(self) -> bool:
        """The two layers answer different questions and need not match.

        This is the check that the REPORTING is consistent, not that the
        layers are: a row may only be booked if BOTH permit it.
        """
        booked = self.disposition == "valued"
        return not booked or (
            self.comparator is ComparatorStatus.ESTABLISHED
            and self.attribution == "ESTABLISHED")


def decide(result) -> RowDecision:
    """Decide both dimensions for one live result. Never returns None."""
    from econ.attribution.attribution_status import AttributionStatus, verdict_for
    from econ.audit.finding_disposition import disposition_for

    pid = str(getattr(result, "benefit_id", "") or "")
    q = getattr(result, "qualification", None)
    qual = q.status.value if q else "unknown"
    disp = disposition_for(result).value

    dims = {d.dimension.value: d for d in (q.dimensions if q else ())}
    cd = dims.get("comparator")
    ad = dims.get("attribution")

    v = verdict_for(pid)
    if v and v.status is AttributionStatus.REFUTED:
        attribution, a_reason = "REFUTED", v.reason
        comparator = ComparatorStatus.REFUSED_BY_PATHWAY_LOGIC
        c_reason = ("the pathway's attribution is refuted, so a "
                    "comparator would not change the result")
    else:
        if cd is not None and cd.established:
            comparator = ComparatorStatus.ESTABLISHED
        elif cd is not None and "EXISTS for this pathway" in cd.detail:
            comparator = ComparatorStatus.QUANTITY_INCREMENTAL_AGAINST_A_DIFFERENT_ARM
        elif disp == "not_economically_applicable":
            comparator = ComparatorStatus.NOT_APPLICABLE
        else:
            comparator = ComparatorStatus.UNESTABLISHED
        c_reason = (cd.detail if cd is not None else
                    "no comparator dimension on this record")
        if ad is not None and ad.established:
            attribution, a_reason = "ESTABLISHED", ad.detail
        elif disp == "not_economically_applicable":
            attribution, a_reason = "NOT_APPLICABLE", "no outcome at stake"
        else:
            attribution = "UNESTABLISHED"
            a_reason = (ad.detail if ad is not None
                        else "no attribution dimension on this record")

    return RowDecision(pid or "(none)", comparator, c_reason[:200],
                       attribution, a_reason[:200], disp, qual)


def reconcile(results) -> dict:
    """Both taxonomies, side by side, never collapsed."""
    from collections import Counter

    rows = [decide(r) for r in results]
    return {
        "total": len(rows),
        "disposition_layer": dict(Counter(r.disposition for r in rows)),
        "qualification_layer": dict(Counter(r.qualification for r in rows)),
        "comparator_decisions": dict(Counter(r.comparator.value
                                             for r in rows)),
        "attribution_decisions": dict(Counter(r.attribution for r in rows)),
        "rows_with_pathway_id": sum(r.economic_pathway_id != "(none)"
                                    for r in rows),
        "all_comparators_decided": all(r.comparator.is_decided
                                       for r in rows),
        "reporting_is_consistent": all(r.layers_agree_on_bookability
                                       for r in rows),
        "rows": rows,
    }
