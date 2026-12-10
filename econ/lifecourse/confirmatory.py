# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""What a confirmatory test is worth to the decision it informs.

A genomic finding often changes nothing until a phenotype test confirms it:
the next step after a pathogenic variant is frequently a laboratory work-up,
not a treatment. Two things can be said without outcome evidence:

  * COST-SIDE THRESHOLD. If acting on the variant alone would commit a
    payer to a costly course (`commitment_pv`), and a test costing
    `test_cost` reveals whether that course is indicated, the test pays for
    itself on cost grounds whenever P(the course turns out NOT indicated)
    exceeds test_cost / commitment_pv. No QALY is involved; it is a bound,
    not a cost-effectiveness result.
  * DECISION-RELEVANCE RANKING. Information items are ranked by whether
    their result can switch the decision, then by cost. This is a
    qualitative ranking, stated as such -- not a formal expected value of
    sample information, which needs an outcome model the evidence may not
    support.
"""
from __future__ import annotations

import math
from dataclasses import dataclass


def confirmatory_threshold(*, test_cost: float, commitment_pv: float,
                           p_not_indicated: float | None = None) -> dict:
    if test_cost < 0 or commitment_pv <= 0:
        raise ValueError("test cost must be >= 0 and the commitment > 0")
    thr = test_cost / commitment_pv
    out = {"p_not_indicated_threshold": thr,
           "reading": ("the confirmatory test pays for itself on cost grounds "
                       f"if P(course not indicated) > {thr:.4f}"),
           "is_cost_effectiveness_result": False}
    if p_not_indicated is not None:
        if not (0.0 <= p_not_indicated <= 1.0) or not math.isfinite(p_not_indicated):
            raise ValueError("p_not_indicated must be a probability")
        out["expected_commitment_avoided"] = p_not_indicated * commitment_pv
        out["expected_net_cost_saving"] = p_not_indicated * commitment_pv - test_cost
    return out


@dataclass(frozen=True)
class InformationItem:
    name: str
    can_switch_decision: bool
    cost: float | None
    rationale: str
    source: str = ""


def rank_information(items: list[InformationItem]) -> list[dict]:
    """Decision-switching items first, cheaper first within each tier; items
    with no known cost go last within their tier."""
    def key(it):
        return (0 if it.can_switch_decision else 1,
                math.inf if it.cost is None else it.cost, it.name)
    return [{"rank": i + 1, "name": it.name,
             "can_switch_decision": it.can_switch_decision, "cost": it.cost,
             "rationale": it.rationale, "source": it.source,
             "method": "qualitative decision-relevance ranking (not EVSI)"}
            for i, it in enumerate(sorted(items, key=key))]
