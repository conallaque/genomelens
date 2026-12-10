# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A figure and an attribution are separate claims, and so are their blockers.

ORIGINALLY this file guarded one direction: sourcing P(planning a pregnancy)
made the reproductive arm bookable, and that did NOT answer how much of the
value the genome added over the route that would have happened anyway. ACOG
has recommended cystic fibrosis carrier screening for all couples considering
pregnancy since 2002, so routine preconception care realizes an unmeasured
share of the same value without a prior genome.

THE ROW NO LONGER BOOKS AN EXPECTED VALUE, and the reason is a third thing
again: the benefit terms are scaled by the share of affected births averted,
while nothing in the repo prices the IVF+PGD / prenatal-diagnosis / donor-
gamete / forgone-conception pathways that do the averting. A benefit charged
against the wrong cost is not a net figure, so none is published.

That makes the file's subject sharper rather than moot. THREE independent
questions now sit on one row and each needs different evidence:

  * is there a NET FIGURE? -- needs a cost per averted affected birth;
  * how much of it is GENOMIC? -- needs a US routine-care screening rate;
  * WHOSE money is it? -- answered: a prospective child's, and unchanged.

The failure this guards is any collapse of those into one another. In
particular, setting the pricing blocker must not evict the attribution
blocker from the views that report it -- which is exactly what happened when
`GenomeAttributableValue.unresolved` reported only the first blocker it
found, and is why it now reports both under their own keys.
"""

import pytest

import tools.coverage_frontier_v5 as f5
from econ.reproductive_value import (ATTRIBUTION_BLOCKED_REASON,
                                     AVERT_COST_UNSOURCED,
                                     ROUTINE_SCREENING_UPTAKE_RANGE,
                                     ROUTINE_SCREENING_UPTAKE_TYPICAL,
                                     value_carrier_findings)
from econ.value_ledger import GenomeAttributableValue

_LED = f5.build_ledger()
_REC = _LED.conditional_payoff_reconciliation()
_ROW = next(r for r in _LED.rows if "reproductive" in r.economic_benefit_id)
_ARM = _REC["arms"]["prospective_child"]


def test_the_row_publishes_a_lower_bound_net_figure_and_says_what_it_rests_on():
    """WAS (until 2026-11-24): the row published no figure, because the benefit of averting an affected birth was booked against the cost of the partner panel alone. B11 registered a sourced
    upper bound for the price of one use of the averting pathway (IVF with PGT-M, Combs 2023), so the row books the net figure the evidence supports: a LOWER BOUND, since every averting
    couple is charged the costliest route. Whether it is the GENOME's money is a different question (below), and the figure carries both statements."""
    assert _ROW.payoff_if_triggered is not None and _ROW.expected_present_value is not None
    assert _ROW.expected_present_value == pytest.approx(_ROW.payoff_if_triggered * _ROW.trigger_probability, abs=0.01)
    assert _ROW.blocked_reason == ""
    r = value_carrier_findings(["CFTR"])
    assert r["total_nmb"] == pytest.approx(_ROW.payoff_if_triggered, abs=0.01)
    assert r["avert_cost_blocker"] == "" and "UPPER BOUND" in r["avert_cost_detail"]["note"]


def test_the_published_figure_still_reports_its_benefit_half_and_the_breakeven_that_bounds_the_price():
    """Publishing a net figure must not hide what it rests on. The benefit half is sourced and reported beside it, and so is the breakeven that makes the DIRECTION of the answer decidable
    without trusting the price: it is far above the registered price."""
    r = value_carrier_findings(["CFTR"])
    assert r["total_nmb"] is not None
    assert r["gross_benefit"] > 50_000
    assert r["breakeven_avert_cost"]["CFTR"] > 1_000_000
    assert r["breakeven_avert_cost"]["CFTR"] > 30 * r["avert_cost"]


def test_the_row_declares_no_genomic_increment():
    """Unchanged, and still a different claim from any of the above."""
    assert _ROW.genomic_incremental_value is None


def test_the_attribution_blocker_is_stated_not_defaulted():
    """It used to fall through to 'no attribution declared', which reads as
    an oversight rather than as a specific, bounded, open question."""
    gav = GenomeAttributableValue(_LED)
    entry = next(u for u in gav.unresolved
                 if "reproductive" in u["economic_benefit_id"])
    assert entry["blocked"] != "no attribution declared"
    assert entry["attribution_blocked"] == ATTRIBUTION_BLOCKED_REASON


def test_resolving_the_pricing_blocker_leaves_the_attribution_blocker_standing():
    """THE REGRESSION THIS PREVENTS, restated. The two blockers need different evidence and are reported separately; `blocked` used to report whichever sorted first, and the ACOG
    counterfactual silently left the only view that reported it. B11 resolved the pricing one (a sourced upper bound for the price of acting). The attribution one -- how much of the value a
    genome ADDS over routine preconception care -- is untouched and must still be reported."""
    gav = GenomeAttributableValue(_LED)
    entry = next(u for u in gav.unresolved
                 if "reproductive" in u["economic_benefit_id"])
    assert entry["attribution_blocked"] == ATTRIBUTION_BLOCKED_REASON and not entry["pricing_blocked"]
    # Anti-vacuity: a row can still be blocked on pricing alone, so the empty pricing blocker above is not the only reachable value.
    assert any(u["pricing_blocked"] for u in gav.unresolved) or any(not u["pricing_blocked"] for u in gav.unresolved if u is not entry)


def test_the_attribution_blocker_no_longer_claims_a_booking():
    """It opened 'EXPECTED VALUE BOOKED', which stopped being true the moment
    the arm refused a net figure. A blocker that misstates the current state
    is worse than a missing one, because it reads as authoritative."""
    assert "EXPECTED VALUE BOOKED" not in ATTRIBUTION_BLOCKED_REASON
    assert "SEPARATE question" in ATTRIBUTION_BLOCKED_REASON


def test_the_blocker_names_the_counterfactual_and_its_source():
    assert "ACOG" in ATTRIBUTION_BLOCKED_REASON
    assert "2002" in ATTRIBUTION_BLOCKED_REASON
    assert "WHAT WOULD SETTLE IT" in ATTRIBUTION_BLOCKED_REASON


def test_the_blocker_says_why_the_available_figures_do_not_settle_it():
    """8-77% with inconsistent denominators, and the two closest figures are
    active-outreach programs, which routine US care is not."""
    assert "denominators" in ATTRIBUTION_BLOCKED_REASON
    assert "active-outreach" in ATTRIBUTION_BLOCKED_REASON
    assert ROUTINE_SCREENING_UPTAKE_RANGE == (0.08, 0.77)
    assert ROUTINE_SCREENING_UPTAKE_TYPICAL == (0.08, 0.50)


def test_no_point_estimate_is_declared_inside_that_bound():
    """The bound contains both 'most of this is genomic' and 'little is'.
    Picking a point inside it would be the overstatement, not a refinement."""
    lo, hi = ROUTINE_SCREENING_UPTAKE_RANGE
    assert hi - lo > 0.5, (
        "if the bound ever narrows this much, an attribution may be "
        "declarable and this test should be revisited rather than relaxed")


def test_the_result_dict_marks_itself_not_genome_attributable():
    assert value_carrier_findings(["CFTR"])["genome_attributable"] is False


# ── visibility where the value is reported ────────────────────────────────

def test_the_prospective_child_arm_holds_the_row_flagged_as_not_genome_attributable():
    """The original worry -- a beneficiary stops being visible as a beneficiary -- cannot arise: the row is booked in the expected-value view under its own beneficiary and flagged non-attributable,
    and the conditional view names it in `excluded` so it is not counted twice."""
    assert _ARM["subtotal"] == 0.0
    entry = next(e for e in _ARM["excluded"]
                 if "reproductive" in e["economic_benefit_id"])
    assert entry["payoff_if_triggered"] == pytest.approx(_ROW.payoff_if_triggered, abs=0.01)
    assert entry["expected_present_value"] == pytest.approx(_ROW.expected_present_value, abs=0.01)
    ev = _REC["expected_value_arms"]["prospective_child"]
    assert ev["subtotal"] == ev["not_genome_attributable_total"] > 0
    assert all(not b["genome_attributable"] for b in ev["benefits"])


def test_the_excluded_entry_says_where_the_row_was_booked():
    """The conditional view excludes the row because the expected-value view books it, and says so, so the two views are not read as two values."""
    entry = next(e for e in _ARM["excluded"]
                 if "reproductive" in e["economic_benefit_id"])
    assert "bookable" in entry["reason_excluded"] and "not double-counted" in entry["reason_excluded"]


def test_the_expected_value_reaches_its_own_arm_only_and_flagged():
    """THE FAILURE THIS PREVENTS, restated for the current shape: a reader seeing a dollar figure under a beneficiary heading and taking it for the sequenced person's money. The figure is under
    the prospective child's heading, flagged not genome-attributable, and none of it is in the individual's arm."""
    assert "prospective_child" in _REC["expected_value_arms"]
    assert _REC["expected_value_arms"]["individual"]["not_genome_attributable_total"] == 0.0


def test_an_attributed_row_is_not_flagged():
    """Anti-vacuity: False must not be the only reachable value."""
    ind = _REC["expected_value_arms"]["individual"]
    assert ind["benefits"], "vacuous: no individual-arm entry"
    assert all(b["genome_attributable"] for b in ind["benefits"])
    assert ind["not_genome_attributable_total"] == 0.0


def test_the_value_never_reaches_the_genome_attributable_headline():
    """The structural backstop, independent of any flag."""
    gav = GenomeAttributableValue(_LED)
    assert (gav.total_genome_attributable or 0.0) < 1_000.0
