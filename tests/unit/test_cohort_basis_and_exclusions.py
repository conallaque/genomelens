# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Cohort scaling says which cohort it means, and excluded rows stay out.

TWO THINGS GET CALLED "COHORT SCALING". A population cohort scales each
finding by its own prevalence across n members. A clone cohort would carry
every one of the sequenced person's findings n times -- an upper bound, not
an estimate. The two produce figures that look identical and answer different
questions, so the basis is declared rather than inferred.

SEPARATELY: a record the individual sheet declines to price must not be
scaled across the membership. That defect was real and large -- $80.8M across
two carrier records that arrived priced as disease findings while the
excluded-count reported zero. These tests keep it closed.
"""

from functools import partial

import pytest

from econ.health_economics import COHORT_NOT_VALUED, _cohort_totals

#: The correction arithmetic, without the qualified-rows gate. The published
#: projection (`_cohort_totals` by default) admits only findings the canonical
#: set credits, and none of these hand-built records is qualified, so the
#: exclusions and the scaling below are tested on the audit form, which has to
#: be asked for by name.
_audit = partial(_cohort_totals, qualified_only=False)


def _findings(*recs):
    return {"findings_with_economics": list(recs)}


def _rec(category="Disease Risk", prevalence=0.10, outcome=10_000.0,
         cost=500.0, **extra):
    r = {"category": category, "prevalence": prevalence,
         "outcome_value": outcome, "intervention_cost": cost,
         "qaly_gain": 0.05}
    r.update(extra)
    return r


def test_the_cohort_basis_is_declared():
    t = _audit(_findings(_rec()), 1_000)
    assert t["cohort_basis"] == "population_with_genotype_prevalence"


def test_the_basis_note_rules_out_the_clone_reading():
    """The misreading this prevents: treating a prevalence-scaled figure as
    though every member carried every finding."""
    note = _audit(_findings(_rec()), 1_000)["cohort_basis_note"]
    assert "NOT n clones" in note
    assert "upper bound" in note


def test_scaling_is_by_prevalence_not_by_headcount():
    """10% prevalence in 1,000 members is 100 events, not 1,000."""
    t = _audit(_findings(_rec(prevalence=0.10)), 1_000)
    assert t["intervention_events"] == 100


def test_a_not_valued_category_never_enters_the_totals():
    """THE $80.8M LEAK. A record priced elsewhere at nothing, scaled here as
    though it were a disease finding."""
    assert COHORT_NOT_VALUED, "vacuous: nothing is excluded by category"
    excluded_cat = sorted(COHORT_NOT_VALUED)[0]
    with_excluded = _audit(
        _findings(_rec(), _rec(category=excluded_cat, outcome=1_000_000.0)),
        1_000)
    without = _audit(_findings(_rec()), 1_000)
    assert with_excluded["total_cost_averted"] == without["total_cost_averted"]
    assert with_excluded["n_findings"] == without["n_findings"]


def test_a_record_carrying_not_valued_reason_is_also_excluded():
    """The category gate is not enough: the individual sheet refuses per
    RECORD, and a record refused there must not be admitted here."""
    priced = _audit(_findings(_rec()), 1_000)["total_cost_averted"]
    with_refused = _audit(
        _findings(_rec(), _rec(outcome=5_000_000.0,
                               not_valued_reason="reproductive arm")),
        1_000)["total_cost_averted"]
    assert with_refused == priced


def test_an_ordinary_record_is_still_counted():
    """Anti-vacuity: the exclusions must not be swallowing everything."""
    t = _audit(_findings(_rec()), 1_000)
    assert t["n_findings"] == 1
    assert t["total_cost_averted"] > 0


def test_prevalence_overflow_is_reported_rather_than_hidden():
    """Summed prevalences can exceed the membership when one person carries
    several findings. That is legitimate and must be visible, because
    'events' then exceeds 'people'."""
    t = _audit(
        _findings(*[_rec(prevalence=0.6) for _ in range(3)]), 100)
    assert t["prevalence_sum_exceeds_cohort"] is True
    assert t["unique_members_affected"] <= t["cohort_size"]


def test_the_published_projection_admits_no_unqualified_record():
    """The gate itself: an unqualified record is listed, not projected, and
    nothing projected is None, not 0."""
    t = _cohort_totals(_findings(_rec(), _rec(prevalence=0.6)), 1_000)
    assert t["projection_basis"] == "qualified_additive_rows_only"
    assert t["n_findings"] == 0 and t["per_finding"] == []
    for k in ("total_intervention_cost", "total_cost_averted", "total_qalys",
              "incremental_cost", "net_cash", "cost_per_qaly", "dominant"):
        assert t[k] is None, k
    assert len(t["not_projected"]) == 2
    assert t["legacy"] is None and t["benefit_reduction"] is None
