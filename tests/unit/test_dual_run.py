# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Dual-run: legacy and qualified together, headline unchanged.

`EconomicResultGateway.build()` raises on an undeclared dimension. That is
right for new code and unusable as a drop-in — most live producers cannot yet
state their comparator or attribution, so wiring them directly turns a silent
wrong answer into a broken build. Dual mode is the migration path.
"""
from __future__ import annotations

import pytest

from econ import health_economics as he
from econ.dual_run import (PAYLOAD_VERSION, Difference, Mode, classify,
                           dual_payload, reconcile_rows)
from econ.result_qualification import ResultQualification as R

PM = {"phenotype": "Poor Metabolizer"}


@pytest.fixture(scope="module")
def rows():
    r = he.analyze_health_economics(
        findings={"pgx_summary": {g: PM for g in he.PGX_ECONOMICS}},
        snps_df=None)
    out = r["findings_with_economics"]
    assert out, "the fixture must book rows"
    return out


# ── modes ────────────────────────────────────────────────────────────────

def test_the_three_modes_emit_what_they_say() -> None:
    assert Mode.LEGACY.emits_legacy and not Mode.LEGACY.emits_qualified
    assert Mode.QUALIFIED.emits_qualified and not Mode.QUALIFIED.emits_legacy
    assert Mode.DUAL.emits_legacy and Mode.DUAL.emits_qualified


def test_an_unknown_mode_is_refused_not_defaulted() -> None:
    with pytest.raises(ValueError, match="unknown economics mode"):
        Mode.parse("whatever")


def test_legacy_mode_omits_the_qualified_block(rows) -> None:
    d = dual_payload(rows, mode="legacy")
    assert "legacy" in d and "qualified" not in d
    assert "reconciliation" not in d


def test_dual_mode_carries_both_and_the_reconciliation(rows) -> None:
    d = dual_payload(rows, mode="dual")
    assert {"legacy", "qualified", "reconciliation"} <= set(d)
    assert d["payload_version"] == PAYLOAD_VERSION


# ── the headline does not move ────────────────────────────────────────────

def test_the_legacy_total_is_unchanged_by_qualification(rows) -> None:
    """§14: do not change the reference-case value by default yet. A
    migration that silently moves the headline is how a correctness pass
    becomes a regression."""
    legacy_direct = round(sum(float(f["outcome_value"]) for f in rows
                              if isinstance(f.get("outcome_value"),
                                            (int, float))), 2)
    d = dual_payload(rows)
    assert d["legacy"]["total_outcome_value"] == legacy_direct
    assert d["reconciliation"]["headline_changed"] is False


def test_the_qualified_total_counts_only_bookable_rows(rows) -> None:
    d = dual_payload(rows)
    assert d["qualified"]["n_bookable"] == sum(
        1 for f in rows if f.get("result_bookable"))
    assert d["qualified"]["total_bookable_value"] == 0, (
        "no PGx row currently passes the gate")


def test_a_zero_qualified_total_is_labelled_not_left_bare(rows) -> None:
    """Zero here means "nothing modeled end to end", and a reader must not
    be able to read it as "no risk"."""
    note = dual_payload(rows)["qualified"]["note"]
    assert "NOT that the genome carries no risk" in note


# ── the reconciliation table §15 ──────────────────────────────────────────

def test_every_row_is_reconciled_with_a_category(rows) -> None:
    recs = reconcile_rows(rows)
    assert len(recs) == len(rows)
    for r in recs:
        assert isinstance(r.category, Difference)
        assert r.difference_reason, r.pathway


def test_the_table_carries_every_mandated_column(rows) -> None:
    d = reconcile_rows(rows)[0].as_dict()
    for col in ("pathway", "legacy_value", "qualified_value",
                "legacy_semantics", "qualification", "genomic_attributable",
                "management_only", "comparator_established",
                "evidence_complete", "difference_reason", "category"):
        assert col in d, col


def test_only_two_of_eight_categories_are_defects() -> None:
    """Treating every legacy/qualified gap as a bug would make the
    reconciliation useless as a triage tool."""
    defects = {c for c in Difference if c.is_a_defect}
    assert defects == {Difference.LEGACY_OVER_ATTRIBUTION, Difference.BUG}


def test_the_current_gaps_are_unresolved_evidence_not_bugs(rows) -> None:
    d = dual_payload(rows)["reconciliation"]
    assert d["n_defects"] == 0
    assert set(d["by_category"]) <= {"unresolved_evidence",
                                     "duplicate_eliminated"}


# ── the classifier's ordering is the policy ───────────────────────────────

def test_bug_is_only_reached_when_nothing_else_explains_the_gap() -> None:
    """Reachability check on the classifier: with a modeled comparator,
    established attribution and two differing numbers, the answer must be a
    numeric difference — never BUG."""
    c = classify(legacy_value=100.0, qualified_value=110.0,
                 qualification=R.EVIDENCE_QUALIFIED.value,
                 comparator_established=True, attribution_established=True)
    assert c is Difference.SAME_QUESTION_NUMERIC_DIFF
    assert c is not Difference.BUG


def test_agreement_is_recognised_as_agreement() -> None:
    c = classify(legacy_value=100.0, qualified_value=100.0,
                 qualification=R.EVIDENCE_QUALIFIED.value,
                 comparator_established=True, attribution_established=True)
    assert c is Difference.SAME_QUESTION_SAME_RESULT


def test_a_missing_qualified_value_is_unresolved_evidence() -> None:
    c = classify(legacy_value=100.0, qualified_value=None,
                 qualification=R.UNRESOLVED.value,
                 comparator_established=True, attribution_established=True)
    assert c is Difference.UNRESOLVED_EVIDENCE


def test_lower_qualified_value_without_attribution_is_over_attribution() -> None:
    """The one gap that IS a defect: legacy credited the genome with a
    change ordinary care would have reached anyway."""
    c = classify(legacy_value=100.0, qualified_value=40.0,
                 qualification=R.PARTIALLY_SUPPORTED.value,
                 comparator_established=True, attribution_established=False)
    assert c is Difference.LEGACY_OVER_ATTRIBUTION
    assert c.is_a_defect


def test_an_unmodelled_comparator_makes_it_a_different_question() -> None:
    """Without a counterfactual the two numbers are not answering the same
    question, whatever their values."""
    c = classify(legacy_value=100.0, qualified_value=100.0,
                 qualification=R.PARTIALLY_SUPPORTED.value,
                 comparator_established=False, attribution_established=True)
    assert c is Difference.DIFFERENT_QUESTION
    assert not c.is_a_defect


def test_a_collapsed_duplicate_outranks_every_other_explanation() -> None:
    c = classify(legacy_value=200.0, qualified_value=100.0,
                 qualification=R.UNRESOLVED.value,
                 comparator_established=False,
                 attribution_established=False, duplicate_collapsed=True)
    assert c is Difference.DUPLICATE_ELIMINATED
