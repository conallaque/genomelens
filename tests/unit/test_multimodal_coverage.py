# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""'Context incomplete' is a different answer from 'low value'.

Run 03's 0.0105-QALY headline read as "low-risk genome" when it meant "8 of
332 findings had any health-effect model". The multimodal analogue: a pathway
reporting LOW VALUE when the truth is nobody drew the ferritin. An HFE C282Y
homozygote with no iron studies is one blood test from an answer, not a person
whose genome is worth little.
"""
from __future__ import annotations

from econ.model_coverage import (CLINICAL_STATE_COVERAGE, COVERAGE_STAGES,
                                 CONTEXT_COVERAGE, CONTEXT_INCOMPLETE,
                                 ECONOMIC_COVERAGE, FINDING_COVERAGE,
                                 PATHWAY_UNRESOLVED, SURVIVAL_COVERAGE,
                                 ConfidenceProfile, PathwayCoverage, funnel)


def _pw(pid, n_stages, **kw):
    return PathwayCoverage(pid, frozenset(COVERAGE_STAGES[:n_stages]), **kw)


# ── the new axis ─────────────────────────────────────────────────────────

def test_a_pathway_waiting_on_labs_is_context_incomplete_not_low_value() -> None:
    p = _pw("pathway:hfe", 1, missing_modalities=("labs",))
    assert p.status == CONTEXT_INCOMPLETE
    assert p.status != PATHWAY_UNRESOLVED
    assert p.blocked_on_collectable_data is True
    assert "not on evidence" in p.headline
    assert "not a low-value finding" in p.headline


def test_the_headline_names_which_context_is_missing() -> None:
    """'Context incomplete' without saying WHICH is not actionable."""
    assert "labs" in _pw("p", 1, missing_modalities=("labs",)).headline


def test_a_pathway_blocked_on_evidence_is_not_context_incomplete() -> None:
    p = _pw("pathway:lynch", 6,
            missing_evidence=("intervention_effect_on_mortality",))
    assert p.binding_stage == ECONOMIC_COVERAGE
    assert p.status == PATHWAY_UNRESOLVED
    assert p.blocked_on_collectable_data is False
    assert "model's limits, not the person's risk" in p.headline


def test_the_binding_stage_is_the_FIRST_unmet_one() -> None:
    """Reporting 'no survival evidence' for a pathway that never had a
    clinical state is true and useless."""
    p = _pw("p", 1)
    assert p.binding_stage == CLINICAL_STATE_COVERAGE
    assert p.binding_stage != SURVIVAL_COVERAGE


def test_a_fully_covered_pathway_has_no_binding_stage() -> None:
    p = _pw("p", len(COVERAGE_STAGES))
    assert p.binding_stage is None and p.status == "fully_covered"


def test_the_funnel_separates_collectable_from_publishable_blocks() -> None:
    """The distinction decides whether the message is 'get a blood test' or
    'the literature does not support this yet'."""
    f = funnel([_pw("a", 1, missing_modalities=("labs",)),
                _pw("b", 2, missing_modalities=("medications",)),
                _pw("c", 6, missing_evidence=("post_event_mortality",))])
    assert f["n_context_incomplete"] == 2
    assert f["blocked_on_collectable_data"] == ["a", "b"]
    assert "c" not in f["blocked_on_collectable_data"]
    assert f["blocked_at"][ECONOMIC_COVERAGE] == ["c"]


def test_the_funnel_counts_every_stage() -> None:
    f = funnel([_pw("a", 1), _pw("b", 4)])
    assert f["cleared_by_stage"][FINDING_COVERAGE] == 2
    assert f["cleared_by_stage"][CONTEXT_COVERAGE] == 1
    assert f["cleared_by_stage"][SURVIVAL_COVERAGE] == 0


def test_the_interpretation_rule_travels_with_the_funnel() -> None:
    assert "not low value" in funnel([])["interpretation_rule"]


# ── the confidence profile is not a score ────────────────────────────────

def test_the_dimensions_are_reported_separately() -> None:
    c = ConfidenceProfile(genomic_evidence_complete=True,
                          lab_context_complete=True)
    assert "genomic_evidence_complete" not in c.incomplete
    assert "survival_evidence_complete" in c.incomplete
    assert "economic_evidence_complete" in c.incomplete


def test_there_is_deliberately_no_overall_score() -> None:
    """Averaging would let strong genomic evidence compensate for absent
    survival evidence, and they do not trade off."""
    c = ConfidenceProfile()
    assert not hasattr(c, "score")
    assert not hasattr(c, "overall")
    assert "NOT averaged" in c.as_dict()["combining_rule"]


def test_an_assumed_counterfactual_counts_as_incomplete() -> None:
    """Not a boolean: absent, assumed, derived and sourced are four states
    and 'assumed' is the interesting middle."""
    assert "counterfactual_quality" in ConfidenceProfile(
        counterfactual_quality="assumed").incomplete
    assert "counterfactual_quality" not in ConfidenceProfile(
        counterfactual_quality="sourced").incomplete


def test_complete_requires_every_dimension() -> None:
    full = ConfidenceProfile(
        genomic_evidence_complete=True, clinical_context_complete=True,
        medication_context_complete=True, lab_context_complete=True,
        family_history_complete=True, counterfactual_quality="sourced",
        economic_evidence_complete=True, survival_evidence_complete=True)
    assert full.complete and full.incomplete == ()
    assert not ConfidenceProfile(
        **{**{k: True for k in ConfidenceProfile.DIMENSIONS
              if k != "counterfactual_quality"},
           "counterfactual_quality": "absent"}).complete


# ── one benefit, one beneficiary spelling ────────────────────────────────

def test_every_benefit_id_has_exactly_one_beneficiary_spelling() -> None:
    """Dedup keys on `(benefit_id, arm, beneficiary)` in three places
    (`gateway.py:610,773`, `value_ledger.py:127`), so two spellings under one
    benefit id share no bucket and BOTH SURVIVE — the $1,560 double-book
    `econ/cross_modal.py` documents.

    A live instance: `tools/coverage_frontier_v5.py` built its reproductive
    LedgerRow with `mechanism=REPRODUCTIVE` (whose `.beneficiary` returned
    `prospective_offspring_and_couple`) and `beneficiary='prospective_child'`
    from `reproductive_value.py`. The row disagreed with its own mechanism.
    """
    import tools.coverage_frontier_v5 as f5
    led = f5.build_ledger()
    rows = getattr(led, "rows", None) or led._rows
    by_id: dict[str, set[str]] = {}
    for r in rows:
        by_id.setdefault(r.economic_benefit_id, set()).add(r.beneficiary)
    split = {k: v for k, v in by_id.items() if len(v) > 1}
    assert not split, f"one benefit id, several beneficiaries: {split}"


def test_a_ledger_row_never_contradicts_its_own_mechanism() -> None:
    import tools.coverage_frontier_v5 as f5
    led = f5.build_ledger()
    rows = getattr(led, "rows", None) or led._rows
    bad = [(r.economic_benefit_id, r.beneficiary, r.mechanism.beneficiary)
           for r in rows if r.beneficiary != r.mechanism.beneficiary]
    assert not bad, f"row/mechanism beneficiary disagreement: {bad}"


def test_the_reproductive_beneficiary_is_not_the_individual() -> None:
    """Whatever the spelling, it must never collapse into the reference
    case — that is the premise of the separate arm."""
    from econ.reproductive_state import REPRODUCTIVE_BENEFICIARY
    from econ.value_mechanism import ValueMechanism
    assert ValueMechanism.REPRODUCTIVE.beneficiary == REPRODUCTIVE_BENEFICIARY
    assert ValueMechanism.REPRODUCTIVE.beneficiary != "individual"
    assert not ValueMechanism.REPRODUCTIVE.aggregates_into_individual_health


def test_the_renderer_can_label_the_canonical_spelling() -> None:
    """A spelling with no display label renders as a raw key to the user."""
    import report.econ_report as er
    from econ.value_mechanism import ValueMechanism
    labels = next(v for k, v in vars(er).items()
                  if isinstance(v, dict)
                  and "prospective_child" in v)
    assert ValueMechanism.REPRODUCTIVE.beneficiary in labels
