# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""An uncited mortality default must not be able to reach an evidence claim.

THE DEFECT. `econ/engine.py::run_markov` carried `excess_mortality_rr = 1.5`
as a bare function default. It is one of only two channels through which that
model can produce a survival gain, it appears in no registry, it carries no
citation and no tier -- and `incremental_analysis` never passed the argument,
so it reached production results through `econ/decision.py` and
`econ/value_of_information.py` while being invisible in the output.

Separately, `econ/markov.py` rendered life-years into report.html labeled
"NOT genome-attributable" -- a renderer STRING, enforced by nothing.

These tests pin the contract that replaced both.
"""
from __future__ import annotations

import pytest

import econ.markov as mk
from econ.engine import incremental_analysis, run_markov
from econ.survival_evidence import (EXCESS_MORTALITY, EXPERT_ASSUMPTION,
                                    POST_EVENT_MORTALITY, PROSPECTIVE_COHORT,
                                    REQUIRED_FOR_DLY, TIER_ASSUMPTION,
                                    TIER_PUBLISHED, SurvivalEvidenceError,
                                    SurvivalParam, register,
                                    registered_mortality, synthetic_mortality)

_BASE = dict(start_age=50, annual_incidence=0.01, coi_cost=20_000.0,
             disutility=0.2)


def _seed(pathway: str, *, tier=TIER_PUBLISHED, design=PROSPECTIVE_COHORT,
          extra=(EXCESS_MORTALITY,), **kw) -> None:
    """Register a complete synthetic pathway. Explicitly NOT a citation:
    every source string below says so."""
    for m in tuple(REQUIRED_FOR_DLY) + tuple(extra):
        register(SurvivalParam(
            parameter_id=f"{pathway}:{m}", pathway_id=pathway, measure_type=m,
            estimate=1.8 if m == EXCESS_MORTALITY else 0.05, unit="ratio",
            source="SYNTHETIC TEST REGISTRATION — not a real study",
            provenance_tier=tier, study_design=design, pmid="PMID:00000000",
            uncertainty=(0.5, 2.5),
            transformation="synthetic fixture" if tier == TIER_ASSUMPTION
            else "", **kw))


# ── the default cannot reach an evidence-qualified result ────────────────

def test_the_uncited_default_is_never_evidence_qualified() -> None:
    """THE HEADLINE TEST of this module."""
    r = run_markov(**_BASE)
    assert r.mortality.value == 1.5
    assert r.mortality.tier == "legacy_default"
    assert r.evidence_qualified is False
    assert "UNREGISTERED" in r.mortality.provenance


def test_a_missing_registered_input_refuses_rather_than_defaulting() -> None:
    with pytest.raises(SurvivalEvidenceError):
        run_markov(evidence_qualified_pathway="nothing:registered", **_BASE)


def test_the_default_cannot_be_laundered_through_an_explicit_pass() -> None:
    """Passing 1.5 by hand does not make it evidence."""
    r = run_markov(excess_mortality_rr=1.5, **_BASE)
    assert r.mortality.value == 1.5 and r.evidence_qualified is False
    assert r.mortality.tier == "synthetic"


def test_an_evidence_pathway_cannot_be_combined_with_a_hand_value() -> None:
    _seed("q:combo")
    with pytest.raises(ValueError, match="cannot be combined"):
        run_markov(evidence_qualified_pathway="q:combo",
                   excess_mortality_rr=9.0, **_BASE)


# ── synthetic is allowed, and stays labeled ─────────────────────────────

def test_an_explicit_synthetic_value_may_execute_and_is_marked() -> None:
    r = run_markov(excess_mortality_rr=3.0, **_BASE)
    assert r.mortality.value == 3.0
    assert r.mortality.is_synthetic and not r.evidence_qualified
    assert "SYNTHETIC" in r.mortality.provenance
    assert r.to_dict()["mortality_input"]["synthetic"] is True


def test_synthetic_mortality_still_drives_the_model() -> None:
    """Marked does not mean inert -- model testing must still work."""
    lo = run_markov(mortality=synthetic_mortality(1.0), rrr=0.5, **_BASE)
    hi = run_markov(mortality=synthetic_mortality(4.0), rrr=0.5, **_BASE)
    assert lo.life_years != hi.life_years


# ── assumption tier is complete but not defensible ───────────────────────

def test_assumption_tier_mortality_cannot_compute_a_dly() -> None:
    _seed("q:assumed", tier=TIER_ASSUMPTION, design=EXPERT_ASSUMPTION)
    with pytest.raises(SurvivalEvidenceError):
        registered_mortality("q:assumed")
    with pytest.raises(SurvivalEvidenceError):
        run_markov(evidence_qualified_pathway="q:assumed", **_BASE)


def test_a_fully_registered_published_pathway_does_open_the_mortality_gate(
) -> None:
    """The MORTALITY gate must be passable, or it is a wall and proves
    nothing. It is, and this test still demonstrates that.

    What changed is that `evidence_qualified` now requires a third,
    independent condition -- a validated integration convention -- and
    this engine's convention is a literal
    `LEGACY_NONVALIDATED_INTEGRATION`, because it integrates with a
    weight vector that sums to n - 2/3 rather than n. An adversarial
    review measured the cost at 0.33 life-years at age 50, essentially
    all of the gap between this engine and the validated lifetime path.
    So a registered hazard ratio can now open the mortality gate here
    and still not produce a publishable life-year, which is the
    intended quarantine rather than a regression: the passable gate and
    the closed one are different gates.
    """
    _seed("q:ready")
    r = run_markov(evidence_qualified_pathway="q:ready", **_BASE)
    assert r.mortality.evidence_qualified is True, (
        "the mortality gate must remain passable")
    assert not r.warnings, "and the run must be clean"
    assert r.mortality.value == 1.8 and r.mortality.tier == TIER_PUBLISHED
    assert r.mortality.parameter_id == f"q:ready:{EXCESS_MORTALITY}"
    # ...and the overall verdict is still False, for the integration
    # convention alone.
    assert r.integration_convention == "LEGACY_NONVALIDATED_INTEGRATION"
    assert r.evidence_qualified is False


def test_the_multiplier_is_chosen_by_preference_not_insertion_order() -> None:
    """Keying on registration order made the answer depend on which
    parameter a curator happened to add first.

    `q:order` registers POST_EVENT_MORTALITY (0.05) BEFORE EXCESS_MORTALITY
    (1.8), because POST_EVENT_MORTALITY comes earlier in REQUIRED_FOR_DLY.
    Insertion order would return 0.05; preference order returns 1.8. The two
    are not interchangeable quantities, so the difference is not cosmetic.
    """
    _seed("q:order")
    got = registered_mortality("q:order")
    assert got.value == 1.8, "excess mortality outranks post-event mortality"
    assert got.parameter_id == f"q:order:{EXCESS_MORTALITY}"
    assert f"measure={EXCESS_MORTALITY}" in got.provenance


def test_post_event_mortality_alone_can_serve_as_the_multiplier() -> None:
    """A pathway with no EXCESS_MORTALITY still resolves, from the
    post-event rate that REQUIRED_FOR_DLY already demands."""
    _seed("q:posteventonly", extra=())
    got = registered_mortality("q:posteventonly")
    assert got.value == 0.05
    assert f"measure={POST_EVENT_MORTALITY}" in got.provenance


def test_the_no_multiplier_branch_is_an_unreachable_forward_guard() -> None:
    """Documents WHY `registered_mortality`'s final raise never fires today.

    `require_ready` runs first and demands every concept in REQUIRED_FOR_DLY,
    and POST_EVENT_MORTALITY is both required AND a valid multiplier — so a
    pathway that passes the gate always has one. The raise is kept as a
    forward guard against REQUIRED_FOR_DLY being narrowed later. This test
    pins the invariant that makes it unreachable, so the day someone removes
    POST_EVENT_MORTALITY from the required set, this fails and points at the
    branch that just came alive.
    """
    from econ.survival_evidence import MORTALITY_MULTIPLIER_TYPES
    overlap = set(REQUIRED_FOR_DLY) & set(MORTALITY_MULTIPLIER_TYPES)
    assert overlap == {POST_EVENT_MORTALITY}, (
        "if this changes, registered_mortality's final raise is now "
        "reachable and needs a direct test")


# ── degradations disqualify; documented choices do not ───────────────────

def test_a_missing_life_table_disqualifies_the_result(monkeypatch) -> None:
    """A published hazard ratio computed against a flat fallback hazard is
    not an evidence-qualified life-year."""
    import econ.engine as ee
    _seed("q:lt")
    monkeypatch.setattr(ee, "_LIFE_TABLE_PATH", "/nonexistent/table.csv")
    r = ee.run_markov(evidence_qualified_pathway="q:lt", **_BASE)
    assert r.mortality.evidence_qualified is True, "the input is fine"
    assert r.evidence_qualified is False, "but the run is not"
    assert any("LIFE TABLE UNAVAILABLE" in w for w in r.warnings)


def test_horizon_truncation_is_a_note_and_does_not_disqualify() -> None:
    """A disclosed modeling choice must not disqualify, which is the
    point of separating `notes` from `warnings`. Asserted on the two
    conditions this test is about -- the mortality input and a clean
    run -- rather than on the overall verdict, which this engine's
    integration convention closes for an unrelated reason."""
    _seed("q:note")
    r = run_markov(evidence_qualified_pathway="q:note", **_BASE)
    assert r.notes and "truncated" in r.notes[0]
    assert r.mortality.evidence_qualified is True
    assert not r.warnings, "a note must not have become a warning"


def test_an_unrecognised_sex_is_not_silently_the_population_mean() -> None:
    r = run_markov(sex="nonbinary", **_BASE)
    assert any("unrecognized sex" in w for w in r.warnings)


def test_a_pediatric_start_age_is_not_silently_an_adult() -> None:
    r = run_markov(**{**_BASE, "start_age": 6})
    assert any("raised to 18" in w for w in r.warnings)
    assert r.start_age == 18.0


def test_a_horizon_beyond_the_table_is_flagged_as_inflating() -> None:
    r = run_markov(**{**_BASE, "max_age": 120})
    assert any("INFLATES" in w for w in r.warnings)


# ── the production leak is closed ────────────────────────────────────────

def test_incremental_analysis_labels_its_life_years() -> None:
    """This is the path that reached report output with no provenance."""
    out = incremental_analysis(start_age=50, annual_incidence=0.01,
                               coi_key="CAD", rrr=0.3)
    assert out["available"] is True
    assert out["life_years_gained"] != 0.0, "the number still exists"
    assert out["life_years_evidence_qualified"] is False
    assert out["life_years_basis"]["tier"] == "legacy_default"
    assert "NOT EVIDENCE-QUALIFIED" in out["life_years_caveat"]


def test_incremental_analysis_accepts_an_explicit_mortality_input() -> None:
    out = incremental_analysis(start_age=50, annual_incidence=0.01,
                               coi_key="CAD", rrr=0.3,
                               mortality=synthetic_mortality(2.5, "demo"))
    assert out["life_years_basis"]["value"] == 2.5
    assert out["life_years_evidence_qualified"] is False


# ── the legacy engine is quarantined ─────────────────────────────────────

def test_legacy_markov_life_years_are_marked_at_the_source() -> None:
    r = mk.markov_cost_effectiveness(start_age=50)
    assert r["life_years_evidence_qualified"] is False
    assert r["life_years_basis"]["tier"] == "LEGACY_STRUCTURAL"
    assert r["life_years_basis"]["registered"] is False
    assert "NOT EVIDENCE-QUALIFIED" in r["incremental_life_years_caveat"]


def test_legacy_markov_names_the_canonical_engine() -> None:
    """A quarantine that does not say where to go instead is a dead end."""
    b = mk.run_markov("standard_care")["life_years_basis"]
    assert "econ/engine.py" in b["canonical_engine"]
    assert "LifeTable" in b["canonical_engine"]


def test_an_unmarked_legacy_result_is_refused_at_the_boundary() -> None:
    mk.assert_not_evidence_qualified(mk.markov_cost_effectiveness(start_age=50))
    with pytest.raises(ValueError, match="quarantine marker"):
        mk.assert_not_evidence_qualified({"incremental_life_years": 9.9})


def test_the_legacy_engine_still_works() -> None:
    """Quarantined, not deleted -- the structural cross-check is useful."""
    r = mk.markov_cost_effectiveness(start_age=50)
    assert r["incremental_qaly"] > 0 and r["incremental_life_years"] != 0
