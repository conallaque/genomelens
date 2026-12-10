# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Every economic result answers "why is this not a number?" as a TYPE.

Each result already carried prose. None of the unresolved ones carried a
type, so the question could only be answered by reading every sentence and
grouping them by eye -- the same defect econ/no_value_reasons.py fixed for
ledger rows, one layer up.

THE LINE THAT MATTERS is between a gap someone could close and a state that
is correct and permanent. Both render as "no number". Treating the second as
the first turns a principled refusal into a backlog item that never clears,
and three of the twelve results here are of that kind.

The type is DERIVED from the prose rather than asserted beside it, so the
two cannot drift: a label set by hand next to a sentence written later is
how a classification stops describing its result.
"""

import collections
import re

import pytest

from econ import health_economics as he
from econ.qualification_reasons import QualificationBlocker, classify
from econ.qualified_surface import collect


def _surface():
    econ = he.analyze_health_economics(
        findings={"pgx_summary": {"CYP2C19": {"phenotype": "Poor Metabolizer"}}},
        snps_df=None)
    return collect(
        economics_result=econ,
        voi_result={"pooled_economics": {"available": True, "cea": {
            "inmb": -1.0, "incremental_qaly": 0.1,
            "incremental_cost": 1.0}}},
        substitution_econ={"total_usd": 1.0, "basis": "x"},
        reproductive_econ={"display": {}}, personal_econ=econ)


_RESULTS = _surface().results


def test_every_unbooked_result_carries_a_typed_blocker():
    """The target: no result sits in a generic bucket."""
    unclassified = [(r.quantity, (r.reason or "")[:70])
                    for r in _RESULTS if not r.bookable and r.blocker is None]
    assert not unclassified, unclassified


def test_the_blocker_reaches_the_serialised_form():
    """A type a consumer cannot read is not a type."""
    for r in _RESULTS:
        d = r.as_dict()
        assert "blocker" in d and "blocker_is_closable" in d
        if not r.bookable:
            assert d["blocker"], r.quantity


def test_the_blockers_discriminate():
    """Anti-vacuity: one bucket renamed is not a classification."""
    kinds = {r.blocker for r in _RESULTS if r.blocker}
    assert len(kinds) >= 5


def test_some_blockers_are_permanent_and_some_are_not():
    """If everything were closable the report would be describing a
    backlog; if nothing were, it would be describing a dead end."""
    closable = [r for r in _RESULTS if r.blocker and r.blocker.is_closable]
    permanent = [r for r in _RESULTS if r.blocker and not r.blocker.is_closable]
    assert closable and permanent


# ── the specific reclassifications ────────────────────────────────────────

def test_reproductive_value_is_a_separate_arm_not_a_missing_input():
    """THE MOST MISLEADING ONE. It reads as a failure when it is the design
    working: the value is reported in full under another beneficiary, and
    adding it to the personal medical total would be a category error."""
    repro = [r for r in _RESULTS if r.beneficiary == "prospective_child"]
    assert repro
    for r in repro:
        assert r.blocker is QualificationBlocker.SEPARATE_BENEFICIARY_ARM
        assert r.blocker.is_closable is False


def test_replacement_testing_has_no_health_effect_by_construction():
    """A fee-schedule price against a callset cost. There is no clinical
    outcome in a price comparison, so this is NOT_MODELLED rather than a
    measurement somebody failed to take."""
    price = [r for r in _RESULTS
             if r.blocker is QualificationBlocker.PRICE_SUBSTITUTION_ONLY]
    assert price
    assert all(not r.blocker.is_closable for r in price)


def test_a_comparator_gap_is_not_a_data_gap():
    """No measurement closes it; only a modeled arm does. Filing it as a
    missing datum would send someone to collect something that would not
    help."""
    b = QualificationBlocker.NO_USUAL_CARE_COMPARATOR
    assert b.is_closable is True
    assert b.is_a_data_gap is False


def test_an_inherited_blocker_is_distinguishable_from_an_independent_one():
    """Three quantities unresolved by one comparator gap is one problem,
    not three. Counting them equally overstates how much is broken."""
    inherited = [r for r in _RESULTS
                 if r.blocker is QualificationBlocker.INHERITED_FROM_COMPONENT]
    assert inherited


def test_the_voi_block_reports_a_different_quantity_entirely():
    """It says which POPULATION a number describes, not how defensible it
    is. Neither a data gap nor a model gap -- it answers another question,
    and no comparator is missing because it has none."""
    voi = [r for r in _RESULTS if r.quantity == "VOI"]
    assert voi
    assert voi[0].blocker is (
        QualificationBlocker.ANALYSIS_BASIS_NOT_QUALIFICATION)
    assert voi[0].blocker.is_closable is False


# ── the classifier itself ─────────────────────────────────────────────────

def test_an_unrecognised_reason_returns_none_rather_than_a_guess():
    assert classify("something no rule has ever seen") is None
    assert classify("") is None


def test_a_structural_blocker_beats_a_parameter_blocker():
    """Sourcing a parameter leaves the structure exactly as it was."""
    assert classify(
        "reproductive value accrues to a different beneficiary and the "
        "parameter is unsourced") is QualificationBlocker.SEPARATE_BENEFICIARY_ARM


def test_a_bookable_result_has_no_blocker():
    """A blocker on a booked number would be a contradiction in the data."""
    for r in _RESULTS:
        if r.bookable:
            assert r.blocker is None


# ── the phantom key ───────────────────────────────────────────────────────

def test_the_life_years_key_is_read_from_where_it_is_written():
    """A CONVERTER DEFECT WEARING A REFUSAL'S CLOTHES.

    `from_pooled_economics` read `cea["incremental_life_years"]`. That key
    does not exist: CEAResult.to_dict emits strategy, incremental_cost,
    incremental_qaly, icer, icer_note, inmb, wtp and verdict. The value was
    None in every production run, and the reason attached to it blamed an
    empty survival registry -- separately true, and not why it was absent.

    It survived because every fixture around this converter INJECTED the
    key by hand, including one in this file. Six call sites fed a
    synthetic key the real producer cannot emit, so the mismatch was green
    everywhere it was checked.
    """
    import inspect
    import re

    from econ.engine import CEAResult
    keys = set(re.findall(r'"([a-z_]+)"\s*:',
                          inspect.getsource(CEAResult.to_dict)))
    assert "incremental_life_years" not in keys, (
        "the producer now emits this key; the converter should read it "
        "from cea again and this test should be revisited")


def test_no_fixture_injects_the_phantom_key():
    """The thing that hid it. If a future fixture reintroduces the key,
    tests around this converter go green on something production cannot
    produce."""
    import pathlib
    root = pathlib.Path(__file__).resolve().parents[2]
    offenders = []
    for f in list((root / "tests/unit").glob("*.py")) + [
            root / "tools/release/personal_readiness.py"]:
        text = f.read_text()
        for m in re.finditer(r'"incremental_life_years"\s*:', text):
            seg = text[max(0, m.start() - 400):m.start()]
            if '"cea"' in seg and '"markov"' not in seg:
                offenders.append(f.name)
    assert not offenders, (
        f"phantom incremental_life_years inside a cea dict: {set(offenders)}")


def test_life_years_surface_from_the_markov_arm():
    """The quantity exists one dict away and arrives unbookable, which is
    the honest state rather than a silent None."""
    from econ.qualified_surface import from_pooled_economics
    r = from_pooled_economics({
        "pooled_economics": {"available": True, "cea": {"inmb": -1.0, "incremental_qaly": 0.1,
                                     "incremental_cost": 1.0}},
        "markov": {"incremental_life_years": 0.3218,
                   "life_years_evidence_qualified": False}})
    ly = next(x for x in r if x.quantity == "ΔLY")
    assert ly.value == pytest.approx(0.3218)
    assert ly.bookable is False
    assert "life_years_evidence_qualified=false" in (ly.reason or "")


def test_life_years_absent_says_the_producer_has_no_such_field():
    from econ.qualified_surface import from_pooled_economics
    r = from_pooled_economics({"pooled_economics": {"available": True, "cea": {
        "inmb": -1.0, "incremental_qaly": 0.1, "incremental_cost": 1.0}}})
    ly = next(x for x in r if x.quantity == "ΔLY")
    assert ly.value is None
    assert "carries no such field" in (ly.reason or "")
