# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The economic coverage ledger: a funnel that keeps routing apart from coverage.

`econ/audit/coverage_ledger.py` exists because a routing number (how many
findings reached the economics module) was quoted as economic coverage. These
tests hold the rules it states: stages are a fixed, ordered vocabulary; each
stage is a subset of the one before it, so an inversion is reported; and the
routing rate is never the coverage figure. Synthetic counts only, plus the
module's own recorded run 03.
"""
from __future__ import annotations

import pytest

from econ.audit.coverage_ledger import STAGES, TERMINALS, EconomicCoverageLedger, run03_measured


def _ledger(**counts: int) -> EconomicCoverageLedger:
    led = EconomicCoverageLedger()
    for stage, n in counts.items():
        led.set(stage, n)
    return led


# ── the vocabulary is closed ───────────────────────────────────────────────

def test_an_unknown_stage_or_terminal_is_refused_rather_than_recorded() -> None:
    led = EconomicCoverageLedger()
    with pytest.raises(KeyError):
        led.set("economic_coverage", 34)
    with pytest.raises(KeyError):
        led.set_terminal("dropped", 3)
    assert led.counts == {} and led.terminals == {}


def test_every_stage_and_terminal_of_the_vocabulary_can_be_recorded() -> None:
    led = EconomicCoverageLedger()
    for i, (stage, _description) in enumerate(STAGES):
        led.set(stage, len(STAGES) - i)
    for kind in TERMINALS:
        led.set_terminal(kind, 1)
    assert set(led.counts) == {s for s, _ in STAGES}
    assert set(led.terminals) == set(TERMINALS)
    assert led.violations() == [], "a strictly shrinking funnel has no inversion"


# ── each stage is a subset of the one before it ────────────────────────────

def test_a_stage_larger_than_the_stage_before_it_is_a_violation() -> None:
    led = _ledger(findings_considered=100, routed_to_economics=10,
                  pathways_identified=12, fully_valued=0)
    (violation,) = led.violations()
    assert "pathways_identified=12" in violation
    assert "routed_to_economics=10" in violation
    assert any(violation in line for line in led.render().splitlines()
               if line.strip().startswith("VIOLATION"))
    assert led.describe()["violations"] == [violation]


def test_an_unset_stage_is_skipped_rather_than_read_as_zero() -> None:
    """A stage nobody measured is not a zero: the next measured stage is
    compared with the last measured one, and the gap itself is no inversion."""
    led = _ledger(findings_considered=100, pathways_identified=50, with_qaly=40)
    assert led.violations() == []
    led.set("with_cost_model", 45)
    (violation,) = led.violations()
    assert "with_cost_model=45 exceeds with_qaly=40" in violation


def test_an_equal_count_is_not_an_inversion() -> None:
    led = _ledger(findings_considered=34, routed_to_economics=34,
                  pathways_identified=34)
    assert led.violations() == []


# ── the routing rate is not coverage ───────────────────────────────────────

def test_routing_rate_and_true_coverage_are_separate_figures() -> None:
    led = _ledger(findings_considered=200, routed_to_economics=50,
                  pathways_identified=40, fully_valued=4)
    assert led.routing_rate == pytest.approx(0.25)
    assert led.true_coverage == pytest.approx(0.02)
    d = led.describe()
    assert d["routing_rate"] == pytest.approx(0.25)
    assert d["true_coverage"] == pytest.approx(0.02)
    assert "ROUTING rate, not economic coverage" in d["caveat"]
    rate_line = next(line for line in led.render().splitlines()
                     if "routing rate" in line)
    assert "25.0%" in rate_line and "NOT coverage" in rate_line


def test_without_a_findings_count_neither_rate_exists() -> None:
    for led in (EconomicCoverageLedger(), _ledger(findings_considered=0)):
        assert led.routing_rate is None
        assert led.true_coverage is None
        text = led.render()
        assert "routing rate   —" in text and "TRUE COVERAGE  —" in text


def test_a_partly_filled_ledger_reports_unknown_rates_instead_of_failing() -> None:
    """An unset stage is unknown, not zero: with findings_considered set and
    routed_to_economics or fully_valued unset, each rate is None and prints
    as a dash."""
    led = _ledger(findings_considered=358)
    assert led.routing_rate is None
    assert led.true_coverage is None
    assert "TRUE COVERAGE  —" in led.render()
    assert "routing rate   —" in led.render()
    assert led.describe()["true_coverage"] is None
    routed_only = _ledger(findings_considered=358, routed_to_economics=34)
    assert routed_only.routing_rate == pytest.approx(34 / 358)
    assert routed_only.true_coverage is None, "an unmeasured fully_valued is not 0%"


# ── run 03, scored against the stricter definition ─────────────────────────

def test_run03_reached_economics_for_a_tenth_of_findings_and_valued_none() -> None:
    """The finding the module records: 34 of 358 findings were routed (the
    figure once quoted as 9.5% coverage) and none was fully valued."""
    led = run03_measured()
    assert led.counts["findings_considered"] == 358
    assert led.routing_rate == pytest.approx(34 / 358)
    assert led.true_coverage == 0.0
    assert led.counts["with_comparator"] == 0, "no usual-care counterfactual"
    text = led.render()
    assert "routing rate   9.5%" in text
    assert "TRUE COVERAGE  0.0%" in text


@pytest.mark.xfail(strict=True, raises=AssertionError, reason=(
    "kept on purpose: the record shows a run that broke the funnel, not a "
    "wrong funnel. STAGES is cumulative (each stage a subset of the one "
    "before, which violations() enforces, and a defensible genomic NMB needs "
    "every stage). Run 03's record counts with_qaly=8 and with_cost_model=8 "
    "as attributes of the 34 routed records, whatever their comparator: that "
    "run produced QALY and cost figures with no clinical state, decision, "
    "usual-care comparator (with_comparator=0) or life-years "
    "(with_life_years=0). The record is historical and is not edited, so "
    "violations() reports the two inversions; read cumulatively, every stage "
    "from with_clinical_state down is 0 and true coverage stays 0%"))
def test_the_run03_record_is_a_valid_funnel_under_its_own_definition() -> None:
    assert run03_measured().violations() == []
