# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""POOLED_INTERNALS_READ_ZERO_WITHOUT_A_POOL (audit close-out 2026-10-21).

`corrections.*` (naive, pooled, efficacy cost averted and the adherence steps)
and `testing_decision.observed_wgs_only_value` were 0.0 in the payload when no
finding entered the pool, which a machine reader takes for "nothing to
correct", a measured zero. The reference case and the uncertainty block already
carry None. Now so do the corrections; the observed sequencing-only value is
None where findings are present and none is priced, and stays a real 0.0 only
where no sequencing-only finding exists. Synthetic inputs only.
"""
from __future__ import annotations

import json

import pytest

from report.payload import Corrections, build_report_payload, payload_to_json

POOL_FIELDS = ("naive_cost_averted", "pooled_cost_averted",
               "duplicate_signal_removed", "duplicate_signal_pct",
               "efficacy_cost_averted", "condition_pooling_removed",
               "effectiveness_cost_averted", "adherence_reduction",
               "adherence_qaly_reduction", "adherence_pct_of_benefit_lost")


@pytest.fixture(scope="module")
def no_pool():
    from tools.econ_reference_scenario import build
    return build()["payload"]


@pytest.fixture(scope="module")
def pool():
    from tools.econ_reference_scenario import build
    return build(pooled_gene="BRCA1")["payload"]


def test_without_a_pool_every_pooled_correction_is_none(no_pool):
    assert no_pool.reference_case.available is False
    c = no_pool.corrections
    for f in POOL_FIELDS:
        assert getattr(c, f) is None, f
    assert c.explanation and "pooled" in c.explanation       # the pool's reason


def test_the_method_constants_beside_them_are_not_pool_results(no_pool):
    """The marginal-cost share and the midpoint discount factor are method
    parameters; they stand without a pool and are not blanked."""
    c = no_pool.corrections
    assert c.marginal_cost_fraction == pytest.approx(0.6)
    assert c.midpoint_discount_factor == pytest.approx(0.8626)


def test_the_machine_readable_form_says_null(no_pool):
    d = json.loads(payload_to_json(no_pool))["corrections"]
    assert all(d[f] is None for f in POOL_FIELDS)


def test_with_a_pool_the_figures_are_unchanged(pool):
    """Audit trail, before -> after on the BRCA1 pooled fixture: identical."""
    assert pool.reference_case.available is True
    c = pool.corrections
    # D-039: the breast/ovarian cost of illness is restated from its source's 2019 price year (x1.18891): 2,000 / 1,300 / 700
    # became 2,377 / 1,545 / 832; the shares are unchanged.
    # A18 (2026-11-24): BRCA1's penetrance is now read from the per-gene table (the chosen estimate, 0.83 to age 80 on a
    # genotype-first basis, Gabai-Kapara 2014) in place of the unsupported x0.4 shrink, so the same amounts scale together by x2.40
    # (2,377 -> 5,702; 1,545 -> 3,706; 832 -> 1,996). The shares are still 35%: the pool's arithmetic did not change, only the
    # penetrance it was given, and this audit trail pins exactly that.
    assert (c.naive_cost_averted, c.pooled_cost_averted,
            c.duplicate_signal_removed, c.duplicate_signal_pct) == (
        5702.0, 3706.0, 1996.0, 35.0)
    assert (c.efficacy_cost_averted, c.condition_pooling_removed,
            c.effectiveness_cost_averted, c.adherence_reduction) == (
        5702.0, 0.0, 3706.0, 1996.0)
    assert c.adherence_qaly_reduction == pytest.approx(0.0466)
    assert c.adherence_pct_of_benefit_lost == 35.0


def test_a_hand_built_instance_keeps_its_zero_default():
    c = Corrections()
    assert c.naive_cost_averted == 0.0 and c.explanation == ""


# ── the observed sequencing-only value ────────────────────────────────────────

def _payload(n, value):
    voi = {"pooled_economics": {"available": True, "wgs_decision": {
        "n_wgs_only_findings": n, "retrospective_value": value}}}
    return build_report_payload({}, voi, {}, {})


def test_findings_present_and_none_priced_is_not_a_zero():
    t = _payload(4, 0).testing_decision
    assert t.observed_wgs_only_findings == 4
    assert t.observed_wgs_only_value is None


def test_no_sequencing_only_finding_is_a_real_zero():
    t = _payload(0, 0).testing_decision
    assert t.observed_wgs_only_findings == 0 and t.observed_wgs_only_value == 0.0


def test_a_priced_value_is_carried_unchanged():
    t = _payload(4, 6340.4).testing_decision
    assert t.observed_wgs_only_value == pytest.approx(6340.4)


def test_the_readers_survive_none():
    from report import findings_first as ff
    from report.validate import Severity, _check_wgs_separation
    p = _payload(4, 0)
    assert ff._observed_contribution(p.testing_decision) == "not valued"
    assert ff._observed_contribution(_payload(0, 0).testing_decision) == "$0"
    errors = [f for f in _check_wgs_separation(p) if f.severity == Severity.ERROR
              and "observed_wgs_only_value" in f.field]
    assert errors == []


def test_the_validator_still_catches_a_contaminated_value():
    """Not vacuous: a value with no sequencing-only finding is still an error."""
    from report.validate import Severity, _check_wgs_separation
    p = _payload(0, 0)
    p.testing_decision.observed_wgs_only_value = 491.0
    errors = [f for f in _check_wgs_separation(p) if f.severity == Severity.ERROR]
    assert errors
