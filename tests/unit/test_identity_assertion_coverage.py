# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Report what share of booked value rests on an unasserted identity.

WHY A COUNT RATHER THAN A REFUSAL. The production reachability audit found
that of twenty-one finding producers in `econ/health_economics.py`, exactly
one -- `_carrier_findings` -- constructs an `EconEligibility` and therefore
consults the identity gate. A traced `analyze.py` run calls
`EconEligibility.resolve` once.

Measured on a PGx/APOE-shaped profile, which is the shape the first traced
run actually produced: **100% of booked value -- $2,850 and 1.5035 QALYs --
came from rows carrying no `identity_status` field at all.**

Refusing those rows would zero essentially the whole output on a judgment
this engine cannot ground: a PGx phenotype's identity rests on the curated
rsID-to-star-allele mapping, which is real evidence even though no per-row
contract states it. So the gap is counted. A number can be argued with; an
unstated assumption cannot.

THREE STATES, NOT TWO. "declared and refused" and "never declared" are
different facts and only the second is an unstated assumption.
"""
from __future__ import annotations

import pandas as pd
import pytest

from econ import health_economics as he
from econ.pathway import economic_refusal, identity_permits_value


def _run(**kw):
    return he.analyze_health_economics(
        {"pgx_summary": {"CYP2C9": {"phenotype": "Poor Metabolizer (PM)",
                                    "confidence": "high"}},
         "apoe_genotype": "e3/e4"}, pd.DataFrame(), **kw)


def test_the_coverage_total_equals_what_the_rows_actually_book():
    """The bug this had first: computed where the result dict is built, it
    summed the curated figures the registry correction had not yet
    replaced -- $250,300 against rows booking $2,550. It is now assigned
    after every loop that rewrites a value."""
    res = _run()
    cov = res["identity_assertion_coverage"]
    booked = sum(float(f.get("outcome_value") or 0)
                 for f in res["findings_with_economics"])
    assert sum(cov["outcome_value"].values()) == pytest.approx(booked), (
        "the coverage figure does not describe the values actually booked")
    booked_q = sum(float(f.get("qaly_gain") or 0)
                   for f in res["findings_with_economics"])
    assert sum(cov["qaly_gain"].values()) == pytest.approx(booked_q, abs=1e-4)


def test_the_row_counts_reconcile():
    res = _run()
    cov = res["identity_assertion_coverage"]
    assert sum(cov["n_rows"].values()) == len(res["findings_with_economics"])


def test_a_pgx_apoe_profile_reports_its_value_as_unasserted():
    """The measured headline. If a producer starts declaring an identity
    this number moves without anyone editing a document -- which is the
    point of counting rather than writing it down."""
    cov = _run()["identity_assertion_coverage"]
    assert cov["n_rows"]["verified"] == 0
    assert cov["pct_value_unasserted"] == 100.0
    assert cov["outcome_value"]["unasserted"] > 0, (
        "vacuous: the fixture booked no value to attribute")


def test_the_three_states_are_distinguished():
    """`declared_other` must not be folded into `unasserted`: one is a
    refusal the engine made, the other is a question never asked."""
    rows = [
        {"finding": "a", "outcome_value": 100, "qaly_gain": 0.1,
         "identity_status": "identity_verified"},
        {"finding": "b", "outcome_value": 200, "qaly_gain": 0.2,
         "identity_status": "identity_conflict"},
        {"finding": "c", "outcome_value": 400, "qaly_gain": 0.4},
    ]
    cov = he._identity_assertion_coverage(rows)
    assert cov["n_rows"] == {"verified": 1, "declared_other": 1,
                             "unasserted": 1}
    assert cov["outcome_value"] == {"verified": 100.0,
                                    "declared_other": 200.0,
                                    "unasserted": 400.0}
    assert cov["pct_value_unasserted"] == pytest.approx(400 / 700 * 100, abs=0.1)


def test_a_non_numeric_value_does_not_crash_the_count():
    """Same shape as the lab value that aborted the clinical panel."""
    cov = he._identity_assertion_coverage(
        [{"finding": "x", "outcome_value": "n/a", "qaly_gain": None}])
    assert cov["n_rows"]["unasserted"] == 1


def test_empty_input_reports_zero_rather_than_dividing_by_zero():
    cov = he._identity_assertion_coverage([])
    assert cov["pct_value_unasserted"] == 0.0
    assert cov["pct_qaly_unasserted"] == 0.0


def test_the_note_states_why_the_gap_is_counted_not_closed():
    cov = _run()["identity_assertion_coverage"]
    assert "refus" in cov["note"].lower()
    assert "curated" in cov["note"].lower()


# ── the narrower fix that came with it ────────────────────────────────────
def test_the_canonical_predicate_now_reads_a_declared_identity():
    """`economic_refusal({"identity_status": "identity_conflict"})` returned
    None. The only reason that was not already a leak is that the one
    producer emitting `identity_status` also emits a non-modeled
    `econ_status`, which the predicate did catch."""
    assert economic_refusal({"identity_status": "identity_conflict"})
    assert economic_refusal({"identity_status": "typo_status"})
    assert economic_refusal({"identity_status": "identity_not_asserted"})


def test_a_verified_or_absent_identity_is_not_refused():
    """Absent must stay permitted, or this zeroes the whole output."""
    assert economic_refusal({"identity_status": "identity_verified"}) is None
    assert economic_refusal({"identity_status": ""}) is None
    assert economic_refusal({"finding": "no identity field"}) is None


def test_making_the_predicate_identity_aware_refused_nothing_live():
    """Measured before the change: 17 rows carried a non-permitted
    identity_status and 0 of them would newly refuse, because all already
    had a non-modeled econ_status. This pins that it was a free tightening
    rather than a repricing."""
    from risk.carrier import CARRIER_VARIANTS, analyze_carriers

    gt = {}
    for row in CARRIER_VARIANTS:
        alt = str(row["pathogenic_allele"])
        if len(alt) == 1:
            gt[row["rsid"]] = alt + "ACGT".replace(alt.upper(), "")[0]
    df = pd.DataFrame({"genotype": list(gt.values())}, index=list(gt.keys()))
    df.attrs["build"] = "grch38"
    res = he.analyze_health_economics(
        {}, df, carrier_result=analyze_carriers(df))
    rows = res["findings_with_economics"]
    declared_bad = [f for f in rows
                    if f.get("identity_status")
                    and not identity_permits_value(f["identity_status"])]
    assert declared_bad, "vacuous: no row declared a non-permitted identity"
    for f in declared_bad:
        assert not f.get("outcome_value"), (
            f"{f.get('finding')!r} books value on a non-permitted identity")
