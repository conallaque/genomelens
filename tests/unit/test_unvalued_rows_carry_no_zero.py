# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""ZERO_WRITTEN_FOR_UNVALUED_ROWS: a refused row carries no value, not a zero.

The registry loop in `analyze_health_economics` used to write `outcome_value = 0`
and `qaly_gain = 0.0` over every value it refused, at eight sites. A 0 claims a
modeled zero; the state of those rows is "not valued" (`EconStatus`: every
non-modeled state is distinct from zero). Every published surface already reads
the canonical refusal, so no printed figure moved, but the row itself, which
feeds the JSON and the payload, said "worth nothing".

Now the loop withholds the value (None) at seven sites and keeps a zero only
where the row types its own: `guideline-no-change` ("valued at no change in care
($0)"), a ZERO_DECISION_DELTA row (the genotype does not change care) and a
MEASURED_NULL effect (a trial found none), the `LEGITIMATE_ZERO` states of
`econ/monetization_state.py`.

One consumer needed a guard: `value_of_information._collect` reads a missing
`qaly_gain` as the 0.5 fallback, and `hypothetical_terms` re-runs a refused row
without its refusal, so the 0.5 would have reached the hypothetical tier as an
input nobody sourced.

Synthetic inputs only.
"""
from __future__ import annotations

import pandas as pd
import pytest

import econ.health_economics as he
from econ.pathway import EconStatus, economic_refusal
from econ.value_of_information import _collect, analyze_value_of_information

PM = {"phenotype": "Poor Metabolizer", "confidence": "high"}


def _row(finding, source, *, outcome=5000.0, qaly=0.4, gene="", **kw):
    return he._econ_record(finding, "benefit", 100.0, outcome, "moderate",
                           source=source, prevalence=0.1, qaly_gain=qaly,
                           kind="coi", gene=gene, **kw)


def _planted():
    """One row per refusal branch of the registry loop, as an extractor emits it."""
    eligibility = _row("Carrier row", "Carrier Screening", outcome=None,
                       qaly=None)
    eligibility.update(econ_status=EconStatus.ECON_NOT_ACTIONABLE.value,
                       econ_eligible=False)
    zero_delta = _row("Policy row with a typed zero", "Wellness",
                      not_valued_reason="Valued at zero: the genotype does not "
                                        "change care.")
    zero_delta["decision_state"] = "ZERO_DECISION_DELTA"
    return {
        "hypothetical": _row("OPRM1 panel row", "Addiction Genetics"),
        "source-genre-mismatch": _row(
            "Mismatch row", "Wellness",
            src="SOURCE-GENRE MISMATCH: a narrative review"),
        "guideline-no-change": _row("DRD2 row", "Neurochemistry", gene="DRD2"),
        "signal-only": _row("LRRK2 signal", "Neurochemistry"),
        "eligibility-refused": eligibility,
        "not-valued-by-policy": _row("Policy row", "Wellness",
                                     not_valued_reason="not valued by policy"),
        "no-declared-anchor": _row("Anchorless row", "Carrier Screening",
                                   declared_coi_key=None),
        "typed-zero-policy": zero_delta,
    }


@pytest.fixture(scope="module")
def planted_run():
    rows = _planted()
    orig = he._wellness_findings
    he._wellness_findings = lambda _r: list(rows.values())
    try:
        res = he.analyze_health_economics({}, pd.DataFrame())
    finally:
        he._wellness_findings = orig
    by = {r["finding"]: r for r in res["findings_with_economics"]}
    return res, {k: by[v["finding"]] for k, v in rows.items()}


WITHHELD = ("hypothetical", "source-genre-mismatch", "signal-only",
            "eligibility-refused", "not-valued-by-policy", "no-declared-anchor")


@pytest.mark.parametrize("branch", WITHHELD)
def test_a_refused_row_carries_no_value_and_says_why(planted_run, branch):
    row = planted_run[1][branch]
    assert row["registry_basis"] == branch
    assert row["outcome_value"] is None and row["qaly_gain"] is None
    assert row["roi"] is None and row["npv_3year"] is None
    assert economic_refusal(row)


@pytest.mark.parametrize("branch", ("source-genre-mismatch", "signal-only",
                                    "not-valued-by-policy",
                                    "no-declared-anchor"))
def test_the_withheld_figure_is_still_kept_beside_it(planted_run, branch):
    """Withheld is not erased: the branches that recorded a curated figure still do."""
    row = planted_run[1][branch]
    assert row["curated_outcome_value"] == 5000.0
    assert row["curated_qaly_gain"] == 0.4


def test_a_carrier_row_a_producer_emitted_without_a_value_stays_without_one(planted_run):
    """The eligibility branch coerced a producer's None to 0."""
    row = planted_run[1]["eligibility-refused"]
    assert _planted()["eligibility-refused"]["outcome_value"] is None
    assert row["outcome_value"] is None


def test_the_guideline_no_change_zero_is_kept_because_it_is_a_decision(planted_run):
    row = planted_run[1]["guideline-no-change"]
    assert row["registry_basis"] == "guideline-no-change"
    assert row["outcome_value"] == 0 and row["qaly_gain"] == 0.0


def test_a_typed_zero_decision_delta_keeps_its_zero(planted_run):
    row = planted_run[1]["typed-zero-policy"]
    assert row["registry_basis"] == "not-valued-by-policy"
    assert row["outcome_value"] == 0 and row["qaly_gain"] == 0.0


def test_the_real_pgx_rows_split_on_what_the_refutation_says():
    """CYP3A5 is a MEASURED NULL (a trial found no effect, and a non-expresser
    is the dosing label): a measured zero. CYP2D6's registered value denotes no
    single effect (ESTIMAND_INVALID): not a zero, a withheld value."""
    res = he.analyze_health_economics(
        {"pgx_summary": {"CYP3A5": PM, "CYP2D6": PM}}, None)
    by: dict = {}
    for r in res["findings_with_economics"]:
        by.setdefault(r["gene"], r)       # a gene's first row is the decision `PGX_ECONOMICS` holds; CYP2D6 has a second (lane B, B17), checked below
    assert by["CYP3A5"]["registry_basis"] == by["CYP2D6"]["registry_basis"] \
        == "cea-refuted"
    assert by["CYP3A5"]["outcome_value"] == 0 and by["CYP3A5"]["qaly_gain"] == 0.0
    assert by["CYP2D6"]["outcome_value"] is None
    assert by["CYP2D6"]["qaly_gain"] is None
    assert by["CYP2D6"]["curated_outcome_value"] > 0
    # the second CYP2D6 decision has no sourced tree: reported unvalued (a data gap), never a zero
    (tricyclic,) = [r for r in res["findings_with_economics"] if r["gene"] == "CYP2D6" and "tricyclic" in r["finding"]]
    assert tricyclic["registry_basis"] == "actionable-unvalued"
    assert tricyclic["outcome_value"] is None and tricyclic["qaly_gain"] is None


@pytest.mark.parametrize("phenotype", ["Intermediate Metabolizer",
                                       "Rapid Metabolizer"])
def test_a_measured_null_keeps_its_zero_on_its_own_not_only_as_a_zero_delta(phenotype):
    """The case that isolates the MEASURED_NULL clause. A CYP3A5 EXPRESSER is not
    a typed ZERO_DECISION_DELTA (only the non-expresser is), so the zero it keeps
    comes from the measured null alone. Kept at 0 because that is what the row
    carried before and `econ/monetization_state` names DEMONSTRATED_NULL a
    legitimate zero; `econ/qualified_surface` publishes None for the same row
    ("withheld is not zero"). Which of the two is right is the project's call
    (register note, entry 5); this pins the current choice so changing it is
    deliberate."""
    res = he.analyze_health_economics(
        {"pgx_summary": {"CYP3A5": {"phenotype": phenotype,
                                    "confidence": "high"}}}, None)
    (row,) = res["findings_with_economics"]
    assert row["registry_basis"] == "cea-refuted"
    assert row["cea_effect_status"] == "MEASURED_NULL"
    assert row.get("decision_state") is None
    assert row["outcome_value"] == 0 and row["qaly_gain"] == 0.0
    assert row["curated_outcome_value"] > 0


def test_a_zero_decision_delta_pgx_row_keeps_its_zero():
    res = he.analyze_health_economics(
        {"pgx_summary": {"CYP2C19": {"phenotype": "Rapid Metabolizer",
                                     "confidence": "high"}}}, None)
    (row,) = [r for r in res["findings_with_economics"]
              if r["gene"] == "CYP2C19"]
    assert row["decision_state"] == "ZERO_DECISION_DELTA"
    assert row["outcome_value"] == 0 and row["qaly_gain"] == 0.0


def test_no_refused_row_states_a_zero_unless_it_types_its_zero(planted_run):
    """The invariant, over every row the run produced."""
    for r in planted_run[0]["findings_with_economics"]:
        if not economic_refusal(r):
            continue
        typed = (r.get("decision_state") == "ZERO_DECISION_DELTA"
                 or r.get("cea_effect_status") == "MEASURED_NULL"
                 or r.get("registry_basis") == "guideline-no-change")
        if not typed:
            assert r["outcome_value"] is None and r["qaly_gain"] is None, \
                (r["finding"], r["registry_basis"])


# ── nothing else moves ──────────────────────────────────────────────────

def test_adding_the_refused_rows_changes_no_total(planted_run):
    """The refused rows contribute exactly nothing to any cohort or clinic figure."""
    res = planted_run[0]
    orig = he._wellness_findings
    he._wellness_findings = lambda _r: []
    try:
        base = he.analyze_health_economics({}, pd.DataFrame())
    finally:
        he._wellness_findings = orig
    for block in ("payer_impact", "clinic_dashboard"):
        for k in ("total_cost", "total_benefit", "total_qalys"):
            assert res[block].get(k) == base[block].get(k), (block, k)
    pe = he.analyze_personal_economics(res)
    assert pe["total_net"] == he.analyze_personal_economics(base)["total_net"]
    assert not pe["items"]


def test_a_row_without_a_value_reaches_every_consumer(planted_run):
    """None through the cohort, the personal ledger, VOI, the qualified surface
    and the page, none of which may raise or print a figure for it."""
    import re

    from econ.qualified_surface import collect
    from report.renderers import build_economics_html
    res = planted_run[0]
    he.analyze_personal_economics(res)
    voi = analyze_value_of_information(
        economics_result=res, person={"sex": "male", "age": 50},
        input_type="wgs", seed=1)
    d = collect(economics_result=res, voi_result=voi).as_dict()
    for r in d["results"]:
        if r["quantity"] in ("EXPECTED_COST_OFFSET", "NPV_BENEFIT_MINUS_SPEND") \
                and "Anchorless row" in str(r.get("source_finding")):
            assert r["value"] is None
    text = re.sub(r"<[^>]+>", " ", build_economics_html(res))
    i = text.index("Anchorless row")
    assert "not valued" in text[i:i + 400]


# ── the value-of-information guard ──────────────────────────────────────

def _inert_coi_pathways(res):
    out = []
    for r in res["findings_with_economics"]:
        for p in _collect({"findings_with_economics": [r]}, None, None):
            if p["kind"] == "coi" and p["econ_inert"]:
                out.append((r, p))
    return out


def test_a_refused_row_without_a_qaly_prices_at_zero_not_the_default(planted_run):
    pairs = _inert_coi_pathways(planted_run[0])
    assert pairs, "vacuous: no inert coi pathway reached the model"
    withheld = [(r, p) for r, p in pairs if r["qaly_gain"] is None]
    assert withheld, "vacuous: no refused row arrived without a qaly"
    for r, p in withheld:
        assert p["qaly"] == 0.0 and p["qaly_explicit"] is True, r["finding"]


def test_a_withheld_qaly_and_a_zero_qaly_build_the_same_pathway(planted_run):
    """What the guard preserves: every pathway, and so every hypothetical-tier
    figure `hypothetical_terms` derives from it, is what the zero produced."""
    for r, p in _inert_coi_pathways(planted_run[0]):
        if r["qaly_gain"] is not None:
            continue
        again = _collect({"findings_with_economics": [dict(r, qaly_gain=0.0)]},
                         None, None)
        assert again == [p], r["finding"]


def test_a_live_row_without_a_qaly_still_reads_the_documented_fallback():
    """Unchanged: only a REFUSED row is exempt from the 0.5 fallback."""
    live = he._econ_record("Live row", "benefit", 100.0, 5000.0, "moderate",
                           source="Carrier Screening", prevalence=0.1,
                           qaly_gain=None, kind="coi",
                           declared_coi_key="CAD")
    live["registry_basis"] = "curated"
    out = _collect({"findings_with_economics": [live]}, None, None)
    assert out and out[0]["qaly"] == 0.5 and out[0]["qaly_explicit"] is False
