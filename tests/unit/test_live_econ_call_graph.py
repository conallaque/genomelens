# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The gates are on the path the user's report actually takes.

§9's rule: do not infer from imports. `pipeline.py` importing a function
proves nothing about whether the guard inside it runs, and the previous
tranche learned this the expensive way — four deduplication sites were
guarded, and all four turned out to be unreachable from `pipeline.py`.

So these tests exercise the two functions `pipeline.py` actually calls,
with the argument shapes it actually passes, and assert the guards fire.
"""
from __future__ import annotations

import pathlib
import re

import pytest

from econ import health_economics as he
from tools.dev.pipeline_source import run_source

_PIPELINE = run_source()


# ── the callers are real ─────────────────────────────────────────────────

def test_pipeline_calls_both_economics_entry_points() -> None:
    """Located by call site, not by import."""
    for fn in ("analyze_health_economics(", "analyze_personal_economics("):
        calls = [i + 1 for i, line in enumerate(_PIPELINE.splitlines())
                 if fn in line and not line.strip().startswith(("#", "from",
                                                                "import"))]
        assert calls, f"{fn} is never called in the pipeline"


def test_the_report_path_is_the_one_being_guarded() -> None:
    """`analyze_health_economics` feeds `economics_result`, which
    `analyze_personal_economics` then consumes — the chain the report
    renders from."""
    assert "economics_result = analyze_health_economics(" in _PIPELINE
    assert re.search(r"analyze_personal_economics\(\s*\n\s*economics_result=",
                     _PIPELINE)


# ── the identity contract is live on that path ───────────────────────────

def test_identity_stamping_fires_on_the_live_entry_point() -> None:
    res = he.analyze_health_economics(
        findings={"pgx_summary": {
            "CYP2C19": {"phenotype": "Poor Metabolizer"},
            "SLCO1B1": {"phenotype": "Poor Metabolizer"}}},
        snps_df=None)
    rows = res["findings_with_economics"]
    assert rows and all(r.get("identity_state") for r in rows)
    # both genes now resolve to a declared id; the counts moved from 1/1 to
    # 2/0 when SLCO1B1 was promoted, which is the promotion working
    assert res["n_canonical_identity"] == 2
    assert res["n_dedup_display_fallbacks"] == 0


def test_no_live_row_reaches_the_payload_without_an_identity_state() -> None:
    """The invariant a downstream consumer depends on."""
    res = he.analyze_health_economics(
        findings={"pgx_summary": {"CYP2C19": {"phenotype":
                                              "Poor Metabolizer"},
                                  "TPMT": {"phenotype": "Poor Metabolizer"},
                                  "SLCO1B1": {"phenotype":
                                              "Poor Metabolizer"}}},
        snps_df=None)
    unstamped = [r.get("finding") for r in res["findings_with_economics"]
                 if not r.get("identity_state")]
    assert unstamped == []


# ── the PREVENT gate is live on that path ────────────────────────────────

def test_the_prevent_gate_fires_through_the_live_entry_point() -> None:
    """Called the way `pipeline.py` calls it: `economics_result` plus
    `bloodwork_result`."""
    upstream = he.analyze_health_economics(
        findings={"pgx_summary": {"CYP2C19": {"phenotype":
                                              "Poor Metabolizer"}}},
        snps_df=None)
    econ = he.analyze_personal_economics(
        economics_result=upstream,
        bloodwork_result={"clinical": {"advanced": {
            "indices": [{"id": "prevent_ascvd", "value": 12.4}],
            "biological_age": {"accel": 2.0,
                               "inputs": {"glucose": 108}}}, "flags": []}})
    assert not any(i["category"] == "Cardiovascular"
                   for i in econ["items"]), "monetization must be withheld"
    cv = next(i for i in econ["not_monetized"]
              if i["category"] == "Cardiovascular")
    assert cv["evidence_state"] == he.PREVENT_EVIDENCE_STATE
    assert "12.4%" in cv["finding"], "the risk itself still reaches the user"


def test_a_high_prevent_risk_is_still_not_monetized() -> None:
    """The 7.5% cut used to raise the confidence label. A higher risk must
    not now buy its way back into the booked total."""
    econ = he.analyze_personal_economics(
        bloodwork_result={"clinical": {"advanced": {
            "indices": [{"id": "prevent_ascvd", "value": 34.0}]},
            "flags": []}})
    assert not any(i["category"] == "Cardiovascular" for i in econ["items"])


# ── provenance is live ───────────────────────────────────────────────────

def test_the_payload_carries_the_identity_contract_note() -> None:
    res = he.analyze_health_economics(findings={}, snps_df=None)
    assert "identity_contract_note" in res
    assert "LEGACY_UNQUALIFIED" in res["identity_contract_note"]


def test_the_dedup_note_is_carried_too() -> None:
    res = he.analyze_health_economics(findings={}, snps_df=None)
    assert "not an identity" in res["dedup_note"]


# ── the decision layer knows who the run is about ────────────────────────
# §9 again: `analyze_value_of_information` has ACCEPTED a `person` since it
# was written, and for just as long `pipeline.py` never passed one. Every
# assertion about the decision layer's person-dependent behavior therefore
# passed on synthetic input while the live report resolved against `{}`.
# These tests are on the call site, then on the function with the shape the
# call site actually builds.

def test_the_pipeline_passes_a_person_to_the_decision_layer() -> None:
    """Located by call site. An import proves nothing here: the parameter
    existed and defaulted to None for the entire time the bug was live."""
    assert re.search(r"analyze_value_of_information\((?:[^()]|\([^()]*\))*"
                     r"person=_person", _PIPELINE), \
        "analyze_value_of_information is called without person="


def test_the_person_is_built_from_a_measured_input_not_an_assumption() -> None:
    """Sex comes from QC's measured inference. A literal default would put an
    invented person in the report."""
    assert re.search(r'"sex":\s*\(qc_result or \{\}\)\.get\("inferred_sex"\)',
                     _PIPELINE)


def test_ferritin_is_not_threaded_into_the_induction_course() -> None:
    """A GUARD ON A DELIBERATE OMISSION, so it is not "fixed" by someone who
    sees bloodwork carrying a ferritin and the parameter going unused.

    `induction_course` reads Mousavi 2015, whose cohort is C282Y homozygotes
    being depleted to SF < 50 ug/L -- both of its strata presume a loaded
    patient mid-course. A routine ferritin inside the reference range is a
    different population, and nothing in `induction_course` gates on
    loading, so feeding it one would divide the ceiling by a course that
    person has no reason to run.
    """
    assert '"ferritin"' not in _PIPELINE.split("_person = {")[1][:400]


def test_the_live_shape_puts_the_hfe_ceiling_on_the_page() -> None:
    """The function, with the dict the pipeline builds. Asserted on rendered
    HTML rather than on the payload, because the payload carried this figure
    correctly for a while before any renderer showed it."""
    from econ.value_of_information import _decision_analysis
    from report.renderers import build_voi_html

    da = _decision_analysis({"sex": "male"})
    html = build_voi_html({"available": True, "decision_analysis": da})
    assert "$20,246.04" in html
    # No per-session split, because no ferritin is threaded. The ceiling
    # total stands on Allen 2008 alone and needs no course length.
    assert "per session" not in html


def test_an_undeterminable_sex_blocks_rather_than_guesses() -> None:
    """QC's third state is a SENTENCE, not "male"/"female" -- an
    autosomal-only input cannot speak to sex. It must reach the ceiling as
    unknown and block it: pooling Allen 2008's 28.4% and 1.2% would describe
    nobody, and silently reading it as female understates a man's risk
    24-fold."""
    from core.qc import SEX_NOT_DETERMINABLE
    from econ.value_of_information import _decision_analysis

    da = _decision_analysis({"sex": SEX_NOT_DETERMINABLE, "ferritin": None})
    hfe = next(d for d in da["decisions"]
               if d["decision_id"] == "hfe:iron_management")
    assert hfe["cost_ceiling"]["amount"] is None
    assert "sex is unknown" in hfe["cost_ceiling"]["unavailable_reason"]

