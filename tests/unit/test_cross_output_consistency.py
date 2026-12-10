# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""HTML, JSON and the canonical model agree on every economic result.

Before this existed there was no invariant that could even be STATED. The
previous tranche's call-graph audit measured `report.html` never calling
`build_report_payload`: two economics stacks, one schema between them, and
the schema-less one had the PDF. Any statement about "the" economic result
was therefore ambiguous.

Now both artifacts read `econ.qualified_surface.collect()`. These tests
assert they cannot drift: same benefit ids, same values, same qualification,
same headline eligibility. Formatting may differ; identity and qualification
may not.
"""
from __future__ import annotations

import json

import pytest

from core.privacy_mode import ExecutionMode, set_active_mode
from econ import health_economics as he
from econ.economic_result import DISPLAY_LABEL
from econ.qualification.perspective import Perspective
from econ.qualified_surface import Surface, collect
from econ.result_qualification import ResultQualification as R

def _ident(bid):
    """Canonical identity as a migrated producer would author it."""
    from econ.double_counting import (AggregationRole, EconomicConstruct,
                                      EconomicIdentity)
    return EconomicIdentity(
        economic_pathway_id=bid,
        intervention_id=f"intervention_for::{bid}",
        clinical_outcome_id=f"outcome_for::{bid}",
        economic_construct=EconomicConstruct.NET_MONETARY_BENEFIT_QALY_BASED,
        aggregation_role=AggregationRole.PRIMARY, perspective=Perspective.HEALTHCARE_SECTOR)

from econ.double_counting import IdentitySource as _ISRC  # noqa: E402

PM = {"phenotype": "Poor Metabolizer"}
VOI = {"pooled_economics": {"available": True, "cea": {"inmb": -300.0,
                                    "incremental_qaly": 0.01,
                                    "incremental_cost": 350.0}}}
SUB = {"total_usd": 990.6, "basis": "CMS CLFS 2025"}
REPRO = {"display": {"reference_case_status": "not_defensible",
                     "qaly_evidence_tier": "exploratory"}}


@pytest.fixture(scope="module")
def econ():
    return he.analyze_health_economics(
        findings={"pgx_summary": {g: PM for g in he.PGX_ECONOMICS}},
        snps_df=None)


@pytest.fixture(scope="module")
def canonical(econ):
    q = collect(economics_result=econ, voi_result=VOI, substitution_econ=SUB,
                reproductive_econ=REPRO, personal_econ=econ)
    assert q.results, "the fixture must produce results"
    return q


# ── the canonical set covers every live surface ──────────────────────────

def test_all_six_live_surfaces_are_represented(canonical) -> None:
    assert set(canonical.surfaces_present) == {
        Surface.PGX_FINDINGS, Surface.POOLED_ECONOMICS,
        Surface.VALUE_OF_INFORMATION, Surface.REPLACEMENT_TESTING,
        Surface.REPRODUCTIVE, Surface.PREVENT_ECONOMICS}


def test_every_result_carries_the_mandated_fields(canonical) -> None:
    for r in canonical.results:
        d = r.as_dict()
        for k in ("benefit_id", "mechanism", "beneficiary", "arm", "value",
                  "unit", "qualification", "qualification_dimensions",
                  "blocked_by", "reasons", "provenance", "uncertainty",
                  "headline_eligible"):
            assert k in d, (r.quantity, k)


def test_no_result_is_evidence_qualified_on_weak_upstream(canonical) -> None:
    """§7: a non-null number must not launder weak upstream evidence."""
    for r in canonical.results:
        if r.qualification.status is R.EVIDENCE_QUALIFIED:
            dims = r.qualification_dimensions
            for d in ("comparator", "attribution", "health_effect",
                      "provenance"):
                assert dims[d] == R.EVIDENCE_QUALIFIED.value, (
                    f"{r.quantity} is evidence-qualified with {d}="
                    f"{dims[d]}")


# ── JSON and HTML read the same set ──────────────────────────────────────

def test_the_payload_carries_the_canonical_set(econ) -> None:
    from report.payload import build_report_payload
    p = build_report_payload(economics_result=econ, voi_result=VOI,
                             personal_econ=econ)
    assert p.qualified_economics, "payload has no qualified economics"
    assert p.qualified_economics["n_results"] > 0


def test_json_and_canonical_agree_on_identity_and_qualification(econ
                                                                 ) -> None:
    from report.payload import build_report_payload, payload_to_json
    p = build_report_payload(economics_result=econ, voi_result=VOI,
                             personal_econ=econ)
    from_json = json.loads(payload_to_json(p))["qualified_economics"]
    direct = collect(economics_result=econ, voi_result=VOI,
                     personal_econ=econ).as_dict()

    def key(rows):
        return sorted((r["quantity"], r["benefit_id"], r["value"],
                       r["qualification"], r["arm"], r["beneficiary"],
                       r["headline_eligible"]) for r in rows)

    assert key(from_json["results"]) == key(direct["results"])
    assert from_json["headline"] == direct["headline"]


def test_html_renders_every_canonical_result(canonical) -> None:
    from report.renderers import build_qualified_economics_html
    html = build_qualified_economics_html(canonical)
    for r in canonical.results:
        assert DISPLAY_LABEL[r.qualification.status] in html, r.quantity
        if r.benefit_id:
            assert r.benefit_id in html, r.benefit_id


def test_the_html_headline_matches_the_canonical_headline(canonical) -> None:
    from report.renderers import build_qualified_economics_html
    html = build_qualified_economics_html(canonical)
    total = canonical.bucket()["evidence_qualified_total"]
    # PARITY IS THE INVARIANT, NOT A PARTICULAR NUMBER. The canonical
    # headline is now `None` on this fixture because every PGx decision
    # it contains is adjudicated non-creditable -- so the assertion has
    # to cover the absent case too, or it would only ever have tested
    # the branch that happened to hold when it was written.
    if total is None:
        assert canonical.bucket()["headline_available"] is False
        assert "not available" in html.lower()
        assert "$0" not in html
    else:
        assert f"${total:,.0f}" in html


def test_the_renderer_computes_nothing(canonical) -> None:
    """§4: qualification attaches BEFORE rendering. The renderer must not be
    able to build a figure — it takes the canonical object and no producer."""
    import inspect
    from report.renderers import build_qualified_economics_html
    src = inspect.getsource(build_qualified_economics_html)
    for forbidden in ("analyze_health_economics", "substitution_value",
                      "value_carrier_findings", "run_markov", "sum(",
                      "PGX_ECONOMICS"):
        assert forbidden not in src, forbidden
    sig = inspect.signature(build_qualified_economics_html)
    assert list(sig.parameters) == ["qualified"], (
        "the renderer takes only the canonical set")


# ── personal mode suppresses the independent renderers ───────────────────

def _report(mode, econ):
    from report import renderers as R_
    set_active_mode(mode)
    return R_.build_html_report(
        tier1_results=[], apoe_genotype=None, ai_results={},
        exec_summary=None, dna_filepath="/synthetic/t.vcf.gz", no_ai=True,
        model="gpt-oss:20b", economics_result=econ, voi_result=VOI,
        substitution_econ=SUB, reproductive_econ=REPRO)


def test_personal_mode_suppresses_the_unqualified_renderers(econ) -> None:
    """§33: suppression of FIGURES is retired; suppression of the independent
    RENDERERS is not. In personal mode the VOI and separate-arm renderers
    stay off, and their canonical results are shown in sections C-F with
    their states instead."""
    try:
        html = _report(ExecutionMode.PERSONAL_LOCAL, econ)
        assert "Economic results — qualified" in html
        assert "replaced by their canonical results" in html
        assert "Value of Information" not in html, (
            "the independent VOI renderer is still emitting")
        for section in ("A. Qualified personal medical value",
                        "D. Future testing and replacement (payer)",
                        "E. Reproductive and family planning",
                        "F. Value of information",
                        "G. Qualification ledger"):
            assert section in html, section
    finally:
        set_active_mode(ExecutionMode.PERSONAL_LOCAL)


def test_other_modes_keep_the_legacy_surfaces_for_reconciliation(econ
                                                                  ) -> None:
    """§14: legacy stays reachable, just not in personal mode."""
    try:
        html = _report(ExecutionMode.PUBLIC_BENCHMARK, econ)
        assert "Value of Information" in html
        assert "Economic results — qualified" in html
    finally:
        set_active_mode(ExecutionMode.PERSONAL_LOCAL)


# ── §15: the four categories are visibly distinguished ───────────────────

def test_the_html_distinguishes_the_qualification_categories() -> None:
    from econ.economic_result import (Dimension as D, DimensionStatus as S,
                                      EconomicResultGateway as G,
                                      Unestablished)
    from econ.qualified_surface import QualifiedEconomics
    from report.renderers import build_qualified_economics_html

    req = G.required_dimensions("NMB")
    good = G.build("NMB", 1000.0, "USD",
                   dimensions=[S(d, True, "published") for d in req],
                   arm="individual_health", benefit_id="benefit:q:good",
                   economic_identity=_ident("benefit:q:good"),
                   identity_source=_ISRC.AUTHORITATIVE_MODEL_SPEC)
    synth = G.build("NMB", 500.0, "USD",
                    dimensions=[S(d, True, "published") for d in req],
                    synthetic=True, benefit_id="benefit:q:synth",
                    economic_identity=_ident("benefit:q:synth"),
                    identity_source=_ISRC.AUTHORITATIVE_MODEL_SPEC)
    unres = G.unresolved("NMB", "USD", missing="comparator not modeled",
                         benefit_id="benefit:q:unres")
    cond = G.build("NMB", 250.0, "USD",
                   dimensions=[S(d, True, "published") for d in req[:-1]]
                   + [S(req[-1], False, "missing", "conditional on an event",
                        unestablished_reason=Unestablished.NOT_MODELLED)],
                   benefit_id="benefit:q:cond")
    html = build_qualified_economics_html(
        QualifiedEconomics((good, synth, unres, cond)))

    assert DISPLAY_LABEL[R.EVIDENCE_QUALIFIED] in html
    assert DISPLAY_LABEL[R.SYNTHETIC] in html
    assert DISPLAY_LABEL[R.UNRESOLVED] in html
    # each gets its own class, so they are not four identical gray badges
    for q in (R.EVIDENCE_QUALIFIED, R.SYNTHETIC, R.UNRESOLVED):
        assert f"econ-qual-{q.value}" in html, q

    # and ONLY the qualified one reaches the headline
    q = QualifiedEconomics((good, synth, unres, cond))
    assert q.bucket()["evidence_qualified_total"] == 1000.0
    assert q.bucket()["scenario_or_synthetic_total"] == 500.0
    assert [r.benefit_id for r in q.headline_eligible] == ["benefit:q:good"]


def test_an_unresolved_value_cannot_masquerade_as_qualified() -> None:
    from econ.economic_result import EconomicResultGateway as G
    from econ.qualified_surface import QualifiedEconomics
    r = G.build("NMB", 99_999.0, "USD",
                dimensions=[__import__("econ.economic_result",
                                       fromlist=["x"]).DimensionStatus(
                    d, False, "missing", "nothing established",
                    unestablished_reason=__import__(
                        "econ.economic_result",
                        fromlist=["x"]).Unestablished.MISSING)
                    for d in G.required_dimensions("NMB")])
    q = QualifiedEconomics((r,))
    assert r.value == 99_999.0
    assert not r.headline_eligible
    # None, not 0.0: an unresolved row leaves NO qualified total.
    # Asserting 0.0 would have accepted a real zero as proof of
    # exclusion, which is the confusion this whole tranche removes.
    assert q.bucket()["evidence_qualified_total"] is None


# ── §13: the headline fails closed ───────────────────────────────────────

def test_the_headline_admits_only_evidence_qualified(canonical) -> None:
    b = canonical.bucket()
    assert b["evidence_qualified_total"] is None
    assert b["unresolved_count"] > 0
    # PREVENT's three, plus two quantities each for the two pharmacogenomic
    # pathways the CEA audit withheld on demonstrated evidence defects
    # (CYP2D6, CYP3A5): an expected cost offset and a 3-year NPV, both
    # carrying POLICY_REFUSAL rather than a fabricated zero.
    assert b["refused_count"] == 7


def test_separate_arms_are_excluded_by_arm_not_by_qualification(canonical
                                                                ) -> None:
    """§9: even a perfectly evidenced reproductive value must not enter the
    personal medical total — it accrues to a different beneficiary."""
    arms = {x["arm"] for x in canonical.bucket()["separate_arm_excluded"]}
    assert "reproductive" in arms and "replacement_testing" in arms


def test_replacement_testing_claims_no_health_effect(canonical) -> None:
    """§10: a price substitution must not imply clinical value."""
    r = next(x for x in canonical.results
             if x.arm == "replacement_testing")
    assert r.qualification_dimensions["health_effect"] != \
        R.EVIDENCE_QUALIFIED.value
    assert "NOT a health benefit" in " ".join(r.reasons)


def test_prevent_economics_are_refused_not_unresolved(canonical) -> None:
    """§12: a policy statement about evidence, not a missing input."""
    prevent = [r for r in canonical.results
               if "prevent" in (r.benefit_id or "")]
    assert len(prevent) == 3
    assert all(r.qualification.status is R.REFUSED for r in prevent)
    assert all("P0-7a/b/c" in " ".join(r.reasons) for r in prevent)


def test_the_interpretation_rule_travels_with_the_headline(canonical
                                                           ) -> None:
    rule = canonical.as_dict()["interpretation_rule"]
    assert "NOT that no risk was found" in rule
