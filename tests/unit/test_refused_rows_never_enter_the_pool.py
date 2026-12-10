# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A refused row never enters the pooled model, and an empty pool is not a result.

Two defects, each able to hide the other:

  - `_mk` built every pooled Finding with `haircut or 1.0`. A refused row
    carries haircut 0.0 precisely so it contributes nothing, and the
    truthiness test read that 0.0 as "unstated" and restored full weight. On
    the synthetic whole genome fourteen refused carriers and associations --
    HFE C282Y, CHEK2, HBB, GBA, LRRK2, G6PD among them -- entered the pool
    this way at the uniform p=0.2 / rrr=0.3 default.
  - The pool admitted `econ_inert` rows at all, relying on that haircut.

Excluding them can empty the pool. The engine then still returns a CEA -- the
test cost with nothing set against it -- and the payload published it as the
reference case (NMB -$599, "cost-effective in 0 of 1,500 simulations"). The
benefit side is unestablished, not zero, so every artifact now says the
pooled result is not available.

Each test plants a row large enough to move the pooled NMB by thousands of
dollars if admitted, and checks that it would, so none can pass vacuously.
Synthetic rows only.
"""
from __future__ import annotations

import re

import pytest

from econ import value_of_information as voi

SEED = 7

#: A finding the pool admits; it keeps the baseline pool non-empty.
ADMITTED = {"finding": "BRCA2 pathogenic", "category": "Genotype",
            "confidence": "high"}

#: Refused upstream. Were it admitted, it would add ~$2,200 of NMB.
REFUSED = {"finding": "Planted refused carrier", "category": "Genotype",
           "confidence": "high", "gene": "PLANT1",
           "not_valued_reason": "planted refusal: no evidence the action "
                                "changes the outcome"}

#: Not refused, but its source carries no evidential weight.
ZERO_WEIGHT = {"finding": "Zero-weight source row",
               "category": "Exercise / Lifestyle", "confidence": "high"}


def _voi(rows):
    return voi.analyze_value_of_information(
        economics_result={"findings_with_economics": rows},
        input_type="chip", seed=SEED, n_mc=200)


def _pooled_figures(result):
    """Every pooled output a refused row could leak into."""
    pe = result["pooled_economics"]
    cea, psa = pe["cea"], pe.get("psa") or {}
    return {
        "available": pe["available"],
        "conditions": [(c["condition"], c["n_findings"], c["cost_averted"],
                        c["qaly_gained"], c["inmb"]) for c in pe["conditions"]],
        "nmb": cea["inmb"], "incremental_cost": cea["incremental_cost"],
        "incremental_qaly": cea["incremental_qaly"],
        "cost_averted": cea["cost_averted"],
        "psa": {k: psa.get(k) for k in (
            "mean_inmb", "mean_incremental_cost", "mean_incremental_qaly",
            "inmb_ci_low", "inmb_ci_high", "p_cost_effective",
            "p_cost_saving")},
        "ceac": pe.get("ceac"),
        "tornado": pe.get("tornado"),
        "nns": [(r.get("condition"), r.get("number_needed_to_screen"))
                for r in (pe.get("plain") or {}).get(
                    "number_needed_to_screen") or ()],
    }


@pytest.fixture(scope="module")
def baseline():
    return _voi([ADMITTED])


def test_the_baseline_pool_is_populated(baseline):
    """Anti-vacuity: with an empty baseline, "unchanged" would be trivial."""
    f = _pooled_figures(baseline)
    assert f["available"] is True and f["conditions"]
    assert f["psa"]["p_cost_effective"] is not None and f["ceac"]


def test_refused_row_enters_pool_no(baseline):
    """REFUSED_ROW_ENTERS_POOL = NO, on every pooled output at once."""
    planted = _voi([ADMITTED, REFUSED])
    assert _pooled_figures(planted) == _pooled_figures(baseline)
    labels = [lab for c in planted["pooled_economics"]["conditions"]
              for lab in c["labels"]]
    assert REFUSED["finding"] not in labels


def test_the_planted_row_would_distort_the_pool_if_admitted(baseline):
    """The same row without its refusal moves the pooled NMB by thousands,
    so equality above is evidence of exclusion rather than of a weightless
    row."""
    admitted = {k: v for k, v in REFUSED.items() if k != "not_valued_reason"}
    moved = _pooled_figures(_voi([ADMITTED, admitted]))
    base = _pooled_figures(baseline)
    assert moved["nmb"] - base["nmb"] > 1_000
    assert moved["psa"]["mean_inmb"] > base["psa"]["mean_inmb"]


def test_econ_inert_row_enters_pool_no():
    """ECON_INERT_ROW_ENTERS_POOL = NO, at the filter itself."""
    rows = [{"label": "inert", "kind": "coi", "coi_key": "CAD",
             "econ_inert": True, "haircut": 0.0},
            {"label": "live", "kind": "coi", "coi_key": "CAD"}]
    assert [r["label"] for r in voi._poolable(rows)] == ["live"]


@pytest.mark.parametrize("refusal", [
    {"not_valued_reason": "declined upstream"},
    {"registry_basis": "hypothetical"},
    {"econ_status": "actionable-unvalued"},
])
def test_every_refusal_basis_marks_the_row_inert(refusal):
    """The filter reads `econ_inert`; the producer must set it for every
    refusal `economic_refusal` recognizes, not only `not_valued_reason`."""
    from econ.pathway import economic_refusal
    live = voi._collect({"findings_with_economics": [ADMITTED]}, None, None,
                        unvalued=[])
    assert voi._poolable(live)                     # anti-vacuity
    row = dict(ADMITTED, finding="refused by basis", **refusal)
    assert economic_refusal(row), refusal
    collected = voi._collect({"findings_with_economics": [row]}, None, None,
                             unvalued=[])
    # A suppressing refusal drops the row outright; any other keeps it on
    # the report, inert. Either way nothing reaches the pool.
    assert all(f["econ_inert"] for f in collected
               if f.get("kind") == "coi"), refusal
    assert voi._poolable(collected) == []


def test_zero_haircut_restored_to_one_no():
    """ZERO_HAIRCUT_RESTORED_TO_ONE = NO, at the coercion itself."""
    assert voi._pool_haircut({"haircut": 0.0}) == 0.0
    assert voi._pool_haircut({"haircut": 0.5}) == 0.5
    assert voi._pool_haircut({"haircut": None}) == 1.0
    assert voi._pool_haircut({}) == 1.0


def test_a_zero_weight_row_that_reaches_the_pool_credits_nothing(
        baseline, monkeypatch):
    """The same guarantee end to end, for a row the filter admits: not
    refused, but its source weighted 0.0. Only the coercion stands between
    it and full weight, so this is the test that kills `or 1.0`."""
    orig = voi._evidence_haircut
    monkeypatch.setattr(voi, "_evidence_haircut",
                        lambda c: 0.0 if c == ZERO_WEIGHT["category"]
                        else orig(c))
    zero = _pooled_figures(_voi([ADMITTED, ZERO_WEIGHT]))
    base = _pooled_figures(baseline)
    for k in ("nmb", "incremental_cost", "incremental_qaly", "cost_averted"):
        assert zero[k] == base[k], k
    monkeypatch.setattr(voi, "_evidence_haircut", orig)
    full = _pooled_figures(_voi([ADMITTED, ZERO_WEIGHT]))
    assert full["nmb"] - base["nmb"] > 1_000       # anti-vacuity


# ── an empty pool publishes no pooled result ──────────────────────────────────

@pytest.fixture(scope="module")
def empty():
    from econ.qualified_surface import collect
    from report.payload import build_report_payload
    econ = {"findings_with_economics": [REFUSED]}
    v = _voi([REFUSED])
    return {"voi": v, "payload": build_report_payload(econ, v, {}, {}),
            "surface": collect(economics_result=econ, voi_result=v)}


def test_an_empty_pool_is_not_sampled(empty):
    pe = empty["voi"]["pooled_economics"]
    assert pe["available"] is False and pe["conditions"] == []
    assert pe["psa"]["available"] is False
    assert pe["ceac"] == [] and pe["tornado"] == []
    assert pe["unavailable_reason"] == voi.NO_POOLED_FINDING


def test_an_empty_pool_publishes_no_reference_case(empty):
    rc, u = empty["payload"].reference_case, empty["payload"].uncertainty
    assert rc.available is False and rc.unavailable_reason
    for k in ("nmb", "incremental_cost", "incremental_qalys",
              "medical_cost_averted", "intervention_cost", "icer",
              "nmb_exact", "incremental_cost_exact",
              "incremental_qalys_exact"):
        assert getattr(rc, k) is None, k
    assert rc.dominance_status == ""
    assert u.psa_available is False and u.psa_iterations == 0
    for k in ("probability_cost_effective", "probability_cost_saving",
              "psa_mean_nmb", "nmb_ci_low", "nmb_ci_high"):
        assert getattr(u, k) is None, k


def test_an_empty_pool_does_not_fall_back_to_the_unpooled_curve(empty):
    v = dict(empty["voi"], ceac=[{"wtp": 0, "p_cost_effective": 0.0}],
             tornado=[{"parameter": "x", "swing": 5}])
    from report.payload import build_report_payload
    p = build_report_payload({}, v, {}, {})
    assert p.uncertainty.ceac == [] and p.uncertainty.tornado == []


def test_the_canonical_surface_withholds_rather_than_zeroes(empty):
    rows = {r.benefit_id: r for r in empty["surface"].results
            if r.benefit_id.startswith("benefit:pooled:")
            and r.quantity != "ΔLY"}
    assert set(rows) == {"benefit:pooled:incremental_qaly",
                         "benefit:pooled:incremental_cost",
                         "benefit:pooled:net_monetary_benefit"}
    from econ.qualified_surface import economic_state
    for r in rows.values():
        assert r.value is None, r.benefit_id
        assert economic_state(r) != "TRUE_ZERO", r.benefit_id
        assert voi.NO_POOLED_FINDING in (r.reason or ""), r.benefit_id
    assert rows["benefit:pooled:net_monetary_benefit"].components == ()


def _text(html):
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html))


def test_no_artifact_prints_the_test_cost_as_the_pooled_result(empty):
    from report import findings_first as ff
    from report.pages.economics.personal_sheet import _canonical_econ_block
    from report.renderers import render_canonical_economic_summary
    p = empty["payload"]
    test_cost = f"{round(p.reference_case.test_cost):,}"
    for name, html in (("findings-first", ff.render_findings_first(p)),
                       ("summary", render_canonical_economic_summary(p)),
                       ("econ sheet", _canonical_econ_block(p))):
        t = _text(html)
        assert f"-${test_cost}" not in t and f"−${test_cost}" not in t, name
        assert not re.search(r"\b0 of [0-9,]+ (?:modeled )?simulations", t), name
        assert "Not available" in t or "No pooled result" in t, name


def test_an_available_zero_result_is_still_rendered_as_a_result():
    """Availability is the engine's flag, not an inference from the numbers:
    a pool that holds findings and nets to zero is a result, on the main
    report's summary and on the econ sheet alike."""
    from report.pages.economics.personal_sheet import _canonical_econ_block
    from report.payload import EconomicsReportPayload, ReferenceCase
    from report.renderers import render_canonical_economic_summary
    p = EconomicsReportPayload()
    p.reference_case = ReferenceCase(available=True, nmb=0.0,
                                     incremental_cost=0.0,
                                     incremental_qalys=0.0, wtp=100_000.0)
    for html in (render_canonical_economic_summary(p),
                 _canonical_econ_block(p)):
        assert "Not available for this input" not in _text(html)


def test_the_payload_names_what_entered_each_pool(baseline):
    """Which findings entered a pooled condition is carried on the payload,
    so the exclusion above can be checked from the artifact alone."""
    from report.payload import build_report_payload
    econ = {"findings_with_economics": [ADMITTED, REFUSED]}
    v = _voi([ADMITTED, REFUSED])
    conds = build_report_payload(econ, v, {}, {}).condition_results
    names = [n for c in conds for n in c.contributing_findings]
    assert ADMITTED["finding"] in names              # anti-vacuity
    assert REFUSED["finding"] not in names
    for c in conds:
        assert len(c.contributing_findings) == c.n_contributing_findings


# ── the family cascade proxy counts no refused finding ────────────────────────

CARRIER = {"finding": "PLANT2 refused recessive carrier", "gene": "PLANT2",
           "category": "Carrier", "confidence": "high", "coi_key": "Pathogenic",
           "not_valued_reason": "recessive carrier: the sequenced person is "
                                "not the patient"}
MONOGENIC = {"finding": "BRCA2 pathogenic (planted)", "gene": "BRCA2",
             "category": "Genotype", "confidence": "high",
             "coi_key": "BreastOvarian"}


def _cascade(rows):
    from econ import value_of_information as v
    r = v.analyze_value_of_information(
        economics_result={"findings_with_economics": rows},
        input_type="wgs", seed=SEED, n_mc=200,
        person={"sex": "female", "age": 40})
    return r["cascade_value"], r


def test_a_refused_carrier_is_not_a_cascade_finding():
    live, r = _cascade([MONOGENIC])
    assert live["n_cascade_findings"] >= 1              # anti-vacuity
    planted, _ = _cascade([MONOGENIC, CARRIER])
    assert planted["n_cascade_findings"] == live["n_cascade_findings"]
    assert "PLANT2" not in planted["plain"] and "BRCA2" in planted["plain"]
    assert planted["total_cascade_value"] == live["total_cascade_value"]


def test_refused_findings_alone_inform_no_relative():
    only, _ = _cascade([CARRIER])
    assert only["n_cascade_findings"] == 0
    assert only["cascade_multiplier"] is None

