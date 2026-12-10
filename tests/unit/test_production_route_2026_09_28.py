# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Regression tests on the PRODUCTION ROUTE (release pass 3, 2026-09-28).

The C16 lesson: the round-2 amitriptyline fix passed a test that built its
row through a path the cohort pipeline does not use, and the real reports
never changed. These tests replay the exact inputs the pipeline passed to
`modeled_total.build` for public genomes (captured with
GENOMELENS_DUMP_MT_INPUTS during a cohort run; tests/fixtures/
production_inputs), through the same builder, the qualified surface and the
category renderer the reports use.
"""
from __future__ import annotations

import json
import pathlib
import re

import pytest

from econ import modeled_total as MT
from econ import params as _params
from econ import per_finding_reconcile as PF
from econ import qualified_surface as QS
from econ.health_economics import PGX_ECONOMICS
from econ.value_of_information import _evidence_haircut

FIX = pathlib.Path(__file__).resolve().parents[1] / "fixtures" / "production_inputs"
_LAB_KEYS = ("total_cholesterol", "hdl", "ldl", "triglycerides", "systolic_bp", "hba1c",
             "fasting_glucose", "ferritin", "transferrin_sat", "iron", "tibc", "apob",
             "lp_a", "alt", "fib4")


def _public(on: bool):
    from core import input_provenance as ip
    ip.record(ip.InputProvenance(kind=ip.PUBLIC_BENCHMARK) if on else ip.InputProvenance())


@pytest.fixture(autouse=True)
def _public_run():
    _public(True)          # every captured input is a declared public genome
    yield
    _public(False)


def _mt(sid: str) -> dict:
    kw = json.loads((FIX / f"{sid}.mt_inputs.json").read_text())
    assert kw.pop("labs_supplied") is False       # no laboratory input in any fixture
    kw["labs"] = {k: None for k in _LAB_KEYS}
    # the fixture was captured when production passed 100,000 (2019 dollars); production now passes the registry threshold, in the price year
    # (2026) dollars (D-038), so the stale literal is replaced by it
    kw["wtp"] = _params.value("wtp_per_qaly")
    return MT.build(pgx_table=PGX_ECONOMICS, evidence_haircut=_evidence_haircut, **kw)


def _page(mt: dict) -> str:
    from report.renderers import render_economic_categories
    q = QS.collect(voi_result={"modeled_total": mt})
    h = render_economic_categories({"modeled_total": mt, "qualified_economics": q.as_dict()})
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", h))


def test_a_the_production_amitriptyline_row_of_an_intermediate_metabolizer_is_a_cpic_zero():
    for sid in ("hu9B70F8", "NA12878"):
        mt = _mt(sid)
        rows = [e for e in mt["excluded"] if "(amitriptyline)" in str(e.get("label"))]
        assert rows, sid                            # the real row reaches this route
        for e in rows:
            assert e["method"] == "ZERO_DECISION_DELTA" and "PMID 27997040" in e["reason"], sid
            v = PF.verdict_for({"finding": e["label"], "gene": "CYP2C19",
                                "drug": "amitriptyline"}, mt)
            assert "valued at zero" in v and "antidepressant" not in v.lower(), sid
        # closure pass 2026-09-28: the antidepressant decision is no longer a
        # personal value for a CYP2C19 intermediate metabolizer (CPIC starts
        # citalopram at the recommended dose); it is a testing-strategy value
        assert not any(d["decision"] == "antidepressant_long_horizon" for d in mt["decisions"]), sid
        assert any(t["decision"] == "antidepressant_long_horizon" for t in mt["testing_strategy"]), sid


def test_d_a_tpmt_carrier_is_actionable_and_unquantified_on_its_drug_rows():
    # closure pass 2026-09-28: TOPIC's cost-effectiveness is per patient
    # tested only, so no per-carrier value is divided out of it
    for sid in ("huFE0257",):          # a TPMT carrier (HG007's NUDT15 is test E)
        mt = _mt(sid)
        assert not any(d["decision"] == "thiopurine" for d in mt["decisions"]), sid
        drug_rows = [e for e in mt["excluded"] if "(azathioprine)" in str(e.get("label"))]
        assert drug_rows, sid
        for e in drug_rows:
            assert "does not route" not in str(e.get("reason")), sid
            assert "person-level value not quantified" in str(e.get("reason")), sid


def test_b_each_window_lists_the_bands_it_uses():
    mt = _mt("hu9B70F8")
    rows = {d["decision"]: d for d in mt["decisions"]}
    first = " | ".join(f"{i['name']}={i['value']}" for i in rows["clopidogrel"]["inputs"])
    later = " | ".join(f"{i['name']}={i['value']}" for i in rows["clopidogrel_after_10y"]["inputs"])
    assert "ages 25-54=56.9" in first and "299.3" not in first
    assert "ages 55-74=299.3" in later and "ages 75+=827.7" in later and "=56.9" not in later
    stroke = " ".join(i["name"] for r in mt["decisions"] if r["decision"].startswith("clopidogrel_stroke")
                      for i in r["inputs"])
    assert "marginal-cost fraction" in stroke and "extra bleeding events" in stroke


def test_c_an_unknown_price_year_is_never_labelled_2019():
    mt = _mt("HG03372")
    # closure pass 2026-09-28: Butzke is a per-patient-tested average, so it
    # is a testing-strategy value (never personal), and its unknown price year
    # gives it no NMB and no 2019 restatement
    assert not [d for d in mt["decisions"] if d["decision"] == "irinotecan"]
    (ir,) = [t for t in mt["testing_strategy"] if t["decision"] == "irinotecan"]
    assert ir["nmb_per_patient_tested"] is None and "not restated" in ir["why_no_nmb"]
    assert "nominal, not restated" in ir["printed"]


def test_e_a_nudt15_carrier_is_not_valued_on_a_tpmt_only_trial():
    """Release pass 3: the author ruled a named transfer not enough. TOPIC
    genotyped TPMT only; a NUDT15-only carrier is unquantified, with that
    reason, on every row that names the decision; a TPMT carrier keeps it."""
    mt = _mt("HG007")
    assert not [d for d in mt["decisions"] if str(d["decision"]).startswith("thiopurine")]
    rows = [e for e in mt["excluded"] if "NUDT15" in str(e.get("label"))]
    assert rows
    for e in rows:
        assert e["method"] == "ACTIONABLE_FINDING_NO_ECONOMIC_ANCHOR"
        assert "genotyped TPMT only" in e["reason"] and "Fuerte 2025" in e["reason"]
        assert "valued once the decision arises" not in e["reason"]
    t = _page(mt)
    # HISTORY: this line pinned `"$828" not in t` (2026-09-28: a transfer to NUDT15 is not defensible, so no transferred figure is printed). The project's ruling of
    # 2026-11-29 ("fix ALL hidden values that are calculated") reversed the printing, not the verdict: the exclusion and its reason above are unchanged, and the
    # transferred value is shown beside them under its provenance label and in no total (tests/unit/test_excluded_rows_show_their_values_hv64_hv41.py)
    assert "Calculated from published data" in t and "in no total" in t
    tp = _mt("huFE0257")
    # a TPMT carrier: TOPIC's figures only as a testing-strategy value (closure pass)
    (th,) = [t for t in tp["testing_strategy"] if t["decision"] == "thiopurine"]
    assert th["genes"] == ["TPMT"]
    assert not [d for d in tp["decisions"] if d["decision"] == "thiopurine"]


def test_x_the_bennette_alternative_is_labelled_and_builds_no_uplift():
    mt = _mt("hu4AE0F2")
    assert any(a["decision"] == "carrier_lynch_b45" for a in mt["alternatives"])
    assert not [c for c in (mt.get("scenario_high") or {}).get("components") or ()
                if "Bennette" in str(c.get("label"))]
    (rec,) = [r for r in mt["selection"] if any(c["decision"] == "carrier_lynch_b45"
                                                for c in r["considered"])]
    (cb,) = [c for c in rec["considered"] if c["decision"] == "carrier_lynch_b45"]
    assert cb["validity_demoted"] is True and "(the rule" not in cb["reason"]
    t = _page(mt)
    assert "Alternative modeled scenario, not counted" in t
    assert "Highest defensible scenario" not in t
    # F6 (2026-10-23) made the engine's age-conditional model the decision row, Guzauskas's age-30 row an alternative beside Bennette's.
    # Decision D-045 (2026-11-19): the engine model rests on the marginal-cost fraction, now an assumption, so it is DEFAULT / ASSUMPTION
    # and the two swap: decision row carrier_lynch_msh2_male (49,468.49) -> carrier_lynch (47,746.89); the engine model is an alternative
    # beside Bennette's.
    # 2026 dollars (D-038): 41,608.14 -> 48,331.74 (the QALY term x1.18891, the 2019 scope price restated, the averted treatment cost as
    # typed) and 40,160.10 -> 47,746.89 (x1.18891: a published model whose costs are all 2019 dollars); D-039: the averted treatment
    # cost (coi_colorectal, 2019 dollars) restated too, 48,331.74 -> 49,468.49
    (g,) = [d for d in mt["decisions"] if d["decision"] == "carrier_lynch"]
    assert g["nmb"] == pytest.approx(47746.89, abs=0.5)
    assert any(a["decision"] == "carrier_lynch_msh2_male" and a["nmb"] == pytest.approx(49468.49, abs=0.5)
               and a["status"] == MT.STATUS_DEFAULT for a in mt["alternatives"])


def test_ix_the_public_framing_names_research_datasets_and_carries_the_disclaimer():
    mt = _mt("hu4AE0F2")
    sc = mt["scenario_at_stated_age"]
    assert "publicly available research datasets" in sc["title"] and "verified" not in sc["title"]
    assert "not been independently confirmed by a clinical laboratory" in sc["calls_disclaimer"]
    t = _page(mt)
    assert "not been independently confirmed by a clinical laboratory" in t
    assert "Each age-dependent value is modeled at that age" not in t


def test_f_the_cftr_partner_test_price_is_printed_only_for_a_cftr_carrier():
    from econ import health_economics as he
    def fp_row(genes):
        fp = {"available": True, "n_actionable": len(genes),
              "recessive_items": [{"gene": g, "child_two_copy_risk": 0.0025} for g in genes],
              "dominant_items": []}
        e = he.analyze_personal_economics(family_planning_result=fp)
        return next(n for n in e["not_monetized"] if n.get("category") == "Family Planning")
    other = fp_row(["HBB", "GJB2"])
    assert other["indicative_cost"] is None and "not sourced" in other["cost_note"]
    cf = fp_row(["CFTR", "GJB2"])
    assert cf["indicative_cost"] == pytest.approx(556.60)
    assert "partner CFTR carrier test" in cf["cost_note"] and "other 1" in cf["cost_note"]
