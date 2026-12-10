# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E-102 (2026-11-25): a cost the source prints in 2019 dollars is restated to the price year wherever a decision nets it against the threshold.

THE DEFECT. The CAD statin decisions (`CAD_IN_BAND` and the borderline-band `PRS_DECISIONS` entry) carry the source's saving, "cost saved per ... adult, 2019 USD" (Mujwara 2022), and
declared no `cost_year`; the rows that net them (`_prs_decisions`, the clonal-hematopoiesis value in `read_scan_value`) subtract `dcost_usd` from `dqaly * wtp` directly, so a 2019-dollar saving was
set against a 2026 threshold. The in-band row read 2,286.41 where the restatement gives 2,338.92 (+$52.51, 2.3%). The 2026-11-18 review found it ("the D-038 leak"), the outcome-targets ledger recorded it as
a miss (`prs_cad_statin_restated_terms`, 2026-11-23) and left it to the coordinator, and the change audit's exact-factor check showed it again (this row moved x1.162 where every other restated net moved
x1.189). It is the same class as E-100 (the BRCA men rows), in a row that does not come through the generic `_per_exposed_health` path.

THE REPAIR. Both decisions declare `cost_year=2019`; every direct netting goes through `restated_dcost`, and the in-band and borderline rows show the restatement as an input of their own.

THE CLASS GUARD. `test_every_decision_that_names_a_cost_year_declares_it` walks every decision-like object of `modeled_total` and requires that an input named "YYYY USD" belongs to a decision
whose `cost_year` is that year; it fails on the two CAD objects before the repair and on any future decision whose cost is named in a year it does not declare. A cost whose year the source does not
print is declared `None` and carries "price year of the source's costs" as an assumed input (two PGx decisions), which the guard allows because no year is named. Synthetic inputs and the
engine's own functions only.
"""
from __future__ import annotations

import dataclasses
import re

import pytest

from econ.pathways import read_scan_value as rsv
from econ.totals import modeled_total as MT

WTP = 118891.36
LABS = {"ldl": 120.0, "hdl": 50.0, "total_cholesterol": 200.0, "systolic_bp": 125.0, "hba1c": 5.4, "fasting_glucose": 90.0,
        "smoker": False, "bp_treated": False, "race": "white"}
YEAR = re.compile(r"\b((?:19|20)\d\d) USD\b")
PF = MT.price_factor(2019)


def _decision_like_objects(module=MT):
    """Every object of the module that is a decision with inputs: module-level decisions, dict and list members."""
    seen = []
    for name in dir(module):
        v = getattr(module, name)
        if isinstance(v, MT.Decision):
            seen.append((name, v))
        elif isinstance(v, dict):
            seen += [(f"{name}[{k}]", x) for k, x in v.items() if isinstance(x, MT.Decision)]
        elif isinstance(v, list | tuple):
            seen += [(f"{name}[{getattr(x, 'key', i)}]", x) for i, x in enumerate(v) if hasattr(x, "inputs") and hasattr(x, "key")]
    return seen


def _undeclared(objs, price_year=None):
    """(object, named year, declared year) for each input named in a year other than the price year whose decision does not declare that year."""
    price_year = price_year or MT.PRICE_YEAR
    out = []
    for name, d in objs:
        for i in getattr(d, "inputs", ()):
            m = YEAR.search(i.name)
            if m and int(m.group(1)) != price_year and getattr(d, "cost_year", None) != int(m.group(1)):
                out.append((name, int(m.group(1)), getattr(d, "cost_year", None)))
    return out


def _cad(rows_age=55, basis=None):
    row = {"kind": "prs", "condition": "Coronary Artery Disease", "finding": "CAD PRS high", "prs_percentile": 91.0}
    if basis:
        row["prs_percentile_basis"] = basis
    dec, exc, cond = [], [], []
    MT._prs_decisions([row], dec, exc, cond, labs=LABS, age=rows_age, sex="male", current=(), wtp=WTP)
    return dec, cond


# ── the class guard ──────────────────────────────────────────────────────────────────────────────────────────────────────────

def test_every_decision_that_names_a_cost_year_declares_it():
    objs = _decision_like_objects()
    assert len(objs) >= 20, "the walk found the module's decisions"
    assert _undeclared(objs) == []


def test_the_guard_is_not_vacuous_a_decision_that_names_2019_and_declares_nothing_fails_it():
    broken = dataclasses.replace(MT.CAD_IN_BAND, cost_year=None)
    assert _undeclared([("CAD_IN_BAND", broken)]) == [("CAD_IN_BAND", 2019, None)]
    assert _undeclared([("CAD_IN_BAND", dataclasses.replace(MT.CAD_IN_BAND, cost_year=2018))]) == [("CAD_IN_BAND", 2019, 2018)]


def test_the_two_cad_decisions_declare_the_year_their_source_prints():
    assert MT.CAD_IN_BAND.cost_year == 2019 and MT.PRS_DECISIONS["Coronary Artery Disease"].cost_year == 2019
    assert MT.restated_dcost(MT.CAD_IN_BAND) == pytest.approx(MT.CAD_IN_BAND.dcost_usd * PF)
    assert MT.restated_dcost(MT.CAD_IN_BAND) < MT.CAD_IN_BAND.dcost_usd < 0                  # a saving, larger once restated


def test_a_decision_with_no_printed_year_is_not_restated():
    d = dataclasses.replace(MT.CAD_IN_BAND, cost_year=None)
    assert MT.restated_dcost(d) == d.dcost_usd


# ── the rows ─────────────────────────────────────────────────────────────────────────────────────────────────────────────────

def test_the_in_band_row_nets_the_restated_saving_and_shows_the_restatement():
    (d,), _ = _cad()
    want = round(MT.CAD_IN_BAND.dqaly * WTP - MT.CAD_IN_BAND.dcost_usd * PF, 2)
    assert d["nmb"] == want == d["value_if_exposed"]
    assert d["nmb"] - round(MT.CAD_IN_BAND.dqaly * WTP - MT.CAD_IN_BAND.dcost_usd, 2) == pytest.approx(-MT.CAD_IN_BAND.dcost_usd * (PF - 1), abs=0.01)        # +the restated part of the saving
    assert 52 < d["nmb"] - round(MT.CAD_IN_BAND.dqaly * WTP - MT.CAD_IN_BAND.dcost_usd, 2) < 53          # about $52.5, as the review estimated
    price = [i for i in d["inputs"] if i["name"] == "medical-care price index 2019 to 2026"]
    assert len(price) == 1 and price[0]["value"] == pytest.approx(PF, abs=1e-4)


def test_the_value_moves_by_exactly_the_restatement_factor_against_the_old_price_year():
    """The exact-factor check the change audit uses: against the same row at the old price year (threshold $100,000, costs unrestated) the value moves by the factor of the
    threshold and nothing else. It moved x1.162 before the repair."""
    old = MT.CAD_IN_BAND.dqaly * 100_000.0 - MT.CAD_IN_BAND.dcost_usd
    (d,), _ = _cad()
    assert d["nmb"] / old == pytest.approx(WTP / 100_000.0, abs=1e-4)


def test_the_conditional_row_and_the_borderline_row_restate_too():
    dec, cond = _cad_unmeasured()
    (c,) = cond
    assert c["value_if_context"] == round(MT.CAD_IN_BAND.dqaly * WTP - MT.CAD_IN_BAND.dcost_usd * PF, 2)
    (b,) = [x for x in dec if x["decision"] == MT.PRS_DECISIONS["Coronary Artery Disease"].key and "borderline" in x["label"]]
    pd = MT.PRS_DECISIONS["Coronary Artery Disease"]
    assert b["nmb"] == round(pd.dqaly * WTP - pd.dcost_usd * PF, 2)
    assert any(i["name"] == "medical-care price index 2019 to 2026" for i in b["inputs"])


def _cad_unmeasured():
    """No labs and no age: the risk band cannot be evaluated, so the in-band value is a conditional row and the borderline-band decision stands."""
    row = {"kind": "prs", "condition": "Coronary Artery Disease", "finding": "CAD PRS high", "prs_percentile": 91.0}
    dec, exc, cond = [], [], []
    MT._prs_decisions([row], dec, exc, cond, labs={}, age=None, sex="male", current=(), wtp=WTP)
    return dec, cond


def test_at_the_sources_own_price_year_the_row_is_what_it_was(monkeypatch):
    """With the price year set to 2019 the factor is 1: the repair restates and changes nothing else."""
    monkeypatch.setattr(MT, "PRICE_YEAR", 2019)
    (d,), _ = _cad()
    assert d["nmb"] == round(MT.CAD_IN_BAND.dqaly * WTP - MT.CAD_IN_BAND.dcost_usd, 2)
    assert not any(i["name"].startswith("medical-care price index") for i in d["inputs"])


def test_the_clonal_hematopoiesis_value_uses_the_same_restated_saving():
    chip = {"available": True, "findings": [{"gene": "DNMT3A", "change": "R882H", "consequence": "missense", "alt_reads": 8, "depth": 34, "vaf": 0.24}], "framing": "", "statement": "", "caveats": []}
    rf = {"available": True, "repeats": {"available": False, "reason": "x", "rows": []}, "mito": {"available": False, "reason": "x"}, "chip": chip}
    person = {"age": 55, "sex": "male", "current_drugs": [], "labs": {"total_cholesterol": 210, "hdl": 45, "systolic_bp": 135, "race": "white", "smoker": False, "bp_treated": False, "hba1c": 5.4}}
    es = rsv.value_read_findings(rf, {"decisions": []}, person)["entries"]
    cv = next(e for e in es if "coronary" in e["finding"])
    want = round(MT.CAD_IN_BAND.dqaly * rsv._wtp() - MT.restated_dcost(MT.CAD_IN_BAND), 2)
    assert cv["projected_value"] == want
    saved = [v for k, v in cv["projected_terms"]["inputs"].items() if k.startswith("cost saved")]
    assert saved == [round(-MT.restated_dcost(MT.CAD_IN_BAND), 2)] and "restated" in next(k for k in cv["projected_terms"]["inputs"] if k.startswith("cost saved"))
