# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E-100 (2026-11-25): the BRCA2 male pancreatic-surveillance rows and the relatives' cascade row restate their sources' 2019-dollar costs to the engine's price year.

FOUND BY the change audit on 44 public genomes. `brca_men_rows` computed each net as `dqaly * wtp - dc` with `wtp` $118,891.36 (2026 dollars, D-038) and `dc` the sources'
costs in 2019 USD (Peters 2024, Table 2; Guzauskas 2020), never restated. At v1.11 the price year was 2019 and the two agreed; D-038 moved the threshold and every other row's
costs and missed these two paths. A male BRCA2 carrier's six pancreatic alternatives came out less negative than they should (once at 60: -$490.93, -$797.53 restated), and the
relatives' cascade value came out 9.4% too high ($4,464.78, $4,083.14 restated).

THE REPAIR: both costs are multiplied by `price_factor(2019)` (1.1889 at the 2026 price year) and the row says so as an input of its own, like every other restated row. Synthetic inputs and
the engine's own functions only.
"""
from __future__ import annotations

import re

import pytest

from econ.pathways.cancer import brca_men as BM
from econ.totals import modeled_total as MT

WTP = 118891.36


def _rows(age=45.0, genes=("BRCA2",)):
    return MT.brca_men_rows([{"genes": list(genes)}], sex="male", age=age, wtp=WTP)


def _slug(name: str) -> str:
    return "".join(ch if ch.isalnum() else "_" for ch in name).strip("_")


def test_the_restatement_factor_is_the_one_the_engine_uses_everywhere_else():
    assert BM.SOURCE_PRICE_YEAR == 2019
    assert MT.price_factor(BM.SOURCE_PRICE_YEAR) == pytest.approx(592.570 / 498.413, rel=1e-6)


def test_each_pancreatic_strategys_net_restates_the_sources_2019_cost():
    rows, _others, _excl = _rows()
    pf = MT.price_factor(BM.SOURCE_PRICE_YEAR)
    strategies = BM.pancreas_strategies(45.0)
    assert len(strategies) == 6
    for name, dq, dc, _f in strategies:
        row = next(r for r in rows if r["decision"] == f"carrier_brca2_pancreas_{_slug(name)}")
        assert row["nmb"] == pytest.approx(dq * WTP - dc * pf, abs=0.01), name
        assert row["health"]["dcost_2019"] == pytest.approx(dc * pf, abs=0.01), name
        assert row["health"]["dcost_price_year"] == MT._ep.price_year() == 2026


def test_the_once_at_60_example_of_the_audit():
    rows, _o, _e = _rows()
    row = next(r for r in rows if r["decision"] == "carrier_brca2_pancreas_once_at_60")
    assert row["nmb"] == pytest.approx(-797.53, abs=0.01)                      # the audit showed -490.93: a 2019 cost beside a 2026 threshold


def test_the_relatives_cascade_value_restates_the_relatives_cost():
    _rows_, others, _e = _rows()
    pf = MT.price_factor(BM.SOURCE_PRICE_YEAR)
    (casc,) = [o for o in others if o["key"] == "carrier_hboc_men_cascade"]
    _a0, cc, cq = BM.cascade_row(45.0)
    prev = BM.HBOC_PREVALENCE
    assert casc["value"] == pytest.approx((cq / prev) * WTP - (cc / prev) * pf, abs=0.01)
    assert casc["health"]["dcost_2019"] == pytest.approx(cc / prev * pf, abs=0.01) and casc["health"]["dcost_price_year"] == 2026
    assert casc["value"] == pytest.approx(4083.14, abs=0.01)                    # the audit showed 4,464.78


def test_the_restatement_is_an_input_of_each_row_and_nothing_else_changed():
    rows, others, _e = _rows()
    year = MT.PRICE_YEAR
    want = f"medical-care price index {BM.SOURCE_PRICE_YEAR} to {year}"
    priced = [r for r in rows if r["decision"].startswith("carrier_brca2_pancreas_") and r["decision"] != "carrier_brca2_pancreas_no_screening"]
    assert len(priced) == 6
    for r in [*priced, *others]:
        names = [i["name"] for i in r["inputs"]]
        assert want in names, r.get("decision") or r.get("key")
        assert next(i for i in r["inputs"] if i["name"] == want)["value"] == pytest.approx(MT.price_factor(BM.SOURCE_PRICE_YEAR), abs=1e-4)
    none = next(r for r in rows if r["decision"] == "carrier_brca2_pancreas_no_screening")
    assert none["nmb"] == 0.0 and none["health"]["dcost_2019"] == 0.0         # the selected row is $0 and does not move


def test_at_the_sources_own_price_year_the_row_is_exactly_what_it_was(monkeypatch):
    """With the engine's price year set to 2019 the factor is 1 and every figure is the one v1.11 printed: the repair restates, it changes nothing else."""
    monkeypatch.setattr(MT, "PRICE_YEAR", 2019)
    rows, others, _e = _rows()
    for name, dq, dc, _f in BM.pancreas_strategies(45.0):
        row = next(r for r in rows if r["decision"] == f"carrier_brca2_pancreas_{_slug(name)}")
        assert row["nmb"] == pytest.approx(dq * WTP - dc, abs=0.01)
    assert not any(i["name"].startswith("medical-care price index") for r in rows for i in r["inputs"])


@pytest.mark.parametrize("age", [40.0, 45.0, 49.0])
def test_a_cost_input_that_names_its_year_always_comes_with_its_restatement(age):
    """The class behind E-100, as far as these rows go: an input whose name says 'YYYY USD' is restated by an input that names that year, wherever the row is built."""
    rows, others, _e = _rows(age)
    for r in [*rows, *others]:
        years = {int(m.group(1)) for i in r["inputs"] for m in [re.search(r"\b(\d{4}) USD\b", i["name"])] if m}
        for y in years:
            if y != MT.PRICE_YEAR:
                assert any(i["name"] == f"medical-care price index {y} to {MT.PRICE_YEAR}" for i in r["inputs"]), (r.get("decision") or r.get("key"), y)
