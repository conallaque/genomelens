# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""MSH6 and PMS2, women: gynecological risk reduction from Wright 2021
(PMID 34499134, eTable 4), added beside the finding's own colorectal row.
Synthetic inputs only."""
from __future__ import annotations

import pytest

from econ import modeled_total as MT
from econ.value_of_information import _evidence_haircut

WTP = 100_000.0


def _row(gene):
    return {"kind": "coi", "gene": gene, "label": f"{gene} Lynch syndrome variant",
            "coi_key": "Colorectal", "condition": "Colorectal",
            "econ_inert": False}


def _cv(key):
    (cv,) = [c for c in MT.CARRIER_VALUES if c.key == key]
    return cv


@pytest.mark.parametrize("gene,key,dq,dc,max_age", [
    ("MSH6", "carrier_msh6_gyn", 22.49 - 21.72, 15_302.99 - 19_308.78, 40.0),
    ("PMS2", "carrier_pms2_gyn", 23.04 - 22.82, 4_470.24 - 4_676.97, 50.0),
])
def test_the_value_is_the_etable_difference_times_uptake(gene, key, dq, dc,
                                                         max_age):
    cv = _cv(key)
    (_a, q, c), = cv.rows
    assert q == pytest.approx(dq, abs=0.005) and c == pytest.approx(dc, abs=0.01)
    assert cv.max_age == max_age and cv.routes is False
    out, excluded, routed, _ = MT.carrier_rows([_row(gene)], wtp=WTP,
                                               sex="female", age=30)
    (r,) = [x for x in out if x["decision"] == key]
    share = 32 / 65
    want = round(share, 3) * (q * WTP - c * MT.price_factor(2020))
    assert r["nmb"] == pytest.approx(want, abs=0.01)
    assert r["if_exposed_status"] == MT.STATUS_MODELLED
    # the colorectal side is priced beside it by its own lifetime carrier
    # row (2026-09-26 adjudication), which is what routes the pool row
    assert {x["decision"] for x in out} == {key, f"carrier_lynch_{gene.lower()}_female"}
    assert not excluded


@pytest.mark.parametrize("gene,age", [("MSH6", 41), ("PMS2", 51)])
def test_no_value_after_the_strategy_age(gene, age):
    out, excluded, routed, _ = MT.carrier_rows([_row(gene)], wtp=WTP,
                                               sex="female", age=age)
    assert not [x for x in out if x["decision_key"] == "gynecologic_risk_reduction"]
    assert not excluded


# ages at which each gene's colonoscopy protocol runs inside the ten-year
# window (MSH6 from 35, PMS2 from 40): before it, the pool prices nothing
# (round 8, W1), which is not what this test is about
@pytest.mark.parametrize("gene,age", [("MSH6", 30), ("PMS2", 35)])
def test_men_get_no_gynaecological_row_and_keep_the_colorectal_one(gene, age):
    out, excluded, routed, _ = MT.carrier_rows([_row(gene)], wtp=WTP,
                                               sex="male", age=age)
    assert {x["decision"] for x in out} == {f"carrier_lynch_{gene.lower()}_male"}
    assert not excluded
    built = MT.build(disease_rows=[_row(gene)], fwe_rows=[], pgx_table={},
                     evidence_haircut=_evidence_haircut, wtp=WTP,
                     test_cost=599.0, sex="male", age=age)
    # the pool row is counted by the lifetime decision, never refused
    assert all(e.get("method") == "COUNTED_ELSEWHERE" for e in built["excluded"]
               if e["label"] == f"{gene} Lynch syndrome variant")
    assert f"carrier_lynch_{gene.lower()}_male" in {
        d["decision"] for d in built["decisions"]}


def test_the_gynaecological_row_is_added_beside_the_colorectal_row():
    kw = dict(disease_rows=[_row("MSH6")], fwe_rows=[], pgx_table={},
              evidence_haircut=_evidence_haircut, wtp=WTP, test_cost=599.0,
              age=30)
    her = MT.build(**kw, sex="female")
    him = MT.build(**kw, sex="male")
    (d,) = [x for x in her["decisions"] if x["decision"] == "carrier_msh6_gyn"]
    assert d["status"] not in MT.EVIDENCE_SUPPORTED
    # the colorectal lifetime row is research too since the comparator
    # (surveillance against none) is a named assumption (review 2026-09-28);
    # it differs by sex, so the difference is the gynecological row plus it
    crc = lambda o: sum(float(x["nmb"] or 0) for x in o["decisions"]
                        if x["decision"].startswith("carrier_lynch_msh6"))
    assert not any(x["decision"] == "carrier_msh6_gyn" for x in him["decisions"])
    assert her["research_value"] - him["research_value"] == pytest.approx(
        d["nmb"] + crc(her) - crc(him), abs=0.01)
