# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A child never inherits an adult carrier value.

SYNTHETIC TEST FIXTURE -- NOT A REAL PERSON. The rows below are minimal
hand-written candidates; no genome is involved.
"""
from __future__ import annotations

import pytest

from econ import modeled_total as MT

AGES_CHILD = [0, 0.5, 1, 3, 5, 10, 11, 15, 17, 17.9]


def _build(gene, sex, age, coi="BreastOvarian"):
    cand = [dict(kind="coi", gene=gene, label=f"{gene} pathogenic (ClinVar)",
                 clinical_state="pathogenic", coi_key=coi,
                 economic_pathway_id="x")]
    return MT.build(disease_rows=[], fwe_rows=[], pgx_table={},
                    evidence_haircut=lambda c: 1.0, wtp=1e5, test_cost=599.0,
                    alt_wtp=None, sex=sex, age=age, carrier_candidates=cand)


@pytest.mark.parametrize("gene,coi", [("BRCA1", "BreastOvarian"),
                                      ("PALB2", "BreastOvarian"),
                                      ("MLH1", "ColorectalLynch"),
                                      ("LDLR", "FH")])
@pytest.mark.parametrize("sex", ["female", "male"])
@pytest.mark.parametrize("age", AGES_CHILD)
def test_no_carrier_decision_is_priced_for_a_child(gene, coi, sex, age):
    out = _build(gene, sex, age, coi)
    # no value from a source that models an ADULT identified young is priced for a child; a value built FOR a child
    # (pediatric registry, carrier_ped_*) is a different decision and may be
    assert not [d for d in out["decisions"] if str(d["decision"]).startswith("carrier_")
                and not str(d["decision"]).startswith("carrier_ped_")], (gene, sex, age)
    registry = [d for d in out["decisions"] if str(d["decision"]).startswith("carrier_ped_")]
    pedi = [e for e in out["excluded"] if e.get("code") == MT.CODE_PEDIATRIC]
    if registry:                       # priced by a child-built value: the refusal would contradict it
        assert not pedi, (gene, sex, age)
    else:
        assert len(pedi) == 1, (gene, sex, age, out["excluded"])
        assert "child" in pedi[0]["reason"]


def test_the_exclusion_is_not_a_dollar_zero():
    out = _build("BRCA1", "female", 0.5)
    assert not out["decisions"]
    assert all(d.get("nmb") is None or d.get("nmb") != 0 for d in out["decisions"])


def test_an_adult_is_unchanged():
    out = _build("BRCA1", "female", 18)
    assert [d for d in out["decisions"] if d["decision"] == "carrier_hboc"]
    assert not [e for e in out["excluded"] if e.get("code") == MT.CODE_PEDIATRIC]


def test_unknown_age_is_not_treated_as_a_child():
    out = _build("BRCA1", "female", None)
    assert not [e for e in out["excluded"] if e.get("code") == MT.CODE_PEDIATRIC]


@pytest.mark.parametrize("sex", ["female", "male"])
@pytest.mark.parametrize("age", [0, 0.5, 3, 10, 17])
def test_a_child_brca1_finding_still_shows_the_relatives_value_apart_from_the_child(sex, age):
    out = _build("BRCA1", sex, age)
    rows = [o for o in out["other_beneficiaries"] if o["key"] == "carrier_hboc_cascade_child"]
    assert len(rows) == 1
    o = rows[0]
    assert "not the child" in o["beneficiary"]
    assert o["code"] == "OTHER_BENEFICIARY_CHILD_PROBAND"
    assert o["status"] == MT.STATUS_MODELLED               # research, never evidence
    assert any("child proband" in i["name"] for i in o["inputs"])
    # and the child's own value stays deferred
    assert not [d for d in out["decisions"] if d["decision"].startswith("carrier_")]


def test_the_relatives_value_never_enters_a_total_for_a_child():
    out = _build("BRCA1", "female", 2)
    assert (out["evidence_supported_value"] or 0) == 0
    assert (out["research_value"] or 0) == 0


def test_an_adult_does_not_get_the_child_proband_row():
    out = _build("BRCA1", "female", 40)
    assert not [o for o in out["other_beneficiaries"] if o["key"].endswith("_cascade_child")]
