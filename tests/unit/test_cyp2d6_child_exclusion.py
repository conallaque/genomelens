# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""CYP2D6 in a child is actionable, with no economic value established.

SYNTHETIC TEST FIXTURE -- NOT A REAL PERSON.
"""
from __future__ import annotations

import pytest

import econ.health_economics as he
from econ import modeled_total as MT

PGX_PM = {"CYP2D6": {"phenotype": "Poor Metabolizer", "confidence": "high"}}


@pytest.fixture(scope="module")
def fwe():
    return he.analyze_health_economics({"pgx_summary": PGX_PM}, None)["findings_with_economics"]


def _build(fwe, age, **kw):
    return MT.build(disease_rows=[], fwe_rows=fwe, pgx_table={},
                    evidence_haircut=lambda c: 1.0, wtp=1e5, test_cost=599.0,
                    alt_wtp=None, sex="male", age=age, pgx_called=["CYP2D6"], **kw)


@pytest.mark.parametrize("age", [0, 1, 3, 5, 10, 11, 15, 17])
def test_a_child_gets_an_exclusion_not_a_priced_or_zero_row(fwe, age):
    out = _build(fwe, age)
    assert not [d for d in out["decisions"] if "opioid" in str(d["decision"])
                or "antidepressant" in str(d["decision"])], out["decisions"]
    ex = [e for e in out["excluded"] if e.get("code") == MT.CODE_PEDIATRIC_PGX]
    assert ex and "child" in ex[0]["reason"]
    assert "under 12" in ex[0]["reason"]


def test_an_adult_poor_metabolizer_still_reaches_the_measured_null(fwe):
    out = _build(fwe, 50)
    k = {d["decision"]: d for d in out["decisions"]}
    assert k["opioid_analgesia"]["status"] == MT.STATUS_NULL
    assert not [e for e in out["excluded"] if e.get("code") == MT.CODE_PEDIATRIC_PGX]


def test_unknown_age_is_not_a_child(fwe):
    out = _build(fwe, None)
    assert not [e for e in out["excluded"] if e.get("code") == MT.CODE_PEDIATRIC_PGX]


def test_the_cyp2d6_full_gene_assay_is_not_claimed_as_replaced():
    from econ.test_substitution import substitution_value
    for reads in (False, True):
        v = substitution_value(input_type="wgs", has_reads=reads)
        assert all(t["cpt"] != "81226" for t in v["tests"])
    # 2026-10-20: a BAM alone no longer claims the HLA assay either; only a run that typed HLA from the reads does
    assert substitution_value(input_type="wgs", has_reads=True)["total_usd"] == 990.60
    assert substitution_value(input_type="wgs", has_reads=True, performed={"81379"})["total_usd"] == 1325.98
    assert substitution_value(input_type="wgs", has_reads=False, performed={"81379"})["total_usd"] == 990.60   # needs the reads too
