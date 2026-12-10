# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""§19: the detoxification rows carried values their sources cannot carry.

NAT2, PON1 and GSTT1 booked 35,000 / 15,000 / 6,000 USD and 0.60 / 0.30 /
0.10 QALY to every carrier of a common genotype -- NAT2 slow acetylation is
about 40% of people -- and their cited sources are an association study, a
review and association meta-analyses. None evaluates the intervention the
row prices. On a synthetic profile the three rows put 343 million USD of
modeled savings into the payer projection. They now take the existing
source-genre-mismatch refusal. Synthetic inputs only.
"""
from __future__ import annotations

import re

import pytest

import econ.health_economics as he

DETOX = {"available": True, "findings": [
    {"gene": "NAT2", "result": "Slow acetylator", "confidence": "high"},
    {"gene": "PON1", "result": "Reduced activity"},
    {"gene": "GSTT1", "result": "Null genotype"}]}


@pytest.fixture(scope="module")
def res():
    return he.analyze_health_economics({}, None, detox_result=DETOX)


def test_each_row_is_refused_and_keeps_its_old_figure_for_audit(res):
    rows = {r["gene"]: r for r in res["findings_with_economics"]}
    assert set(rows) == {"NAT2", "PON1", "GSTT1"}
    for gene, r in rows.items():
        assert r["registry_basis"] == "source-genre-mismatch", gene
        assert r["curated_outcome_value"] == \
            he.DETOX_ECONOMICS[gene]["outcome_value"]
        assert re.search(r"PMID:\d{7,8}", r["src"]), gene


def test_the_canonical_set_refuses_them(res):
    from econ.qualified_surface import collect
    from econ.result_qualification import ResultQualification as R
    got = [x for x in collect(economics_result=res).results
           if x.quantity in ("EXPECTED_COST_OFFSET", "NPV_BENEFIT_MINUS_SPEND")]
    assert len(got) == 6
    assert all(x.value is None and x.qualification.status is R.REFUSED
               for x in got)


def test_the_payer_projection_no_longer_carries_them(res):
    # None, not 0: nothing was projected, which is not a projection of $0.
    assert res["payer_impact"]["total_benefit"] is None
    assert "not valued" in res["payer_impact"]["summary"]


def test_the_table_prints_no_figure_for_them(res):
    from report.renderers import build_economics_html
    html = build_economics_html(res)
    text = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html))
    for v in ("35,000", "15,000", "6,000", "33,082"):
        assert v not in text, v
    assert text.count("not valued") >= 3
