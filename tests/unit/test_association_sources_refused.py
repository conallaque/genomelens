# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""§19: three more curated rows whose sources measure a risk, not a remedy.

IL28B (50,000 USD), exercise response (12,000 USD) and chronotype (6,000 USD)
cited genome-wide association studies. None evaluates the intervention its
row prices, so none can carry an outcome value or a QALY gain; they take the
existing source-genre-mismatch refusal, and the old figure is kept for audit.
Synthetic inputs only.
"""
from __future__ import annotations

import re

import pytest

import econ.health_economics as he


@pytest.fixture(scope="module")
def rows():
    r = he.analyze_health_economics(
        {}, None,
        immunogenetics_result={"available": True, "findings": [
            {"gene": "IL28B", "impact": "favorable", "confidence": "high"}]},
        wellness_result={"predictions": [
            {"category": "Fitness", "trait": "Fitness",
             "result": "reduced response"},
            {"category": "Sleep", "trait": "Sleep",
             "result": "poor sleep efficiency"}]})
    return {(f.get("gene") or f.get("phenotype") or f["finding"]): f
            for f in r["findings_with_economics"]}


@pytest.mark.parametrize("key,old", [("IL28B", 50_000), ("Fitness", 12_000),
                                     ("Sleep", 6_000)])
def test_each_is_refused_with_its_old_figure_kept(rows, key, old):
    f = rows[key]
    assert f["registry_basis"] == "source-genre-mismatch"
    assert f["curated_outcome_value"] == old
    assert re.search(r"PMID:\d{7,8}", f["src"])


def test_the_canonical_set_refuses_all_three(rows):
    from econ.qualified_surface import collect
    from econ.result_qualification import ResultQualification as R
    q = collect(economics_result={"findings_with_economics":
                                  list(rows.values())})
    offsets = [x for x in q.results if x.quantity == "EXPECTED_COST_OFFSET"]
    assert len(offsets) == 3
    assert all(x.value is None and x.qualification.status is R.REFUSED
               for x in offsets)
