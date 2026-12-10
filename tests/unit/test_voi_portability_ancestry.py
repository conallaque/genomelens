# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The value-of-information portability correction uses the ancestry section's PCA call.

SYNTHETIC INPUTS -- NOT A REAL PERSON.

It read `economics_result["ancestry"]`, a key nothing writes, so the European default was used for everyone (found
2026-11-12). The correction's inputs stay illustrative (a 90th-percentile score against a 6% prevalence).
"""
from __future__ import annotations

import pytest

from econ.voi.value_of_information import portability_ancestry


@pytest.mark.parametrize("pop,key", [("EUR", "european"), ("AFR", "african"), ("EAS", "east_asian"),
                                     ("SAS", "south_asian"), ("AMR", "hispanic_latino")])
def test_a_pca_call_maps_to_its_portability_factor(pop, key):
    assert portability_ancestry({"available": True, "primary_population": pop, "ambiguous": False}) == key


@pytest.mark.parametrize("result", [
    None, {}, {"available": False, "primary_population": "AFR"},
    {"available": True, "primary_population": "AFR", "ambiguous": True},
    {"available": True, "primary_population": None, "ancestry_call_suppressed": True},
    {"available": True, "primary_population": "XYZ"},
])
def test_no_call_keeps_the_labeled_default(result):
    assert portability_ancestry(result) is None


_ECON = {"findings_with_economics": [
    {"finding": "BRCA2 pathogenic", "category": "Genotype", "confidence": "high", "coi_key": "BreastOvarian"}]}


def _inputs(ancestry_result):
    from econ.voi.value_of_information import analyze_value_of_information
    out = analyze_value_of_information(_ECON, ancestry_result=ancestry_result, input_type="chip", n_mc=200, seed=7)
    return out["genomic_corrections"]["inputs"]


def test_the_correction_uses_the_pca_call_and_says_so():
    inp = _inputs({"available": True, "primary_population": "AFR", "ambiguous": False})
    assert inp["ancestry"] == "african" and inp["ancestry_provenance"] == "observed"


def test_without_a_call_the_default_is_labeled_a_default():
    inp = _inputs(None)
    assert inp["ancestry"] == "european" and inp["ancestry_provenance"] != "observed"
