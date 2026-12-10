# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""SLCO1B1 results use CPIC's own 2022 phenotype names, and name the right tier (E-456).

CPIC's tables, retrieved 2026-11-30 (api.cpicpgx.org/v1): `gene_result?genesymbol=eq.SLCO1B1` is the permitted
vocabulary (336 bytes, SHA-256 da6bed905fb17b3fb10be42164ab0f10288c97983e08260ac2ecfbf603d2f565) and
`diplotype?genesymbol=eq.SLCO1B1` the answers (45,012 bytes, 11ad614093706ccb44d7b66f28ef3401e81bd08edcd07769f93335841d0bd2d1).
The files were deleted after use; the answers are pinned here, not vendored.

The 2022 statin guideline (Cooper-DeHoff, PMID 35152405) dropped metabolizer language for Increased / Normal /
Decreased / Poor Function. The engine still carried the pre-2022 names AND carried them a tier out, so a *5/*5 homozygote
-- CPIC Poor Function, the highest myopathy risk this gene calls -- read "Decreased Function (PM-like)", and a *1/*5
heterozygote -- CPIC Decreased Function -- read "Intermediate Function (IM-like)".

SYNTHETIC TEST FIXTURE -- NOT A REAL PERSON. Genotypes are hand-written frames; no genome is involved.
"""
from __future__ import annotations

import pandas as pd
import pytest

import pgx.core as pc

#: CPIC `gene_result.result` for SLCO1B1, the whole permitted vocabulary.
CPIC_VOCABULARY = {"Increased Function", "Normal Function", "Decreased Function", "Poor Function",
                   "Possible Decreased Function", "Indeterminate"}

#: CPIC `diplotype.generesult`, by the rs4149056 genotype that produces the diplotype on this panel.
CPIC = {"TT": ("*1/*1", "Normal Function"), "TC": ("*1/*5", "Decreased Function"), "CC": ("*5/*5", "Poor Function")}


def _call(genotype: str) -> dict:
    frame = pd.DataFrame.from_dict({"rs4149056": {"genotype": genotype}, "rs2306283": {"genotype": "AA"}}, orient="index")
    return pc._analyze_gene("SLCO1B1", pc.GENES["SLCO1B1"], frame)


@pytest.mark.parametrize(("genotype", "diplotype", "result"), [(g, *v) for g, v in CPIC.items()], ids=list(CPIC))
def test_each_diplotype_this_panel_can_call_gives_cpics_own_result(genotype, diplotype, result):
    r = _call(genotype)
    assert r["phenotype"] == result, f"{diplotype}: program {r['phenotype']!r}, CPIC {result!r}"
    assert not r["indeterminate"] and r["call_status"] == pc.CALL_COMPLETE


def test_every_name_this_gene_can_print_is_one_cpic_publishes():
    labels = {b[1] for b in pc.GENES["SLCO1B1"]["phenotype_bins"]}
    assert labels <= CPIC_VOCABULARY, f"not CPIC's own names: {sorted(labels - CPIC_VOCABULARY)}"
    assert "Metabolizer" not in " ".join(labels) and "-like" not in " ".join(labels)


def test_the_increased_function_band_exists_and_is_declared_unreachable_until_its_site_is_typed():
    # *14 and *20 are CPIC's increased-function alleles; each needs rs11045819 as well as rs2306283, and this panel
    # types only the second, so the band must be present (a result CPIC publishes) and declared out of reach.
    assert "Increased Function" in {b[1] for b in pc.GENES["SLCO1B1"]["phenotype_bins"]}
    assert "IF" in pc.unreachable_phenotypes(pc.GENES["SLCO1B1"])
    assert "rs11045819" not in {v["rsid"] for v in pc.GENES["SLCO1B1"]["variants"]}
    assert "IF" in _call("TT")["unreachable_phenotypes"]


def test_every_band_has_a_statin_recommendation_so_no_call_prints_without_one():
    codes = {b[2] for b in pc.GENES["SLCO1B1"]["phenotype_bins"]}
    for drug in pc.GENES["SLCO1B1"]["drug_recs"]:
        assert codes <= set(drug) - {"drug"}, f"{drug['drug']} has no line for {sorted(codes - set(drug))}"


def test_the_guideline_line_cites_the_2022_statin_guideline_and_the_name_source():
    g = pc.GENES["SLCO1B1"]["cpic_guideline"]
    assert "Cooper-DeHoff 2022" in g and "35152405" in g and "gene_result" in g
