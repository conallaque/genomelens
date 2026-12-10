# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""CYP2D6: absence of supported variants is not a normal call, and the
structural classes SNV data cannot see are stated on every result.

SYNTHETIC TEST FIXTURE -- NOT A REAL PERSON. Genotypes are minimal hand-written
frames; no genome is involved.
"""
from __future__ import annotations

import pandas as pd
import pytest

import pgx.core as pc

IMPACT_SITES = ("rs3892097", "rs1065852", "rs28371725")
TAG_SITES = ("rs16947", "rs1135840")


def _r(genotypes):
    df = pd.DataFrame.from_dict({k: {"genotype": v} for k, v in genotypes.items()},
                                orient="index")
    return pc._analyze_gene("CYP2D6", pc.GENES["CYP2D6"], df)


def test_only_the_tag_sites_typed_is_not_a_normal_metabolizer():
    r = _r({"rs16947": "GG", "rs1135840": "CC"})      # zero-impact tags only
    assert r["phenotype_code"] != "NM"
    assert r["phenotype_code"] == "IND"
    assert r["call_status"] == pc.CALL_PARTIAL
    assert set(r["untyped_required_sites"]) == set(IMPACT_SITES)
    assert r["activity_score"] is None


def test_one_impact_site_typed_and_clean_is_still_not_normal():
    r = _r({"rs3892097": "CC", "rs16947": "GG"})
    assert r["phenotype_code"] == "IND"
    assert r["call_status"] == pc.CALL_PARTIAL
    assert "rs1065852" in r["untyped_required_sites"]


def test_every_impact_site_typed_and_clean_is_normal_but_cnv_unresolved():
    r = _r({"rs3892097": "CC", "rs1065852": "GG", "rs28371725": "CC"})
    assert r["phenotype_code"] == "NM"
    assert r["call_status"] == pc.CALL_COMPLETE
    assert r["structural_status"] == pc.STRUCTURAL_UNRESOLVED
    assert any("deletion" in x for x in r["structural_unresolved"])
    assert "UM" in r["ceiling_disclosure"]


def test_a_found_star4_homozygote_is_poor_even_with_sites_untyped():
    r = _r({"rs3892097": "TT"})
    assert r["phenotype_code"] == "PM"
    assert r["call_status"] == pc.CALL_PARTIAL       # still flagged partial
    assert r["structural_status"] == pc.STRUCTURAL_UNRESOLVED


def test_nothing_typed_is_not_callable():
    r = _r({})
    assert r["phenotype_code"] == "IND"
    assert r["call_status"] == pc.CALL_NONE


@pytest.mark.parametrize("gene", ["CYP2C19", "CYP2C9", "DPYD", "TPMT"])
def test_other_genes_are_not_given_a_structural_flag(gene):
    if gene not in pc.GENES:
        pytest.skip("gene not in this registry")
    spec = pc.GENES[gene]
    assert "structural_unresolved" not in spec
    df = pd.DataFrame.from_dict(
        {v["rsid"]: {"genotype": "AA"} for v in spec["variants"][:1]}, orient="index")
    r = pc._analyze_gene(gene, spec, df)
    assert "structural_status" not in r


def test_the_required_sites_are_real_impact_variants():
    spec = pc.GENES["CYP2D6"]
    byid = {v["rsid"]: v for v in spec["variants"]}
    for rs in spec["required_for_normal"]:
        assert rs in byid and byid[rs]["function_impact"] < 0


def test_a_typed_star10_with_a_required_site_untyped_is_not_normal():
    """*1/*10 reads AS 1.25 (normal) on the typed sites, but rs28371725 is
    untyped and *10/*41 would be intermediate: the normal result is withheld."""
    r = _r({"rs3892097": "CC", "rs1065852": "GA", "rs16947": "GG"})
    assert r["phenotype_code"] == "IND"
    assert r["call_status"] == pc.CALL_PARTIAL
    assert "1.25" in r["incomplete_note"]
    full = _r({"rs3892097": "CC", "rs1065852": "GA", "rs28371725": "CC"})
    assert full["phenotype_code"] == "NM" and full["activity_score"] == 1.25
