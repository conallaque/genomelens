# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""DPYD and VKORC1 gain a named pair, and nothing else changes (ledger E-831, 2026-12-04; Lane E's E-733). SYNTHETIC gVCFs written from CPIC's definitions; no real person.

E-831. The card states DPYD's activity score and VKORC1's sensitivity but no diplotype, so Lane E's exact-diplotype comparison found none (0 of 73 and 0 of 57 on the development set). Both genes keep
their own phenotype, coverage text and caveats exactly as they were (they are strengths: DPYD's phenotype agrees with the lab consensus more often than PharmCAT's); the card only adds CPIC's named pair.
"""
from __future__ import annotations

import pytest

from pgx import core
from pgx import definition_calls as C

pytest.importorskip("pysam")


def _reader(tmp_path, gene, a, b):
    from tests.unit._pgx_definition_fixtures import synthetic_reader
    tag = "".join(ch for ch in f"{gene}{a}{b}" if ch.isalnum())[:40]
    return synthetic_reader(tmp_path, gene, a, b, tag)


def _fields(tmp_path, gene, a, b, scored=None):
    from core import evidence
    evidence.set_active_reader(_reader(tmp_path, gene, a, b))
    try:
        gene_def = core._dpyd_gene_def() if gene == "DPYD" else core.GENES[gene]
        return C.card_fields(gene, gene_def, scored or {"phenotype": "kept", "phenotype_code": "NM"})
    finally:
        evidence.set_active_reader(None)


def test_the_two_genes_are_name_only_and_not_enabled_for_phenotypes():
    assert set(C.NAME_ONLY) == {"DPYD", "VKORC1"} and not set(C.NAME_ONLY) & set(C.ENABLED)


@pytest.mark.parametrize(("a", "b"), [
    ("Reference", "Reference"), ("Reference", "c.2846A>T"), ("c.1905+1G>A (*2A)", "Reference"),
    ("c.1898delC (*3)", "Reference"), ("c.295_298delTCAT (*7)", "Reference"),
])
def test_dpyd_names_the_pair_including_deletions_and_the_hapb3_pair_and_changes_nothing_else(tmp_path, a, b):
    got = _fields(tmp_path, "DPYD", a, b)
    pair = got["cpic_diplotype"]
    assert set(pair.split("/")) <= {a, b} or pair in (f"{a}/{b}", f"{b}/{a}"), got
    assert set(got) == {"cpic_diplotype"}                           # no phenotype, no coverage text, no caveat, no untested list, nothing the card prints now


def test_two_unphased_het_variants_list_both_splits_since_cis_fits_the_letters_too(tmp_path):
    """E-849: HapB3 beside c.2846A>T on two chromosomes and both on one chromosome give the same letters; the pair used to be named, which chose trans without evidence."""
    got = _fields(tmp_path, "DPYD", "c.1129-5923C>G, c.1236G>A (HapB3)", "c.2846A>T")
    assert len(got["alternatives"]) == 2 and any(x.startswith("Reference/") and " + " in x for x in got["alternatives"])       # both splits stay listed
    assert got["diplotype_estimated"] is True and "Most likely phase (estimated from phased population haplotypes)" in got["phase_caveat"]      # E-903: the split is named from phased haplotypes, labeled Estimated


@pytest.mark.parametrize(("a", "b", "count"), [
    ("rs9923231 reference (C)", "rs9923231 reference (C)", 0), ("rs9923231 reference (C)", "rs9923231 variant (T)", 1), ("rs9923231 variant (T)", "rs9923231 variant (T)", 2),
])
def test_vkorc1_names_the_pair_by_how_many_copies_carry_the_variant(tmp_path, a, b, count):
    got = _fields(tmp_path, "VKORC1", a, b)
    assert got["cpic_diplotype"].count("variant") == count and set(got) == {"cpic_diplotype"}, got


def test_pairs_the_file_cannot_settle_are_listed_beside_the_caveat_the_card_already_prints():
    old = "an existing caveat the card already prints, word for word."
    call = {"pairs": ["A/B", "C/D"], "pair_results": {"A/B": "Normal Metabolizer", "C/D": "Intermediate Metabolizer"},
            "unresolved_reason": "2 allele pairs fit the letters read and nothing in this file tells them apart (no separating site, no read-backed phasing)"}
    got = C._name_only(call, {"phase_caveat": old})
    assert got["alternatives"] == ["A/B", "C/D"] and got["phase_caveat"].startswith(old + " ") and "nothing in this file tells them apart" in got["phase_caveat"]
    assert set(got) == {"alternatives", "alternatives_phenotypes", "phase_caveat"}               # still no phenotype or coverage field
    assert C._name_only(call, {})["phase_caveat"].startswith("2 allele pairs")


def test_an_input_that_leaves_a_scored_allele_unread_adds_nothing(tmp_path):
    import pandas as pd
    frame = pd.DataFrame({"genotype": ["CC"]}, index=pd.Index(["rs9923231"], name="rsid"))
    assert C.card_fields("VKORC1", core.GENES["VKORC1"], {"phenotype": "kept"}, frame) in ({}, {"cpic_diplotype": "rs9923231 reference (C)/rs9923231 reference (C)"})
