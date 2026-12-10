# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""G6PD's X copies and what they say about sex (E-844). SYNTHETIC FILES, NOT REAL PEOPLE.

CPIC's G6PD table is read by allele; the same allele gives a homozygous female and a hemizygous male the same phenotype, so a single-letter genotype needs no sex.
A heterozygous X position shows two X chromosomes. The phenotype and diplotype fields are untouched; two descriptive fields are added.
"""
from __future__ import annotations

import pytest

from pgx import drug_phenotypes as D

pysam = pytest.importorskip("pysam")
from tests.unit.test_pgx_drug_phenotypes_d_a_308 import _gvcf  # noqa: E402

A_MINUS = "A- 202A_376G"
REF = "B (reference)"


def test_one_copy_is_stated_as_one_copy_and_needs_no_sex(tmp_path):
    r = D.call_gene("G6PD", None, _gvcf(tmp_path, "G6PD", A_MINUS, None, name="m"))
    assert r["x_copies"] == 1 and r["phenotype"] == "Deficient" and "does not depend on sex" in r["sex_basis"]


def test_two_identical_copies_need_no_sex_either(tmp_path):
    r = D.call_gene("G6PD", None, _gvcf(tmp_path, "G6PD", A_MINUS, A_MINUS, name="f"))
    assert r["x_copies"] == 2 and r["phenotype"] == "Deficient" and "does not depend on sex" in r["sex_basis"]


def test_a_heterozygous_x_position_shows_two_x_chromosomes(tmp_path):
    r = D.call_gene("G6PD", None, _gvcf(tmp_path, "G6PD", A_MINUS, REF, name="h"))
    assert r["x_copies"] == 2 and r["phenotype"] == "Variable" and "two X chromosomes" in r["sex_basis"]
    assert "not a sex call" in r["sex_basis"]


def test_the_phenotype_is_the_same_whether_a_single_letter_is_read_as_one_copy_or_two():
    names = [a for a in D._functions()["G6PD"]]
    assert names
    for a in names:
        assert D.g6pd_phenotype(a) == D.g6pd_phenotype(a, a), a


def test_only_g6pd_gets_the_new_fields(tmp_path):
    r = D.call_gene("NAT2", None, None)
    assert "sex_basis" not in r and "x_copies" not in r
