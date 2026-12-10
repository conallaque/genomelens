# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""CYP2B6 joins the definition-called genes: its pair is named from CPIC's own definitions, phasing settles it where the genome allows, and otherwise the most likely pair is named, labeled Estimated (ledger E-902, 2026-12-05). SYNTHETIC genomes."""
from __future__ import annotations

import json
from pathlib import Path

import pytest

from pgx import definition_calls as C
from pgx import drug_phenotypes as D
from pgx import pair_estimate as E

pysam = pytest.importorskip("pysam")
ROOT = Path(__file__).resolve().parents[2]


def _call(tmp_path, a, b):
    from tests.unit._pgx_definition_fixtures import synthetic_reader
    C.set_ancestry("EUR")
    try:
        return D.call_gene("CYP2B6", None, synthetic_reader(tmp_path, "CYP2B6", a, b, "".join(ch for ch in f"B6{a}{b}" if ch.isalnum())))
    finally:
        C._ANCESTRY.update(set=False, superpopulation=None)


def test_cyp2b6_is_in_the_definitions_and_the_frequency_table():
    defs = json.loads((ROOT / "data" / "pgx_definitions" / "allele_definitions.json").read_text())["genes"]
    assert "CYP2B6" in defs and "*6" in defs["CYP2B6"]["alleles"] and defs["CYP2B6"]["diplotype_phenotype"]
    assert "*6" in E._freqs("CYP2B6") and "*1" in E._freqs("CYP2B6")
    assert D.DEFINITION_CALLED == ("CYP2B6",)


def test_a_pair_the_sites_settle_is_named_without_an_estimate(tmp_path):
    got = _call(tmp_path, "*2", "*6")
    assert got["diplotype"] == "*2/*6" and not got.get("diplotype_estimated") and "estimated_pair" not in got


def test_516_and_785_both_het_name_the_likely_pair_because_both_pairs_give_the_same_phenotype(tmp_path):
    got = _call(tmp_path, "*1", "*6")        # *1/*6 or *4/*9: the phased panel puts the first at 63 to 78 percent, under 80, but both are Intermediate Metabolizers, so the drug row is the same either way
    assert got["alternatives"] == ["*1/*6", "*4/*9"] and got["diplotype"] == "*1/*6" and got["diplotype_estimated"] is True
    assert got["estimated_pair"]["confidence"] == "Low" and 0.5 < got["estimated_pair"]["share"] < 0.8
    assert "same phenotype either way" in got["note"] and got["note"].count("Estimated,") >= 1 and "phased population haplotypes" in got["note"]


def test_the_two_hybrid_alleles_are_listed_as_unread_not_called():
    defs = json.loads((ROOT / "data" / "pgx_definitions" / "allele_definitions.json").read_text())["genes"]["CYP2B6"]["alleles"]
    assert not defs["*29"]["sites"] and not defs["*30"]["sites"]          # CYP2B7::CYP2B6 hybrids have no defining position; they need a structural read
