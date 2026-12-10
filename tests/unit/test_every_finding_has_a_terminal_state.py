# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""INVARIANT: every reportable ClinVar P/LP finding ends in a visible economic
state -- priced, or an explicit unvalued row -- and none disappears.

SYNTHETIC TEST FIXTURE -- NOT A REAL PERSON. Findings are hand-written dicts
passed through the real classifier and collector.
"""
from __future__ import annotations

import pytest

from econ import value_of_information as voi
from risk import clinical_variants as cv

GENES = {  # gene -> (zygosity) chosen to land in every bucket
    "BRCA1": "heterozygous",      # actionable (ACMG, AD)
    "HEXA": "homozygous",         # affected
    "CFTR": "heterozygous",       # carrier (recessive, one hit)
    "GBA": "heterozygous", "PAH": "heterozygous", "HBB": "heterozygous",
    "GALT": "heterozygous", "ASPA": "heterozygous", "MEFV": "heterozygous",
    "SMPD1": "heterozygous",      # 8 carriers: more than the old cap of six
    "COL4A5": "hemizygous", "BTK": "hemizygous",     # X-linked
    "ZZZ1": "heterozygous",       # unknown inheritance
}


def _f(gene, zyg):
    return {"chrom": "1", "pos": 100 + hash(gene) % 1000, "ref": "C", "alt": "T",
            "gene": gene, "condition": "Some condition", "sig": "Pathogenic",
            "significance": "Pathogenic", "stars": 2,
            "vc": "single_nucleotide_variant", "is_vus": 0, "zygosity": zyg,
            "allele_fraction": None, "depth": None}


@pytest.fixture(scope="module")
def run():
    fs = [_f(g, z) for g, z in GENES.items()]
    r = cv._classify(fs, len(fs), "male")
    r["available"] = True
    unvalued: list = []
    rows = voi._collect({}, r, None, unvalued)
    return r, rows, unvalued


def test_every_classified_gene_is_priced_or_listed(run):
    r, rows, unvalued = run
    # a gene with a registered X-linked model is handed to the modeled total
    # as a candidate, which prices or excludes it (tests/unit/test_alport_pathway.py)
    handed = {c["gene"] for c in voi._xlinked_candidates(r)}
    accounted = (handed | {str(x.get("gene", "")).upper() for x in rows}
                 | {str(u.get("gene", "")).upper() for u in unvalued if u.get("gene")}
                 | {str(u.get("label", "")).split(" ")[0].upper() for u in unvalued})
    missing = [f["gene"] for f in r["findings"] if f["gene"].upper() not in accounted]
    assert not missing, f"findings with no terminal economic state: {missing}"


def test_more_than_six_carriers_are_all_listed(run):
    r, rows, unvalued = run
    carriers = {f["gene"] for f in r["buckets"]["carrier"]}
    assert len(carriers) >= 7
    listed = {u["label"].split(" ")[0] for u in unvalued
              if "carrier" in u.get("label", "")}
    assert carriers <= listed


def test_each_unvalued_row_states_a_reason(run):
    _, _, unvalued = run
    assert unvalued
    assert all(len(str(u.get("reason", ""))) > 40 for u in unvalued)
