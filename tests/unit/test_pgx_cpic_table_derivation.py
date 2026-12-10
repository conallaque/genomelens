# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Where this panel can name the diplotype, the phenotype comes from CPIC's own table (item P1.2).

The table is `data/cpic_cc0/diplotype_tables.json`, built by `tools/builders/build_cpic_diplotype_tables.py` from
api.cpicpgx.org and committed with its retrieval date, each response's SHA-256 and CPIC's own gene version. These tests
read that file, so they check the engine against CPIC's answers rather than against a second copy of the engine's rules.

WHAT THIS GUARDS. A per-SNP activity sum is CPIC's method for three genes only (lookupmethod ACTIVITY_SCORE: CYP2C9,
CYP2D6, DPYD); for the other eighteen CPIC publishes a diplotype table. A sum that agrees today is a property of a small
typed panel, not of the model, and four defects were that gap showing: E-336, E-337, E-455, E-456.

SYNTHETIC TEST FIXTURES -- NOT A REAL PERSON. Genotypes are hand-written frames; no genome is involved.
"""
from __future__ import annotations

import itertools
import json
import re
from pathlib import Path

import pandas as pd
import pytest

import pgx.core as pc
from pgx import cpic_tables as ct

TABLE = json.loads((Path(__file__).resolve().parents[2] / "data/cpic_cc0/diplotype_tables.json").read_text())

#: The genes whose phenotype this panel reads from CPIC's table: each site's plus-strand letters (reference, effect) and
#: whether the case walks its copy number. Every site of the gene is typed in every case, because a gene with an untyped
#: site is one the panel cannot name a diplotype for and `assemble_diplotype` declines (tested below).
#: SLCO1B1's rs2306283 is held at reference: it defines *37, which CPIC gives normal function and which changes no result
#: this panel can reach (*5/*37 is Decreased Function like *1/*5, *37/*37 is Normal like *1/*1), so it carries no CPIC
#: allele name and the diplotype is named from rs4149056 alone.
WIRED = {
    "CYP2C19": {"rs4244285": ("G", "A", True), "rs12248560": ("C", "T", True)},
    "CYP3A5": {"rs776746": ("T", "C", True)},
    "NUDT15": {"rs116855232": ("C", "T", True)},
    "SLCO1B1": {"rs4149056": ("T", "C", True), "rs2306283": ("A", "G", False)},
}

#: CPIC calls these genes by an activity score, which IS the engine's method, so no table answer is substituted.
ACTIVITY_SCORE_GENES = ("CYP2C9", "CYP2D6", "DPYD")


def _call(gene: str, doses: dict[str, int]) -> dict:
    rows = {rsid: {"genotype": ref * (2 - doses.get(rsid, 0)) + alt * doses.get(rsid, 0)}
            for rsid, (ref, alt, _walks) in WIRED[gene].items()}
    return pc._analyze_gene(gene, pc.GENES[gene], pd.DataFrame.from_dict(rows, orient="index"))


def _cases():
    for gene, sites in WIRED.items():
        walked = [r for r, (_ref, _alt, w) in sites.items() if w]
        for combo in itertools.product((0, 1, 2), repeat=len(walked)):
            if sum(combo) <= 2:                     # more than two copies is a phase question, tested separately
                yield gene, dict(zip(walked, combo, strict=True))


CASES = list(_cases())


@pytest.mark.parametrize(("gene", "doses"), CASES, ids=[f"{g} {'-'.join(map(str, d.values()))}" for g, d in CASES])
def test_every_diplotype_this_panel_can_name_gets_cpics_own_answer(gene, doses):
    r = _call(gene, doses)
    diplotype = r.get("cpic_diplotype")
    assert diplotype, f"{gene} {doses}: the panel named no diplotype"
    expected = TABLE["genes"][gene]["diplotypes"][diplotype][0]
    assert r["cpic_result"] == expected
    assert ct.RESULT_CODES[expected] == r["phenotype_code"], (
        f"{gene} {diplotype}: CPIC {expected!r}, program code {r['phenotype_code']!r} ({r['phenotype']!r})")
    assert r["cpic_table_source"].startswith(f"CPIC {gene} diplotype table (version ")


def test_the_engine_reaches_every_result_cpic_lists_for_the_alleles_this_panel_types():
    for gene in WIRED:
        reachable = {TABLE["genes"][gene]["diplotypes"][d][0] for d in
                     {_call(gene, doses).get("cpic_diplotype") for g, doses in CASES if g == gene} if d}
        got = {_call(gene, doses)["phenotype_code"] for g, doses in CASES if g == gene}
        assert got == {ct.RESULT_CODES[r] for r in reachable}, gene


def test_every_phenotype_name_a_wired_gene_can_print_is_one_cpic_publishes_for_it():
    # The check a hand-written label set cannot do for itself, and the one that would have caught E-456's pre-2022 names.
    for gene in WIRED:
        for _max_act, label, code, _cls in pc.GENES[gene]["phenotype_bins"]:
            results = {r for r in ct.vocabulary(gene) if ct.RESULT_CODES.get(r) == code}
            assert results, f"{gene}: band {label!r} ({code}) is not a result CPIC publishes: {sorted(ct.vocabulary(gene))}"


def test_the_name_a_table_derived_call_prints_is_cpics_own_name(gene_results=None):
    """E-275: comparing CODES is what let CYP3A5's "Non-expressor (PM)" and CYP2C19's hyphenated "Ultra-rapid
    Metabolizer (UM)" through. A phenotype name is a key downstream -- the drug-database block matches a guideline's
    entries on it -- so the PRINTED name must be CPIC's own, with any engine wording kept only as a parenthesized
    gloss, which `_pheno_key` strips before matching."""
    strip = lambda t: re.sub(r"\s+", " ", re.sub(r"\([^)]*\)", "", t)).strip().lower()   # noqa: E731 -- report/pages/pgx.py::_pheno_key
    for gene, doses in CASES:
        r = _call(gene, doses)
        if not r.get("cpic_result"):
            continue
        assert strip(r["phenotype"]) == strip(r["cpic_result"]), (
            f"{gene} {r['cpic_diplotype']}: prints {r['phenotype']!r}, CPIC names it {r['cpic_result']!r}; "
            "a guideline entry is matched on this name")


def test_an_activity_score_gene_keeps_its_own_score_because_that_is_cpics_method():
    for gene in ACTIVITY_SCORE_GENES:
        assert ct.lookup_method(gene) == "ACTIVITY_SCORE"
    r = pc._analyze_gene("CYP2C9", pc.GENES["CYP2C9"], pd.DataFrame.from_dict(
        {"rs1799853": {"genotype": "CT"}, "rs1057910": {"genotype": "AA"}, "rs28371686": {"genotype": "CC"}}, orient="index"))
    assert "cpic_diplotype" not in r and r["phenotype_code"] == "IM" and r["activity_score"] == pytest.approx(1.5)


def test_the_panel_refuses_to_name_a_diplotype_it_cannot_settle():
    # Two no-function copies plus two increased-function copies is four: a phase question a diplotype name would answer silently.
    r = _call("CYP2C19", {"rs4244285": 2, "rs12248560": 2})
    assert "cpic_diplotype" not in r and r["phenotype_code"] == "PM", "the scored answer stands where the table cannot be read"
    assert ct.assemble_diplotype("CYP2C19", [{"called": True, "cpic_allele": "*2", "dosage": 1}], ["rs12248560"]) is None
    assert ct.assemble_diplotype("UGT1A1", [{"called": True, "dosage": 1}], []) is None, "no CPIC allele name, no diplotype"
    assert ct.assemble_diplotype("NOT_A_GENE", [{"called": True, "cpic_allele": "*2", "dosage": 1}], []) is None


def test_the_table_records_where_it_came_from_and_what_it_left_out():
    p = TABLE["provenance"]
    assert p["license"].startswith("CC0") and "cpicpgx.org" in p["attribution"] and p["retrieved"]
    assert len(p["gene_sha256"]) == 64 and len(p["guideline_sha256"]) == 64
    for gene, g in TABLE["genes"].items():
        assert len(g["allele_sha256"]) == 64 and len(g["gene_result_sha256"]) == 64 and len(g["diplotype_sha256"]) == 64
        assert g["n_diplotypes_kept"] <= g["n_diplotypes_total"]
        if g["n_diplotypes_kept"] < g["n_diplotypes_total"]:
            assert g["diplotypes_trimmed_to"], f"{gene} dropped rows without saying which alleles it kept"
    assert TABLE["genes"]["CYP2D6"]["n_diplotypes_total"] > 16000 and TABLE["genes"]["RYR1"]["n_diplotypes_total"] > 60000


def test_cpic_publishes_no_phenotype_for_vkorc1_or_cyp4f2_and_the_table_says_so():
    for gene in ("VKORC1", "CYP4F2"):
        g = TABLE["genes"][gene]
        assert g["n_diplotypes_total"] == 0 and "not applicable to the warfarin guideline" in g["note_on_diplotypes"]
    r = pc._analyze_gene("VKORC1", pc.GENES["VKORC1"], pd.DataFrame.from_dict(
        {"rs9923231": {"genotype": "TT"}}, orient="index"))
    assert "cpic_result" not in r, "VKORC1's sensitivity scale is this program's own construct, not a CPIC phenotype"


def test_the_guideline_versions_are_held_so_staleness_is_a_comparison_not_a_memory():
    by_name = {g["name"]: g for g in TABLE["guidelines"]}
    statins = by_name["SLCO1B1, ABCG2, CYP2C9, and Statins"]
    assert isinstance(statins["version"], int) and "clinpgx.org" in statins["url"]
    assert {"SLCO1B1", "ABCG2", "CYP2C9"} <= set(statins["genes"])
