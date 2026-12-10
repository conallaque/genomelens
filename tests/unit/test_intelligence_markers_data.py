# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The neurodevelopment section's gene table, checked on what can be checked without a network or a ClinVar table.

`test_intelligence_markers.py` compares the committed file with a rebuild, but only where the ClinVar table of the release the file
records is on disk; elsewhere that test skips. These checks run everywhere: the curated inputs the file was built from, the shape
of every field, and the role sentences that a 2026-11-25 check against UniProt found stating more than the annotation does.
"""
from __future__ import annotations

import re

import tools.builders.build_intelligence_markers as builder
from risk.intelligence_markers import load_markers

#: A UniProtKB accession (https://www.uniprot.org/help/accession_numbers).
UNIPROT_ACC = re.compile(r"[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2}")
GENES = load_markers()["genes"]


def test_the_curated_inputs_are_what_the_file_holds():
    """Symbol, group, accession, protein name and role, in order: the static half of the rebuild check, which needs no ClinVar table."""
    held = [(g["gene"], g["group"], g["uniprot"], g["protein"], g["role"]) for g in GENES]
    assert held == list(builder.CURATED)


def test_symbols_and_accessions_are_unique_and_well_formed():
    assert len({g["gene"] for g in GENES}) == len(GENES) == 38
    assert len({g["uniprot"] for g in GENES}) == len(GENES)
    for g in GENES:
        assert UNIPROT_ACC.fullmatch(g["uniprot"]), (g["gene"], g["uniprot"])


def test_each_clinvar_count_agrees_with_its_conditions():
    for g in GENES:
        cv = g["clinvar"]
        assert isinstance(cv["count"], int) and cv["count"] >= 0, g["gene"]
        assert (cv["count"] == 0) == (cv["conditions"] == []), g["gene"]
        assert len(cv["conditions"]) <= 3 and len(set(cv["conditions"])) == len(cv["conditions"]), g["gene"]
        assert not any(builder._GENERIC.match(c) for c in cv["conditions"]), g["gene"]


def test_each_common_variant_record_is_complete_and_its_counts_agree():
    for g in GENES:
        gw = g["gwas"]
        results = gw["results"]
        assert gw["n_genome_wide"] == len(results), g["gene"]
        assert gw["n_readable"] == sum(bool(r["readable"]) for r in results), g["gene"]
        assert sum(gw["reasons"].values()) == gw["n_genome_wide"] - gw["n_readable"], g["gene"]
        unread = [r["why"] for r in results if not r["readable"]]
        assert {w: unread.count(w) for w in unread} == gw["reasons"], g["gene"]
        assert gw["studies"] == sorted({f"{r['first_author']} (PMID {r['pubmed_id']})" for r in results if r["pubmed_id"]}), g["gene"]
        for r in results:
            assert re.fullmatch(r"rs\d+", r["rsid"]), (g["gene"], r)
            assert re.fullmatch(r"\d+", r["pubmed_id"]), (g["gene"], r["rsid"])
            assert r["first_author"].strip(), (g["gene"], r["rsid"])
            assert re.fullmatch(r"GCST\d+", r["accession"]), (g["gene"], r["rsid"])
            assert 0 < r["p_value"] < builder.P_MAX, (g["gene"], r["rsid"])
            if r["readable"]:
                assert r["effect_allele_plus"] in "ACGT" and len(r["effect_allele_plus"]) == 1, (g["gene"], r["rsid"])
                assert r["position"]["grch38"] and r["position"]["grch37"], (g["gene"], r["rsid"])
            else:
                assert r["why"], (g["gene"], r["rsid"])
        assert sorted(r["p_value"] for r in results) == [r["p_value"] for r in results], g["gene"]


def test_each_span_is_a_real_interval_on_one_chromosome():
    for g in GENES:
        a, b = g["span_grch38"], g["span_grch37"]
        assert a["ncbi_gene"] == b["ncbi_gene"] and a["chrom"] == b["chrom"], g["gene"]
        for s in (a, b):
            assert 1 <= s["start"] < s["end"], g["gene"]
        assert a["accession"].startswith("NC_") and b["accession"].startswith("NC_"), g["gene"]


def test_the_role_sentences_keep_uniprots_hedges():
    """UniProt FUNCTION text, read 2026-11-25 (the entries in the table): NRXN1 "may play a role in the formation or maintenance of
    synaptic junctions"; SYNGAP1 "may play a role in ... AMPAR membrane trafficking and synaptic plasticity"; DLG4 "Promotes two
    aspects of synapse maturation"; SPATA16 "Involved in the formation of sperm acrosome"; KDM5C and TARDBP say nothing about where
    the genes act outside the brain or about brain development, so the roles say only that the entry names no such role."""
    role = {g["gene"]: g["role"] for g in GENES}
    assert "may help form or maintain synaptic junctions" in role["NRXN1"] and "forms synaptic junctions" not in role["NRXN1"]
    assert "may help control AMPA receptor trafficking" in role["SYNGAP1"]
    assert "promotes synapse maturation" in role["DLG4"] and "needed for synapse maturation" not in role["DLG4"]
    assert role["SPATA16"].startswith("Takes part in forming the sperm acrosome")
    assert "outside the brain" not in role["KDM5C"]
    assert "not to brain development" not in role["TARDBP"] and "names no brain-development role" in role["TARDBP"]
