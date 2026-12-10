# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""S1 (2026-12-06): the display genes (CFTR, CYP3A4, CYP4F2, IFNL3) are read on GRCh37 at lifted positions and never name an allele an input did not settle.

The CPIC lift covered 13 genes; the display genes' definition files were not lifted, so on a GRCh37 callset CFTR, CYP3A4 and IFNL3 read nothing and CYP4F2 read through a partial table. `data/grch37_positions.json` now holds each of their defining sites (every site lifts but
the four listed unmapped); and a named allele whose sites are all part of an allele the input did not read (CYP4F2 *3 inside *4) is withheld with its reason. Synthetic calls only; no drug or recommendation text is involved."""
from __future__ import annotations

import pytest

from core import position_resolver as P
from pgx import definition_calls as C
from pgx import extra_genes as X


@pytest.mark.parametrize("gene,n", [("CFTR", 92), ("CYP4F2", 20), ("IFNL3", 1), ("CYP3A4", 2)])
def test_every_defining_site_of_a_display_gene_has_a_grch37_position_different_from_grch38(gene, n):
    g = C.genes()[gene]
    sites = [int(p) for p in g["grch38_reference"]]
    assert len(sites) == n
    for p in sites:
        s = P.cpic_site(gene, p, "grch37", g["chrom"])
        assert s is not None and s.pos != p and s.chrom == str(g["chrom"]), (gene, p)
        assert P.cpic_site(gene, p, "grch38", g["chrom"]).pos == p


def test_a_site_that_is_not_in_the_table_is_still_not_read():
    assert P.cpic_site("CYP4F2", 1, "grch37", "19") is None and P.cpic_site("NOPE", 15879621, "grch37", "19") is None


def test_cyp4f2_star_3_is_inside_star_4_so_it_is_withheld_when_star_4_was_not_read():
    assert X.contained_in_unread("CYP4F2", "*1/*3", ["*4", "*5"]) == "*3"
    assert X.contained_in_unread("CYP4F2", "*3/*3", ["*4"]) == "*3"


def test_nothing_is_withheld_when_the_input_read_what_it_needs():
    assert X.contained_in_unread("CYP4F2", "*4/*5", ["*16"]) is None            # *4 and *5 are named and nothing unread contains them
    assert X.contained_in_unread("CYP4F2", "*1/*1", ["*4"]) is None             # the reference allele has no defining site
    assert X.contained_in_unread("CYP4F2", None, ["*4"]) is None
    assert X.contained_in_unread("CFTR", "ivacaftor non-responsive CFTR sequence/ivacaftor non-responsive CFTR sequence", []) is None


def test_the_entry_names_no_diplotype_and_says_why_when_the_named_allele_is_contained_in_an_unread_one(monkeypatch):
    call = {"diplotype": "*1/*3", "pairs": ["*1/*3"], "alleles_not_read": ["*4", "*5"], "n_positions": 20, "n_positions_read": 3, "cpic_gene_version": "x", "source": "s"}
    monkeypatch.setattr(C, "call_gene", lambda *a, **k: dict(call))
    out = X.call("CYP4F2")
    assert out["diplotype"] is None and out["pairs"] is None and "*3 cannot be told from an allele" in out["reason"] and out["alleles_not_read"] == ["*4", "*5"]
    assert out["phenotype"] == "Indeterminate" and out["phenotype_code"] == "IND" and "published_function" not in out


def test_a_fully_read_call_is_unchanged(monkeypatch):
    call = {"diplotype": "*4/*5", "pairs": ["*4/*5"], "alleles_not_read": ["*16"], "n_positions": 20, "n_positions_read": 20, "cpic_gene_version": "x", "source": "s"}
    monkeypatch.setattr(C, "call_gene", lambda *a, **k: dict(call))
    out = X.call("CYP4F2")
    assert out["diplotype"] == "*4/*5" and out["pairs"] == ["*4/*5"] and "reason" not in out
