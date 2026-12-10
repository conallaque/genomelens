# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The CPIC defining positions on GRCh37 (RC9, 2026-12-05): each (gene, GRCh38 position) lifted with its hs37d5 base and strand, served by `core.position_resolver.cpic_site`, failing closed where a site did not lift.

`pgx/drug_phenotypes.py` asked a GRCh37 callset at the definitions file's GRCh38 positions, and then (the E-860 family guard) not at all, which left a GRCh37 input on the genotype frame only. It now asks at the lifted position with the lifted base and the site's strand.
The same table serves any definitions file (`tools/builders/build_grch37_cpic_sites.py --definitions A B ...`): it holds the four genes of `data/cpic_cc0` and the nine of Lane B (2)'s `data/pgx_definitions` (CYP2C19, CYP2C9, CYP3A5, DPYD, NUDT15, SLCO1B1, TPMT, UGT1A1, VKORC1).
"""
from __future__ import annotations

import json
import os

import pandas as pd
import pysam
import pytest

from core import grch37_positions as G37
from core import position_resolver as P
from core.evidence import EvidenceReader
from pgx import drug_phenotypes as D

_GENES = {"ABCG2", "CYP2B6", "G6PD", "NAT2", "CYP2C19", "CYP2C9", "CYP3A5", "DPYD", "NUDT15", "SLCO1B1", "TPMT", "UGT1A1", "VKORC1"}


def test_the_table_covers_the_scored_and_the_display_genes_and_lists_every_site_that_did_not_lift():
    d = G37._doc()
    assert set(d["cpic_sites"]) == _GENES | {"CFTR", "CYP4F2", "IFNL3", "CYP3A4"}          # S1: the display genes' definition files are lifted too
    n = sum(len(v["sites"]) for v in d["cpic_sites"].values())
    assert n >= 695 and len(d["cpic_unmapped"]) <= 6, (n, d["cpic_unmapped"])
    assert {u["locus"] for u in d["cpic_unmapped"]} >= {"G6PD 154532432", "CYP2C19 94842860"}
    assert not any(e["strand"] == -1 for v in d["cpic_sites"].values() for e in v["sites"].values())      # no CPIC defining position is in a strand-flipped segment


def test_a_site_is_served_with_its_grch37_position_and_base_and_the_unlifted_one_is_not():
    s = P.cpic_site("NAT2", 18_400_010, "grch37")
    assert s.chrom == "8" and s.pos != 18_400_010 and s.ref in "ACGT" and not s.strand_flipped and s.window is None
    assert P.cpic_site("G6PD", 154_532_432, "grch37") is None                 # did not lift with equal flanks: fails closed
    assert P.cpic_site("NAT2", 18_400_010, "unknown") is None and P.cpic_site("NOPE", 1, "grch37") is None
    assert P.cpic_site("NAT2", 18_400_010, "GRCh38", "8").pos == 18_400_010


def test_cyp3a5_star3_lifts_even_though_its_reference_base_differs_between_the_assemblies():
    """rs776746 (chr7:99,672,916 on GRCh38): the site's own base differs between GRCh37 and GRCh38, the 20 bases around it do not, so it is served and its hs37d5 base is the one asked about."""
    s = P.cpic_site("CYP3A5", 99_672_916, "grch37")
    assert s is not None and s.chrom == "7" and s.ref in "ACGT"


def test_the_strand_helpers_complement_only_a_flipped_site():
    s = P.CpicSite("X", "1", 1, "A", True, None, "grch37")
    assert P.to_grch38_letters(s, ["A", "G"]) == ["T", "C"] and P.from_grch38_letter(s, "A") == "T"
    t = P.CpicSite("X", "1", 1, "A", False, None, "grch37")
    assert P.to_grch38_letters(t, ["A", "G"]) == ["A", "G"] and P.from_grch38_letter(t, "A") == "A"


_HDR = ("##fileformat=VCFv4.2\n##DeepVariant_version=1.10.0\n##contig=<ID=8,length=146364022>\n##ALT=<ID=NON_REF,Description=\"x\">\n##INFO=<ID=END,Number=1,Type=Integer,Description=\"e\">\n"
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"q\">\n##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description=\"m\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n")


def _nat2_blocks(tmp_path, positions, build):
    """A synthetic gVCF with a one-base homozygous-reference block (MIN_DP 30) at each of `positions`, keyed on the build's own contig."""
    lines = "".join(f"8\t{p}\t.\tN\t<NON_REF>\t.\tPASS\tEND={p}\tGT:GQ:MIN_DP\t0/0:60:30\n" for p in sorted(positions))
    f = tmp_path / f"nat2_{build}.g.vcf"
    f.write_text(_HDR + lines)
    pysam.tabix_compress(str(f), str(f) + ".gz", force=True)
    pysam.tabix_index(str(f) + ".gz", preset="vcf", force=True)
    return str(f) + ".gz"


def test_a_grch37_callset_is_read_at_the_lifted_positions_and_not_at_the_grch38_ones(tmp_path):
    sites = G37._doc()["cpic_sites"]["NAT2"]["sites"]
    at37 = _nat2_blocks(tmp_path, [e["pos37"] for e in sites.values()], "37")
    at38 = _nat2_blocks(tmp_path, [int(p) for p in sites], "38")
    df = pd.DataFrame({"genotype": {}})
    df.index.name = "rsid"
    good = D.call_gene("NAT2", df, EvidenceReader(at37, assembly="grch37"))
    wrong = D.call_gene("NAT2", df, EvidenceReader(at38, assembly="grch37"))
    assert good["n_positions_read"] == good["n_positions"] and good["phenotype"] != "Indeterminate", good
    assert wrong["n_positions_read"] == 0 and wrong["phenotype"] == "Indeterminate"          # blocks at the GRCh38 places are not read on a GRCh37 input


_R = __import__("os").environ.get("GENOMELENS_PUBLIC_DATA", "/nonexistent-public-data") + "/hg002-rehearsal"


def test_hg002_agrees_across_builds_on_the_genes_both_files_can_read():
    """HG002, the same person on a GRCh37 depth-block gVCF (Lane C's) and the public GRCh38 DeepVariant gVCF. LIMIT: Lane C's synthetic GRCh37 file has blocks at the carrier-panel places, so G6PD (0 of 163 defining positions) and most CYP2B6 sites (7 of 48) are not
    readable from it; the comparison is on ABCG2, NAT2 (47 of 47 on both) and the CYP2B6 diplotype. A real GRCh37 gVCF closes the rest."""
    a37, a38 = f"{_R}/inputs/HG002.lanec-depthblocks.grch37.g.vcf.gz", f"{_R}/inputs38-gvcf/coolmps-hg2-SL100000290-30x_HG002.deepvariant.g.vcf.gz"
    if not (os.path.exists(a37) and os.path.exists(a38)):
        pytest.skip("the public HG002 gVCFs are not on this machine")
    df = pd.DataFrame({"genotype": {}})
    df.index.name = "rsid"
    r37 = D.call_all(df, EvidenceReader(a37, assembly="grch37"))
    r38 = D.call_all(df, EvidenceReader(a38, assembly="GRCh38"))
    for g in ("ABCG2", "NAT2", "CYP2B6"):
        assert (r37[g]["phenotype"], r37[g]["diplotype"]) == (r38[g]["phenotype"], r38[g]["diplotype"]), g
    assert r37["NAT2"]["n_positions_read"] == r38["NAT2"]["n_positions_read"] == 47


def test_the_definitions_file_is_not_edited_by_the_lift():
    with open(os.path.join(os.path.dirname(__file__), "..", "..", "data", "cpic_cc0", "allele_definitions.json")) as fh:
        d = json.load(fh)
    assert set(d["genes"]) == {"ABCG2", "CYP2B6", "G6PD", "NAT2"}
