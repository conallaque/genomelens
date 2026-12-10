# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""pgx.interactions counts plus-strand letters (round-7 audit follow-up).

Genotypes below are GRCh38 plus-strand, REF from dbSNP SPDI. A coding-strand
letter on a minus-strand gene never appears in such a genotype, so these
rules silently never fired.
"""
import pandas as pd

from pgx.interactions import detect_interactions


def _df(**gts):
    return pd.DataFrame({"genotype": list(gts.values())},
                        index=pd.Index(list(gts), name="rsid"))


def _titles(res):
    return " | ".join(f["title"] for f in res["findings"])


def test_mthfr_677_homozygote_on_the_plus_strand():
    res = detect_interactions(_df(rs1801133="AA", rs1801131="TT"))
    assert "MTHFR C677T Homozygous" in _titles(res)


def test_mthfr_compound_heterozygote_on_the_plus_strand():
    res = detect_interactions(_df(rs1801133="GA", rs1801131="TG"))
    assert "MTHFR Compound Heterozygosity" in _titles(res)


def test_mthfr_reference_homozygote_fires_nothing():
    res = detect_interactions(_df(rs1801133="GG", rs1801131="TT"))
    assert "MTHFR" not in _titles(res)


def test_factor_v_leiden_plus_prothrombin_on_the_plus_strand():
    res = detect_interactions(_df(rs6025="CT", rs1799963="GA"))
    assert "Multi-Variant Thrombophilia" in _titles(res)


def test_cyp1b1_leu_homozygote_is_not_called_active():
    res = detect_interactions(_df(rs4680="AA", rs1056836="GG"))
    assert "Active CYP1B1" not in _titles(res)
    res = detect_interactions(_df(rs4680="AA", rs1056836="GC"))
    assert "Active CYP1B1" in _titles(res)


def test_adh1b_his_allele_on_the_plus_strand():
    res = detect_interactions(_df(rs671="GA", rs1229984="TC"))
    assert "Fast ADH1B" in _titles(res)
    res = detect_interactions(_df(rs671="GA", rs1229984="CC"))
    assert "Fast ADH1B" not in _titles(res)
