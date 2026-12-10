# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""CYP2B6 against the GeT-RM consensus (ledger E-800 onward, 2026-12-04): the calls PharmCAT makes and the program did not. SYNTHETIC FILES, and slices of PUBLIC 1000 Genomes
DRAGEN 3.7.6 hg38 gVCFs are the measurements behind these rows; the tests below write SYNTHETIC gVCFs (invented values mirroring those genotypes), so no genomic file is committed.

E-800. CPIC defines CYP2B6 *18 by 983T>C (rs28399499) and writes "R" (A or G) at 785 (rs2279343), the position *4, *6 and *7 carry. The caller treated an
IUPAC letter as unreadable and dropped *18 from every genome, so the seven GeT-RM samples carrying *18 (*1/*18, *6/*18, *18/*18, *18/*20) were Indeterminate.
An IUPAC letter now reads as any of the bases it names.

E-801. CPIC defines two variant letters at 1459 (41016810): T (*5, *7) and A (*33, *34). Asked about A, a C>T record answers UNRESOLVED, and the caller dropped the
whole position, so 1459T was never read and *5 and *7 were never called (GeT-RM NA12717 and NA20509 *1/*7 read as *1/*6; PharmCAT calls *1/*5 where the reads show it).
A record that carries another of CPIC's letters at the position now counts as no copy of this one; a letter CPIC does not define there still gives no reading (ABCG2).
"""
from __future__ import annotations

import pytest

from pgx import drug_phenotypes as D

pytest.importorskip("pysam")
from tests.unit.test_pgx_drug_phenotypes_d_a_308 import _gvcf

P785, P983 = 41009358, 41012316


def test_an_iupac_letter_in_cpics_definition_reads_as_either_base():
    assert D._bases("R") == "AG" and D._bases("A") == "A"
    _ref, own, _rsid, unread = D._allele_letters("CYP2B6")
    assert own["*18"][P785] == "R" and own["*18"][P983] == "C" and "*18" not in unread


@pytest.mark.parametrize(("other", "g785", "want_pair", "want"), [
    ("*1", ("A", ["G"], "0/0"), "*1/*18", "Intermediate Metabolizer"),
    ("*18", ("A", ["G"], "0/0"), "*18/*18", "Poor Metabolizer"),
])
def test_cyp2b6_star18_is_called(tmp_path, other, g785, want_pair, want):
    got = D.call_gene("CYP2B6", None, _gvcf(tmp_path, "CYP2B6", other, "*18", extra={P785: g785}, name=f"s18{other[1:]}"))
    assert got["phenotype"] == want and got["phenotype"] == D.phenotype_of("CYP2B6", *want_pair.split("/")), got
    assert got["diplotype"] == want_pair or want_pair in got.get("alternatives", []), got
    assert "*18" not in got["alleles_excluded_unread"], got


def _star5_record(tmp_path, a, b, name):
    """DRAGEN's spelling of a 1459C>T carrier: ALT "T,<NON_REF>" at 41016810."""
    return _gvcf(tmp_path, "CYP2B6", a, b, extra={41016810: ("C", ["T", "<NON_REF>"], "0/1")}, name=name)


def test_a_1459_heterozygote_is_read_as_star5_and_a_star6_star5_genome_stays_unphased(tmp_path):
    # GeT-RM NA12892 (public): *1/*1 by its assays; the reads carry 1459T, which PharmCAT calls *1/*5
    got = D.call_gene("CYP2B6", None, _star5_record(tmp_path, "*1", "*1", "s5"))
    assert got["diplotype"] == "*1/*5" and got["phenotype"] == "Normal Metabolizer", got
    # GeT-RM NA12717 (public): *1/*7; 516G>T and 785A>G on one copy plus 1459T are *7 together, or *5 and *6 apart
    got = D.call_gene("CYP2B6", None, _gvcf(tmp_path, "CYP2B6", "*6", "*5", extra={41016810: ("C", ["T", "<NON_REF>"], "0/1")}, name="s56"))
    assert sorted(got["alternatives"]) == ["*1/*7", "*5/*6"] and got["phenotype"] == "Intermediate Metabolizer", got


def test_another_letter_cpic_does_not_define_still_gives_no_reading(tmp_path):
    pos = next(iter(D._allele_letters("ABCG2")[0]))
    het_a = D.call_gene("ABCG2", None, _gvcf(tmp_path, "ABCG2", "rs2231142 reference (G)", "rs2231142 reference (G)", extra={pos: ("G", ["A"], "0/1")}, name="ga1"))
    assert het_a["phenotype"] == "Indeterminate", het_a
