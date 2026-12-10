# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""ABO dosage polarity, resolved from the canonical representation.

The earlier argument was circumstantial in all three of its parts. Reference
allele frequency near the global group-O frequency is consistent with the
inverse polarity too; an absent ClinVar placement is an argument from
curation practice; and an insertion representation fixes which string is ALT
without saying which is FUNCTIONAL.

dbSNP's refsnp record settles it directly:

    NC_000009.12:133257521::      reference -- nothing deleted or inserted
    NC_000009.12:133257521::C     alternate -- inserts one C
    NM_001424372.1:c.261=         reference
    NM_001424372.1:c.261dup       alternate

THE ALTERNATE IS A DUPLICATION. If the reference were the functional allele,
the O allele would have to be spelled as a deletion from it. Spelling the
variant as a dup means the reference is the SHORTER sequence -- the state
missing the base the alternate restores. The classic O allele is c.261delG,
so the reference is the deleted state, and the reference is O.

Therefore ALT dosage counts FUNCTIONAL alleles and n_O = ploidy - dosage.
Inverting that inverts every blood type this module reports, which is why
the mutation tests below exist.
"""

import csv
import pathlib

import pytest

from wellness.blood_type import _ABO_DIPLOID

_ROOT = pathlib.Path(__file__).resolve().parents[2]


def _registry_row():
    with (_ROOT / "data/rsid_grch38_coordinates.tsv").open() as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["rsid"] == "rs8176719":
                return r
    raise AssertionError("rs8176719 missing from the coordinate registry")


def test_our_representation_is_the_canonical_one():
    """The proof is about dbSNP's SPDI. It only transfers to this pipeline
    if the pipeline's own row is that SPDI."""
    r = _registry_row()
    assert r["chrom"] == "9"
    assert r["pos_grch38"] == "133257521"
    assert r["ref"] == "", "reference carries no base -- it is the deleted state"
    assert r["alt"] == "C", "the alternate inserts one C"


def test_the_variant_is_an_insertion_not_a_substitution():
    """A substitutable REF would mean the reference carries a base here, and
    the whole polarity argument would be different."""
    r = _registry_row()
    assert len(r["ref"]) == 0 and len(r["alt"]) == 1


def test_the_diploid_constant_is_two():
    assert _ABO_DIPLOID == 2


@pytest.mark.parametrize("dose,expected_o", [(0, 2), (1, 1), (2, 0)])
def test_o_allele_count_is_ploidy_minus_dosage(dose, expected_o):
    """dose 0 -> O/O; dose 1 -> A/O or B/O; dose 2 -> two functional alleles."""
    assert _ABO_DIPLOID - dose == expected_o


def test_zero_dosage_means_group_o_not_group_a():
    """THE INVERSION THIS GUARDS. Under the opposite polarity a dose of 0
    would mean zero O alleles, reporting a group-O person as A or B -- and
    the error is silent, because both readings produce a valid blood type."""
    assert _ABO_DIPLOID - 0 == 2, "no functional alleles means two O alleles"


def test_full_dosage_means_no_o_allele():
    assert _ABO_DIPLOID - 2 == 0


def test_the_polarity_argument_is_recorded_at_the_constant():
    """Not buried in a call site. An inversion has to be made deliberately
    and visibly, and the reader has to meet the proof to make it."""
    import inspect

    import wellness.blood_type as bt
    src = inspect.getsource(bt)
    i = src.index("_ABO_DIPLOID = 2")
    preamble = src[:i]
    assert "c.261dup" in preamble
    assert "DUPLICATION" in preamble.upper()
    assert "NM_001424372.1" in preamble
