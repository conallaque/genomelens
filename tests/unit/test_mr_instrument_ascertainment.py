# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A Mendelian-randomization instrument must not be scored on the survivors.

`_dose` counted letters in a genotype string. On a block-compressed callset
most instrument loci carry no string at all — they are homozygous reference
inside a reference block — so each returned None and dropped out. What
survived was the explicitly recorded, mostly NON-REFERENCE rows, so the
exposure score measured variant ascertainment and the causal estimate
inherited that bias upward. `risk/prs.py` documents fixing the same defect for
polygenic panels; here it ends in a confident causal relative risk.
"""

import pandas as pd
import pytest

from risk.mendelian_randomization import _dose


def _frame(rows):
    df = pd.DataFrame(rows, columns=["rsid", "chrom", "pos", "genotype",
                                     "source", "alt_dosage"]).set_index("rsid")
    df.attrs["genomelens_assay"] = "wgs"
    return df


def test_a_reference_block_hom_ref_contributes_zero_not_nothing():
    """The defect. A hom-reference instrument SNP is a real observation of
    zero effect alleles, not a missing locus."""
    df = _frame([("rs1801133", "1", 11796321, None, "wgs_refblock", 0)])
    assert _dose(df, "rs1801133", "T") == 0


def test_an_explicit_genotype_still_counts_correctly():
    """Anti-vacuity: the ordinary path must be unchanged."""
    df = _frame([("rs1801133", "1", 11796321, "AG", "wgs", 1)])
    assert _dose(df, "rs1801133", "A") == 1


def test_an_absent_locus_is_still_none_not_zero():
    """None must never become a quiet zero — that would swap one bias for
    another, silently claiming the person carries no effect allele."""
    assert _dose(_frame([]), "rs1801133", "A") is None


def test_an_uncallable_locus_is_none():
    """A row present but uninterpretable is not evidence of zero copies."""
    df = _frame([("rs1801133", "1", 11796321, None, "wgs_unreconciled", None)])
    assert _dose(df, "rs1801133", "A") is None


def test_dosage_comes_from_the_canonical_accessor():
    """Structural: counting letters is what caused this, so the accessor must
    be the typed one rather than a local string parse."""
    import inspect
    from risk import mendelian_randomization as mr
    src = inspect.getsource(mr._dose)
    assert "allele_dose" in src
    assert ".count(" not in src, "the letter-counting parse must be gone"
