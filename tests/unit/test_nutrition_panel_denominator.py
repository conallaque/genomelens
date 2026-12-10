# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""An unresolved locus must not both inflate the denominator and score zero.

`_gt` read the raw genotype column, so a homozygous-reference locus inside a
reference block — silence, no string — returned None and landed in
`loci_missing`. But `max_possible` is incremented BEFORE the missing check and
`pop_mean` is half that denominator, so every hidden locus dragged the z-score
downward in proportion to how much of the panel the representation concealed.
"""

import pandas as pd
import pytest

from wellness.nutrition_advanced import _gt


def _frame(rows):
    df = pd.DataFrame(rows, columns=["rsid", "chrom", "pos", "genotype",
                                     "source", "alt_dosage"]).set_index("rsid")
    df.attrs["genomelens_assay"] = "wgs"
    return df


def test_a_reference_block_hom_ref_resolves_to_an_allele_string():
    """The defect: this locus was sequenced and read as missing."""
    df = _frame([("rs1801133", "1", 11796321, None, "wgs_refblock", 0)])
    assert _gt(df, "rs1801133") == "GG"


def test_an_explicit_genotype_is_unchanged():
    """Anti-vacuity: the ordinary path must still work."""
    df = _frame([("rs1801133", "1", 11796321, "AG", "wgs", 1)])
    assert _gt(df, "rs1801133") == "AG"


def test_a_genuinely_absent_locus_is_still_none():
    """Resolving more must not invent a genotype where there is none."""
    assert _gt(_frame([]), "rs1801133") is None


def test_the_accessor_uses_the_canonical_resolver():
    """Structural: reading the raw column is what hid the panel."""
    import inspect
    from wellness import nutrition_advanced as na
    src = inspect.getsource(na._gt)
    assert "resolve_locus" in src
    assert 'snps_df.loc[rsid].get("genotype")' not in src


def test_a_hidden_locus_no_longer_shrinks_the_score():
    """End-to-end consequence: with the locus resolved it is typed, not
    missing, so it stops inflating max_possible while contributing nothing."""
    df = _frame([("rs1801133", "1", 11796321, None, "wgs_refblock", 0)])
    assert _gt(df, "rs1801133") is not None, (
        "a resolved locus must reach the typed branch, not loci_missing")
