# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""One accessor for the panels that each grew their own raw-column `_gt`.

`core.locus_resolution.allele_string` routes every panel through
`resolve_locus`, which fixes the block-compressed case: a homozygous-
reference locus is silence inside a reference block and read as never typed.

It has no raw-column fallback. The first version did, to protect a
genotyping array's real ACE I/D call (II/ID/DD) that the panels display
verbatim. Mutating the fallback away killed nothing: the resolver returns
an explicitly recorded string as given, sentinels included, and only
declines to *synthesize* one for a non-substitution. The fallback was dead
code shaped like a safety net. The test below pins the behavior that
actually carries that guarantee.

Preserving an indel string is not permission to count letters in it. `"II"` is
two characters, so a length check alone admits `"II".count("D") == 0` as a
measured zero. The base check in the dose paths is what refuses it.
"""

import inspect

import pandas as pd
import pytest

from core.callable_regions import CallableRegionMask, use_mask
from core.locus_resolution import allele_string


def _frame(rows):
    df = pd.DataFrame(rows, columns=["rsid", "chrom", "pos", "genotype",
                                     "source", "alt_dosage"]).set_index("rsid")
    df.attrs["genomelens_assay"] = "wgs"
    return df


_SNV = ("rs1801133", "1", 11796321)


def test_a_reference_block_hom_ref_resolves_to_an_allele_string():
    assert allele_string(_frame([(*_SNV, None, "wgs_refblock", 0)]), _SNV[0]) == "GG"


def test_an_explicit_call_is_returned_unchanged():
    assert allele_string(_frame([(*_SNV, "AG", "wgs", 1)]), _SNV[0]) == "AG"


def test_an_explicitly_recorded_indel_string_is_returned_as_given():
    """This is the guarantee, and it belongs to `resolve_locus`: an array
    that really typed the ACE I/D locus reports II/ID/DD, and the panels
    display it. The resolver declines to synthesize an allele string for a
    non-substitution; it does not discard one that was recorded."""
    df = _frame([("rs4646994", "17", 63488530, "II", "chip_23andme", None)])
    assert allele_string(df, "rs4646994") == "II"


# A locus with NO ROW is the ordinary representation of homozygous reference on
# a variant-only WGS callset, so what `allele_string` returns for it depends on
# whether a producer-vouched callable-region mask is installed. The active mask
# is process-global state, so every case below installs the mask it means
# (`use_mask(None)` included) rather than inheriting whatever a neighbor left.
# Without the mask cases this module pinned `is None` for an empty frame while
# `resolve_locus` would have answered MISSING anyway: removing the accessor's
# mask rescue broke nothing in this file.
_MASK_FULL = CallableRegionMask.from_intervals(
    [("1", 0, 300_000_000)], name="test full", assembly="GRCh38")
_MASK_OTHER_REGION = CallableRegionMask.from_intervals(
    [("1", 1, 100)], name="test narrow", assembly="GRCh38")
_MASK_OTHER_CHROM = CallableRegionMask.from_intervals(
    [("2", 0, 300_000_000)], name="test chr2 only", assembly="GRCh38")


def _empty_grch38():
    df = _frame([])
    df.attrs["build"] = "grch38"
    return df


def test_an_absent_locus_is_none_when_no_mask_is_installed():
    with use_mask(None):
        assert allele_string(_empty_grch38(), _SNV[0]) is None


def test_an_absent_locus_is_the_reference_inside_an_installed_mask():
    """The case the register said was unguarded: no row, a mask that vouches
    for the position. The allele string is the canonical reference base
    spelled once per copy, exactly as `resolve_locus` reports it."""
    with use_mask(_MASK_FULL):
        assert allele_string(_empty_grch38(), _SNV[0]) == "GG"


@pytest.mark.parametrize("mask", [_MASK_OTHER_REGION, _MASK_OTHER_CHROM],
                         ids=["outside-the-intervals", "chromosome-not-described"])
def test_an_absent_locus_stays_none_where_the_mask_does_not_vouch(mask):
    """Silence is reference only where a producer vouched for the position."""
    with use_mask(mask):
        assert allele_string(_empty_grch38(), _SNV[0]) is None


def test_the_mask_never_overrides_a_real_row():
    """A recorded call outranks the mask: the mask is consulted only where
    there is no row at all."""
    df = _frame([(*_SNV, "AG", "wgs", 1)])
    df.attrs["build"] = "grch38"
    with use_mask(_MASK_FULL):
        assert allele_string(df, _SNV[0]) == "AG"


@pytest.mark.parametrize("sentinel", ["--", "", "NN", "00", "nan"])
def test_no_call_sentinels_are_not_genotypes(sentinel):
    df = _frame([(*_SNV, sentinel, "chip_23andme", None)])
    assert allele_string(df, _SNV[0]) is None


def test_none_snps_df_is_none_not_an_exception():
    assert allele_string(None, _SNV[0]) is None


# ── the consumers ────────────────────────────────────────────────────────

_MODULES = [
    "wellness.core", "wellness.exercise", "wellness.exercise_advanced",
    "wellness.nutrition", "pgx.hla",
]


@pytest.mark.parametrize("name", _MODULES)
def test_each_panel_routes_through_the_shared_accessor(name):
    """Structural: the raw column read is what hid the hom-ref calls."""
    mod = __import__(name, fromlist=["_gt"])
    src = inspect.getsource(mod._gt)
    assert "allele_string" in src
    assert ".loc[rsid]" not in src


@pytest.mark.parametrize("name", _MODULES)
def test_each_panel_sees_a_reference_block_hom_ref(name):
    mod = __import__(name, fromlist=["_gt"])
    assert mod._gt(_frame([(*_SNV, None, "wgs_refblock", 0)]), _SNV[0]) == "GG"


def test_carrier_display_sees_a_reference_block_hom_ref():
    """A sequenced negative on a carrier screen must not render as blank."""
    from risk.carrier import _display_genotype
    assert _display_genotype(_frame([(*_SNV, None, "wgs_refblock", 0)]),
                             _SNV[0]) == "GG"


def test_a_sentinel_indel_string_is_not_counted_as_zero_copies():
    """The failure the base check exists to stop: `"II".count("D")` is 0,
    which would be published as a measured negative."""
    from wellness.core import _dose
    df = _frame([("rs4646994", "17", 63488530, "II", "chip_23andme", None)])
    assert _dose(df, "rs4646994", "D") is None


def test_the_dose_path_still_counts_a_real_substitution():
    """Anti-vacuity for the line above: None must not be the only outcome."""
    from wellness.core import _dose
    assert _dose(_frame([(*_SNV, "AG", "wgs", 1)]), _SNV[0], "A") == 1
    assert _dose(_frame([(*_SNV, None, "wgs_refblock", 0)]), _SNV[0], "A") == 0
