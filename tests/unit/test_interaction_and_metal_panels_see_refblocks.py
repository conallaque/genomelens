# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Sequenced wild-type loci must not read as untested in these two panels.

Both modules read the raw genotype column. On a block-compressed callset a
homozygous-reference locus carries no genotype string -- it is silence inside
a reference block -- so every wild-type locus resolved to None.

The consequence differs by module and both directions are wrong:

  * `pgx/interactions.py` fires only on *combinations*. A rule needs two or
    more loci jointly observed, so one hidden wild-type locus suppresses the
    entire interaction warning.
  * `wellness/metal_oxidative.py` reports wild-type as the informative state
    for most of its panel (normal catalase, normal G6PD, no LRRK2 G2019S), so
    the raw read turned a sequenced negative into an absence of evidence.

Every locus in both modules is a single-base substitution, checked against
data/rsid_grch38_coordinates.tsv, so counting a letter inside the allele
string is meaningful here. The resolver returns `genotype=None` for an indel
and both `_dose` paths then report the locus as unassessable, not as zero.
"""

import inspect

import pandas as pd
import pytest

from pgx import interactions as ix
from wellness import metal_oxidative as mo


def _frame(rows):
    df = pd.DataFrame(rows, columns=["rsid", "chrom", "pos", "genotype",
                                     "source", "alt_dosage"]).set_index("rsid")
    df.attrs["genomelens_assay"] = "wgs"
    return df


_HFE = ("rs1800562", "6", 26092913)          # present in both modules
_REFBLOCK = _frame([(*_HFE, None, "wgs_refblock", 0)])
_EXPLICIT = _frame([(*_HFE, "AG", "wgs", 1)])


@pytest.mark.parametrize("mod", [ix, mo], ids=["interactions", "metal_oxidative"])
def test_a_reference_block_hom_ref_resolves_to_an_allele_string(mod):
    """The defect: this locus was sequenced and read as missing."""
    assert mod._gt(_REFBLOCK, _HFE[0]) == "GG"


@pytest.mark.parametrize("mod", [ix, mo], ids=["interactions", "metal_oxidative"])
def test_an_explicit_heterozygote_is_unchanged(mod):
    """Anti-vacuity: the ordinary path must still work."""
    assert mod._gt(_EXPLICIT, _HFE[0]) == "AG"


@pytest.mark.parametrize("mod", [ix, mo], ids=["interactions", "metal_oxidative"])
def test_a_genuinely_absent_locus_is_still_none(mod):
    """Resolving more must not invent a genotype where there is none."""
    assert mod._gt(_frame([]), _HFE[0]) is None


def test_dose_counts_the_resolved_wild_type_as_zero_not_unknown():
    """A sequenced hom-reference is zero copies; an unsequenced locus is None.
    Collapsing the second into the first is the claim this panel must not make."""
    assert ix._dose(_REFBLOCK, _HFE[0], "A") == 0
    assert ix._dose(_frame([]), _HFE[0], "A") is None
    assert mo._dose(_REFBLOCK, _HFE[0], "A") == 0
    assert mo._dose(_frame([]), _HFE[0], "A") is None


def test_dose_is_still_one_for_an_explicit_heterozygote():
    """Anti-vacuity for the line above: 0 must not be the only reachable value."""
    assert ix._dose(_EXPLICIT, _HFE[0], "A") == 1
    assert mo._dose(_EXPLICIT, _HFE[0], "A") == 1


@pytest.mark.parametrize("mod", [ix, mo], ids=["interactions", "metal_oxidative"])
def test_the_accessor_uses_the_canonical_resolver(mod):
    """Structural: reading the raw column is what hid the wild-type calls."""
    src = inspect.getsource(mod._gt)
    assert "resolve_locus" in src
    assert 'snps_df.loc[rsid].get("genotype")' not in src


@pytest.mark.parametrize("mod", [ix, mo], ids=["interactions", "metal_oxidative"])
def test_an_indel_is_unassessable_rather_than_zero_copies(mod):
    """The resolver reports no allele string for an indel. `_dose` must return
    None there -- counting a base inside a sentinel would score a real carrier
    as screened negative."""
    df = _frame([("rs1799752", "17", 63488530, None, "wgs", 1)])
    assert mod._dose(df, "rs1799752", "A") is None
