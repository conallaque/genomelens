# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""CCR5-Δ32 must read dosage, and must read it the right way round.

rs333 is a 32-base deletion, so it has no two-character allele string. Reading
only `.genotype` made the finding vanish entirely on sequence input.

The polarity is the opposite of the ABO O-determinant's, and the two live in
the same codebase: here the registry REF is 35 bases (intact receptor) and ALT
is 3, a difference of exactly 32, so ALT dosage counts Δ32 alleles DIRECTLY.
Inverting it would tell someone with an intact CCR5 that they carry two copies
of the HIV-resistance deletion.
"""

import pandas as pd
import pytest

from wellness.immunogenetics import _ccr5_delta32


def _wgs(dose, source="wgs"):
    df = pd.DataFrame([("rs333", "3", 46373453, None, source, dose)],
                      columns=["rsid", "chrom", "pos", "genotype", "source",
                               "alt_dosage"]).set_index("rsid")
    df.attrs["genomelens_assay"] = "wgs"
    return df


def test_the_registry_confirms_alt_is_the_deletion():
    """The premise the polarity rests on."""
    from core.rsid_coordinates import lookup
    c = lookup("rs333")
    assert len(c.ref) - len(c.alt) == 32


@pytest.mark.parametrize("dose,expect", [
    (2, "homozygous"), (1, "heterozygous"),
])
def test_dosage_counts_delta32_alleles_directly(dose, expect):
    """Matched on the finding NAME, which states the zygosity unambiguously.
    The verdict prose differs in wording between the two positive states."""
    out = _ccr5_delta32(_wgs(dose))
    assert out is not None, "dosage evidence must not be discarded"
    assert expect.lower() in out["name"].lower(), (
        f"dosage {dose} produced: {out['name']}")


def test_the_polarity_is_not_inverted():
    """The decisive case. Two ALT copies is homozygous Δ32, not intact CCR5.
    Inverting this would report an intact receptor as HIV-resistant."""
    assert "RESISTANCE" in _ccr5_delta32(_wgs(2))["verdict"].upper()
    assert "homozygous" in _ccr5_delta32(_wgs(2))["name"].lower()


def test_dosage_reports_positives_only():
    """A dosage of zero says the caller did not report the deletion, and for a
    32-base event in short reads that is not a reliable negative. `wellness/`
    renders straight to HTML without passing interpret.reconcile, so an
    absence claim raised here is a reassurance nothing downstream can police.
    """
    assert _ccr5_delta32(_wgs(0)) is None


def test_a_reference_block_does_not_establish_the_deletion():
    """A block asserts nothing about an indel; its absence of a call is not a
    dosage of zero."""
    assert _ccr5_delta32(_wgs(0, source="wgs_refblock")) is None


@pytest.mark.parametrize("spelling", ["AA", "GG", "AG"])
def test_a_base_spelled_call_still_declines(spelling):
    df = pd.DataFrame([("rs333", "3", 46373453, spelling, "wgs", None)],
                      columns=["rsid", "chrom", "pos", "genotype", "source",
                               "alt_dosage"]).set_index("rsid")
    df.attrs["genomelens_assay"] = "wgs"
    assert _ccr5_delta32(df) is None


def test_the_di_spelling_still_works():
    """Anti-vacuity: the dosage path must not disable the array convention."""
    df = pd.DataFrame([("rs333", "3", 46373453, "DD", "chip", None)],
                      columns=["rsid", "chrom", "pos", "genotype", "source",
                               "alt_dosage"]).set_index("rsid")
    df.attrs["genomelens_assay"] = "array"
    out = _ccr5_delta32(df)
    assert out is not None and "RESISTANCE" in out["verdict"].upper()
