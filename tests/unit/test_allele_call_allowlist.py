# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A no-call must never produce a dose, in any module that counts alleles.

WHAT THE SWEEP FOUND. The question "is this string a genotype?" was asked
in at least thirteen places and answered thirteen ways. Eight modules
spelled some form of an ACGT allowlist. Five wrote a DENYLIST instead --
excluding `""`, `"NAN"` and `"--"`, then checking `len(gt) == 2` -- and a
denylist plus a length check is a different predicate, not a weaker one.

Measured on all five before the fix, for the spellings below: every one
returned a dose. Most returned **0**, which reads as a measured
homozygous-reference call rather than as silence. `NA` and `AN` returned
**1**, because `"NA".count("A") == 1` -- a no-call spelling fabricating an
effect allele out of the letter used to mark its absence.
`risk.carrier._dose_and_reason` returned the state string `"called"`
alongside it, so a consumer inspecting the state could not tell either.

Every sentinel is exactly two characters, because a no-call is
conventionally written in the shape of the genotype it replaces. That is
what made the length check look sufficient.
"""
from __future__ import annotations

import pandas as pd
import pytest

from core.allele_calls import BASES, dose, is_call, normalize

#: Spellings met in real files plus the ones that were fabricating an
#: allele. Not exhaustive by construction -- which is the argument for an
#: allowlist over extending this tuple.
NO_CALL = ("NN", "00", "II", "DD", "??", "NA", "AN", "--", "", "  ",
           "N/A", "nan", "NaN", "./.", "..")

#: The two that returned a DOSE OF ONE, not zero. Called out separately
#: because "absence read as reference" and "absence read as a carried
#: allele" are different failures and only the second invents evidence.
FABRICATING = ("NA", "AN")


def _df(genotype: str) -> pd.DataFrame:
    return pd.DataFrame({"genotype": [genotype]}, index=["rs1"])


# ── the canonical helper ───────────────────────────────────────────────────
@pytest.mark.parametrize("spelling", NO_CALL)
def test_no_call_is_not_a_call(spelling):
    assert not is_call(spelling)
    assert normalize(spelling) is None
    assert dose(spelling, "A") is None


def test_a_real_genotype_is_a_call():
    """Without this the module is satisfiable by refusing everything."""
    assert is_call("AG") and normalize("ag") == "AG"
    assert dose("AG", "A") == 1
    assert dose("AA", "A") == 2
    assert dose("GG", "A") == 0, (
        "a measured homozygous-reference call IS zero and must stay zero")


def test_ambiguity_codes_are_not_calls():
    """R/Y/S/W/K/M encode "one of two bases", which is uncertainty."""
    for code in ("RR", "AY", "SW", "KM"):
        assert dose(code, "A") is None, f"{code} was read as a call"


def test_an_indel_allele_is_not_counted_by_letter():
    assert dose("AG", "AGT") is None
    assert dose("AG", "-") is None


def test_the_allowlist_is_the_four_bases():
    assert BASES == frozenset("ACGT"), (
        "widening this is how an ambiguity code becomes a genotype")


# ── every converted production site ────────────────────────────────────────
def _sites():
    """(label, callable taking a spelling and returning a dose-or-None)."""
    import ancestry.local as al
    import ancestry.pca as ap
    import pgx.interactions as pi
    import risk.carrier as rc
    import risk.pgs_catalog as pc
    return [
        ("ancestry.local._dose", lambda s: al._dose(s, "A")),
        ("ancestry.pca._dosage", lambda s: ap._dosage(s, "A")),
        ("risk.pgs_catalog._dosage", lambda s: pc._dosage(s, "A")),
        ("pgx.interactions._dose", lambda s: pi._dose(_df(s), "rs1", "A")),
        ("risk.carrier._dose_and_reason",
         lambda s: rc._dose_and_reason(_df(s), "rs1", "A")[0]),
    ]


@pytest.mark.parametrize("spelling", NO_CALL)
@pytest.mark.parametrize("label,fn", _sites(), ids=[s[0] for s in _sites()])
def test_no_production_dose_function_scores_a_no_call(label, fn, spelling):
    assert fn(spelling) is None, (
        f"{label} returned a dose for {spelling!r}")


@pytest.mark.parametrize("spelling", FABRICATING)
@pytest.mark.parametrize("label,fn", _sites(), ids=[s[0] for s in _sites()])
def test_no_production_dose_function_invents_an_allele(label, fn, spelling):
    """The sharper half: these returned 1, not 0."""
    assert fn(spelling) is None, (
        f"{label} read {spelling!r} as carrying the A allele")


@pytest.mark.parametrize("label,fn", _sites(), ids=[s[0] for s in _sites()])
def test_every_converted_site_still_scores_a_real_call(label, fn):
    assert fn("AG") == 1, f"{label} stopped counting a genuine genotype"


def test_carrier_does_not_label_a_no_call_as_called():
    """The state string was the worst part: `(0, "called")` on silence."""
    import risk.carrier as rc
    for spelling in NO_CALL:
        _d, state = rc._dose_and_reason(_df(spelling), "rs1", "A")
        assert state != "called", (
            f"{spelling!r} was reported as a called genotype")
    assert rc._dose_and_reason(_df("AG"), "rs1", "A")[1] == "called"
