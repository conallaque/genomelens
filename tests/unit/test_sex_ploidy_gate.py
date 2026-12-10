# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Copy number follows the chromosome and the sample's sex, or is withheld.

Three defects sat here together, all producing an allele the sample does
not have:

1. The mask path received the RAW `sex` override -- usually "" -- because
   `_sex_of` was called forty lines further down, past the point that path
   returns. A male X locus therefore resolved with `expected_ploidy("X", "")`
   = (2, True) and was spelled "CC". Every rule that counts letters counted
   the allele twice.

2. `ploidy_assumed` was discarded into `_` on that path. The reference-block
   path records it; this one spelled the assumed diploid anyway, asserting a
   reference call for a locus whose copy number is genuinely unknown.

3. Y was in `_ALWAYS_HAPLOID`. Y is not haploid in a female sample, it is
   ABSENT -- so a Y locus in a female returned one copy of the reference
   base, a confident allele call on a chromosome the sample does not have.
"""
from __future__ import annotations

import pandas as pd
import pytest

from core.locus_resolution import expected_ploidy, resolve_locus

AUTOSOME = "rs1042522"   # 17
X_LINKED = "rs1050828"   # X
Y_LINKED = "rs2032595"   # Y


class _Mask:
    name = "test mask"
    assembly = "grch38"

    def has_chromosome(self, chrom) -> bool:
        return True

    def covers(self, chrom, pos) -> bool:
        return True

    def vouches_for(self, vclass) -> bool:
        return True

    def min_depth_at(self, chrom, pos) -> int:
        return 30


def _frame(sex: str | None = None) -> pd.DataFrame:
    df = pd.DataFrame({"genotype": []}, index=pd.Index([], name="rsid"))
    df.attrs["build"] = "grch38"
    if sex:
        df.attrs["sex"] = sex
    return df


def _obs(rsid: str, sex: str | None):
    return resolve_locus(_frame(sex), rsid, region_mask=_Mask())


# ── expected_ploidy, the arithmetic underneath ──────────────────────────

@pytest.mark.parametrize("chrom,sex,copies,assumed", [
    ("1",  "male",   2, False), ("1",  "female", 2, False),
    ("1",  "",       2, False), ("17", "female", 2, False),
    ("X",  "male",   1, False), ("X",  "female", 2, False),
    ("X",  "",       2, True),
    ("Y",  "male",   1, False),
    ("Y",  "female", 0, False),          # absent, not haploid
    ("Y",  "",       0, True),           # no Y assumed, and flagged
    ("MT", "male",   1, False), ("MT", "female", 1, False),
    ("MT", "",       1, False),          # haploid in everyone
])
def test_expected_ploidy(chrom, sex, copies, assumed) -> None:
    assert expected_ploidy(chrom, sex) == (copies, assumed)


@pytest.mark.parametrize("sex", ["m", "MALE", "xy", "XY"])
def test_male_spellings_are_recognised(sex) -> None:
    assert expected_ploidy("X", sex) == (1, False)


@pytest.mark.parametrize("sex", ["f", "FEMALE", "xx", "XX"])
def test_female_spellings_are_recognised(sex) -> None:
    assert expected_ploidy("X", sex) == (2, False)


# ── the resolver, end to end ────────────────────────────────────────────

@pytest.mark.parametrize("sex", ["male", "female", None])
def test_an_autosome_is_diploid_whatever_the_sex(sex) -> None:
    assert _obs(AUTOSOME, sex).genotype == "GG"


def test_a_male_x_locus_is_hemizygous() -> None:
    """The headline case: one copy, not two."""
    assert _obs(X_LINKED, "male").genotype == "C"


def test_a_female_x_locus_is_diploid() -> None:
    assert _obs(X_LINKED, "female").genotype == "CC"


def test_an_x_locus_with_no_declared_sex_is_not_spelled() -> None:
    """Unknown stays unknown. Two copies is a guess here, and a guess must
    not arrive as an allele string."""
    obs = _obs(X_LINKED, None)
    assert obs.genotype is None
    assert obs.detail["ploidy_assumed"] is True


def test_a_male_y_locus_is_hemizygous() -> None:
    assert _obs(Y_LINKED, "male").genotype == "T"


def test_a_female_y_locus_yields_no_allele() -> None:
    """A female has no Y. One copy of the reference base is a call on a
    chromosome that is not there."""
    obs = _obs(Y_LINKED, "female")
    assert obs.genotype is None
    assert obs.detail["copies"] == 0
    assert "absent in this sample" in obs.basis


def test_a_y_locus_with_no_declared_sex_yields_no_allele() -> None:
    obs = _obs(Y_LINKED, None)
    assert obs.genotype is None
    assert obs.detail["copies"] == 0
    assert obs.detail["ploidy_assumed"] is True


@pytest.mark.parametrize("rsid,sex", [
    (X_LINKED, None), (Y_LINKED, "female"), (Y_LINKED, None),
])
def test_no_withheld_locus_ever_spells_a_doubled_allele(rsid, sex) -> None:
    """The specific shape of the original bug: `ref * 2`."""
    g = _obs(rsid, sex).genotype
    assert g in (None, ""), f"withheld locus spelled {g!r}"


def test_a_hemizygous_call_is_one_character_not_two() -> None:
    """`gt.count(allele)` is how most rules read these, so the length of
    the string is the copy number as far as the engine is concerned."""
    assert len(_obs(X_LINKED, "male").genotype) == 1
    assert len(_obs(X_LINKED, "female").genotype) == 2
