# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A callable-region mask may only be read on the build its coordinates use.

THE DEFECT THIS CLOSES. `core/rsid_coordinates.py` is a GRCh38-only
registry -- its first line says so and it loads
`data/rsid_grch38_coordinates.tsv`. `_resolve_against_mask` took a `build`
argument, stamped it on the result, and never used it to choose a
coordinate. So a GRCh37 genome with a correctly declared GRCh37 BED passed
every assembly gate and was then asked "is GRCh38 position P callable?" --
a position that, on that genome, is a different base.

Measured before the gate: 437 of 490 curated loci returned
`mask_confident_hom_ref` on a GRCh37 genome, 420 decided at the GRCh38
coordinate. 96% of registry rsIDs differ between builds; median offset
302,912 bp. `analyze.py` promotes that state to a tier-1 clinical genotype
with `evidence="confident_region"`, so the shipped output was a confident
homozygous-reference call read a third of a megabase from the variant.

Refusing is the whole fix. There is no lifting, no proximity tolerance and
no reuse of one build's position under another's label.
"""
from __future__ import annotations

import pandas as pd
import pytest

from core.locus_resolution import (MASK_BUILD_UNSUPPORTED,
                                   MASK_CONFIDENT_HOM_REF, REGISTRY_BUILD,
                                   _norm_build, resolve_locus)
from core.rsid_coordinates import lookup

#: A curated locus whose GRCh37 and GRCh38 positions differ by ~96 kb.
RSID = "rs1042522"


class _Mask:
    """A mask that vouches for a wide region around the GRCh38 position.

    Deliberately permissive: it says yes to everything it is asked. If the
    build gate is removed, this mask will happily confirm the GRCh38
    coordinate for a GRCh37 genome, which is exactly the shipped defect.
    """

    name = "test mask"

    def __init__(self, assembly: str = "") -> None:
        # Default: the mask states no assembly, so the genome's build is
        # the only thing under test. The mask/genome mismatch case has its
        # own test below and sets this explicitly.
        self.assembly = assembly

    def has_chromosome(self, chrom) -> bool:
        return str(chrom) == "17"

    def covers(self, chrom, pos) -> bool:
        return str(chrom) == "17" and 7_000_000 <= int(pos) <= 8_000_000

    def vouches_for(self, vclass) -> bool:
        return True

    def min_depth_at(self, chrom, pos) -> int:
        return 30


@pytest.fixture()
def no_rows() -> pd.DataFrame:
    """A genome with no row at the locus -- the case the mask backfills."""
    return pd.DataFrame({"genotype": []}, index=pd.Index([], name="rsid"))


def _state(no_rows, build: str | None):
    obs = resolve_locus(no_rows, RSID, region_mask=_Mask(), build=build)
    return obs.state if obs is not None else None


# ── the registry's own contract ─────────────────────────────────────────

def test_the_registry_is_grch38_only() -> None:
    """The premise of the gate. If this ever changes the gate must too."""
    assert REGISTRY_BUILD == "grch38"
    coord = lookup(RSID)
    assert coord is not None and coord.pos > 0


@pytest.mark.parametrize("spelling", ["grch38", "GRCh38", "hg38", "b38",
                                      " GRCh38 "])
def test_grch38_spellings_are_accepted(no_rows, spelling) -> None:
    assert _state(no_rows, spelling) == MASK_CONFIDENT_HOM_REF


# ── the cases the brief requires ────────────────────────────────────────

def test_grch38_genome_with_grch38_mask_backfills(no_rows) -> None:
    assert _state(no_rows, "grch38") == MASK_CONFIDENT_HOM_REF


@pytest.mark.parametrize("build", ["grch37", "GRCh37", "hg19", "b37"])
def test_grch37_genome_refuses_rather_than_using_a_grch38_position(
        no_rows, build) -> None:
    """The headline case. Must NOT be mask_confident_hom_ref."""
    state = _state(no_rows, build)
    assert state == MASK_BUILD_UNSUPPORTED
    assert state != MASK_CONFIDENT_HOM_REF


@pytest.mark.parametrize("build", ["", None, "unknown", "b36", "hg18",
                                   "GRCh36", "chm13", "t2t"])
def test_unknown_or_missing_build_refuses(no_rows, build) -> None:
    """Fail closed. An undeclared build is not permission to assume."""
    assert _state(no_rows, build) == MASK_BUILD_UNSUPPORTED


def test_the_refusal_says_why_and_does_not_claim_reference(no_rows) -> None:
    obs = resolve_locus(no_rows, RSID, region_mask=_Mask(), build="grch37")
    assert obs.state == MASK_BUILD_UNSUPPORTED
    assert REGISTRY_BUILD in obs.basis
    assert "not reference" in obs.basis.lower()


def test_the_refusal_yields_no_genotype(no_rows) -> None:
    """A refused locus must not carry a callable genotype downstream."""
    obs = resolve_locus(no_rows, RSID, region_mask=_Mask(), build="grch37")
    assert not getattr(obs, "genotype", None)


# ── build normalization ─────────────────────────────────────────────────

@pytest.mark.parametrize("raw,expected", [
    ("grch38", "grch38"), ("GRCh38", "grch38"), ("hg38", "grch38"),
    ("b38", "grch38"), ("grch37", "grch37"), ("hg19", "grch37"),
    ("b37", "grch37"), ("", ""), (None, ""), ("unknown", "unknown"),
])
def test_build_spellings_fold_correctly(raw, expected) -> None:
    assert _norm_build(raw) == expected


def test_normalisation_never_invents_grch38(no_rows) -> None:
    """Whatever a build string is, folding it must not produce grch38
    unless it genuinely names GRCh38."""
    for raw in ("grch3", "38", "GRCh", "hg", "grch37+", "grch38x"):
        if _norm_build(raw) == REGISTRY_BUILD:
            pytest.fail(f"{raw!r} folded to {REGISTRY_BUILD}")


# ── mask/genome assembly disagreement ───────────────────────────────────

def test_a_mask_on_a_different_assembly_than_the_genome_is_refused(
        no_rows) -> None:
    """A mask states which assembly its intervals describe. When that
    disagrees with the genome, the intervals and the genome are not in the
    same coordinate space and neither answer may be trusted."""
    obs = resolve_locus(no_rows, RSID, region_mask=_Mask(assembly="grch37"),
                        build="grch38")
    assert obs.state == MASK_BUILD_UNSUPPORTED
    assert "do not describe the same coordinate space" in obs.basis


def test_a_matching_mask_assembly_is_accepted(no_rows) -> None:
    obs = resolve_locus(no_rows, RSID, region_mask=_Mask(assembly="GRCh38"),
                        build="grch38")
    assert obs.state == MASK_CONFIDENT_HOM_REF


# ── the build reaches the resolver the way production supplies it ───────

def test_the_build_is_read_from_the_frame_when_not_passed() -> None:
    """analyze.py calls resolve_locus(df, rsid) with no build. The build is
    detected upstream and stashed on df.attrs by provenance.annotate_build;
    if the resolver does not read it, this gate refuses every backfill
    including a valid GRCh38 one."""
    df = pd.DataFrame({"genotype": []}, index=pd.Index([], name="rsid"))
    df.attrs["build"] = "grch38"
    obs = resolve_locus(df, RSID, region_mask=_Mask())
    assert obs.state == MASK_CONFIDENT_HOM_REF


def test_a_frame_with_no_declared_build_refuses() -> None:
    df = pd.DataFrame({"genotype": []}, index=pd.Index([], name="rsid"))
    obs = resolve_locus(df, RSID, region_mask=_Mask())
    assert obs.state == MASK_BUILD_UNSUPPORTED


def test_an_explicit_build_argument_wins_over_the_frame() -> None:
    df = pd.DataFrame({"genotype": []}, index=pd.Index([], name="rsid"))
    df.attrs["build"] = "grch37"
    assert resolve_locus(df, RSID, region_mask=_Mask(),
                         build="grch38").state == MASK_CONFIDENT_HOM_REF
