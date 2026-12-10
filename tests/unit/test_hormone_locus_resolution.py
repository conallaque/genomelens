# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Build-aware, allele-aware locus resolution. Fail closed on uncertainty.

An rsID is not required: chromosome, position, REF and ALT establish the
same variant, and both public genomes in the validation cohort carry no
rsIDs at all. But a coordinate alone is not sufficient, and a nearby call
is not evidence about a base. Every test below is a refusal the resolver
must make rather than a genotype it must guess.
"""
from __future__ import annotations

import pytest

from wellness.hormone_genetics import (BuildCoordinate, HormoneVariant,
                                       LocusUnresolvable,
                                       OrientationUnresolved, Tier,
                                       coordinate_for, genotype_from_record)

SRC = "test fixture"


def _variant(**kw) -> HormoneVariant:
    base = dict(rsid="rsTEST", gene="G", build="GRCh38", ref="G", alt="T",
                effect_allele="T", trait="t", direction="higher",
                tier=Tier.B, studied_sex="both", studied_population="EUR",
                evidence_type="GWAS", source="src",
                coordinates=(
                    BuildCoordinate("GRCh38", "17", 7618597, "G", "T", SRC),
                    BuildCoordinate("GRCh37", "17", 7521915, "G", "T", SRC),
                ))
    base.update(kw)
    return HormoneVariant(**base)


def _call(v, build, **kw):
    args = dict(chrom="17", pos=7618597, ref="G", alts=("T",), gt=(0, 1))
    args.update(kw)
    return genotype_from_record(v, build, **args)


# ── 1/2: the two builds resolve ─────────────────────────────────────────

def test_grch38_call_resolves() -> None:
    g = _call(_variant(), "GRCh38")
    assert g["effect_allele_dose"] == 1
    assert g["zygosity"] == "heterozygous"
    assert g["build"] == "GRCh38"


def test_grch37_call_resolves_at_its_own_position() -> None:
    g = _call(_variant(), "GRCh37", pos=7521915)
    assert g["effect_allele_dose"] == 1
    assert g["build"] == "GRCh37"


def test_a_grch37_genome_is_not_read_at_the_grch38_position() -> None:
    """The failure this prevents: reading a GRCh38 position out of a
    GRCh37 genome returns whatever base happens to sit there."""
    with pytest.raises(LocusUnresolvable, match="no record at"):
        _call(_variant(), "GRCh37", pos=7618597)


# ── 3: liftover mismatch ────────────────────────────────────────────────

def test_a_liftover_that_changed_ref_is_refused_at_construction() -> None:
    with pytest.raises(OrientationUnresolved, match="changed the reference"):
        _variant(coordinates=(
            BuildCoordinate("GRCh38", "17", 7618597, "G", "T", SRC),
            BuildCoordinate("GRCh37", "17", 7521915, "A", "T", SRC),
        ))


# ── 4/5: REF and ALT mismatch ───────────────────────────────────────────

def test_ref_mismatch_is_a_different_variant_not_a_genotype() -> None:
    with pytest.raises(LocusUnresolvable, match="different variant"):
        _call(_variant(), "GRCh38", ref="A")


def test_alt_mismatch_refuses() -> None:
    """A plain mismatch, not a strand one: C is neither T nor T's
    complement, so this must not be reported as an orientation problem."""
    with pytest.raises(LocusUnresolvable, match="not among record"):
        _call(_variant(), "GRCh38", alts=("C",))


# ── 6: orientation mismatch ─────────────────────────────────────────────

def test_a_complemented_ref_is_named_as_a_strand_mismatch() -> None:
    """Refuse rather than flip. A silent flip inverts every direction."""
    with pytest.raises(LocusUnresolvable, match="complement"):
        _call(_variant(), "GRCh38", ref="C", alts=("A",))


# ── 7: missing build ────────────────────────────────────────────────────

def test_missing_build_coordinate_refuses() -> None:
    v = _variant(coordinates=(
        BuildCoordinate("GRCh38", "17", 7618597, "G", "T", SRC),))
    with pytest.raises(LocusUnresolvable, match="no GRCh37 coordinate"):
        coordinate_for(v, "GRCh37")


def test_no_build_at_all_refuses() -> None:
    with pytest.raises(LocusUnresolvable, match="no genome build"):
        coordinate_for(_variant(), "")


# ── 8: ambiguous mapping ────────────────────────────────────────────────

def test_two_coordinates_for_one_build_is_ambiguous() -> None:
    with pytest.raises(OrientationUnresolved, match="same build"):
        _variant(coordinates=(
            BuildCoordinate("GRCh38", "17", 7618597, "G", "T", SRC),
            BuildCoordinate("GRCh38", "17", 9999999, "G", "T", SRC),
        ))


def test_a_coordinate_without_a_source_is_refused() -> None:
    with pytest.raises(OrientationUnresolved, match="no source"):
        BuildCoordinate("GRCh38", "17", 7618597, "G", "T", "")


# ── callability: the gVCF distinction ───────────────────────────────────

def test_a_reference_block_spanning_the_locus_is_homozygous_reference() -> None:
    """A gVCF block IS evidence. This is the whole reason a gVCF differs
    from a variants-only callset."""
    g = genotype_from_record(_variant(), "GRCh38", chrom="17", pos=7618000,
                             ref="G", alts=None, gt=(0, 0),
                             is_reference_block=True, block_end=7619000)
    assert g["zygosity"] == "homozygous_reference"
    assert g["effect_allele_dose"] == 0
    assert g["evidence"] == "gvcf_reference_block"


def test_a_reference_block_that_stops_short_does_not_cover_the_locus() -> None:
    with pytest.raises(LocusUnresolvable, match="no record at"):
        genotype_from_record(_variant(), "GRCh38", chrom="17", pos=7610000,
                             ref="G", alts=None, gt=(0, 0),
                             is_reference_block=True, block_end=7610500)


def test_a_nearby_call_is_not_evidence_about_this_base() -> None:
    with pytest.raises(LocusUnresolvable, match="nearby call says nothing"):
        _call(_variant(), "GRCh38", pos=7618600)


def test_a_no_call_genotype_is_refused_not_read_as_reference() -> None:
    with pytest.raises(LocusUnresolvable, match="no-call"):
        _call(_variant(), "GRCh38", gt=(None, None))


# ── hemizygosity ────────────────────────────────────────────────────────

def test_a_hemizygous_call_declares_its_dosage_ambiguity() -> None:
    """Per-copy effect sizes were estimated in diploid carriers. Under
    hemizygosity 'per copy' has no referent, and 0/1 versus 0/2 coding
    differs between engines."""
    v = _variant(coordinates=(
        BuildCoordinate("GRCh38", "X", 8945785, "T", "C", SRC),),
        ref="T", alt="C", effect_allele="C")
    g = genotype_from_record(v, "GRCh38", chrom="X", pos=8945785, ref="T",
                             alts=("C",), gt=(1,))
    assert g["zygosity"] == "hemizygous"
    assert g["dosage_ambiguous"] is True
    assert g["dosage_note"]


def test_a_diploid_call_is_not_flagged_ambiguous() -> None:
    assert _call(_variant(), "GRCh38")["dosage_ambiguous"] is False


def test_chr_prefix_does_not_affect_matching() -> None:
    assert _call(_variant(), "GRCh38", chrom="chr17")["effect_allele_dose"] == 1
