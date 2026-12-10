# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A whole-genome sample must never be told its loci "weren't on the chip".

GenomeLens grew up on 23andMe exports and its supplement section says "Chip
gap" / "not on your chip" throughout. On a 30x callset those sentences are
false: the locus was sequenced, and the reason nothing is said about it is
usually GenomeLens's own -- no validated GRCh38 coordinate, no panel rule, or
a variant class a reference block cannot speak to.

The banned-phrase check alone would pass VACUOUSLY on an empty gap list, so
every assertion here is paired with a positive control that forces gap
entries to exist first.
"""
from __future__ import annotations

import pandas as pd
import pytest

from core import assay
from core.rsid_coordinates import lookup
from wellness.supplements import (_KEY_RULE_SNPS, build_supplement_stack,
                                  render_supplements_html)

BANNED = ("chip gap", "chip gaps", "not tested on this chip", "not on your chip")

RULE_RSIDS = [r[0] for r in _KEY_RULE_SNPS]


def _wgs_frame(absent: tuple[str, ...] = ()) -> pd.DataFrame:
    """Block-compressed WGS: hom-reference loci are silence inside a block."""
    rows = []
    for rs in RULE_RSIDS:
        if rs in absent:
            continue
        c = lookup(rs)
        if c is None:
            continue
        rows.append({"rsid": rs, "chrom": c.chrom, "pos": c.pos, "genotype": None,
                     "alt_dosage": 0, "source": "wgs_refblock", "depth": 30})
    df = pd.DataFrame(rows).set_index("rsid")
    return assay.stamp(df, assay.WGS)


def _array_frame() -> pd.DataFrame:
    """Array: every locus spelled out, including hom-reference."""
    rows = []
    for rs in RULE_RSIDS:
        c = lookup(rs)
        if c is None or not c.ref or len(c.ref) != 1:
            continue
        rows.append({"rsid": rs, "chrom": c.chrom, "pos": c.pos,
                     "genotype": c.ref.upper() * 2, "alt_dosage": 0,
                     "source": "array", "depth": 30})
    df = pd.DataFrame(rows).set_index("rsid")
    return assay.stamp(df, assay.ARRAY)


def test_positive_control_wgs_really_does_produce_gap_entries() -> None:
    """Guards every banned-phrase assertion below against passing on nothing."""
    result = build_supplement_stack(_wgs_frame(absent=tuple(RULE_RSIDS[:3])))
    assert result["n_chip_gaps"] >= 3, (
        "the positive control produced no gap entries, so the wording "
        "assertions in this module would pass vacuously"
    )


def test_wgs_supplement_output_never_says_chip() -> None:
    result = build_supplement_stack(_wgs_frame(absent=tuple(RULE_RSIDS[:3])))
    html = render_supplements_html(result, "wgs").lower()
    assert result["n_chip_gaps"] >= 3           # non-vacuity, restated locally
    offenders = [p for p in BANNED if p in html]
    assert not offenders, (
        f"whole-genome supplement output uses array-era wording {offenders}; "
        f"these loci were sequenced, not skipped by a chip"
    )


def test_array_supplement_output_still_says_chip() -> None:
    """The array wording is TRUE for an array. Fixing WGS must not erase it."""
    frame = _array_frame()
    frame = frame.drop(index=frame.index[:3])
    result = build_supplement_stack(assay.stamp(frame, assay.ARRAY))
    html = render_supplements_html(result, "array").lower()
    assert result["n_chip_gaps"] >= 3
    assert any(p in html for p in BANNED), (
        "array output lost its chip wording, which was correct for an array"
    )


def test_gap_entries_separate_a_coverage_gap_from_a_knowledge_gap() -> None:
    """A locus absent from the callset is not the same failure as a locus
    that was sequenced and that GenomeLens cannot interpret."""
    result = build_supplement_stack(_wgs_frame(absent=tuple(RULE_RSIDS[:3])))
    gaps = result["chip_gaps"]
    assert gaps
    kinds = {g["gap_kind"] for g in gaps}
    assert kinds == {"assay_coverage"}, (
        f"loci dropped from the callset must be classified as a coverage gap, "
        f"got {kinds}"
    )
    for g in gaps:
        assert "was sequenced, but" not in g["reasoning"], (
            "a locus absent from the callset must not be described as sequenced"
        )


def test_array_and_wgs_agree_on_the_same_biology() -> None:
    """Same genotypes, two representations, one interpretation."""
    a = build_supplement_stack(_array_frame())
    w = build_supplement_stack(_wgs_frame())
    assert a["n_chip_gaps"] == w["n_chip_gaps"] == 0
    names = lambda r: sorted(x["name"] for t in r["tiers"].values() for x in t)
    assert names(a) == names(w), (
        "array and block-compressed WGS forms of the same genotypes produced "
        "different supplement stacks"
    )


@pytest.mark.parametrize("kind,expected", [(assay.WGS, False), (assay.ARRAY, True)])
def test_vocabulary_follows_the_stamped_assay(kind, expected) -> None:
    says_chip = "chip" in assay.gap_heading(kind).lower()
    assert says_chip is expected


def test_assay_is_stamped_not_inferred_from_row_contents() -> None:
    """A WGS callset whose panel loci are all explicit ALT calls carries no
    reference blocks. Inferring the assay from row contents calls that an
    array and prints "chip gap" on a whole genome."""
    df = pd.DataFrame([{"rsid": "rs1", "chrom": "1", "pos": 1,
                        "genotype": "AG", "alt_dosage": 1, "source": "explicit"}]
                      ).set_index("rsid")
    assert assay.assay_of(df) == assay.UNKNOWN      # nothing to infer from
    assert assay.assay_of(assay.stamp(df, assay.WGS)) == assay.WGS


def test_the_stamp_survives_the_concat_in_vcf_enrichment() -> None:
    """`enrich_and_profile_vcf` rebuilds the frame with `pd.concat`, which
    does not carry `.attrs`. Losing the stamp there puts array-era prose back
    on a whole genome, silently and only on real VCF runs."""
    stamped = assay.stamp(
        pd.DataFrame([{"rsid": "rs1", "genotype": "AG"}]).set_index("rsid"),
        assay.WGS)
    extra = pd.DataFrame([{"rsid": "rs2", "genotype": "CC"}]).set_index("rsid")

    naive = pd.concat([stamped, extra])
    assert assay.assay_of(naive) == assay.UNKNOWN      # the failure being guarded

    preserved = pd.concat([stamped, extra])
    preserved.attrs.update(dict(stamped.attrs))
    assert assay.assay_of(preserved) == assay.WGS


def test_genome_input_preserves_the_stamp_through_real_enrichment() -> None:
    """The same property, measured by running the production code path on a
    real gVCF rather than by reading its source. A source scan would pass on
    the word "attrs" appearing anywhere nearby."""
    import tempfile

    from core import genome_input

    # The rows must hit CURATED REGISTRY POSITIONS with no rsID in the file,
    # because that is the only branch that concatenates -- and the concat is
    # what drops `.attrs`. A VCF that triggers no back-fill exercises nothing.
    vcf = (
        "##fileformat=VCFv4.2\n"
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End position">\n'
        "##contig=<ID=chr1,length=248956422>\n"
        "##contig=<ID=chr22,length=50818468>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n"
        "chr1\t11796321\t.\tC\tT\t50\tPASS\t.\tGT:DP\t0/1:30\n"
        "chr1\t11794419\t.\tT\tG\t50\tPASS\t.\tGT:DP\t0/1:30\n"
        "chr22\t19963748\t.\tG\tA\t50\tPASS\t.\tGT:DP\t0/1:30\n"
    )
    with tempfile.NamedTemporaryFile("w", suffix=".vcf", delete=False) as fh:
        fh.write(vcf)
        path = fh.name

    frame = assay.stamp(
        pd.DataFrame([{"rsid": "rs1", "chrom": "1", "pos": 100,
                       "genotype": "AG", "alt_dosage": 1,
                       "source": "explicit"}]).set_index("rsid"),
        assay.WGS)
    assert assay.assay_of(frame) == assay.WGS          # precondition

    enriched, profile = genome_input.enrich_and_profile_vcf(
        frame, path, "grch38", log=lambda *_a, **_k: None)

    assert profile.get("backfilled"), (
        "no rows were back-filled, so the concat that drops .attrs never ran "
        "and this test proves nothing"
    )
    assert assay.assay_of(enriched) == assay.WGS, (
        "the assay stamp did not survive enrich_and_profile_vcf; every "
        "coverage sentence downstream degrades on real VCF runs"
    )
