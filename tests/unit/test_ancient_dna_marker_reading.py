# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Ancient-DNA page genotypes come from the reads when a BAM is given, else from the file, and each says which (2026-10-27).

Pinned behavior: a BAM genotype needs 8 confidently placed reads (mapping quality 50 or more) and an allele fraction
inside a genotype band; a third base above 10% of reads refuses the site; when the reads and the VCF disagree both
are kept and the conflict is flagged. Without reads, an absent row on a variant-only VCF is "not observed" (never
homozygous reference); the C/G marker is not read from a chip; a chip genotype on the opposite strand is read by
complement; a marker whose curated alleles disagree with their allele records is refused. "History" markers near
diet and immune genes and "medical" markers (MC1R red-hair alleles, HFE C282Y) are never read from a genome. The BAMs here are synthetic, written with pysam in a temporary folder.
"""
from __future__ import annotations

import pandas as pd
import pysam
import pytest

from ancestry import ancient_dna as ad
from ancestry import ancient_dna_data as vd
from ancestry import ancient_dna_reads as vr
from core import assay
from core.callable_regions import CallableRegionMask, use_mask
from core.reads import ReadSource

LCT, HERC2, SLC45A2, KITLG, ERAP2 = "rs4988235", "rs12913832", "rs16891982", "rs12821256", "rs2549794"
FULL = CallableRegionMask.from_intervals([(str(c), 0, 300_000_000) for c in range(1, 23)], name="test full",
                                         assembly="GRCh38")
GRCH38 = {"chr1": 248956422, "chr2": 242193529, "chr3": 198295559, "chr5": 181538259, "chr7": 159345973,
          "chr15": 101991189, "chrX": 156040895, "chrY": 57227415, "chrM": 16569}


def make_bam(tmp_path, piles, half: int = 50) -> ReadSource:
    """A sorted, indexed BAM with `n` reads of 2*half+1 bp carrying `base` at each (contig, 1-based pos, base, mq, n)."""
    header = pysam.AlignmentHeader.from_dict(
        {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": k, "LN": v} for k, v in GRCH38.items()]})
    raw, path = tmp_path / "raw.bam", tmp_path / "reads.bam"
    with pysam.AlignmentFile(str(raw), "wb", header=header) as out:
        for k, (contig, pos, base, mq, n) in enumerate(piles):
            for i in range(n):
                seg = pysam.AlignedSegment(header)
                seg.query_name = f"r{k}_{i}"
                seg.reference_id = header.get_tid(contig)
                seg.reference_start = pos - 1 - half
                seg.query_sequence = "C" * half + base + "C" * half
                seg.flag = 0
                seg.mapping_quality = mq
                seg.cigar = ((0, 2 * half + 1),)
                seg.query_qualities = pysam.qualitystring_to_array("I" * (2 * half + 1))
                out.write(seg)
    pysam.sort("-o", str(path), str(raw))
    pysam.index(str(path))
    return ReadSource(str(path), expect_build="grch38")


def _frame(rows=(), kind=assay.WGS):
    df = pd.DataFrame(list(rows), columns=["rsid", "chrom", "pos", "genotype", "source"]).set_index("rsid")
    df.attrs["build"] = "grch38"
    assay.stamp(df, kind)
    return df


def _marker(result, rsid):
    return next(m for m in result["markers"] if m["rsid"] == rsid)


def _lct_pos() -> int:
    return int(next(m for m in vd.PANEL_MARKERS if m["rsid"] == LCT)["pos_grch38"])


def test_the_marker_table_matches_its_allele_records():
    assert vd.validate_markers() == []
    assert len(vd.PANEL_MARKERS) == 14
    assert {m["category"] for m in vd.PANEL_MARKERS} == {"trait", "medical", "history"}
    assert {m["gene"] for m in vd.PANEL_MARKERS if m["category"] == "medical"} == {"MC1R", "HFE"}


# ── from the reads ───────────────────────────────────────────────────────────
def test_a_heterozygote_is_read_from_the_bam_and_a_disagreeing_vcf_is_flagged(tmp_path):
    rs = make_bam(tmp_path, [("chr2", _lct_pos(), "A", 60, 10), ("chr2", _lct_pos(), "G", 60, 10)])
    df = _frame([(LCT, "2", _lct_pos(), "GG", "wgs")])
    call = _marker(ad.analyze_ancient_dna(df, read_source=rs), LCT)["call"]
    assert (call["source"], call["copies"], call["genotype"]) == (vr.READS, 1, "AG")
    assert call["reads"]["counts"]["A"] == 10 and call["conflict"] and call["file_copies"] == 0


def test_reads_fill_a_reference_genotype_a_variant_only_vcf_never_lists(tmp_path):
    rs = make_bam(tmp_path, [("chr2", _lct_pos(), "G", 60, 20)])
    call = _marker(ad.analyze_ancient_dna(_frame(), read_source=rs), LCT)["call"]
    assert (call["source"], call["genotype"], call["copies"], call["conflict"]) == (vr.READS, "GG", 0, False)


@pytest.mark.parametrize("piles,why", [
    ([("A", 60, 3)], "only 3 confident reads"),
    ([("A", 20, 30)], "not confidently placed"),
    ([("A", 60, 10), ("G", 60, 6), ("T", 60, 4)], "third base"),
    ([("A", 60, 18), ("G", 60, 4)], "between genotype bands"),
])
def test_thin_unplaced_or_ambiguous_reads_fall_back_to_the_file(tmp_path, piles, why):
    rs = make_bam(tmp_path, [("chr2", _lct_pos(), b, mq, n) for b, mq, n in piles])
    df = _frame([(LCT, "2", _lct_pos(), "AA", "wgs")])
    call = _marker(ad.analyze_ancient_dna(df, read_source=rs), LCT)["call"]
    assert why in call["reads"]["why"]
    assert (call["source"], call["copies"]) == (vr.VCF_RECORD, 2)


def test_a_position_without_reads_says_so(tmp_path):
    rs = make_bam(tmp_path, [("chr2", 1_000_000, "A", 60, 10)])
    call = _marker(ad.analyze_ancient_dna(_frame(), read_source=rs), LCT)["call"]
    assert call["copies"] is None and "no reads at this position" in call["why"]


def test_a_y_base_is_read_only_at_allowed_positions(tmp_path):
    rs = make_bam(tmp_path, [("chrY", 2_781_480, "T", 60, 5), ("chrY", 2_800_000, "G", 60, 5)])
    ymap = vr.ReadBackedY(rs, {123: "A"}, {2_781_480})
    assert ymap.get(123) == "A"                        # seeded from the VCF, never re-read
    assert ymap.get(2_781_480) == "T" and ymap.from_reads == 1
    assert ymap.get(2_800_000) == ""                   # not a marker position of the sub-tree
    assert ymap.queried == 1


def test_the_mtdna_panel_is_called_from_the_reads(tmp_path):
    from ancestry.mt_haplogroup import MTDNA_MARKERS
    from core.mt_reference import reference_base
    # every panel position at the rCRS base, with 12 single-base reads (10398 and 10400 are two bases apart): the
    # rCRS is an H mitochondrion
    piles = [("chrM", int(m["pos"]), reference_base(int(m["pos"])), 60, 12) for m in MTDNA_MARKERS
             if reference_base(int(m["pos"]))]
    rs = make_bam(tmp_path, piles, half=0)
    mt = vr.mt_from_reads(rs)
    assert mt["haplogroup"] == "H" and mt["positions_read"] == len({p[1] for p in piles})


# ── from the file ────────────────────────────────────────────────────────────
def test_a_wgs_genotype_is_counted_on_the_plus_strand():
    df = _frame([(LCT, "2", 135851076, "AG", "wgs"), (HERC2, "15", 28120472, "GG", "wgs"),
                 (SLC45A2, "5", 33951588, "CG", "wgs")])
    res = ad.analyze_ancient_dna(df)
    assert [_marker(res, r)["call"]["copies"] for r in (LCT, HERC2, SLC45A2)] == [1, 2, 1]
    assert _marker(res, LCT)["call"]["source"] == vr.VCF_RECORD


def test_an_absent_row_on_a_variant_only_vcf_is_not_observed_not_reference():
    call = _marker(ad.analyze_ancient_dna(_frame()), LCT)["call"]
    assert call["copies"] is None and call["why"] == "not observed in this file"


def test_a_producer_vouched_region_reads_as_reference_and_says_so():
    with use_mask(FULL):
        call = _marker(ad.analyze_ancient_dna(_frame()), LCT)["call"]
    assert (call["genotype"], call["copies"], call["source"]) == ("GG", 0, vr.MASK_REFERENCE)


def test_the_c_g_marker_is_not_read_from_a_chip():
    df = _frame([(SLC45A2, "5", 33951588, "GG", "array")], kind=assay.ARRAY)
    call = _marker(ad.analyze_ancient_dna(df), SLC45A2)["call"]
    assert call["copies"] is None and "strand-ambiguous" in call["why"]


def test_a_chip_genotype_on_the_opposite_strand_is_read_by_complement():
    df = _frame([(HERC2, "15", 28120472, "CC", "array")], kind=assay.ARRAY)   # G/A reported as C/T
    call = _marker(ad.analyze_ancient_dna(df), HERC2)["call"]
    assert call["copies"] == 2 and call["source"] == vr.CHIP_RECORD and "opposite strand" in call["why"]


@pytest.mark.parametrize("gt", ["NN", "--", "A", "AT"])
def test_an_unusable_genotype_is_not_read(gt):
    df = _frame([(LCT, "2", 135851076, gt, "array")], kind=assay.ARRAY)
    assert _marker(ad.analyze_ancient_dna(df), LCT)["call"]["copies"] is None


def test_a_marker_without_an_engine_coordinate_says_why_on_a_vcf(monkeypatch):
    """A VCF without rsIDs names a marker only through data/rsid_grch38_coordinates.tsv.

    KITLG rs12821256 had no row there until the curated database's rsIDs joined the builder's demand (2026-11-10).
    Every trait and medical marker now has one, so the branch is exercised by withholding KITLG's coordinate.
    """
    import core.rsid_coordinates as rc
    assert rc.lookup(KITLG) is not None
    assert _marker(ad.analyze_ancient_dna(_frame()), KITLG)["call"]["why"] == "not observed in this file"
    real = rc.lookup
    monkeypatch.setattr(rc, "lookup", lambda rs: None if rs == KITLG else real(rs))
    call = _marker(ad.analyze_ancient_dna(_frame()), KITLG)["call"]
    assert call["copies"] is None and "no GRCh38 coordinate" in call["why"]
    df = _frame([(KITLG, "12", 88934558, "CT", "array")], kind=assay.ARRAY)   # a chip names it by rsID
    assert _marker(ad.analyze_ancient_dna(df), KITLG)["call"]["copies"] == 1


def test_a_marker_failing_the_identity_gate_is_refused(monkeypatch):
    bad = tuple({**m, "ref_grch38": "T"} if m["rsid"] == LCT else m for m in vd.PANEL_MARKERS)
    monkeypatch.setattr(vd, "PANEL_MARKERS", bad)
    assert any(p.startswith(LCT) for p in vd.validate_markers(check_fasta=False))
    df = _frame([(LCT, "2", 135851076, "AA", "wgs")])
    call = _marker(ad.analyze_ancient_dna(df), LCT)["call"]
    assert call["copies"] is None and "allele records" in call["why"]


def test_history_markers_are_never_read_from_a_genome(tmp_path):
    pos = int(next(m for m in vd.PANEL_MARKERS if m["rsid"] == ERAP2)["pos_grch38"])
    rs = make_bam(tmp_path, [("chr5", pos, "C", 60, 20)])
    df = _frame([(ERAP2, "5", pos, "CC", "wgs")])
    res = ad.analyze_ancient_dna(df, read_source=rs)
    for m in res["markers"]:
        if m["category"] == "history":
            assert m["call"]["copies"] is None and m["call"]["source"] == vr.NOT_READ, m["rsid"]


def test_medical_markers_are_never_read_even_when_the_reads_and_the_file_have_them(tmp_path):
    """MC1R red-hair alleles and HFE C282Y carry medical meaning: population history only, never a genotype."""
    hfe = next(m for m in vd.PANEL_MARKERS if m["rsid"] == "rs1800562")
    r160w = next(m for m in vd.PANEL_MARKERS if m["rsid"] == "rs1805008")
    rs = make_bam(tmp_path, [("chr6", int(hfe["pos_grch38"]), "A", 60, 20),
                             ("chr16", int(r160w["pos_grch38"]), "T", 60, 20)])
    df = _frame([("rs1800562", "6", int(hfe["pos_grch38"]), "AA", "wgs"),
                 ("rs1805008", "16", int(r160w["pos_grch38"]), "TT", "wgs")])
    res = ad.analyze_ancient_dna(df, read_source=rs)
    medical = [m for m in res["markers"] if m["category"] == "medical"]
    assert len(medical) == 4
    for m in medical:
        assert m["call"]["copies"] is None and m["call"]["source"] == vr.NOT_READ, m["rsid"]
        assert "genotype" not in m["call"]
