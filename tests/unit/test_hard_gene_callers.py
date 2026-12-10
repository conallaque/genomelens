# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Slicer and the CYP2D6 (Cyrius) and HLA (T1K) adapters, on synthetic data: no caller, no genome. 2026-10-20."""
from __future__ import annotations

from pathlib import Path

import pytest

pysam = pytest.importorskip("pysam")

from core import read_slices as rs
from core.cyp2d6_cyrius import Cyp2d6Call, call_cyp2d6, cyrius_regions, parse_cyrius_tsv
from core.hla_t1k import HlaAllele, HlaTyping, parse_t1k_genotype, two_field, type_hla

L22, L6 = 50_818_468, 170_805_979


def _bam(path: Path, names=("22", "6", "MT"), reads=(("22", 42_126_000), ("22", 42_126_050), ("6", 31_350_000))) -> str:
    lens = {"22": L22, "6": L6, "MT": 16569, "chr22": L22, "chr6": L6, "chrM": 16569}
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": n, "LN": lens[n]} for n in names]}
    with pysam.AlignmentFile(str(path), "wb", header=hdr) as out:
        for i, (c, pos) in enumerate(sorted(reads, key=lambda x: (names.index(x[0]), x[1]))):
            a = pysam.AlignedSegment(out.header)
            a.query_name, a.query_sequence = f"r{i}", "ACGT" * 25
            a.query_qualities = pysam.qualitystring_to_array("I" * 100)
            a.reference_id, a.reference_start, a.mapping_quality, a.cigarstring, a.flag = names.index(c), pos, 60, "100M", 0
            out.write(a)
    pysam.index(str(path))
    return str(path)


def test_slice_renames_to_the_callers_spelling_and_writes_each_read_once(tmp_path):
    src = _bam(tmp_path / "p.bam")
    out = tmp_path / "work" / "s.bam"
    res = rs.extract_slice(src, [("chr22", 42_125_000, 42_127_000), ("22", 42_126_040, 42_126_200), ("chr6", 31_000_000, 32_000_000)],
                           out, naming="ucsc")
    assert res["reads"] == 3 and res["missing_contigs"] == []
    with pysam.AlignmentFile(str(out)) as f:
        assert f.references[:2] == ("chr22", "chr6") and "chrM" in f.references
        assert f.count("chr22") == 2 and f.count("chr6") == 1


def test_slice_reports_a_contig_the_source_lacks_and_ensembl_naming_strips_chr(tmp_path):
    src = _bam(tmp_path / "p.bam", names=("chr22", "chr6", "chrM"), reads=(("chr22", 42_126_000),))
    out = tmp_path / "w" / "s.bam"
    res = rs.extract_slice(src, [("22", 42_125_000, 42_127_000), ("chr7", 1, 100)], out, naming="ensembl")
    assert res["missing_contigs"] == ["chr7"]
    with pysam.AlignmentFile(str(out)) as f:
        assert f.references == ("22", "6", "MT")


def test_slice_refuses_an_icloud_folder(tmp_path):
    with pytest.raises(rs.SliceError, match="syncs to the cloud"):
        rs.refuse_synced_folder(Path.home() / "Desktop" / "x")
    rs.refuse_synced_folder(Path.home() / "Desktop" / "x.nosync")


def test_fastq_restores_read_orientation(tmp_path):
    src = _bam(tmp_path / "p.bam")
    n = rs.write_fastq(Path(src), tmp_path / "r.fq")
    lines = (tmp_path / "r.fq").read_text().splitlines()
    assert n == 3 and lines[0].startswith("@r") and lines[1] == "ACGT" * 25


def test_cyrius_output_is_parsed_and_none_is_a_no_call(tmp_path):
    p = tmp_path / "c.tsv"
    p.write_text("Sample\tGenotype\tFilter\nslice\t*4/*68+*4\tPASS\n")
    assert parse_cyrius_tsv(p) == ("*4/*68+*4", "PASS")
    p.write_text("Sample\tGenotype\tFilter\nslice\tNone\tLowQ_high_CN\n")
    assert parse_cyrius_tsv(p) == (None, "LowQ_high_CN")


def test_cyrius_regions_come_from_its_own_bed(tmp_path):
    (tmp_path / "data").mkdir()
    (tmp_path / "data" / "CYP2D6_region_38.bed").write_text(
        "chr22\t42123192\t42132032\tCYP2D6\td67\t0.6\nchr6\t32976880\t32978880\tw\tnorm\t0.47\n")
    r = cyrius_regions(tmp_path)
    assert r == [("chr22", 42123192 - 5000, 42132032 + 5000), ("chr6", 32976880 - 200, 32978880 + 200)]


def test_without_the_pinned_tool_both_adapters_say_not_assessed_never_a_genotype(tmp_path):
    src = _bam(tmp_path / "p.bam")
    c = call_cyp2d6(src, tmp_path / "w", tools_root=tmp_path / "no-tools")
    assert c.status == "not_assessed" and not c.usable and c.diplotype is None
    h = type_hla(src, tmp_path / "w", tools_root=tmp_path / "no-tools")
    assert h.status == "not_assessed" and h.carries("B*57:01") is None


def test_t1k_genotype_parsing_two_fields_and_homozygous(tmp_path):
    p = tmp_path / "g.tsv"
    p.write_text("HLA-A\t2\tHLA-A*01:01:01\t30\t60\tHLA-A*11:01:01\t28\t55\t.\n"
                 "HLA-B\t1\tHLA-B*57:01:01:01\t50\t70\t.\t0\t-1\t.\n"
                 "HLA-C\t2\tHLA-C*06:02\t20\t0\tHLA-C*07:01\t20\t40\t.\n")
    g = parse_t1k_genotype(p)
    assert [a.allele for a in g["HLA-A"]] == ["A*01:01", "A*11:01"]
    assert [a.allele for a in g["HLA-B"]] == ["B*57:01", "B*57:01"]
    t = HlaTyping("called", genes=g)
    assert t.carries("B*57:01") is True and t.carries("A*31:01") is False
    assert t.carries("C*06:02") is None                         # quality 0: T1K says ignore, so no absence claim
    assert two_field("HLA-B*15:02:01:01") == "B*15:02"


def test_parallel_slicing_gives_the_same_reads_as_serial(tmp_path):
    reads = tuple(("22", 42_000_000 + 1_000_000 * (i % 7) + 10 * i) for i in range(120)) + (("6", 31_350_000),)
    src = _bam(tmp_path / "p.bam", reads=reads)
    regions = [("chr22", 42_000_000 + 1_000_000 * k - 10, 42_000_000 + 1_000_000 * k + 2_000) for k in range(7)] + [("6", 31_000_000, 32_000_000)]
    a = rs.extract_slice(src, regions, tmp_path / "w1" / "s.bam", workers=1)
    b = rs.extract_slice(src, regions, tmp_path / "w2" / "s.bam", workers=3)
    assert a["reads"] == b["reads"] == len(reads)
    with pysam.AlignmentFile(str(tmp_path / "w1" / "s.bam")) as f1, pysam.AlignmentFile(str(tmp_path / "w2" / "s.bam")) as f2:
        assert sorted(r.query_name for r in f1) == sorted(r.query_name for r in f2)
