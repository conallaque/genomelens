# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Reading a gene and its near-identical paralog together (B21, core/paralog_pooled.py, 2026-11-27): the pooled counts, the copy numbers, the tracts and the refusals.

SYNTHETIC reads only: a small alignment is built from a pair's own site table with a chosen number of gene and paralog copies, and the call is read back. The panel of public genomes the thresholds
come from is in validation/paralog_panel_gba1_gbap1_2026-11-28.json; this file pins the logic, not the validation.
"""
from __future__ import annotations

import json
import pathlib
from dataclasses import replace

import pytest

from core import paralog_pooled as P

pysam = pytest.importorskip("pysam")

ROOT = pathlib.Path(__file__).resolve().parents[2]
READ = 100
CHROM_LEN = 250_000_000


def _pair(n_sites: int = 24, unstable: tuple[int, ...] = ()) -> P.PairConfig:
    """A small pair on chr1: 24 sites 60 bp apart in a 2 kb gene window and its paralog 20 kb below, with unique windows and two controls."""
    sites = tuple(P.Site(f"S{i}", 1_050_000 + 60 * i, 1_030_000 + 60 * i, "C", "T", i not in unstable) for i in range(n_sites))
    return P.PairConfig("TEST", "chr1", "GENE", "PARA", (1_049_500, 1_052_000), (1_029_500, 1_032_000), (1_060_000, 1_063_000), (1_036_000, 1_039_000),
                        ((1_000_000, 1_003_000), (1_070_000, 1_073_000)), sites)


def _reads(af: pysam.AlignmentFile, window: tuple[int, int], depth: float, allele_at: dict[int, list[str]] | None, copies: int, *, mapq: int = 60, flag: int = 0, tag: str = "r") -> int:
    """Write reads covering `window` at `depth`; read k belongs to copy k % copies and carries that copy's base at the positions in `allele_at` ({position: [base of copy 0, copy 1, ...]})."""
    n = 0
    span = window[1] - (window[0] - READ)
    count = max(1, round(span * depth / READ))                  # reads to place so that the mean depth over the window is `depth`, whatever the stride works out to
    for k in range(count):
        start = window[0] - READ + int(k * span / count)
        seq = ["A"] * READ
        for pos, bases in (allele_at or {}).items():
            off = pos - start
            if 0 <= off < READ:
                seq[off] = bases[(k % copies) % len(bases)]
        a = pysam.AlignedSegment(af.header)
        a.query_name = f"{tag}{start}_{k}"
        a.query_sequence = "".join(seq)
        a.flag = flag
        a.reference_id = 0
        a.reference_start = start - 1
        a.mapping_quality = mapq
        a.cigarstring = f"{READ}M"
        a.query_qualities = pysam.qualitystring_to_array("I" * READ)
        af.write(a)
        n += 1
    return n


def make_alignment(path: pathlib.Path, pair: P.PairConfig, *, c_gene: float = 2, c_par: float = 2, depth: float = 30.0, convert: dict[int, int] | None = None,
                   contig: str | None = None, gene_unique_cn: float | None = None, par_unique_cn: float | None = None) -> str:
    """An alignment with `c_gene` copies of the gene and `c_par` of the paralog (each copy contributes depth/2). `convert` maps a site index to how many gene copies carry the PARALOG base there
    (a gene conversion); `gene_unique_cn` and `par_unique_cn` override the depth of the unique windows (a copy-number change the sites do not show)."""
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": contig or pair.chrom, "LN": CHROM_LEN}]}
    unsorted = str(path) + ".unsorted.bam"
    half = depth / 2
    with pysam.AlignmentFile(unsorted, "wb", header=header) as af:
        n_gene, n_par = max(1, round(c_gene)), max(1, round(c_par))
        gene_alleles: dict[int, list[str]] = {}
        for i, s in enumerate(pair.sites):
            copies = [s.gene_allele] * n_gene
            for j in range(min((convert or {}).get(i, 0), n_gene)):
                copies[j] = s.paralog_allele
            gene_alleles[s.gene_pos] = copies
        par_alleles = {s.paralog_pos: [s.par_own] * n_par for s in pair.sites}
        _reads(af, pair.gene_window, c_gene * half, gene_alleles, n_gene, tag="g")
        _reads(af, pair.paralog_window, c_par * half, par_alleles, n_par, tag="p")
        if pair.gene_unique is not None:
            _reads(af, pair.gene_unique, (gene_unique_cn if gene_unique_cn is not None else c_gene) * half, None, 1, tag="gu")
        if pair.paralog_unique is not None:
            _reads(af, pair.paralog_unique, (par_unique_cn if par_unique_cn is not None else c_par) * half, None, 1, tag="pu")
        for w in pair.controls:
            _reads(af, w, 2 * half, None, 1, tag="c")
    pysam.sort("-o", str(path), unsorted)
    pysam.index(str(path))
    pathlib.Path(unsorted).unlink()
    return str(path)


# ── the committed table ─────────────────────────────────────────────────────────────────────────

def test_the_gba_pair_loads_and_every_site_lies_inside_its_windows():
    pair = P.load_pair("GBA1_GBAP1")
    assert (pair.gene, pair.paralog, pair.chrom, pair.reference_build) == ("GBA1", "GBAP1", "chr1", "GRCh38")
    assert len(pair.sites) == 63 and len({s.site_id for s in pair.sites}) == 63
    for s in pair.sites:
        assert pair.gene_window[0] <= s.gene_pos <= pair.gene_window[1] and pair.paralog_window[0] <= s.paralog_pos <= pair.paralog_window[1], s.site_id
        assert s.gene_allele in "ACGT" and s.paralog_allele in "ACGT" and s.gene_allele != s.paralog_allele, s.site_id
    assert [s.gene_pos for s in pair.sites] == sorted(s.gene_pos for s in pair.sites)


def test_four_polymorphic_sites_are_never_used_and_the_l444p_site_is_in_the_table():
    pair = P.load_pair("GBA1_GBAP1")
    assert {s.gene_pos for s in pair.sites if not s.stable} == {155_235_379, 155_235_412, 155_235_540, 155_235_866}
    l444p = next(s for s in pair.sites if s.gene_pos == 155_235_252)
    assert (l444p.gene_allele, l444p.paralog_allele, l444p.paralog_pos, l444p.stable) == ("A", "G", 155_214_625, True)     # c.1448 T>C on the coding strand


def test_the_windows_and_the_regions_a_slice_needs():
    pair = P.load_pair("GBA1_GBAP1")
    regs = pair.regions()
    assert len(regs) == 6 and all(c == "chr1" for c, _, _ in regs) and (("chr1", 155_232_500, 155_237_500) in regs)


def test_the_gene_allele_is_the_grch38_base_at_every_reference_difference_site():
    fa = ROOT / "reference" / "genome" / "GRCh38.fa"
    if not fa.exists():
        pytest.skip("the GRCh38 reference is not installed")
    fasta = pysam.FastaFile(str(fa))
    pair = P.load_pair("GBA1_GBAP1")
    for s in pair.sites:
        assert fasta.fetch("1", s.gene_pos - 1, s.gene_pos).upper() == s.gene_allele, s.site_id


# ── the calls ───────────────────────────────────────────────────────────────────────────────────

def test_two_copies_of_each_give_a_normal_call(tmp_path):
    pair = _pair()
    c = P.read_pair(make_alignment(tmp_path / "n.bam", pair), pair)
    assert c.status == "called" and (c.gene_cn, c.paralog_cn) == (2, 2) and c.expected_fraction == 0.5
    assert abs(c.baseline_fraction - 0.5) < 0.05 and c.tracts == () and c.shifted_sites == () and c.sites_used == 24


@pytest.mark.parametrize("c_gene, c_par, expected", [(2, 3, 0.4), (2, 1, 2 / 3), (1, 2, 1 / 3), (3, 2, 0.6)])
def test_a_copy_number_change_is_read_from_depth_and_the_pooled_fraction_follows_it(tmp_path, c_gene, c_par, expected):
    pair = _pair()
    c = P.read_pair(make_alignment(tmp_path / "cn.bam", pair, c_gene=c_gene, c_par=c_par), pair)
    assert c.status == "called" and (c.gene_cn, c.paralog_cn) == (c_gene, c_par)
    assert abs(c.expected_fraction - expected) < 1e-9 and abs(c.baseline_fraction - expected) < 0.06 and c.tracts == () and c.shifted_sites == ()


def test_one_gene_copy_that_carries_the_paralog_base_over_several_sites_is_a_tract(tmp_path):
    pair = _pair()
    convert = {i: 1 for i in range(8, 14)}                      # sites 8 to 13: one of the two gene copies reads like the paralog
    c = P.read_pair(make_alignment(tmp_path / "t.bam", pair, convert=convert), pair)
    assert c.status == "called" and (c.gene_cn, c.paralog_cn) == (2, 2)
    (t,) = c.tracts
    assert t.direction == "more_paralog_like" and t.sites == 6 and (t.first_gene_pos, t.last_gene_pos) == (pair.sites[8].gene_pos, pair.sites[13].gene_pos)
    assert abs(t.mean_fraction - 0.25) < 0.06 and c.shifted_sites == ()


def test_a_paralog_copy_that_reads_like_the_gene_is_a_tract_in_the_other_direction(tmp_path):
    pair = _pair()
    path = tmp_path / "rev.bam"
    make_alignment(path, pair, c_gene=3, c_par=1)                # three gene-like copies and one paralog copy would be the plain call; here two gene copies carry the paralog base instead
    convert = {i: 2 for i in range(4, 9)}
    c = P.read_pair(make_alignment(tmp_path / "rev2.bam", pair, c_gene=2, c_par=2, convert=convert), pair)
    (t,) = c.tracts
    assert t.direction == "more_paralog_like" and t.sites == 5 and abs(t.mean_fraction - 0.0) < 0.06


def test_a_single_shifted_site_is_reported_as_a_site_not_a_tract(tmp_path):
    pair = _pair()
    # one converted copy shifts a site by 0.25: with Z_SHIFT = 3.5 that needs about 80 informative reads, so the test reads at 60x (120 reads per site); at 30x a lone site stays under the bar by design
    c = P.read_pair(make_alignment(tmp_path / "s.bam", pair, depth=60.0, convert={5: 1}), pair)
    assert c.status == "called" and c.tracts == () and c.shifted_sites == ("S5",)


def test_a_polymorphic_site_is_never_used(tmp_path):
    pair = _pair(unstable=(7,))
    c = P.read_pair(make_alignment(tmp_path / "u.bam", pair, convert={7: 2}), pair)
    assert c.status == "called" and c.sites_used == 23 and c.shifted_sites == () and c.tracts == ()


# ── what it will not say ────────────────────────────────────────────────────────────────────────

def test_low_coverage_is_no_call_never_normal(tmp_path):
    pair = _pair()
    c = P.read_pair(make_alignment(tmp_path / "low.bam", pair, depth=8.0), pair)
    assert c.status == "no_call" and "control windows" in c.reason and c.gene_cn is None and c.tracts == ()


def test_a_copy_number_between_two_integers_is_no_call(tmp_path):
    pair = _pair()
    c = P.read_pair(make_alignment(tmp_path / "frac.bam", pair, gene_unique_cn=1.5), pair)
    assert c.status == "no_call" and "between two integers" in c.reason and c.gene_cn is None and abs(c.gene_copies - 1.5) < 0.1


def test_depth_and_reads_that_disagree_are_no_call(tmp_path):
    pair = _pair()
    c = P.read_pair(make_alignment(tmp_path / "dis.bam", pair, c_gene=2, c_par=2, gene_unique_cn=2, par_unique_cn=2, convert={i: 2 for i in range(24)}), pair)
    assert c.status == "no_call" and "disagree" in c.reason


def test_an_alignment_without_the_loci_is_not_assessed(tmp_path):
    pair = _pair()
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr2", "LN": 1_000_000}]}
    path = tmp_path / "other.bam"
    with pysam.AlignmentFile(str(path), "wb", header=header):
        pass
    pysam.index(str(path))
    c = P.read_pair(str(path), pair)
    assert c.status == "not_assessed" and "no reads" in c.reason


def test_an_unreadable_file_is_not_assessed(tmp_path):
    pair = _pair()
    bad = tmp_path / "bad.bam"
    bad.write_bytes(b"not an alignment")
    assert P.read_pair(str(bad), pair).status == "not_assessed"


# ── which reads count ───────────────────────────────────────────────────────────────────────────

def test_the_contig_may_be_spelled_without_chr(tmp_path):
    pair = _pair()
    c = P.read_pair(make_alignment(tmp_path / "bare.bam", pair, contig="1"), pair)
    assert c.status == "called" and (c.gene_cn, c.paralog_cn) == (2, 2)


def test_reads_of_every_mapping_quality_count_but_secondary_duplicate_and_failed_reads_do_not(tmp_path):
    pair = _pair()
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": CHROM_LEN}]}
    s = pair.sites[0]
    path = tmp_path / "flags.bam"
    with pysam.AlignmentFile(str(path) + ".u.bam", "wb", header=header) as af:
        for tag, mapq, flag in (("q0", 0, 0), ("q60", 60, 0), ("sec", 60, 256), ("sup", 60, 2048), ("dup", 60, 1024), ("qc", 60, 512), ("un", 60, 4)):
            _reads(af, (s.gene_pos - 40, s.gene_pos + 40), 20.0, {s.gene_pos: ["C"]}, 1, mapq=mapq, flag=flag, tag=tag)
    pysam.sort("-o", str(path), str(path) + ".u.bam")
    pysam.index(str(path))
    af = P._open(str(path), None)
    counts = P.count_sites(af, replace(pair, sites=(s,)))
    af.close()
    with_flags = counts[0].gene_x
    only_ok = []
    with pysam.AlignmentFile(str(tmp_path / "ok.u.bam"), "wb", header=header) as af2:
        for tag, mapq, flag in (("q0", 0, 0), ("q60", 60, 0)):
            _reads(af2, (s.gene_pos - 40, s.gene_pos + 40), 20.0, {s.gene_pos: ["C"]}, 1, mapq=mapq, flag=flag, tag=tag)
    pysam.sort("-o", str(tmp_path / "ok.bam"), str(tmp_path / "ok.u.bam"))
    pysam.index(str(tmp_path / "ok.bam"))
    af3 = P._open(str(tmp_path / "ok.bam"), None)
    only_ok = P.count_sites(af3, replace(pair, sites=(s,)))
    af3.close()
    assert with_flags == only_ok[0].gene_x > 0, "the flagged reads must not change the count"


def test_the_engine_reading_carries_the_basis_and_no_sample_identity(tmp_path):
    pair = _pair()
    c = P.read_pair(make_alignment(tmp_path / "e.bam", pair, c_gene=2, c_par=3), pair)
    r = c.engine_reading()
    assert r["status"] == "called" and r["gene_cn"] == 2 and r["paralog_cn"] == 3 and r["expected_fraction"] == 0.4 and r["sites_used"] == 24
    assert set(r) >= {"gene", "paralog", "reason", "gene_copies_estimate", "paralog_copies_estimate", "baseline_fraction", "tracts", "shifted_sites"}
    assert "sample" not in json.dumps(r).lower()


# ── pairs without windows of their own, and a paralog on the other strand ───────────────────────

def _blocks_pair(*, own_gene_window: bool, reverse: bool) -> P.PairConfig:
    """A pair like HBA2/HBA1 (no unique windows: the copies of the shared stretch are counted) or PMS2/PMS2CL (the gene has a unique half, the paralog none; the paralog on the other strand)."""
    comp = {"C": "G", "T": "A"}
    sites = tuple(P.Site(f"B{i}", 1_050_000 + 60 * i, 1_030_000 + 60 * i, "C", "T", True, "", comp["C"] if reverse else "", comp["T"] if reverse else "") for i in range(24))
    return P.PairConfig("BLOCKS", "chr1", "GENE", "PARA", (1_049_500, 1_052_000), (1_029_500, 1_032_000), (1_060_000, 1_063_000) if own_gene_window else None, None,
                        ((1_000_000, 1_003_000), (1_070_000, 1_073_000)), sites, gene_block=(1_049_900, 1_051_500), paralog_block=(1_029_900, 1_031_500))


@pytest.mark.parametrize("c_gene, c_par", [(2, 2), (1, 2), (2, 3), (1, 1), (2, 1)])
def test_a_pair_without_windows_of_its_own_fits_whole_copy_numbers_to_the_shared_stretch_and_the_pooled_fraction(tmp_path, c_gene, c_par):
    pair = _blocks_pair(own_gene_window=False, reverse=False)
    c = P.read_pair(make_alignment(tmp_path / "t.bam", pair, c_gene=c_gene, c_par=c_par), pair)
    assert c.status == "called" and (c.gene_cn, c.paralog_cn, c.total_cn) == (c_gene, c_par, c_gene + c_par)
    assert abs(c.total_copies - (c_gene + c_par)) < 0.3 and abs(c.baseline_fraction - c_gene / (c_gene + c_par)) < 0.06 and abs(c.expected_fraction - c_gene / (c_gene + c_par)) < 1e-9
    assert c.engine_reading()["total_cn"] == c_gene + c_par


def test_a_shared_stretch_whose_depth_is_halfway_between_two_whole_numbers_is_no_call(tmp_path):
    pair = _blocks_pair(own_gene_window=False, reverse=False)
    c = P.read_pair(make_alignment(tmp_path / "t.bam", pair, c_gene=1.5, c_par=2.0), pair)
    assert c.status == "no_call" and "no whole number" in c.reason and c.total_cn is None and abs(c.total_copies - 3.5) < 0.3


@pytest.mark.parametrize("c_gene, c_par", [(2, 2), (2, 3), (2, 1), (1, 2)])
def test_a_gene_with_a_unique_half_and_a_paralog_without_one_reads_the_paralogs_copies_from_the_difference(tmp_path, c_gene, c_par):
    pair = _blocks_pair(own_gene_window=True, reverse=True)
    c = P.read_pair(make_alignment(tmp_path / "t.bam", pair, c_gene=c_gene, c_par=c_par), pair)
    assert c.status == "called" and (c.gene_cn, c.paralog_cn, c.total_cn) == (c_gene, c_par, c_gene + c_par)
    assert abs(c.expected_fraction - c_gene / (c_gene + c_par)) < 1e-9 and abs(c.baseline_fraction - c.expected_fraction) < 0.06


def test_a_paralog_on_the_other_strand_is_read_with_its_own_plus_strand_bases(tmp_path):
    pair = _blocks_pair(own_gene_window=True, reverse=True)
    assert pair.sites[0].par_gene_like == "G" and pair.sites[0].par_own == "A"
    convert = {i: 1 for i in range(6, 12)}
    c = P.read_pair(make_alignment(tmp_path / "t.bam", pair, convert=convert), pair)
    (t,) = c.tracts
    assert t.direction == "more_paralog_like" and t.sites == 6 and abs(t.mean_fraction - 0.25) < 0.06
