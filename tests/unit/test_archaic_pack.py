# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The optional archaic-segment pack (Sprime calls, Browning et al. 2018): its builder, its reader, its report block and its installer (2026-12-13).

SYNTHETIC FILES ONLY. Every archive here is written by this test in the Sprime score-table layout the tool's documentation states (CHROM, POS, ID, REF, ALT, SEGMENT, ALLELE,
SCORE); none is a download of the real dataset (its file URLs are behind a bot challenge; the pack's installer takes the files a person downloads). What is held:

  * WITH THE PACK NOT INSTALLED the deep-ancestry result and its HTML are byte-for-byte what they were before the pack existed (two SHA-256 hashes taken at the commit before
    the pack, below), and the result has no `archaic_sprime` key;
  * the builder keeps only autosomal single-nucleotide sites that are not strand-ambiguous, drops a site two populations call with different alleles, checks each archive
    against the pinned size and hash and writes nothing when anything is wrong;
  * a person's count is over the sites READ (an unread site is never a zero), counts the introgressed allele whether it is ALT or REF, reads a file on the other strand, is
    refused on GRCh38 or an unknown build, and reads a whole-genome callset only where reference blocks make homozygous reference known.
"""
from __future__ import annotations

import hashlib
import io
import json
import tarfile
import zipfile

import numpy as np
import pandas as pd
import pytest

import setup as S
from ancestry import archaic_pack as A
from ancestry import deep
from core.data_licence import ASSETS, CommercialUse, unreviewed, usable
from report.pages.ancestry import build_deep_ancestry_html
from tools.builders import build_sprime_archaic as B

# taken from the unmodified commit (a4bea23) with `ancestry.deep.analyze_deep_ancestry` and `report.pages.ancestry.build_deep_ancestry_html` on `BASELINE_FRAME`
BASELINE_ANALYZE_SHA256 = "e78730254424093b5f764daa86c6d0f9207273e31bf779375776fe3fd8d17bec"
BASELINE_HTML_SHA256 = "e1a3524230611cb61769a4ad9c95b6d3fb8612917408c202b70d1e6130fc2d74"
BASELINE_FRAME = {
    "rs11024102": "CC", "rs2549794": "TC", "rs35044562": "AA", "rs73921499": "TA",
    "rs4988235": "AA", "rs16891982": "GG", "rs1426654": "AA", "rs12913832": "AA",
    "rs1042602": "AA", "rs1805007": "CC"}

HEADER = "CHROM\tPOS\tID\tREF\tALT\tSEGMENT\tALLELE\tSCORE"
POPS = ("AAA", "BBB", "CCC")


# ── a synthetic dataset ────────────────────────────────────────────────────────

def _line(chrom, pos, ref, alt, seg, allele, score, extra=""):
    return f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t{seg}\t{allele}\t{score}" + (f"\t{extra}" if extra else "")


def _r1_site(k):
    """Region 1: ten sites 100 bp apart on chromosome 1; even k have ALT introgressed (A>G), odd k have REF introgressed (C>T)."""
    return (100_000 + 100 * k, "A", "G", 1) if k % 2 == 0 else (100_000 + 100 * k, "C", "T", 0)


R2_SITES = [(500_000 + 50 * k, "G", "A", 1) for k in range(12)]           # region 2: twelve sites, ALT introgressed
R3_SITES = [(2_000_000 + 100 * k, "A", "G", 1) for k in range(3)]         # region 3 on chromosome 2


def _member(tar: tarfile.TarFile, name: str, text: str | bytes) -> None:
    data = text.encode() if isinstance(text, str) else text
    info = tarfile.TarInfo(name)
    info.size = len(data)
    tar.addfile(info, io.BytesIO(data))


def _archive(pop: str) -> bytes:
    buf = io.BytesIO()
    with tarfile.open(fileobj=buf, mode="w:gz") as tar:
        if pop == "AAA":
            rows = [HEADER]
            rows += [_line(1, p, r, a, 1, al, 150000 + k) for k, (p, r, a, al) in enumerate(_r1_site(i) for i in range(10))]
            rows += [_line(1, 100_050, "A", "T", 1, 1, 150000),            # strand-ambiguous: dropped
                     _line(1, 100_060, "A", "AT", 1, 1, 150000),           # an insertion: dropped
                     _line(1, 100_070, "A", "C,G", 1, 1, 150000),          # multi-allelic: dropped
                     _line(1, 100_080, "A", "C", 1, 2, 150000),            # allele index 2 on a biallelic record: dropped
                     _line(1, 300_000, "A", "C", 2, 1, 120000),            # a site BBB calls with the other allele: dropped from both
                     "1\tnot-a-number\t.\tA\tC\t1\t1\t1"]                  # malformed: counted
            _member(tar, "AAA/chr1.score", "\n".join(rows) + "\n")
            _member(tar, "AAA/chr2.score", "\n".join(["CHROM\tPOS\tID\tREF\tALT\tSEGMENT\tALLELE\tSCORE\tEXTRA"]
                                                    + [_line(2, p, r, a, 1, al, 130000, "x") for p, r, a, al in R3_SITES]) + "\n")
            _member(tar, "AAA/chrX.score", "\n".join([HEADER, _line("X", 5_000, "A", "G", 1, 1, 130000)]) + "\n")
            _member(tar, "AAA/sprime.log", "SPrime 0.0 (synthetic)\nnothing to read here\n")
            _member(tar, "AAA/._chr1.score", b"\x00\x05\x16\x07 macOS resource fork, not a table")
        elif pop == "BBB":
            rows = [HEADER] + [_line(1, p, r, a, 7, al, 160000 + k) for k, (p, r, a, al) in enumerate(_r1_site(i) for i in range(3, 10))]
            rows.append(_line(1, 300_000, "A", "C", 8, 0, 110000))
            _member(tar, "BBB/chr1.score", "\n".join(rows) + "\n")
        else:                                                              # a table with no header line: the eight columns in order
            rows = [_line(1, p, r, a, 3, al, 140000 + k) for k, (p, r, a, al) in enumerate(R2_SITES)]
            _member(tar, "CCC/chr1.score", "\n".join(rows) + "\n")
    return buf.getvalue()


@pytest.fixture
def archives(tmp_path, monkeypatch):
    """The three synthetic archives written to a folder, with the builder's pins pointed at them."""
    src = tmp_path / "source"
    src.mkdir()
    pins = {}
    for pop in POPS:
        data = _archive(pop)
        (src / f"{pop}{B.ARCHIVE_SUFFIX}").write_bytes(data)
        pins[pop] = (len(data), hashlib.sha256(data).hexdigest())
    monkeypatch.setattr(B, "SOURCE_FILES", pins)
    monkeypatch.setattr(B, "POPULATIONS", POPS)
    return src


@pytest.fixture
def pack_path(archives, tmp_path):
    out = tmp_path / "reference" / "archaic"
    assert B.build(archives, out, log=lambda m: None) == out / B.PACK_NAME
    return out / B.PACK_NAME


# ── the builder ────────────────────────────────────────────────────────────────

def test_the_pinned_listing_is_twenty_archives_of_49_5_megabytes():
    """Read before any fixture replaces the pins: the listing as shipped (sizes and hashes from the dataset's public listing, not from a download)."""
    assert len(B.SOURCE_FILES) == 20 and sum(size for size, _ in B.SOURCE_FILES.values()) == 49_478_919
    assert all(len(sha) == 64 and int(sha, 16) >= 0 for _, sha in B.SOURCE_FILES.values())
    assert "Papuans" in B.SOURCE_FILES and "CEU" in B.SOURCE_FILES and tuple(B.SOURCE_FILES) == B.POPULATIONS


def test_a_score_table_keeps_only_autosomal_non_ambiguous_snvs_and_counts_the_rest():
    text = "\n".join([HEADER, _line(1, 10, "A", "G", 1, 1, 5), _line("chr2", 20, "C", "T", 1, 0, 5), _line("X", 30, "A", "G", 1, 1, 5), _line(1, 40, "A", "T", 1, 1, 5),
                      _line(1, 50, "C", "G", 1, 1, 5), _line(1, 60, "AC", "A", 1, 1, 5), _line(1, 70, "A", "C,G", 1, 1, 5), _line(1, 80, "A", "G", 1, 3, 5), "1\tx"]) + "\n"
    rows, st = B.parse_score_table(text)
    assert rows == [(1, 10, "A", "G", "1", 1, 5.0), (2, 20, "C", "T", "1", 0, 5.0)]
    assert (st["rows"], st["kept"], st["not_autosome"], st["strand_ambiguous"], st["not_a_snv"], st["multi_allelic"], st["bad_allele_index"], st["malformed"]) == (9, 2, 1, 2, 1, 1, 1, 1)


def test_columns_are_read_by_name_and_an_unknown_extra_column_is_recorded_not_read():
    text = "\t".join(["SCORE", "ALLELE", "SEGMENT", "ALT", "REF", "ID", "POS", "CHROM", "WHAT"]) + "\n" + "\t".join(["9", "1", "4", "G", "A", ".", "77", "3", "q"]) + "\n"
    rows, st = B.parse_score_table(text)
    assert rows == [(3, 77, "A", "G", "4", 1, 9.0)] and st["extra_columns"] == ["WHAT"]


def test_a_header_that_lacks_a_documented_column_is_refused_not_guessed():
    with pytest.raises(ValueError, match="SCORE"):
        B.parse_score_table("CHROM\tPOS\tID\tREF\tALT\tSEGMENT\tALLELE\n1\t5\t.\tA\tG\t1\t1\n")


def test_the_builder_merges_the_populations_into_sites_and_regions(pack_path):
    with np.load(pack_path, allow_pickle=False) as z:
        meta = json.loads(str(z["meta"]))
        chrom, pos, ref, alt, intro, pops, score, region = (z[k] for k in ("chrom", "pos", "ref", "alt", "intro", "pops", "score", "region"))
        r_start, r_end, r_n, r_pops, r_chrom = (z[k] for k in ("region_start", "region_end", "region_n", "region_pops", "region_chrom"))
    assert len(pos) == 25 and meta["counts"] == {"sites": 25, "regions": 3, "conflicting_sites_dropped": 1, "sites_outside_every_region": 0}
    assert 300_000 not in set(pos.tolist()), "a site two populations call with different introgressed alleles is dropped, not picked"
    assert not {100_050, 100_060, 100_070, 100_080, 5_000} & set(pos.tolist())
    assert (np.diff(pos[chrom == 1]) > 0).all() and list(chrom[:1]) == [1]
    k0 = int(np.flatnonzero(pos == 100_000)[0])
    assert (A._BASES[ref[k0]], A._BASES[alt[k0]], int(intro[k0]), int(pops[k0])) == ("A", "G", 1, 0b001)
    k3 = int(np.flatnonzero(pos == 100_300)[0])                              # called by AAA and BBB; REF is the introgressed allele
    assert (A._BASES[ref[k3]], A._BASES[alt[k3]], int(intro[k3]), int(pops[k3]), round(float(score[k3]))) == ("C", "T", 0, 0b011, 160000), "the highest score of the populations"
    assert list(r_start) == [100_000, 500_000, 2_000_000] and list(r_end) == [100_900, 500_550, 2_000_200]
    assert list(r_n) == [10, 12, 3] and list(r_pops) == [0b011, 0b100, 0b001] and list(r_chrom) == [1, 1, 2]
    assert set(region.tolist()) == {0, 1, 2}
    assert meta["transformed"] is True and "doi:10.17632/y7hyt83vxr.1" in meta["attribution"] and "CC BY 4.0" in meta["attribution"] and "Changes:" in meta["attribution"]
    assert meta["source"]["license"] == "CC BY 4.0" and meta["build"] == "grch37" and meta["extra_columns_not_read"] == ["EXTRA"]
    aaa = next(f for f in meta["files"] if f["file"].startswith("AAA"))
    assert (aaa["files_read"], aaa["strand_ambiguous"], aaa["not_a_snv"], aaa["multi_allelic"], aaa["bad_allele_index"], aaa["malformed"], aaa["not_autosome"]) == (3, 1, 1, 1, 1, 1, 1)


def test_the_log_file_and_a_resource_fork_inside_an_archive_are_skipped_not_parsed(archives):
    frame, st = B.read_population((archives / f"AAA{B.ARCHIVE_SUFFIX}").read_bytes())
    assert st["files_read"] == 3 and st["files_skipped"] == [], "the log and the resource fork are not tables; the X table is read and keeps no autosomal row"
    assert len(frame) == 14, "ten region-1 sites and the conflicting site on chromosome 1 (dropped later, in the merge), three on chromosome 2"


def test_a_zip_of_the_archives_builds_the_same_table_as_the_folder(archives, tmp_path):
    z = tmp_path / "download_all.zip"
    with zipfile.ZipFile(z, "w") as zf:
        for f in sorted(archives.iterdir()):
            zf.write(f, f"Sprime results/{f.name}")
    a, b = B.build(archives, tmp_path / "a", log=lambda m: None), B.build(z, tmp_path / "b", log=lambda m: None)
    with np.load(a) as za, np.load(b) as zb:
        assert all(np.array_equal(za[k], zb[k]) for k in za.files if k != "meta")


@pytest.mark.parametrize("damage", ["missing", "changed", "short"])
def test_a_missing_or_altered_archive_is_refused_and_nothing_is_written(archives, tmp_path, damage):
    victim = archives / f"BBB{B.ARCHIVE_SUFFIX}"
    if damage == "missing":
        victim.unlink()
    elif damage == "changed":
        data = bytearray(victim.read_bytes())
        data[-1] ^= 0xFF
        victim.write_bytes(bytes(data))
    else:
        victim.write_bytes(victim.read_bytes()[:-5])
    out = tmp_path / "out"
    lines: list[str] = []
    assert B.build(archives, out, log=lines.append) is None
    assert not out.exists() or not list(out.iterdir())
    assert any("BBB" in ln for ln in lines)


def test_a_dataset_with_no_readable_row_writes_no_table(tmp_path, monkeypatch):
    src = tmp_path / "source"
    src.mkdir()
    buf = io.BytesIO()
    with tarfile.open(fileobj=buf, mode="w:gz") as tar:
        _member(tar, "x/readme.txt", "no table in here\n")
    (src / f"AAA{B.ARCHIVE_SUFFIX}").write_bytes(buf.getvalue())
    monkeypatch.setattr(B, "SOURCE_FILES", {"AAA": (len(buf.getvalue()), hashlib.sha256(buf.getvalue()).hexdigest())})
    monkeypatch.setattr(B, "POPULATIONS", ("AAA",))
    lines: list[str] = []
    assert B.build(src, tmp_path / "out", log=lines.append) is None
    assert not (tmp_path / "out" / B.PACK_NAME).exists() and not list((tmp_path / "out").glob("*.part")) and any("no Sprime row" in ln for ln in lines)


def test_the_builders_command_line_exit_status(archives, tmp_path):
    assert B.main(["--source", str(archives), "--out", str(tmp_path / "o")]) == 0
    assert B.main(["--source", str(tmp_path / "nothing"), "--out", str(tmp_path / "o2")]) == 1


# ── a person's count ───────────────────────────────────────────────────────────

def _frame(sites_genotypes, build="grch37"):
    df = pd.DataFrame({"chrom": [c for c, _, _ in sites_genotypes], "pos": [p for _, p, _ in sites_genotypes], "genotype": [g for _, _, g in sites_genotypes]},
                      index=[f"rs{i}" for i in range(len(sites_genotypes))])
    df.attrs["build"] = build
    return df


R1_GENOTYPES = {0: "GG", 1: "CC", 2: "TC", 3: "TT", 4: "AG", 5: "CT", 6: "AG", 7: "CT", 8: "AG"}      # k=9 is not read; k=2 is on the other strand (A/G reads as T/C)
R1_DOSES = {0: 2, 1: 2, 2: 1, 3: 0, 4: 1, 5: 1, 6: 1, 7: 1, 8: 1}


def _person(build="grch37"):
    rows = [(1, _r1_site(k)[0], g) for k, g in R1_GENOTYPES.items()]
    rows += [(1, p, "GG") for p, _, _, _ in R2_SITES[:10]]                                      # region 2: homozygous for the other allele at the ten sites read
    return _frame(rows, build)


@pytest.fixture
def installed(pack_path, tmp_path, monkeypatch):
    monkeypatch.setenv("GENOMELENS_HOME", str(tmp_path))
    monkeypatch.setattr(A, "MIN_SITES_READ", 5)
    monkeypatch.setattr(A, "REGION_MIN_READ", 5)
    return pack_path


def test_the_count_is_over_the_sites_read_and_counts_alt_or_ref_as_the_introgressed_allele(installed):
    r = A.analyze(_person())
    assert r["available"] and r["read_from"] == "genotype file" and r["build"] == "grch37"
    assert r["n_sites_in_table"] == 25 and r["n_sites_read"] == 19, "the ten region-1 sites but one, the ten region-2 sites read: an unread site is not a zero"
    assert r["n_archaic_alleles"] == sum(R1_DOSES.values()) == 10 and r["n_sites_carrying"] == 8 and r["n_sites_homozygous"] == 2
    assert r["share_of_alleles"] == round(10 / 38, 4)
    assert r["n_regions_in_table"] == 3 and r["n_regions_assessed"] == 2 and r["n_regions_most_sites_carry"] == 1
    top = r["regions"]
    assert len(top) == 1 and (top[0]["chrom"], top[0]["start"], top[0]["end"]) == (1, 100_000, 100_900)
    assert (top[0]["n_sites_read"], top[0]["n_sites_carrying"], top[0]["n_archaic_alleles"], top[0]["n_populations_called"]) == (9, 8, 10, 2)
    assert r["n_populations_in_table"] == 3 and "doi:10.17632/y7hyt83vxr.1" in r["attribution"] and "10.1016/j.cell.2018.02.031" in r["citation"]


def test_a_person_who_carries_none_of_the_alleles_counts_zero_over_the_same_sites(installed):
    rows = [(1, _r1_site(k)[0], "AA" if k % 2 == 0 else "TT") for k in range(10)] + [(1, p, "GG") for p, _, _, _ in R2_SITES]
    r = A.analyze(_frame(rows))
    assert r["available"] and r["n_sites_read"] == 22 and r["n_archaic_alleles"] == 0 and r["regions"] == [] and r["n_regions_most_sites_carry"] == 0


def test_too_few_sites_read_gives_no_count_and_says_how_many(installed, monkeypatch):
    monkeypatch.setattr(A, "MIN_SITES_READ", 50)
    r = A.analyze(_person())
    assert r["available"] is False and r["n_sites_read"] == 19 and "Too few" in r["reason"] and "19 of 25" in r["reason"]


@pytest.mark.parametrize("build, phrase", [("grch38", "GRCh38"), ("unknown", "could not be determined"), ("", "could not be determined")])
def test_another_build_or_an_unknown_one_is_not_read_and_nothing_is_lifted(installed, build, phrase):
    r = A.analyze(_person(build))
    assert r["available"] is False and phrase in r["reason"] and "No coordinates are moved" in r["reason"] and "n_archaic_alleles" not in r
    assert A.load().position_table("grch38").empty and A.load().position_table("hg38").empty


def test_the_callers_build_wins_over_the_frame_and_the_frame_is_the_fallback(installed):
    assert A.analyze(_person("grch38"), build="grch37")["available"]
    assert A.analyze(_person("grch37"), build="grch38")["available"] is False
    assert A.analyze(_person("grch37"), build="hg19")["available"]


def test_a_damaged_table_is_reported_and_does_not_raise(installed):
    installed.write_bytes(b"not an npz file")
    r = A.analyze(_person())
    assert r["available"] is False and r["pack_installed"] is True and "setup.py --archaic" in r["reason"]


def test_no_table_installed_means_no_answer_at_all(tmp_path, monkeypatch):
    monkeypatch.setenv("GENOMELENS_HOME", str(tmp_path))
    assert A.load() is None and A.analyze(_person()) is None and deep.analyze_archaic_sprime(_person(), "grch37") is None


def test_the_table_is_read_as_a_table_the_dosage_helper_is_exact():
    alt = np.array([0.0, 1.0, 2.0, np.nan, 1.0])
    intro = np.array([1, 1, 1, 1, 0], dtype=np.int8)
    got = A.archaic_dose(alt, intro)
    assert got[:3].tolist() == [0.0, 1.0, 2.0] and np.isnan(got[3]) and got[4] == 1.0
    assert A.archaic_dose(np.array([0.0, 2.0]), np.array([0, 0], dtype=np.int8)).tolist() == [2.0, 0.0]


def test_the_callset_subset_is_spread_evenly_and_is_the_same_every_time():
    assert A._thin(3, 10).tolist() == [0, 1, 2]
    idx = A._thin(1000, 10)
    assert len(idx) == 10 and idx[0] == 0 and idx[-1] == 999 and (np.diff(idx) > 0).all() and A._thin(1000, 10).tolist() == idx.tolist()


@pytest.mark.parametrize("frame_enough", [5_000, 5])
def test_a_sequencing_file_is_never_counted_from_its_rows_but_a_chip_is(installed, monkeypatch, frame_enough):
    """A sequencing frame has rows only where the person differs from the reference (or at a block's first position), so a tally over its rows, however many, would be a tally over the
    carriers' sites. The same frame stamped as a chip is counted, because a chip's absent site is simply not on the chip."""
    from core import assay
    monkeypatch.setattr(A, "FRAME_ENOUGH", frame_enough)
    chip, wgs = _person(), _person()
    assay.stamp(chip, assay.ARRAY)
    assay.stamp(wgs, assay.WGS)
    assert A.analyze(chip)["available"] is True
    r = A.analyze(wgs)
    assert r["available"] is False and "cannot tell homozygous reference from not covered" in r["reason"] and r["n_sites_read"] == 0
    variant_only = _person()
    variant_only.attrs["variant_only_callset"] = True
    assert A.analyze(variant_only)["available"] is False


# ── a whole-genome callset ─────────────────────────────────────────────────────

pysam = pytest.importorskip("pysam")


def _gvcf_header(chr1_length):
    return ("##fileformat=VCFv4.2\n" f"##contig=<ID=chr1,length={chr1_length}>\n"
            '##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n##INFO=<ID=MinDP,Number=1,Type=Integer,Description="Min DP">\n'
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
            '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">\n##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">\n'
            '##source=DRAGEN\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n')


def _gvcf(tmp_path, *, blocks=True, chr1_length=249_250_621, name="g"):
    """Chromosome 1's table sites for a person who carries the introgressed allele once at every region-1 site and not at all in region 2: ALT dose 1 where ALT is
    introgressed (even k), 1 where REF is (odd k: REF dose 1 means ALT dose 1), reference blocks at region 2 (ALT dose 0, ALT introgressed)."""
    lines = []
    for k in range(10):
        p, ref, alt, _ = _r1_site(k)
        lines.append(f"chr1\t{p}\t.\t{ref}\t{alt}\t50\tPASS\t.\tGT:DP:GQ:AD\t0/1:30:60:15,15")
    if blocks:
        for p, _, _, _ in R2_SITES:
            lines.append(f"chr1\t{p}\t.\tG\t<NON_REF>\t.\tPASS\tEND={p};MinDP=30\tGT:DP:GQ\t0/0:30:99")
    raw = tmp_path / f"{name}.vcf"
    raw.write_text(_gvcf_header(chr1_length) + "\n".join(sorted(lines, key=lambda s: int(s.split("\t")[1]))) + "\n")
    gz = str(raw) + ".gz"
    pysam.tabix_compress(str(raw), gz, force=True)
    pysam.tabix_index(gz, preset="vcf", force=True)
    return gz


def _with_reader(path, build="GRCh37"):
    from core import evidence
    return evidence.use_reader(evidence.EvidenceReader(path, build))


def test_a_whole_genome_callset_is_read_through_its_reference_blocks(installed, tmp_path):
    tiny = _frame([(1, 1, "AA")])                                           # a frame reduced to curated rsIDs: it holds none of the table's sites
    with _with_reader(_gvcf(tmp_path)):
        r = A.analyze(tiny)
    assert r["available"] and r["read_from"] == "sequencing callset"
    assert r["n_sites_read"] == 22, "chromosome 1's ten region-1 sites and twelve region-2 sites; chromosome 2 is not in the file, so unread"
    assert r["n_archaic_alleles"] == 10 and r["n_sites_carrying"] == 10 and r["n_sites_homozygous"] == 0
    assert [(g["start"], g["end"], g["n_archaic_alleles"]) for g in r["regions"]] == [(100_000, 100_900, 10)]


def test_a_sequencing_frame_is_read_from_the_callset_and_not_from_its_rows(installed, tmp_path):
    from core import assay
    frame = assay.stamp(_person(), assay.WGS)                                # nineteen rows that hold table sites, and a callset whose truth differs from them
    with _with_reader(_gvcf(tmp_path)):
        r = A.analyze(frame)
    assert r["available"] and r["read_from"] == "sequencing callset" and r["n_sites_read"] == 22 and r["n_archaic_alleles"] == 10 and r["n_sites_asked"] == 25


def test_a_variants_only_callset_cannot_say_hom_ref_from_not_covered_so_it_is_not_read(installed, tmp_path):
    with _with_reader(_gvcf(tmp_path, blocks=False)):
        r = A.analyze(_frame([(1, 1, "AA")]))
    assert r["available"] is False and "reference blocks" in r["reason"]


def test_a_callset_on_another_build_is_not_read(installed, tmp_path):
    with _with_reader(_gvcf(tmp_path, chr1_length=248_956_422), "GRCh38"):
        r = A.analyze(_frame([(1, 1, "AA")]))
    assert r["available"] is False and "GRCh38" in r["reason"] and "no coordinates are moved" in r["reason"]


def test_a_big_table_is_thinned_for_the_callset_and_still_reads_evenly(installed, tmp_path, monkeypatch):
    monkeypatch.setattr(A, "CALLSET_MAX_SITES", 12)
    monkeypatch.setattr(A, "MIN_SITES_READ", 3)
    monkeypatch.setattr(A, "REGION_MIN_READ", 2)
    with _with_reader(_gvcf(tmp_path)):
        r = A.analyze(_frame([(1, 1, "AA")]))
    assert r["available"] and r["read_from"] == "sequencing callset" and 3 <= r["n_sites_read"] <= 12 and r["n_sites_asked"] == 12 and r["n_sites_in_table"] == 25
    da = deep.analyze_deep_ancestry(_baseline_frame(), build="grch37")
    da["archaic_sprime"] = r
    html = build_deep_ancestry_html(da)
    assert "of the 12 sites asked (an evenly spaced subset of the 25 in the table)" in html and "table sites read" not in html


# ── not installed: nothing changes ────────────────────────────────────────────

def _baseline_frame():
    return pd.DataFrame({"genotype": dict(BASELINE_FRAME)})


def _hashes(da):
    return (hashlib.sha256(json.dumps(da, sort_keys=True, default=str).encode()).hexdigest(), hashlib.sha256(build_deep_ancestry_html(da).encode()).hexdigest())


def test_with_the_pack_not_installed_the_deep_ancestry_result_and_page_are_byte_identical(tmp_path, monkeypatch):
    monkeypatch.setenv("GENOMELENS_HOME", str(tmp_path))
    da = deep.analyze_deep_ancestry(_baseline_frame(), y_result={"terminal_haplogroup": "R1b"}, mt_result=None, build="grch37")
    assert "archaic_sprime" not in da and sorted(da) == ["ancient_populations", "available", "european_axis", "haplogroup_timeline", "neanderthal"]
    assert _hashes(da) == (BASELINE_ANALYZE_SHA256, BASELINE_HTML_SHA256)
    assert _hashes(deep.analyze_deep_ancestry(_baseline_frame(), y_result={"terminal_haplogroup": "R1b"}, mt_result=None)) == (BASELINE_ANALYZE_SHA256, BASELINE_HTML_SHA256)


def test_with_the_pack_installed_only_one_key_and_one_block_are_added(installed):
    da = deep.analyze_deep_ancestry(_baseline_frame(), y_result={"terminal_haplogroup": "R1b"}, mt_result=None, build="grch37")
    extra = da.pop("archaic_sprime")
    assert extra["pack_installed"] is True and extra["available"] is False               # the curated-rsID frame holds no table site
    assert _hashes(da) == (BASELINE_ANALYZE_SHA256, BASELINE_HTML_SHA256), "everything else in the result and the page is what it was"


def test_the_installed_page_shows_the_count_the_credit_and_the_caveats_and_ranks_no_one(installed):
    da = deep.analyze_deep_ancestry(_baseline_frame(), y_result=None, mt_result=None)
    da["archaic_sprime"] = A.analyze(_person())
    html = build_deep_ancestry_html(da)
    assert "Archaic-Segment Markers" in html and "Archaic-matching alleles" in html
    assert ">10<" in html and "19 of 25 table sites read" in html and "chr1:100,000-100,900" in html
    assert "8 of the sites read carry at least one allele" in html and "(2 carry two)" in html
    for must in ("doi:10.17632/y7hyt83vxr.1", "CC BY 4.0", "Changes:", "10.1016/j.cell.2018.02.031", "population-history information only", "ranks no group", "not an ancestry percentage",
                 "not comparable between files", "GRCh37 coordinates"):
        assert must in html, must
    block = html.split("Archaic-Segment Markers")[1].split("<h3")[0].lower()
    for never in ("percentile", "higher than", "lower than", "most archaic", "risk", "$", "trait of", "disease"):
        assert never not in block, never
    assert A.analyze(_person())["attribution"] in html.replace("&quot;", '"').replace("&amp;", "&")


def test_an_unread_build_shows_its_reason_where_the_count_would_be(installed):
    da = deep.analyze_deep_ancestry(_baseline_frame(), y_result=None, mt_result=None)
    da["archaic_sprime"] = A.analyze(_person("grch38"))
    html = build_deep_ancestry_html(da)
    assert "Archaic-Segment Markers" in html and "GRCh37 only" in html and "Archaic-matching alleles" not in html


def test_a_deep_ancestry_result_is_available_on_the_pack_alone(installed):
    df = _person()
    da = deep.analyze_deep_ancestry(df, build="grch37")
    assert da["neanderthal"]["available"] is False and da["archaic_sprime"]["available"] and da["available"] is True


def test_the_pack_never_reads_the_network_or_writes_while_analyzing(installed, monkeypatch):
    import socket
    monkeypatch.setattr(socket, "socket", lambda *a, **k: pytest.fail("a socket was opened while analyzing"))
    before = sorted(p.name for p in installed.parent.iterdir())
    assert A.analyze(_person())["available"]
    assert sorted(p.name for p in installed.parent.iterdir()) == before


# ── the installer ──────────────────────────────────────────────────────────────

@pytest.fixture
def home(tmp_path, monkeypatch):
    ref = tmp_path / "ref"
    ref.mkdir()
    monkeypatch.setattr(S, "REF_DIR", ref)
    monkeypatch.setattr(S, "ARCHAIC_DIR", ref / "archaic")
    monkeypatch.setattr(S, "download_to", lambda *a, **k: pytest.fail("the installer must not fetch anything"))
    return ref


def test_the_installer_downloads_nothing_and_says_how_to_install_by_hand(home, capsys):
    assert S.setup_archaic() is False
    out = capsys.readouterr().out
    assert "https://data.mendeley.com/datasets/y7hyt83vxr/1" in out and "Download All" in out and "--archaic-from" in out and "49.5 MB" in out
    assert not (home / "archaic").exists(), "a refused install writes nothing"


def test_the_installer_builds_from_the_files_the_person_names_and_skips_a_table_already_there(home, archives, capsys):
    assert S.setup_archaic(archives) is True
    assert (home / "archaic" / S.ARCHAIC_TABLE_NAME).exists() and not list((home / "archaic").glob("*.part"))
    first = (home / "archaic" / S.ARCHAIC_TABLE_NAME).stat().st_mtime_ns
    assert S.setup_archaic(archives) is True and "already present" in capsys.readouterr().out
    assert (home / "archaic" / S.ARCHAIC_TABLE_NAME).stat().st_mtime_ns == first
    assert S.setup_archaic(archives, force=True) is True


def test_the_installer_uses_the_default_drop_folder(home, archives):
    drop = home / "archaic" / "source"
    drop.mkdir(parents=True)
    for f in archives.iterdir():
        (drop / f.name).write_bytes(f.read_bytes())
    assert S.setup_archaic() is True


def _stub_main(monkeypatch, tmp_path, argv):
    ref = tmp_path / "r"
    monkeypatch.setattr(S, "REF_DIR", ref)
    monkeypatch.setattr(S, "ARCHAIC_DIR", ref / "archaic")
    monkeypatch.setattr("sys.argv", ["setup.py", *argv])
    for name in ("check_java", "check_python_packages", "check_disk_space", "setup_beagle", "setup_pgs_catalog", "setup_pgs_af", "setup_ancestry", "setup_evidence_packs", "write_manifest"):
        monkeypatch.setattr(S, name, lambda *a, **k: True)
    monkeypatch.setattr(S, "setup_clinvar", lambda force=False: True)


def test_asked_for_by_name_a_missing_download_is_a_failure_under_all_it_is_not(monkeypatch, tmp_path):
    _stub_main(monkeypatch, tmp_path, ["--archaic"])
    assert S.main() == 1
    _stub_main(monkeypatch, tmp_path / "b", ["--all"])
    assert S.main() == 0, "an optional table that was not downloaded must not fail the whole install"


def test_all_builds_the_table_when_its_files_are_in_the_drop_folder(monkeypatch, tmp_path, archives):
    _stub_main(monkeypatch, tmp_path, ["--all"])
    drop = tmp_path / "r" / "archaic" / "source"
    drop.mkdir(parents=True)
    for f in archives.iterdir():
        (drop / f.name).write_bytes(f.read_bytes())
    assert S.main() == 0 and (tmp_path / "r" / "archaic" / S.ARCHAIC_TABLE_NAME).exists()


def test_the_installer_and_the_reader_name_the_same_file_in_the_same_place(monkeypatch, tmp_path):
    assert S.ARCHAIC_TABLE_NAME == A.PACK_NAME == B.PACK_NAME
    monkeypatch.setenv("GENOMELENS_HOME", str(tmp_path))
    assert A.default_path() == tmp_path / "reference" / "archaic" / S.ARCHAIC_TABLE_NAME
    assert S.ARCHAIC_DIR.name == "archaic" and S.ARCHAIC_DIR.parent == S.REF_DIR


# ── its license row ────────────────────────────────────────────────────────────

def test_the_license_row_records_cc_by_and_its_attribution():
    a = ASSETS["sprime_archaic"]
    assert a.commercial_use is CommercialUse.PERMITTED_WITH_ATTRIBUTION and usable("sprime_archaic", commercial=True)[0] is True and a.share_alike is False
    assert "CC BY 4.0" in a.licence and "10.17632/y7hyt83vxr.1" in a.attribution and "10.1016/j.cell.2018.02.031" in a.attribution
    assert a.path == "reference/archaic/sprime_grch37.npz" and a.bundle_paths == () and a.disposition == "FETCH_OR_USER_SUPPLIED"
    assert "sprime_archaic" not in unreviewed()
    assert "bot challenge" in a.notes and "not from a download" in a.version
