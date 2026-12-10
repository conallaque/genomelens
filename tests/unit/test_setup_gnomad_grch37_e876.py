# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""setup.py --gnomad --build grch37 (2026-12-06, ledger E-876): a GRCh37 genome's rarity screen had no table to read.

The GRCh38 gnomAD table is refused for a GRCh37 genome (it is keyed on another build), and setup.py could only fetch that one: `--build` reached the
AlphaMissense table alone. GATK's Mutect2 resource for the b37 reference is published as a plain VCF of 14 GB with no bgzipped copy and no tabix index,
so setup now downloads it, bgzips and indexes it, names it with `b37` (the build check reads the name) and removes the plain file. Nothing here touches
the network or a real reference folder: the downloader is replaced by one that writes a small fake VCF, and every folder is under tmp_path.
"""
from __future__ import annotations

import fnmatch
import gzip
import struct
import sys
import urllib.parse

import pytest
from test_novel_variants import _write_vcf

pysam = pytest.importorskip("pysam")

import setup as S  # noqa: E402
from risk import novel_variants as nv  # noqa: E402

HEADER = ('##fileformat=VCFv4.2\n##INFO=<ID=AC,Number=A,Type=Integer,Description="Allele count">\n'
          '##INFO=<ID=AF,Number=A,Type=Float,Description="Allele Frequency">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n')
B37_VCF = HEADER + ("1\t1000\t.\tC\tT\t50\tPASS\tAC=3;AF=1.0E-4\n"                 # contigs as the b37 file names them: no `chr`, and no ##contig lines
                    "1\t2000\t.\tG\tA\t50\tPASS\tAC=900;AF=0.30\n"
                    "2\t5000\t.\tG\tA\t50\tPASS\tAC=100;AF=0.25\n"
                    "22\t20000\t.\tA\tG\t50\tPASS\tAC=9;AF=9.0E-4\n"
                    "X\t300\t.\tC\tG\t50\tPASS\tAC=1;AF=3.0E-6\n")
HG38_VCF = HEADER + ("chr1\t1000\t.\tC\tT\t50\tPASS\tAC=900;AF=0.30\n"                # the same coordinate with another frequency: a mix-up of the two builds shows
                     "chr2\t5000\t.\tG\tA\t50\tPASS\tAC=500;AF=0.50\n")


def _fake_download(text: str):
    """A stand-in for setup.download_to that records its calls, keeps its skip-when-present rule and writes `text`."""
    calls: list[tuple[str, str]] = []

    def dl(url, dest, label="", **kw):
        calls.append((url, dest.name))
        if dest.exists() and dest.stat().st_size > 0:
            return True
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_text(text)
        return True
    return dl, calls


@pytest.fixture
def ref(tmp_path, monkeypatch):
    r = tmp_path / "reference"
    r.mkdir()
    monkeypatch.setattr(S, "REF_DIR", r)
    monkeypatch.setattr(S, "check_disk_space", lambda path, gb: True)
    return r


@pytest.fixture
def b37(ref, monkeypatch):
    dl, calls = _fake_download(B37_VCF)
    monkeypatch.setattr(S, "download_to", dl)
    return ref / "gnomad", calls


def _table_files(d):
    return sorted(p.name for p in d.iterdir())


def _tbi_preset(gz):
    with gzip.open(str(gz) + ".tbi", "rb") as fh:
        raw = fh.read(36)
    _magic, _n_ref, fmt, col_seq, col_beg, col_end, *_ = struct.unpack("<4siiiiiiii", raw)
    return fmt, col_seq, col_beg, col_end


def test_the_b37_table_is_downloaded_bgzipped_indexed_and_the_plain_file_removed(b37):
    d, calls = b37
    assert S.setup_gnomad(build="hg19") is True
    assert calls == [(S._GNOMAD_AF_B37, "gnomad.af_only.b37.vcf")]
    assert _table_files(d) == ["gnomad.af_only.b37.vcf.gz", "gnomad.af_only.b37.vcf.gz.tbi"]        # no plain VCF, no .part
    assert _tbi_preset(d / S._GNOMAD_B37_NAME) == (2, 1, 2, 0)                                      # the VCF preset, as the GRCh38 table's own index
    tbx = pysam.TabixFile(str(d / S._GNOMAD_B37_NAME))
    assert tbx.fetch("2", 4999, 5000).__next__() == "2\t5000\t.\tG\tA\t50\tPASS\tAC=100;AF=0.25"
    assert {"1", "2", "22", "X"} <= set(tbx.contigs)
    tbx.close()


@pytest.mark.parametrize("build", ["hg19", "grch37", "b37", "GRCh37", "HG19"])
def test_every_grch37_spelling_installs_the_b37_table(b37, build):
    d, calls = b37
    assert S.setup_gnomad(build=build) is True
    assert [u for u, _ in calls] == [S._GNOMAD_AF_B37] and (d / S._GNOMAD_B37_NAME).exists()


@pytest.mark.parametrize("build", ["hg38", "grch38", "", "anything"])
def test_every_other_build_keeps_the_grch38_download_exactly_as_before(ref, monkeypatch, build):
    dl, calls = _fake_download("x")
    monkeypatch.setattr(S, "download_to", dl)
    S.setup_gnomad(build=build)
    assert calls == [(S._GNOMAD_AF_HG38, "gnomad.af_only.hg38.vcf.gz"), (S._GNOMAD_AF_HG38 + ".tbi", "gnomad.af_only.hg38.vcf.gz.tbi")]
    S.setup_gnomad()                                                                                  # and the default is GRCh38
    assert calls[2:] == calls[:2]


def test_a_finished_table_is_not_downloaded_again_and_a_leftover_plain_file_is_removed(b37):
    d, calls = b37
    assert S.setup_gnomad(build="hg19")
    (d / "gnomad.af_only.b37.vcf").write_text("left behind")
    assert S.setup_gnomad(build="hg19") is True
    assert len(calls) == 1 and _table_files(d) == ["gnomad.af_only.b37.vcf.gz", "gnomad.af_only.b37.vcf.gz.tbi"]


def test_a_run_that_stopped_anywhere_is_finished_by_the_next_without_a_new_download(b37):
    d, calls = b37
    plain = d / "gnomad.af_only.b37.vcf"
    d.mkdir(parents=True)
    plain.write_text(B37_VCF)                                                                         # the download finished, nothing else did
    (d / "gnomad.af_only.b37.vcf.gz.part").write_bytes(b"half a bgzip file")                          # and an interrupted compress left its part
    assert S.setup_gnomad(build="hg19") is True
    assert calls == [] and _table_files(d) == ["gnomad.af_only.b37.vcf.gz", "gnomad.af_only.b37.vcf.gz.tbi"]
    (d / "gnomad.af_only.b37.vcf.gz.tbi").unlink()                                                    # compressed, but stopped before the index
    assert S.setup_gnomad(build="hg19") is True
    assert calls == [] and (d / "gnomad.af_only.b37.vcf.gz.tbi").exists()


def test_without_enough_disk_nothing_is_downloaded(ref, monkeypatch):
    dl, calls = _fake_download(B37_VCF)
    monkeypatch.setattr(S, "download_to", dl)
    monkeypatch.setattr(S, "check_disk_space", lambda path, gb: gb < 17)                              # the table needs about 18 GB
    assert S.setup_gnomad(build="hg19") is False
    assert calls == [] and _table_files(ref / "gnomad") == []


def test_a_download_that_does_not_finish_leaves_no_table(ref, monkeypatch):
    monkeypatch.setattr(S, "download_to", lambda url, dest, label="", **k: False)
    assert S.setup_gnomad(build="hg19") is False
    assert _table_files(ref / "gnomad") == []


def test_a_file_that_is_not_the_b37_table_is_not_left_under_the_b37_name(ref, monkeypatch, capsys):
    dl, _ = _fake_download(HG38_VCF)                                                                  # contigs named chr1, chr2: a GRCh38-style file
    monkeypatch.setattr(S, "download_to", dl)
    assert S.setup_gnomad(build="hg19") is False
    assert _table_files(ref / "gnomad") == ["gnomad.af_only.b37.vcf"]                                 # the plain file is kept to look at; no .gz, no index
    assert "not the b37 table" in capsys.readouterr().out
    registry_pattern = next(p.glob for p in nv._registry() if p.name == "gnomAD")
    assert [n for n in _table_files(ref / "gnomad") if fnmatch.fnmatch(n, registry_pattern)] == [], "nothing the table registry could pick up"


def test_force_starts_over(b37):
    d, calls = b37
    assert S.setup_gnomad(build="hg19")
    (d / S._GNOMAD_B37_NAME).write_bytes(b"stale")
    assert S.setup_gnomad(build="hg19", force=True) is True
    assert len(calls) == 2
    tbx = pysam.TabixFile(str(d / S._GNOMAD_B37_NAME))
    assert len(list(tbx.fetch("1"))) == 2
    tbx.close()


def test_the_name_says_grch37_the_registry_finds_it_and_nothing_half_built_matches():
    registry_glob = next(p.glob for p in nv._registry() if p.name == "gnomAD")
    assert nv.table_build(S._GNOMAD_B37_NAME) == "grch37" and nv.table_build("gnomad.af_only.hg38.vcf.gz") == "grch38"
    assert fnmatch.fnmatch(S._GNOMAD_B37_NAME, registry_glob)
    for half_built in ("gnomad.af_only.b37.vcf", "gnomad.af_only.b37.vcf.part", "gnomad.af_only.b37.vcf.gz.part", "gnomad.af_only.b37.vcf.gz.tbi"):
        assert not fnmatch.fnmatch(half_built, registry_glob), half_built
    u = urllib.parse.urlparse(S._GNOMAD_AF_B37)
    assert (u.scheme, u.netloc) == ("https", "storage.googleapis.com") and u.path.endswith("/somatic-b37/af-only-gnomad.raw.sites.vcf")


def test_a_grch37_run_reads_the_b37_table_and_a_grch38_run_the_other_even_with_both_on_disk(ref, monkeypatch):
    monkeypatch.setattr(nv, "REFERENCE_DIR", ref)
    hg38 = ref / "gnomad" / "gnomad.af_only.hg38.vcf"
    hg38.parent.mkdir(parents=True)
    hg38.write_text(HG38_VCF)
    pysam.tabix_index(str(hg38), preset="vcf", force=True)
    gnomad = next(p for p in nv._registry() if p.name == "gnomAD")
    assert gnomad.resolve("grch37") is False and "grch38" in gnomad.reject_reason          # with only the GRCh38 table: refused, as before
    dl, _ = _fake_download(B37_VCF)
    monkeypatch.setattr(S, "download_to", dl)
    assert S.setup_gnomad(build="grch37")
    assert gnomad.resolve("grch37") and gnomad.build == "grch37" and gnomad.source.endswith("gnomad.af_only.b37.vcf.gz")
    assert nv.frequency_for(gnomad, "2", 5000, "G", "A", "grch37").af == pytest.approx(0.25)       # the b37 table's frequency, not the GRCh38 decoy's 0.5
    assert gnomad.resolve("grch38") and gnomad.source.endswith("gnomad.af_only.hg38.vcf.gz") and gnomad.build == "grch38"
    assert nv.frequency_for(gnomad, "2", 5000, "G", "A", "grch38").af == pytest.approx(0.50)


def test_the_whole_screen_on_a_grch37_genome_now_tests_rarity_against_the_b37_table(ref, monkeypatch, tmp_path):
    monkeypatch.setattr(nv, "REFERENCE_DIR", ref)
    am = ref / "alphamissense"
    am.mkdir(parents=True)
    raw = am / "AlphaMissense_hg19.tsv"                       # an hg19 table; the older class name is used so this test does not depend on the class-name mapping
    raw.write_text("".join(f"{c}\t{p}\t{r}\t{a}\thg19\tU1\tT1\tp.X\t0.97\tlikely_pathogenic\n" for c, p, r, a in (("1", 1000, "C", "T"), ("1", 2000, "G", "A"))))
    pysam.tabix_compress(str(raw), str(raw) + ".gz", force=True)
    pysam.tabix_index(str(raw) + ".gz", seq_col=0, start_col=1, end_col=1, force=True)
    raw.unlink()
    hg38 = ref / "gnomad" / "gnomad.af_only.hg38.vcf"
    hg38.parent.mkdir(parents=True)
    hg38.write_text(HG38_VCF)                                  # a GRCh38 table on disk, as on the real machine
    pysam.tabix_index(str(hg38), preset="vcf", force=True)
    vcf = _write_vcf(tmp_path, [("1", 1000, "C", "T", "0/1"), ("1", 2000, "G", "A", "0/1")])
    before = nv.analyze_novel_variants(vcf, "grch37")
    assert before["frequency_screen_performed"] is False and before["n_frequency_unresolved"] == 2
    dl, _ = _fake_download(B37_VCF)
    monkeypatch.setattr(S, "download_to", dl)
    assert S.setup_gnomad(build="grch37")
    after = nv.analyze_novel_variants(vcf, "grch37")
    assert after["frequency_screen_performed"] is True
    assert after["n_confirmed_rare"] == 1 and after["n_frequency_unresolved"] == 0           # 1:1000 at AF 1e-4 is rare; 1:2000 at AF 0.30 is common
    assert after["n_predicted_damaging"] == 2


def test_the_manifest_lists_the_b37_table_with_its_build(b37):
    d, _ = b37
    assert S.setup_gnomad(build="hg19")
    gnomad = S._predictors_record([])["gnomAD"]
    assert gnomad["present"] is True
    f = next(x for x in gnomad["files"] if x["file"].endswith("gnomad.af_only.b37.vcf.gz"))
    assert f["build"] == "grch37" and f["indexed"] is True and f["present"] is True


@pytest.fixture
def cli(tmp_path, monkeypatch):
    """setup.main() with every step that would install or probe something replaced; records the gnomAD calls."""
    monkeypatch.setattr(S, "REF_DIR", tmp_path / "reference")
    for name in ("check_java", "check_python_packages", "write_predictor_licenses", "write_manifest", "setup_alphamissense", "setup_revel", "setup_spliceai", "setup_cadd"):
        monkeypatch.setattr(S, name, lambda *a, **k: None)
    monkeypatch.setattr(S, "check_disk_space", lambda *a, **k: True)
    calls: list[tuple[bool, str]] = []
    result = {"value": True}

    def gnomad(force=False, build="hg38"):
        calls.append((force, build))
        return result["value"]
    monkeypatch.setattr(S, "setup_gnomad", gnomad)

    def run(*argv):
        monkeypatch.setattr(sys, "argv", ["setup.py", *argv])
        return S.main()
    return run, calls, result


def test_the_command_line_hands_the_build_to_the_gnomad_step(cli):
    run, calls, _ = cli
    assert run("--gnomad", "--build", "grch37") == 0 and calls == [(False, "hg19")]
    calls.clear()
    assert run("--gnomad", "--build", "hg19", "--predictors-refresh") == 0 and calls == [(True, "hg19")]
    calls.clear()
    assert run("--gnomad") == 0 and calls == [(False, "hg38")]                                         # no build named: GRCh38, as before


def test_the_predictors_option_does_not_start_the_14_gb_download(cli):
    run, calls, _ = cli
    assert run("--predictors", "--build", "grch37") == 0
    assert calls == [(False, "hg38")]                                                                  # setup_predictors still asks for the GRCh38 table only


def test_a_failed_b37_install_makes_the_run_exit_non_zero(cli):
    run, calls, result = cli
    result["value"] = False
    assert run("--gnomad", "--build", "grch37") == 1
