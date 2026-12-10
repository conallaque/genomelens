# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""setup.py --revel --build grch37 (2026-12-06, ledger E-877): a GRCh37 genome's missense screen had no REVEL table to read.

The GRCh38 REVEL table is refused for a GRCh37 genome (it is keyed on another build), and setup.py could build only that one. REVEL's zip lists every variant at both its hg19 and its
GRCh38 position, so the GRCh37 table is made from the same download by reading the hg19 column, named with `grch37` (the build check reads the name), and ADDED beside the GRCh38 table.
The real GRCh38 table exists in one folder only, so the tests that matter most here say it is never touched: byte for byte, inode, mode and modification time, after an install and after a
forced rebuild. Nothing here touches the network or a real reference folder: the downloader is replaced by one that writes a small fake zip, and every folder is under tmp_path.
"""
from __future__ import annotations

import fnmatch
import gzip
import hashlib
import io
import os
import struct
import sys
import zipfile

import pytest
from test_novel_variants import _write_vcf

pysam = pytest.importorskip("pysam")

import setup as S  # noqa: E402
from risk import novel_variants as nv  # noqa: E402
from risk import predictor_coverage as pc  # noqa: E402

HEADER = "chr,hg19_pos,grch38_pos,ref,alt,aaref,aaalt,REVEL,Ensembl_transcriptid\n"
ROWS = [
    "2,2000,2500,A,G,K,E,0.812,ENST1\n",
    "1,1000,1900,C,T,R,W,0.644,ENST2\n",
    "1,1000,1900,C,T,R,W,0.700,ENST9\n",       # the same variant on a second transcript: both rows stay, the screen takes the larger
    "1,1100,.,C,A,R,S,0.101,ENST3\n",          # no GRCh38 position: in the GRCh37 table only
    "1,.,1500,G,A,V,M,0.903,ENST4\n",          # no hg19 position: in the GRCh38 table only
    "1,5000,1000,A,T,N,I,0.111,ENST6\n",       # a decoy: GRCh38 position 1000 is a different variant from hg19 position 1000
    "X,3000,3300,T,C,L,P,0.222,ENST5\n",
    "short,row\n",
]


def _zip_bytes(rows=ROWS, header=HEADER):
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w") as z:
        z.writestr("revel_with_transcript_ids", header + "".join(rows))
    return buf.getvalue()


def _fake_download(payload: bytes):
    """A stand-in for setup.download_to that records its calls, keeps its skip-when-present rule and writes `payload`."""
    calls: list[tuple[str, str]] = []

    def dl(url, dest, label="", **kw):
        calls.append((url, dest.name))
        if dest.exists() and dest.stat().st_size > 0:
            return True
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_bytes(payload)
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
def zipped(ref, monkeypatch):
    dl, calls = _fake_download(_zip_bytes())
    monkeypatch.setattr(S, "download_to", dl)
    return ref / "revel", calls


def _names(d):
    return sorted(p.name for p in d.iterdir())


def _tbi_header(gz):
    with gzip.open(str(gz) + ".tbi", "rb") as fh:
        raw = fh.read(36)
    _magic, _n_ref, fmt, col_seq, col_beg, col_end, meta, skip, _l_nm = struct.unpack("<4siiiiiiii", raw)
    return fmt, col_seq, col_beg, col_end, meta, skip


def _grch38_folder(d):
    """The real folder's three files, as they are on the machine: a table, its index, and a mode-600 coverage sidecar, each with a fixed old modification time."""
    d.mkdir(parents=True, exist_ok=True)
    raw = d / "revel_grch38.tsv"
    raw.write_text("1\t1500\tG\tA\t0.903\n1\t1900\tC\tT\t0.644\n")
    pysam.tabix_compress(str(raw), str(raw) + ".gz", force=True)
    pysam.tabix_index(str(raw) + ".gz", seq_col=0, start_col=1, end_col=1, force=True)
    raw.unlink()
    side = d / "revel_grch38.tsv.gz.coverage.json"
    side.write_text('{"format": 1}')
    side.chmod(0o600)
    for f in (d / "revel_grch38.tsv.gz", d / "revel_grch38.tsv.gz.tbi", side):
        os.utime(f, ns=(1_760_000_000_000_000_000, 1_760_000_000_000_000_000))


def _snapshot(d, names=("revel_grch38.tsv.gz", "revel_grch38.tsv.gz.tbi", "revel_grch38.tsv.gz.coverage.json")):
    out = {}
    for n in names:
        st = (d / n).stat()
        out[n] = (st.st_ino, st.st_size, st.st_mtime_ns, st.st_mode, hashlib.sha256((d / n).read_bytes()).hexdigest())
    return out


def test_the_b37_table_is_built_from_the_hg19_column_sorted_bgzipped_indexed_and_the_zip_removed(zipped):
    d, calls = zipped
    assert S.setup_revel(build="hg19") is True
    assert calls == [(S._REVEL_URL, "revel_all.zip")]
    assert _names(d) == ["revel_grch37.tsv.gz", "revel_grch37.tsv.gz.tbi"]                          # no zip, no slim TSV, no .part
    tbx = pysam.TabixFile(str(d / S._REVEL_B37_NAME))
    assert list(tbx.fetch("1")) == ["1\t1000\tC\tT\t0.644", "1\t1000\tC\tT\t0.700", "1\t1100\tC\tA\t0.101", "1\t5000\tA\tT\t0.111"]     # hg19 positions, in order; the GRCh38-only row is absent
    assert list(tbx.fetch("2")) == ["2\t2000\tA\tG\t0.812"] and list(tbx.fetch("X")) == ["X\t3000\tT\tC\t0.222"]
    tbx.close()


def test_the_index_is_the_generic_one_the_grch38_table_has_and_the_coverage_sidecar_accepts_it(zipped, tmp_path):
    d, _ = zipped
    assert S.setup_revel(build="hg19")
    ref38 = tmp_path / "ref38.tsv"
    ref38.write_text("1\t10\tA\tC\t0.5\n")                                                          # an index made the way setup_revel makes the GRCh38 one
    pysam.tabix_compress(str(ref38), str(ref38) + ".gz", force=True)
    pysam.tabix_index(str(ref38) + ".gz", seq_col=0, start_col=1, end_col=1, force=True)
    assert _tbi_header(d / S._REVEL_B37_NAME) == _tbi_header(str(ref38) + ".gz") == (0, 1, 2, 2, ord("#"), 0)
    assert pc.index_position_column(d / S._REVEL_B37_NAME) is not None                              # the sidecar refuses any other kind of index, without saying so


def test_the_sidecar_can_be_built_for_the_new_table_and_survives_a_rename_of_the_files(zipped, tmp_path):
    d, _ = zipped
    assert S.setup_revel(build="hg19")
    table = d / S._REVEL_B37_NAME
    assert pc.build(table, workers=1) is not None and (d / (S._REVEL_B37_NAME + ".coverage.json")).exists()
    moved = tmp_path / "elsewhere"
    moved.mkdir()
    for n in _names(d):
        os.rename(d / n, moved / n)                                                                 # an install is a rename inside one volume: size and mtime stay
    idx = pc.load(moved / S._REVEL_B37_NAME)
    assert idx is not None and idx.contains("1", 1000) and idx.contains("2", 2000)


@pytest.mark.parametrize("build", ["hg19", "grch37", "b37", "GRCh37", "HG19"])
def test_every_grch37_spelling_installs_the_b37_table(zipped, build):
    d, calls = zipped
    assert S.setup_revel(build=build) is True
    assert [u for u, _ in calls] == [S._REVEL_URL] and (d / S._REVEL_B37_NAME).exists() and not (d / "revel_grch38.tsv.gz").exists()


@pytest.mark.parametrize("build", ["hg38", "grch38", "", "anything"])
def test_every_other_build_keeps_the_grch38_table_exactly_as_before(zipped, build):
    d, calls = zipped
    assert S.setup_revel(build=build) is None
    assert calls == [(S._REVEL_URL, "revel_all.zip")] and _names(d) == ["revel_grch38.tsv.gz", "revel_grch38.tsv.gz.tbi"]
    tbx = pysam.TabixFile(str(d / "revel_grch38.tsv.gz"))
    assert [r.split("\t")[1] for r in tbx.fetch("1")] == ["1000", "1500", "1900", "1900"]            # GRCh38 positions
    tbx.close()


def test_the_default_call_is_still_the_grch38_table(zipped):
    d, _ = zipped
    S.setup_revel()
    S.setup_revel(force=True)
    assert _names(d) == ["revel_grch38.tsv.gz", "revel_grch38.tsv.gz.tbi"]


def test_the_row_reader_keeps_its_old_default_and_reads_the_hg19_column_when_asked():
    lines = [HEADER, *ROWS]
    assert [(c, p) for c, p, *_ in S._revel_rows(iter(lines))] == [("2", 2500), ("1", 1900), ("1", 1900), ("1", 1500), ("1", 1000), ("X", 3300)]
    assert [(c, p) for c, p, *_ in S._revel_rows(iter(lines), 1)] == [("2", 2000), ("1", 1000), ("1", 1000), ("1", 1100), ("1", 5000), ("X", 3000)]


def test_the_grch38_files_are_untouched_by_an_install_and_by_a_forced_rebuild(zipped):
    d, calls = zipped
    _grch38_folder(d)
    before = _snapshot(d)
    assert S.setup_revel(build="hg19") is True
    assert _snapshot(d) == before                                                                   # same inode, size, mtime, mode and bytes
    assert sorted(set(_names(d)) - set(before)) == ["revel_grch37.tsv.gz", "revel_grch37.tsv.gz.tbi"]
    assert S.setup_revel(build="hg19", force=True) is True and len(calls) == 2
    assert _snapshot(d) == before
    assert S.setup_revel(build="hg19") is True and len(calls) == 2                                  # a finished table is not built again
    assert _snapshot(d) == before


def test_a_failed_install_leaves_the_grch38_files_alone_too(ref, monkeypatch):
    d = ref / "revel"
    _grch38_folder(d)
    before = _snapshot(d)
    monkeypatch.setattr(S, "download_to", lambda url, dest, label="", **k: False)
    assert S.setup_revel(build="grch37", force=True) is False
    assert _snapshot(d) == before and _names(d) == sorted(before)


def test_force_starts_over_for_this_build_only_and_removes_its_sidecar(zipped):
    d, calls = zipped
    assert S.setup_revel(build="hg19")
    (d / S._REVEL_B37_NAME).write_bytes(b"stale")
    (d / (S._REVEL_B37_NAME + ".coverage.json")).write_text("{}")
    assert S.setup_revel(build="hg19", force=True) is True and len(calls) == 2
    assert not (d / (S._REVEL_B37_NAME + ".coverage.json")).exists()
    tbx = pysam.TabixFile(str(d / S._REVEL_B37_NAME))
    assert len(list(tbx.fetch("1"))) == 4
    tbx.close()


def test_a_run_that_stopped_anywhere_is_finished_by_the_next(zipped):
    d, calls = zipped
    d.mkdir(parents=True)
    (d / "revel_all.zip").write_bytes(_zip_bytes())                                                 # the download finished, nothing else did
    (d / "revel_grch37.tsv.gz.part").write_bytes(b"half a bgzip file")                              # and an interrupted compress left its part
    (d / "revel_grch37.tsv").write_text("junk\n")
    assert S.setup_revel(build="hg19") is True
    assert calls == [] and _names(d) == ["revel_grch37.tsv.gz", "revel_grch37.tsv.gz.tbi"]
    (d / "revel_grch37.tsv.gz.tbi").unlink()                                                        # compressed, but stopped before the index, and the zip already gone
    assert S.setup_revel(build="hg19") is True
    assert calls == [] and (d / "revel_grch37.tsv.gz.tbi").exists()


def test_without_enough_disk_nothing_is_downloaded(ref, monkeypatch):
    dl, calls = _fake_download(_zip_bytes())
    monkeypatch.setattr(S, "download_to", dl)
    monkeypatch.setattr(S, "check_disk_space", lambda path, gb: gb < 9)                              # the table needs about 10 GB
    assert S.setup_revel(build="hg19") is False
    assert calls == [] and _names(ref / "revel") == []


def test_a_download_that_does_not_finish_leaves_no_table(ref, monkeypatch):
    monkeypatch.setattr(S, "download_to", lambda url, dest, label="", **k: False)
    assert S.setup_revel(build="hg19") is False
    assert _names(ref / "revel") == []


def test_a_zip_without_hg19_positions_makes_no_table_under_the_b37_name(ref, monkeypatch):
    dl, _ = _fake_download(_zip_bytes(rows=["1,.,1500,G,A,V,M,0.903,ENST4\n"]))                    # every row lacks its hg19 position
    monkeypatch.setattr(S, "download_to", dl)
    assert S.setup_revel(build="hg19") is False
    registry_pattern = next(p.glob for p in nv._registry() if p.name == "REVEL")
    assert [n for n in _names(ref / "revel") if fnmatch.fnmatch(n, registry_pattern)] == [], "nothing the table registry could pick up"


def test_a_file_that_is_not_the_grch37_table_is_not_left_under_the_b37_name(ref, monkeypatch, capsys):
    dl, _ = _fake_download(_zip_bytes(rows=["chr7,1500,1500,G,A,V,M,0.903,ENST4\n"]))               # contigs named chr7: no chromosome 1 in the index
    monkeypatch.setattr(S, "download_to", dl)
    assert S.setup_revel(build="hg19") is False
    assert "not the GRCh37 table" in capsys.readouterr().out
    registry_pattern = next(p.glob for p in nv._registry() if p.name == "REVEL")
    assert [n for n in _names(ref / "revel") if fnmatch.fnmatch(n, registry_pattern)] == []


def test_the_name_says_grch37_the_registry_finds_it_and_nothing_half_built_matches():
    registry_glob = next(p.glob for p in nv._registry() if p.name == "REVEL")
    assert nv.table_build(S._REVEL_B37_NAME) == "grch37" and nv.table_build("revel_grch38.tsv.gz") == "grch38"
    assert fnmatch.fnmatch(S._REVEL_B37_NAME, registry_glob)
    for half_built in ("revel_grch37.tsv", "revel_grch37.tsv.unsorted", "revel_grch37.tsv.gz.part", "revel_grch37.tsv.gz.tbi", "revel_grch37.tsv.gz.coverage.json", "revel_all.zip", "revel_all.zip.part"):
        assert not fnmatch.fnmatch(half_built, registry_glob), half_built


def test_a_grch37_run_reads_the_b37_table_and_a_grch38_run_the_other_even_with_both_on_disk(zipped, monkeypatch):
    d, _ = zipped
    ref = d.parent
    monkeypatch.setattr(nv, "REFERENCE_DIR", ref)
    assert S.setup_revel() is None                                                                  # the GRCh38 table, as on the real machine
    revel = next(p for p in nv._registry() if p.name == "REVEL")
    assert revel.resolve("grch37") is False and "grch38" in revel.reject_reason and "--build grch37" in revel.reject_reason     # with only the GRCh38 table: refused, as before
    assert S.setup_revel(build="grch37") is True
    assert revel.resolve("grch37") and revel.build == "grch37" and revel.source.endswith("revel_grch37.tsv.gz")
    assert revel.lookup("1", 1000, "C", "T") == pytest.approx(0.700)                                # the b37 table's score at hg19 position 1000, the larger of the two transcripts
    assert revel.lookup("1", 1900, "C", "T") is None and revel.lookup("1", 1000, "A", "T") is None   # a GRCh38 position and the GRCh38 decoy read nothing from the b37 table
    assert revel.resolve("grch38") and revel.build == "grch38" and revel.source.endswith("revel_grch38.tsv.gz")
    assert revel.lookup("1", 1900, "C", "T") == pytest.approx(0.700) and revel.lookup("1", 1000, "A", "T") == pytest.approx(0.111)
    assert revel.lookup("1", 1000, "C", "T") is None


def test_the_whole_screen_on_a_grch37_genome_now_scores_with_revel(zipped, monkeypatch, tmp_path):
    d, _ = zipped
    ref = d.parent
    monkeypatch.setattr(nv, "REFERENCE_DIR", ref)
    am = ref / "alphamissense"
    am.mkdir(parents=True)
    raw = am / "AlphaMissense_hg19.tsv"
    raw.write_text("".join(f"{c}\t{p}\t{r}\t{a}\thg19\tU1\tT1\tp.X\t0.55\tambiguous\n" for c, p, r, a in (("1", 1000, "C", "T"), ("1", 2000, "G", "A"))))
    pysam.tabix_compress(str(raw), str(raw) + ".gz", force=True)
    pysam.tabix_index(str(raw) + ".gz", seq_col=0, start_col=1, end_col=1, force=True)
    raw.unlink()
    assert S.setup_revel() is None                                                                  # the GRCh38 table on disk, as on the real machine
    vcf = _write_vcf(tmp_path, [("1", 1000, "C", "T", "0/1"), ("1", 2000, "G", "A", "0/1")], build_contig="249250621")
    before = nv.analyze_novel_variants(vcf, "grch37")
    assert [p["name"] for p in before["predictors_used"]] == ["AlphaMissense"]                      # the GRCh38 REVEL table is refused for this genome, as before
    assert len(before["dropped_build_mismatch"]) == 1 and before["dropped_build_mismatch"][0].startswith("REVEL table on disk is keyed on grch38")
    assert {(f["pos"], f["revel"]) for f in before["findings"]} == {(1000, None), (2000, None)}
    assert S.setup_revel(build="grch37") is True
    after = nv.analyze_novel_variants(vcf, "grch37")
    used = {p["name"]: p for p in after["predictors_used"]}
    assert sorted(used) == ["AlphaMissense", "REVEL"] and used["REVEL"]["table"].endswith("revel_grch37.tsv.gz") and used["REVEL"]["commercial_ok"] is False
    assert after["dropped_build_mismatch"] == []
    scores = {f["pos"]: f["revel"] for f in after["findings"]}
    assert scores == {1000: pytest.approx(0.700), 2000: None}                                       # the b37 table's score at the carried hg19 position; 2000 has no REVEL row for G>A


def test_the_manifest_lists_the_b37_table_with_its_build_beside_the_grch38_one(zipped):
    d, _ = zipped
    assert S.setup_revel() is None and S.setup_revel(build="hg19")
    revel = S._predictors_record([])["REVEL"]
    assert revel["present"] is True
    by_name = {x["file"].rsplit("/", 1)[-1]: x for x in revel["files"]}
    assert by_name["revel_grch37.tsv.gz"]["build"] == "grch37" and by_name["revel_grch37.tsv.gz"]["indexed"] is True
    assert by_name["revel_grch38.tsv.gz"]["build"] == "grch38" and by_name["revel_grch38.tsv.gz"]["indexed"] is True


@pytest.fixture
def cli(tmp_path, monkeypatch):
    """setup.main() with every step that would install or probe something replaced; records the REVEL and gnomAD calls."""
    monkeypatch.setattr(S, "REF_DIR", tmp_path / "reference")
    for name in ("check_java", "check_python_packages", "write_predictor_licenses", "write_manifest", "setup_alphamissense", "setup_spliceai", "setup_cadd"):
        monkeypatch.setattr(S, name, lambda *a, **k: None)
    monkeypatch.setattr(S, "check_disk_space", lambda *a, **k: True)
    calls: list[tuple[str, bool, str]] = []
    result = {"value": True}

    def revel(force=False, build="hg38"):
        calls.append(("revel", force, build))
        return result["value"]

    def gnomad(force=False, build="hg38"):
        calls.append(("gnomad", force, build))
        return True
    monkeypatch.setattr(S, "setup_revel", revel)
    monkeypatch.setattr(S, "setup_gnomad", gnomad)

    def run(*argv):
        monkeypatch.setattr(sys, "argv", ["setup.py", *argv])
        return S.main()
    return run, calls, result


def test_the_command_line_hands_the_build_to_the_revel_step(cli):
    run, calls, _ = cli
    assert run("--revel", "--build", "grch37") == 0 and calls == [("revel", False, "hg19")]
    calls.clear()
    assert run("--revel", "--build", "hg19", "--predictors-refresh") == 0 and calls == [("revel", True, "hg19")]
    calls.clear()
    assert run("--revel") == 0 and calls == [("revel", False, "hg38")]                              # no build named: GRCh38, as before


def test_the_predictors_option_adds_the_grch37_revel_table_but_not_the_14_gb_gnomad_one(cli):
    run, calls, _ = cli
    assert run("--predictors", "--build", "grch37") == 0
    assert calls == [("gnomad", False, "hg38"), ("revel", False, "hg19")]


def test_commercial_safe_leaves_revel_out_on_every_build(cli):
    run, calls, _ = cli
    assert run("--predictors", "--commercial-safe", "--build", "grch37") == 0
    assert run("--predictors", "--commercial-safe") == 0
    assert [c for c in calls if c[0] == "revel"] == []


def test_a_failed_b37_install_makes_the_run_exit_non_zero(cli):
    run, calls, result = cli
    result["value"] = False
    assert run("--revel", "--build", "grch37") == 1
    result["value"] = None
    assert run("--revel") == 0                                                                      # the GRCh38 path returns None as ever: not a failure


def test_the_license_stays_non_commercial_and_the_manifest_text_still_says_so():
    revel = next(p for p in nv._registry() if p.name == "REVEL")
    assert revel.commercial_ok is False and "non-commercial" in revel.license.lower()
    import inspect
    assert "Non-commercial" in inspect.getsource(S.write_predictor_licenses) and "NON-COMMERCIAL" in inspect.getsource(S.setup_revel_b37)
