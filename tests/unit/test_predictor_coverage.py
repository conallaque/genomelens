# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The position index of a predictor table (risk/predictor_coverage.py) and its use by the novel-variant screen.

The index is a way to skip a tabix fetch that would return nothing, so what these tests hold it to is exactness: it agrees with the table at every position, it is used
only when it was made from this very table, and the screen's answer is the same with it and without it.
"""
from __future__ import annotations

import json
import os
import random

import pytest

from risk import novel_variants as nv
from risk import predictor_coverage as pc

pysam = pytest.importorskip("pysam")


# ── helpers ───────────────────────────────────────────────────────────────────

def _write_table(path, rows, *, preset=None, zerobased=False):
    """rows: (chrom, pos, ref, alt, value). Writes a sorted, bgzipped, tabix-indexed table at `path` (a `.tsv.gz` name) and returns its path as a string. The index is
    the generic one (sequence column 1, position column 2) unless `preset` says otherwise."""
    path = str(path)
    raw = path[:-3]
    rows = sorted(rows, key=lambda r: (r[0], int(r[1])))
    with open(raw, "w") as handle:
        for chrom, pos, ref, alt, value in rows:
            handle.write(f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t.\t.\t{value}\n" if preset == "vcf" else f"{chrom}\t{pos}\t{ref}\t{alt}\t{value}\n")
    pysam.tabix_compress(raw, path, force=True)
    os.unlink(raw)
    if preset:
        pysam.tabix_index(path, preset=preset, force=True)
    else:
        pysam.tabix_index(path, seq_col=0, start_col=1, end_col=1, zerobased=zerobased, force=True)
    return path


def _random_rows(seed, contigs=("1", "2", "X"), per_contig=300, span=2000):
    """Rows at random positions: runs of consecutive positions, gaps, and several rows at one position (several alternates, several transcripts)."""
    rng = random.Random(seed)
    rows = []
    for contig in contigs:
        for pos in rng.sample(range(1, span), per_contig):
            for _ in range(rng.choice((1, 1, 2, 3))):
                rows.append((contig, pos, "C", rng.choice("ACGT"), f"{rng.random():.3f}"))
        run_start = rng.randrange(1, span)
        rows += [(contig, run_start + i, "G", "A", "0.5") for i in range(40)]     # one long run
    return rows


def _fetches_something(path, contig, pos):
    handle = pysam.TabixFile(path)
    try:
        return any(True for _ in handle.fetch(contig, pos - 1, pos))
    except ValueError:                  # a contig the table does not have
        return False
    finally:
        handle.close()


def _am_table(root, rows, name="AlphaMissense_hg38.tsv.gz"):
    """An AlphaMissense-shaped table (chrom, pos, ref, alt, genome, uniprot, transcript, protein variant, score, class) under root/alphamissense/."""
    directory = root / "alphamissense"
    directory.mkdir(parents=True, exist_ok=True)
    path = str(directory / name)
    raw = path[:-3]
    with open(raw, "w") as handle:
        for chrom, pos, ref, alt, score, cls in sorted(rows, key=lambda r: (r[0], int(r[1]))):
            handle.write(f"{chrom}\t{pos}\t{ref}\t{alt}\thg38\tU1\tT1\tp.X\t{score}\t{cls}\n")
    pysam.tabix_compress(raw, path, force=True)
    os.unlink(raw)
    pysam.tabix_index(path, seq_col=0, start_col=1, end_col=1, force=True)
    return path


def _vcf(root, variants):
    path = root / "sample.vcf"
    with open(path, "w") as handle:
        handle.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n")
        for chrom, pos, ref, alt, gt in variants:
            handle.write(f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\t.\tGT\t{gt}\n")
    return str(path)


def _am_predictor(monkeypatch, root):
    monkeypatch.setattr(nv, "REFERENCE_DIR", root)
    predictor = next(p for p in nv._registry() if p.name == "AlphaMissense")
    assert predictor.resolve("grch38")
    return predictor


# ── the index agrees with the table ───────────────────────────────────────────

def _row_positions(table, contig):
    handle = pysam.TabixFile(table)
    try:
        return sorted({int(row.split("\t")[1]) for row in handle.fetch(contig)})
    finally:
        handle.close()


def test_the_exact_index_holds_exactly_the_positions_the_table_has_rows_for(tmp_path):
    table = _write_table(tmp_path / "t.tsv.gz", _random_rows(1))
    index = pc.build(table, workers=2, gap=0)
    assert index is not None
    for contig in ("1", "2", "X"):
        for pos in range(0, 2100):
            assert index.contains(contig, pos) == _fetches_something(table, contig, pos), (contig, pos)
    assert not index.contains("3", 100) and not index.contains("chr1", 100)          # a contig the table does not have


def test_the_index_never_skips_a_position_the_table_has_a_row_for_and_covers_only_small_gaps_between_rows(tmp_path):
    table = _write_table(tmp_path / "t.tsv.gz", _random_rows(1))
    for gap in (pc.MERGE_GAP, 1, 5):
        index = pc.build(table, workers=2, gap=gap)
        assert index is not None
        for contig in ("1", "2", "X"):
            rows = _row_positions(table, contig)
            have = set(rows)
            for pos in range(0, 2100):
                covered = index.contains(contig, pos)
                if pos in have:
                    assert covered, (gap, contig, pos)                                  # a row is never skipped
                elif covered:
                    before = max(r for r in rows if r < pos)                             # a position the table has no row for is covered only
                    after = min(r for r in rows if r > pos)                              # between two rows that are at most `gap` positions apart
                    assert after - before - 1 <= gap, (gap, contig, pos)


def test_the_runs_join_rows_that_are_close_and_no_others(tmp_path):
    rows = [("1", p, "C", "T", "0.1") for p in (5, 6, 7, 7, 7, 9, 20, 21, 25, 40)] + [("2", 1, "A", "G", "0.2")]
    table = _write_table(tmp_path / "t.tsv.gz", rows)

    def runs(gap):
        index = pc.build(table, workers=2, gap=gap)
        return {c: (list(s), list(e)) for c, (s, e) in index.runs.items()}, index

    exact, index = runs(0)
    assert exact == {"1": ([5, 9, 20, 25, 40], [7, 9, 21, 25, 40]), "2": ([1], [1])}
    assert index.n_runs == 6 and index.n_covered == 3 + 1 + 2 + 1 + 1 + 1
    assert runs(1)[0]["1"] == ([5, 20, 25, 40], [9, 21, 25, 40])               # 7 and 9 are one position apart
    assert runs(3)[0]["1"] == ([5, 20, 40], [9, 25, 40])                         # 21 and 25 are three apart
    assert runs(13)[0]["1"] == ([5, 40], [25, 40])                               # 9 and 20 have ten positions between them; 25 and 40 have fourteen
    assert runs(14)[0]["1"] == ([5], [40])
    assert runs(14)[1].n_covered == 36 + 1


def test_the_index_is_kept_next_to_the_table_and_loaded_again(tmp_path):
    table = _write_table(tmp_path / "t.tsv.gz", _random_rows(2))
    assert pc.load(table) is None
    built = pc.build(table, workers=2)
    assert pc.sidecar(table) == tmp_path / "t.tsv.gz.coverage.json" and pc.sidecar(table).is_file()
    loaded = pc.load(table)
    assert loaded is not None and loaded.runs == built.runs
    assert sorted(p.name for p in tmp_path.iterdir()) == ["t.tsv.gz", "t.tsv.gz.coverage.json", "t.tsv.gz.tbi"]    # no temporary file, no lock left behind
    assert pc.get(table).runs == built.runs                      # get() returns the saved one without building


def test_get_builds_only_when_it_is_asked_to(tmp_path):
    table = _write_table(tmp_path / "t.tsv.gz", _random_rows(3))
    assert pc.get(table) is None and not pc.sidecar(table).exists()
    assert pc.get(table, build_if_missing=True, workers=2) is not None and pc.sidecar(table).exists()
    assert pc.get(tmp_path / "missing.tsv.gz", build_if_missing=True) is None


# ── an index that was not made from this table is not used ────────────────────

def test_an_index_made_from_another_copy_of_the_table_is_not_used(tmp_path):
    table = _write_table(tmp_path / "t.tsv.gz", _random_rows(4))
    pc.build(table, workers=2)
    assert pc.load(table) is not None
    stat = os.stat(table)
    os.utime(table, ns=(stat.st_atime_ns, stat.st_mtime_ns + 1_000_000_000))                 # the table was downloaded again
    assert pc.load(table) is None
    pc.build(table, workers=2)
    assert pc.load(table) is not None
    stat = os.stat(table + ".tbi")
    os.utime(table + ".tbi", ns=(stat.st_atime_ns, stat.st_mtime_ns + 1_000_000_000))        # its index was made again
    assert pc.load(table) is None
    pc.build(table, workers=2)
    _write_table(tmp_path / "t.tsv.gz", _random_rows(5, per_contig=50))                      # a different table in its place
    assert pc.load(table) is None


@pytest.mark.parametrize("text", [
    "", "not json", "[]", "{}", '{"format": 1}', '{"format": 1, "signature": {}, "runs": {}}',
    '{"format": 99, "signature": "SAME", "runs": {"1": [[1], [2]]}}',
    '{"format": 1, "signature": "SAME", "runs": {"1": [[1, 5], [2]]}}',                 # starts and ends of different lengths
    '{"format": 1, "signature": "SAME", "runs": {"1": [[1], [2], [3]]}}',
    '{"format": 1, "signature": "SAME", "runs": {"1": [["a"], ["b"]]}}',
    '{"format": 1, "signature": "SAME", "runs": {"1": [[-1], [2]]}}',
    '{"format": 1, "signature": "SAME", "runs": {"1": [[1], [99999999999999]]}}',
    '{"format": 1, "signature": "SAME", "runs": []}',
    '{"format": 1, "signature": "SAME", "runs": {"1": null}}',
    '{"format": 1, "signature": "SAME", "runs": {"1": [[10, 1], [20, 5]]}}',            # runs out of order
    '{"format": 1, "signature": "SAME", "runs": {"1": [[1, 4], [5, 9]]}}',              # runs that overlap
    '{"format": 1, "signature": "SAME", "runs": {"1": [[5], [1]]}}',                    # a run that ends before it starts
])
def test_a_sidecar_that_cannot_be_read_is_ignored(tmp_path, text):
    table = _write_table(tmp_path / "t.tsv.gz", _random_rows(6))
    text = text.replace('"SAME"', json.dumps(pc.signature(table)))
    pc.sidecar(table).write_text(text, encoding="utf-8")
    assert pc.load(table) is None


def test_a_half_written_sidecar_is_ignored(tmp_path):
    table = _write_table(tmp_path / "t.tsv.gz", _random_rows(7))
    pc.build(table, workers=2)
    whole = pc.sidecar(table).read_bytes()
    pc.sidecar(table).write_bytes(whole[: len(whole) // 2])
    assert pc.load(table) is None


# ── a table this cannot index exactly is left to the fetch ────────────────────

def test_only_the_generic_one_based_index_is_read(tmp_path):
    rows = [("1", p, "C", "T", "0.1") for p in (5, 6, 9)]
    generic = _write_table(tmp_path / "generic.tsv.gz", rows)
    vcf = _write_table(tmp_path / "vcf_shaped.vcf.gz", rows, preset="vcf")
    zero_based = _write_table(tmp_path / "zero.tsv.gz", rows, zerobased=True)
    assert pc.index_position_column(generic) == 1
    assert pc.index_position_column(vcf) is None
    assert pc.index_position_column(zero_based) is None
    assert pc.index_position_column(tmp_path / "missing.tsv.gz") is None
    (tmp_path / "bad.tsv.gz").write_bytes(b"not a table")
    (tmp_path / "bad.tsv.gz.tbi").write_bytes(b"not an index")
    assert pc.index_position_column(tmp_path / "bad.tsv.gz") is None
    for table in (vcf, zero_based, str(tmp_path / "bad.tsv.gz")):
        assert pc.build(table, workers=2) is None and not pc.sidecar(table).exists()


def test_a_table_too_large_to_scan_is_not_indexed(tmp_path, monkeypatch):
    table = _write_table(tmp_path / "t.tsv.gz", _random_rows(8))
    monkeypatch.setattr(pc, "MAX_BUILD_BYTES", os.path.getsize(table) - 1)
    assert pc.build(table, workers=2) is None and not pc.sidecar(table).exists()
    monkeypatch.setattr(pc, "MAX_BUILD_BYTES", os.path.getsize(table))
    assert pc.build(table, workers=2) is not None


def test_a_build_another_process_is_making_is_left_alone_until_it_is_abandoned(tmp_path):
    table = _write_table(tmp_path / "t.tsv.gz", _random_rows(9))
    lock = pc.sidecar(table).with_suffix(".building")
    lock.write_text("")
    assert pc.build(table, workers=2) is None and not pc.sidecar(table).exists() and lock.exists()     # not this run's to make, and not its lock to remove
    old = os.stat(lock).st_mtime - pc.LOCK_STALE_SECONDS - 10
    os.utime(lock, (old, old))
    assert pc.build(table, workers=2) is not None and pc.sidecar(table).exists() and not lock.exists()


def test_a_build_that_fails_says_so_and_leaves_nothing_behind(tmp_path, monkeypatch):
    table = _write_table(tmp_path / "t.tsv.gz", _random_rows(10))

    def cannot_start(*_a, **_k):
        raise OSError("no more processes")

    monkeypatch.setattr(pc, "_scan_contig_in_process", cannot_start)
    said = []
    assert pc.build(table, workers=2, log=said.append) is None
    assert len(said) == 1 and "not built" in said[0] and "OSError" in said[0] and "fetched position by position" in said[0]
    assert sorted(p.name for p in tmp_path.iterdir()) == ["t.tsv.gz", "t.tsv.gz.tbi"]              # no sidecar, no temporary file, no lock


def test_a_scanning_process_that_dies_says_why_and_leaves_nothing_behind(tmp_path, monkeypatch):
    table = _write_table(tmp_path / "t.tsv.gz", _random_rows(10))
    monkeypatch.setattr(pc, "_SCAN_PROCESS", "import sys\nsys.stderr.write('the first line\\nthe table could not be read\\n')\nsys.exit(3)\n")
    said = []
    assert pc.build(table, workers=2, log=said.append) is None
    assert len(said) == 1 and "CalledProcessError" in said[0] and "the table could not be read" in said[0] and "the first line" not in said[0]
    assert sorted(p.name for p in tmp_path.iterdir()) == ["t.tsv.gz", "t.tsv.gz.tbi"]


def test_the_index_is_built_by_a_program_that_has_no_main_file(tmp_path):
    """A worker started by `multiprocessing` runs the calling program's `__main__` again, which a program read from standard input does not have: the first version of the
    build failed from there ("A process in the process pool was terminated abruptly") and the index was never made."""
    import subprocess
    import sys
    from pathlib import Path
    table = _write_table(tmp_path / "t.tsv.gz", _random_rows(12))
    root = str(Path(__file__).resolve().parents[2])
    code = f"import sys\nsys.path.insert(0, {root!r})\nfrom risk import predictor_coverage as pc\nprint('built' if pc.build({table!r}, workers=2) else 'none')\n"
    done = subprocess.run([sys.executable, "-"], input=code, capture_output=True, text=True, timeout=120)
    assert done.stdout.strip() == "built", done.stderr[-500:]
    assert pc.load(table) is not None


def test_a_folder_that_cannot_be_written_gives_no_index(tmp_path):
    folder = tmp_path / "locked"
    folder.mkdir()
    table = _write_table(folder / "t.tsv.gz", _random_rows(11))
    folder.chmod(0o500)
    try:
        if os.access(folder, os.W_OK):
            pytest.skip("this account can write to a read-only folder")
        assert pc.build(table, workers=2) is None
    finally:
        folder.chmod(0o700)
    assert not pc.sidecar(table).exists()


# ── the screen uses it and answers the same ───────────────────────────────────

_AM_ROWS = [("1", 1000, "C", "T", "0.98", "likely_pathogenic"), ("1", 1001, "A", "G", "0.12", "likely_benign"),
            ("1", 3000, "A", "G", "0.55", "ambiguous"), ("2", 500, "G", "A", "0.91", "likely_pathogenic"),
            ("2", 501, "T", "C", "0.95", "likely_pathogenic")]


def test_a_lookup_gives_the_same_answer_with_the_index_and_without_it_at_every_position(tmp_path, monkeypatch):
    table = _am_table(tmp_path, _AM_ROWS)
    plain = _am_predictor(monkeypatch, tmp_path)
    indexed = _am_predictor(monkeypatch, tmp_path)
    indexed.coverage = pc.build(table, workers=2)
    assert indexed.coverage is not None
    answers = 0
    for chrom in ("1", "2", "3", "chr1", "X"):
        for pos in range(0, 3100):
            for ref, alt in (("C", "T"), ("A", "G"), ("G", "A"), ("T", "C")):
                expected = plain.lookup(chrom, pos, ref, alt)
                assert indexed.lookup(chrom, pos, ref, alt) == expected, (chrom, pos, ref, alt)
                answers += expected is not None
    assert answers == 8                                         # the five rows by the table's names, and the three on chromosome 1 again by its other name (chr1)


def test_a_position_outside_the_index_costs_no_fetch(tmp_path, monkeypatch):
    table = _am_table(tmp_path, _AM_ROWS)
    predictor = _am_predictor(monkeypatch, tmp_path)
    predictor.coverage = pc.build(table, workers=2)
    fetched = []
    real = nv._fetch
    monkeypatch.setattr(nv, "_fetch", lambda pair, chrom, pos: fetched.append((chrom, pos)) or real(pair, chrom, pos))
    for pos in range(1, 4000):
        predictor.lookup("1", pos, "C", "T")
    predictor.lookup("7", 123, "C", "T")                        # a contig the table does not have
    assert fetched == [("1", 1000), ("1", 1001), ("1", 3000)]


def test_a_chromosome_is_matched_to_the_tables_own_name_for_it(tmp_path, monkeypatch):
    prefixed = [("chr" + c, p, r, a, s, k) for c, p, r, a, s, k in _AM_ROWS]
    table = _am_table(tmp_path, prefixed)
    predictor = _am_predictor(monkeypatch, tmp_path)
    predictor.coverage = pc.build(table, workers=2)
    assert predictor.coverage.contains("chr1", 1000) and not predictor.coverage.contains("1", 1000)
    for chrom in ("1", "chr1"):
        assert predictor.lookup(chrom, 1000, "C", "T") is not None
        assert predictor.lookup(chrom, 1002, "C", "T") is None
    assert predictor.lookup("2", 500, "G", "A") is not None


def _screen(tmp_path, monkeypatch, variants):
    monkeypatch.setattr(nv, "REFERENCE_DIR", tmp_path)
    return nv.analyze_novel_variants(_vcf(tmp_path, variants), "grch38")


_VARIANTS = [("1", 1000, "C", "T", "0/1"), ("1", 1001, "A", "G", "1/1"), ("1", 3000, "A", "G", "0/1"), ("1", 4000, "T", "C", "0/1"),
             ("2", 500, "G", "A", "1/1"), ("2", 501, "T", "C", "0/1"), ("2", 9999, "A", "T", "0/1"), ("7", 5, "A", "C", "0/1")]


def test_the_screen_gives_the_same_result_with_the_index_and_without_it(tmp_path, monkeypatch):
    table = _am_table(tmp_path, _AM_ROWS)
    plain = _screen(tmp_path, monkeypatch, _VARIANTS)
    assert plain["n_queried"] == 8 and len(plain["findings"]) >= 3
    pc.build(table, workers=2)
    fetched = []
    real = nv._fetch
    monkeypatch.setattr(nv, "_fetch", lambda pair, chrom, pos: fetched.append((chrom, pos)) or real(pair, chrom, pos))
    with_index = _screen(tmp_path, monkeypatch, _VARIANTS)
    assert json.dumps(with_index, sort_keys=True, default=str) == json.dumps(plain, sort_keys=True, default=str)
    assert sorted(fetched) == [("1", 1000), ("1", 1001), ("1", 3000), ("2", 500), ("2", 501)]       # the three variants the table has no row for were not fetched


def test_a_stale_index_is_not_used_by_the_screen(tmp_path, monkeypatch):
    table = _am_table(tmp_path, _AM_ROWS)
    pc.build(table, workers=2)
    _am_table(tmp_path, [*_AM_ROWS, ("1", 4000, "T", "C", "0.99", "likely_pathogenic")])          # the table was replaced; the sidecar is the old one
    result = _screen(tmp_path, monkeypatch, _VARIANTS)
    assert any(f["pos"] == 4000 for f in result["findings"])      # found, as it would be with no index at all


def test_a_genome_sized_input_makes_the_index_and_the_rest_of_the_run_uses_it(tmp_path, monkeypatch):
    table = _am_table(tmp_path, _AM_ROWS)
    plain = _screen(tmp_path, monkeypatch, _VARIANTS)
    monkeypatch.setattr(pc, "MAX_WORKERS", 2)
    monkeypatch.setattr(nv, "_COVERAGE_BUILD_AFTER", 5)
    assert not pc.sidecar(table).exists()
    fetched = []
    real = nv._fetch
    monkeypatch.setattr(nv, "_fetch", lambda pair, chrom, pos: fetched.append((chrom, pos)) or real(pair, chrom, pos))
    said = []
    monkeypatch.setattr(nv, "REFERENCE_DIR", tmp_path)
    result = nv.analyze_novel_variants(_vcf(tmp_path, _VARIANTS), "grch38", log=said.append)
    assert pc.sidecar(table).is_file() and pc.load(table) is not None
    assert json.dumps(result, sort_keys=True, default=str) == json.dumps(plain, sort_keys=True, default=str)
    assert [m for m in said if "Predictor positions for AlphaMissense_hg38.tsv.gz:" in m]
    assert ("2", 9999) not in fetched and ("7", 5) not in fetched                  # from the 5th variant on the index was in use
    assert ("1", 4000) in fetched                                                  # before it, every variant was fetched, one the table has no row for included
    assert ("2", 500) in fetched and ("2", 501) in fetched                         # and the ones it has rows for still are


def test_a_small_input_does_not_make_the_index(tmp_path, monkeypatch):
    table = _am_table(tmp_path, _AM_ROWS)
    _screen(tmp_path, monkeypatch, _VARIANTS)
    assert not pc.sidecar(table).exists()


def test_a_run_picks_up_an_index_another_process_finished_making(tmp_path, monkeypatch):
    table = _am_table(tmp_path, _AM_ROWS)
    lock = pc.sidecar(table).with_suffix(".building")
    lock.write_text("")                                         # another process is making it: this run is not to wait or to touch it
    monkeypatch.setattr(nv, "_COVERAGE_BUILD_AFTER", 2)
    monkeypatch.setattr(nv, "_COVERAGE_RECHECK_EVERY", 3)
    fetched = []
    real = nv._fetch

    def spy(pair, chrom, pos):
        fetched.append((chrom, pos))
        if len(fetched) == 3:                                   # it finishes while this run is under way
            pc.sidecar(table).write_text(json.dumps({"format": pc.FORMAT, "signature": pc.signature(table), "runs": {
                "1": [[1000, 3000], [1001, 3000]], "2": [[500], [501]]}}), encoding="utf-8")
        return real(pair, chrom, pos)

    monkeypatch.setattr(nv, "_fetch", spy)
    monkeypatch.setattr(nv, "REFERENCE_DIR", tmp_path)
    result = nv.analyze_novel_variants(_vcf(tmp_path, _VARIANTS), "grch38")
    assert lock.exists()                                        # still the other process's
    assert ("7", 5) not in fetched                              # the 5th variant on was no longer fetched: the run had loaded the finished index
    assert len(result["findings"]) >= 3


def test_gnomad_is_given_no_index_because_it_is_read_only_for_a_reported_variant(tmp_path, monkeypatch):
    _am_table(tmp_path, _AM_ROWS)
    directory = tmp_path / "gnomad"
    directory.mkdir()
    gnomad_table = _write_table(directory / "gnomad_generic.vcf.gz", [("1", 1000, "C", "T", "AF=0.1")])    # a generic one, which could be indexed
    monkeypatch.setattr(nv, "REFERENCE_DIR", tmp_path)
    gnomad = next(p for p in nv._registry() if p.name == "gnomAD")
    am = next(p for p in nv._registry() if p.name == "AlphaMissense")
    assert gnomad.resolve("grch38") and am.resolve("grch38")
    nv._attach_coverage([gnomad, am], build_missing=True, log=lambda *_a: None)
    assert gnomad.coverage is None and not pc.sidecar(gnomad_table).exists()
    assert am.coverage is not None
