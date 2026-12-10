# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Mitochondrial DNA from the reads: the three tools' output parsed into typed results, and what a missing tool or thin depth may say. 2026-11-07.

The parser tests use output written by hand in the tools' documented formats. The integration test builds a synthetic mitochondrial BAM (a homoplasmic and two heteroplasmic
variants) and runs the pinned mutserve, HaploGrep 3 and Haplocheck when they and Java 17 are installed; it is skipped otherwise.
"""
from __future__ import annotations

import gzip
import random
from pathlib import Path

import pytest

from core import mito_reads as mr

VCF = """##fileformat=VCFv4.2
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample
chrM\t263\t.\tA\tG\t.\tPASS\t.\tGT:AF:BQ:DP\t1:1.00:40.00:288
chrM\t3243\t.\tA\tG\t.\tPASS\t.\tGT:AF:BQ:DP\t0/1:0.115:40.00:269
chrM\t9999\t.\tT\tC\t.\tLOW_VAF\t.\tGT:AF:BQ:DP\t0/1:0.005:40.00:300
chrM\t1555\t.\tA\tG\t.\tPASS\t.\tGT:AF:BQ:DP\t0/1:nan:40.00:300
"""


@pytest.fixture(autouse=True)
def _alignment_build_is_grch38(monkeypatch):
    """These tests build their own stand-in alignments, whose headers are not a real assembly's; the build check (core/read_build.py, RC9, ledger E-712) is tested in test_read_build_guard_rc9.py, so here the build reads as GRCh38."""
    monkeypatch.setattr("core.read_build.bam_build", lambda *a, **k: "grch38")


def test_mutserve_vcf_gives_levels_and_separates_homoplasmic_from_heteroplasmic(tmp_path):
    p = tmp_path / "m.vcf.gz"
    with gzip.open(p, "wt") as f:
        f.write(VCF)
    v = mr.parse_mutserve_vcf(p)
    assert [(x.name, x.level, x.depth, x.homoplasmic) for x in v] == [("m.263A>G", 1.0, 288, True), ("m.3243A>G", 0.115, 269, False)]
    # a filtered line and a line with no level are not calls


def test_haplogrep_and_haplocheck_reports(tmp_path):
    h = tmp_path / "h.txt"
    h.write_text('"SampleID"\t"Haplogroup"\t"Rank"\t"Quality"\n"s"\t"H2a2a"\t"1"\t"0.9876"\n"s"\t"H2a"\t"2"\t"0.9"\n')
    assert mr.parse_haplogrep(h) == ("H2a2a", 0.9876)
    c = tmp_path / "c.txt"
    c.write_text('"Sample"\t"Contamination Status"\t"Contamination Level"\t"Distance"\t"Sample Coverage"\n"s"\t"NO"\t"ND"\t"0"\t"278"\n')
    assert mr.parse_haplocheck(c) == ("NO", "ND")
    empty = tmp_path / "e.txt"
    empty.write_text('"SampleID"\t"Haplogroup"\n')
    assert mr.parse_haplogrep(empty) == (None, None)


def test_a_tool_that_is_not_installed_is_not_assessed_never_no_variants(tmp_path):
    scan = mr.call_mito("/nonexistent.bam", tmp_path / "work", tools_root=tmp_path)
    assert scan.status == "not_assessed" and not scan.usable and scan.variants == ()


def test_thin_depth_is_flagged():
    assert mr.MitoScan("called", mean_depth=40.0).low_depth and not mr.MitoScan("called", mean_depth=900.0).low_depth
    assert not mr.MitoScan("called").low_depth


def _tools():
    from core.external_callers import ToolRefused, java_home, resolve_tool
    try:
        mut = resolve_tool("mutserve")
        resolve_tool("haplogrep3")
        resolve_tool("haplocheck")
    except ToolRefused:
        pytest.skip("the pinned mtDNA tools are not installed (python3 -m tools.builders.install_pinned_tool mutserve --yes, and haplogrep3, haplocheck)")
    if java_home() is None:
        pytest.skip("Java 17 is not installed")
    return mut


def test_the_pinned_tools_find_simulated_variants_and_name_a_haplogroup(tmp_path):
    import pysam
    mut = _tools()
    ref = "".join(line.strip() for line in Path(mut.path("rCRS.fasta")).read_text().splitlines() if not line.startswith(">"))
    rnd = random.Random(7)
    spec = {263: ("G", 1.0), 3243: ("G", 0.10), 1555: ("G", 0.04)}
    L = 150
    reads = []
    for i in range(int(300 * len(ref) / L)):
        start = rnd.randint(0, len(ref) - L)
        seq = list(ref[start:start + L])
        for pos, (alt, f) in spec.items():
            k = pos - 1 - start
            if 0 <= k < L and rnd.random() < f:
                seq[k] = alt
        reads.append((start, "".join(seq), i))
    reads.sort()
    bam = tmp_path / "mt.bam"
    with pysam.AlignmentFile(str(bam), "wb", header={"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "MT", "LN": len(ref)}]}) as o:
        for start, seq, i in reads:
            a = pysam.AlignedSegment(o.header)
            a.query_name, a.query_sequence, a.flag, a.reference_id = f"r{i}", seq, 0 if i % 2 else 16, 0
            a.reference_start, a.mapping_quality, a.cigar = start, 60, [(0, L)]
            a.query_qualities = pysam.qualitystring_to_array("I" * L)
            o.write(a)
    pysam.index(str(bam))
    scan = mr.call_mito(str(bam), tmp_path / "work")
    assert scan.usable, scan.reason
    got = {v.name: v for v in scan.variants}
    assert got["m.263A>G"].homoplasmic and abs(got["m.3243A>G"].level - 0.10) < 0.05 and abs(got["m.1555A>G"].level - 0.04) < 0.04
    assert scan.haplogroup and scan.haplogroup_quality and scan.contamination == "NO" and scan.mean_depth > 250


# ── mutserve's temp files (D24, 2026-11-24) ──────────────────────────────────────────────────────────────────────────

def _small_bam(path: Path, depth: int = 30) -> Path:
    """A synthetic mitochondrial BAM at `depth` times, built from the pinned rCRS; a homoplasmic A263G only. Needs pysam and the mutserve folder (for rCRS.fasta)."""
    import pysam
    mut = _tools()
    ref = "".join(line.strip() for line in Path(mut.path("rCRS.fasta")).read_text().splitlines() if not line.startswith(">"))
    rnd = random.Random(3)
    L = 150
    reads = []
    for i in range(int(depth * len(ref) / L)):
        start = rnd.randint(0, len(ref) - L)
        seq = list(ref[start:start + L])
        k = 263 - 1 - start
        if 0 <= k < L:
            seq[k] = "G"
        reads.append((start, "".join(seq), i))
    reads.sort()
    with pysam.AlignmentFile(str(path), "wb", header={"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "MT", "LN": len(ref)}]}) as o:
        for start, seq, i in reads:
            a = pysam.AlignedSegment(o.header)
            a.query_name, a.query_sequence, a.flag, a.reference_id = f"r{i}", seq, 0 if i % 2 else 16, 0
            a.reference_start, a.mapping_quality, a.cigar = start, 60, [(0, L)]
            a.query_qualities = pysam.qualitystring_to_array("I" * L)
            o.write(a)
    pysam.index(str(path))
    return path


def test_mutserve_is_given_a_bare_output_name_and_run_in_the_calls_own_folder(tmp_path, monkeypatch):
    """mutserve cuts its output path at the first dot of the whole path to name its temp file and table, so an absolute path through a dotted folder made every call share one file name."""
    from types import SimpleNamespace

    import pysam
    bam = tmp_path / "t.bam"
    with pysam.AlignmentFile(str(bam), "wb", header={"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "MT", "LN": mr.MT_LENGTH}]}) as o:
        a = pysam.AlignedSegment(o.header)
        a.query_name, a.query_sequence, a.flag, a.reference_id, a.reference_start = "r", "ACGT" * 25, 0, 0, 100
        a.mapping_quality, a.cigar, a.query_qualities = 60, [(0, 100)], pysam.qualitystring_to_array("I" * 100)
        o.write(a)
    pysam.index(str(bam))
    seen: dict = {}

    class Tool:
        tag = "fake"

        def path(self, name):
            return f"/tools/{name}"
    monkeypatch.setattr(mr, "resolve_tool", lambda *_a, **_k: Tool())

    def fake_run(_tool, args, **kw):
        seen.setdefault("calls", []).append((args, kw.get("cwd")))
        return SimpleNamespace(usable=False, status=SimpleNamespace(value="failed"), stderr_tail="")
    monkeypatch.setattr(mr, "run_tool", fake_run)
    work = tmp_path / "runs.nosync" / "work"
    scan = mr.call_mito(str(bam), work)
    assert scan.status == "not_assessed"
    args, cwd = seen["calls"][0]
    out_name = args[args.index("--output") + 1]
    assert out_name == mr.MUTSERVE_OUTPUT == "mut.vcf.gz" and "/" not in out_name, "a bare file name, never a path"
    assert Path(cwd).name == "out" and work in Path(cwd).parents, "and the tool runs in this call's own folder"


def test_scans_started_together_under_a_dotted_folder_all_succeed_and_leave_nothing_beside_it(tmp_path):
    from concurrent.futures import ThreadPoolExecutor
    bam = _small_bam(tmp_path / "mt.bam")
    runs = tmp_path / "runs.nosync"
    with ThreadPoolExecutor(3) as pool:
        scans = list(pool.map(lambda i: mr.call_mito(str(bam), runs / f"w{i}", threads=1), range(3)))
    assert [s.status for s in scans] == ["called"] * 3, [s.reason for s in scans]
    assert all(any(v.name == "m.263A>G" and v.homoplasmic for v in s.variants) for s in scans)
    assert {p.name for p in tmp_path.iterdir()} == {"mt.bam", "mt.bam.bai", "runs.nosync"}, "mutserve left no file beside the dotted folder"
