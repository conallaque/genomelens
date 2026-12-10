# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The mitochondrial read scan as depth falls (`tools/benchmark/validate_mt_read_depth.py`, D24): the downsampling, the plan, the comparison with the full-depth scan, the
resumable runner and the report. Synthetic reads and scripted scans only; no public sample is read here and no Java tool is run."""
from __future__ import annotations

import json
from types import SimpleNamespace

import pytest

from tools.benchmark import validate_mt_read_depth as T

pysam = pytest.importorskip("pysam")


def _bam(path, n_pairs: int = 400, contig: str = "chrM", length: int = 16569):
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": contig, "LN": length}]}
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        reads = []
        for i in range(n_pairs):
            for mate in (0, 1):
                a = pysam.AlignedSegment(out.header)
                a.query_name = f"pair{i}"
                a.query_sequence = "ACGT" * 25
                a.flag = 99 if mate == 0 else 147
                a.reference_id = 0
                a.reference_start = 100 + i * 10 + (mate * 50)
                a.mapping_quality = 60
                a.cigartuples = [(0, 100)]
                a.next_reference_id = 0
                a.next_reference_start = 100 + i * 10 + ((1 - mate) * 50)
                a.query_qualities = pysam.qualitystring_to_array("I" * 100)
                reads.append(a)
        for a in sorted(reads, key=lambda r: r.reference_start):
            out.write(a)
    pysam.index(str(path))
    return path


def test_a_read_name_is_kept_or_dropped_the_same_way_every_time_and_the_share_kept_is_the_fraction():
    names = [f"read{i}" for i in range(20000)]
    first = [T.keep(n, 7, 0.1) for n in names]
    assert first == [T.keep(n, 7, 0.1) for n in names], "a rerun gives the same copy"
    assert 0.085 < sum(first) / len(names) < 0.115
    assert first != [T.keep(n, 8, 0.1) for n in names], "another seed gives another copy"
    assert all(T.keep(n, 1, 1.0) for n in names[:100]) and not any(T.keep(n, 1, 0.0) for n in names[:100])


def test_both_mates_of_a_pair_stay_or_go_together_and_the_copy_is_indexed(tmp_path):
    src = _bam(tmp_path / "s.chrM.bam")
    dst = tmp_path / "d.bam"
    kept = T.downsample(src, dst, 0.25, 3)
    with pysam.AlignmentFile(str(dst), "rb") as f:
        names = [r.query_name for r in f.fetch(until_eof=True)]
        assert (tmp_path / "d.bam.bai").exists() and len(list(f.fetch("chrM"))) == kept
    assert kept == len(names) and kept % 2 == 0
    assert all(names.count(n) == 2 for n in set(names)), "no pair is split"
    assert 0.15 * 800 < kept < 0.35 * 800
    assert T.downsample(src, tmp_path / "d2.bam", 0.25, 3) == kept


def test_the_plan_runs_each_target_below_the_samples_depth_with_one_seed_at_500_and_above_and_three_below():
    p = T.plan(7630.8)
    assert p[0] == ("full", 0, 1.0)
    depths = [d for d, _s, _f in p[1:]]
    assert sorted(set(depths), reverse=True) == [5000, 2000, 1000, 500, 200, 100, 50, 20, 10]
    assert depths.count(500) == 1 and depths.count(200) == 3 and depths.count(10) == 3
    assert all(abs(f - d / 7630.8) < 1e-9 for d, _s, f in p[1:])
    assert [d for d, _s, _f in T.plan(300.0)[1:]] == [200] * 3 + [100] * 3 + [50] * 3 + [20] * 3 + [10] * 3, "a target at or above the sample's own depth is not run"


def test_the_macro_lineage_of_a_haplogroup_name():
    assert [T.top_level(x) for x in ("T2a1b1a1b", "L2b1a3", "A2+(64)+@153", "HV0a", None, "")] == ["T", "L", "A", "H", "", ""]


def _scan(status="called", hap="T2a1b1a1b", contamination="NO", depth=1000.0, variants=()):
    return SimpleNamespace(status=status, reason="" if status == "called" else "no", mean_depth=depth, haplogroup=hap, haplogroup_quality=0.9, contamination=contamination,
                           contamination_level=None, variants=tuple(SimpleNamespace(name=n, level=lv, depth=100, homoplasmic=lv >= 0.95) for n, lv in variants))


FULL = [("m.73A>G", 0.99), ("m.263A>G", 1.0), ("m.1000T>C", 0.30), ("m.2000G>A", 0.03), ("m.3000C>T", 0.015)]


def _runs():
    rec = T.scan_record
    return [rec("S1", "full", 0, 1.0, -1, _scan(variants=FULL, depth=8000.0), 1.0),
            rec("S1", 1000, 0, 0.125, 5000, _scan(variants=[("m.73A>G", 0.99), ("m.263A>G", 1.0), ("m.1000T>C", 0.28), ("m.2000G>A", 0.04), ("m.3000C>T", 0.02)], depth=1000.0), 1.0),
            rec("S1", 100, 0, 0.0125, 500, _scan(variants=[("m.73A>G", 0.99), ("m.263A>G", 1.0), ("m.1000T>C", 0.35), ("m.9999A>G", 0.06)], depth=100.0), 1.0),
            rec("S1", 10, 0, 0.001, 50, _scan(hap="H1", variants=[("m.73A>G", 1.0)], depth=10.0, contamination="YES"), 1.0),
            rec("S1", 10, 1, 0.001, 50, _scan(status="not_assessed", hap=None), 1.0)]


def test_each_depth_is_compared_with_the_same_samples_full_depth_scan():
    b = T.summarize(_runs())
    assert b["depths"] == [1000, 100, 10] and b["samples"][0]["sample"] == "S1" and b["samples"][0]["heteroplasmic"] == 3
    r1000, r100, r10 = b["rows"]
    assert (r1000["same_haplogroup"]["k"], r1000["scans"]) == (1, 1) and r1000["homoplasmic_recall"] == T.share(2, 2)
    assert r1000["heteroplasmic_recall_by_full_depth_level"]["0.10-0.50"] == T.share(1, 1)
    assert r1000["heteroplasmic_recall_by_full_depth_level"]["0.02-0.05"] == T.share(1, 1) and r1000["heteroplasmic_recall_by_full_depth_level"]["0.01-0.02"] == T.share(1, 1)
    assert r1000["spurious_variants_per_scan"] == 0.0
    assert r100["heteroplasmic_recall_by_full_depth_level"]["0.02-0.05"] == T.share(0, 1) and r100["heteroplasmic_recall_by_full_depth_level"]["0.01-0.02"] == T.share(0, 1)
    assert r100["spurious_variants_per_scan"] == 1.0 and r100["scans_with_a_spurious_variant_at_5_percent_or_more"] == T.share(1, 1)
    assert r100["level_error_median"] == pytest.approx(0.05, abs=1e-9)
    assert (r10["scans"], r10["not_assessed"], r10["same_haplogroup"]["k"], r10["same_lineage"]["k"], r10["same_contamination_status"]["k"]) == (2, 1, 0, 0, 0), \
        "H1 is a different lineage from T2a..., the other scan was not assessed, and neither agrees on contamination"
    assert r10["homoplasmic_recall"] == T.share(1, 4), "of 2 homoplasmic variants in each of 2 scans, the one scan that was assessed found one"
    assert r10["contamination_not_determined"] == T.share(0, 2) and r100["contamination_not_determined"] == T.share(0, 1)


def test_a_contamination_check_that_says_not_determined_at_low_depth_is_counted_apart_from_a_disagreement():
    nd = T.scan_record("S1", 20, 0, 0.01, 50, _scan(contamination="ND", variants=FULL, depth=20.0), 1.0)
    row = T.summarize([_runs()[0], nd])["rows"][0]
    assert row["same_contamination_status"] == T.share(0, 1) and row["contamination_not_determined"] == T.share(1, 1)


def test_the_summary_pools_over_samples_and_seeds_and_ignores_a_sample_with_no_full_depth_scan():
    runs = [*_runs(), T.scan_record("S2", 1000, 0, 0.1, 10, _scan(), 1.0)]
    assert [r["scans"] for r in T.summarize(runs)["rows"]] == [1, 1, 2]


def test_the_runner_writes_one_line_per_scan_and_does_not_repeat_a_scan_already_in_the_file(tmp_path):
    bams, out = tmp_path / "bams", tmp_path / "runs"
    bams.mkdir()
    _bam(bams / "S1.chrM.bam")
    seen = []

    def scan_fn(bam, work):
        seen.append(bam.name)
        with pysam.AlignmentFile(str(bam), "rb") as f:
            return _scan(variants=[("m.73A>G", 1.0)], depth=float(sum(1 for _ in f.fetch(until_eof=True))))
    n = T.run_sample("S1", bams, out, None, scan_fn=scan_fn, depth_fn=lambda _p: 700.0)
    lines = [json.loads(ln) for ln in (out / "S1.jsonl").read_text().splitlines()]
    assert n == len(lines) == 1 + 1 + 3 + 3 + 3 + 3 + 3 and lines[0]["target_depth"] == "full" and lines[0]["reads_kept"] == -1
    assert [r["target_depth"] for r in lines][1:2] == [500] and {r["target_depth"] for r in lines} == {"full", 500, 200, 100, 50, 20, 10}
    assert seen[0] == "S1.chrM.bam" and all(s == "downsampled.bam" for s in seen[1:])
    assert T.run_sample("S1", bams, out, None, scan_fn=scan_fn, depth_fn=lambda _p: 700.0) == 0, "a second run repeats nothing"


def test_the_report_names_the_comparison_and_its_limit_and_the_command_writes_both_files(tmp_path, capsys):
    runs = tmp_path / "runs"
    runs.mkdir()
    (runs / "S1.jsonl").write_text("\n".join(json.dumps(r) for r in _runs()) + "\n")
    assert T.main(["summarize", "--runs", str(runs), "--out", str(tmp_path / "o"), "--date", "2026-11-24"]) == 0
    data = json.loads((tmp_path / "o" / T.OUTPUT_NAMES[0]).read_text())
    md = (tmp_path / "o" / T.OUTPUT_NAMES[1]).read_text()
    assert data["date"] == "2026-11-24" and data["depths"] == [1000, 100, 10]
    assert "agreement with the full-depth scan, not accuracy" in md and "| 1,000 | 1 |" in md and "Heteroplasmy" in md and "level 0.01-0.02" in md
    assert T.render_markdown(T.summarize(_runs()), "2026-11-24") == md


def test_a_variant_every_scan_missed_and_a_variant_only_the_downsampled_scans_saw_are_named():
    rec = T.scan_record
    full = rec("S1", "full", 0, 1.0, -1, _scan(variants=[("m.73A>G", 1.0), ("m.515A>G", 0.15), ("m.1000T>C", 0.30)], depth=8000.0), 1.0)
    low = [rec("S1", 200, s, 0.02, 5, _scan(variants=[("m.73A>G", 1.0), ("m.1000T>C", 0.31), ("m.16189T>C", 1.0)], depth=200.0), 1.0) for s in range(3)]
    runs = [full, *low, rec("S1", 100, 0, 0.01, 5, _scan(variants=[("m.73A>G", 1.0), ("m.1000T>C", 0.25)], depth=100.0), 1.0)]
    assert T.always_missed(runs) == [{"sample": "S1", "variant": "m.515A>G", "level_at_full_depth": 0.15, "scans_missed": 4}]
    assert T.always_missed(runs, min_level=0.2) == [], "below the level asked for"
    assert T.only_at_lower_depth(runs) == [{"sample": "S1", "variant": "m.16189T>C", "scans": 3, "levels": [1.0, 1.0, 1.0]}]
    b = T.summarize(runs)
    assert b["always_missed_at_100_and_200"] and b["seen_only_below_full_depth"]
    md = T.render_markdown(b)
    assert "m.515A>G in S1 (15%, missed in 4 of 4 scans)" in md and "m.16189T>C in S1 (in 3 scans, levels 100% to 100%)" in md


# ── the committed measure (docs/evidence/MT-READ-DEPTH.json and .md) ───────────────────────────────────────────────

def _committed() -> dict:
    from pathlib import Path
    return json.loads((Path(__file__).resolve().parents[2] / "docs" / "evidence" / "MT-READ-DEPTH.json").read_text(encoding="utf-8"))


def test_the_committed_markdown_is_what_the_tool_renders_from_the_committed_numbers():
    from pathlib import Path
    c = _committed()
    md = (Path(__file__).resolve().parents[2] / "docs" / "evidence" / "MT-READ-DEPTH.md").read_text(encoding="utf-8")
    assert T.render_markdown({k: v for k, v in c.items() if k != "date"}, c["date"]) == md


def test_the_committed_measure_holds_the_numbers_the_notes_cite():
    c = _committed()
    assert [s["sample"] for s in c["samples"]] == ["HG01502", "HG01625", "HG01627", "HG02089", "HG03800", "NA18516"]
    by = {r["target_depth"]: r for r in c["rows"]}
    assert sorted(by, reverse=True) == [5000, 2000, 1000, 500, 200, 100, 50, 20, 10]
    assert {d: (by[d]["scans"], by[d]["same_haplogroup"]["k"], by[d]["same_lineage"]["k"]) for d in by} == {5000: (6, 6, 6), 2000: (6, 6, 6), 1000: (6, 6, 6), 500: (6, 6, 6), 200: (18, 18, 18),
                                                                                                           100: (18, 18, 18), 50: (18, 18, 18), 20: (18, 18, 18), 10: (18, 18, 18)}
    het = {d: {k: (v["k"], v["n"]) for k, v in by[d]["heteroplasmic_recall_by_full_depth_level"].items()} for d in (1000, 200, 100)}
    assert het[1000]["0.01-0.02"] == (18, 23) and het[200]["0.01-0.02"] == (5, 69) and het[100]["0.05-0.10"] == (13, 24) and het[100]["0.10-0.50"] == (18, 24)
    assert (by[100]["same_contamination_status"]["k"], by[50]["contamination_not_determined"]["k"], by[20]["contamination_not_determined"]["k"], by[10]["contamination_not_determined"]["k"]) == (18, 1, 16, 18)
    assert [m["variant"] for m in c["always_missed_at_100_and_200"]] == ["m.515A>G", "m.515A>G"]
    assert {e["variant"] for e in c["seen_only_below_full_depth"]} == {"m.16189T>C", "m.539T>A", "m.13780A>C"}
