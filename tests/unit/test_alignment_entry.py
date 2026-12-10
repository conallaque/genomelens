# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A run from an alignment alone reaches lane B's entry point (B4, `core.fastq_input.prepare_from_bam`) from every way in:
`analyze.py`, the local page and `/v1` (the run store's arguments), and `genomelens batch` (Lane C, 2026-11-23).

What is pinned here: a BAM or CRAM given as the main input goes to `prepare_from_bam` and a FASTQ to `prepare`, while a
variant file with `--bam` goes straight to the pipeline; the entry point's refusal stops the run with its reason; a run
from reads given `--bam` as well is refused, since that `--bam` would be dropped without a word; a lone alignment on the
page is the main input, with a warning that variants are called first; a batch takes an indexed alignment alone and an R1
FASTQ with its mate, and refuses either without. No genome is read: the entry points and the pipeline are stand-ins, and
the files are a few bytes.
"""
from __future__ import annotations

from pathlib import Path

import pytest

import analyze
import pipeline
from core import fastq_input
from serve import batch, runs


@pytest.fixture
def calls(monkeypatch):
    """Stand-ins for the two entry points and the pipeline, recording what each was given."""
    seen: dict[str, list] = {"prepare": [], "prepare_from_bam": [], "pipeline": []}

    def entry(name):
        def run(args, log=print):
            seen[name].append(args.dna_file)
            return args
        return run
    monkeypatch.setattr(fastq_input, "prepare", entry("prepare"))
    monkeypatch.setattr(fastq_input, "prepare_from_bam", entry("prepare_from_bam"))
    monkeypatch.setattr(pipeline, "run_pipeline", lambda args: seen["pipeline"].append((args.dna_file, args.bam)) or 0)
    return seen


def _files(tmp_path: Path, *names: str) -> list[str]:
    out = []
    for name in names:
        (tmp_path / name).write_bytes(b"x")
        out.append(str(tmp_path / name))
    return out


def _out(tmp_path: Path) -> list[str]:
    return ["--no-ai", "--output", str(tmp_path / "out" / "report.html")]


# ── analyze.py ───────────────────────────────────────────────────────────────

def test_an_alignment_as_the_main_input_goes_to_the_alignment_entry_point(tmp_path, calls):
    bam, cram = _files(tmp_path, "sample.bam", "other.cram")
    analyze.main([bam, *_out(tmp_path)])
    analyze.main([cram, "--bam", cram, *_out(tmp_path)])         # the same file twice is the same alignment
    assert calls["prepare_from_bam"] == [bam, cram] and calls["prepare"] == []
    assert len(calls["pipeline"]) == 2


def test_a_fastq_still_goes_to_the_fastq_entry_point_and_a_variant_file_straight_to_the_pipeline(tmp_path, calls):
    r1, vcf, bam = _files(tmp_path, "s_R1.fastq.gz", "s.vcf.gz", "s.bam")
    analyze.main([r1, *_out(tmp_path)])
    analyze.main([vcf, "--bam", bam, *_out(tmp_path)])
    assert calls["prepare"] == [r1] and calls["prepare_from_bam"] == []
    assert calls["pipeline"] == [(r1, None), (vcf, bam)]


def test_the_entry_points_refusal_stops_the_run_with_its_reason(tmp_path, monkeypatch, capsys):
    def refuse(args, log=print):
        raise fastq_input.FastqInputError("sample.bam has no index (.bai, .csi or .crai) beside it")
    monkeypatch.setattr(fastq_input, "prepare_from_bam", refuse)
    monkeypatch.setattr(pipeline, "run_pipeline", lambda args: pytest.fail("the pipeline ran"))
    (bam,) = _files(tmp_path, "sample.bam")
    with pytest.raises(SystemExit) as stop:
        analyze.main([bam, *_out(tmp_path)])
    assert stop.value.code == 2 and "ERROR: sample.bam has no index" in capsys.readouterr().out


def test_a_run_from_reads_given_another_alignment_is_refused_not_silently_dropped(tmp_path, calls, capsys):
    bam, other, r1 = _files(tmp_path, "sample.bam", "other.bam", "s_R1.fastq.gz")
    for main_input in (bam, r1):
        with pytest.raises(SystemExit) as stop:
            analyze.main([main_input, "--bam", other, *_out(tmp_path)])
        assert stop.value.code == 2
        assert "--bam other.bam would be ignored" in capsys.readouterr().out
    assert calls == {"prepare": [], "prepare_from_bam": [], "pipeline": []}


# ── the local page and /v1: the run store's arguments ────────────────────────

def test_a_lone_alignment_is_the_main_input_and_a_bam_beside_a_variant_file_stays_read_evidence(tmp_path):
    out = tmp_path / "report.html"
    alone = {"s.bam": {"path": "/x/s.bam", "role": "bam"}, "s.bam.bai": {"path": "/x/s.bam.bai", "role": "companion"}}
    argv, errors = runs.build_argv(alone, {}, out)
    assert errors == [] and argv[0] == "/x/s.bam" and not any(a.startswith("--bam") for a in argv)
    beside = {**alone, "s.vcf.gz": {"path": "/x/s.vcf.gz", "role": "dna_file"}}
    argv, errors = runs.build_argv(beside, {}, out)
    assert errors == [] and argv[0] == "/x/s.vcf.gz" and "--bam=/x/s.bam" in argv
    assert runs.main_input_name(alone) == "s.bam" and runs.main_input_name(beside) == "s.vcf.gz"
    assert runs.main_input_name({}) == ""


def test_a_run_from_an_alignment_says_variants_are_called_first(tmp_path):
    store = runs.RunStore(tmp_path / "runs")
    bam, _ = _files(tmp_path, "sample.bam", "sample.bam.bai")
    run_id = store.create()["id"]
    store.add_path(run_id, bam)
    store.add_path(run_id, bam + ".bai")
    _, argv, errors, warnings = store.prepare(run_id, {}, {})
    assert errors == [] and argv[0] == bam
    assert warnings == [w for w in warnings if "called from the alignment first" in w] and "hours" in warnings[0]
    _, _, _, warnings = store.prepare(run_id, {}, {"genes_only": True})
    assert len(warnings) == 1 and "screened gene spans only" in warnings[0]
    vcf, = _files(tmp_path, "s.vcf.gz")
    assert runs.reads_warnings([vcf, f"--bam={bam}"], {}) == []


# ── genomelens batch ─────────────────────────────────────────────────────────

def test_a_batch_takes_an_indexed_alignment_alone_and_an_r1_with_its_mate_and_refuses_either_without(tmp_path):
    indexed, _, bare, r1, _, lonely = _files(tmp_path, "indexed.bam", "indexed.bam.bai", "bare.cram", "s_R1.fastq.gz",
                                             "s_R2.fastq.gz", "t_R1.fastq.gz")
    manifest = tmp_path / "manifest.tsv"
    manifest.write_text("\n".join((indexed, bare, r1, lonely)) + "\n")
    entries, problems = batch.read_manifest(manifest)
    assert [str(e.path) for e in entries] == [indexed, r1]
    assert len(problems) == 2
    assert problems[0].startswith("line 2:") and "no index" in problems[0]
    assert problems[1].startswith("line 4:") and "mate" in problems[1]
