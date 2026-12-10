# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A run from an alignment alone (route 03, lane B, B4, 2026-11-23): checks, the call stage, the rewrite, the contig naming,
and how the sample-identity check is labeled when the calls come from the same reads.

SYNTHETIC DATA -- NOT A REAL PERSON. The alignments here are written read by read with pysam against random reference
sequences; no genome is read.
"""
from __future__ import annotations

import argparse
import random
import shutil

import pytest

from core import fastq_input as FI
from pipeline.context import RunContext
from pipeline.stages import reads as reads_stage
from tools import fastq_to_bam as F


# ── the sample-identity line (handed over by lane D, D1) ────────────────────────────────────────────────────────────────
class _Concordance:
    def __init__(self, d):
        self._d = d

    def as_dict(self):
        return dict(self._d)


def _stage(monkeypatch, identity: dict, **args_kw):
    """Run stage 3 with the alignment, the identity check and the read-level callers stubbed; returns (ctx, log lines)."""
    class _Reads:
        def __init__(self, *a, **k):
            pass

        def header_summary(self):
            return {"path": "s.bam", "bytes": 1e8, "format": "BAM", "n_contigs": 25, "build": "grch38",
                    "contig_naming": "bare", "mito_contig": "MT"}

        def calibrate(self):
            return 30.0

        def verify_sample_identity(self, vcf):
            return _Concordance(identity)

    import core.cyp2d6_cyrius
    import core.genome_input
    import core.hla_t1k
    import core.reads
    import pipeline.read_scans
    monkeypatch.setattr(core.reads, "ReadSource", _Reads)
    monkeypatch.setattr(core.genome_input, "looks_like_vcf", lambda p: True)
    monkeypatch.setattr(core.cyp2d6_cyrius, "call_cyp2d6", lambda *a, **k: (_ for _ in ()).throw(RuntimeError("stub")))
    monkeypatch.setattr(core.hla_t1k, "type_hla", lambda *a, **k: (_ for _ in ()).throw(RuntimeError("stub")))
    monkeypatch.setattr(pipeline.read_scans, "run_read_scans",
                        lambda *a, **k: {"repeat_scan": None, "mito_scan": None, "chip_scan": None, "smn_scan": None})   # B15 added the SMN scan to the real return
    lines: list[str] = []
    monkeypatch.setattr(reads_stage, "log", lines.append)
    ctx = RunContext(argparse.Namespace(bam="s.bam", dna_file="s.vcf.gz", reference=None, hla_typing=None, **args_kw))
    ctx.detected_build = "grch38"
    reads_stage.run(ctx)
    return ctx, lines


def test_an_inconclusive_check_with_no_shared_site_is_logged_as_inconclusive_not_failed(monkeypatch):
    ctx, lines = _stage(monkeypatch, {"verdict": "inconclusive", "concordance": None, "n_evaluable": 0})
    text = "\n".join(lines)
    assert "sample-identity check failed" not in text
    assert ("Sample identity: inconclusive (no non-reference genotype in the variant file could be evaluated in the reads)"
            in text)
    assert ctx.sample_identity["verdict"] == "inconclusive"


def test_a_measured_verdict_reads_as_before():
    line = reads_stage._identity_line({"verdict": "match", "concordance": 0.957, "n_evaluable": 200})
    assert line == "  Sample identity: match (95.7% of 200 non-reference genotypes corroborated by the reads)"


def test_calls_made_from_the_same_reads_say_they_cannot_show_whose_genome_it_is(monkeypatch):
    ctx, lines = _stage(monkeypatch, {"verdict": "match", "concordance": 1.0, "n_evaluable": 173}, calls_from_reads=True)
    si = ctx.sample_identity
    assert si["calls_from_same_reads"] is True and si["establishes_identity"] is False and "same reads" in si["note"]
    assert any("not whose genome it is" in line for line in lines)


def test_a_disagreement_with_calls_from_the_same_reads_points_at_the_calling_not_a_swap(monkeypatch):
    ctx, lines = _stage(monkeypatch, {"verdict": "mismatch", "concordance": 0.5, "n_evaluable": 100}, calls_from_reads=True)
    assert ctx.sample_identity["verdict"] == "mismatch"
    assert any("points at the calling" in line for line in lines) and not any("REFUSING" in line.upper() for line in lines)


def test_a_mismatch_between_independent_files_still_refuses(monkeypatch):
    with pytest.raises(SystemExit) as e:
        _stage(monkeypatch, {"verdict": "mismatch", "concordance": 0.80, "n_evaluable": 300})
    assert e.value.code == 2


# ── naming and checks ───────────────────────────────────────────────────────────────────────────────────────────────────
def test_alignment_names_and_indexes(tmp_path):
    assert FI.is_alignment("x.bam") and FI.is_alignment("X.CRAM") and not FI.is_alignment("x.vcf.gz")
    assert FI.alignment_sample_name("/d/HG001.bam") == "HG001"          # the FASTQ helper would have stripped the 1
    bam = tmp_path / "s.bam"
    bam.write_bytes(b"")
    assert FI.alignment_index(str(bam)) is None
    (tmp_path / "s.bam.bai").write_bytes(b"")
    assert FI.alignment_index(str(bam)) == str(bam) + ".bai"


def test_contig_naming_must_match_the_reference():
    bare = [str(i) for i in range(1, 23)] + ["X", "Y", "MT"]
    chrn = ["chr" + c for c in bare[:-1]] + ["chrM"]
    assert FI.naming_mismatch(bare, bare) == "" and FI.naming_mismatch(chrn, chrn) == ""
    why = FI.naming_mismatch(chrn, bare)
    assert "'chr1'" in why and "'1'" in why and "--reference" in why
    assert "no primary chromosome" in FI.naming_mismatch(["HLA-A*01:01"], bare)


def test_gene_spans_follow_the_reference_naming(tmp_path, monkeypatch):
    bare = F.gene_bed(naming="bare")
    assert bare and all(not c.startswith("chr") for c, *_ in bare)
    assert [(a, b, g) for _c, a, b, g in bare] == [(a, b, g) for _c, a, b, g in F.gene_bed()]
    # call_genes reads the naming from the reference index and writes the BED in it
    ref = tmp_path / "ref.fa"
    (tmp_path / "ref.fa.fai").write_text("1\t1000\t3\t60\t61\n2\t1000\t1022\t60\t61\n")
    seen = {}

    class _P:
        stdout = type("Pipe", (), {"close": lambda self: None})()

        def __init__(self, cmd, **k):
            seen["mpileup"] = cmd

        def wait(self):
            return 0

    monkeypatch.setattr(F.shutil, "which", lambda name: "/fake/" + name)
    monkeypatch.setattr(F.subprocess, "Popen", _P)
    monkeypatch.setattr(F.subprocess, "run", lambda *a, **k: type("R", (), {"returncode": 0, "stderr": b""})())
    monkeypatch.setattr(F, "_run", lambda *a, **k: None)
    F.call_genes("s.bam", str(tmp_path / "out.nosync"), ref=ref)
    bed = (tmp_path / "out.nosync" / "genes.bed").read_text().splitlines()
    assert bed and all(not line.startswith("chr") for line in bed)
    assert seen["mpileup"][:2] == ["bcftools", "mpileup"] and "-R" in seen["mpileup"]


def test_the_call_stage_writes_a_tabix_index(tmp_path, monkeypatch):
    """Every reader of the variant file opens it with a .tbi; bcftools' default .csi made three modules fail."""
    ran = []
    monkeypatch.setattr(F, "_run", lambda cmd, *a, **k: ran.append(cmd))
    monkeypatch.setattr(F.shutil, "which", lambda name: "/fake/" + name)
    (tmp_path / "ref.fa.fai").write_text("1\t1000\t3\t60\t61\n")
    pipe = type("Pipe", (), {"close": lambda self: None})()
    monkeypatch.setattr(F.subprocess, "Popen", lambda *a, **k: type("P", (), {"stdout": pipe, "wait": lambda self: 0})())
    monkeypatch.setattr(F.subprocess, "run", lambda *a, **k: type("R", (), {"returncode": 0, "stderr": b""})())
    F.call_genes("s.bam", str(tmp_path / "out.nosync"), ref=tmp_path / "ref.fa")
    assert ran and ran[-1][:4] == ["bcftools", "index", "-f", "-t"]


# ── prepare_from_bam ────────────────────────────────────────────────────────────────────────────────────────────────────
def _args(tmp_path, bam, **kw):
    base = dict(dna_file=str(bam), work_dir=str(tmp_path / "work.nosync"), threads=None, sample_name=None, genes_only=True,
                reference=str(tmp_path / "ref.fa"), bloodwork=None, sex="female", age=45, assay_scope="UNKNOWN", cnv_vcf=None,
                sv_vcf=None, smn_calls=None, bam=None)
    return argparse.Namespace(**{**base, **kw})


def test_an_alignment_is_called_and_the_run_rewritten_to_use_it(tmp_path, monkeypatch):
    bam = tmp_path / "HG001.bam"
    bam.write_bytes(b"")
    (tmp_path / "HG001.bam.bai").write_bytes(b"")
    (tmp_path / "ref.fa.fai").write_text("1\t1000\t3\t60\t61\n")
    (tmp_path / "HG001.cnv.vcf.gz").write_bytes(b"")                     # a provider file beside the alignment
    monkeypatch.setattr(FI, "_alignment_contigs", lambda path, ref: ["1", "2", "X"])
    calls = []
    monkeypatch.setattr(FI, "_tool", lambda *cmd, **k: calls.append(cmd) or "")
    out = FI.prepare_from_bam(_args(tmp_path, bam), log=lambda *a: None)
    assert calls == [("call", "--bam", str(bam), "--out-dir", str(tmp_path / "work.nosync"), "--ref", str(tmp_path / "ref.fa"),
                      "--sample", "HG001")]
    assert out.bam == str(bam) and out.dna_file.endswith("gene_calls.g.vcf.gz") and out.calls_from_reads is True
    assert out.assay_scope == "WGS" and out.cnv_vcf == str(tmp_path / "HG001.cnv.vcf.gz") and out.sex == "female"


@pytest.mark.parametrize("problem, message", [("no_index", "no index"), ("naming", "'chr1'"), ("no_fai", "no .fai")])
def test_an_alignment_that_cannot_be_called_is_refused_with_the_reason(tmp_path, monkeypatch, problem, message):
    bam = tmp_path / "s.bam"
    bam.write_bytes(b"")
    if problem != "no_index":
        (tmp_path / "s.bam.bai").write_bytes(b"")
    if problem != "no_fai":
        (tmp_path / "ref.fa.fai").write_text("1\t1000\t3\t60\t61\n")
    monkeypatch.setattr(FI, "_alignment_contigs", lambda path, ref: ["chr1", "chr2"] if problem == "naming" else ["1"])
    monkeypatch.setattr(FI, "_tool", lambda *cmd, **k: pytest.fail("nothing may be called"))
    with pytest.raises(FI.FastqInputError, match=message):
        FI.prepare_from_bam(_args(tmp_path, bam), log=lambda *a: None)


def test_the_fastq_path_marks_its_calls_as_made_from_the_same_reads(tmp_path, monkeypatch):
    for name in ("K_R1.fq.gz", "K_R2.fq.gz"):
        (tmp_path / name).write_bytes(b"")
    monkeypatch.setattr(FI, "_tool", lambda *cmd, **k: '{"estimated_pairs": 10}' if cmd[0] == "preflight" else "")
    out = FI.prepare(_args(tmp_path, tmp_path / "K_R1.fq.gz", fastq_r2=None), log=lambda *a: None)
    assert out.calls_from_reads is True and out.bam.endswith("K.bam")


@pytest.mark.skipif(not shutil.which("bcftools"), reason="bcftools is not installed")
def test_end_to_end_a_bare_named_alignment_alone_yields_its_planted_variant(tmp_path):
    """A 60 kb random reference named `1` (as the Ensembl FASTA is), 40x of 150 bp reads written straight into a BAM with a
    heterozygous SNV planted at 30,001; `prepare_from_bam` with the real bcftools over the whole (synthetic) genome."""
    pysam = pytest.importorskip("pysam")
    rnd = random.Random(23)
    n, site = 60_000, 30_000
    seq = "".join(rnd.choice("ACGT") for _ in range(n))
    ref = tmp_path / "ref.fa"
    ref.write_text(">1\n" + "\n".join(seq[i:i + 60] for i in range(0, n, 60)) + "\n")
    pysam.faidx(str(ref))
    alt = "A" if seq[site] != "A" else "C"
    hap = seq[:site] + alt + seq[site + 1:]
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "1", "LN": n}],
              "RG": [{"ID": "rg1", "SM": "SYNTH"}]}
    unsorted = tmp_path / "u.bam"
    with pysam.AlignmentFile(str(unsorted), "wb", header=header) as out:
        for i in range(16_000):
            start = rnd.randrange(0, n - 150)
            src = hap if i % 2 else seq
            a = pysam.AlignedSegment(out.header)
            a.query_name, a.query_sequence, a.flag = f"r{i}", src[start:start + 150], 0
            a.reference_id, a.reference_start, a.mapping_quality = 0, start, 60
            a.cigartuples, a.query_qualities = [(0, 150)], pysam.qualitystring_to_array("I" * 150)
            a.set_tag("RG", "rg1")
            out.write(a)
    bam = tmp_path / "SYNTH.bam"
    pysam.sort("-o", str(bam), str(unsorted))
    pysam.index(str(bam))
    args = _args(tmp_path, bam, genes_only=False, threads=2)
    out = FI.prepare_from_bam(args, log=lambda *a: None)
    assert out.bam == str(bam) and out.dna_file.endswith("SYNTH.snp-indel.genome.vcf.gz") and out.calls_from_reads
    hits = [r for r in pysam.VariantFile(out.dna_file) if r.pos == site + 1 and alt in (r.alts or ())]
    assert hits, "the planted variant was not called"
    assert hits[0].samples[0]["GT"] in ((0, 1), (1, 0))
