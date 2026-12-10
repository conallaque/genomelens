# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""FASTQ to BAM tool: the pair check, the plan, the resume bookkeeping, and the whole pipeline with a stand-in aligner.

SYNTHETIC READS -- NOT A REAL PERSON. Random bases; no genome is read. The real aligner (`bwa`) is not needed: the aligner stage is replaced by a function that writes an
(unaligned) BAM of the right size, so chunking, resume, merge, mark-duplicates, indexing and the completeness checks run for real.
"""
from __future__ import annotations

import gzip
import json
import os
import random
from pathlib import Path

import pytest

from tools import fastq_to_bam as F


def _fq(path, n, length=50, seed=1, mate="/1", name_fmt="read{}", bad_at=None):
    rnd = random.Random(seed)
    with gzip.open(path, "wt") as fh:
        for i in range(n):
            seq = "".join(rnd.choice("ACGT") for _ in range(length))
            qual = "I" * (length - 1 if bad_at == i else length)
            fh.write(f"@{name_fmt.format(i)}{mate}\n{seq}\n+\n{qual}\n")
    return str(path)


def test_a_good_pair_validates_and_counts(tmp_path):
    r1, r2 = _fq(tmp_path / "a_1.fq.gz", 30), _fq(tmp_path / "a_2.fq.gz", 30, seed=2, mate="/2")
    assert F.validate_pair(r1, r2) == {"pairs_checked": 30, "read_lengths": [50]}


def test_a_pair_out_of_step_is_refused(tmp_path):
    r1 = _fq(tmp_path / "a_1.fq.gz", 10)
    r2 = _fq(tmp_path / "a_2.fq.gz", 10, mate="/2", name_fmt="other{}")
    with pytest.raises(F.PipelineError, match="out of step"):
        F.validate_pair(r1, r2)


def test_a_damaged_record_is_refused(tmp_path):
    r1 = _fq(tmp_path / "a_1.fq.gz", 10, bad_at=4)
    r2 = _fq(tmp_path / "a_2.fq.gz", 10, mate="/2")
    with pytest.raises(F.PipelineError, match="different length"):
        F.validate_pair(r1, r2)


def test_mate_suffix_and_comment_are_ignored_when_matching_names():
    assert F._mate_key("A00:1:7/1") == F._mate_key("A00:1:7 2:N:0:ACGT") == "A00:1:7"


def test_the_plan_refuses_too_little_memory_or_disk_and_a_synced_folder(tmp_path):
    r1, r2 = _fq(tmp_path / "a_1.fq.gz", 10), _fq(tmp_path / "a_2.fq.gz", 10, mate="/2")
    p = F.plan(r1, r2, str(tmp_path / "out"), threads=8, ram_gb=8, free_gb=1e-9)         # a 10-pair input needs only a few KB (E-871: the plan follows the input), so the free space is smaller still
    assert any("memory" in x for x in p["blocking"]) and any("disk" in x for x in p["blocking"])
    synced = Path.home() / "Desktop" / "x"
    with pytest.raises(F.PipelineError, match="syncs to the cloud"):
        F.refuse_synced_folder(synced)
    F.refuse_synced_folder(Path.home() / "Desktop" / "keep.nosync" / "x")           # allowed: the folder opts out of syncing


def test_chunk_ranges_cover_the_input_exactly():
    r = F.chunk_ranges(10, 4)
    assert r == [(0, 4), (4, 8), (8, 10)] and sum(b - a for a, b in r) == 10 and F.chunk_ranges(0, 4) == []


def test_resume_refuses_a_different_input_or_chunk_size(tmp_path):
    r1, r2 = _fq(tmp_path / "a_1.fq.gz", 10), _fq(tmp_path / "a_2.fq.gz", 10, mate="/2")
    m = F.load_manifest(tmp_path)
    F.check_resume(m, r1, r2, 100)
    F.check_resume(m, r1, r2, 100)                                                  # the same input resumes
    with pytest.raises(F.PipelineError, match="different input"):
        F.check_resume(m, r1, r2, 50)
    r1b = _fq(tmp_path / "b_1.fq.gz", 11)
    with pytest.raises(F.PipelineError, match="different input"):
        F.check_resume(m, r1b, r2, 100)


def _fake_align(c1, c2, ref, out_bam, sample, threads):
    """Stand-in for bwa: an unaligned BAM with one record per read of the chunk (so counts and sorting are real)."""
    import pysam
    hdr = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6", "SO": "unsorted"}, "SQ": [{"SN": "chr1", "LN": 1000}], "RG": [{"ID": sample, "SM": sample}]})
    with pysam.AlignmentFile(str(out_bam.with_suffix(".tmp.bam")), "wb", header=hdr) as bam:
        for path, flag in ((c1, 77), (c2, 141)):
            for name, seq, qual in F.read_records(str(path)):
                a = pysam.AlignedSegment(hdr)
                a.query_name, a.query_sequence, a.flag = F._mate_key(name), seq, flag
                a.query_qualities = pysam.qualitystring_to_array(qual)
                a.reference_id, a.reference_start = -1, -1
                bam.write(a)
    pysam.sort("-o", str(out_bam), str(out_bam.with_suffix(".tmp.bam")))
    out_bam.with_suffix(".tmp.bam").unlink()


@pytest.fixture
def pipeline(tmp_path, monkeypatch):
    pytest.importorskip("pysam")
    ref = tmp_path / "ref.fa"
    ref.write_text(">chr1\nACGT\n")
    for s in F.BWA_INDEX_SUFFIXES:
        Path(str(ref) + s).write_text("x")
    monkeypatch.setattr(F, "align_chunk", _fake_align)
    monkeypatch.setattr(F, "tool_status", lambda: {"bwa": "/fake/bwa", "bcftools": None, "pysam": True})
    monkeypatch.setattr(F, "plan", lambda *a, **k: {"threads": 2, "blocking": [], "problems": []})
    r1, r2 = _fq(tmp_path / "s_1.fq.gz", 25), _fq(tmp_path / "s_2.fq.gz", 25, seed=2, mate="/2")
    return tmp_path, ref, r1, r2


def test_the_whole_pipeline_chunks_merges_and_checks_completeness(pipeline):
    tmp, ref, r1, r2 = pipeline
    out = tmp / "out"
    done = F.run(r1, r2, str(out), "S1", ref, 2, chunk_pairs=10, markdup=False, log=lambda *a: None)
    assert done["pairs"] == 25 and done["primary_reads"] == 50 and (out / "S1.bam").exists()
    m = F.load_manifest(out)
    assert sorted(m["chunks"]) == ["chunk0000", "chunk0001", "chunk0002"] and [m["chunks"][c]["pairs"] for c in sorted(m["chunks"])] == [10, 10, 5]
    assert not list((out / "chunks").glob("*.fq.gz")), "chunk FASTQ files must be deleted once aligned"


def test_a_rerun_resumes_and_does_not_realign_finished_chunks(pipeline, monkeypatch):
    tmp, ref, r1, r2 = pipeline
    out = tmp / "out"
    calls = []

    def dying(c1, c2, ref_, out_bam, sample, threads):
        calls.append(out_bam.name)
        if len(calls) == 2:
            raise F.PipelineError("simulated crash in the second chunk")
        _fake_align(c1, c2, ref_, out_bam, sample, threads)

    monkeypatch.setattr(F, "align_chunk", dying)
    with pytest.raises(F.PipelineError, match="simulated"):
        F.run(r1, r2, str(out), "S1", ref, 2, chunk_pairs=10, markdup=False, log=lambda *a: None)
    assert list(F.load_manifest(out)["chunks"]) == ["chunk0000"]
    calls.clear()
    monkeypatch.setattr(F, "align_chunk", lambda *a: (calls.append(a[3].name), _fake_align(*a))[1])
    done = F.run(r1, r2, str(out), "S1", ref, 2, chunk_pairs=10, markdup=False, log=lambda *a: None)
    assert calls == ["chunk0001.bam", "chunk0002.bam"] and done["pairs"] == 25 and done["primary_reads"] == 50


def test_an_incomplete_alignment_is_caught(pipeline, monkeypatch):
    tmp, ref, r1, r2 = pipeline

    def short(c1, c2, ref_, out_bam, sample, threads):
        _fake_align(c1, c2, ref_, out_bam, sample, threads)
        import pysam
        keep = out_bam.with_suffix(".keep.bam")
        with pysam.AlignmentFile(str(out_bam), "rb", check_sq=False) as src, pysam.AlignmentFile(str(keep), "wb", template=src) as dst:
            for i, a in enumerate(src):
                if i % 2 == 0:
                    dst.write(a)
        keep.replace(out_bam)

    monkeypatch.setattr(F, "align_chunk", short)
    with pytest.raises(F.PipelineError, match="incomplete"):
        F.run(r1, r2, str(tmp / "out"), "S1", ref, 2, chunk_pairs=10, markdup=False, log=lambda *a: None)


def test_gene_spans_come_from_the_vendored_models():
    bed = F.gene_bed()
    assert len(bed) >= 88 and all(a < b and c.startswith("chr") for c, a, b, _ in bed)
    assert {"HOXB13", "SLC3A1", "BRCA1"} <= {g for *_, g in bed}


@pytest.mark.skipif(not __import__("shutil").which("bwa"), reason="bwa is not installed")
def test_the_real_aligner_maps_synthetic_reads_back_to_a_synthetic_reference(tmp_path):
    """End to end with the real `bwa`: a 40 kb random reference, 2,000 simulated read pairs (150 bp reads, 300 bp fragments), chunked, aligned, merged, duplicate-marked."""
    pysam = pytest.importorskip("pysam")
    rnd = random.Random(7)
    ref_seq = "".join(rnd.choice("ACGT") for _ in range(40_000))
    ref = tmp_path / "ref.fa"
    ref.write_text(">chr1\n" + "\n".join(ref_seq[i:i + 60] for i in range(0, len(ref_seq), 60)) + "\n")
    comp = str.maketrans("ACGT", "TGCA")
    with gzip.open(tmp_path / "t_1.fq.gz", "wt") as f1, gzip.open(tmp_path / "t_2.fq.gz", "wt") as f2:
        for i in range(2000):
            s = rnd.randrange(0, len(ref_seq) - 300)
            frag = ref_seq[s:s + 300]
            r1, r2 = frag[:150], frag[-150:].translate(comp)[::-1]
            f1.write(f"@p{i}/1\n{r1}\n+\n{'I' * 150}\n")
            f2.write(f"@p{i}/2\n{r2}\n+\n{'I' * 150}\n")
    out = tmp_path / "out"
    done = F.run(str(tmp_path / "t_1.fq.gz"), str(tmp_path / "t_2.fq.gz"), str(out), "T", ref, 2, chunk_pairs=900, log=lambda *a: None)
    assert done["pairs"] == 2000 and done["primary_reads"] == 4000
    with pysam.AlignmentFile(done["bam"]) as bam:
        mapped = sum(1 for a in bam if not a.is_unmapped)
        assert mapped >= 3960, mapped
        assert bam.header.to_dict()["RG"][0]["SM"] == "T"
    assert (out / "T.bam.bai").exists() and sorted(F.load_manifest(out)["chunks"]) == ["chunk0000", "chunk0001", "chunk0002"]


#: The chunk size the pipeline-entry test gives the tool (ledger E-870). The preflight of `tools.fastq_to_bam` used to ask the HOST for the worst case of one 25-million-pair chunk, about 56 GiB at peak, however
#: small the input was, and refused when less was free: the test failed whenever this machine's free disk dipped under that (ledger E-870). Since E-871 the plan follows the input and a 12,000-pair input asks for next
#: to nothing at ANY chunk setting; the test still hands the tool a chunk matched to its input (12,000 pairs are one chunk of 20,000 as they are one of 25 million), so the merge queue never depends on the disk again
#: even if the plan is changed.
ENTRY_TEST_CHUNK_PAIRS = 20_000


def _give_the_tool_a_chunk_matched_to_the_input(monkeypatch, FI, chunk_pairs: int = ENTRY_TEST_CHUNK_PAIRS) -> None:
    """Make `core.fastq_input` hand `--chunk-pairs` to the two tool commands that take it (`preflight` and `run`); the real tool still runs, in its own process, as in production."""
    real = FI._tool

    def tool(*cmd, **kw):
        return real(*cmd, "--chunk-pairs", str(chunk_pairs), **kw) if cmd and cmd[0] in ("preflight", "run") else real(*cmd, **kw)
    monkeypatch.setattr(FI, "_tool", tool)


def _sparse(path, size: int) -> str:
    """A file of `size` bytes that takes no disk (a hole), standing in for a big FASTQ the plan only measures; skipped where the filesystem would really allocate it."""
    with open(path, "wb") as fh:
        fh.truncate(size)
    if os.stat(path).st_blocks * 512 > 10**8:
        pytest.skip("this filesystem does not make sparse files")
    return str(path)


def test_a_small_input_asks_the_host_for_next_to_nothing_whatever_the_chunk_setting(tmp_path):
    """E-871: the plan's worst case follows the INPUT. A 30-pair input at the default chunk of 25 million pairs used to ask for 56 GiB; now the exact count (what `preflight` knows after validating) is the chunk."""
    r1, r2 = _fq(tmp_path / "a_1.fq.gz", 30), _fq(tmp_path / "a_2.fq.gz", 30, seed=2, mate="/2")
    exact = F.plan(r1, r2, str(tmp_path / "out"), threads=2, free_gb=1.0, known_pairs=30)
    assert exact["effective_chunk_pairs"] == 30 and exact["chunk_pairs"] == 25_000_000 and exact["peak_disk_gb"] == 0
    assert not any("disk" in x for x in exact["blocking"])
    bound = F.plan(r1, r2, str(tmp_path / "out"), threads=2, free_gb=1.0)                              # no count: the size of R1 over 30 bytes bounds it
    assert bound["effective_chunk_pairs"] == os.path.getsize(r1) // 30 + 1 and bound["peak_disk_gb"] == 0
    assert not any("disk" in x for x in bound["blocking"])
    assert F.effective_chunk_pairs(1_000, 10**12, known_pairs=5) == 5 and F.effective_chunk_pairs(1_000, 10**12) == 1_000 and F.effective_chunk_pairs(0, 0) == 1


def test_a_mid_size_input_scales_with_what_it_can_hold(tmp_path):
    """E-871: 100 MB of R1 holds at most 100,000,000 / 30 pairs, so its chunk is 3,333,334 pairs and its peak about 8 GiB, not the 56 GiB of a full chunk."""
    r1, r2 = _sparse(tmp_path / "m_1.fq.gz", 100_000_000), _sparse(tmp_path / "m_2.fq.gz", 100_000_000)
    p = F.plan(r1, r2, str(tmp_path / "out"), threads=2, free_gb=100.0)
    assert p["effective_chunk_pairs"] == 3_333_334 and p["peak_disk_gb"] == 8 and not any("disk" in x for x in p["blocking"])


def test_a_30x_genome_keeps_exactly_todays_figures(tmp_path):
    """E-871: nothing changes for a real genome. 30 GB of R1 and of R2 (about 300 million pairs) still plan on the full 25-million-pair chunk and ask 118 GiB, by the formula the plan always used."""
    r1, r2 = _sparse(tmp_path / "g_1.fq.gz", 30_000_000_000), _sparse(tmp_path / "g_2.fq.gz", 30_000_000_000)
    today = (60_000_000_000 / 2**30) * 1.1 + 25_000_000 * 2 * 150 / 1e9 * 2.5 * 3                      # the formula before E-871, written out
    p = F.plan(r1, r2, str(tmp_path / "out"), threads=2, free_gb=200.0)
    assert p["effective_chunk_pairs"] == 25_000_000 and p["peak_disk_gb"] == round(today) == 118
    assert not any("disk" in x for x in p["blocking"])
    short = F.plan(r1, r2, str(tmp_path / "out"), threads=2, free_gb=100.0)
    assert any("disk" in x for x in short["blocking"]) and short["peak_disk_gb"] == 118
    small_chunk = F.plan(r1, r2, str(tmp_path / "out"), threads=2, chunk_pairs=5_000_000, free_gb=100.0)      # an explicit smaller chunk still lowers it, as it did
    assert small_chunk["effective_chunk_pairs"] == 5_000_000 and small_chunk["peak_disk_gb"] == 73 and not any("disk" in x for x in small_chunk["blocking"])


def test_the_refusal_says_in_plain_words_what_is_needed_what_is_free_and_what_to_lower(tmp_path):
    r1, r2 = _sparse(tmp_path / "g_1.fq.gz", 30_000_000_000), _sparse(tmp_path / "g_2.fq.gz", 30_000_000_000)
    disk = next(x for x in F.plan(r1, r2, str(tmp_path / "out"), threads=2, free_gb=100.0)["blocking"] if "disk" in x)
    assert disk == ("these reads need about 118 GiB of free disk at their peak (the input plus three chunks of 25,000,000 read pairs) and the folder you chose has 100 GiB free; "
                    "free about 18 GiB, or lower --chunk-pairs (10,000,000 would need about 84 GiB)")
    nothing_fits = next(x for x in F.plan(r1, r2, str(tmp_path / "out"), threads=2, free_gb=50.0)["blocking"] if "disk" in x)
    assert "free about 68 GiB" in nothing_fits and "--chunk-pairs" not in nothing_fits                    # even the smallest chunk does not fit: no false hope
    memory = next(x for x in F.plan(r1, r2, str(tmp_path / "out"), threads=8, ram_gb=4, free_gb=500.0)["blocking"] if "memory" in x)
    assert memory == "4 GiB of memory is less than the 12 GiB this plan needs at 8 threads; lower --threads"
    assert not any(ch in disk + memory for ch in "{}\"")                                                # words, not a JSON fragment


def test_preflight_prints_the_refusal_as_its_last_lines_and_exits_one(tmp_path, monkeypatch, capsys):
    r1, r2 = _fq(tmp_path / "p_1.fq.gz", 30), _fq(tmp_path / "p_2.fq.gz", 30, seed=2, mate="/2")
    (tmp_path / "ref.fa").write_text(">1\nACGT\n")                          # present, so the only blocking problem is the memory (the missing bwa index is not blocking)
    monkeypatch.setattr(F, "_ram_gb", lambda: 2.0)
    monkeypatch.setattr(F, "tool_status", lambda: {"bwa": "/usr/bin/bwa", "bcftools": "/usr/bin/bcftools", "pysam": True})
    code = F.main(["preflight", "--r1", r1, "--r2", r2, "--out-dir", str(tmp_path / "out"), "--ref", str(tmp_path / "ref.fa"), "--threads", "2"])
    out = capsys.readouterr()
    plan = json.loads(out.out)
    assert code == 1 and plan["pair"]["pairs_checked"] == 30 and plan["effective_chunk_pairs"] == 30
    assert out.err.splitlines() == ["refused: 2 GiB of memory is less than the 8 GiB this plan needs at 2 threads; lower --threads"]


def test_the_pipeline_entry_shows_the_refusal_and_not_the_end_of_the_json():
    from core import fastq_input as FI
    json_end = ['{\n', '  "pair": {\n', '    "pairs_checked": 12000,\n', '    "read_lengths": [\n', '      150\n', '    ]\n', '  }\n', '}\n']
    refusal = ["refused: these reads need about 56 GiB of free disk at their peak and the folder you chose has 55 GiB free; free about 1 GiB\n", "refused: 2 GiB of memory is less than the 7 GiB this plan needs\n"]
    assert FI._why_the_tool_stopped(json_end + refusal, "preflight") == ("these reads need about 56 GiB of free disk at their peak and the folder you chose has 55 GiB free; free about 1 GiB; "
                                                                         "2 GiB of memory is less than the 7 GiB this plan needs")
    assert FI._why_the_tool_stopped(["bwa failed\n", "at chunk 3\n"], "run") == "bwa failed\nat chunk 3"             # any other failure: the last lines, as before
    assert FI._why_the_tool_stopped([], "call") == "tools.fastq_to_bam call failed"


@pytest.mark.skipif(not (__import__("shutil").which("bwa") and __import__("shutil").which("bcftools")), reason="bwa and bcftools are needed")
def test_the_pipeline_entry_turns_a_fastq_pair_into_a_bam_and_a_variant_file_and_keeps_the_bloodwork_option(tmp_path, monkeypatch):
    """core.fastq_input.prepare end to end on SYNTHETIC reads: a planted heterozygous SNV in a 60 kb synthetic reference is found in the called gVCF, and the rewritten arguments
    carry the BAM and the variant file while the bloodwork file, sex and age are untouched (bloodwork is compared with the genome as for any VCF run)."""
    import argparse
    pysam = pytest.importorskip("pysam")
    from core import fastq_input as FI
    _give_the_tool_a_chunk_matched_to_the_input(monkeypatch, FI)
    rnd = random.Random(11)
    n = 60_000
    ref_seq = "".join(rnd.choice("ACGT") for _ in range(n))
    ref = tmp_path / "ref.fa"
    ref.write_text(">chr1\n" + "\n".join(ref_seq[i:i + 60] for i in range(0, n, 60)) + "\n")
    site = 30_000
    alt_base = "A" if ref_seq[site] != "A" else "C"
    hap = ref_seq[:site] + alt_base + ref_seq[site + 1:]
    comp = str.maketrans("ACGT", "TGCA")
    with gzip.open(tmp_path / "SAMP_R1.fq.gz", "wt") as f1, gzip.open(tmp_path / "SAMP_R2.fq.gz", "wt") as f2:
        for i in range(12_000):                                           # about 40x over 60 kb, half the reads from each haplotype
            s = rnd.randrange(0, n - 300)
            src = hap if rnd.random() < 0.5 else ref_seq
            frag = src[s:s + 300]
            f1.write(f"@p{i}/1\n{frag[:150]}\n+\n{'I' * 150}\n")
            f2.write(f"@p{i}/2\n{frag[-150:].translate(comp)[::-1]}\n+\n{'I' * 150}\n")
    (tmp_path / "SAMP.cnv.vcf").write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    labs = tmp_path / "labs.json"
    labs.write_text("{}")
    args = argparse.Namespace(dna_file=str(tmp_path / "SAMP_R1.fq.gz"), fastq_r2=None, work_dir=str(tmp_path / "work.nosync"), threads=2, sample_name=None, genes_only=False,
                              reference=str(ref), bloodwork=str(labs), sex="female", age=45, assay_scope="UNKNOWN", cnv_vcf=None, sv_vcf=None, bam=None)
    out = FI.prepare(args, log=lambda *a: None)
    assert out.bam.endswith("SAMP.bam") and out.dna_file.endswith("SAMP.snp-indel.genome.vcf.gz") and out.assay_scope == "WGS"
    assert out.bloodwork == str(labs) and out.sex == "female" and out.age == 45
    assert out.cnv_vcf == str(tmp_path / "SAMP.cnv.vcf") and out.sv_vcf is None             # the provider file beside the reads is found by its prefix
    hits = [r for r in pysam.VariantFile(out.dna_file) if r.pos == site + 1 and alt_base in r.alts]
    assert hits, "the planted variant was not called"
    assert 0.2 < hits[0].samples[0]["AD"][1] / sum(hits[0].samples[0]["AD"]) < 0.8


def test_mate_and_sample_names_follow_the_common_conventions(tmp_path):
    from core import fastq_input as FI
    for a, b in (("K.1.fq.gz", "K.2.fq.gz"), ("K_R1.fastq.gz", "K_R2.fastq.gz"), ("K_1.fq.gz", "K_2.fq.gz"), ("K_S1_L001_R1_001.fastq.gz", "K_S1_L001_R2_001.fastq.gz")):
        (tmp_path / a).write_text("")
        (tmp_path / b).write_text("")
        assert FI.mate_of(str(tmp_path / a)) == str(tmp_path / b), a
    assert FI.is_fastq("x.fq.gz") and FI.is_fastq("x.FASTQ") and not FI.is_fastq("x.vcf.gz")
    assert FI.sample_name("/d/-SQWB6266-30x.1.fq.gz") == "SQWB6266-30x"
    assert FI.provider_prefix_path("/d/-SQWB6266-30x.1.fq.gz").endswith("-SQWB6266-30x.snp-indel.genome.vcf.gz")
