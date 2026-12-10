# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Germline calls from an alignment, one GVCF per contig, by pinned GATK HaplotypeCaller (route 03, lane B, B10, 2026-11-23).

Two kinds of test. Most run against a stand-in for the pinned GATK that records every command it is given and writes a plausible GVCF, so the logic around the tool (which contigs, what
the tool is handed, what happens when a contig fails, resuming, merging, what the records say) is tested in milliseconds. One runs the real pinned GATK on a synthetic alignment (a
provider-style one: `chr`-spelled contigs, a decoy contig the reference lacks, no read group) and checks what the stand-in cannot: that GATK accepts what is handed to it, calls the
planted variants, and writes reference blocks that core/evidence.py reads. The real test is skipped on a machine without the pinned GATK and Java 17.

SYNTHETIC data only: random reference sequence, error-free reads, variants planted by the test.
"""
from __future__ import annotations

import json
import os
import random
from pathlib import Path
from types import SimpleNamespace

import pysam
import pytest

from core import germline_calls as G
from core.external_callers import (
    CallerRun,
    CallerStatus,
    PinnedTool,
    ToolRefused,
    java_home,
    resolve_tool,
)
from core.read_slices import SliceError

TAG = "4.7.0.0"
CONTIGS = {"1": 3000, "2": 2000, "X": 1000, "MT": 500}


# ── a synthetic world ─────────────────────────────────────────────────────────────────────────────────────────────────────────────

def _sequence(length: int, rng: random.Random) -> str:
    return "".join(rng.choice("ACGT") for _ in range(length))


def _fasta(path: Path, contigs: dict[str, int], seed: int = 7) -> dict[str, str]:
    rng = random.Random(seed)
    seqs = {n: _sequence(length, rng) for n, length in contigs.items()}
    path.write_text("".join(f">{n}\n{s}\n" for n, s in seqs.items()))
    pysam.faidx(str(path))
    return seqs


def _bam(path: Path, contigs: dict[str, int], *, spelling=lambda n: "chrM" if n == "MT" else f"chr{n}", decoy: bool = True, reads_per_contig: int = 6) -> None:
    """A provider-style alignment: `chr` names, a decoy contig the reference lacks, and no read group."""
    sq = [{"SN": spelling(n), "LN": length} for n, length in contigs.items()] + ([{"SN": "chrUn_decoy", "LN": 4000}] if decoy else [])
    with pysam.AlignmentFile(str(path), "wb", header={"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": sq}) as out:
        for tid, n in enumerate(contigs):
            for k in range(reads_per_contig):
                a = pysam.AlignedSegment(out.header)
                a.query_name, a.query_sequence, a.flag, a.reference_id = f"{n}_{k}", "ACGT" * 25, 0, tid
                a.reference_start, a.mapping_quality, a.cigar = 100 + 150 * k, 60, [(0, 100)]
                a.query_qualities = pysam.qualitystring_to_array("I" * 100)
                out.write(a)
    pysam.index(str(path))


class FakeGatk:
    """Stands in for the pinned GATK: records every command, and writes a GVCF that looks like HaplotypeCaller's for the contig of the slice it is given."""

    def __init__(self):
        self.fail: dict[str, str] = {}                    # contig -> exit | nofile | notgvcf | wrongcontig
        self.seen: list[dict] = []
        self.dictionaries = 0

    def __call__(self, tool, argv, *, timeout=3600.0, java=False, cwd=None):
        if "CreateSequenceDictionary" in argv:
            self.dictionaries += 1
            Path(argv[argv.index("-O") + 1]).write_text("@HD\tVN:1.6\n")
            return CallerRun(tool.name, tool.tag, CallerStatus.RAN, returncode=0)
        i = argv.index("HaplotypeCaller")
        args = dict(zip(argv[i + 1::2], argv[i + 2::2], strict=False))
        cwd = Path(cwd)
        with pysam.AlignmentFile(str(cwd / args["-I"])) as f:
            refs, rg = f.references, [g["ID"] for g in f.header.to_dict().get("RG", [])]
            positions = [r.reference_start for r in f.fetch(until_eof=True)]
        contig = refs[0]
        bed = (cwd / "targets.bed").read_text() if args["-L"] == "targets.bed" else None
        self.seen.append({"contig": contig, "refs": refs, "rg": rg, "reads": len(positions), "positions": positions, "interval": args["-L"], "bed": bed,
                          "ploidy": int(args["--sample-ploidy"]), "argv": list(argv), "relative": all(not os.path.isabs(args[k]) for k in ("-R", "-I", "-O"))})
        mode = self.fail.get(contig)
        if mode == "exit":
            return CallerRun(tool.name, tool.tag, CallerStatus.FAILED, returncode=1, stderr_tail="A USER ERROR has occurred: boom")
        if mode == "nofile":
            return CallerRun(tool.name, tool.tag, CallerStatus.RAN, returncode=0)
        self._write(cwd, args, contig if mode != "wrongcontig" else "2" if contig == "1" else "1", gvcf=mode != "notgvcf", argv=argv[i + 1:])
        return CallerRun(tool.name, tool.tag, CallerStatus.RAN, returncode=0)

    @staticmethod
    def _write(cwd: Path, args: dict, contig: str, *, gvcf: bool, argv: list[str]) -> None:
        lengths = {line.split("\t")[0]: int(line.split("\t")[1]) for line in (cwd / "ref.fa.fai").read_text().splitlines()}
        text = "##fileformat=VCFv4.2\n" + ('##ALT=<ID=NON_REF,Description="any">\n' if gvcf else "")
        text += ('##INFO=<ID=END,Number=1,Type=Integer,Description="end">\n##FORMAT=<ID=GT,Number=1,Type=String,Description="gt">\n'
                 '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="dp">\n##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description="min dp">\n')
        text += "".join(f"##contig=<ID={n},length={length}>\n" for n, length in lengths.items())
        text += f'##GATKCommandLine=<ID=HaplotypeCaller,CommandLine="HaplotypeCaller {" ".join(argv)}",Version="4.7.0.0">\n##source=HaplotypeCaller\n'
        text += "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample\n"
        half = lengths[contig] // 2
        text += f"{contig}\t1\t.\tA\t<NON_REF>\t.\t.\tEND={half}\tGT:DP:MIN_DP\t0/0:30:28\n{contig}\t{half + 10}\t.\tC\tT,<NON_REF>\t50\t.\t.\tGT:DP\t0/1:30\n"
        plain = cwd / args["-O"][:-3]
        plain.write_text(text)
        pysam.tabix_index(str(plain), preset="vcf", force=True)


@pytest.fixture
def world(tmp_path, monkeypatch):
    fasta = tmp_path / "ref" / "ref.fa"
    fasta.parent.mkdir()
    _fasta(fasta, CONTIGS)
    bam = tmp_path / "in" / "person.bam"
    bam.parent.mkdir()
    _bam(bam, CONTIGS)
    tools = tmp_path / "tools"
    tools.mkdir()
    fake = FakeGatk()
    tool = PinnedTool("gatk", "GATK", TAG, "Apache-2.0", tmp_path / "gatk")
    monkeypatch.setattr(G, "resolve_tool", lambda key, tools_root=None, **k: tool)
    monkeypatch.setattr(G, "run_tool", fake)
    w = SimpleNamespace(tmp=tmp_path, fasta=fasta, bam=bam, tools=tools, fake=fake, work=tmp_path / "work")

    def run(**kw):
        kw.setdefault("work_dir", w.work)
        return G.call_gvcf(str(kw.pop("bam", bam)), reference=str(fasta), tools_root=tools, **kw)
    w.run = run
    return w


def _records(path):
    with pysam.VariantFile(str(path)) as vf:
        return [(r.contig, r.pos) for r in vf]


# ── choosing contigs ───────────────────────────────────────────────────────────────────────────────────────────────────────────

def test_primary_contigs_are_the_nuclear_ones_spelled_as_given_and_in_karyotype_order():
    names = ["chrM", "chrX", "chr10", "chr2", "chrUn_KI270302v1", "chr1", "HLA-A*01:01", "chrY", "chr1_KI270706v1_random"]
    assert G.primary_contigs(names) == ["chr1", "chr2", "chr10", "chrX", "chrY"]
    assert G.primary_contigs(["MT", "22", "X", "1"]) == ["1", "22", "X"]


def test_plan_follows_the_references_order_not_the_requests_and_reports_what_it_cannot_call():
    ref = {"1": 3000, "2": 2000, "X": 1000}
    src = {"chr1": 3000, "chr2": 2100, "chrUn": 50}                       # contig 2 is a different length; X is absent
    plans = {p.contig: p for p in G.plan_contigs(ref, src, contigs=["chrX", "2", "chr1", "chrQ"])}
    assert list(plans) == ["1", "2", "X", "Q"]
    assert plans["1"].source == "chr1" and not plans["1"].problem
    assert "not the same assembly" in plans["2"].problem and "2,100" in plans["2"].problem
    assert plans["X"].problem == "the alignment has no such contig"
    assert plans["Q"].problem == "the reference has no such contig"


def test_plan_with_intervals_chooses_the_contigs_and_keeps_the_spans():
    plans = G.plan_contigs({"1": 3000, "2": 2000, "X": 1000}, {"chr1": 3000, "chr2": 2000, "chrX": 1000}, intervals={"chrX": [(5, 9)], "1": [(300, 400), (10, 20)]})
    assert [(p.contig, p.source, p.regions) for p in plans] == [("1", "chr1", ((10, 20), (300, 400))), ("X", "chrX", ((5, 9),))]


# ── the whole run, against the stand-in ────────────────────────────────────────────────────────────────────────────────────────────

def test_each_contig_gets_a_gvcf_and_they_are_merged_in_the_references_order(world):
    r = world.run()
    assert r.status == "called" and r.reason == "" and [(c.contig, c.status) for c in r.contigs] == [("1", "called"), ("2", "called"), ("X", "called")]
    assert all(c.has_records and c.reads == 6 for c in r.contigs)
    merged = r.merged_path(world.work)
    assert merged.name == "calls.g.vcf.gz" and Path(str(merged) + ".tbi").is_file()
    assert _records(merged) == [("1", 1), ("1", 1510), ("2", 1), ("2", 1010), ("X", 1), ("X", 510)]
    with pysam.VariantFile(str(merged)) as vf:
        assert "NON_REF" in vf.header.alts and next(iter(vf)).stop == 1500        # the reference block keeps its END
    assert sorted(p.name for p in (world.work / "gvcf").iterdir() if p.name.startswith("calls.1.")) == ["calls.1.g.vcf.gz", "calls.1.g.vcf.gz.request.json", "calls.1.g.vcf.gz.tbi"]


def test_the_tool_is_handed_one_contig_in_the_references_spelling_with_a_read_group_and_relative_names(world):
    world.run()
    assert [s["contig"] for s in world.fake.seen] == ["1", "2", "X"]                       # MT and the decoy are never called
    for s in world.fake.seen:
        assert s["refs"] == (s["contig"],), "the slice must hold only this contig (the decoy and the other contigs dropped, chr1 renamed 1)"
        assert s["rg"] == ["genomelens"] and s["reads"] == 6 and s["relative"]
        assert s["interval"] == s["contig"] and s["ploidy"] == 2
        assert s["argv"][s["argv"].index("-ERC") + 1] == "GVCF"
    assert world.fake.dictionaries == 1


def test_no_path_reaches_the_record_the_provenance_or_the_header(world):
    r = world.run()
    record = (world.work / "germline_gvcf.json").read_text()
    for private in (str(world.tmp), str(Path.home())):
        assert private not in record and private not in json.dumps(r.provenance)
    with pysam.VariantFile(str(r.merged_path(world.work))) as vf:
        header = str(vf.header)
    assert str(world.tmp) not in header and str(Path.home()) not in header and "-I slice.bam" in header
    assert r.provenance["tool"] == "GATK" and r.provenance["tag"] == TAG and r.provenance["caller_profile"] == "gatk"
    assert "no GSL" in r.provenance["merge"]
    assert not list(world.work.glob("gvcf-*")), "the private copies of the reads are deleted"


@pytest.mark.parametrize(("mode", "needle"), [("exit", "failed: A USER ERROR"), ("nofile", "wrote no GVCF"), ("notgvcf", "not a GVCF"), ("wrongcontig", "other contigs")])
def test_a_contig_that_fails_is_not_assessed_and_nothing_is_merged(world, mode, needle):
    world.fake.fail = {"2": mode}
    r = world.run()
    assert r.status == "partial" and r.merged is None and r.merged_path(world.work) is None
    by = {c.contig: c for c in r.contigs}
    assert by["2"].status == "not_assessed" and needle in by["2"].reason and by["2"].file is None
    assert by["1"].status == by["X"].status == "called"
    assert "1 contig(s) not assessed: 2" in r.reason
    files = sorted(p.name for p in (world.work / "gvcf").iterdir())
    assert not any(name.startswith(("calls.2.", "partial.", "calls.g")) for name in files), files
    assert json.loads((world.work / "germline_gvcf.json").read_text())["status"] == "partial"


def test_every_contig_failing_is_not_assessed_not_partial(world):
    world.fake.fail = {"1": "exit", "2": "exit", "X": "exit"}
    r = world.run()
    assert r.status == "not_assessed" and r.merged is None and all(not c.usable for c in r.contigs)


def test_an_interrupted_run_resumes_and_does_not_redo_finished_contigs(world):
    world.fake.fail = {"2": "exit"}
    world.run()
    assert [s["contig"] for s in world.fake.seen] == ["1", "2", "X"]
    world.fake.fail = {}
    r = world.run()
    assert [s["contig"] for s in world.fake.seen] == ["1", "2", "X", "2"], "only the contig that failed ran again"
    assert [(c.contig, c.status) for c in r.contigs] == [("1", "reused"), ("2", "called"), ("X", "reused")]
    assert r.status == "called" and r.merged and _records(r.merged_path(world.work))[0] == ("1", 1)
    assert all(c.has_records for c in r.contigs)                                   # a reused contig is read from its file


@pytest.mark.parametrize("change", ["ploidy", "touch_alignment", "intervals"])
def test_a_changed_request_calls_again(world, change):
    world.run()
    n = len(world.fake.seen)
    kw = {}
    if change == "ploidy":
        kw["ploidy"] = 1
    elif change == "touch_alignment":
        os.utime(world.bam, ns=(1_700_000_000_000_000_000, 1_700_000_000_000_000_000))
    else:
        kw["intervals"] = {"1": [(100, 400)]}
    r = world.run(**kw)
    expected = 1 if change == "intervals" else 3
    assert len(world.fake.seen) - n == expected and all(c.status == "called" for c in r.contigs)


def test_an_unchanged_request_is_reused_whole(world):
    world.run()
    n = len(world.fake.seen)
    r = world.run()
    assert len(world.fake.seen) == n and [c.status for c in r.contigs] == ["reused"] * 3 and r.status == "called"


def test_a_stale_file_never_looks_like_the_current_run(world):
    world.run()
    (world.work / "gvcf" / "calls.2.g.vcf.gz.request.json").unlink(missing_ok=True)   # an old file with no matching request
    world.fake.fail = {"2": "exit"}
    r = world.run()
    assert not (world.work / "gvcf" / "calls.2.g.vcf.gz").exists() and {c.contig: c.status for c in r.contigs}["2"] == "not_assessed"


def test_ploidy_can_be_set_per_contig_and_the_default_says_what_it_assumes(world):
    r = world.run(contig_ploidy={"X": 1, "chrY": 1})
    assert {s["contig"]: s["ploidy"] for s in world.fake.seen} == {"1": 2, "2": 2, "X": 1}
    assert "except X 1, chrY 1" in r.notes[0] and "diploid" not in r.notes[0]
    plain = world.run(work_dir=world.tmp / "plain")
    assert "called as diploid" in plain.notes[0] and "non-PAR" in plain.notes[0]


def test_intervals_restrict_a_contig_and_reach_the_tool_as_a_bed(world):
    r = world.run(intervals={"chr1": [(1000, 1200)], "chrX": [(100, 200)]})
    assert [(c.contig, c.status) for c in r.contigs] == [("1", "called"), ("X", "called")]
    one, x = world.fake.seen
    assert one["interval"] == "targets.bed" and one["bed"] == "1\t999\t1200\n" and x["bed"] == "X\t99\t200\n"
    assert one["reads"] == 2 and set(one["positions"]) == {700, 850}               # only the reads inside the padded span were copied
    assert x["reads"] < 6
    assert any("only inside the requested intervals" in n for n in r.notes), "a GVCF limited to intervals must say that outside them nothing was examined"
    assert not any("only inside" in n for n in world.run(work_dir=world.tmp / "whole").notes)


def test_an_alignment_of_another_assembly_is_not_called_and_the_tool_never_sees_it(world, tmp_path):
    other = tmp_path / "other.bam"
    _bam(other, {**CONTIGS, "2": 2100})
    r = world.run(bam=other)
    by = {c.contig: c for c in r.contigs}
    assert by["2"].status == "not_assessed" and "not the same assembly" in by["2"].reason and r.status == "partial"
    assert "2" not in [s["contig"] for s in world.fake.seen]


def test_a_contig_the_alignment_lacks_is_reported_not_dropped(world, tmp_path):
    short = tmp_path / "short.bam"
    _bam(short, {"1": 3000, "2": 2000})
    r = world.run(bam=short)
    assert {c.contig: c.reason for c in r.contigs}["X"] == "the alignment has no such contig" and r.status == "partial" and r.merged is None


def test_an_alignment_spelled_like_the_reference_works_too(world, tmp_path):
    bare = tmp_path / "bare.bam"
    _bam(bare, CONTIGS, spelling=lambda n: n, decoy=False)
    assert world.run(bam=bare).status == "called"


def test_a_tool_that_is_not_installed_is_not_assessed_and_nothing_is_written(world, monkeypatch):
    def refuse(key, tools_root=None, **k):
        raise ToolRefused("GATK 4.7.0.0 is not installed at the pinned location")
    monkeypatch.setattr(G, "resolve_tool", refuse)
    r = world.run()
    assert r.status == "not_assessed" and "not installed" in r.reason and r.contigs == () and r.merged is None and not world.work.exists()


def test_a_missing_alignment_or_index_or_reference_is_not_assessed(world, tmp_path):
    assert "alignment (with its index)" in world.run(bam=tmp_path / "nope.bam").reason
    noindex = tmp_path / "noindex.bam"
    noindex.write_bytes(world.bam.read_bytes())
    assert "alignment (with its index)" in world.run(bam=noindex).reason
    gone = G.call_gvcf(str(world.bam), world.work, reference=str(tmp_path / "missing.fa"), tools_root=world.tools)
    assert gone.status == "not_assessed" and "reference FASTA" in gone.reason


def test_a_synced_folder_is_refused_before_anything_is_written(world):
    target = Path.home() / "Desktop" / "gvcf-must-not-exist"
    with pytest.raises(SliceError, match="syncs to the cloud"):
        world.run(work_dir=target)
    assert not target.exists()


def test_running_contigs_at_once_gives_the_same_result_as_one_at_a_time(world):
    serial = world.run()
    parallel = world.run(work_dir=world.tmp / "parallel", workers=3)
    assert [(c.contig, c.status, c.has_records) for c in parallel.contigs] == [(c.contig, c.status, c.has_records) for c in serial.contigs]
    assert _records(parallel.merged_path(world.tmp / "parallel")) == _records(serial.merged_path(world.work))


def test_the_run_record_can_be_read_back(world):
    assert G.load_record(world.work) is None
    r = world.run()
    rec = G.load_record(world.work)
    assert rec["status"] == "called" and rec["merged"] == "calls.g.vcf.gz" and [c["contig"] for c in rec["contigs"]] == ["1", "2", "X"]
    assert rec["provenance"] == r.provenance


# ── the pieces ─────────────────────────────────────────────────────────────────────────────────────────────────────────────────────

def test_the_command_is_exactly_this_and_names_no_absolute_path_for_files():
    argv = G.haplotypecaller_args("/t/gatk.jar", java_opts=("-Xmx8g",), tmp_dir="/w/tmp", interval="1", threads=4, ploidy=2)
    assert argv == ["java", "-Xmx8g", "-Djava.io.tmpdir=/w/tmp", "-jar", "/t/gatk.jar", "HaplotypeCaller", "-R", "ref.fa", "-I", "slice.bam", "-O", "calls.g.vcf.gz", "-L", "1",
                    "-ERC", "GVCF", "--native-pair-hmm-threads", "4", "--sample-ploidy", "2"]


def test_the_request_digest_moves_with_every_input_that_changes_the_calls(tmp_path):
    f = tmp_path / "a.bam"
    f.write_bytes(b"x")
    st = f.stat()
    base = dict(tag=TAG, contig="1", ploidy=2, regions=None, alignment=st, reference_bytes=100)
    d = G.request_digest(**base)
    assert d == G.request_digest(**base)
    for key, value in (("tag", "4.8"), ("contig", "2"), ("ploidy", 1), ("regions", ((1, 2),)), ("reference_bytes", 101)):
        assert G.request_digest(**{**base, key: value}) != d, key
    f.write_bytes(b"xy")
    assert G.request_digest(**{**base, "alignment": f.stat()}) != d


def _gvcf(path: Path, contig: str, header_extra: str = "", alt: str = "<NON_REF>", other_contig: str | None = None) -> Path:
    plain = path.with_suffix("")
    rows = [(contig, 10, 60)] + ([(other_contig, 5, 9)] if other_contig else [])
    text = ("##fileformat=VCFv4.2\n" + ('##ALT=<ID=NON_REF,Description="x">\n' if alt else "") + '##INFO=<ID=END,Number=1,Type=Integer,Description="e">\n'
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="g">\n' + "##contig=<ID=1,length=1000>\n##contig=<ID=2,length=1000>\n" + header_extra
            + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts\n"
            + "".join(f"{c}\t{p}\t.\tA\t<NON_REF>\t.\t.\tEND={e}\tGT\t0/0\n" for c, p, e in rows))
    plain.write_text(text)
    pysam.tabix_index(str(plain), preset="vcf", force=True)
    return path


def test_validate_accepts_a_gvcf_and_says_whether_it_holds_records_without_counting_them(tmp_path):
    assert G.validate_gvcf(_gvcf(tmp_path / "a.vcf.gz", "1"), "1") == (True, "")
    assert not hasattr(G.ContigGvcf("1", "called"), "n_records"), "no count is claimed: GATK's index stores none, and bcftools reads it as 0"


def test_a_header_only_gvcf_is_valid_and_says_it_holds_no_records(tmp_path):
    """A contig nobody has reads on (chrY in a female sample) still gives a valid GVCF, and it is not described as having records."""
    plain = tmp_path / "e.vcf"
    plain.write_text('##fileformat=VCFv4.2\n##ALT=<ID=NON_REF,Description="x">\n##contig=<ID=1,length=1000>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts\n')
    pysam.tabix_index(str(plain), preset="vcf", force=True)
    assert G.validate_gvcf(tmp_path / "e.vcf.gz", "1") == (False, "")


def test_validate_refuses_what_is_not_a_gvcf_of_this_contig(tmp_path):
    assert G.validate_gvcf(tmp_path / "none.vcf.gz", "1")[1] == "GATK finished but wrote no GVCF"
    assert "not a GVCF" in G.validate_gvcf(_gvcf(tmp_path / "b.vcf.gz", "1", alt=""), "1")[1]
    assert "other contigs (2)" in G.validate_gvcf(_gvcf(tmp_path / "c.vcf.gz", "1", other_contig="2"), "1")[1]
    d = _gvcf(tmp_path / "d.vcf.gz", "1")
    Path(str(d) + ".tbi").unlink()
    assert G.validate_gvcf(d, "1")[1] == "the GVCF has no tabix index"
    empty = tmp_path / "e.vcf.gz"
    empty.write_bytes(b"")
    assert G.validate_gvcf(empty, "1")[1] == "GATK finished but wrote no GVCF"


def test_merge_keeps_blocks_and_order_and_leaves_no_temporary_file(tmp_path):
    a, b = _gvcf(tmp_path / "a.g.vcf.gz", "1"), _gvcf(tmp_path / "b.g.vcf.gz", "2")
    out = tmp_path / "m" / "all.g.vcf.gz"
    out.parent.mkdir()
    G.merge_gvcfs([a, b], out)
    assert _records(out) == [("1", 10), ("2", 10)] and Path(str(out) + ".tbi").is_file() and sorted(p.name for p in out.parent.iterdir()) == ["all.g.vcf.gz", "all.g.vcf.gz.tbi"]
    with pysam.VariantFile(str(out)) as vf:
        assert [r.stop for r in vf] == [60, 60]
        assert str(tmp_path) not in str(vf.header) and "bcftools_concat" not in str(vf.header), "bcftools must not write its command line, paths included, into the header"
    one = tmp_path / "m" / "one.g.vcf.gz"
    G.merge_gvcfs([a], one)
    assert _records(one) == [("1", 10)]


def test_a_failed_merge_leaves_no_partial_file(tmp_path):
    out = tmp_path / "all.g.vcf.gz"
    with pytest.raises(Exception, match="bcftools"):
        G.merge_gvcfs([tmp_path / "missing.g.vcf.gz"], out)
    assert list(tmp_path.iterdir()) == []


# ── the real tool ──────────────────────────────────────────────────────────────────────────────────────────────────────────────────

def _real_gatk_tools_root(tmp_path: Path) -> Path | None:
    """A tools folder holding the pinned GATK (linked, not copied) and nothing else, or None when GATK or Java 17 is not here."""
    if java_home() is None:
        return None
    try:
        tool = resolve_tool("gatk")
    except ToolRefused:
        return None
    root = tmp_path / "tools"
    root.mkdir()
    (root / f"gatk-{tool.tag}").symlink_to(tool.root)
    return root


def _planted_alignment(path: Path, seqs: dict[str, str], plants: dict[tuple[str, int], tuple[str, float]]) -> None:
    """Error-free 50x single-end reads on `chr`-spelled contigs plus a decoy contig and no read group. A planted variant is carried by half the reads (alternating, split evenly
    over the two strands) or by all of them."""
    sq = [{"SN": f"chr{n}", "LN": len(s)} for n, s in seqs.items()] + [{"SN": "chrUn_decoy", "LN": 3000}]
    with pysam.AlignmentFile(str(path), "wb", header={"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": sq}) as out:
        for tid, (n, s) in enumerate(seqs.items()):
            for k, start in enumerate(range(0, len(s) - 100, 2)):
                read = list(s[start:start + 100])
                for (c, pos), (alt, fraction) in plants.items():
                    if c == n and start <= pos - 1 < start + 100 and (fraction == 1.0 or k % 2 == 0):
                        read[pos - 1 - start] = alt
                a = pysam.AlignedSegment(out.header)
                a.query_name, a.query_sequence, a.flag, a.reference_id = f"{n}_{k}", "".join(read), 16 if (k // 2) % 2 else 0, tid
                a.reference_start, a.mapping_quality, a.cigar = start, 60, [(0, 100)]
                a.query_qualities = pysam.qualitystring_to_array("I" * 100)
                out.write(a)
    pysam.index(str(path))


@pytest.mark.slow
def test_real_gatk_calls_a_provider_style_alignment_and_writes_blocks_the_evidence_layer_reads(tmp_path):
    from core.caller_profile import capability_for
    from core.evidence import EvidenceReader, capability_from_header
    tools = _real_gatk_tools_root(tmp_path)
    if tools is None:
        pytest.skip("the pinned GATK or Java 17 is not installed here")
    fasta = tmp_path / "ref" / "ref.fa"
    fasta.parent.mkdir()
    seqs = _fasta(fasta, {"1": 12_000, "2": 6_000, "MT": 2_000}, seed=11)
    alt = {b: next(x for x in "ACGT" if x != b) for b in "ACGT"}
    het, hom = ("1", 6_000), ("2", 3_000)
    plants = {het: (alt[seqs["1"][5_999]], 0.5), hom: (alt[seqs["2"][2_999]], 1.0)}
    bam = tmp_path / "in" / "person.bam"
    bam.parent.mkdir()
    _planted_alignment(bam, seqs, plants)
    result = G.call_gvcf(str(bam), tmp_path / "work", reference=str(fasta), tools_root=tools, threads=2, java_opts=("-Xmx2g",), timeout=900)
    assert result.status == "called", [(c.contig, c.status, c.reason) for c in result.contigs]
    assert [c.contig for c in result.contigs] == ["1", "2"]                              # MT and the decoy are not called
    assert all(c.has_records for c in result.contigs)
    merged = result.merged_path(tmp_path / "work")
    with pysam.VariantFile(str(merged)) as vf:
        header = str(vf.header)
        calls = {(r.contig, r.pos): (r.alts[0], dict(r.samples[0])["GT"]) for r in vf if r.alts and r.alts[0] != "<NON_REF>"}
        blocks = [r for r in vf.fetch("1") if r.alts == ("<NON_REF>",)]
    assert calls[het] == (plants[het][0], (0, 1)) and calls[hom] == (plants[hom][0], (1, 1))
    assert len(calls) == 2, "no other variant is called on error-free reads"
    assert blocks and all("MIN_DP" in dict(b.samples[0]) for b in blocks[:5])
    for private in (str(tmp_path), str(Path.home()), "/Users/"):
        assert private not in header
    assert "HaplotypeCaller" in header
    # the whole path: the evidence layer identifies the caller from the header and reads the reference blocks' depth
    capability, provenance = capability_from_header(str(merged))
    # B14 (batch 2): a GATK header names the tool that made the calls, so the engine's own HaplotypeCaller gVCF reaches the HaplotypeCaller profile and not the generic GATK
    # one (the two profiles carry the same reference-block flags, asserted just below); `G.CALLER_PROFILE` stays the generic token the callset records
    assert G.CALLER_PROFILE == "gatk"
    assert capability.name == capability_for("haplotypecaller").name and provenance["caller_token"] == "haplotypecaller" and not capability.is_conservative_default
    assert provenance["caller_tool"] == "HaplotypeCaller"
    assert (capability.local_assembly, capability.refblock_excludes_snvs, capability.refblock_excludes_indels) == (True, True, True)
    assert (capability.local_assembly, capability.refblock_excludes_snvs, capability.refblock_excludes_indels) == (
        capability_for("haplotypecaller").local_assembly, capability_for("haplotypecaller").refblock_excludes_snvs, capability_for("haplotypecaller").refblock_excludes_indels)
    with EvidenceReader(str(merged), "GRCh38") as reader:
        depth = reader.region_depth("1", 2_000, 3_000)
    assert depth and depth["covered_fraction"] > 0.95 and 30 <= depth["mean_depth"] <= 60 and depth["n_blocks"] > 0
