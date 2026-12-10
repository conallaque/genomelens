# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Germline small-variant calls from an alignment, by the pinned GATK HaplotypeCaller in GVCF mode, one contig at a time. 2026-11-23 (route 03, lane B, B10).

Status: used by tests only; not on the production path (`validation/production_reachability.json`).

WHY A GVCF. A VCF lists only the positions where something differs, so it cannot say "this person carries the reference allele here": a position it does not list looks the same whether
it was read and found normal or never read at all. A GVCF adds a reference block (a record whose only ALT is `<NON_REF>`, with END and MIN_DP) over each stretch where the reads support no
variant. core/evidence.py reads those blocks and core/caller_profile.py says what a HaplotypeCaller block may exclude, which is what lets a clean gene be told from an unread one.

WHY ONE CONTIG AT A TIME.
  * A contig is the unit that can fail, be retried and be resumed. Each contig's GVCF is written under a temporary name and renamed only after it passes the checks in `validate_gvcf`,
    and a finished contig is reused when the request (alignment, reference, ploidy, intervals, GATK version) has not changed, so an interrupted multi-hour run picks up where it stopped.
  * Memory and disk stay bounded. Only that contig's reads are copied out of the person's alignment (core/read_slices.py), in the reference's contig spelling and under one read group, and
    the copy is deleted when the contig is done. The copy is also what makes a provider's alignment usable: GATK refuses a header that names contigs its reference lacks (decoys, HLA and
    alt contigs), contigs spelled differently from the reference's, and reads without a read group.
  * A contig that did not run is "not assessed", never silently missing. The merged GVCF is written only when every requested contig ran, and the run record names each contig that did not,
    with the reason. A tool that did not run has said nothing about the genome (core/external_callers.py).

WHAT IT DOES NOT DO. It does not call the mitochondrial genome (core/mito_reads.py owns it) or any contig other than 1 to 22, X and Y unless asked. It does not know the person's sex, so X and Y
are called as diploid unless `contig_ploidy` says otherwise: in a male the non-PAR part of each is haploid, where a diploid model can write a heterozygous call the person does not have.
It is not wired into the run yet: the FASTQ input (core/fastq_input.py, and the alignment input built on it) still calls with bcftools. It does not re-align, mark duplicates or recalibrate base qualities, so its accuracy is
that of HaplotypeCaller on the alignment as it is given.

LICENSES. GATK is Apache-2.0 (core/caller_licensing.py). The per-contig files are joined with the bcftools bundled in pysam, which has no GSL code and so is the MIT/Expat build; the Homebrew
bcftools links GSL and is GPL-3.0, and is not used here. No downloaded or unpacked tool runs other than the pinned GATK and the Java 17 runtime it needs.

PRIVACY. GATK writes its own command line into the GVCF header. It is run from a private folder with relative file names and a one-sample read group named `sample`, so the header names
neither a folder of the person's nor their sample id. The run record names files, never paths.
"""
from __future__ import annotations

import hashlib
import json
import os
import tempfile
import threading
import time
from collections.abc import Callable, Iterable
from concurrent.futures import ThreadPoolExecutor
from dataclasses import asdict, dataclass, field
from pathlib import Path

from core.external_callers import (
    TOOLS_ROOT,
    PinnedTool,
    ToolRefused,
    ensure_reference_dir,
    resolve_tool,
    run_tool,
)
from core.read_slices import SliceError, extract_slice, refuse_synced_folder
from core.variant_norm import bare_chrom

TOOL_KEY = "gatk"
CALLER_PROFILE = "gatk"                                  # the capability profile core/evidence.py gives a GVCF whose header carries ##GATKCommandLine, which is what GATK writes. caller_profile.py
                                                          # also has a more specific `haplotypecaller` profile with the same capabilities; the header reader never reaches it.
NUCLEAR = (*(str(i) for i in range(1, 23)), "X", "Y")
JAVA_OPTS = ("-Xmx8g",)
SLICE_PADDING = 300                                       # bases of reads kept beyond each requested interval, so reads that overhang are present
GVCF_DIR = "gvcf"
RECORD_NAME = "germline_gvcf.json"
CALLED, REUSED, NOT_ASSESSED, PARTIAL = "called", "reused", "not_assessed", "partial"
DEFAULT_PLOIDY = 2
#: pysam's samtools and bcftools wrappers (sort, index, concat) redirect the process's own stdout while they run, so two threads must not be inside one at the same time.
_PYSAM_TOOLS = threading.Lock()


@dataclass(frozen=True)
class ContigGvcf:
    contig: str                                           # as the reference spells it
    status: str                                           # called | reused | not_assessed
    file: str | None = None                               # name inside the gvcf folder
    reason: str = ""
    has_records: bool | None = None                       # whether the file holds any record for the contig (a contig with no reads can still hold reference blocks of depth 0)
    reads: int | None = None                              # reads copied for the contig this run (None when reused)
    seconds: float | None = None

    @property
    def usable(self) -> bool:
        return self.status in (CALLED, REUSED)


@dataclass(frozen=True)
class GermlineGvcf:
    status: str                                           # called (every requested contig) | partial | not_assessed
    contigs: tuple[ContigGvcf, ...] = ()
    merged: str | None = None                             # file name inside the gvcf folder; only when every requested contig ran
    reason: str = ""
    provenance: dict = field(default_factory=dict)
    notes: tuple[str, ...] = ()

    def merged_path(self, work_dir: Path) -> Path | None:
        return Path(work_dir) / GVCF_DIR / self.merged if self.merged else None


@dataclass(frozen=True)
class _Plan:
    contig: str                                           # the reference's spelling
    source: str | None                                    # the alignment's spelling; None when the alignment lacks the contig
    length: int
    regions: tuple[tuple[int, int], ...] | None = None    # 1-based inclusive intervals; None means the whole contig
    problem: str = ""


# ── what to call ──────────────────────────────────────────────────────────────────────────────────────────────────────────────────

def reference_contigs(fasta: Path) -> dict[str, int]:
    """Contig name -> length, in file order, from the reference's .fai."""
    out: dict[str, int] = {}
    with open(str(fasta) + ".fai") as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 2:
                out[parts[0]] = int(parts[1])
    return out


def primary_contigs(names: Iterable[str]) -> list[str]:
    """The nuclear primary contigs among `names` (1 to 22, X, Y, in that order), spelled as `names` spells them. Mitochondria, decoys, alts and HLA contigs are left out."""
    by_bare: dict[str, str] = {}
    for n in names:
        by_bare.setdefault(bare_chrom(n), n)
    return [by_bare[c] for c in NUCLEAR if c in by_bare]


def plan_contigs(ref: dict[str, int], src: dict[str, int], contigs: Iterable[str] | None = None,
                 intervals: dict[str, list[tuple[int, int]]] | None = None) -> list[_Plan]:
    """The contigs to call, in the reference's order, each with the alignment's spelling of it and the reason it cannot be called, if there is one.

    With neither argument, the nuclear primary contigs of the reference. `intervals` (1-based, inclusive, any spelling) restricts a contig to those spans and, when `contigs` is not given,
    chooses the contigs. A contig the alignment lacks, or holds at another length (another assembly), is returned with a `problem`, so it is reported rather than dropped."""
    ref_by_bare = {bare_chrom(n): n for n in ref}
    src_by_bare = {bare_chrom(n): n for n in src}
    spans: dict[str, list[tuple[int, int]]] = {}
    for name, found in (intervals or {}).items():
        spans.setdefault(bare_chrom(name), []).extend((int(a), int(b)) for a, b in found)
    if contigs is not None:
        wanted = [bare_chrom(c) for c in contigs]
    elif spans:
        wanted = list(spans)
    else:
        wanted = [bare_chrom(n) for n in primary_contigs(ref)]
    order = {bare_chrom(n): i for i, n in enumerate(ref)}
    plans: list[_Plan] = []
    for b in sorted(dict.fromkeys(wanted), key=lambda c: (order.get(c, len(order)), c)):
        name = ref_by_bare.get(b)
        if name is None:
            plans.append(_Plan(b, None, 0, None, "the reference has no such contig"))
            continue
        s = src_by_bare.get(b)
        problem = ""
        if s is None:
            problem = "the alignment has no such contig"
        elif src[s] != ref[name]:
            problem = f"the alignment's contig is {src[s]:,} bases and the reference's is {ref[name]:,}: not the same assembly"
        plans.append(_Plan(name, s, ref[name], tuple(sorted(spans[b])) if b in spans else None, problem))
    return plans


def request_digest(*, tag: str, contig: str, ploidy: int, regions: tuple[tuple[int, int], ...] | None, alignment: os.stat_result, reference_bytes: int) -> str:
    """What a finished contig must still match to be reused: the GATK version, the contig, its ploidy and intervals, and the size and time of the alignment and the reference."""
    blob = {"tag": tag, "contig": contig, "ploidy": ploidy, "regions": regions, "alignment": [alignment.st_size, alignment.st_mtime_ns],
            "reference_bytes": reference_bytes, "padding": SLICE_PADDING}
    return hashlib.sha256(json.dumps(blob, sort_keys=True).encode()).hexdigest()


def haplotypecaller_args(jar: str, *, java_opts: Iterable[str], tmp_dir: str, interval: str, threads: int, ploidy: int,
                         ref: str = "ref.fa", bam: str = "slice.bam", out: str = "calls.g.vcf.gz") -> list[str]:
    """The HaplotypeCaller command. File names are relative on purpose (the run's working folder holds them), because GATK copies its command line into the GVCF header."""
    return ["java", *java_opts, f"-Djava.io.tmpdir={tmp_dir}", "-jar", jar, "HaplotypeCaller", "-R", ref, "-I", bam, "-O", out, "-L", interval,
            "-ERC", "GVCF", "--native-pair-hmm-threads", str(threads), "--sample-ploidy", str(ploidy)]


# ── checking and joining the files ────────────────────────────────────────────────────────────────────────────────────────────────

def validate_gvcf(path: Path, contig: str) -> tuple[bool | None, str]:
    """(has records, problem). A file passes when it exists with a tabix index, opens, declares the `<NON_REF>` allele a GVCF is made of, and the index holds records for no contig but `contig`.

    Only the index is read, so a whole-chromosome file is not. No record COUNT is taken from it: an index written by GATK (htsjdk) stores none, and `bcftools index --nrecords` reports 0 for a
    file that holds hundreds of thousands of records."""
    import pysam
    path = Path(path)
    if not path.is_file() or path.stat().st_size == 0:
        return None, "GATK finished but wrote no GVCF"
    if not Path(str(path) + ".tbi").is_file():
        return None, "the GVCF has no tabix index"
    try:
        with pysam.VariantFile(str(path)) as vf:
            if "NON_REF" not in vf.header.alts:
                return None, "the file is not a GVCF (no <NON_REF> allele in its header)"
        with pysam.TabixFile(str(path)) as tbx:
            holds = list(tbx.contigs)
    except (OSError, ValueError) as e:
        return None, f"the GVCF cannot be read ({type(e).__name__})"
    others = [c for c in holds if c != contig]
    if others:
        return None, f"the GVCF holds records for other contigs ({', '.join(others[:3])})"
    return bool(holds), ""


def _has_records(path: Path) -> bool | None:
    import pysam
    try:
        with pysam.TabixFile(str(path)) as tbx:
            return bool(tbx.contigs)
    except (OSError, ValueError):
        return None


def merge_gvcfs(parts: list[Path], out: Path) -> None:
    """Join per-contig GVCFs (given in reference order) into `out`, with a tabix index, through the bcftools bundled in pysam. Written under a temporary name and renamed when both files exist."""
    import pysam
    import pysam.bcftools as bcf
    out = Path(out)
    tmp = out.parent / f"partial.{out.name}"
    try:
        with _PYSAM_TOOLS:
            bcf.concat("--no-version", "-O", "z", "-o", str(tmp), *[str(p) for p in parts], catch_stdout=False)      # --no-version: bcftools would write its command line, paths included, into the header
            pysam.tabix_index(str(tmp), preset="vcf", force=True)
        tmp.replace(out)
        Path(str(tmp) + ".tbi").replace(Path(str(out) + ".tbi"))
    finally:
        tmp.unlink(missing_ok=True)
        Path(str(tmp) + ".tbi").unlink(missing_ok=True)


def _remove(final: Path) -> None:
    for p in (final, Path(str(final) + ".tbi"), Path(str(final) + ".request.json")):
        p.unlink(missing_ok=True)


def _reusable(final: Path, digest: str) -> bool:
    side = Path(str(final) + ".request.json")
    try:
        return final.is_file() and Path(str(final) + ".tbi").is_file() and json.loads(side.read_text()).get("digest") == digest
    except (OSError, ValueError):
        return False


# ── one contig ────────────────────────────────────────────────────────────────────────────────────────────────────────────────────

@dataclass(frozen=True)
class _Job:
    """Everything one contig's run needs, so the worker takes one argument."""
    alignment: str
    fasta: Path
    refdir: Path
    tool: PinnedTool
    jar: str
    out_dir: Path
    work_dir: Path
    stem: str
    naming: str
    java_opts: tuple[str, ...]
    threads: int
    timeout: float
    contig_ploidy: dict[str, int]
    ploidy: int
    tag: str
    alignment_stat: os.stat_result
    log: Callable[[str], None]


def _ploidy_for(job: _Job, contig: str) -> int:
    return int(job.contig_ploidy.get(contig, job.contig_ploidy.get(bare_chrom(contig), job.ploidy)))


def _call_contig(job: _Job, plan: _Plan) -> ContigGvcf:
    c = plan.contig
    final = job.out_dir / f"{job.stem}.{c}.g.vcf.gz"
    ploidy = _ploidy_for(job, c)
    digest = request_digest(tag=job.tag, contig=c, ploidy=ploidy, regions=plan.regions, alignment=job.alignment_stat, reference_bytes=job.fasta.stat().st_size)
    if _reusable(final, digest):
        return ContigGvcf(c, REUSED, final.name, has_records=_has_records(final))
    _remove(final)                                        # an old file must never look like this run's
    started = time.monotonic()
    job.log(f"GATK HaplotypeCaller: contig {c}")
    try:
        with tempfile.TemporaryDirectory(dir=job.work_dir, prefix=f"gvcf-{c}-") as tmp:
            t = Path(tmp)
            for name in ("ref.fa", "ref.fa.fai", "ref.dict"):
                (t / name).symlink_to(job.refdir / name)
            regions = ([(plan.source, max(0, a - SLICE_PADDING), b + SLICE_PADDING) for a, b in plan.regions] if plan.regions else [(plan.source, 0, plan.length)])
            with _PYSAM_TOOLS:
                copied = extract_slice(job.alignment, regions, t / "slice.bam", naming=job.naming, reference=str(job.fasta) if job.alignment.endswith(".cram") else None,
                                       only_contigs=frozenset({c}), with_read_group=True, dedupe=bool(plan.regions))
            interval = c
            if plan.regions:
                (t / "targets.bed").write_text("".join(f"{c}\t{a - 1}\t{b}\n" for a, b in plan.regions))
                interval = "targets.bed"
            argv = haplotypecaller_args(job.jar, java_opts=job.java_opts, tmp_dir=str(t), interval=interval, threads=job.threads, ploidy=ploidy)
            run = run_tool(job.tool, argv, timeout=job.timeout, java=True, cwd=str(t))
            if not run.usable:
                return ContigGvcf(c, NOT_ASSESSED, reason=f"HaplotypeCaller {run.status.value}: {run.why().strip()}")
            holds, problem = validate_gvcf(t / "calls.g.vcf.gz", c)
            if problem:
                return ContigGvcf(c, NOT_ASSESSED, reason=problem)
            (t / "calls.g.vcf.gz").replace(final)
            (t / "calls.g.vcf.gz.tbi").replace(Path(str(final) + ".tbi"))
            Path(str(final) + ".request.json").write_text(json.dumps({"digest": digest}))
    except SliceError as e:
        return ContigGvcf(c, NOT_ASSESSED, reason=f"the reads of this contig could not be copied: {e}"[:200])
    except Exception as e:                                # a contig that cannot be read is "not assessed", never "no variants"
        _remove(final)
        return ContigGvcf(c, NOT_ASSESSED, reason=f"unexpected {type(e).__name__} while calling this contig")
    return ContigGvcf(c, CALLED, final.name, has_records=holds, reads=copied.get("reads"), seconds=round(time.monotonic() - started, 1))


# ── the run ───────────────────────────────────────────────────────────────────────────────────────────────────────────────────────

def _alignment_contigs(path: str, reference: str | None) -> dict[str, int]:
    import pysam
    pysam.set_verbosity(0)
    kw = {"reference_filename": reference} if reference else {}
    with pysam.AlignmentFile(path, "rc" if path.endswith(".cram") else "rb", **kw) as f:
        return {s["SN"]: s["LN"] for s in f.header.to_dict().get("SQ", [])}


def _has_index(path: str) -> bool:
    """Whether the alignment has an index beside it: `x.bam.bai`, `x.bai`, `x.bam.csi`, or `x.cram.crai`."""
    stem = path[:-4] if path.endswith((".bam", ".cram")) else path
    return any(Path(p).is_file() for p in (path + ".bai", path + ".csi", path + ".crai", stem + ".bai", stem + ".csi"))


def load_record(work_dir: Path) -> dict | None:
    """The run record `call_gvcf` left in `work_dir`, or None when there is none or it cannot be read."""
    try:
        return json.loads((Path(work_dir) / RECORD_NAME).read_text())
    except (OSError, ValueError):
        return None


def _not_assessed(reason: str, tool=None, **kw) -> GermlineGvcf:
    prov = {"tool": tool.name, "tag": tool.tag, "status": "not_run"} if tool else {}
    return GermlineGvcf(NOT_ASSESSED, reason=reason, provenance=prov, **kw)


def call_gvcf(alignment: str, work_dir: Path, *, reference: str | None = None, contigs: Iterable[str] | None = None,
              intervals: dict[str, list[tuple[int, int]]] | None = None, tools_root: Path | None = None, threads: int = 2, workers: int = 1,
              java_opts: Iterable[str] = JAVA_OPTS, ploidy: int = DEFAULT_PLOIDY, contig_ploidy: dict[str, int] | None = None,
              stem: str = "calls", timeout: float = 6 * 3600.0, log: Callable[[str], None] | None = None) -> GermlineGvcf:
    """Run pinned GATK HaplotypeCaller on `alignment` (a local BAM or CRAM) and leave one GVCF per contig, plus the merged file, in `work_dir/gvcf/`.

    `reference` is the GRCh38 FASTA (default: reference/genome/GRCh38.fa) with its .fai. `contigs` and `intervals` are described at `plan_contigs`. `workers` contigs run at once (each takes
    `java_opts` of memory and `threads` for the pair-HMM). `contig_ploidy` maps a contig to its ploidy, for a person whose sex is known. Nothing is returned as a variant call here: the result
    names the files, each contig's status and the GATK version, and the files carry the calls. Raises SliceError when `work_dir` is inside an iCloud-synced folder."""
    log = log or (lambda _m: None)
    try:
        tool = resolve_tool(TOOL_KEY, tools_root=tools_root)
    except ToolRefused as e:
        return _not_assessed(str(e))
    from core.repeat_eh import default_reference
    fasta = Path(reference) if reference else default_reference()
    alignment = str(alignment)
    if not Path(alignment).is_file() or not _has_index(alignment):
        return _not_assessed("the alignment (with its index) was not found", tool)
    if not fasta.is_file() or not Path(str(fasta) + ".fai").is_file():
        return _not_assessed("the GRCh38 reference FASTA (and its .fai) GATK needs is not installed", tool)
    work_dir = Path(work_dir)
    refuse_synced_folder(work_dir)
    out_dir = work_dir / GVCF_DIR
    out_dir.mkdir(parents=True, exist_ok=True)
    ref = reference_contigs(fasta)
    try:
        src = _alignment_contigs(alignment, str(fasta))
    except (OSError, ValueError) as e:
        return _not_assessed(f"the alignment cannot be read ({type(e).__name__})", tool)
    plans = plan_contigs(ref, src, contigs, intervals)
    if not plans:
        return _not_assessed("no contig to call", tool)
    jar = tool.path("gatk-package-4.7.0.0-local.jar")
    opts = tuple(java_opts)
    refdir = ensure_reference_dir(fasta, Path(tools_root) if tools_root else TOOLS_ROOT)
    if not (refdir / "ref.dict").is_file():
        r0 = run_tool(tool, ["java", *opts, "-jar", jar, "CreateSequenceDictionary", "-R", str(refdir / "ref.fa"), "-O", str(refdir / "ref.dict")], timeout=timeout, java=True)
        if not r0.usable:
            return _not_assessed(f"GATK could not index the reference: {r0.why(160).strip()}", tool)
    job = _Job(alignment, fasta, refdir, tool, jar, out_dir, work_dir, stem, "ucsc" if any(n.startswith("chr") for n in ref) else "ensembl", opts, threads, timeout,
               dict(contig_ploidy or {}), ploidy, tool.tag, Path(alignment).stat(), log)

    def one(plan: _Plan) -> ContigGvcf:
        return ContigGvcf(plan.contig, NOT_ASSESSED, reason=plan.problem) if plan.problem else _call_contig(job, plan)
    with ThreadPoolExecutor(max_workers=max(1, int(workers))) as pool:
        results = tuple(pool.map(one, plans))
    return _finish(results, out_dir, work_dir, stem, tool, ploidy, contig_ploidy or {}, limited=bool(intervals))


def _finish(results: tuple[ContigGvcf, ...], out_dir: Path, work_dir: Path, stem: str, tool, ploidy: int, contig_ploidy: dict[str, int], *, limited: bool = False) -> GermlineGvcf:
    import pysam
    ran = all(r.usable for r in results)
    merged, reason = None, ""
    if ran:
        try:
            merge_gvcfs([out_dir / r.file for r in results if r.file], out_dir / f"{stem}.g.vcf.gz")
            merged = f"{stem}.g.vcf.gz"
        except (OSError, ValueError, RuntimeError, pysam.SamtoolsError) as e:
            ran, reason = False, f"the per-contig files could not be joined ({type(e).__name__})"
    status = CALLED if ran else (PARTIAL if any(r.usable for r in results) else NOT_ASSESSED)
    if not reason and not ran:
        missing = [r.contig for r in results if not r.usable]
        reason = f"{len(missing)} contig(s) not assessed: {', '.join(missing[:6])}{'...' if len(missing) > 6 else ''}"
    notes = (f"HaplotypeCaller in GVCF mode, ploidy {ploidy}"
             + (f" except {', '.join(f'{k} {v}' for k, v in sorted(contig_ploidy.items()))}" if contig_ploidy else "")
             + ("; sex chromosomes are called as diploid, so a heterozygous call on the non-PAR part of X or Y in a male is not to be trusted" if not contig_ploidy else ""),
             *(["called only inside the requested intervals: a position outside them was not examined, and the GVCF says nothing about it"] if limited else []))
    result = GermlineGvcf(status, results, merged, reason, {"tool": tool.name, "tag": tool.tag, "status": "ran", "caller_profile": CALLER_PROFILE,
                                                             "merge": f"bcftools concat bundled in pysam {pysam.__version__} (MIT/Expat, no GSL)"}, notes)
    (work_dir / RECORD_NAME).write_text(json.dumps(asdict(result), indent=1))
    return result
