# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Paired FASTQ (.fq.gz / .fastq.gz) to a sorted, duplicate-marked BAM, resumable, plus an optional targeted gene call.

    python3 -m tools.fastq_to_bam preflight --r1 R1.fq.gz --r2 R2.fq.gz --out-dir DIR     # check the pair, the tools, memory and disk; changes nothing
    python3 -m tools.fastq_to_bam run       --r1 R1.fq.gz --r2 R2.fq.gz --out-dir DIR     # align in chunks (resumable), merge, mark duplicates, index, stats
    python3 -m tools.fastq_to_bam call      --bam DIR/sample.bam --out-dir DIR            # targeted calls over the vendored gene spans, with reference blocks

WHY THIS EXISTS. The analysis reads a VCF; a BAM adds what a VCF cannot show (re-checking the hard genes from the reads, read-backed phasing, measured depth per
gene). Sequencing providers deliver the raw reads too. This turns them into the input `analyze.py genome.vcf.gz --bam sample.bam` already accepts.

DESIGN, AND THE REASONS
* Chunked and resumable. 30x is about 300 million read pairs; one uninterrupted pipeline that dies at hour nine starts again from zero. The pair is split into chunks of
  `--chunk-pairs` read pairs (default 25 million), each aligned and sorted on its own, and a manifest records every finished stage. A rerun skips what is done.
* Memory. `bwa mem` (the classic aligner) needs about 6 GB; `bwa-mem2` needs more than 24 GB just to build its index, so it is not used here. The preflight reads the machine's
  memory and refuses a plan that cannot fit.
* Disk. Chunk FASTQ and chunk SAM files are deleted as soon as their sorted BAM exists. The preflight estimates the peak and refuses if it does not fit.
* Privacy. A read file is a person's genome. The tool refuses an output folder under iCloud-synced Desktop or Documents unless the folder name ends in `.nosync`, prints
  counts and paths only (never a read, a name or a base), and writes nothing inside the repository.
* Honest checks. The pair is validated before any hour is spent (record structure, matching read names, equal sequence and quality lengths), and a finished BAM is
  compared with the FASTQ read count so a truncated alignment cannot pass as complete.
* No hidden download. The tool never installs anything; the preflight says exactly what is missing.

The pure functions (validation, planning, chunk bookkeeping) have tests on synthetic reads; the aligner stages need `bwa` and are skipped where it is absent.
"""
from __future__ import annotations
# Restructure Phase 6: `tools.fastq_to_bam` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.fastq_to_bam"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "fastq_to_bam", _sys.modules[__name__])

import argparse
import gzip
import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
# The reference genome under GENOMELENS_HOME (core/paths.py), this checkout unless set; resolved as before. Read here
# rather than imported, so the tool still runs as a plain script.
_HOME = os.environ.get("GENOMELENS_HOME", "").strip()
DEFAULT_REF = (Path(_HOME).expanduser().resolve() if _HOME else ROOT) / "reference" / "genome" / "GRCh38.fa"
BWA_RAM_GB = 6.0                  # classic `bwa mem` on GRCh38, with headroom for the sort
SORT_RAM_GB_PER_THREAD = 0.768    # `samtools sort -m` default per thread
VALIDATE_SAMPLE_PAIRS = 200_000  # pairs `validate_pair` reads; fewer than this means it reached the end of the files, and the count is exact
MIN_GZ_BYTES_PER_PAIR = 30        # no real gzip FASTQ pair is smaller (a 36 bp pair with constant qualities is about 40 bytes), so an R1 of N bytes holds at most N / 30 + 1 pairs
MANIFEST = "fastq_to_bam.manifest.json"
BWA_INDEX_SUFFIXES = (".bwt", ".pac", ".ann", ".amb", ".sa")
ICLOUD_ROOTS = ("Desktop", "Documents")


class PipelineError(RuntimeError):
    pass


# ── the pair ─────────────────────────────────────────────────────────────────────────────────────────────────────────────
def _open(path: str):
    return gzip.open(path, "rt", encoding="ascii", errors="strict") if str(path).endswith(".gz") else open(path, "rt", encoding="ascii", errors="strict")


def _mate_key(name: str) -> str:
    """The read name without its mate suffix (`/1`, `/2`) and without the comment after the first space."""
    name = name.split(" ", 1)[0]
    return name[:-2] if name.endswith(("/1", "/2")) else name


def read_records(path: str):
    """(name, seq, qual) from a FASTQ, strictly four lines per record. Raises PipelineError on a malformed record."""
    with _open(path) as fh:
        n = 0
        while True:
            head = fh.readline()
            if not head:
                return
            seq, plus, qual = fh.readline(), fh.readline(), fh.readline()
            n += 1
            if not head.startswith("@") or not plus.startswith("+") or not qual:
                raise PipelineError(f"{path}: record {n} is not a four-line FASTQ record")
            seq, qual = seq.rstrip("\n"), qual.rstrip("\n")
            if len(seq) != len(qual):
                raise PipelineError(f"{path}: record {n} has a sequence and a quality string of different length")
            yield head[1:].rstrip("\n"), seq, qual


def validate_pair(r1: str, r2: str, sample: int = VALIDATE_SAMPLE_PAIRS) -> dict:
    """Check the first `sample` pairs: valid records, mates in the same order, one read length. Returns counts only."""
    g1, g2 = read_records(r1), read_records(r2)
    n, lengths = 0, set()
    for n, (a, b) in enumerate(zip(g1, g2), 1):
        if _mate_key(a[0]) != _mate_key(b[0]):
            raise PipelineError(f"the two files are out of step at pair {n}: the read names do not match (are they the R1 and R2 of one sample, undamaged, in the same order?)")
        lengths.add(len(a[1]))
        lengths.add(len(b[1]))
        if n >= sample:
            break
    if n == 0:
        raise PipelineError("no reads found")
    return {"pairs_checked": n, "read_lengths": sorted(lengths)}


def estimate_pairs(r1: str, bytes_per_pair: float = 100.0) -> int:
    """A rough read-pair count from the compressed size of R1 (about 100 bytes per pair at 150 bp); only for planning and progress, never for a check."""
    return int(os.path.getsize(r1) / bytes_per_pair)


# ── the plan ─────────────────────────────────────────────────────────────────────────────────────────────────────────────
def tool_status() -> dict:
    try:
        import pysam  # noqa: F401
        have_pysam = True
    except ImportError:
        have_pysam = False
    return {"bwa": shutil.which("bwa"), "bcftools": shutil.which("bcftools"), "pysam": have_pysam}


def reference_index_missing(ref: Path) -> list[str]:
    return [str(ref) + s for s in BWA_INDEX_SUFFIXES if not Path(str(ref) + s).exists()]


def refuse_synced_folder(out_dir: Path) -> None:
    """A read file is a genome: never write one into a cloud-synced folder (Desktop and Documents sync to iCloud here)."""
    p = out_dir.expanduser().resolve()
    home = Path.home().resolve()
    for part in ICLOUD_ROOTS:
        root = home / part
        if root in p.parents or p == root:
            if not any(seg.endswith(".nosync") for seg in p.parts):
                raise PipelineError(f"{p} is inside {root}, which syncs to the cloud. Use a folder outside it, or one whose name ends in '.nosync'.")


def _ram_gb() -> float:
    """Physical memory in GB on macOS or Linux (sysconf), with a /proc/meminfo fallback; 0 when it cannot be read, which the plan treats as too little."""
    try:
        return os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES") / 2**30
    except (ValueError, OSError, AttributeError):
        try:
            return int(next(l for l in open("/proc/meminfo") if l.startswith("MemTotal")).split()[1]) / 2**20
        except Exception:
            return 0.0


def peak_disk_gib(in_gib: float, chunk_pairs: int) -> float:
    """The disk a run needs at its peak: the sorted chunk BAMs and the merged BAM (about 1.1 times the input) plus three chunks of work files (a chunk's FASTQ, about 2.5 times its gzip, and its SAM;
    each is deleted as soon as its sorted BAM exists)."""
    return in_gib * 1.1 + chunk_pairs * 2 * 150 / 1e9 * 2.5 * 3


def effective_chunk_pairs(chunk_pairs: int, r1_bytes: int, known_pairs: int | None = None) -> int:
    """The pairs one chunk can really hold: the setting, or fewer when the input holds fewer (ledger E-871). The worst case comes from the input itself, not from the setting alone: the exact count when it
    is known, else the size of R1 over MIN_GZ_BYTES_PER_PAIR (`estimate_pairs`' 100 bytes per pair is a typical figure, not a bound: synthetic reads are about 50). An R1 of 750 MB or more is capped by the
    setting, as it always was, so a 30x genome keeps its figure."""
    holds = known_pairs if known_pairs is not None else r1_bytes // MIN_GZ_BYTES_PER_PAIR + 1
    return max(1, min(chunk_pairs, holds))


def _disk_refusal(peak_gib: float, free_gib: float, chunk_pairs: int, in_gib: float) -> str:
    """The disk problem in plain words: what is needed, what is free, how much to free, and, when a smaller chunk would fit, which `--chunk-pairs` to give."""
    text = (f"these reads need about {peak_gib:.0f} GiB of free disk at their peak (the input plus three chunks of {chunk_pairs:,} read pairs) and the folder you chose has {free_gib:.0f} GiB free; "
            f"free about {max(1, round(peak_gib - free_gib))} GiB")
    for smaller in (10_000_000, 5_000_000, 2_000_000, 1_000_000, 500_000, 200_000):
        if smaller < chunk_pairs and peak_disk_gib(in_gib, smaller) <= free_gib:
            return text + f", or lower --chunk-pairs ({smaller:,} would need about {peak_disk_gib(in_gib, smaller):.0f} GiB)"
    return text


def plan(r1: str, r2: str, out_dir: str, ref: Path = DEFAULT_REF, threads: int | None = None, chunk_pairs: int = 25_000_000, free_gb: float | None = None,
         ram_gb: float | None = None, known_pairs: int | None = None) -> dict:
    threads = threads or max(1, (os.cpu_count() or 2) - 1)
    ram_gb = ram_gb if ram_gb is not None else _ram_gb()
    out = Path(out_dir)
    free_gb = free_gb if free_gb is not None else shutil.disk_usage(out if out.exists() else out.parent if out.parent.exists() else Path.home()).free / 2**30
    in_gb = (os.path.getsize(r1) + os.path.getsize(r2)) / 2**30
    pairs = estimate_pairs(r1)
    eff_chunk = effective_chunk_pairs(chunk_pairs, os.path.getsize(r1), known_pairs)
    peak_gb = peak_disk_gib(in_gb, eff_chunk)
    problems = []
    st = tool_status()
    if not st["bwa"]:
        problems.append("`bwa` is not installed (the classic aligner: `brew install bwa` on a Mac, `sudo apt install bwa bcftools` on Debian or Ubuntu). The tool does not install anything.")
    if not st["pysam"]:
        problems.append("`pysam` is not importable (it provides sort, merge, mark-duplicates and index).")
    if not ref.exists():
        problems.append(f"reference FASTA not found: {ref}")
    elif st["bwa"] and (missing := reference_index_missing(ref)):
        problems.append(f"the bwa index of the reference is missing ({len(missing)} files); `run` builds it once (about 1 hour, 5 GB of memory)")
    need_ram = BWA_RAM_GB + threads * SORT_RAM_GB_PER_THREAD
    if ram_gb < need_ram:
        problems.append(f"{ram_gb:.0f} GiB of memory is less than the {need_ram:.0f} GiB this plan needs at {threads} threads; lower --threads")
    if free_gb < peak_gb:
        problems.append(_disk_refusal(peak_gb, free_gb, eff_chunk, in_gb))
    try:
        refuse_synced_folder(out)
    except PipelineError as e:
        problems.append(str(e))
    return {"threads": threads, "chunk_pairs": chunk_pairs, "effective_chunk_pairs": eff_chunk, "estimated_pairs": pairs, "estimated_chunks": max(1, -(-pairs // chunk_pairs)),
            "input_gb": round(in_gb, 1), "peak_disk_gb": round(peak_gb), "free_gb": round(free_gb), "ram_gb": round(ram_gb), "need_ram_gb": round(need_ram, 1), "tools": st,
            "problems": problems, "blocking": [p for p in problems if "index of the reference is missing" not in p]}


# ── chunk bookkeeping (resumable) ────────────────────────────────────────────────────────────────────────────────────────
def load_manifest(out_dir: Path) -> dict:
    p = out_dir / MANIFEST
    return json.loads(p.read_text()) if p.exists() else {"schema": 1, "inputs": {}, "chunks": {}, "stages": {}}


def save_manifest(out_dir: Path, m: dict) -> None:
    tmp = out_dir / (MANIFEST + ".tmp")
    tmp.write_text(json.dumps(m, indent=1, sort_keys=True))
    tmp.replace(out_dir / MANIFEST)


def input_fingerprint(r1: str, r2: str) -> dict:
    """Size and modification time of each input: enough to notice a different or changed file on a resume, cheap on files of 50 GB."""
    return {Path(p).name: {"bytes": os.path.getsize(p), "mtime": int(os.path.getmtime(p))} for p in (r1, r2)}


def check_resume(m: dict, r1: str, r2: str, chunk_pairs: int) -> None:
    fp, old = input_fingerprint(r1, r2), m.get("inputs") or {}
    if old and (old != fp or m.get("chunk_pairs") != chunk_pairs):
        raise PipelineError("this output folder was started from different input files or a different --chunk-pairs; use a new --out-dir (or delete the manifest to start over)")
    m["inputs"], m["chunk_pairs"] = fp, chunk_pairs


def chunk_ranges(total_pairs: int, chunk_pairs: int) -> list[tuple[int, int]]:
    """(first pair, one past the last) of each chunk, covering total_pairs exactly."""
    return [(i, min(i + chunk_pairs, total_pairs)) for i in range(0, total_pairs, chunk_pairs)]


def write_chunk(it1, it2, path1: Path, path2: Path, n: int) -> int:
    """Write up to n pairs from two record iterators into two gzip files; returns the number written (0 at the end of the input)."""
    k = 0
    with gzip.open(path1, "wt", compresslevel=1) as f1, gzip.open(path2, "wt", compresslevel=1) as f2:
        for a, b in zip(it1, it2):
            f1.write(f"@{a[0]}\n{a[1]}\n+\n{a[2]}\n")
            f2.write(f"@{b[0]}\n{b[1]}\n+\n{b[2]}\n")
            k += 1
            if k >= n:
                break
    return k


# ── stages ───────────────────────────────────────────────────────────────────────────────────────────────────────────────
def _run(cmd: list[str], **kw) -> None:
    r = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, **kw)
    if r.returncode != 0:
        raise PipelineError(f"{cmd[0]} failed ({r.returncode}): {r.stderr[-400:]}")


def read_group(sample: str) -> str:
    return f"@RG\\tID:{sample}\\tSM:{sample}\\tPL:ILLUMINA\\tLB:{sample}"


def align_chunk(c1: Path, c2: Path, ref: Path, out_bam: Path, sample: str, threads: int) -> None:
    import pysam
    sam = out_bam.with_suffix(".sam")
    _run(["bwa", "mem", "-t", str(threads), "-K", "100000000", "-Y", "-R", read_group(sample), "-o", str(sam), str(ref), str(c1), str(c2)])
    pysam.sort("-@", str(threads), "-o", str(out_bam), str(sam))
    sam.unlink()


def count_reads(bam: Path) -> int:
    """Primary alignments (each read of a pair counts once): the number a complete alignment of N pairs must reach, 2N."""
    import pysam
    out = pysam.flagstat(str(bam))
    for line in out.splitlines():
        if "primary" in line and "mapped" not in line and "duplicates" not in line:
            return int(line.split()[0])
    raise PipelineError("could not read the primary read count")


def run(r1: str, r2: str, out_dir: str, sample: str = "sample", ref: Path = DEFAULT_REF, threads: int | None = None, chunk_pairs: int = 25_000_000,
        markdup: bool = True, log=print) -> dict:
    import pysam
    out = Path(out_dir)
    p = plan(r1, r2, out_dir, ref, threads, chunk_pairs)
    if p["blocking"]:
        raise PipelineError("; ".join(p["blocking"]))
    out.mkdir(parents=True, exist_ok=True)
    m = load_manifest(out)
    check_resume(m, r1, r2, chunk_pairs)
    save_manifest(out, m)
    v = validate_pair(r1, r2)
    log(f"pair OK: {v['pairs_checked']:,} pairs checked, read length(s) {v['read_lengths']}")
    if not Path(str(ref) + ".fai").exists():
        pysam.faidx(str(ref))
    if reference_index_missing(ref):
        log("building the bwa index (once)")
        _run(["bwa", "index", str(ref)])
    chunks_dir = out / "chunks"
    chunks_dir.mkdir(exist_ok=True)
    it1, it2 = read_records(r1), read_records(r2)
    done_pairs, k = 0, 0
    while True:
        name = f"chunk{k:04d}"
        bam = chunks_dir / f"{name}.bam"
        c1, c2 = chunks_dir / f"{name}.R1.fq.gz", chunks_dir / f"{name}.R2.fq.gz"
        if m["chunks"].get(name, {}).get("done") and bam.exists():       # resume: still have to advance the readers past this chunk
            skipped = m["chunks"][name]["pairs"]
            for _ in range(skipped):
                next(it1, None), next(it2, None)
            done_pairs += skipped
            k += 1
            continue
        t0 = time.time()
        n = write_chunk(it1, it2, c1, c2, chunk_pairs)
        if n == 0:
            for f in (c1, c2):
                f.unlink(missing_ok=True)
            break
        align_chunk(c1, c2, ref, bam, sample, p["threads"])
        got = count_reads(bam)
        if got < 2 * n:
            raise PipelineError(f"{name}: {n:,} pairs went in but only {got:,} primary reads came out; the alignment is incomplete")
        for f in (c1, c2):
            f.unlink()
        m["chunks"][name] = {"done": True, "pairs": n, "seconds": round(time.time() - t0)}
        save_manifest(out, m)
        done_pairs += n
        log(f"{name}: {n:,} pairs aligned in {round(time.time() - t0)} s ({done_pairs:,} so far)")
        k += 1
    final = out / f"{sample}.bam"
    bams = sorted(str(chunks_dir / f"{c}.bam") for c in m["chunks"])
    merged = out / "merged.bam"
    if not m["stages"].get("merged"):
        pysam.merge("-f", "-@", str(p["threads"]), str(merged), *bams)
        m["stages"]["merged"] = True
        save_manifest(out, m)
    if markdup and not m["stages"].get("markdup"):
        nsort, fixed, csort = out / "nsort.bam", out / "fixed.bam", out / "csort.bam"
        pysam.sort("-n", "-@", str(p["threads"]), "-o", str(nsort), str(merged))
        pysam.fixmate("-m", "-@", str(p["threads"]), str(nsort), str(fixed))
        pysam.sort("-@", str(p["threads"]), "-o", str(csort), str(fixed))
        pysam.markdup("-@", str(p["threads"]), str(csort), str(final))
        for f in (nsort, fixed, csort):
            f.unlink(missing_ok=True)
        m["stages"]["markdup"] = True
    elif not markdup:
        shutil.copy(merged, final)
    pysam.index(str(final))
    total = count_reads(final)
    if total < 2 * done_pairs:
        raise PipelineError(f"the final BAM has {total:,} primary reads for {done_pairs:,} pairs: incomplete")
    m["stages"]["final"] = {"bam": str(final), "pairs": done_pairs, "primary_reads": total}
    save_manifest(out, m)
    for b in bams:
        Path(b).unlink(missing_ok=True)
    merged.unlink(missing_ok=True)
    log(f"done: {final} ({total:,} primary reads for {done_pairs:,} pairs). Next: python3 analyze.py YOUR.vcf.gz --bam {final}")
    return m["stages"]["final"]


# ── targeted gene calls ──────────────────────────────────────────────────────────────────────────────────────────────────
def gene_bed(flank: int = 1000, naming: str = "chr") -> list[tuple[str, int, int, str]]:
    """The vendored gene spans (GRCh38, 0-based BED) with a flank, from the gene-detection transcript models, with contigs
    named as the reference names them: "chr" (`chr17`) or "bare" (`17`, the Ensembl FASTA setup installs). It always
    wrote `chr17`, so a gene-span call against a bare-named reference found no region (2026-11-23, lane B, B4)."""
    sys.path.insert(0, str(ROOT))
    from risk.gene_detection.detect import load_model
    genes = json.loads((ROOT / "data" / "gene_detection" / "genes.json").read_text())["genes"]
    out = []
    for g in sorted(genes):
        lo, hi = load_model(g).span_g()
        chrom = str(load_model(g).chrom)
        out.append((chrom if naming == "bare" else f"chr{chrom}", max(0, lo - 1 - flank), hi + flank, g))
    return out


def call_genes(bam: str, out_dir: str, ref: Path = DEFAULT_REF, min_gvcf_depth: int = 5, threads: int = 4) -> Path:
    """`bcftools mpileup | call` over the gene spans only (minutes, not hours), with reference blocks so a clean gene can be told from an unread one."""
    if not shutil.which("bcftools"):
        raise PipelineError("bcftools is not installed")
    out = Path(out_dir)
    refuse_synced_folder(out)
    out.mkdir(parents=True, exist_ok=True)
    bed = out / "genes.bed"
    naming = "chr" if any(n.lower().startswith("chr") for n, _ in contigs(ref)) else "bare"
    bed.write_text("".join(f"{c}\t{a}\t{b}\t{g}\n" for c, a, b, g in gene_bed(naming=naming)))
    vcf = out / "gene_calls.g.vcf.gz"
    mp = subprocess.Popen(["bcftools", "mpileup", "-f", str(ref), "-R", str(bed), "-a", "FORMAT/AD,FORMAT/DP", "-Q", "20", "-q", "20", "-Ou", bam], stdout=subprocess.PIPE)
    cl = subprocess.run(["bcftools", "call", "-m", "--gvcf", str(min_gvcf_depth), "-Oz", "-o", str(vcf), "--threads", str(threads)], stdin=mp.stdout, capture_output=True)
    mp.stdout.close()
    if mp.wait() != 0 or cl.returncode != 0:
        raise PipelineError(f"bcftools failed: {cl.stderr[-300:]!r}")
    # A tabix (.tbi) index, which every reader of the variant file opens; bcftools' default .csi left gene detection,
    # the supplement screen and allergy genetics failing on "index .tbi not found" (2026-11-23, lane B, B4).
    _run(["bcftools", "index", "-f", "-t", str(vcf)])
    return vcf


def contigs(ref: Path) -> list[tuple[str, int]]:
    """Primary contigs of the reference (1-22, X, Y, M, with or without a 'chr' prefix) in the order of the .fai, with their lengths."""
    out = []
    for line in Path(str(ref) + ".fai").read_text().splitlines():
        name, length = line.split("\t")[:2]
        bare = name[3:] if name.lower().startswith("chr") else name
        if bare in {str(i) for i in range(1, 23)} | {"X", "Y", "M", "MT"}:
            out.append((name, int(length)))
    return out


def _call_contig(bam: str, ref: str, name: str, out: Path, min_gvcf_depth: int) -> Path:
    part = out / f"{name}.g.vcf.gz"
    done = out / f"{name}.done"
    if done.exists() and part.exists():
        return part
    mp = subprocess.Popen(["bcftools", "mpileup", "-f", ref, "-r", name, "-a", "FORMAT/AD,FORMAT/DP", "-Q", "20", "-q", "20", "-Ou", bam], stdout=subprocess.PIPE)
    cl = subprocess.run(["bcftools", "call", "-m", "--gvcf", str(min_gvcf_depth), "-Oz", "-o", str(part)], stdin=mp.stdout, capture_output=True)
    mp.stdout.close()
    if mp.wait() != 0 or cl.returncode != 0:
        raise PipelineError(f"bcftools failed on {name}: {cl.stderr[-300:]!r}")
    done.write_text("ok")
    return part


def call_genome(bam: str, out_dir: str, sample: str = "sample", ref: Path = DEFAULT_REF, threads: int | None = None, min_gvcf_depth: int = 5, log=print) -> Path:
    """Whole-genome `bcftools mpileup | call` with reference blocks, one contig per worker, resumable per contig. Hours on a 30x genome (about 3 to 5 on 10 cores); a finished contig is never redone."""
    from concurrent.futures import ThreadPoolExecutor
    if not shutil.which("bcftools"):
        raise PipelineError("bcftools is not installed")
    out = Path(out_dir)
    refuse_synced_folder(out)
    parts_dir = out / "calls"
    parts_dir.mkdir(parents=True, exist_ok=True)
    final = out / f"{sample}.snp-indel.genome.vcf.gz"
    if (out / "calls.done").exists() and final.exists():
        return final
    cs = contigs(ref)
    if not cs:
        raise PipelineError(f"no primary contigs found in {ref}.fai")
    workers = max(1, min(threads or (os.cpu_count() or 2) - 1, 8))        # one bcftools pair per worker, about 1 GB each
    parts = {}
    with ThreadPoolExecutor(max_workers=workers) as ex:
        futs = {ex.submit(_call_contig, bam, str(ref), name, parts_dir, min_gvcf_depth): name for name, _ in cs}
        for fut in futs:
            parts[futs[fut]] = fut.result()
            log(f"called {futs[fut]} ({len(parts)}/{len(cs)})")
    _run(["bcftools", "concat", "-Oz", "-o", str(final)] + [str(parts[n]) for n, _ in cs])
    _run(["bcftools", "index", "-f", "-t", str(final)])          # tabix, as in call_genes
    (out / "calls.done").write_text("ok")
    for n, _ in cs:
        parts[n].unlink(missing_ok=True)
        (parts_dir / f"{n}.done").unlink(missing_ok=True)
    return final


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name in ("preflight", "run"):
        s = sub.add_parser(name)
        s.add_argument("--r1", required=True)
        s.add_argument("--r2", required=True)
        s.add_argument("--out-dir", required=True)
        s.add_argument("--ref", default=str(DEFAULT_REF))
        s.add_argument("--threads", type=int, default=None)
        s.add_argument("--chunk-pairs", type=int, default=25_000_000)
        s.add_argument("--sample", default="sample")
        s.add_argument("--no-markdup", action="store_true")
    c = sub.add_parser("call")
    c.add_argument("--bam", required=True)
    c.add_argument("--out-dir", required=True)
    c.add_argument("--ref", default=str(DEFAULT_REF))
    c.add_argument("--genome", action="store_true", help="call the whole genome (hours) instead of only the vendored gene spans (minutes)")
    c.add_argument("--sample", default="sample")
    c.add_argument("--threads", type=int, default=None)
    a = ap.parse_args(argv)
    try:
        if a.cmd == "preflight":
            v = validate_pair(a.r1, a.r2)
            p = plan(a.r1, a.r2, a.out_dir, Path(a.ref), a.threads, a.chunk_pairs, known_pairs=v["pairs_checked"] if v["pairs_checked"] < VALIDATE_SAMPLE_PAIRS else None)
            print(json.dumps({**p, "pair": v}, indent=1), flush=True)
            for problem in p["blocking"]:                        # for a person and for `core.fastq_input`, which shows these lines and not the end of the JSON
                print(f"refused: {problem}", file=sys.stderr, flush=True)
            return 1 if p["blocking"] else 0
        if a.cmd == "run":
            run(a.r1, a.r2, a.out_dir, a.sample, Path(a.ref), a.threads, a.chunk_pairs, markdup=not a.no_markdup)
            return 0
        print(call_genome(a.bam, a.out_dir, a.sample, Path(a.ref), a.threads) if a.genome else call_genes(a.bam, a.out_dir, Path(a.ref)))
        return 0
    except PipelineError as e:
        print(f"error: {e}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
