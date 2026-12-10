# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Let the analysis start from raw paired reads: `analyze.py SAMPLE.1.fq.gz --bloodwork labs.json` aligns, calls variants, then runs the normal pipeline on the result.

What happens, in order (each stage resumable; the work is done by tools/fastq_to_bam.py in a subprocess, so this production module writes nothing itself):
  1. the second file of the pair is found (`.1.`/`.2.`, `_R1`/`_R2`, `_1`/`_2`) or taken from --fastq-r2, and the pair is validated;
  2. the plan is checked (tools, memory, disk, an output folder that does not sync to the cloud) and refused with the reasons if it cannot run;
  3. reads are aligned to GRCh38 in chunks, merged, duplicate-marked and indexed -> SAMPLE.bam;
  4. variants are called over the whole genome with reference blocks (hours; `--genes-only` calls only the screened gene spans, minutes, and the report says it is gene-level only);
  5. the provider's `<prefix>.cnv.vcf.gz` / `.sv.vcf.gz` next to the FASTQ files are found and passed on;
  6. the command line is rewritten as if the user had run the pipeline on the variant file with --bam: the bloodwork file, age, sex and every other option are untouched, so bloodwork
     is compared with the genome exactly as it is for a VCF run.
The work folder defaults to `~/fastq-work.nosync/<sample>`. Nothing is installed and no read leaves the machine.

AN ALIGNMENT ALONE (2026-11-23, lane B, B4; the project's ask of 2026-10-20): `prepare_from_bam` starts at step 4 for a person who
has a BAM or CRAM and no variant file. It checks the index and that the alignment's contigs are named as the reference's, then
runs the same call stage and the same rewrite. In both paths the variant file is called from the alignment that is then
attached, so `args.calls_from_reads` is set and the sample-identity check says it cannot show whose genome this is
(pipeline/stages/reads.py). The entry point that dispatches an alignment here is `analyze.py`'s, beside the FASTQ one.
"""
from __future__ import annotations

import re
import json
import subprocess
import sys
from pathlib import Path

from core.paths import home

ROOT = Path(__file__).resolve().parents[1]
# Under GENOMELENS_HOME (core/paths.py), this checkout unless set; resolved as before.
DEFAULT_REF = home().resolve() / "reference" / "genome" / "GRCh38.fa"


class FastqInputError(RuntimeError):
    pass

FASTQ_SUFFIX = re.compile(r"\.(fq|fastq)(\.gz)?$", re.I)
ALIGNMENT_SUFFIX = re.compile(r"\.(bam|cram)$", re.I)
_PRIMARY = {str(i) for i in range(1, 23)} | {"X", "Y"}
_MATE_PATTERNS = ((r"\.1\.(fq|fastq)", r".2.\1"), (r"_R1(_|\.)", r"_R2\1"), (r"_1\.(fq|fastq)", r"_2.\1"), (r"\.R1\.", ".R2."), (r"_R1_", "_R2_"))


def is_fastq(path: str | None) -> bool:
    return bool(path) and bool(FASTQ_SUFFIX.search(str(path)))


def is_alignment(path: str | None) -> bool:
    """A BAM or CRAM file name."""
    return bool(path) and bool(ALIGNMENT_SUFFIX.search(str(path)))


def alignment_index(path: str) -> str | None:
    """The index beside an alignment (`.bai`, `.csi`, `.crai`, or `X.bai` for `X.bam`), or None."""
    for cand in (path + ".bai", path + ".csi", path + ".crai", ALIGNMENT_SUFFIX.sub(".bai", path)):
        if cand != path and Path(cand).exists():
            return cand
    return None


def naming_mismatch(alignment_contigs: list[str], reference_contigs: list[str]) -> str:
    """Why the alignment cannot be called against this reference, by contig naming: \"\" when the primary chromosomes are
    named alike (`1` against `1`, or `chr1` against `chr1`). Calling needs the FASTA the reads were aligned to, so a
    `chr1` alignment against a `1` reference is refused here, before hours of calling find nothing."""
    from core.variant_norm import bare_chrom
    prim_a = [c for c in alignment_contigs if bare_chrom(c) in _PRIMARY]
    prim_r = [c for c in reference_contigs if bare_chrom(c) in _PRIMARY]
    if not prim_a:
        return "the alignment names no primary chromosome (1-22, X, Y)"
    if prim_r and not set(prim_a) & set(prim_r):
        return (f"the alignment names its chromosomes like {prim_a[0]!r} and the reference like {prim_r[0]!r}; give "
                "--reference the FASTA the reads were aligned to")
    return ""


def _alignment_contigs(path: str, reference: str) -> list[str]:
    import pysam
    with pysam.AlignmentFile(path, reference_filename=reference) as fh:
        return list(fh.references)


def _reference_contigs(ref: Path) -> list[str]:
    fai = Path(str(ref) + ".fai")
    return [line.split("\t", 1)[0] for line in fai.read_text().splitlines() if line] if fai.exists() else []


def mate_of(r1: str) -> str | None:
    """The R2 file that belongs to an R1 path, by the common naming conventions; None when none exists."""
    for pat, rep in _MATE_PATTERNS:
        cand = re.sub(pat, rep, r1, count=1)
        if cand != r1 and Path(cand).exists():
            return cand
    return None


def sample_name(r1: str) -> str:
    n = FASTQ_SUFFIX.sub("", Path(r1).name)
    n = re.sub(r"[._-]?(R?1)$", "", n)
    return re.sub(r"[^A-Za-z0-9_.-]", "_", n).strip("._-") or "sample"


def provider_prefix_path(r1: str) -> str:
    """A path from which core.sv_calls.sibling_paths derives the provider's prefix (`PREFIX.snp-indel.genome.vcf.gz` beside the FASTQ files)."""
    n = FASTQ_SUFFIX.sub("", str(r1))
    n = re.sub(r"[._-]?(R?1)$", "", n)
    return n + ".snp-indel.genome.vcf.gz"


def _why_the_tool_stopped(lines: list[str], command: str) -> str:
    """What to tell a person when the tool exits non-zero: the plain-words `refused: ...` lines its preflight prints (ledger E-871; the end of its JSON says nothing about why), else the last six lines it printed."""
    refusals = [ln.strip()[len("refused: "):] for ln in lines if ln.startswith("refused: ")]
    return "; ".join(refusals) or "".join(lines[-6:]).strip() or f"tools.fastq_to_bam {command} failed"


def _tool(*cmd: str, log=print, capture: bool = False) -> str:
    """Run `python3 -m tools.fastq_to_bam ...` from the repository root; its lines go to the log as they come (a stage takes hours)."""
    proc = subprocess.Popen([sys.executable, "-m", "tools.fastq_to_bam", *cmd], cwd=str(ROOT), stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    lines = []
    for line in proc.stdout:
        lines.append(line)
        if not capture:
            log("  " + line.rstrip())
    if proc.wait() != 0:
        raise FastqInputError(_why_the_tool_stopped(lines, cmd[0]))
    return "".join(lines)


def prepare(args, log=print):
    """Rewrite `args` so the pipeline runs on the variant file and BAM made from the reads. Returns args; raises FastqInputError with the reasons when the plan cannot run."""
    r1 = args.dna_file
    r2 = getattr(args, "fastq_r2", None) or mate_of(r1)
    if not r2 or not Path(r2).exists():
        raise FastqInputError(f"found {r1} but not its R2 mate; give it with --fastq-r2")
    sample = getattr(args, "sample_name", None) or sample_name(r1)
    work = Path(getattr(args, "work_dir", None) or Path.home() / "fastq-work.nosync" / sample)
    ref = Path(getattr(args, "reference", None) or DEFAULT_REF)
    common = ["--r1", r1, "--r2", r2, "--out-dir", str(work), "--ref", str(ref), "--sample", sample] + (["--threads", str(args.threads)] if getattr(args, "threads", None) else [])
    try:
        plan = json.loads(_tool("preflight", *common, log=log, capture=True))
    except (json.JSONDecodeError, FastqInputError) as e:
        raise FastqInputError(f"cannot start from FASTQ: {e}")
    log(f"FASTQ input: {Path(r1).name} + {Path(r2).name}; about {plan['estimated_pairs']:,} pairs; work folder {work}")
    _tool("run", *common, log=log)
    return _call_and_rewrite(args, str(work / f"{sample}.bam"), work, ref, sample, provider_prefix_path(r1), log)


def alignment_prefix_path(bam: str) -> str:
    """A path from which core.sv_calls.sibling_paths derives the provider's prefix for files beside an alignment (`X.cnv.vcf.gz`
    beside `X.bam`)."""
    return ALIGNMENT_SUFFIX.sub("", str(bam)) + ".snp-indel.genome.vcf.gz"


def alignment_sample_name(bam: str) -> str:
    """The sample name from an alignment's file name, made safe for a folder and a read group. Not `sample_name`, which strips
    an R1 marker and so would turn HG001 into HG00."""
    return re.sub(r"[^A-Za-z0-9_.-]", "_", ALIGNMENT_SUFFIX.sub("", Path(bam).name)).strip("._-") or "sample"


def prepare_from_bam(args, log=print):
    """Rewrite `args` so the pipeline runs on variants called from an alignment the person already has, with that alignment
    attached (steps 4 to 6 of the FASTQ path). Returns args; raises FastqInputError with the reason when it cannot run: no
    index, no indexed reference, or contigs named unlike the reference's."""
    bam = str(args.dna_file)
    if not Path(bam).exists():
        raise FastqInputError(f"{bam} does not exist")
    if alignment_index(bam) is None:
        raise FastqInputError(f"{Path(bam).name} has no index (.bai, .csi or .crai) beside it; index it first "
                              f"(samtools index {Path(bam).name})")
    ref = Path(getattr(args, "reference", None) or DEFAULT_REF)
    if not Path(str(ref) + ".fai").exists():
        raise FastqInputError(f"the reference {ref} has no .fai index; give --reference the indexed FASTA the reads were "
                              f"aligned to")
    try:
        why = naming_mismatch(_alignment_contigs(bam, str(ref)), _reference_contigs(ref))
    except (OSError, ValueError) as e:
        raise FastqInputError(f"cannot read {Path(bam).name}: {e}") from e
    if why:
        raise FastqInputError(f"cannot call variants from {Path(bam).name}: {why}")
    sample = getattr(args, "sample_name", None) or alignment_sample_name(bam)
    work = Path(getattr(args, "work_dir", None) or Path.home() / "fastq-work.nosync" / sample)
    log(f"Alignment input: {Path(bam).name}, with no variant file; variants are called from it in {work}")
    return _call_and_rewrite(args, bam, work, ref, sample, alignment_prefix_path(bam), log)

def _call_and_rewrite(args, bam: str, work: Path, ref: Path, sample: str, prefix_path: str, log=print):
    """Steps 4 to 6, shared by the FASTQ path and the alignment-only path: call variants from `bam`, find the
    provider's copy-number, structural and SMN files beside `prefix_path`, and rewrite `args` to run on the calls
    with the alignment attached."""
    from core.sv_calls import sibling_paths
    call = ["call", "--bam", bam, "--out-dir", str(work), "--ref", str(ref), "--sample", sample] + (["--threads", str(args.threads)] if getattr(args, "threads", None) else [])
    if getattr(args, "genes_only", False):
        _tool(*call, log=log)
        vcf = str(work / "gene_calls.g.vcf.gz")
        log("variants called over the screened gene spans only: genome-wide modules (polygenic scores, most wellness panels) have nothing to read in this run")
    else:
        _tool(*call, "--genome", log=log)
        vcf = str(work / f"{sample}.snp-indel.genome.vcf.gz")
    sib = sibling_paths(prefix_path)
    args.dna_file, args.bam = vcf, bam
    args.calls_from_reads = True          # the variant file is called from the alignment attached below
    if not getattr(args, "cnv_vcf", None) and sib.get("cnv"):
        args.cnv_vcf = sib["cnv"]
    if not getattr(args, "sv_vcf", None) and sib.get("sv"):
        args.sv_vcf = sib["sv"]
    if not getattr(args, "smn_calls", None):
        from core.smn_calls import smn_sibling_path
        args.smn_calls = smn_sibling_path(prefix_path)
    if getattr(args, "assay_scope", "UNKNOWN") in (None, "UNKNOWN"):
        args.assay_scope = "WGS"
    log(f"continuing the analysis on {Path(vcf).name} with --bam {Path(bam).name}" + (f", CNV {Path(args.cnv_vcf).name}" if getattr(args, "cnv_vcf", None) else "")
        + (f", SV {Path(args.sv_vcf).name}" if getattr(args, "sv_vcf", None) else "") + (f", bloodwork {Path(args.bloodwork).name}" if getattr(args, "bloodwork", None) else ""))
    return args
