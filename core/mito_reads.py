# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Mitochondrial DNA from the reads: variants with their heteroplasmy level, the haplogroup and a contamination check. 2026-11-07.

WHY. A nuclear-genome VCF does not carry mtDNA the way it carries a chromosome: each cell holds hundreds to thousands of mtDNA copies, a variant can sit
at ANY fraction of them (heteroplasmy), and a genotype caller built for two copies reports the wrong thing. mutserve (Weissensteiner et al. 2016 NAR) is
the purpose-built caller; HaploGrep 3 (Schönherr et al. 2023 NAR) names the haplogroup from its calls; Haplocheck (Weissensteiner et al. 2021 Genome Res)
tests whether the sample is a mixture of two mitochondrial genomes, which would make every heteroplasmy call suspect.

HOW. The reads of the mitochondrial contig are copied into a private slice (core/read_slices.py, Ensembl naming: the contig is `MT`, which is the rCRS
of GRCh38), and the three pinned tools run in order through core/external_callers.py. Java 17 is required; a machine without it gets `not_assessed`.
HaploGrep's phylogenetic tree is fetched once at install and checksummed into the marker, so a run never needs the network. mutserve and Haplocheck run with this call's own folder as their
working directory, because both write scratch files there and two runs at once (as in a batch of genomes) must not share it; HaploGrep runs in its own folder, where its trees live, and only reads.

WHAT A RESULT MAY SAY.
  * `level` is the fraction of the sample's mtDNA reads that carry the alternate base at that position, as mutserve measures it, in BLOOD. Blood
    heteroplasmy does not bound the level in muscle, brain or any other tissue, and levels change with age; nothing here may be read as a tissue level.
  * A position mutserve does not list was not called a variant; that is a statement about the reads (depth and the detection floor), not proof of absence
    at one percent or below.
  * A tool that did not run is `not_assessed`, never "no variants".
The haplogroup is a family-line label, not a clinical result.
"""
from __future__ import annotations

import contextlib
import csv
import gzip
import tempfile
from dataclasses import dataclass, field
from pathlib import Path

from core.external_callers import ToolRefused, resolve_tool, run_tool
from core.read_build import build_refusal, contig_length
from core.read_slices import extract_slice, refuse_synced_folder

#: the assemblies this caller's catalog, regions, FASTA and options are written for; an alignment of another build comes back `not_assessed` (RC9, ledger E-712)
BUILDS = ("grch37", "grch38")                  # mutserve brings its own rCRS, so GRCh37 works where the alignment's mitochondrial contig is the rCRS too (b37's MT; not hg19's chrM) (RC9 step 2, E-713)

TOOL_KEYS = ("mutserve", "haplogrep3", "haplocheck")          # the pinned tools this module runs, in order (setup.py inventories each)
MT_LENGTH = 16_569                       # rCRS (NC_012920.1), the mitochondrial contig of GRCh38
MT_CONTIGS = ("MT", "chrM", "M")
DETECTION_FLOOR = 0.01                   # mutserve's minimum heteroplasmy level, kept at its default
HAPLOGROUP_TREE = "phylotree-rcrs@17.3"
MUTSERVE_OUTPUT = "mut.vcf.gz"            # a bare name: mutserve is run in the call's own folder, so everything it writes stays there (see `call_mito`)
MIN_DEPTH_FOR_CALLS = 100                # below this mean depth the 1% floor is meaningless (a single read is 1% at 100x); report "low depth"


@dataclass(frozen=True)
class MtVariant:
    pos: int                             # 1-based, rCRS
    ref: str
    alt: str
    level: float                         # fraction of mtDNA reads carrying `alt` (1.0 = homoplasmic)
    depth: int | None = None
    homoplasmic: bool = False

    @property
    def name(self) -> str:
        return f"m.{self.pos}{self.ref}>{self.alt}"


@dataclass(frozen=True)
class MitoScan:
    status: str                          # "called" | "not_assessed"
    variants: tuple[MtVariant, ...] = ()
    haplogroup: str | None = None
    haplogroup_quality: float | None = None
    contamination: str | None = None     # "NO" | "YES" | "ND" (Haplocheck: not determined)
    contamination_level: str | None = None
    mean_depth: float | None = None
    reason: str = ""
    provenance: dict = field(default_factory=dict)

    @property
    def usable(self) -> bool:
        return self.status == "called"

    @property
    def low_depth(self) -> bool:
        return self.mean_depth is not None and self.mean_depth < MIN_DEPTH_FOR_CALLS


def _open_text(path: Path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def parse_mutserve_vcf(path: Path) -> tuple[MtVariant, ...]:
    """The positions mutserve called: GT (1 = homoplasmic, 0/1 = heteroplasmic), AF (the level), DP (depth)."""
    out = []
    with _open_text(Path(path)) as f:
        for line in f:
            if line.startswith("#"):
                continue
            c = line.rstrip("\n").split("\t")
            if len(c) < 10 or c[6] not in ("PASS", "."):
                continue
            fmt = dict(zip(c[8].split(":"), c[9].split(":"), strict=False))
            try:
                level = float(fmt.get("AF", "nan"))
            except ValueError:
                continue
            if level != level:                                    # NaN: the line carries no level, so it is not a usable call
                continue
            dp = fmt.get("DP")
            out.append(MtVariant(int(c[1]), c[3], c[4], level, int(dp) if dp and dp.isdigit() else None, fmt.get("GT") == "1"))
    return tuple(out)


def parse_haplogrep(path: Path) -> tuple[str | None, float | None]:
    """(haplogroup, quality) of the top-ranked row of HaploGrep's report."""
    with open(path) as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    if not rows:
        return None, None
    r = rows[0]
    q = r.get("Quality", "")
    try:
        return (r.get("Haplogroup") or None), float(q)
    except ValueError:
        return (r.get("Haplogroup") or None), None


def parse_haplocheck(path: Path) -> tuple[str | None, str | None]:
    """(status, level) from Haplocheck's one-row report: YES/NO/ND and the contamination level (or ND)."""
    with open(path) as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    if not rows:
        return None, None
    return rows[0].get("Contamination Status") or None, rows[0].get("Contamination Level") or None


def _why(run) -> str:
    """The line of a Java tool's error output that names the exception (the run's own first such line, which may sit above its kept tail), else the first in the tail,
    else the tail's last 200 characters: a stack trace's tail says nothing about the cause."""
    lines = [ln.strip() for ln in (run.stderr_tail or "").splitlines()]
    named = [ln for ln in lines if ("Exception" in ln or "Error" in ln) and not ln.startswith("at ")]
    return ((getattr(run, "first_error", "") or "") or (named[0] if named else (run.stderr_tail or "")[-200:]))[:300]


def mean_depth(bam: Path) -> float:
    """Aligned bases over the contig length, from the slice itself (a few seconds even at thousands of x)."""
    import pysam
    pysam.set_verbosity(0)
    total = 0
    with pysam.AlignmentFile(str(bam), "rb") as f:
        for r in f.fetch(until_eof=True):
            if not (r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate):
                total += r.query_alignment_length or 0
    return total / MT_LENGTH


def call_mito(bam: str, work_dir: Path, *, tools_root: Path | None = None, reference: str | None = None, threads: int = 2,
              timeout: float = 1800.0, slice_workers: int = 1) -> MitoScan:
    """Run mutserve, HaploGrep 3 and Haplocheck on the mitochondrial reads of `bam` (a local BAM/CRAM, or a public CRAM URL with `reference`)."""
    _wrong = build_refusal(bam, BUILDS, reference=reference)
    if _wrong:
        return MitoScan("not_assessed", reason=_wrong)
    _mt = contig_length(bam, MT_CONTIGS, reference)
    if _mt is not None and _mt != MT_LENGTH:
        return MitoScan("not_assessed", reason=f"the alignment's mitochondrial contig is {_mt} bases, not the rCRS's {MT_LENGTH} (hg19's chrM is an older sequence); mutserve needs the rCRS")
    try:
        mut = resolve_tool("mutserve", tools_root=tools_root)
        hg3 = resolve_tool("haplogrep3", tools_root=tools_root)
        hck = resolve_tool("haplocheck", tools_root=tools_root)
    except ToolRefused as e:
        return MitoScan("not_assessed", reason=str(e))
    work_dir = Path(work_dir)
    refuse_synced_folder(work_dir)
    work_dir.mkdir(parents=True, exist_ok=True)
    prov = {"mutserve": mut.tag, "haplogrep3": hg3.tag, "haplocheck": hck.tag, "tree": HAPLOGROUP_TREE}
    with tempfile.TemporaryDirectory(dir=work_dir, prefix="mito-") as tmp:
        t = Path(tmp)
        out = t / "out"
        out.mkdir()
        try:
            n = extract_slice(bam, [(c, 0, MT_LENGTH) for c in MT_CONTIGS], t / "mt.bam", naming="ensembl", reference=reference,
                              workers=slice_workers)
        except Exception as e:                                   # a slice that cannot be read is "not assessed", never "no variants"
            return MitoScan("not_assessed", reason=f"could not read the mitochondrial reads: {type(e).__name__}", provenance=prov)
        if not n.get("reads"):
            return MitoScan("not_assessed", reason="the alignment holds no mitochondrial reads", provenance=prov)
        depth = mean_depth(t / "mt.bam")
        jtmp = t / "jtmp"
        jtmp.mkdir()
        jopt = f"-Djava.io.tmpdir={jtmp}"                         # Java's own scratch files: one folder per call, so parallel runs never meet
        # THE OUTPUT IS A BARE FILE NAME, in this call's own folder (cwd). mutserve names its temp file and its text table from the output path cut at the FIRST dot of the whole path, so
        # an absolute path through any dotted folder (`~/work.d/...`) gave `~/work.txt.tmp.0` and `~/work.txt`: one name shared by every call, so scans that started
        # together overwrote each other's temp file and all but one failed (D24, 2026-11-24), and a table of the sample's mitochondrial variants was left in the parent folder. A bare
        # name keeps every file the tool writes inside `out`, whatever the path above it.
        run = run_tool(mut, ["java", jopt, "-jar", mut.path("mutserve.jar"), "call", "--reference", mut.path("rCRS.fasta"),
                             "--output", MUTSERVE_OUTPUT, "--no-ansi", "--level", str(DETECTION_FLOOR),
                             "--threads", str(threads), str(t / "mt.bam")], timeout=timeout, java=True, cwd=str(out))
        if not run.usable:
            return MitoScan("not_assessed", mean_depth=depth, reason=f"mutserve {run.status.value}: {_why(run)}", provenance=prov)
        try:
            variants = parse_mutserve_vcf(out / MUTSERVE_OUTPUT)
        except (OSError, ValueError) as e:
            return MitoScan("not_assessed", mean_depth=depth, reason=f"unreadable mutserve output: {e}", provenance=prov)
        hap = qual = status = level = None
        r2 = run_tool(hg3, ["java", jopt, "-jar", hg3.path("haplogrep3.jar"), "classify", "--tree", HAPLOGROUP_TREE,
                            "--in", str(out / "mut.vcf.gz"), "--out", str(out / "hg3.txt"), "--extend-report"], timeout=timeout, java=True)
        if r2.usable:
            with contextlib.suppress(OSError, ValueError):
                hap, qual = parse_haplogrep(out / "hg3.txt")
        r3 = run_tool(hck, ["java", jopt, "-jar", hck.path("haplocheck.jar"), "--out", str(out / "hc"), str(out / "mut.vcf.gz")],
                      timeout=timeout, java=True, cwd=str(out))
        if r3.usable:
            with contextlib.suppress(OSError, ValueError):
                status, level = parse_haplocheck(out / "hc")
    return MitoScan("called", variants, haplogroup=hap, haplogroup_quality=qual, contamination=status, contamination_level=level,
                    mean_depth=round(depth, 1), provenance=prov)
