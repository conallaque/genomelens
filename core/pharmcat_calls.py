# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""PharmCAT as a second opinion on the drug-gene calls: run the pinned tool on a GRCh38 VCF and compare its call with GenomeLens's, gene by gene. 2026-12-04.

WHAT THIS IS. The author approved (12-04, "Yes, both") running PharmCAT v3.4.0 (MPL-2.0, PharmGKB and Stanford) on each genome whose input it can read, and showing
a table in the report: the GenomeLens call, the PharmCAT call and whether they agree. It is DISPLAY ONLY. Nothing here is read by pgx/, by a drug recommendation, by a
dosing text or by the economics; a disagreement is a flag that shows both calls and never replaces either (project rule 12-02: drug recommendations stay as they are).

WHEN IT RUNS. In this order, so the answer is the same on every machine:
  1. the input must be a VCF on GRCh38 (PharmCAT's allele definitions are on GRCh38; a chip file or a GRCh37 VCF is "not run", and why);
  2. PharmCAT must be installed at its pin (core/external_callers.py::resolve_tool) and a Java 17 runtime found (java_home());
  3. its positions file and the GRCh38 reference FASTA must be on disk: PharmCAT's preprocessor DOWNLOADS either one when it is not handed it, so a missing one stops
     the run here and nothing reaches the network.
A run that cannot start, fails or times out is "not run" with its reason, and the analysis goes on: a tool that did not run has said nothing about the genome.

HOW. bcftools (at its registry pin) keeps the records inside PharmCAT's own regions (`pharmcat_regions.bed`, streamed, so the VCF needs no index); a gVCF loses its
reference blocks (records whose genotype carries no alternate allele), as PharmCAT's preprocessor does not read gVCFs. PharmCAT's preprocessor then normalizes the slice
against the reference, with `--absent-to-ref`: a PGx position the VCF does not list is read as the reference allele. That is how a variant-only or gVCF file is prepared
for PharmCAT, and it is a reading, not an observation, so the report says so beside the table. The matcher, phenotyper and reporter (`pharmcat.jar -reporterJson`)
write `<name>.report.json`; only its gene calls are kept, never its drug section.

WHAT A COMPARISON MAY SAY. Three flags and no others:
  AGREES       both tools name the same phenotype class (or, for VKORC1, the same number of rs9923231 variant copies);
  DISAGREES    both made a call and the classes differ;
  NOT_COMPARED one side made no call, or the calls cannot be put on one scale; the reason is printed.
A PharmCAT phenotype string not in `PHENOTYPE_CODE` is NOT_COMPARED, never guessed. Known PharmCAT behavior is labeled, not flagged (Lane E's runs, 12-04): it does not call
CYP2D6 from a VCF without an outside call, it does not type HLA from a VCF, it names the CYP2C19 reference allele *38 (PharmVar and GeT-RM say *1), it labels a DPYD
allele with none of its listed variants "Reference", and it reports VKORC1 as the rs9923231 genotype rather than a sensitivity.
"""
from __future__ import annotations

import gzip
import json
import shutil
import sys
import tempfile
from dataclasses import dataclass, field
from pathlib import Path

TOOL_KEY = "pharmcat"
TIMEOUT_S = 1800.0

RAN, NOT_RUN, FAILED = "ran", "not_run", "failed"
AGREES, DISAGREES, NOT_COMPARED = "agrees", "disagrees", "not_compared"

#: The sentence the brief fixes for a machine without the tool or the runtime.
NOT_INSTALLED = "not run: PharmCAT/Java 17 not installed"

#: Where the method is published (Sangkuhl et al. 2020, Clin Pharmacol Ther 107:203-210) and where the tool comes from.
CITATION = "Sangkuhl K, et al. Pharmacogenomics Clinical Annotation Tool (PharmCAT). Clin Pharmacol Ther. 2020;107(1):203-210. PMID 31306493"
CITATION_URL = "https://pharmcat.org/"

#: PharmCAT's phenotype words -> one class shared with GenomeLens's phenotype codes. An allowlist: a word not here is not compared.
PHENOTYPE_CODE: dict[str, str] = {
    "Poor Metabolizer": "PM", "Intermediate Metabolizer": "IM", "Normal Metabolizer": "NM",
    "Rapid Metabolizer": "RM", "Ultrarapid Metabolizer": "UM",
    "Poor Function": "PM", "Decreased Function": "IM", "Normal Function": "NM", "Increased Function": "IF",
    # G6PD (PharmCAT and pgx/drug_phenotypes.py use the same CPIC words)
    "Normal": "G6PD-N", "Deficient": "G6PD-D", "Deficient with CNSHA": "G6PD-C", "Variable": "G6PD-V",
    # NAT2
    "Rapid Acetylator": "NAT2-R", "Intermediate Acetylator": "NAT2-I", "Slow Acetylator": "NAT2-S",
}

#: GenomeLens gene name -> PharmCAT gene name, where they differ.
GL_TO_PHARMCAT = {"HLA-B*57:01": "HLA-B"}

#: Labeled behavior: a PharmCAT gene whose missing call is the tool's known limit on a VCF, not a finding.
NO_CALL_REASON = {
    "CYP2D6": "PharmCAT does not call CYP2D6 from a VCF (it needs an outside call such as a read-based caller's); not compared",
    "HLA-A": "PharmCAT does not type HLA from a VCF; not compared",
    "HLA-B": "PharmCAT does not type HLA from a VCF; not compared",
}

#: Notes printed under a PharmCAT call whose naming differs from the names GenomeLens and PharmVar use.
_STAR38 = "PharmCAT 3.4 names the CYP2C19 reference allele *38; PharmVar and GeT-RM call it *1."
_DPYD_REF = "PharmCAT calls a DPYD copy with none of its listed variants \"Reference\"."
_VKORC1 = "PharmCAT reports VKORC1 as the rs9923231 genotype (minus-strand letters); compared by the number of variant copies."


@dataclass(frozen=True)
class PharmcatRun:
    status: str                                   # RAN | NOT_RUN | FAILED
    reason: str = ""                              # why it did not run or failed; "" when it ran
    genes: dict = field(default_factory=dict)     # PharmCAT gene -> {"diplotypes": [{"label", "phenotypes", "activity"}], "phased": bool}
    pharmcat_version: str = ""
    data_version: str = ""
    absent_to_ref: bool = False
    gvcf: bool = False
    provenance: dict = field(default_factory=dict)
    lift: dict | None = None                      # GRCh37 input: core/pharmcat_lift37.py::LiftResult.summary(); None for a GRCh38 file

    @property
    def usable(self) -> bool:
        return self.status == RAN and bool(self.genes)

    def as_dict(self) -> dict:
        return {"status": self.status, "reason": self.reason, "genes": self.genes, "pharmcat_version": self.pharmcat_version,
                "data_version": self.data_version, "absent_to_ref": self.absent_to_ref, "gvcf": self.gvcf, "provenance": self.provenance,
                "lift": self.lift}


def is_grch38(build: str | None) -> bool:
    return str(build or "").strip().lower() in {"grch38", "hg38", "b38", "build38", "38"}


def is_grch37(build: str | None) -> bool:
    return str(build or "").strip().lower() in {"grch37", "hg19", "b37", "build37", "37"}


def _contig_style(path: Path) -> str:
    """"chr" when the file names its chromosomes chr1.., "" when it names them 1.. (read from its header's contig lines, else its first record)."""
    opener = gzip.open if str(path).lower().endswith((".gz", ".bgz")) else open
    with opener(path, "rt", errors="ignore") as f:
        for line in f:
            if line.startswith("##contig=<ID="):
                return "chr" if line[13:].lower().startswith("chr") else ""
            if not line.startswith("#"):
                return "chr" if line.lower().startswith("chr") else ""
    return ""


def _is_gvcf(path: Path) -> bool:
    """A gVCF names a symbolic non-reference allele (<NON_REF> or <*>) in its header or first records."""
    opener = gzip.open if str(path).lower().endswith((".gz", ".bgz")) else open
    try:
        with opener(path, "rt", errors="ignore") as f:
            for i, line in enumerate(f):
                if "<NON_REF>" in line or "\t<*>" in line or ",<*>" in line or "ID=*," in line:
                    return True
                if not line.startswith("#") and i > 2000:
                    break
    except OSError:
        return False
    return False


def chr_named_reference(reference: Path, folder: Path) -> Path:
    """The reference as PharmCAT reads it, with `chr`-prefixed contig names.

    The program's GRCh38 FASTA names its contigs 1..22, X, Y, MT; PharmCAT's positions and its preprocessor name them chr1..chr22, chrX, chrY, chrM. A FASTA is
    read through its .fai index (name, length, byte offset), so a symlink to the same file beside an index whose names are prefixed is the same sequence under
    the other names: nothing is copied and the shared reference is never written. A reference already named with `chr` is returned as it is."""
    fai = Path(f"{reference}.fai").read_text().splitlines()
    if not fai or fai[0].split("\t")[0].startswith("chr"):
        return reference
    folder.mkdir(parents=True, exist_ok=True)
    link = folder / "ref_chr.fa"
    if not link.exists():
        link.symlink_to(Path(reference).resolve())
    rows = []
    for line in fai:
        name, rest = line.split("\t", 1)
        rows.append(f"{'chrM' if name in ('MT', 'M') else 'chr' + name}\t{rest}")
    Path(f"{link}.fai").write_text("\n".join(rows) + "\n")
    return link


def parse_report(report: dict) -> dict:
    """PharmCAT's report.json -> gene -> its source diplotypes (label, phenotypes, activity score) and phase. The drug section is never read."""
    out = {}
    for gene, e in (report.get("genes") or {}).items():
        if not isinstance(e, dict):
            continue
        dips = [{"label": d.get("label") or "", "phenotypes": list(d.get("phenotypes") or []),
                 "activity": d.get("activityScore")} for d in (e.get("sourceDiplotypes") or [])]
        out[gene] = {"diplotypes": dips, "phased": bool(e.get("phased"))}
    return out


def _slice_grch38(bcf, run_tool, vcf: Path, t: Path, sliced: Path, regions: Path, indexed: bool, gvcf: bool, timeout: float):
    """A GRCh38 file: its records in PharmCAT's regions, bgzipped and indexed at `sliced`; a gVCF loses its reference blocks. Returns the last step's run."""
    where = ["-R", str(regions), "--regions-overlap", "1"] if indexed else ["-T", str(regions)]     # -T streams, so an unindexed VCF works
    raw = t / "slice.raw.vcf.gz" if gvcf else sliced
    step = run_tool(bcf, [bcf.path("bcftools"), "view", *where, "-Oz", "-o", str(raw), str(vcf)], timeout=timeout, cwd=str(t))
    if step.usable and gvcf:                 # keep the records with an alternate genotype, then trim the symbolic allele (two steps, as Lane E's benchmark does)
        alt = t / "slice.alt.vcf.gz"
        step = run_tool(bcf, [bcf.path("bcftools"), "view", "-i", 'GT="alt"', "-Oz", "-o", str(alt), str(raw)], timeout=timeout, cwd=str(t))
        if step.usable:
            step = run_tool(bcf, [bcf.path("bcftools"), "view", "-a", "-Oz", "-o", str(sliced), str(alt)], timeout=timeout, cwd=str(t))
    if step.usable:
        step = run_tool(bcf, [bcf.path("bcftools"), "index", "-t", "-f", str(sliced)], timeout=timeout, cwd=str(t))
    return step


def _slice_lifted(bcf, run_tool, vcf: Path, t: Path, sliced: Path, indexed: bool, gvcf: bool, timeout: float):
    """A GRCh37 file: its records at PharmCAT's positions on GRCh37, written as GRCh38 (core/pharmcat_lift37.py), bgzipped and indexed at `sliced`.
    Returns (the last step's run, the lift's summary or None)."""
    from core import pharmcat_lift37 as L37
    rows = L37.load_table()
    reg = t / "regions37.tsv"
    reg.write_text(L37.regions_text(rows, _contig_style(vcf)))
    raw = t / "slice37.vcf"
    where = ["-R", str(reg), "--regions-overlap", "1"] if indexed else ["-T", str(reg), "--targets-overlap", "1"]
    step = run_tool(bcf, [bcf.path("bcftools"), "view", *where, "-Ov", "-o", str(raw), str(vcf)], timeout=timeout, cwd=str(t))
    if not step.usable:
        return step, None
    lifted = L37.lift_genotypes(rows, raw.read_text(), gvcf=gvcf)
    plain = t / "lifted38.vcf"
    plain.write_text(lifted.vcf_text)
    step = run_tool(bcf, [bcf.path("bcftools"), "view", "-Oz", "-o", str(sliced), str(plain)], timeout=timeout, cwd=str(t))
    if step.usable:
        step = run_tool(bcf, [bcf.path("bcftools"), "index", "-t", "-f", str(sliced)], timeout=timeout, cwd=str(t))
    return step, lifted.summary()


def run_pharmcat(vcf: str, build: str | None, work_dir: Path, *, reference: str | None = None, tools_root: Path | None = None,
                 timeout: float = TIMEOUT_S) -> PharmcatRun:
    """Run pinned PharmCAT on the PGx regions of `vcf`; every way it cannot run comes back as NOT_RUN or FAILED with a reason, never an exception."""
    from core import genome_input
    if not genome_input.looks_like_vcf(vcf):
        return PharmcatRun(NOT_RUN, "not run: PharmCAT reads a VCF, and this input is not one")
    lifting = is_grch37(build)
    if not is_grch38(build) and not lifting:
        return PharmcatRun(NOT_RUN, f"not run: PharmCAT reads GRCh38, and this input is {build or 'of unknown build'}")
    from core import pharmcat_lift37 as L37
    if lifting and not L37.table_available():          # the gate: a commercial build leaves the table out (core/data_licence.py, grch37_pharmcat_lift)
        return PharmcatRun(NOT_RUN, "not run: PharmCAT reads GRCh38, and the lift of its positions from GRCh37 is not in this build")
    from core.external_callers import (
        CallerStatus,
        ToolRefused,
        java_home,
        resolve_system_tool,
        resolve_tool,
        run_tool,
    )
    try:
        # allow_copyleft, with the reason the module requires: the author approved PharmCAT (MPL-2.0) on 12-04; it runs unmodified as a separate
        # process on the person's machine and is not distributed with the program, so the file-level copyleft is not triggered.
        tool = resolve_tool(TOOL_KEY, tools_root=tools_root, allow_copyleft=True)
    except ToolRefused:
        return PharmcatRun(NOT_RUN, NOT_INSTALLED)
    if java_home() is None:
        return PharmcatRun(NOT_RUN, NOT_INSTALLED)
    positions, regions = Path(tool.path("pharmcat_positions.vcf.bgz")), Path(tool.path("pharmcat_regions.bed"))
    if not positions.is_file() or not regions.is_file():
        return PharmcatRun(NOT_RUN, "not run: PharmCAT's positions file is missing from its install (it would be downloaded); reinstall it")
    if reference is None:
        from core.paths import reference_dir
        reference = str(reference_dir() / "genome" / "GRCh38.fa")
    if not Path(reference).is_file() or not Path(f"{reference}.fai").is_file():
        return PharmcatRun(NOT_RUN, "not run: the GRCh38 reference FASTA and its index are not on disk (PharmCAT's preprocessor would download one)")
    try:
        # bcftools 1.24's Homebrew build links GSL, so it is recorded as copyleft; it runs as a separate process, as for every other input (core/caller_licensing.py)
        bcf = resolve_system_tool("bcftools", allow_copyleft=True)
    except ToolRefused as e:
        return PharmcatRun(NOT_RUN, f"not run: {e}")
    bgzip = shutil.which("bgzip", path=f"{bcf.root}:/opt/homebrew/bin:/usr/local/bin:/usr/bin")       # htslib's, installed with bcftools
    if bgzip is None:
        return PharmcatRun(NOT_RUN, "not run: bgzip (htslib) is not installed")
    gvcf = _is_gvcf(Path(vcf))
    work_dir = Path(work_dir)
    from core.read_slices import SliceError, refuse_synced_folder
    try:
        refuse_synced_folder(work_dir)            # the slice of the genome never sits in a folder that syncs to the cloud
    except SliceError:
        return PharmcatRun(NOT_RUN, "not run: the working folder syncs to the cloud; the genome's PGx slice is never written there")
    work_dir.mkdir(parents=True, exist_ok=True)
    prov = {"tool": tool.name, "tag": tool.tag}
    lift = None
    with tempfile.TemporaryDirectory(dir=work_dir) as td:
        t = Path(td)
        sliced = t / "slice.vcf.gz"
        indexed = any(Path(f"{vcf}{x}").is_file() for x in (".tbi", ".csi"))
        if lifting:
            step, lift = _slice_lifted(bcf, run_tool, Path(vcf), t, sliced, indexed, gvcf, timeout)
        else:
            step = _slice_grch38(bcf, run_tool, Path(vcf), t, sliced, regions, indexed, gvcf, timeout)
        if not step.usable:
            what = "PharmCAT's positions could not be read from the GRCh37 file" if lifting else "the PGx regions could not be read from the VCF"
            return PharmcatRun(FAILED, f"failed: {what} (bcftools {step.status.value})", provenance=prov)
        shim = t / "shim" / "colorama"           # the preprocessor imports colorama only to color its messages; a stub keeps the run free of a new package
        shim.mkdir(parents=True)
        (shim / "__init__.py").write_text("class _N:\n    def __getattr__(self, k):\n        return ''\nFore = Back = Style = _N()\n"
                                          "def _nothing(*a, **k):\n    return None\n"
                                          "def __getattr__(name):\n    return _nothing\n")     # init, deinit, just_fix_windows_console, ...
        out = t / "out"
        out.mkdir()
        ref = chr_named_reference(Path(reference), t / "ref")
        # -B: Python writes no bytecode cache into the tool's pcat/ folder (E-775)
        pre_argv = [sys.executable, "-B", tool.path("pharmcat_vcf_preprocessor"), "-vcf", str(sliced), "-refVcf", str(positions),
                    "-refFna", str(ref), "-bcftools", bcf.path("bcftools"), "-bgzip", bgzip, "-o", str(out), "-bf", "pgx"]
        if not lifting:                              # after "-vcf <file>"; GRCh37: every position is written explicitly, so an unlifted one stays missing
            at = pre_argv.index("-vcf") + 2                # right after "-vcf <file>", wherever that sits (E-771)
            pre_argv[at:at] = ["--absent-to-ref", *(["-G"] if gvcf else [])]
        step = run_tool(tool, pre_argv, timeout=timeout, cwd=str(t), extra_env={"PYTHONPATH": str(t / "shim")})
        pre = out / "pgx.preprocessed.vcf.bgz"          # the preprocessor's own name for its output (<base>.preprocessed.vcf.bgz)
        if not step.usable or not pre.is_file():
            why = "timed out" if step.status is CallerStatus.TIMED_OUT else "did not finish"
            return PharmcatRun(FAILED, f"failed: PharmCAT's preprocessor {why}", provenance=prov)
        step = run_tool(tool, [str(Path(java_home()) / "bin" / "java"), "-jar", tool.path("pharmcat.jar"), "-vcf", str(pre), "-o", str(out),
                               "-bf", "pgx", "-reporterJson"], timeout=timeout, cwd=str(t), java=True)
        rep = out / "pgx.report.json"
        if not step.usable or not rep.is_file():
            why = "timed out" if step.status is CallerStatus.TIMED_OUT else "did not finish"
            return PharmcatRun(FAILED, f"failed: PharmCAT {why}", provenance=prov)
        report = json.loads(rep.read_text())
    return PharmcatRun(RAN, "", parse_report(report), str(report.get("pharmcatVersion") or ""), str(report.get("dataVersion") or ""),
                       absent_to_ref=not lifting, gvcf=gvcf, provenance={**prov, "status": "ran"}, lift=lift)


# ── the comparison ───────────────────────────────────────────────────────────────────────────────────────────────────────────────

def _gl_code(gene: str, res: dict) -> str | None:
    """The class GenomeLens's card shows for a gene, or None when it shows no call (indeterminate, not tested)."""
    if not res or res.get("indeterminate") or res.get("phenotype_code") == "IND":
        return None
    # A gene whose phenotype is a word of its own (G6PD) is compared by that word: pgx/drug_phenotypes.py codes G6PD "Normal" as NM and folds
    # "Deficient with CNSHA" into PM, so its code would read a Normal call as a disagreement and lose the CNSHA distinction.
    word = PHENOTYPE_CODE.get(str(res.get("phenotype") or "").strip())
    if word and "-" in word:
        return word
    code = res.get("phenotype_code")
    if code in {"PM", "IM", "NM", "RM", "UM", "IF"}:
        return code
    return PHENOTYPE_CODE.get(str(res.get("phenotype") or "").strip())


def _vkorc1_copies_gl(res: dict) -> int | None:
    for v in res.get("variant_calls") or []:
        if v.get("rsid") == "rs9923231" and v.get("called") and isinstance(v.get("dosage"), int):
            return v["dosage"]
    return None


def _vkorc1_copies_pc(label: str) -> int | None:
    parts = label.split("/")
    if len(parts) != 2 or not all("rs9923231" in p for p in parts):
        return None
    return sum(1 for p in parts if "variant" in p)


def _pc_notes(gene: str, dips: list[dict]) -> list[str]:
    labels = " ".join(d["label"] for d in dips)
    notes = []
    if gene == "CYP2C19" and "*38" in labels:
        notes.append(_STAR38)
    if gene == "DPYD" and "Reference" in labels:
        notes.append(_DPYD_REF)
    if gene == "VKORC1":
        notes.append(_VKORC1)
    return notes


def _no_result(dips: list[dict]) -> bool:
    """PharmCAT named no diplotype: an empty or Unknown label, or its "No Result". A named diplotype without a phenotype (CYP4F2, IFNL3) is a call."""
    return not dips or all(d["label"] in ("", "Unknown", "Unknown/Unknown") or d["phenotypes"] == ["No Result"] for d in dips)


def compare_gene(gene: str, gl: dict | None, pc: dict | None) -> dict:
    """One row: GenomeLens's call, PharmCAT's call, the flag and why."""
    dips = (pc or {}).get("diplotypes") or []
    row = {"gene": gene, "gl_call": "", "pc_call": " or ".join(
        f"{d['label']}" + (f" ({', '.join(d['phenotypes'])})" if d["phenotypes"] and d["phenotypes"] != ["No Result"] else "") for d in dips) or "",
        "flag": NOT_COMPARED, "reason": "", "notes": _pc_notes(gene, dips)}
    if gl:
        row["gl_call"] = str(gl.get("phenotype") or "")
    if gl is None:
        row["reason"] = "GenomeLens does not call this gene; PharmCAT's call is shown as it is"
        return row
    if pc is None:
        row["reason"] = "PharmCAT does not report this gene"
        return row
    if _no_result(dips):
        row["reason"] = NO_CALL_REASON.get(GL_TO_PHARMCAT.get(gene, gene), "PharmCAT made no call at this gene from this VCF; not compared")
        return row
    if gene == "HLA-B*57:01":
        row["reason"] = "GenomeLens reads one HLA-B*57:01 tag, not an HLA-B type; not compared"
        return row
    gl_code = _gl_code(gene, gl)
    if gene == "VKORC1":
        a = _vkorc1_copies_gl(gl)
        b = {_vkorc1_copies_pc(d["label"]) for d in dips}
        if a is None or None in b or len(b) != 1:
            row["reason"] = "the rs9923231 copies cannot be read from both calls; not compared"
            return row
        row["flag"] = AGREES if a == b.pop() else DISAGREES
        row["reason"] = f"GenomeLens reads {a} variant cop{'y' if a == 1 else 'ies'} at rs9923231"
        return row
    if gl_code is None:
        row["reason"] = "GenomeLens made no call at this gene from this input; not compared"
        return row
    pc_codes = set()
    for d in dips:
        phen = d["phenotypes"]
        if not phen:
            row["reason"] = "PharmCAT names the diplotype but gives no phenotype for it; not compared"
            return row
        if len(phen) != 1 or phen[0] not in PHENOTYPE_CODE:
            row["reason"] = f"PharmCAT's phenotype \"{', '.join(phen) or 'none'}\" has no counterpart in GenomeLens's classes; not compared"
            return row
        pc_codes.add(PHENOTYPE_CODE[phen[0]])
    if len(pc_codes) != 1:
        row["reason"] = f"PharmCAT reports {len(dips)} possible diplotypes with different phenotypes (unphased); not compared"
        return row
    row["flag"] = AGREES if gl_code == pc_codes.pop() else DISAGREES
    return row


def compare(pgx_result: dict | None, run: PharmcatRun | dict | None) -> list[dict]:
    """Every gene either tool reports, GenomeLens's genes first in its own order, then PharmCAT's other genes in its order. Nothing is dropped."""
    genes = (run.genes if isinstance(run, PharmcatRun) else (run or {}).get("genes")) or {}
    pgx_result = pgx_result or {}
    gl = dict(pgx_result.get("per_gene") or {})
    for g, d in (pgx_result.get("drug_phenotypes") or {}).items():
        gl.setdefault(g, {"phenotype": d.get("phenotype"), "phenotype_code": d.get("phenotype_code"),
                          "indeterminate": d.get("phenotype_code") in (None, "IND")})
    rows, seen = [], set()
    for g, res in gl.items():
        pg = GL_TO_PHARMCAT.get(g, g)
        rows.append(compare_gene(g, res, genes.get(pg)))
        seen.add(pg)
    for pg, pc in genes.items():
        if pg not in seen:
            rows.append(compare_gene(pg, None, pc))
    return rows
