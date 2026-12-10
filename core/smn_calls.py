# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Read a provider's SMN1/SMN2 copy-number call from the DRAGEN SMN caller.

Short reads cannot tell SMN1 from SMN2 at most positions (they differ at about ten sites), so a small-variant gVCF says nothing reliable
about SMN1 dosage. The DRAGEN SMN caller (Chen 2020, PMID 32066871; Illumina DRAGEN product guide, "SMN Caller") counts SMN1- and
SMN2-specific reads at eight differentiating sites in exons 7 and 8 and writes the SMN1 copy number beside the small-variant output:

* `<prefix>.smn.tsv` (DRAGEN 3.x-4.1; 4.2 and later only with `--targeted-enable-legacy-output=true`). One header line,
  `#Sample isSMA isCarrier SMN1_CN SMN2_CN SMN2delta7-8_CN Total_CN_raw Full_length_CN_raw SMN1_CN_raw`, then one row per sample.
  `None` marks a call the caller could not make confidently (no consensus among the differentiating sites), never zero copies.
* `<prefix>.targeted.json` (DRAGEN 4.2 and later): an `smn` object with `smn1CopyNumber` (null for a no-call), `smn2CopyNumber`,
  `smn2Delta78CopyNumber`, `totalCopyNumber`, `fullLengthCopyNumber`, and `smn1Duplication` (present only when SMN1 CN is 2).

This module reads those spellings and nothing else; it does not decide what a copy number means for a finding (the SMA registry value's
copy-number gate in econ/modeled_total.py does). A file is read as text and nothing is sent anywhere. The sample name is used only to refuse
a file written for another sample; it is never carried into the engine or a report.

A SECOND SOURCE, FROM THE READS (B12, 2026-11-24). With `--bam` and no provider file, `call_smn` runs the pinned SMNCopyNumberCaller v1.1.2 (Chen
2020, PMID 32066871; Apache-2.0 at that tag, PolyForm Strict on master) on a private slice of the alignment and returns the same `SmnCall`, so the
engine reads one shape whichever tool made it. DRAGEN's SMN caller is this tool's descendant and writes the same table. The slice holds the tool's own
regions (data/SMN_region_38.bed: the SMN1 and SMN2 exons plus about 3,000 depth-normalization windows), and the run follows core/cyp2d6_cyrius.py: a tool
that did not run, or whose coverage check failed, is "not assessed", never a normal copy number.
"""
from __future__ import annotations

import gzip
import json
import math
import os
import re
import sys
import tempfile
from dataclasses import dataclass, field, replace
from pathlib import Path

from core.external_callers import ToolRefused, resolve_tool, run_tool
from core.read_build import build_refusal, tool_genome
from core.read_slices import extract_slice, refuse_synced_folder

#: the assemblies this caller's catalog, regions, FASTA and options are written for; an alignment of another build comes back `not_assessed` (RC9, ledger E-712)
BUILDS = ("grch37", "grch38")                  # the tool ships its region and variant tables for 19, 37 and 38 (RC9 step 2, E-713)

CALLER = "DRAGEN SMN caller"
TOOL_KEY = "smn_copy_number_caller"
WINDOW_MARGIN = 200                  # a read overlapping a window starts at most a read length before it
MAD_THRESHOLD = 0.11                 # the tool's own coverage-evenness limit (smn_caller.py MAD_THRESHOLD): above it, it warns its copy numbers may be unreliable
_PREFIX = re.compile(r"\.(?:hard-filtered|snp-indel|snp|indel|genome|gvcf|g\.vcf|vcf)")


class SmnFileError(ValueError):
    """A file that cannot be read as one sample's SMN call (unknown layout, several samples, another sample's name)."""


@dataclass(frozen=True)
class SmnCall:
    smn1_cn: int | None               # None: the caller made no confident call
    smn2_cn: int | None
    smn2_delta78_cn: int | None
    total_cn: int | None
    full_length_cn: int | None
    is_sma: bool | None               # .smn.tsv only
    is_carrier: bool | None           # .smn.tsv only
    smn1_duplication: bool | None     # targeted.json only, and only when SMN1 CN is 2 (a 2+0 silent-carrier haplotype)
    file_format: str                  # "smn.tsv" or "targeted.json"
    sample: str                       # kept for the identity check only
    caller: str = CALLER              # who made the call: DRAGEN's caller by default, or SMNCopyNumberCaller and its tag when read from the alignment

    def engine_reading(self) -> dict:
        """What the engine reads: the copy numbers and where they came from, without the sample name or the path."""
        return {"SMN1": {"copies": self.smn1_cn, "smn2_copies": self.smn2_cn, "caller": self.caller, "file_format": self.file_format,
                         "no_call": self.smn1_cn is None,
                         **({"smn1_duplication": self.smn1_duplication} if self.smn1_duplication is not None else {})}}


def _open(path: str):
    return gzip.open(path, "rt", encoding="utf-8", errors="replace") if str(path).endswith(".gz") else open(path, "rt", encoding="utf-8", errors="replace")


def _cn(v) -> int | None:
    if v is None:
        return None
    s = str(v).strip()
    if s in ("", "None", "none", "NA", ".", "null"):
        return None
    try:
        f = float(s)
    except ValueError:
        return None
    return int(f) if f >= 0 and f == int(f) else None


def _flag(v) -> bool | None:
    if isinstance(v, bool):
        return v
    s = str(v).strip().lower() if v is not None else ""
    return True if s == "true" else False if s == "false" else None


def _check_sample(found: str, sample: str | None) -> None:
    if sample and found and found != sample:
        raise SmnFileError("the SMN call file is for a different sample than the variant file, so it is not used")


def _read_tsv(text: str, sample: str | None) -> SmnCall:
    lines = [ln.rstrip("\n\r") for ln in text.splitlines() if ln.strip()]
    if not lines or not lines[0].lstrip("#").startswith("Sample"):
        raise SmnFileError("not a DRAGEN SMN caller table (no '#Sample' header line)")
    split = (lambda s: s.split("\t")) if "\t" in lines[0] else (lambda s: s.split())
    head = [h.strip() for h in split(lines[0].lstrip("#"))]
    if "SMN1_CN" not in head:
        raise SmnFileError("not a DRAGEN SMN caller table (no SMN1_CN column)")
    rows = [dict(zip(head, (x.strip() for x in split(ln)))) for ln in lines[1:] if not ln.startswith("#")]
    if sample and len(rows) > 1:
        rows = [r for r in rows if r.get("Sample") == sample]
    if len(rows) != 1:
        raise SmnFileError(f"the SMN call file holds {len(rows)} sample rows; one row for this sample is needed, so it is not used")
    r = rows[0]
    _check_sample(r.get("Sample", ""), sample)
    return SmnCall(smn1_cn=_cn(r.get("SMN1_CN")), smn2_cn=_cn(r.get("SMN2_CN")), smn2_delta78_cn=_cn(r.get("SMN2delta7-8_CN")),
                   total_cn=None, full_length_cn=None, is_sma=_flag(r.get("isSMA")), is_carrier=_flag(r.get("isCarrier")),
                   smn1_duplication=None, file_format="smn.tsv", sample=r.get("Sample", ""))


def _find_smn(o):
    if isinstance(o, dict):
        s = o.get("smn")
        if isinstance(s, dict) and "smn1CopyNumber" in s:
            return s
        for v in o.values():
            got = _find_smn(v)
            if got is not None:
                return got
    elif isinstance(o, list):
        for v in o:
            got = _find_smn(v)
            if got is not None:
                return got
    return None


def _read_json(text: str, sample: str | None) -> SmnCall:
    try:
        doc = json.loads(text)
    except json.JSONDecodeError as e:
        raise SmnFileError(f"not readable as JSON ({e.msg})") from None
    s = _find_smn(doc)
    if s is None:
        raise SmnFileError("the targeted-caller file holds no SMN call (the SMN caller was not enabled)")
    found = str(doc.get("sample") or doc.get("sampleName") or "") if isinstance(doc, dict) else ""
    _check_sample(found, sample)
    return SmnCall(smn1_cn=_cn(s.get("smn1CopyNumber")), smn2_cn=_cn(s.get("smn2CopyNumber")),
                   smn2_delta78_cn=_cn(s.get("smn2Delta78CopyNumber")), total_cn=_cn(s.get("totalCopyNumber")),
                   full_length_cn=_cn(s.get("fullLengthCopyNumber")), is_sma=None, is_carrier=None,
                   smn1_duplication=_flag(s["smn1Duplication"]) if "smn1Duplication" in s else None,
                   file_format="targeted.json", sample=found)


def read_smn(path: str, sample: str | None = None) -> SmnCall:
    """One sample's SMN call from a `.smn.tsv` or a `.targeted.json`. Raises SmnFileError when the file is not one sample's SMN call;
    with `sample`, a file naming another sample is refused."""
    with _open(path) as fh:
        text = fh.read()
    return _read_json(text, sample) if text.lstrip().startswith(("{", "[")) else _read_tsv(text, sample)


def vcf_sample(vcf_path: str) -> str | None:
    """The single sample named in a VCF's #CHROM line (None for a sites-only or multi-sample file, or one that cannot be read)."""
    try:
        with _open(vcf_path) as fh:
            for line in fh:
                if line.startswith("#CHROM"):
                    f = line.rstrip("\n").split("\t")
                    return f[9] if len(f) == 10 else None
                if not line.startswith("#"):
                    return None
    except OSError:
        return None
    return None


def smn_sibling_path(vcf_path: str) -> str | None:
    """The `<prefix>.smn.tsv` or `<prefix>.targeted.json` a DRAGEN run writes beside `<prefix>.hard-filtered.gvcf.gz` (or a provider's
    `<prefix>.snp-indel.genome.vcf.gz`), when one exists. Only those exact names are tried: the folder is never listed."""
    d, name = os.path.split(os.path.abspath(vcf_path))
    prefix = _PREFIX.split(name, maxsplit=1)[0]
    if not prefix:
        return None
    for suffix in (".smn.tsv", ".smn.tsv.gz", ".targeted.json", ".targeted.json.gz"):
        cand = os.path.join(d, prefix + suffix)
        if os.path.exists(cand):
            return cand
    return None


# ── from the reads: the pinned SMNCopyNumberCaller ───────────────────────────────────────────────────────────────────────────────

@dataclass(frozen=True)
class SmnScan:
    status: str                       # "called" | "no_call" | "not_assessed"
    call: SmnCall | None = None       # present for called and no_call; None when the tool did not run
    qc: dict = field(default_factory=dict)
    reason: str = ""
    provenance: dict = field(default_factory=dict)

    @property
    def usable(self) -> bool:
        return self.status == "called" and self.call is not None

    def engine_reading(self) -> dict | None:
        """The engine's reading (core.smn_calls.SmnCall.engine_reading), or None when the tool did not run: nothing is passed on, so a missing call is never read as a normal one."""
        return self.call.engine_reading() if self.call is not None else None


def smn_regions(tool_root: Path, genome: str = "38") -> list[tuple[str, int, int]]:
    """The tool's own regions for `genome` (data/SMN_region_<38|37|19>.bed: the SMN1 and SMN2 exons and its depth-normalization windows), each widened by WINDOW_MARGIN."""
    out = []
    for line in (Path(tool_root) / "data" / f"SMN_region_{genome}.bed").read_text().splitlines():
        c = line.split("\t")
        if len(c) >= 3 and c[0] and not line.startswith("#"):
            out.append((c[0], max(0, int(c[1]) - WINDOW_MARGIN), int(c[2]) + WINDOW_MARGIN))
    return out


def parse_tool_output(tsv: Path, jsn: Path, tag: str) -> tuple[SmnCall, dict]:
    """(the call, its quality figures) from the tool's `.tsv` and `.json`. The TSV has the DRAGEN table's columns and one more (g.27134T>G_CN), so the DRAGEN reader reads it; the JSON adds the
    raw depths and the coverage figures. Raises SmnFileError or OSError/ValueError for anything that is not one sample's output."""
    text = Path(tsv).read_text(encoding="utf-8", errors="replace")
    call = replace(_read_tsv(text, None), caller=f"SMNCopyNumberCaller {tag}", file_format="smncopynumbercaller.tsv", sample="")
    row = dict(zip(text.splitlines()[0].split("\t"), text.splitlines()[1].split("\t"), strict=False))
    doc = json.loads(Path(jsn).read_text(encoding="utf-8"))
    if not isinstance(doc, dict) or len(doc) != 1:
        raise SmnFileError("the tool's JSON does not hold exactly one sample")
    (d,) = doc.values()

    def num(k):
        v = d.get(k)           # the tool writes NaN where it had no reads to measure (a slice with nothing in the SMN windows); that is no number, not a number
        return float(v) if isinstance(v, int | float) and not isinstance(v, bool) and math.isfinite(v) else None
    mad = num("Coverage_MAD")
    qc = {"median_depth": num("Median_depth"), "coverage_mad": mad, "total_cn_raw": num("Total_CN_raw"), "full_length_cn_raw": num("Full_length_CN_raw"),
          "smn1_read_support": d.get("SMN1_read_support"), "smn2_read_support": d.get("SMN2_read_support"),
          "g27134_cn": _cn(row.get("g.27134T>G_CN")), "info": d.get("Info"), "confidence": d.get("Confidence"),
          "uneven_coverage": mad is not None and mad > MAD_THRESHOLD}
    return call, qc


def call_smn(bam: str, work_dir: Path, *, reference: str | None = None, tools_root: Path | None = None, threads: int = 2,
             timeout: float = 1800.0, slice_workers: int = 1) -> SmnScan:
    """Run pinned SMNCopyNumberCaller on the SMN slice of `bam` (a local BAM/CRAM, or a public CRAM URL with `reference`).

    `called` carries the copy numbers. `no_call` is the tool declining (SMN1 copy number None) or its own coverage-evenness check failing (Coverage_MAD above 0.11, where it warns its copy
    numbers may be unreliable): the call is carried so the engine can read it as a no-call, and the figures stay in `qc`. `not_assessed` is the tool not running."""
    _wrong = build_refusal(bam, BUILDS, reference=reference)
    if _wrong:
        return SmnScan("not_assessed", reason=_wrong)
    try:
        tool = resolve_tool(TOOL_KEY, tools_root=tools_root)
    except ToolRefused as e:
        return SmnScan("not_assessed", reason=str(e))
    work_dir = Path(work_dir)
    refuse_synced_folder(work_dir)
    work_dir.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=work_dir, prefix="smn-") as tmp:
        t = Path(tmp)
        genome, naming = tool_genome(bam, reference)
        try:
            extract_slice(bam, smn_regions(tool.root, genome), t / "slice.bam", naming=naming, reference=reference, workers=slice_workers)
        except Exception as e:                                   # a slice that cannot be read is "not assessed", never a copy number
            return SmnScan("not_assessed", reason=f"could not read the SMN regions: {type(e).__name__}")
        (t / "manifest.txt").write_text(str(t / "slice.bam") + "\n")
        run = run_tool(tool, [sys.executable, tool.path("smn_caller.py"), "--manifest", str(t / "manifest.txt"), "--genome", genome,
                              "--prefix", "smn", "--outDir", str(t / "out"), "--threads", str(threads)], timeout=timeout)
        prov = run.provenance()
        if not run.usable:
            return SmnScan("not_assessed", reason=f"SMNCopyNumberCaller {run.status.value}: {run.why()}", provenance=prov)
        try:
            call, qc = parse_tool_output(t / "out" / "smn.tsv", t / "out" / "smn.json", tool.tag)
        except (OSError, ValueError, KeyError, IndexError) as e:    # SmnFileError is a ValueError
            return SmnScan("not_assessed", reason=f"unreadable SMNCopyNumberCaller output ({type(e).__name__})", provenance=prov)
    if qc["uneven_coverage"]:
        return SmnScan("no_call", replace(call, smn1_cn=None), qc, f"the tool's own coverage check failed (Coverage_MAD {qc['coverage_mad']} above {MAD_THRESHOLD}); its copy numbers may be unreliable", prov)
    if call.smn1_cn is None:
        return SmnScan("no_call", call, qc, "SMNCopyNumberCaller made no confident SMN1 call", prov)
    return SmnScan("called", call, qc, provenance=prov)
