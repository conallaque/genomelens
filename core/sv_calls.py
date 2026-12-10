# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Read a provider's copy-number (CNV) or structural-variant (SV) VCF into plain events.

Providers deliver these next to the small-variant gVCF (for example `*.cnv.vcf.gz` and `*.sv.vcf.gz`). They are written by different callers (DRAGEN, Manta, GATK gCNV,
CNVnator, ...), which spell the same facts differently: the type in INFO `SVTYPE` or in the symbolic ALT (`<DEL>`, `<DUP>`, `<CNV>`), the end in INFO `END` or implied by
`SVLEN`, the copy number in FORMAT `CN` or INFO `CN`. This module reads those spellings and nothing else. It does NOT classify an event as pathogenic: an overlap with a gene
is supporting evidence only (core/sv_identity.py states why, and risk/gene_detection/sv.py applies it).

A file is read as text; no index is needed, and nothing is sent anywhere. The sample genotype is kept only as the call's own `GT` and `CN`; no other sample field is read.
"""
from __future__ import annotations

import gzip
import re
from dataclasses import dataclass, field

from core.variant_norm import bare_chrom

DOSAGE_TYPES = ("DEL", "DUP", "CNV")
_SYMBOLIC = re.compile(r"^<([A-Za-z0-9_]+)(?::[^>]*)?>$")
_BND = re.compile(r"[\[\]]([^:\[\]]+):(\d+)[\[\]]")
_CALLERS = (("dragen", "DRAGEN"), ("manta", "Manta"), ("generatesvcandidates", "Manta"), ("germlinecnvcaller", "GATK gCNV"), ("gatk", "GATK"), ("cnvnator", "CNVnator"),
            ("delly", "DELLY"), ("lumpy", "LUMPY"), ("smoove", "smoove"), ("cnvkit", "CNVkit"), ("canvas", "Canvas"), ("sniffles", "Sniffles"), ("pbsv", "pbsv"), ("tiddit", "TIDDIT"))


@dataclass
class SvCall:
    chrom: str                    # without a "chr" prefix
    start: int                    # 1-based, the VCF POS
    end: int                      # 1-based inclusive
    svtype: str                   # DEL, DUP, CNV, INS, INV, BND or OTHER
    svlen: int | None             # event length in bases when the file states or implies it
    cn: int | None                # copy number of the called sample when stated
    gt: str | None
    filter_pass: bool
    qual: float | None
    imprecise: bool
    id: str
    mate: tuple[str, int] | None = None     # BND partner (chrom, pos)
    info: dict = field(default_factory=dict)

    @property
    def is_dosage(self) -> bool:
        return self.svtype in DOSAGE_TYPES

    @property
    def direction(self) -> str | None:
        """'loss' or 'gain' for a dosage event, from the type or, for a generic CNV, from the copy number (diploid reference); None when it cannot be told."""
        if self.svtype == "DEL":
            return "loss"
        if self.svtype == "DUP":
            return "gain"
        if self.svtype == "CNV" and self.cn is not None and self.cn != 2:
            return "loss" if self.cn < 2 else "gain"
        return None


@dataclass
class SvFile:
    path: str
    caller: str                   # a name from the header, or "unknown"
    build_hint: str | None
    calls: list[SvCall]
    n_records: int
    n_unreadable: int


def _open(path: str):
    return gzip.open(path, "rt", encoding="utf-8", errors="replace") if str(path).endswith(".gz") else open(path, "rt", encoding="utf-8", errors="replace")


_bare = bare_chrom  # one chromosome normalizer: `core.variant_norm.bare_chrom` (chr7 -> 7, chrM -> MT)


def _info(field_: str) -> dict:
    out = {}
    for item in field_.split(";"):
        if not item or item == ".":
            continue
        k, _, v = item.partition("=")
        out[k] = v if _ else True
    return out


def _int(v) -> int | None:
    try:
        return int(float(str(v).split(",")[0]))
    except (TypeError, ValueError):
        return None


def detect_caller(header_lines: list[str]) -> str:
    blob = " ".join(header_lines).lower()
    for key, name in _CALLERS:
        if key in blob:
            return name
    return "unknown"


def parse_record(line: str) -> SvCall | None:
    f = line.rstrip("\n").split("\t")
    if len(f) < 8:
        return None
    chrom, pos, vid, ref, alt, qual, flt, info_s = f[:8]
    info = _info(info_s)
    p = _int(pos)
    if p is None:
        return None
    sample = {}
    if len(f) >= 10:
        sample = dict(zip(f[8].split(":"), f[9].split(":")))
    alt0 = alt.split(",")[0]
    m = _SYMBOLIC.match(alt0)
    svtype = (info.get("SVTYPE") or (m.group(1) if m else "")).upper()
    if svtype.startswith("DEL"):
        svtype = "DEL"
    elif svtype.startswith("DUP"):
        svtype = "DUP"
    elif svtype in ("CNV", "CNVR"):
        svtype = "CNV"
    elif svtype in ("INS", "INV", "BND"):
        pass
    elif "[" in alt0 or "]" in alt0:
        svtype = "BND"
    elif not svtype and len(ref) > 50 and len(alt0) == 1:       # a long REF with one base: an un-annotated deletion
        svtype = "DEL"
    elif not svtype and len(alt0) > 50 and len(ref) == 1:
        svtype = "INS"
    elif not svtype:
        return None                                              # a small variant in an SV file is not this module's business
    else:
        svtype = "OTHER"
    svlen = _int(info.get("SVLEN"))
    end = _int(info.get("END"))
    if end is None and svlen is not None:
        end = p + abs(svlen)
    if end is None:
        end = p + max(len(ref) - 1, 0)
    if svlen is None and svtype in DOSAGE_TYPES:
        svlen = end - p + 1
    cn = _int(sample.get("CN", info.get("CN")))
    mate = None
    if svtype == "BND":
        b = _BND.search(alt0)
        mate = (_bare(b.group(1)), int(b.group(2))) if b else None
        end = p
    q = None
    try:
        q = float(qual)
    except ValueError:
        pass
    return SvCall(chrom=_bare(chrom), start=p, end=max(end, p), svtype=svtype, svlen=svlen, cn=cn, gt=sample.get("GT"), filter_pass=flt in ("PASS", "."), qual=q,
                  imprecise="IMPRECISE" in info, id=vid, mate=mate, info=info)


def read_sv_vcf(path: str) -> SvFile:
    header, calls, n, bad = [], [], 0, 0
    build = None
    with _open(path) as fh:
        for line in fh:
            if line.startswith("##"):
                header.append(line.strip())
                if line.startswith("##reference=") or line.startswith("##assembly="):
                    build = line.split("=", 1)[1].strip()
                continue
            if line.startswith("#") or not line.strip():
                continue
            n += 1
            try:
                c = parse_record(line)
            except Exception:                                   # a malformed record is counted, never fatal
                c = None
                bad += 1
            if c is not None:
                calls.append(c)
    return SvFile(path=str(path), caller=detect_caller(header), build_hint=build, calls=calls, n_records=n, n_unreadable=bad)


def sibling_paths(vcf_path: str) -> dict:
    """The `.cnv.vcf.gz` and `.sv.vcf.gz` files a provider delivers next to `<prefix>.snp-indel.genome.vcf.gz`, when they exist."""
    import os
    d, name = os.path.split(os.path.abspath(vcf_path))
    prefix = re.split(r"\.(?:snp-indel|snp|indel|genome|vcf)", name, maxsplit=1)[0]
    found = {}
    for kind in ("cnv", "sv"):
        for ext in (".vcf.gz", ".vcf"):
            cand = os.path.join(d, f"{prefix}.{kind}{ext}")
            if prefix and os.path.exists(cand):
                found[kind] = cand
                break
    return found


def check_explicit_paths(paths: dict) -> list[str]:
    """Messages for each explicitly named CNV or SV file that does not exist (empty list when all are fine). Names the path that was tried and nothing else: the folder is never
    listed or scanned (the benchmark-resolution guard forbids directory searches near a person's files)."""
    import os
    return [f"{flag} file not found: {path}. Check the exact file name and folder, download the file if it is not on this computer, or leave the flag off to skip it."
            for flag, path in paths.items() if path and not os.path.exists(path)]
