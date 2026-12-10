# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Clonal hematopoiesis of indeterminate potential (CHIP) from the reads: driver variants at a low allele fraction in blood, by GATK Mutect2. 2026-11-07.

WHAT CHIP IS. With age, a blood stem cell can pick up a mutation in a gene such as DNMT3A, TET2, ASXL1, JAK2 or PPM1D and expand into a clone that makes a visible share of the
blood. A clone with a driver mutation at a variant allele fraction (VAF) of 2% or more, in someone without a blood cancer, is CHIP (Steensma et al. 2015 Blood). It is common over
60, raises the risk of blood cancer and of coronary disease (Jaiswal et al. 2014, 2017 NEJM), and no guideline yet recommends acting on it (data/chip/chip_drivers.json carries the sources).

WHAT THIS SCAN CAN AND CANNOT SEE. A 30-35x whole-genome alignment gives about 30 reads at any base. Five supporting reads out of 30 is a VAF near 17%, so only a LARGE clone can be
called; the smaller clones that make up most CHIP are invisible here. Every result therefore carries `min_detectable_vaf` (the VAF at which MIN_ALT_READS would be expected at the target's
median depth), and "no driver found" is only ever stated for VAFs above it. A clinical myeloid panel runs at several hundred x for exactly this reason; this scan does not replace one.

HOW. The reads of the CHIP genes' coding exons (data/chip/chip_regions_grch38.json) are copied into a private slice (core/read_slices.py), the pinned tool runs tumor-only Mutect2 and
FilterMutectCalls on it (core/external_callers.py, Java 17), and each call must then pass the filters below and match a driver rule (data/chip/chip_drivers.json) on the consequence
for the RefSeq transcript the rule names (core/chip_consequence.py). The rules are the consensus list itself (Bick et al. 2020, PMID 33057201, Supplementary Table 2; built by
tools/builders/build_chip_drivers.py): truncating changes (nonsense, frameshift, canonical splice) where the row lists them, limited to its exons or codons when it names them; named
hotspot residues; missense ranges; in-frame changes at named codons. A variant seen at about half the reads (a germline heterozygote), or common in gnomAD, is not a clonal finding
and is dropped and counted.

WHAT A RESULT MAY SAY. `findings` are candidate driver variants in blood DNA; they are NOT a diagnosis, are not confirmed, and say nothing about a blood cancer. A tool that did not run is
`not_assessed`, never "no CHIP".
"""
from __future__ import annotations

import json
import math
import tempfile
from dataclasses import dataclass, field
from pathlib import Path

from core.chip_consequence import Consequence, Gene, consequence
from core.external_callers import ToolRefused, ensure_reference_dir, resolve_tool, run_tool
from core.paths import SCRIPT_DIR, reference_dir
from core.read_build import build_refusal
from core.read_slices import extract_slice, refuse_synced_folder

#: the assemblies this caller's catalog, regions, FASTA and options are written for; an alignment of another build comes back `not_assessed` (RC9, ledger E-712)
BUILDS = ("grch37", "grch38")                  # GRCh37 has its own exon table (data/chip/chip_regions_grch37.json) and needs the pinned hs37d5 FASTA (RC9 step 2, E-713)

TOOL_KEY = "gatk"
DATA = SCRIPT_DIR / "data" / "chip"
MIN_VAF = 0.02                       # the CHIP definition (Steensma 2015)
MAX_CLONAL_VAF = 0.35                # above this a variant looks germline (a heterozygote sits at 0.5)
MIN_ALT_READS = 5                    # supporting reads before a low-fraction call counts at all
MIN_ALT_PER_STRAND = 1               # and at least one on each strand
GERMLINE_P = 0.05                    # a call whose reads fit "half of them" at this level (two-sided binomial) is germline-like
MAX_POPULATION_AF = 0.001            # a truncating variant this common in gnomAD is a polymorphism, not a clone
EXON_PADDING = 30                    # bases beyond each coding exon given to the caller, so canonical splice bases are covered
SLICE_PADDING = 300
JAVA_OPTS = ["-Xmx6g"]


@dataclass(frozen=True)
class ChipFinding:
    gene: str
    chrom: str
    pos: int
    ref: str
    alt: str
    hgvs_p: str | None
    consequence: str                 # nonsense | frameshift | splice | missense (hotspot)
    vaf: float
    alt_reads: int
    depth: int
    rule: str                        # which driver rule matched ("truncating" or "hotspot R882")
    population_af: float | None = None

    @property
    def name(self) -> str:
        return f"{self.gene} {self.hgvs_p or self.consequence}"


@dataclass(frozen=True)
class ChipScan:
    status: str                                  # "called" | "not_assessed"
    findings: tuple[ChipFinding, ...] = ()
    median_depth: float | None = None
    min_detectable_vaf: float | None = None      # MIN_ALT_READS / median depth: below this VAF a clone is not detectable here
    n_genes: int = 0
    n_candidates: int = 0                        # Mutect2 calls that passed its own filter before ours
    n_germline_like: int = 0
    n_not_driver: int = 0
    reason: str = ""
    provenance: dict = field(default_factory=dict)

    @property
    def usable(self) -> bool:
        return self.status == "called"


# ── data ─────────────────────────────────────────────────────────────────────

def load_regions(path: Path | None = None, build: str = "grch38") -> dict[str, Gene]:
    """The CHIP genes' transcripts and coding exons for `build` (data/chip/chip_regions_grch38.json, or _grch37.json: the genes whose every exon mapped unchanged)."""
    doc = json.loads((path or DATA / f"chip_regions_{build}.json").read_text())
    return {sym: Gene(sym, r["chrom"], int(r["strand"]), tuple((int(a), int(b)) for a, b in r["cds"]), r.get("transcript", ""),
                      tuple(int(x) for x in r.get("exon_numbers") or ()))
            for sym, r in doc["genes"].items()}


def load_drivers(path: Path | None = None) -> dict:
    return json.loads((path or DATA / "chip_drivers.json").read_text())


def target_intervals(genes: dict[str, Gene], padding: int = EXON_PADDING) -> list[tuple[str, int, int]]:
    """Every coding exon of every gene, widened by `padding`, 1-based inclusive, merged where they touch."""
    out: list[tuple[str, int, int]] = []
    for g in genes.values():
        out.extend((g.chrom, max(1, a - padding), b + padding) for a, b in g.cds)
    out.sort(key=lambda x: (x[0], x[1]))
    merged: list[list] = []
    for c, a, b in out:
        if merged and merged[-1][0] == c and a <= merged[-1][2] + 1:
            merged[-1][2] = max(merged[-1][2], b)
        else:
            merged.append([c, a, b])
    return [(c, a, b) for c, a, b in merged]


# ── driver rule ──────────────────────────────────────────────────────────────

def driver_rule(gene: str, cons: Consequence, drivers: dict, *, gene_obj: Gene | None = None, pos: int | None = None) -> str | None:
    """The rule that makes this consequence a CHIP driver in this gene, or None. `drivers` is data/chip/chip_drivers.json's "genes" (Bick et al. 2020,
    Supplementary Table 2, built by tools/builders/build_chip_drivers.py). The protein positions are on the transcript the table names, which is the
    transcript data/chip/chip_regions_grch38.json holds for the gene.

    Truncating classes (frameshift, nonsense, splice) count where the row lists them, limited to its exons (`truncating_exons`) or codons
    (`truncating_protein_range`) when it names them; a start loss counts nowhere. A missense counts at a listed residue with a listed alternate, or inside a
    listed range; a stop at a listed residue ("R603*") counts; a frameshift at a listed codon (within two) counts; an in-frame insertion or deletion at a listed codon
    (within one) counts."""
    rule = drivers.get(gene) or {}
    if not rule:
        return None
    k, p = cons.kind, cons.protein_pos
    classes = set(rule.get("classes") or [])
    if "truncating" in classes:
        classes |= {"frameshift", "nonsense", "splice"}
    if k in classes and k in ("frameshift", "nonsense", "splice"):
        exons = rule.get("truncating_exons")
        prange = rule.get("truncating_protein_range")
        ok = (not exons or cons.exon in exons) and (not prange or (p is not None and prange[0] <= p <= prange[1]))
        if ok:
            return "truncating" + (f" (exon {cons.exon})" if exons else "")
    if p is None:
        return None
    if k in ("missense", "nonsense"):
        alt = cons.alt_aa if k == "missense" else "*"
        for h in rule.get("hotspots") or []:
            if h.get("pos") == p and (not h.get("ref") or cons.ref_aa == h["ref"]) and (not h.get("alts") or alt in h["alts"]):
                return f"hotspot {h.get('ref', '')}{p}{'*' if alt == '*' else ''}"
    if k == "missense":
        for lo, hi in rule.get("missense_ranges") or []:
            if lo <= p <= hi:
                return f"missense in {lo}-{hi}"
    if k == "frameshift" and any(abs(p - q) <= 2 for q in rule.get("frameshift_positions") or []):
        return f"frameshift at codon {p}"
    if k == "inframe_indel" and any(abs(p - q) <= 1 for q in rule.get("inframe_positions") or []):
        return f"in-frame indel at codon {p}"
    return None


def binom_two_sided_half(k: int, n: int) -> float:
    """Two-sided exact binomial p-value for k of n reads under p = 0.5 (how germline-like a call is). 1.0 for n = 0."""
    if n <= 0:
        return 1.0
    lo = min(k, n - k)
    tail = sum(math.comb(n, i) for i in range(lo + 1)) / 2 ** n
    return min(1.0, 2 * tail)


# ── Mutect2 output ───────────────────────────────────────────────────────────

@dataclass(frozen=True)
class RawCall:
    chrom: str
    pos: int
    ref: str
    alt: str
    filters: str
    alt_reads: int
    depth: int
    alt_fwd: int | None
    alt_rev: int | None

    @property
    def vaf(self) -> float:
        return self.alt_reads / self.depth if self.depth else 0.0


def parse_mutect_vcf(lines) -> list[RawCall]:
    """Biallelic calls from a (Filter)Mutect2 VCF: FILTER, the alt read count from AD, depth from AD (ref + alt), and the alt strand split from SB."""
    out = []
    for line in lines:
        if line.startswith("#"):
            continue
        c = line.rstrip("\n").split("\t")
        if len(c) < 10 or "," in c[4]:
            continue
        fmt = dict(zip(c[8].split(":"), c[9].split(":"), strict=False))
        try:
            ad = [int(x) for x in fmt["AD"].split(",")]
        except (KeyError, ValueError):
            continue
        if len(ad) != 2:
            continue
        sb = None
        if fmt.get("SB"):
            try:
                sb = [int(x) for x in fmt["SB"].split(",")]
            except ValueError:
                sb = None
        out.append(RawCall(c[0], int(c[1]), c[3], c[4], c[6], ad[1], ad[0] + ad[1],
                           sb[2] if sb and len(sb) == 4 else None, sb[3] if sb and len(sb) == 4 else None))
    return out


def classify_calls(calls: list[RawCall], genes: dict[str, Gene], drivers: dict, fasta, population_af=None
                   ) -> tuple[list[ChipFinding], dict]:
    """Apply the clonal filters and the driver rule. `population_af(chrom, pos, ref, alt) -> float | None` looks a variant up in gnomAD (None: not listed)."""
    by_chrom: dict[str, list[Gene]] = {}
    for g in genes.values():
        by_chrom.setdefault(g.chrom, []).append(g)
    findings: list[ChipFinding] = []
    counts = {"candidates": 0, "germline_like": 0, "not_driver": 0}
    for rc in calls:
        if rc.filters not in ("PASS", "."):
            continue
        if rc.alt_reads < MIN_ALT_READS or rc.vaf < MIN_VAF:
            continue
        if rc.alt_fwd is not None and (rc.alt_fwd < MIN_ALT_PER_STRAND or (rc.alt_rev or 0) < MIN_ALT_PER_STRAND):
            continue
        counts["candidates"] += 1
        if rc.vaf > MAX_CLONAL_VAF or (rc.vaf >= 0.30 and binom_two_sided_half(rc.alt_reads, rc.depth) >= GERMLINE_P):
            counts["germline_like"] += 1
            continue
        hit = None
        for g in by_chrom.get(rc.chrom, []):
            if any(a - EXON_PADDING <= rc.pos <= b + EXON_PADDING for a, b in g.cds):
                cons = consequence(g, fasta, rc.pos, rc.ref, rc.alt)
                rule = driver_rule(g.symbol, cons, drivers, gene_obj=g, pos=rc.pos)
                if rule:
                    hit = (g, cons, rule)
                    break
        if hit is None:
            counts["not_driver"] += 1
            continue
        g, cons, rule = hit
        af = population_af(rc.chrom, rc.pos, rc.ref, rc.alt) if population_af else None
        if af is not None and af >= MAX_POPULATION_AF and not rule.startswith("hotspot"):
            counts["germline_like"] += 1
            continue
        findings.append(ChipFinding(g.symbol, rc.chrom, rc.pos, rc.ref, rc.alt, cons.hgvs_p, cons.kind, round(rc.vaf, 4), rc.alt_reads,
                                    rc.depth, rule, af))
    findings.sort(key=lambda f: -f.vaf)
    return findings, counts


def gnomad_lookup(path: Path):
    """A `population_af` function over the gnomAD allele-frequency-only VCF (chr-prefixed contigs), or None when the file is not there."""
    if not Path(path).is_file():
        return None
    import pysam
    tbx = pysam.TabixFile(str(path))
    contigs = set(tbx.contigs)

    def look(chrom, pos, ref, alt):
        c = chrom if chrom in contigs else f"chr{chrom}"
        if c not in contigs:
            return None
        try:
            for row in tbx.fetch(c, pos - 1, pos):
                f = row.split("\t")
                if int(f[1]) == pos and f[3] == ref and alt in f[4].split(","):
                    for kv in f[7].split(";"):
                        if kv.startswith("AF="):
                            return float(kv[3:].split(",")[0])
        except ValueError:
            return None
        return None
    return look


def grch37_offsets(path: Path | None = None) -> list[tuple[str, int, int, int]]:
    """(chrom, start, end, offset) of every GRCh37 coding exon: `position + offset` is the same base on GRCh38 (an exon maps in one piece of the same length, so the offset is one number per exon)."""
    doc = json.loads((path or DATA / "chip_regions_grch37.json").read_text())
    return [(str(g["chrom"]), min(a, b), max(a, b), int(o)) for g in doc["genes"].values() for (a, b), o in zip(g["cds"], g["offset_to_grch38"], strict=True)]


def lift_lookup(look38, exons: list[tuple[str, int, int, int]], reach: int = 50):
    """A `population_af` function for GRCh37 calls over the GRCh38 gnomAD file: a call within `reach` bases of an exon (the exon, its splice sites and its padding) is moved by that exon's offset to GRCh38 and looked up there;
    a call near no exon, or a missing file, gives None (not common, so never used to drop a call)."""
    if look38 is None:
        return None

    def look(chrom, pos, ref, alt):
        for c, a, b, off in exons:
            if str(chrom).replace("chr", "") == c and a - reach <= pos <= b + reach:
                return look38(c, pos + off, ref, alt)
        return None
    return look


# ── the run ──────────────────────────────────────────────────────────────────

def median_target_depth(bam: Path, intervals: list[tuple[str, int, int]], sample_every: int = 25) -> float:
    """The median per-base depth over the target, sampled every `sample_every` bases from the slice itself."""
    import pysam
    pysam.set_verbosity(0)
    vals: list[int] = []
    with pysam.AlignmentFile(str(bam), "rb") as f:
        names = set(f.references)
        for c, a, b in intervals:
            if c not in names:
                continue
            cov = f.count_coverage(c, a - 1, b, quality_threshold=0, read_callback="all")
            tot = [sum(col) for col in zip(*cov, strict=True)]
            vals.extend(tot[::sample_every])
    if not vals:
        return 0.0
    vals.sort()
    return float(vals[len(vals) // 2])


def call_chip(bam: str, work_dir: Path, *, reference: str | None = None, slice_reference: str | None = None, tools_root: Path | None = None,
              regions_path: Path | None = None, drivers_path: Path | None = None, gnomad: Path | None = None, threads: int = 2,
              timeout: float = 3600.0, slice_workers: int = 1) -> ChipScan:
    """Run pinned GATK Mutect2 on the CHIP genes' exons of `bam` and keep the clonal driver calls."""
    _wrong = build_refusal(bam, BUILDS, reference=slice_reference or reference)
    if _wrong:
        return ChipScan("not_assessed", reason=_wrong)
    try:
        tool = resolve_tool(TOOL_KEY, tools_root=tools_root)
    except ToolRefused as e:
        return ChipScan("not_assessed", reason=str(e))
    from core.read_build import bam_build
    from core.repeat_eh import default_reference
    build = bam_build(bam, slice_reference or reference)
    fasta = Path(reference) if reference else default_reference(build)
    try:
        genes = load_regions(regions_path, build)
        drivers = load_drivers(drivers_path)
    except (OSError, ValueError) as e:
        return ChipScan("not_assessed", reason=f"the CHIP gene data is missing or unreadable: {e}")
    if not fasta.is_file() or not Path(str(fasta) + ".fai").is_file():
        return ChipScan("not_assessed", reason=f"the {'GRCh37 (hs37d5)' if build == 'grch37' else 'GRCh38'} reference FASTA (and its .fai) GATK needs is not installed",
                        provenance={"tool": tool.name, "tag": tool.tag, "status": "not_installed"})
    from core.external_callers import TOOLS_ROOT
    root = Path(tools_root) if tools_root else TOOLS_ROOT
    work_dir = Path(work_dir)
    refuse_synced_folder(work_dir)
    work_dir.mkdir(parents=True, exist_ok=True)
    intervals = target_intervals(genes)
    jar = tool.path("gatk-package-4.7.0.0-local.jar")
    prov = {"tool": tool.name, "tag": tool.tag, "status": "ran"}
    refdir = ensure_reference_dir(fasta, root)
    if not (refdir / "ref.dict").is_file():
        r0 = run_tool(tool, ["java", *JAVA_OPTS, "-jar", jar, "CreateSequenceDictionary", "-R", str(refdir / "ref.fa"),
                             "-O", str(refdir / "ref.dict")], timeout=timeout, java=True)
        if not r0.usable:
            return ChipScan("not_assessed", reason=f"GATK could not index the reference: {r0.why(160)}", provenance=prov)
    with tempfile.TemporaryDirectory(dir=work_dir, prefix="chip-") as tmp:
        t = Path(tmp)
        try:
            import pysam
            with pysam.FastaFile(str(fasta)) as fa:
                ref_contigs = frozenset(fa.references)
            extract_slice(bam, [(c, max(0, a - SLICE_PADDING), b + SLICE_PADDING) for c, a, b in intervals], t / "slice.bam",
                          naming="ensembl", reference=slice_reference, workers=slice_workers, only_contigs=ref_contigs, with_read_group=True)
        except Exception as e:                                   # a slice that cannot be read is "not assessed", never "no CHIP"
            return ChipScan("not_assessed", reason=f"could not read the CHIP genes: {type(e).__name__}", provenance=prov)
        depth = median_target_depth(t / "slice.bam", intervals)
        bed = t / "targets.bed"
        bed.write_text("".join(f"{c}\t{a - 1}\t{b}\n" for c, a, b in intervals))
        ref_arg = str(refdir / "ref.fa")
        r1 = run_tool(tool, ["java", *JAVA_OPTS, "-jar", jar, "Mutect2", "-R", ref_arg, "-I", str(t / "slice.bam"), "-L", str(bed),
                             "-O", str(t / "raw.vcf.gz"), "--native-pair-hmm-threads", str(threads)], timeout=timeout, java=True)
        if not r1.usable:
            return ChipScan("not_assessed", median_depth=depth, reason=f"Mutect2 {r1.status.value}: {r1.why()}", provenance=prov)
        r2 = run_tool(tool, ["java", *JAVA_OPTS, "-jar", jar, "FilterMutectCalls", "-R", ref_arg, "-V", str(t / "raw.vcf.gz"),
                             "-O", str(t / "filtered.vcf.gz")], timeout=timeout, java=True)
        if not r2.usable:
            return ChipScan("not_assessed", median_depth=depth, reason=f"FilterMutectCalls {r2.status.value}: {r2.why()}", provenance=prov)
        import gzip
        with gzip.open(t / "filtered.vcf.gz", "rt") as f:
            calls = parse_mutect_vcf(f)
        import pysam
        with pysam.FastaFile(str(fasta)) as fa:
            gpath = Path(gnomad) if gnomad else (reference_dir() / "gnomad" / "gnomad.af_only.hg38.vcf.gz")
            look = gnomad_lookup(gpath)
            if build == "grch37":
                look = lift_lookup(look, grch37_offsets(regions_path))
            findings, counts = classify_calls(calls, genes, drivers.get("genes", {}), fa, look)
    return ChipScan("called", tuple(findings), median_depth=depth, min_detectable_vaf=(round(MIN_ALT_READS / depth, 3) if depth else None),
                    n_genes=len(genes), n_candidates=counts["candidates"], n_germline_like=counts["germline_like"],
                    n_not_driver=counts["not_driver"], provenance=prov)
