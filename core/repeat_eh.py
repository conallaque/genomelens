# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Repeat-expansion calls from the reads, by ExpansionHunter v5.0.0 (Apache-2.0 at that tag; PolyForm Strict on master). 2026-11-07.

WHY A CALLER. A small-variant VCF cannot size a repeat: Huntington disease, fragile X, C9orf72 ALS/FTD, the spinocerebellar ataxias, Friedreich ataxia
and about two dozen more are decided by how many copies of a short motif a person carries, which a variant caller reads as noise or drops.
ExpansionHunter (Dolzhenko et al. 2017 Genome Res; 2019 Genome Biol) estimates the size of each allele from reads that span the repeat, reads that
only flank it, and reads made entirely of the motif (the only evidence for an allele longer than a read).

HOW. The reads of the catalog's loci, and of its off-target regions (where C9orf72 and FMR1 in-repeat reads land), are copied into a private slice in
Ensembl contig naming (core/read_slices.py), and the pinned tool runs on that slice through core/external_callers.py against the repository's own
GRCh38 FASTA. Nothing else of the genome is read. ExpansionHunter's JSON is translated into core/repeat_calls.RepeatCall; no other module reads the
tool's own format.

WHAT A RESULT MAY SAY (the rules in core/repeat_calls.py are the contract):
  * DIRECT_REPEAT_CALL needs every allele sized by spanning reads, at enough depth. Only this status may state "no expansion".
  * An allele no read spans is an ESTIMATE. At a length of about a read or more it is OUTSIDE_CALLER_RANGE: the count is a lower bound ("at least"),
    never an exact size, which is the ordinary case for a full mutation or a large C9orf72 expansion.
  * Otherwise a count with thin support or a wide interval is DIRECT_REPEAT_CALL_LOW_CONFIDENCE: it may prompt confirmatory testing and never closes
    a question.
  * A tool that did not run (not installed, refused, failed, timed out) is `not_assessed`, never normal.
A repeat count does not measure methylation (fragile X) or interruptions (ATXN1, ATXN2, FMR1 AGG); the per-locus caveats say so.
"""
from __future__ import annotations

import json
import re
import tempfile
from dataclasses import dataclass, field
from pathlib import Path

from core.external_callers import ToolRefused, resolve_tool, run_tool
from core.paths import SCRIPT_DIR, reference_dir
from core.read_build import build_refusal
from core.read_slices import extract_slice, refuse_synced_folder
from core.repeat_calls import RepeatCall, RepeatCallStatus, RepeatCategory, categorize

#: the assemblies this caller's catalog, regions, FASTA and options are written for; an alignment of another build comes back `not_assessed` (RC9, ledger E-712)
BUILDS = ("grch37", "grch38")                  # the pinned tool ships a catalog for each; GRCh37 needs the pinned hs37d5 FASTA (RC9 step 2, E-713)

TOOL_KEY = "expansion_hunter"
CATALOG_PARTS = ("variant_catalog", "grch38", "variant_catalog.json")      # GRCh38; `catalog_path` picks the grch37 folder for a GRCh37 alignment
LOCUS_MARGIN = 2_000                    # bp each side of a catalog locus: a flanking read's mate can sit up to a fragment length away
OFFTARGET_MARGIN = 250
#: A locus with two repeat variants (HTT: CAG then a CCG tract; FXN: a poly-A then the GAA tract): the disease motif.
TARGET_UNIT = {"HTT": "CAG", "FXN": "GAA"}
#: Hemizygous in a male. ExpansionHunter must be told the sex, or it fits two alleles to a single X.
X_LINKED = frozenset({"AR", "FMR1", "AFF2"})
SUPPORT_WINDOW = 2                      # an allele's spanning support counts reads sized within this many repeat units of the allele
MIN_SPANNING_READS = 3                  # spanning reads an allele needs before its size counts as measured
MIN_COVERAGE = 20.0                     # ExpansionHunter's own sizing is for about 30x PCR-free WGS; below this a count is low confidence
BEYOND_READ_FRACTION = 0.8              # an unspanned allele at least this fraction of a read long cannot be sized, only bounded
MAX_INTERVAL_FRACTION = 0.25            # a confidence interval wider than this share of the allele (and 2 units) is low confidence
SAMPLE_DEFAULT_SEX = "female"

_PAIR = re.compile(r"\((\d+),\s*(\d+)\)")


@dataclass(frozen=True)
class RepeatScan:
    """Every catalog locus asked of the caller, as RepeatCall rows, plus what the run was."""
    status: str                                     # "called" | "not_assessed"
    calls: tuple[RepeatCall, ...] = ()
    sex: str | None = None                          # "male" | "female" | None (not determined; run as female, X-linked loci caveated)
    reason: str = ""
    coverage: float | None = None
    read_length: int | None = None
    provenance: dict = field(default_factory=dict)

    @property
    def usable(self) -> bool:
        return self.status == "called" and bool(self.calls)

    def by_gene(self) -> dict[str, RepeatCall]:
        return {c.gene: c for c in self.calls}


def catalog_path(tool_root: Path, build: str = "grch38") -> Path:
    """The pinned tool's catalog for `build` (its `grch37` and `grch38` folders; bare contig names, which the slice is renamed to)."""
    parts = list(CATALOG_PARTS)
    parts[1] = "grch37" if build == "grch37" else "grch38"
    return Path(tool_root).joinpath(*parts)


EXTRA_LOCI_FILE = SCRIPT_DIR / "data" / "repeat" / "extra_catalog_loci.json"
EXTRA_LOCI_FILE_GRCH37 = SCRIPT_DIR / "data" / "repeat" / "extra_catalog_loci_grch37.json"


def extra_loci(build: str = "grch38") -> list[dict]:
    """The catalog entries this repository adds to the pinned tool's catalog for `build` (data/repeat/extra_catalog_loci.json, and `_grch37.json` for GRCh37: HOXD13, E-176); [] when the file is absent."""
    f = EXTRA_LOCI_FILE_GRCH37 if build == "grch37" else EXTRA_LOCI_FILE
    if not f.is_file():
        return []
    return list(json.loads(f.read_text(encoding="utf-8")).get("loci") or [])


def load_catalog(tool_root: Path, build: str = "grch38") -> list[dict]:
    """The pinned tool's catalog for `build` plus the loci this repository adds for it; a locus the tool's own catalog already holds is not added twice."""
    own = json.loads(catalog_path(tool_root, build).read_text())
    have = {e["LocusId"] for e in own}
    return own + [e for e in extra_loci(build) if e["LocusId"] not in have]


def _regions(spec) -> list[tuple[str, int, int]]:
    out = []
    for s in ([spec] if isinstance(spec, str) else list(spec or [])):
        m = re.fullmatch(r"([^:]+):(\d+)-(\d+)", s)
        if m:
            out.append((m.group(1), int(m.group(2)), int(m.group(3))))
    return out


def catalog_regions(catalog: list[dict]) -> list[tuple[str, int, int]]:
    """The reads ExpansionHunter needs: each locus widened by LOCUS_MARGIN, each off-target window by OFFTARGET_MARGIN."""
    out: list[tuple[str, int, int]] = []
    for e in catalog:
        for c, a, b in _regions(e.get("ReferenceRegion")):
            out.append((c, max(0, a - LOCUS_MARGIN), b + LOCUS_MARGIN))
        for c, a, b in _regions(e.get("OfftargetRegions")):
            out.append((c, max(0, a - OFFTARGET_MARGIN), b + OFFTARGET_MARGIN))
    return out


def sex_from_ploidy(ploidy: dict | None) -> str | None:
    """'male' / 'female' from the X depth ratio core.reads measured (0.5 one copy, 1.0 two); None when it was not measurable."""
    x = (ploidy or {}).get("X")
    if x == 0.5:
        return "male"
    if x == 1.0:
        return "female"
    return None


def _genotype(text) -> list[int] | None:
    if not isinstance(text, str):
        return None
    parts = text.split("/")
    try:
        return [int(p) for p in parts]
    except ValueError:
        return None


def _interval(text, n: int) -> tuple | None:
    """'2-2/10-10' -> ((2, 2), (10, 10)); one allele -> ((a, b), None)."""
    if not isinstance(text, str):
        return None
    out = []
    for p in text.split("/"):
        m = re.fullmatch(r"(\d+)-(\d+)", p)
        if not m:
            return None
        out.append((int(m.group(1)), int(m.group(2))))
    return (tuple(out) + (None,) * 2)[:2] if len(out) == n else None


def _spanning(text) -> list[tuple[int, int]]:
    return [(int(a), int(b)) for a, b in _PAIR.findall(text)] if isinstance(text, str) else []


def _support(spanning: list[tuple[int, int]], lo: int, hi: int) -> int:
    return sum(n for size, n in spanning if lo <= size <= hi)


def _pick_variant(entry: dict, gene: str, variants: dict) -> dict | None:
    reps = [v for v in variants.values() if v.get("VariantType") in ("Repeat", "RareRepeat")]   # FMR1 and C9orf72 are "RareRepeat"
    if not reps:
        return None
    want = TARGET_UNIT.get(gene)
    if want:
        for v in reps:
            if v.get("RepeatUnit") == want:
                return v
        return None
    return reps[0]


def _coverage_floor(gene: str, sex: str | None) -> float:
    """The locus coverage below which a count is low confidence. A male carries one X, so ExpansionHunter's coverage at an X-linked
    locus is haploid depth, about half the autosomal: the floor is halved there (RC7 D-A-309, 2026-12-02; AR and FMR1 were the only
    two of 32 loci printed "thin" on every 30x male)."""
    return MIN_COVERAGE / 2.0 if gene in X_LINKED and str(sex or "").lower() == "male" else MIN_COVERAGE


def translate_locus(entry: dict, result: dict, *, sex: str | None, tag: str, build: str = "GRCh38") -> RepeatCall:
    """One catalog locus and ExpansionHunter's result for it -> a RepeatCall that never says more than the reads support."""
    gene = entry["LocusId"].upper()
    gene = "C9orf72" if gene == "C9ORF72" else gene
    base = dict(locus=entry["LocusId"], gene=gene, caller="ExpansionHunter", caller_version=tag, reference_build=build)
    variants = (result or {}).get("Variants") or {}
    var = _pick_variant(entry, entry["LocusId"].upper(), variants)
    if var is None:
        return RepeatCall(status=RepeatCallStatus.UNRESOLVED, provenance="ExpansionHunter returned no repeat variant for this locus", **base)
    unit = var.get("RepeatUnit") or ""
    alleles = _genotype(var.get("Genotype"))
    if not alleles:
        return RepeatCall(status=RepeatCallStatus.UNRESOLVED, repeat_motif=unit,
                          provenance="ExpansionHunter produced no genotype for this locus", **base)
    n = len(alleles)
    ci = _interval(var.get("GenotypeConfidenceInterval"), n)
    span = _spanning(var.get("CountsOfSpanningReads"))
    read_len = int(result.get("ReadLength") or 0)
    cov = float(result.get("Coverage") or 0.0)
    unit_len = max(1, len(unit))
    support, spanned, beyond, wide = [], [], [], []
    for i, a in enumerate(alleles):
        lo, hi = (ci[i] if ci and ci[i] else (a, a))
        s = _support(span, a - SUPPORT_WINDOW, a + SUPPORT_WINDOW)      # reads that span near THIS allele's size, not the other allele's
        support.append(s)
        ok = s >= MIN_SPANNING_READS
        spanned.append(ok)
        beyond.append((not ok) and a * unit_len >= BEYOND_READ_FRACTION * read_len > 0)
        wide.append((hi - lo) > max(2, MAX_INTERVAL_FRACTION * a))
    if any(beyond):
        status = RepeatCallStatus.OUTSIDE_CALLER_RANGE
    elif not all(spanned) or any(wide) or cov < _coverage_floor(gene, sex):
        status = RepeatCallStatus.DIRECT_REPEAT_CALL_LOW_CONFIDENCE
    else:
        status = RepeatCallStatus.DIRECT_REPEAT_CALL
    if gene in X_LINKED and sex is None and status is RepeatCallStatus.DIRECT_REPEAT_CALL:
        status = RepeatCallStatus.DIRECT_REPEAT_CALL_LOW_CONFIDENCE       # one or two alleles cannot be told apart without the sex
    longer = max(alleles)
    if status is RepeatCallStatus.OUTSIDE_CALLER_RANGE:
        # an estimate from flanking and in-repeat reads is only a floor: categorize its confidence interval's LOW end, and never call it normal
        i_long = alleles.index(longer)
        floor = ci[i_long][0] if ci and ci[i_long] else longer
        cat, source = categorize(gene, floor)
        if cat is RepeatCategory.NORMAL:
            cat = RepeatCategory.INDETERMINATE
    else:
        cat, source = categorize(gene, longer)
    note = [f"{n} allele{'s' if n > 1 else ''} sized {'/'.join(str(a) for a in alleles)} repeat units of {unit}",
            f"spanning reads per allele {'/'.join(str(s) for s in support)}", f"coverage {cov:.0f}x, read length {read_len}"]
    if entry["LocusId"] in {e["LocusId"] for e in extra_loci()}:
        note.append("this locus was added to the pinned tool's catalog by this program (data/repeat/extra_catalog_loci.json) and is sized by the same tool")
    if status is RepeatCallStatus.OUTSIDE_CALLER_RANGE:
        note.append("an allele is longer than the reads can span: its size is a LOWER BOUND (at least), from flanking and in-repeat reads")
    if gene in X_LINKED:
        note.append(f"X-linked; sex {'not determined' if sex is None else sex}")
    return RepeatCall(
        status=status, repeat_motif=unit, allele_1_repeat_count=alleles[0],
        allele_2_repeat_count=alleles[1] if n > 1 else None,
        confidence_interval=ci, read_support=min(support) if support else None,
        pathogenicity_category=cat, threshold_source=source, provenance="; ".join(note), **base)


def parse_expansionhunter(doc: dict, catalog: list[dict], *, sex: str | None, tag: str) -> RepeatScan:
    """ExpansionHunter's repeats.json -> a RepeatScan over every catalog locus. Pure: nothing here touches the tool or a file."""
    results = doc.get("LocusResults") or {}
    calls, covs, rls = [], [], []
    for e in catalog:
        r = results.get(e["LocusId"]) or {}
        if r.get("Coverage") is not None:
            covs.append(float(r["Coverage"]))
        if r.get("ReadLength"):
            rls.append(int(r["ReadLength"]))
        calls.append(translate_locus(e, r, sex=sex, tag=tag))
    return RepeatScan("called", tuple(calls), sex=sex, coverage=(sorted(covs)[len(covs) // 2] if covs else None),
                      read_length=(max(rls) if rls else None), provenance={"tool": "ExpansionHunter", "tag": tag, "status": "ran"})


def default_reference(build: str = "grch38") -> Path:
    """The reference FASTA ExpansionHunter reads flanks from, in bare contig names: reference/genome/GRCh38.fa, or the pinned hs37d5.fa for GRCh37."""
    return reference_dir() / "genome" / ("hs37d5.fa" if build == "grch37" else "GRCh38.fa")


def call_repeats(bam: str, work_dir: Path, *, reference: str | None = None, sex: str | None = None,
                 tools_root: Path | None = None, threads: int = 2, timeout: float = 3600.0, slice_workers: int = 1,
                 slice_reference: str | None = None, only: tuple[str, ...] | None = None) -> RepeatScan:
    """Run pinned ExpansionHunter on the catalog loci of `bam` (a local BAM/CRAM, or a public CRAM URL with `slice_reference` to decode it).

    `reference` is the FASTA ExpansionHunter reads flanks from, in Ensembl naming and of the alignment's build (default: reference/genome/GRCh38.fa, or hs37d5.fa for a GRCh37 alignment).
    `only` limits the run to those catalog loci (by LocusId): a validation of one locus reads and sizes only that locus."""
    _wrong = build_refusal(bam, BUILDS, reference=slice_reference or reference)
    if _wrong:
        return RepeatScan("not_assessed", reason=_wrong)
    try:
        tool = resolve_tool(TOOL_KEY, tools_root=tools_root)
    except ToolRefused as e:
        return RepeatScan("not_assessed", reason=str(e))
    from core.read_build import bam_build
    build = bam_build(bam, slice_reference or reference)
    fasta = Path(reference) if reference else default_reference(build)
    if not fasta.is_file():
        return RepeatScan("not_assessed", reason=f"the {'GRCh37 (hs37d5)' if build == 'grch37' else 'GRCh38'} reference FASTA ExpansionHunter needs is not installed",
                          provenance={"tool": tool.name, "tag": tool.tag, "status": "not_installed"})
    work_dir = Path(work_dir)
    refuse_synced_folder(work_dir)
    work_dir.mkdir(parents=True, exist_ok=True)
    catalog = load_catalog(tool.root, build)
    if only:
        keep = {x.upper() for x in only}
        catalog = [e for e in catalog if e["LocusId"].upper() in keep]
    with tempfile.TemporaryDirectory(dir=work_dir, prefix="repeats-") as tmp:
        t = Path(tmp)
        try:
            extract_slice(bam, catalog_regions(catalog), t / "slice.bam", naming="ensembl", reference=slice_reference or None,
                          workers=slice_workers)
        except Exception as e:                                   # a slice that cannot be read is "not assessed", never a genotype
            return RepeatScan("not_assessed", reason=f"could not read the repeat loci: {type(e).__name__}")
        merged = t / "catalog.json"                                   # the tool's own loci and the ones this program adds (load_catalog), written beside the slice
        merged.write_text(json.dumps(catalog))
        argv = [tool.path("bin", "ExpansionHunter"), "--reads", str(t / "slice.bam"), "--reference", str(fasta),
                "--variant-catalog", str(merged), "--output-prefix", str(t / "eh"), "--threads", str(threads)]
        if sex:
            argv += ["--sex", sex]
        run = run_tool(tool, argv, timeout=timeout)
        prov = run.provenance()
        if not run.usable:
            return RepeatScan("not_assessed", reason=f"ExpansionHunter {run.status.value}: {run.why()}", provenance=prov)
        try:
            doc = json.loads((t / "eh.json").read_text())
        except (OSError, ValueError) as e:
            return RepeatScan("not_assessed", reason=f"unreadable ExpansionHunter output: {e}", provenance=prov)
    return parse_expansionhunter(doc, catalog, sex=sex, tag=tool.tag)
