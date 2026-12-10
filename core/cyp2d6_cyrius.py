# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""CYP2D6 star alleles with copy number, from the reads, by Cyrius v1.1.1 (Apache-2.0 at that tag; PolyForm Strict on master). 2026-10-20.

WHY A CALLER. A small-variant VCF cannot see CYP2D6's whole-gene deletion (*5), its duplications (*1x2, *2x2 ...) or its CYP2D6/CYP2D7
hybrids (*13, *36, *68); pgx/state.py says so and refuses an ultrarapid call. Cyrius reads depth and the paralog-specific sites from the
alignment and reports a diplotype including those structures (Chen et al. 2021, Pharmacogenomics J; 99.3% concordance on 144 truth
samples after the authors' retraining).

HOW. The reads in Cyrius's own regions (its data/CYP2D6_region_38.bed: the CYP2D6/CYP2D7 locus plus ~40 depth-normalization windows) are
copied into a private slice in the `chr`-prefixed naming Cyrius looks them up by (core/read_slices.py), and the pinned tool runs on the
slice through core/external_callers.py. Nothing else of the genome is read.

WHAT A RESULT MAY SAY. `called` carries Cyrius's diplotype string unchanged and its filter. `no_call` is Cyrius declining (it prints None),
and `not_assessed` is the tool not running at all; neither is a genotype, and a consumer must treat both as "not assessed", never as normal
function. Translating a diplotype to a phenotype is pgx/'s job (CPIC activity scores), not this module's.
"""
from __future__ import annotations

import csv
import sys
import tempfile
from dataclasses import dataclass, field
from pathlib import Path

from core.external_callers import ToolRefused, resolve_tool, run_tool
from core.read_build import build_refusal, tool_genome
from core.read_slices import extract_slice, refuse_synced_folder

#: the assemblies this caller's catalog, regions, FASTA and options are written for; an alignment of another build comes back `not_assessed` (RC9, ledger E-712)
BUILDS = ("grch37", "grch38")                  # Cyrius ships its region and variant tables for 19, 37 and 38 (RC9 step 2, E-713)

TOOL_KEY = "cyrius"
LOCUS_MARGIN = 5_000
WINDOW_MARGIN = 200                  # a read overlapping a window starts at most a read length before it


@dataclass(frozen=True)
class Cyp2d6Call:
    status: str                       # "called" | "no_call" | "not_assessed"
    diplotype: str | None = None      # Cyrius's string, e.g. "*1/*2", "*4/*68+*4", "*1x2/*2"
    filter: str = ""                  # Cyrius's Filter column (PASS, More_than_one_possible_genotype, ...)
    reason: str = ""
    provenance: dict = field(default_factory=dict)

    @property
    def usable(self) -> bool:
        return self.status == "called" and self.diplotype is not None


def cyrius_regions(tool_root: Path, genome: str = "38") -> list[tuple[str, int, int]]:
    """Cyrius's own regions for `genome` (38, 37 or 19), widened: its CYP2D6/2D7 rows by LOCUS_MARGIN, the normalization windows by WINDOW_MARGIN."""
    bed = Path(tool_root) / "data" / f"CYP2D6_region_{genome}.bed"
    out = []
    for line in bed.read_text().splitlines():
        c = line.split("\t")
        if len(c) < 5:
            continue
        m = WINDOW_MARGIN if c[4] == "norm" else LOCUS_MARGIN
        out.append((c[0], max(0, int(c[1]) - m), int(c[2]) + m))
    return out


def parse_cyrius_tsv(path: Path) -> tuple[str | None, str]:
    """(diplotype or None, filter) from Cyrius's output table (columns Sample, Genotype, Filter)."""
    with open(path) as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    if len(rows) != 1:
        raise ValueError(f"expected one sample row, found {len(rows)}")
    g = (rows[0].get("Genotype") or "").strip()
    return (None if g in ("", "None", "NA") else g), (rows[0].get("Filter") or "").strip()


def call_cyp2d6(bam: str, work_dir: Path, *, reference: str | None = None, tools_root: Path | None = None,
                threads: int = 2, timeout: float = 1800.0, slice_workers: int = 1) -> Cyp2d6Call:
    """Run pinned Cyrius on the CYP2D6 slice of `bam` (local BAM/CRAM, or a public CRAM URL with `reference`)."""
    _wrong = build_refusal(bam, BUILDS, reference=reference)
    if _wrong:
        return Cyp2d6Call("not_assessed", reason=_wrong)
    try:
        tool = resolve_tool(TOOL_KEY, tools_root=tools_root)
    except ToolRefused as e:
        return Cyp2d6Call("not_assessed", reason=str(e))
    work_dir = Path(work_dir)
    refuse_synced_folder(work_dir)
    work_dir.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=work_dir, prefix="cyp2d6-") as tmp:
        t = Path(tmp)
        genome, naming = tool_genome(bam, reference)
        try:
            extract_slice(bam, cyrius_regions(tool.root, genome), t / "slice.bam", naming=naming, reference=reference,
                          workers=slice_workers)
        except Exception as e:                                   # a slice that cannot be read is "not assessed", never a genotype
            return Cyp2d6Call("not_assessed", reason=f"could not read the CYP2D6 regions: {type(e).__name__}")
        (t / "manifest.txt").write_text(str(t / "slice.bam") + "\n")
        run = run_tool(tool, [sys.executable, tool.path("star_caller.py"), "--manifest", str(t / "manifest.txt"), "--genome", genome,
                              "--prefix", "cyp2d6", "--outDir", str(t / "out"), "--threads", str(threads)], timeout=timeout)
        prov = run.provenance()
        if not run.usable:
            return Cyp2d6Call("not_assessed", reason=f"Cyrius {run.status.value}: {run.why()}", provenance=prov)
        try:
            dip, flt = parse_cyrius_tsv(t / "out" / "cyp2d6.tsv")
        except (OSError, ValueError) as e:
            return Cyp2d6Call("not_assessed", reason=f"unreadable Cyrius output: {e}", provenance=prov)
    if dip is None:
        return Cyp2d6Call("no_call", filter=flt, reason="Cyrius made no confident call", provenance=prov)
    return Cyp2d6Call("called", diplotype=dip, filter=flt, provenance=prov)
