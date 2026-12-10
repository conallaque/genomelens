# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Direct HLA class I typing from the reads, by T1K v1.0.10 (MIT). 2026-10-20.

WHY. core/hla_state.py types HLA only by tag SNPs, so no allele can be reported absent, and HLA-B*15:02 and HLA-A*31:01 have no tag at all.
T1K aligns the reads from the HLA genes to the IPD-IMGT/HLA allele sequences and reports two alleles per gene (Song et al. 2023, Genome
Research). The allele database is fetched by T1K's own build step into the tools folder and never vendored: IPD-IMGT/HLA is CC BY-ND
(core/caller_licensing.py REFERENCE_DATA["imgt_hla"]).

HOW. The reads of the MHC (chr6 28.5-33.5 Mb, plus any HLA-* alt contigs a public CRAM carries) are copied into a private slice
(core/read_slices.py), written as FASTQ, and T1K aligns them itself with its WGS preset, so contig naming never matters.

WHAT A RESULT MAY SAY. Alleles are reduced to two fields (B*57:01), the resolution the drug guidelines use. T1K recommends ignoring an
allele with quality <= 0; such an allele is kept as `low_quality`, and a gene with one is not usable for an absence claim. `not_assessed`
is the tool not running; it is never "negative for B*57:01".
"""
from __future__ import annotations

import csv
import re
import tempfile
from dataclasses import dataclass, field
from pathlib import Path

from core.external_callers import ToolRefused, resolve_tool, run_tool
from core.read_build import bam_build, build_refusal
from core.read_slices import extract_slice, refuse_synced_folder, write_fastq

#: the assemblies this caller's catalog, regions, FASTA and options are written for; an alignment of another build comes back `not_assessed` (RC9, ledger E-712)
BUILDS = ("grch37", "grch38")                  # T1K types from the extracted reads and its own HLA index, so only the extraction window depends on the build (RC9 step 2, E-713)

TOOL_KEY = "t1k"
MHC = ("chr6", 28_500_000, 33_500_000)
#: the window of the MHC the reads are taken from, by build: GRCh37 starts about 22 kb earlier (its MHC is chr6:28,477,797-33,448,354, GRCh38 28,510,120-33,480,577); the alt-haplotype contigs GRCh37 carries (GL000250.1 and its kin) are not read
MHC_BY_BUILD = {"grch38": MHC, "grch37": ("6", 28_450_000, 33_500_000)}
CLASS_I = ("HLA-A", "HLA-B", "HLA-C")
CLASS_II = ("HLA-DRB1", "HLA-DQA1", "HLA-DQB1", "HLA-DPB1")
INDEX = ("hlaidx", "hlaidx_dna_seq.fa")
#: the floor an allele must clear before an absence claim rests on it (T1K recommends ignoring an allele with quality <= 0)
QUALITY_FLOOR_TEXT = "T1K allele quality above 0 at both alleles of the gene"


@dataclass(frozen=True)
class HlaAllele:
    allele: str          # two fields, e.g. "B*57:01"
    quality: float
    abundance: float

    @property
    def confident(self) -> bool:
        return self.quality > 0


@dataclass(frozen=True)
class HlaTyping:
    status: str                                    # "called" | "not_assessed"
    genes: dict = field(default_factory=dict)      # "HLA-B" -> (HlaAllele, HlaAllele | None)
    reason: str = ""
    provenance: dict = field(default_factory=dict)

    def carries(self, allele: str) -> bool | None:
        """True / False when the gene is typed with confident alleles; None when it cannot be said."""
        gene = "HLA-" + allele.split("*")[0]
        pair = self.genes.get(gene)
        if self.status != "called" or not pair or any(a is None or not a.confident for a in pair):
            return None
        return any(a.allele == allele for a in pair)


def two_field(name: str) -> str:
    """Two fields, keeping a null allele's N (E-339): A*31:01:02:03N is not expressed, so it reads A*31:01N, never the carbamazepine
    risk allele A*31:01. L, S and Q alleles are expressed and keep their two-field name."""
    m = re.match(r"^(?:HLA-)?([A-Z0-9]+)\*(\d+):(\d+)(?::\d+)*([NLSQ])?$", name.strip())
    if not m:
        m2 = re.match(r"^(?:HLA-)?([A-Z0-9]+)\*(\d+):(\d+)", name.strip())
        return f"{m2.group(1)}*{m2.group(2)}:{m2.group(3)}" if m2 else name.strip()
    return f"{m.group(1)}*{m.group(2)}:{m.group(3)}" + ("N" if m.group(4) == "N" else "")


def parse_t1k_genotype(path: Path) -> dict:
    """gene -> (allele_1, allele_2 or None) from T1K's *_genotype.tsv (gene, n, a1, ab1, q1, a2, ab2, q2, secondary)."""
    out = {}
    with open(path) as f:
        for c in csv.reader(f, delimiter="\t"):
            if len(c) < 8:
                continue
            def _al(a, ab, q):
                return None if a == "." else HlaAllele(two_field(a), float(q), float(ab))
            a1, a2 = _al(c[2], c[3], c[4]), _al(c[5], c[6], c[7])
            if a1 is not None and a2 is None and int(c[1]) == 1:
                a2 = a1                                       # one distinct allele reported: homozygous
            out[c[0]] = (a1, a2)
    return out


def hla_input_from_typing(ht: HlaTyping) -> dict | None:
    """The HLA typing input the rest of the program reads, from a T1K result (G3 L6 / D-A-318, 2026-12-03); None when the typing did not run.

    `alleles` is class I exactly as it always was (genes with two confident alleles). Class II alleles, again only of genes with two confident alleles, ride beside it under `class_ii_alleles` so that
    only a reader that asks for them (the allergy section, `risk.allergy_genetics.allergy_hla_typing`) sees them: the HLA imputation and the drug-gene cards read `alleles` and are unchanged."""
    if ht.status != "called":
        return None

    def confident(genes):
        return [a.allele for g in genes for pr in [ht.genes.get(g)] if pr and all(a is not None and a.confident for a in pr) for a in pr]

    unsure = [g for g in CLASS_I if ht.genes.get(g) and not all(a is not None and a.confident for a in ht.genes[g])]
    return {"alleles": confident(CLASS_I), "class_ii_alleles": confident(CLASS_II), "method": "direct", "resolution": "two_field",
            "typed_not_confident": unsure, "quality_floor": QUALITY_FLOOR_TEXT,       # class I genes T1K typed but not at quality above 0 at both alleles: "not determined from reads", never "not carried"
            "source": f"T1K {ht.provenance.get('tag')} on this WGS alignment: computational typing from the reads, not a clinical laboratory result"}


def type_hla(bam: str, work_dir: Path, *, reference: str | None = None, tools_root: Path | None = None,
             threads: int = 4, timeout: float = 3600.0, slice_workers: int = 1) -> HlaTyping:
    _wrong = build_refusal(bam, BUILDS, reference=reference)
    if _wrong:
        return HlaTyping("not_assessed", reason=_wrong)
    try:
        tool = resolve_tool(TOOL_KEY, tools_root=tools_root)
    except ToolRefused as e:
        return HlaTyping("not_assessed", reason=str(e))
    idx = Path(tool.path(*INDEX))
    if not idx.is_file():
        return HlaTyping("not_assessed", reason="the T1K HLA index is not built (perl t1k-build.pl -o hlaidx --download IPD-IMGT/HLA)")
    work_dir = Path(work_dir)
    refuse_synced_folder(work_dir)
    work_dir.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=work_dir, prefix="hla-") as tmp:
        t = Path(tmp)
        try:
            win = MHC_BY_BUILD.get(bam_build(bam, reference), MHC)
            extract_slice(bam, [(win[0], s, min(s + 500_000, win[2])) for s in range(win[1], win[2], 500_000)], t / "mhc.bam",
                          naming="ucsc", reference=reference, extra_contig_prefixes=("HLA-",), workers=slice_workers)
            n = write_fastq(t / "mhc.bam", t / "mhc.fq")
        except Exception as e:
            return HlaTyping("not_assessed", reason=f"could not read the MHC region: {type(e).__name__}")
        if n == 0:
            return HlaTyping("not_assessed", reason="no reads in the MHC region")
        run = run_tool(tool, [tool.path("run-t1k"), "-u", str(t / "mhc.fq"), "--preset", "hla-wgs", "-f", str(idx),
                              "-t", str(threads), "-o", "hla", "--od", str(t / "out")], timeout=timeout)
        prov = run.provenance()
        if not run.usable:
            return HlaTyping("not_assessed", reason=f"T1K {run.status.value}: {run.why()}", provenance=prov)
        try:
            genes = parse_t1k_genotype(t / "out" / "hla_genotype.tsv")
        except (OSError, ValueError) as e:
            return HlaTyping("not_assessed", reason=f"unreadable T1K output: {e}", provenance=prov)
    return HlaTyping("called", genes=genes, provenance=prov)
