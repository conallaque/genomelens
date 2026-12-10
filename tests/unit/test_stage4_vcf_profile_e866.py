# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Stage 4 hands the VCF profile to the stages after it (ledger E-866, found by a rehearsal on public data, 2026-12-05).

THE DEFECT. `pipeline/stages/vcf.py` builds `vcf_profile` (the record classes of the callset, its reference blocks among them) and its closing
`ctx.save` named three other things, so the profile never reached stage 7. `core.qc.callable_genome` then read an empty profile on every run, and the
QC card said "a variants-only file records only where the person differs" under a gVCF that has reference blocks. `test_callable_genome_from_blocks.py`
hands the profile to `run_qc` itself, so it could not see the gap.

THE WHOLE PATH. Stage 4 on a synthetic gVCF, then the profile it left in the context into `run_qc` the way stage 7 reads it. SYNTHETIC ONLY.
"""
from __future__ import annotations

import contextlib
import io
from types import SimpleNamespace

import pandas as pd

from pipeline.context import RunContext
from pipeline.stages import vcf as stage4

HEAD = ["##fileformat=VCFv4.2", "##contig=<ID=chr1,length=248956422>",
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">', '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',
        '##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description="Min depth">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS"]
GVCF = ["chr1\t1\t.\tN\t<NON_REF>\t.\tPASS\tEND=1000000\tGT:MIN_DP\t0/0:30",
        "chr1\t1000001\t.\tN\t<NON_REF>\t.\tPASS\tEND=1100000\tGT:MIN_DP\t0/0:3",
        "chr1\t1200000\t.\tA\tG,<NON_REF>\t50\tPASS\t.\tGT:DP\t0/1:31"]
VARIANTS_ONLY = ["chr1\t1200000\t.\tA\tG\t50\tPASS\t.\tGT\t0/1"]


def _frame() -> pd.DataFrame:
    frame = pd.DataFrame(columns=["chrom", "pos", "genotype"])
    frame.index.name = "rsid"
    return frame


def _stage4(path, build="grch38") -> RunContext:
    ctx = RunContext(SimpleNamespace(dna_file=str(path), assay_scope=None))
    ctx.detected_build = build
    ctx.snps_df = _frame()
    with contextlib.redirect_stdout(io.StringIO()):
        stage4.run(ctx)
    return ctx


def _qc_as_stage_7_reads_it(ctx, path):
    """The two lines of `pipeline/stages/core_analyses.py` that take the profile out of the context and hand it to `run_qc` for a VCF."""
    from core.qc import run_qc
    vcf_profile = ctx.vcf_profile if "vcf_profile" in ctx else None
    return run_qc(ctx.snps_df, filepath=str(path), file_format="vcf", vcf_path=str(path), build="grch38", vcf_profile=vcf_profile)


def test_stage_4_leaves_the_profile_of_a_gvcf_for_the_qc_stage(tmp_path):
    p = tmp_path / "s.g.vcf"
    p.write_text("\n".join(HEAD + GVCF) + "\n")
    ctx = _stage4(p)
    assert "vcf_profile" in ctx and ctx.vcf_profile["reference_blocks"] == 2
    cg = _qc_as_stage_7_reads_it(ctx, p)["callable_genome"]
    assert (cg["basis"], cg["bases_read"], cg["bases_thin"]) == ("reference_blocks", 1_000_001, 100_000)
    assert "variants-only" not in str(cg)


def test_a_variants_only_file_still_says_it_cannot_be_measured(tmp_path):
    p = tmp_path / "s.vcf"
    p.write_text("\n".join(HEAD + VARIANTS_ONLY) + "\n")
    ctx = _stage4(p)
    assert "vcf_profile" in ctx and ctx.vcf_profile["reference_blocks"] == 0
    cg = _qc_as_stage_7_reads_it(ctx, p)["callable_genome"]
    assert cg["pct"] is None and "variants-only file" in cg["reason"]


def test_a_file_that_is_not_a_vcf_leaves_no_profile(tmp_path):
    p = tmp_path / "array.txt"
    p.write_text("# rsid\tchromosome\tposition\tgenotype\nrs1\t1\t100\tAA\n")
    ctx = _stage4(p, build="grch37")
    assert "vcf_profile" not in ctx                       # stage 7 reads `None`, as it did before


def test_the_stage_names_the_profile_among_the_things_it_writes():
    assert "vcf_profile" in stage4.run.__doc__.split("Writes:")[1]
