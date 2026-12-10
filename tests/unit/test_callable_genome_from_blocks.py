# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The QC card says how much of the genome a sequence callset read, from its own blocks or mask (RC7 Q-03, 2026-12-02).

THE DEFECT. "Callability 100.0%" was the share of the file's RECORDS with a genotype: 100% for any VCF, printed beside large stretches
the file never read. A gVCF says where it read (reference blocks at the depth floor every block reader uses, plus its called records);
a callable-regions BED says it for a variants-only file; a variants-only file with neither cannot say, and the card now states that.

THE WHOLE PATH. A synthetic gVCF through the real intake (core.genome_input.enrich_and_profile_vcf), the profile into core.qc.run_qc,
and the figure onto the QC page and the coverage page. SYNTHETIC ONLY.
"""
from __future__ import annotations

import contextlib
import io

import pandas as pd

HEAD = ["##fileformat=VCFv4.2", "##contig=<ID=chr1,length=248956422>", "##contig=<ID=chrX,length=156040895>",
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">', '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',
        '##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description="Min depth">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS"]


def _run(tmp_path, records, mask=None):
    from core.callable_regions import use_mask
    from core.genome_input import enrich_and_profile_vcf
    from core.qc import run_qc
    p = tmp_path / "s.g.vcf"
    p.write_text("\n".join(HEAD + records) + "\n")
    e = pd.DataFrame(columns=["chrom", "pos", "genotype"])
    e.index.name = "rsid"
    ctx = use_mask(mask) if mask is not None else contextlib.nullcontext()
    with ctx, contextlib.redirect_stdout(io.StringIO()):
        df, profile = enrich_and_profile_vcf(e, str(p), "grch38", log=lambda *a, **k: None)
        return run_qc(df, filepath=str(p), file_format="vcf", vcf_path=str(p), build="grch38", vcf_profile=profile)


GVCF = ["chr1\t1\t.\tN\t<NON_REF>\t.\tPASS\tEND=1000000\tGT:MIN_DP\t0/0:30",      # read: 1,000,000 bases at 30x
        "chr1\t1000001\t.\tN\t<NON_REF>\t.\tPASS\tEND=1100000\tGT:MIN_DP\t0/0:3",  # thin: 100,000 bases at 3x
        "chr1\t1200000\t.\tA\tG,<NON_REF>\t50\tPASS\t.\tGT:DP\t0/1:31"]            # a called record: 1 base


def test_a_gvcf_reads_its_blocks_and_records_not_one_hundred_percent(tmp_path):
    qc = _run(tmp_path, GVCF)
    cg = qc["callable_genome"]
    assert (cg["basis"], cg["bases_read"], cg["bases_thin"]) == ("reference_blocks", 1_000_001, 100_000)
    assert cg["pct"] == round(100.0 * 1_000_001 / 2_911_224_070, 1)       # chromosomes 1-22 and X, ungapped: not a male
    assert "callability_pct" in qc                                           # the record call rate is still computed, under its own name


def test_a_variants_only_file_says_it_cannot_be_measured(tmp_path):
    qc = _run(tmp_path, ["chr1\t1200000\t.\tA\tG\t50\tPASS\t.\tGT\t0/1"])
    cg = qc["callable_genome"]
    assert cg["pct"] is None and "variants-only file" in cg["reason"]


def test_a_callable_regions_mask_is_measured(tmp_path):
    from core.callable_regions import CallableRegionMask
    mask = CallableRegionMask.from_intervals([("1", 0, 2_000_000), ("1", 1_500_000, 3_000_000)], name="synthetic.bed",
                                             assembly="grch38")
    cg = _run(tmp_path, ["chr1\t1200000\t.\tA\tG\t50\tPASS\t.\tGT\t0/1"], mask=mask)["callable_genome"]
    assert (cg["basis"], cg["bases_read"]) == ("callable_mask", 3_000_000)     # overlapping intervals merged


def test_the_qc_page_names_the_record_rate_and_prints_the_callable_genome(tmp_path):
    from report.pages.coverage import _quality_row
    from report.pages.qc import _callability_stat
    qc = _run(tmp_path, GVCF)
    html = _callability_stat(qc)
    assert f"Record call rate: <strong>{qc['callability_pct']}%</strong>" in html
    assert f"Callable genome: <strong>{qc['callable_genome']['pct']}%" in html and "Callability:" not in html
    assert "callable genome" in _quality_row(qc)
    vo = _run(tmp_path, ["chr1\t1200000\t.\tA\tG\t50\tPASS\t.\tGT\t0/1"])
    assert "Callable genome: <strong>not measurable</strong>" in _callability_stat(vo)


def test_an_array_keeps_its_callability_line():
    from report.pages.qc import _callability_stat
    assert _callability_stat({"callability_pct": 99.2}) == "Callability: <strong>99.2%</strong>"
