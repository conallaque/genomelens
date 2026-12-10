# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A GRCh37 gVCF's QC card shows the share of the genome it read, as a GRCh38 one does (ledger E-869, 2026-12-05).

THE GAP. `core.qc.callable_genome` knew the ungapped chromosome lengths of GRCh38 only, so once E-866 gave it a gVCF's profile, a GRCh37 gVCF's QC card and coverage row printed "Callable genome: 2.71 Gb
read ..." with no share (the project's input is a GRCh37 gVCF). The GRCh37 table is the one NCBI publishes for GRCh37.p13; its source, and its cross-check against the pinned hs37d5.fa, are in the comment at
`core.qc._GRCH37_UNGAPPED`.

THE WHOLE PATH. A synthetic GRCh37 gVCF through the real intake (`core.genome_input.enrich_and_profile_vcf`), the profile into `core.qc.run_qc`, and the figure onto the QC page and the coverage page. SYNTHETIC ONLY.
"""
from __future__ import annotations

import contextlib
import io

import pandas as pd

from core import qc as Q

#: NCBI GRCh37.p13 "total-length" of each assembled molecule, from the same assembly statistics file as the ungapped lengths.
TOTAL_LENGTH_37 = {"1": 249250621, "2": 243199373, "3": 198022430, "4": 191154276, "5": 180915260, "6": 171115067, "7": 159138663, "8": 146364022,
                   "9": 141213431, "10": 135534747, "11": 135006516, "12": 133851895, "13": 115169878, "14": 107349540, "15": 102531392, "16": 90354753,
                   "17": 81195210, "18": 78077248, "19": 59128983, "20": 63025520, "21": 48129895, "22": 51304566, "X": 155270560, "Y": 59373566}

HEAD = ["##fileformat=VCFv4.2", "##contig=<ID=1,length=249250621>", "##contig=<ID=X,length=155270560>",
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">', '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',
        '##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description="Min depth">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS"]
GVCF37 = ["1\t1\t.\tN\t<NON_REF>\t.\tPASS\tEND=100000000\tGT:MIN_DP\t0/0:30",             # read: 100,000,000 bases at 30x
          "1\t100000001\t.\tN\t<NON_REF>\t.\tPASS\tEND=110000000\tGT:MIN_DP\t0/0:3",      # thin: 10,000,000 bases at 3x
          "1\t120000000\t.\tA\tG,<NON_REF>\t50\tPASS\t.\tGT:DP\t0/1:31"]                  # a called record: 1 base


def _profile(tmp_path, records):
    from core.genome_input import enrich_and_profile_vcf
    p = tmp_path / "s37.g.vcf"
    p.write_text("\n".join(HEAD + records) + "\n")
    e = pd.DataFrame(columns=["chrom", "pos", "genotype"])
    e.index.name = "rsid"
    with contextlib.redirect_stdout(io.StringIO()):
        df, profile = enrich_and_profile_vcf(e, str(p), "grch37", log=lambda *a, **k: None)
    return p, df, profile


def _qc(p, df, profile):
    with contextlib.redirect_stdout(io.StringIO()):
        return Q.run_qc(df, filepath=str(p), file_format="vcf", vcf_path=str(p), build="grch37", vcf_profile=profile)


def test_the_grch37_table_is_ncbis_published_one():
    t = Q._GRCH37_UNGAPPED
    assert set(t) == set(TOTAL_LENGTH_37) == set(Q._GRCH38_UNGAPPED)
    assert all(0 < t[c] <= TOTAL_LENGTH_37[c] for c in t)
    assert sum(t[c] for c in [str(i) for i in range(1, 23)] + ["X"]) == 2_835_673_629
    assert sum(t.values()) == 2_861_327_195
    assert t["1"] == 225_280_621 and t["X"] == 151_100_560 and t["Y"] == 25_653_566
    by_build = Q._UNGAPPED_BY_BUILD
    assert by_build == {"grch38": Q._GRCH38_UNGAPPED, "grch37": t} and sum(Q._GRCH38_UNGAPPED.values()) == 2_937_639_113    # GRCh38's own table is untouched


def test_a_grch37_gvcf_reads_its_share_of_the_genome(tmp_path):
    p, df, profile = _profile(tmp_path, GVCF37)
    cg = _qc(p, df, profile)["callable_genome"]
    assert (cg["basis"], cg["bases_read"], cg["bases_thin"]) == ("reference_blocks", 100_000_001, 10_000_000)
    assert cg["denominator"] == 2_835_673_629                                             # chromosomes 1-22 and X, ungapped: not a male
    assert cg["pct"] == round(100.0 * 100_000_001 / 2_835_673_629, 1) == 3.5
    assert "3.5% of the 2.84 Gb ungapped chromosomes 1-22 and X" in cg["text"]


def test_a_male_callset_adds_the_y_chromosome_to_the_denominator(tmp_path):
    _, _, profile = _profile(tmp_path, GVCF37)
    cg = Q.callable_genome(profile, "grch37", "male")
    assert cg["denominator"] == 2_861_327_195 and cg["pct"] == round(100.0 * 100_000_001 / 2_861_327_195, 1) == 3.5
    assert "and Y" in cg["text"]
    assert Q.callable_genome(profile, "GRCh37", "female")["denominator"] == 2_835_673_629           # the build's spelling does not matter


def test_the_qc_and_coverage_pages_print_the_grch37_share(tmp_path):
    from report.pages.coverage import _quality_row
    from report.pages.qc import _callability_stat
    p, df, profile = _profile(tmp_path, GVCF37)
    qc = _qc(p, df, profile)
    html = _callability_stat(qc)
    assert "Callable genome: <strong>3.5%</strong>" in html
    assert "callable genome" in _quality_row(qc)


def test_a_build_with_no_table_still_gets_the_gb_read_and_no_share(tmp_path):
    _, _, profile = _profile(tmp_path, GVCF37)
    for build in ("hg19", "unknown", ""):
        cg = Q.callable_genome(profile, build, None)
        assert cg["basis"] == "reference_blocks" and cg["denominator"] is None and cg["pct"] is None, build
        assert "Gb read" in cg["text"]
