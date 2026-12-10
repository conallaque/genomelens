# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""RhD from read depth on a whole-genome gVCF.

On a chip, Rh came from probe call-rate across RHD; on sequencing that test
is invalid, and nothing replaced it, so every WGS report printed no blood
group ("—"). A gVCF states depth directly. Calibrated on 21 public 1000
Genomes DRAGEN gVCFs (docs/evidence/RHD-DEPTH-CALIBRATION.md); these
synthetic gVCFs pin the bands and, above all, that a variant-only VCF --
quiet across RHD because nothing was reported, not because DNA is missing --
is never called Rh-negative.
"""
from __future__ import annotations

import pandas as pd
import pysam
import pytest

from core import assay
from core.evidence import EvidenceReader, use_reader
from wellness.blood_type import analyze_blood_type, analyze_rhd

_HDR = (
    "##fileformat=VCFv4.2\n"
    '##DRAGENVersion=<ID=dragen,Version="SW: 07.021.624.3.10.9">\n'
    "##contig=<ID=chr1,length=248956422>\n"
    '##ALT=<ID=NON_REF,Description="any">\n'
    '##INFO=<ID=END,Number=1,Type=Integer,Description="end">\n'
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="gt">\n'
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="dp">\n'
    '##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description="mindp">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSYN\n")


def _block(start, end, dp):
    return f"chr1\t{start}\t.\tN\t<NON_REF>\t.\tPASS\tEND={end}\tGT:DP:MIN_DP\t0/0:{dp}:{dp}\n"


def _gvcf(tmp_path, rhd_dp, blocks=True):
    if blocks:
        body = (_block(25_190_000, 25_272_392, 30) + _block(25_272_393, 25_330_445, rhd_dp)
                + _block(25_330_446, 25_360_000, 30))
    else:   # variant-only: one SNV far from RHD, nothing else reported
        body = "chr1\t25200100\t.\tA\tG\t50\tPASS\t.\tGT:DP\t0/1:30\n"
    p = tmp_path / "SYN.genome.vcf"
    p.write_text(_HDR + body)
    pysam.tabix_index(str(p), preset="vcf", force=True)
    return str(p) + ".gz"


def _wgs_df():
    df = pd.DataFrame({"genotype": {}})
    df.index.name = "rsid"
    assay.stamp(df, assay.WGS)
    df.attrs["build"] = "grch38"
    return df


def _rhd(path):
    with use_reader(EvidenceReader(path, assembly="grch38")):
        return analyze_rhd(_wgs_df())


@pytest.mark.parametrize("rhd_dp, status", [
    (0, "Rh-negative (Rh-)"),     # deleted on both chromosomes
    (14, "Rh-positive (Rh+)"),    # one copy (ratio 0.47)
    (26, "Rh-positive (Rh+)"),    # two copies (ratio 0.87)
])
def test_depth_across_rhd_sets_the_rh_call(tmp_path, rhd_dp, status):
    assert _rhd(_gvcf(tmp_path, rhd_dp))["status"] == status


def test_a_ratio_between_the_bands_is_not_called(tmp_path):
    assert _rhd(_gvcf(tmp_path, 6))["status"] == "Indeterminate"      # ratio 0.20


def test_one_copy_says_it_carries_the_deletion(tmp_path):
    assert "one RHD copy" in _rhd(_gvcf(tmp_path, 14))["method"]


def test_a_variant_only_vcf_is_never_called_rh_negative(tmp_path):
    """The failure this guards: no rows across RHD read as no DNA."""
    r = _rhd(_gvcf(tmp_path, 0, blocks=False))
    assert r["status"] == "Undetermined"


def test_a_grch37_callset_is_not_read_with_grch38_spans(tmp_path):
    path = _gvcf(tmp_path, 0)
    df = _wgs_df()
    df.attrs["build"] = "grch37"
    with use_reader(EvidenceReader(path, assembly="grch37")):
        assert analyze_rhd(df)["status"] == "Undetermined"


def test_the_headline_blood_group_fills_in_on_wgs(tmp_path):
    with use_reader(EvidenceReader(_gvcf(tmp_path, 0), assembly="grch38")):
        df = _wgs_df()
        df.loc["rs8176719", "genotype"] = "DD"          # O/O
        r = analyze_blood_type(df)
    assert r["combined"] == "O-"
