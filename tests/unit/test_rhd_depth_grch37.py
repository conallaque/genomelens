# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""RhD from read depth on a GRCh37 whole-genome gVCF (RC9, 2026-12-05): the gene body and its two neighbor windows are read at their GRCh37 positions, never the GRCh38 ones.

The GRCh37 windows are the GRCh38 ones moved by 326,491 bases (each edge lifted through Ensembl's open assembly mapping, with the 31 bases around it identical on hs37d5 and GRCh38). The synthetic gVCFs below pin the same bands as the GRCh38 test
(`test_rhd_depth_wgs_2026_10_12.py`): no copy, one copy, two copies, between the bands not called, and a variant-only file never Rh-negative.
"""
from __future__ import annotations

import pandas as pd
import pysam
import pytest

from core import assay
from core.evidence import EvidenceReader, use_reader
from wellness import blood_type as BT
from wellness.blood_type import analyze_rhd

_HDR = ("##fileformat=VCFv4.2\n##DRAGENVersion=<ID=dragen,Version=\"SW: 07.021.624.3.10.9\">\n##contig=<ID=1,length=249250621>\n##ALT=<ID=NON_REF,Description=\"any\">\n"
        "##INFO=<ID=END,Number=1,Type=Integer,Description=\"end\">\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"gt\">\n##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"dp\">\n"
        "##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description=\"mindp\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSYN\n")
_SHIFT = 326_491


def _block(start, end, dp):
    return f"1\t{start}\t.\tN\t<NON_REF>\t.\tPASS\tEND={end}\tGT:DP:MIN_DP\t0/0:{dp}:{dp}\n"


def _gvcf(tmp_path, rhd_dp, *, shift=_SHIFT, blocks=True):
    if blocks:
        body = _block(25_190_000 + shift, 25_272_392 + shift, 30) + _block(25_272_393 + shift, 25_330_445 + shift, rhd_dp) + _block(25_330_446 + shift, 25_360_000 + shift, 30)
    else:
        body = f"1\t{25_200_100 + shift}\t.\tA\tG\t50\tPASS\t.\tGT:DP\t0/1:30\n"
    p = tmp_path / "SYN37.genome.vcf"
    p.write_text(_HDR + body)
    pysam.tabix_index(str(p), preset="vcf", force=True)
    return str(p) + ".gz"


def _df(build="grch37"):
    df = pd.DataFrame({"genotype": {}})
    df.index.name = "rsid"
    assay.stamp(df, assay.WGS)
    df.attrs["build"] = build
    return df


def _rhd(path, build="grch37"):
    with use_reader(EvidenceReader(path, assembly=build)):
        return analyze_rhd(_df(build))


def test_the_grch37_windows_are_the_grch38_ones_moved_by_the_assembly_offset():
    assert BT._RHD_GRCH37[1:] == tuple(x + _SHIFT for x in BT._RHD_GRCH38[1:])
    assert tuple(w[1:] for w in BT._RHD_DEPTH_REFS_GRCH37) == tuple(tuple(x + _SHIFT for x in w[1:]) for w in BT._RHD_DEPTH_REFS_GRCH38)


@pytest.mark.parametrize("rhd_dp, status", [(0, "Rh-negative (Rh-)"), (14, "Rh-positive (Rh+)"), (26, "Rh-positive (Rh+)")])
def test_depth_across_rhd_sets_the_rh_call_on_grch37(tmp_path, rhd_dp, status):
    assert _rhd(_gvcf(tmp_path, rhd_dp))["status"] == status


def test_a_ratio_between_the_bands_is_not_called_on_grch37(tmp_path):
    assert _rhd(_gvcf(tmp_path, 6))["status"] == "Indeterminate"


def test_a_variant_only_grch37_vcf_is_never_called_rh_negative(tmp_path):
    assert _rhd(_gvcf(tmp_path, 0, blocks=False))["status"] == "Undetermined"


def test_blocks_at_the_grch38_positions_on_a_grch37_callset_are_not_read(tmp_path):
    """A GRCh37 file whose blocks sit at the GRCh38 numbers (it cannot be a real GRCh37 gVCF) gives nothing at the GRCh37 windows: Undetermined, never Rh-negative."""
    assert _rhd(_gvcf(tmp_path, 0, shift=0))["status"] == "Undetermined"
