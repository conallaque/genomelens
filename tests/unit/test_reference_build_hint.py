# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""##reference build hints are whole tokens, never substrings (2026-09-26:
an hg19 PGP callset whose header path held random hex was read as GRCh38)."""
import gzip

import pytest

from core.genome_input import (declared_build_from_vcf_header,
                               detect_build_from_vcf_header,
                               reference_build_hint)


@pytest.mark.parametrize("value,want", [
    ("##reference=/tmp/tmpw2Q_t0/stgbcb298b7-81c1-46dc-a72a-5383457c0d0c/hg19.fa", "grch37"),
    ("##reference=/tmp/x/stg-4b38-9a1c-b38f/hg19.fa", "grch37"),
    ("##reference=/vbin/ref/hg19.fa", "grch37"),
    ("##reference=file:///refs/GRCh38/genome.fa", "grch38"),
    ("##reference=GRCh38_full_analysis_set_plus_decoy_hla.fa", "grch38"),
    ("##reference=GCA_000001405.15_GRCh38_no_alt_analysis_set.fna", "grch38"),
    ("##reference=human_g1k_v37.fasta", "grch37"),
    ("##reference=hs37d5.fa", "grch37"),
    ("##reference=Homo_sapiens_assembly38.fasta", "grch38"),
    ("##reference=Homo_sapiens_assembly19.fasta", "grch37"),
    ("##reference=/data/5383457c0d0c38/genome.fa", None),
    ("##reference=hg19_to_hg38_liftover.fa", None),
    ("##reference=", None)])
def test_reference_hint_uses_whole_tokens(value, want):
    assert reference_build_hint(value) == want


def test_a_header_with_random_hex_and_hg19_detects_grch37(tmp_path):
    p = tmp_path / "x.vcf.gz"
    with gzip.open(p, "wt") as f:
        f.write("##fileformat=VCFv4.1\n"
                "##reference=/tmp/t/stga0c3385a-55fe-4b38-b0fe-67a2d21304d4/hg19.fa\n"
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
                "chr1\t10177\t.\tA\tAC\t.\tPASS\t.\tGT\t0/1\n")
    assert detect_build_from_vcf_header(str(p)) == "grch37"
    assert declared_build_from_vcf_header(str(p)) == "grch37"
