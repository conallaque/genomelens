# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""CYP2D6 *3/*6 resolve from what the genome's own file says.

A whole-genome gVCF from a local-assembly caller states, for the two
single-base deletions that switch CYP2D6 off, either a variant record
(carrier) or a covering reference block at depth (not a carrier). Reading that
-- through `core.evidence`, which holds the per-caller rule -- is the primary
route; a callable-region mask is only the fallback for a callset that carries
no such evidence. A pileup caller's blocks do NOT exclude a short indel, so
the same file from `bcftools mpileup` stays unresolved.
"""
from __future__ import annotations

import os

import pandas as pd
import pytest

from core.variant_norm import _DEFAULT_FASTA

pysam = pytest.importorskip("pysam")

import pgx.core as pc
from core import assay
from core.evidence import EvidenceReader, indel_dose_from_evidence, use_reader

#: Reading an indel from the callset normalizes it against the GRCh38 reference genome: downloaded data that a fresh
#: clone does not have. Without it every lookup is None, so a test that expects None would pass for the wrong reason;
#: those skip as well. Only the no-reader test runs without it.
needs_ref = pytest.mark.skipif(not os.path.exists(_DEFAULT_FASTA), reason="needs the GRCh38 reference genome, "
                               "reference/genome/GRCh38.fa (python setup.py --genome)")

STAR3, STAR6 = "rs35742686", "rs5030655"

HEADER = (
    "##fileformat=VCFv4.2\n"
    "##reference=GRCh38\n"
    "{source}\n"
    "##contig=<ID=22,length=50818468>\n"
    '##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n'
    '##INFO=<ID=MinDP,Number=1,Type=Integer,Description="Min DP">\n'
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
    '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">\n'
    '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n")

#: one block over both deletion sites, 30x
BLOCK = "22\t42128000\t.\tA\t<*>\t.\t.\tEND=42130000;MinDP=30\tGT:DP:GQ\t0/0:30:60\n"
#: *3 present as a heterozygous variant record instead (CT>C at 42128241)
STAR3_HET = "22\t42128241\t.\tCT\tC\t55\tPASS\t.\tGT:DP:AD:GQ\t0/1:32:16,16:60\n"


def _reader(tmp_path, body, source):
    raw = tmp_path / "t.vcf"
    raw.write_text(HEADER.format(source=source) + body)
    gz = str(raw) + ".gz"
    pysam.tabix_compress(str(raw), gz, force=True)
    pysam.tabix_index(gz, preset="vcf", force=True)
    return EvidenceReader(gz)


@needs_ref
def test_a_local_assembly_gvcf_block_excludes_both_deletions(tmp_path):
    r = _reader(tmp_path, BLOCK, "##source=DeepVariant")
    assert r.capability.refblock_excludes_indels
    with use_reader(r):
        assert indel_dose_from_evidence(STAR3) == 0
        assert indel_dose_from_evidence(STAR6) == 0


@needs_ref
def test_a_pileup_callers_block_does_not_exclude_a_deletion(tmp_path):
    r = _reader(tmp_path, BLOCK, "##source=bcftools_mpileup")
    assert not r.capability.refblock_excludes_indels
    with use_reader(r):
        assert indel_dose_from_evidence(STAR3) is None


@needs_ref
def test_a_matching_variant_record_gives_the_alt_count(tmp_path):
    r = _reader(tmp_path, BLOCK + STAR3_HET,
                "##source=DeepVariant")
    with use_reader(r):
        assert indel_dose_from_evidence(STAR3) == 1


@needs_ref
def test_no_evidence_at_the_site_is_unresolved(tmp_path):
    r = _reader(tmp_path, "22\t10000\t.\tA\t<*>\t.\t.\tEND=11000;MinDP=30\tGT:DP:GQ\t0/0:30:60\n",
                "##source=DeepVariant")
    with use_reader(r):
        assert indel_dose_from_evidence(STAR3) is None


@needs_ref
def test_thin_depth_is_not_a_negative(tmp_path):
    thin = BLOCK.replace("MinDP=30", "MinDP=4").replace("0/0:30:60", "0/0:4:20")
    r = _reader(tmp_path, thin, "##source=DeepVariant")
    with use_reader(r):
        assert indel_dose_from_evidence(STAR3) is None


def test_no_installed_reader_is_unresolved():
    with use_reader(None):
        assert indel_dose_from_evidence(STAR3) is None


# ── through the pgx gene call: a genome like this is a COMPLETE normal call ──
SNV = {"rs3892097": "CC", "rs1065852": "GG", "rs28371725": "CC",
       "rs16947": "GG", "rs1135840": "CC"}


def _frame():
    df = pd.DataFrame.from_dict(
        {k: {"genotype": v, "source": "wgs"} for k, v in SNV.items()},
        orient="index")
    df.index.name = "rsid"
    df.attrs["build"] = "grch38"
    assay.stamp(df, assay.WGS)
    return df


@needs_ref
def test_cyp2d6_normal_is_a_complete_call_when_the_gvcf_covers_the_deletions(tmp_path):
    r = _reader(tmp_path, BLOCK, "##source=DeepVariant")
    with use_reader(r):
        out = pc._analyze_gene("CYP2D6", pc.GENES["CYP2D6"], _frame())
    assert out["phenotype_code"] == "NM"
    assert out["call_status"] == pc.CALL_COMPLETE
    assert out["unread_deletion_sites"] == []


@needs_ref
def test_cyp2d6_star3_het_in_the_gvcf_lowers_the_score(tmp_path):
    r = _reader(tmp_path, BLOCK + STAR3_HET, "##source=DeepVariant")
    with use_reader(r):
        out = pc._analyze_gene("CYP2D6", pc.GENES["CYP2D6"], _frame())
    assert out["activity_score"] == 1.0 and out["phenotype_code"] == "IM"
