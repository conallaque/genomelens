# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""QC must never write files beside the input genome.

`core.qc.positions_covered` used to call `pysam.tabix_index(..., keep_original=True)` on the input path when the input
had no tabix index. For a bgzipped VCF that wrote `<input>.tbi` into the folder holding the genome; for a plain-text VCF
it wrote a whole bgzipped copy of the genome plus its index there, then could not use them. The input may sit in the
project own genome folder (and a synced one), so the index is now built in a temporary folder, and a plain-text VCF is
not indexed at all. The answers are the same as before; only the side effect is gone.
"""
import os

import pytest

pysam = pytest.importorskip("pysam")

from core import qc  # noqa: E402

VCF = (
    "##fileformat=VCFv4.2\n"
    "##contig=<ID=1,length=1000000>\n"
    '##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
    "1\t100\trs1\tA\tG\t50\tPASS\t.\tGT\t0/1\n"
    "1\t200\t.\tC\t<NON_REF>\t.\t.\tEND=300\tGT\t0/0\n"
)
WANTED = {"in_record": ("1", 100), "in_reference_block": ("1", 250), "uncovered": ("1", 400), "other_contig": ("2", 10)}


def _plain(folder):
    path = folder / "genome.vcf"
    path.write_text(VCF)
    return path


def _bgzipped_without_index(folder):
    plain = _plain(folder)
    out = folder / "genome.vcf.gz"
    pysam.tabix_compress(str(plain), str(out), force=True)
    plain.unlink()
    return out


def test_an_unindexed_bgzipped_vcf_is_read_without_writing_beside_it(tmp_path):
    path = _bgzipped_without_index(tmp_path)
    before = sorted(os.listdir(tmp_path))
    covered = qc.positions_covered(str(path), dict(WANTED))
    assert sorted(os.listdir(tmp_path)) == before, "an index was written beside the input"
    assert covered == {"in_record", "in_reference_block"}


def test_a_plain_text_vcf_gets_no_compressed_copy_beside_it(tmp_path):
    path = _plain(tmp_path)
    before = sorted(os.listdir(tmp_path))
    covered = qc.positions_covered(str(path), dict(WANTED))
    assert sorted(os.listdir(tmp_path)) == before, "a compressed copy or index was written beside the input"
    assert covered == set()


def test_an_indexed_vcf_is_read_as_before(tmp_path):
    path = _bgzipped_without_index(tmp_path)
    pysam.tabix_index(str(path), preset="vcf", force=True)
    before = sorted(os.listdir(tmp_path))
    assert qc.positions_covered(str(path), dict(WANTED)) == {"in_record", "in_reference_block"}
    assert sorted(os.listdir(tmp_path)) == before
