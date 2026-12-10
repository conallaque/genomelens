# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Two carried SNVs one or two bases apart are flagged as a possible multi-base change (RC7 D-A-209).

THE DEFECT (risk/novel_variants.py): every VCF record was scored on its own, so two adjacent SNVs on one copy (one codon changed at two bases)
were reported as two amino-acid changes, and the real codon change was never named. SYNTHETIC tables and genotypes only.
"""
from __future__ import annotations

import pytest

from risk import novel_variants as nv
from tests.unit.test_novel_variants import _make_am_table

pysam = pytest.importorskip("pysam")


def _vcf(root, rows):
    p = root / "user.vcf"
    with open(p, "w") as f:
        f.write("##fileformat=VCFv4.2\n##contig=<ID=1,length=248956422>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n")
        for pos, ref, alt, gt, ps in rows:
            fmt, val = ("GT:PS", f"{gt}:{ps}") if ps else ("GT", gt)
            f.write(f"1\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\t.\t{fmt}\t{val}\n")
    return str(p)


def _rows(r):
    return {f["pos"]: f for b in r["buckets"].values() for f in b}


def test_adjacent_snvs_on_one_copy_are_flagged_and_opposite_copies_are_not(tmp_path, monkeypatch):
    monkeypatch.setattr(nv, "REFERENCE_DIR", tmp_path)
    _make_am_table(tmp_path, [("1", str(p), "C", "T", "0.98", "likely_pathogenic") for p in (1000, 1001, 5000, 5002, 9000, 9001)])
    vcf = _vcf(tmp_path, [
        (1000, "C", "T", "0|1", "77"), (1001, "C", "T", "0|1", "77"),      # same copy, one phase set: flagged
        (5000, "C", "T", "0/1", ""), (5002, "C", "T", "0/1", ""),          # unphased, two bases apart: flagged, phase unknown
        (9000, "C", "T", "0|1", "5"), (9001, "C", "T", "1|0", "5"),        # opposite copies: two separate changes
        (20000, "C", "T", "0/1", "")])                                      # alone
    got = _rows(nv.analyze_novel_variants(vcf, "grch38"))
    assert got[1000]["adjacent_snv"] == {"pos": 1001, "alt": "T", "phase": "same"} and "per-base predictor scores" in got[1000]["interpretation"]
    assert got[1001]["adjacent_snv"]["pos"] == 1000
    assert got[5000]["adjacent_snv"]["phase"] == "unknown" and "phase not shown" in got[5002]["mnv_note"]
    assert "adjacent_snv" not in got[9000] and "adjacent_snv" not in got[9001]
