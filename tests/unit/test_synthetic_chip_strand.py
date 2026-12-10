# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E-430: the committed synthetic chip (`data/test_genome.txt`, not a person) is typed on the plus strand at every curated row it holds.

Seven rows were typed on the other strand: MTHFR C677T as C/T and A1298C as A/C, CYP2D6 *4 as A/G, CLOCK T3111C and SOD2 Ala16Val as C/T (the coding-strand spellings the literature uses), and two bulk filler rows
(KCNN3 rs10033464 and TERT-CLPTM1L rs10069690) as A/A, whose letters are the complements of their rows' letters. Tier 1 counts letters with no strand flip, so each read "no risk allele" with nothing said.
They are now plus-strand genotypes that carry no risk allele, the reading every one of them always gave, so no result moves; only the letters shown beside those rows do.
"""
from __future__ import annotations

import json
from pathlib import Path

from core.tier1 import curated_genotype_strand

ROOT = Path(__file__).resolve().parents[2]
DB = json.loads((ROOT / "data" / "snp_database.json").read_text(encoding="utf-8"))


def _chip_rows() -> dict[str, str]:
    out: dict[str, str] = {}
    for line in (ROOT / "data" / "test_genome.txt").read_text(encoding="utf-8").splitlines():
        if line.startswith("#") or not line.strip():
            continue
        rsid, _chrom, _pos, genotype = line.split("\t")
        if rsid in DB:
            out[rsid] = genotype
    return out


def test_no_curated_row_of_the_synthetic_chip_is_typed_on_the_other_strand():
    rows = _chip_rows()
    assert len(rows) >= 20
    for rsid, genotype in rows.items():
        e = DB[rsid]
        ok, why = curated_genotype_strand(rsid, e["risk_allele"], e.get("normal_allele") or "", genotype)
        assert ok, why


def test_the_seven_corrected_rows_carry_their_normal_letters_and_no_risk_allele():
    rows = _chip_rows()
    for rsid in ("rs1801133", "rs1801131", "rs3892097", "rs1801260", "rs4880", "rs10033464", "rs10069690"):
        e = DB[rsid]
        assert rows[rsid] == e["normal_allele"] * 2 and e["risk_allele"] not in rows[rsid], rsid
