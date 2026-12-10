# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Registry coordinates verified against NCBI dbSNP (Variation API) and
Ensembl REST on 2026-09-26 (research/registry_coordinates.md). These 58
positions were wrong in core/snp_registry.py (e.g. G6PD A- rs1050828 stored
at X:154,535,443; dbSNP X:154,536,002), which let a reference block over the
wrong position write a false reference call. A ratchet: they stay right."""
from __future__ import annotations

import pytest

from core import snp_registry as reg

VERIFIED = [
    ("rs1050828", "GRCh37", 153764217),
    ("rs1050828", "GRCh38", 154536002),
    ("rs10993994", "GRCh38", 46046326),
    ("rs117910193", "GRCh37", 5401412),
    ("rs117910193", "GRCh38", 5361781),
    ("rs12722", "GRCh37", 137734416),
    ("rs12722", "GRCh38", 134842570),
    ("rs1447295", "GRCh38", 127472793),
    ("rs1693482", "GRCh37", 100263965),
    ("rs1693482", "GRCh38", 99342808),
    ("rs1799930", "GRCh38", 18400593),
    ("rs1799931", "GRCh38", 18400860),
    ("rs1799941", "GRCh38", 7630105),
    ("rs1800012", "GRCh37", 48277749),
    ("rs1800012", "GRCh38", 50200388),
    ("rs1800435", "GRCh38", 113391611),
    ("rs1800955", "GRCh38", 636784),
    ("rs1801198", "GRCh37", 31011610),
    ("rs1801198", "GRCh38", 30615623),
    ("rs1801260", "GRCh37", 56301369),
    ("rs1801260", "GRCh38", 55435202),
    ("rs1801272", "GRCh38", 40848628),
    ("rs1801280", "GRCh38", 18400344),
    ("rs2023239", "GRCh37", 88860482),
    ("rs2023239", "GRCh38", 88150763),
    ("rs2031920", "GRCh38", 133526341),
    ("rs2066853", "GRCh38", 17339486),
    ("rs2071746", "GRCh37", 35776672),
    ("rs2071746", "GRCh38", 35380679),
    ("rs2072499", "GRCh38", 156199819),
    ("rs219780", "GRCh38", 36461009),
    ("rs225014", "GRCh37", 80669580),
    ("rs225014", "GRCh38", 80203237),
    ("rs2282679", "GRCh37", 72608383),
    ("rs2282679", "GRCh38", 71742666),
    ("rs25531", "GRCh38", 30237328),
    ("rs279858", "GRCh38", 46312576),
    ("rs2802292", "GRCh37", 108908518),
    ("rs2802292", "GRCh38", 108587315),
    ("rs4074995", "GRCh37", 176797343),
    ("rs4074995", "GRCh38", 177370342),
    ("rs41423247", "GRCh38", 143399010),
    ("rs4324715", "GRCh37", 141669507),
    ("rs4324715", "GRCh38", 142289942),
    ("rs5030858", "GRCh37", 103234271),
    ("rs5030858", "GRCh38", 102840493),
    ("rs523349", "GRCh37", 31805706),
    ("rs523349", "GRCh38", 31580636),
    ("rs5751876", "GRCh37", 24837301),
    ("rs5751876", "GRCh38", 24441333),
    ("rs6313", "GRCh38", 46895805),
    ("rs6323", "GRCh38", 43731789),
    ("rs6721961", "GRCh37", 178130037),
    ("rs6721961", "GRCh38", 177265309),
    ("rs7454108", "GRCh37", 32681483),
    ("rs7454108", "GRCh38", 32713706),
    ("rs8192678", "GRCh38", 23814039),
    ("rs9282858", "GRCh38", 31580756),
]


@pytest.mark.parametrize("rsid,build,pos", VERIFIED)
def test_registry_position_matches_dbsnp(rsid, build, pos):
    (rec,) = [r for r in reg._RECORDS if r.rsid == rsid]
    field = "pos_grch38" if build == "GRCh38" else "pos_grch37"
    assert getattr(rec, field) == pos


def test_one_record_per_rsid():
    ids = [r.rsid for r in reg._RECORDS]
    assert len(ids) == len(set(ids))
