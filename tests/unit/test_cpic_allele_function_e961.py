# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""CPIC's allele function table, whole, for every gene whose alleles the program reads (ledger E-961, 2026-12-07; data from CPIC, CC0).

`allele_frequencies.json` keeps only alleles with a published frequency; this file is CPIC's own allele table, so the function of every allele the definitions name is on record, and an allele CPIC does not define
(UGT1A1 *60, which GeT-RM uses) is visibly absent rather than assumed.
"""
from __future__ import annotations

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
FN = json.loads((ROOT / "data" / "cpic_cc0" / "allele_function.json").read_text())
DEFS = json.loads((ROOT / "data" / "pgx_definitions" / "allele_definitions.json").read_text())["genes"]


def test_every_allele_the_definitions_name_has_a_cpic_function_entry():
    for gene, alleles in FN["genes"].items():
        missing = [n for n in DEFS[gene]["alleles"] if n not in alleles]
        assert not missing, (gene, missing)


def test_the_ugt1a1_entries_the_frequency_table_lacked_are_there_and_star_60_is_not_a_cpic_allele():
    u = FN["genes"]["UGT1A1"]
    assert u["*80+*28"]["function"] == "Decreased function" and u["*80+*37"]["function"] == "Decreased function" and u["*27"]["function"] == "Decreased function"
    assert u["*80"]["function"] == "Unknown function" and u["*28"]["function"] == "Decreased function" and u["*1"]["function"] == "Normal function"
    assert "*60" not in u and "*60" not in DEFS["UGT1A1"]["alleles"]


def test_the_file_is_cited():
    p = FN["provenance"]
    assert p["license"].startswith("CC0") and "cpicpgx.org" in p["attribution"] and p["retrieved"] and p["builder"].endswith("build_cpic_allele_function.py")
