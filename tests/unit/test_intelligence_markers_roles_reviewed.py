# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E-427: every neurodevelopment role sentence is read against the UniProt text it paraphrases, and the two found in review round R8 keep UniProt's hedge.

`data/intelligence_markers.json` gives each of 38 genes a plain-language `role`. Two of them (KHDRBS3 "controls splicing ... tunes", TSHZ3 "shapes ... tunes") dropped the hedge of their source ("plays a role in
the regulation of", "involved in", both "By similarity"), as six others did before E-407, and a test that pins six strings cannot catch the next one. A hedge is a judgment that a program cannot make from
words alone, so this test makes the review mandatory instead: the 38 FUNCTION texts of UniProt release 2026_04 are committed (`data/validation/uniprot_function_2026_04.json`), and a role whose text is not
the one reviewed against that snapshot fails, with the role and its source printed side by side. The reviewed text is the table's own: 36 roles as review round R8 read them on 2026-11-27, and the two
corrected here read the same way.

WHAT TO DO WHEN IT FAILS. Read the new role against the FUNCTION text printed beside it: where the source says "may", "probably", "involved in", "plays a role in", "can" or "(By similarity)", the role says so
too ("may", "helps", "is involved in", "is thought to"). Then put the role's hash in REVIEWED. Pure data; no network.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GENES = {g["gene"]: g for g in json.loads((ROOT / "data" / "intelligence_markers.json").read_text(encoding="utf-8"))["genes"]}
SNAP = json.loads((ROOT / "data" / "validation" / "uniprot_function_2026_04.json").read_text(encoding="utf-8"))

#: gene -> the first 12 hex digits of the SHA-256 of the role sentence as reviewed against the snapshot
REVIEWED = {
    "FOXP2": "6ea8bbca0c40",
    "TBR1": "89052e47d093",
    "PAX6": "4ce264425738",
    "TSHZ3": "44e5b3212240",
    "GRIN2A": "ed198c31a220",
    "CHRNA4": "1c66bb8c483a",
    "SLC17A7": "a6e45b46ccb1",
    "KHDRBS3": "f900c49a7900",
    "RAB10": "a1f2e97fbc6d",
    "CNTNAP2": "cefe024066cf",
    "CNTN4": "adcc74ab6568",
    "CNTN5": "c40c5a8b61f1",
    "SHANK3": "397c020c8f08",
    "NRXN1": "ec8c3f2bade7",
    "DLG4": "96cdc0a07bd7",
    "PTEN": "144647c03ffd",
    "SYNGAP1": "d0005e102cda",
    "ARID1B": "58f5e3aaf5f7",
    "BDNF": "7cfa904204fe",
    "GABRA2": "162423c07dd9",
    "CHRM2": "bbefc36da96e",
    "CRTC1": "5000a2530c93",
    "NTRK2": "5e63c5499a4f",
    "CUX1": "828f444887ed",
    "RAB3B": "d3a3b3685084",
    "RAB11B": "d6f8716a2ec2",
    "TSHZ1": "483a29044ef7",
    "TARDBP": "5ea1fd0cc084",
    "MTHFD1": "5c02ce4dbf02",
    "MTHFD2": "fbc48dda1fef",
    "SPATA16": "0bab7f855c48",
    "OVOL2": "8abfd23f7949",
    "SP140": "432a68cae3b4",
    "ZNF580": "70beb9984339",
    "KDM5C": "2f23a6757801",
    "HLA-DRB1": "ae0563c5b963",
    "ATP2B1": "07f70d4ed32e",
    "CPEB2": "ba6d562e7db8"
}


def _digest(role: str) -> str:
    return hashlib.sha256(role.encode("utf-8")).hexdigest()[:12]


def test_the_snapshot_holds_every_gene_of_the_table_under_its_accession():
    assert set(SNAP["genes"]) == set(GENES) and len(GENES) == 38
    for gene, g in GENES.items():
        assert SNAP["genes"][gene]["accession"] == g["uniprot"], gene
        assert len(SNAP["genes"][gene]["function"]) > 40, gene


def test_every_role_is_the_one_that_was_read_against_its_uniprot_text():
    assert set(REVIEWED) == set(GENES), sorted(set(REVIEWED) ^ set(GENES))
    for gene, g in GENES.items():
        assert _digest(g["role"]) == REVIEWED[gene], (
            f"{gene}: this role was not read against UniProt's FUNCTION text.\nROLE:    {g['role']}\nUNIPROT: {SNAP['genes'][gene]['function'][:900]}\n"
            "Keep the source's hedge (may, probably, involved in, plays a role in, can, By similarity), then put the new hash in REVIEWED.")


def test_the_two_roles_found_in_round_r8_keep_their_hedges():
    k, t = GENES["KHDRBS3"]["role"], GENES["TSHZ3"]["role"]
    assert "helps regulate splicing" in k and "thought to be involved" in k and "controls" not in k and "tunes" not in k
    assert "is involved in modulating glutamate signaling" in t and "tunes" not in t and "shapes" not in t
    src = SNAP["genes"]
    assert "plays a role in the regulation of alternative splicing" in src["KHDRBS3"]["function"]
    assert "Involved in the modulation of glutamatergic synaptic transmission" in src["TSHZ3"]["function"]
