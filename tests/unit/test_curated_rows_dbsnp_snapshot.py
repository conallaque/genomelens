# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E-425: the curated table against dbSNP build 157: eleven rsIDs are no longer current, two names state another variant than their rsID, and the BCO1 pair had its names swapped.

Review round R8 (R8-06) read each of the 609 curated rsIDs in dbSNP build 157. Eleven are not current variants (six merged into another rsID, four withdrawn or without a placement, one unknown to dbSNP; the eleven were read again from the
public Variation API on 2026-11-28 and agree). Two rows name another variant than their rsID is although their gene is right (CYP2B6 rs2279343 is K262R, not *9 Q172H; WFS1 rs1801214 is codon 500, not R611H), and BCO1 rs12934922 and rs7501331
carried each other's names. Nothing is re-keyed or neutralized (the curated rows are the project's: flagged, not corrected): each such row carries a note, from `core/curated_name_identity.py`, and the table of build-157 statuses is committed
(`data/validation/curated_rows_dbsnp_b157.tsv`) so the check runs in every run. The BCO1 names are an identifier correction (the wellness code already used the right pairing) and are corrected. SYNTHETIC frames and committed tables only.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import pandas as pd

from core import curated_name_identity as CI
from core.tier1 import tier1_lookup

ROOT = Path(__file__).resolve().parents[2]
DB = json.loads((ROOT / "data" / "snp_database.json").read_text(encoding="utf-8"))
with (ROOT / "data" / "validation" / "curated_rows_dbsnp_b157.tsv").open(encoding="utf-8", newline="") as _fh:
    SNAP = {r["rsid"]: r for r in csv.DictReader([ln for ln in _fh if not ln.startswith("#")], delimiter="\t")}

#: the rows dbSNP build 157 does not hold as current variants: rsID -> (status, the rsID it was merged into); COMT rs1799976 (merged into rs380400, AGTR1) and ESR1 rs9342590 (merged into rs4571549) were retired on 2026-11-30
#: the rows dbSNP no longer held as current on main 6bf5c36b, each re-keyed or retired in RC4a (2026-12-01); none is left
STALE_BEFORE = {
    "rs121912747": ("MERGED", "rs121912745"), "rs5743293": ("MERGED", "rs2066847"), "rs8175347": ("MERGED", "rs3064744"),
    "rs7559940": ("MERGED", "rs2652464"),
    "rs34602416": ("WITHDRAWN_OR_NOPOS", ""), "rs71748309": ("WITHDRAWN_OR_NOPOS", ""), "rs1129044": ("WITHDRAWN_OR_NOPOS", ""),
    "rs909241": ("WITHDRAWN_OR_NOPOS", ""), "rs4646994": ("NOT_FOUND", ""),
}
STALE: dict[str, tuple[str, str]] = {}


def test_the_snapshot_covers_every_curated_rsid_and_exactly_these_are_not_current():
    assert set(SNAP) == set(DB) and len(DB) == 544
    got = {rs: (r["status"], r["merged_into"]) for rs, r in SNAP.items() if r["status"] != "CURRENT"}
    assert got == STALE, sorted(set(got) ^ set(STALE))


def test_every_stale_row_carries_a_note_that_says_what_became_of_its_rsid(monkeypatch):
    """Tested on the rows as they stood on main 6bf5c36b, with their snapshot status (the live table holds none since RC4a)."""
    former = json.loads((ROOT / "tests" / "fixtures" / "rc4a_flagged_rows_before.json").read_text(encoding="utf-8"))["rows"]
    monkeypatch.setattr(CI, "_b157", lambda: {rs: v for rs, v in STALE_BEFORE.items()})
    for rs, (status, merged) in STALE_BEFORE.items():
        found = CI.check(rs, former[rs])
        assert found is not None and found["rsid_status"] == status, rs
        assert found["note"].startswith("Flagged, not corrected") and rs in found["note"], rs
        if merged:
            assert f"merged {rs} into {merged}" in found["note"], rs


def test_a_current_row_that_passes_every_check_carries_no_note():
    assert CI.check("rs1801133", DB["rs1801133"], CI.curated_gene_chromosomes(["MTHFR"])) is None


def test_the_two_bco1_rows_carry_the_names_of_the_variants_their_rsids_are():
    """dbSNP (MANE): rs12934922 is p.Arg267Ser, rs7501331 is p.Ala379Val; the wellness code already pairs them so (`wellness/core.py`). The effect size stays with rs12934922 (R267S, about 57%)."""
    assert DB["rs12934922"]["name"] == "R267S" and "p.Arg267Ser" in SNAP["rs12934922"]["mane_protein"]
    assert DB["rs7501331"]["name"] == "A379V" and "p.Ala379Val" in SNAP["rs7501331"]["mane_protein"]
    assert DB["rs12934922"]["summary"].startswith("BCMO1 R267S reduces") and "A379V" not in DB["rs12934922"]["summary"]


#: the two name notes as they stood on main 6bf5c36b; RC4a (2026-12-01) retired the CYP2B6 row and corrected the WFS1 row's name, so NAME_NOTES is empty now
FORMER_NAME_NOTES = {"rs2279343": "CYP2B6 c.785A>G, p.Lys262Arg (K262R), part of *4 and *6, and the row names *9 (Q172H), which is rs3745274",
                     "rs1801214": "WFS1 c.1500C>A/G/T (codon 500), and the row names R611H, which is another variant"}


def test_a_name_that_states_another_variant_carries_a_note_and_still_scores(monkeypatch):
    former = json.loads((ROOT / "tests" / "fixtures" / "rc4a_flagged_rows_before.json").read_text(encoding="utf-8"))["rows"]
    assert CI.check("rs1801214", DB["rs1801214"]) is None                     # the live row's name is corrected, and NAME_NOTES is empty
    monkeypatch.setattr(CI, "NAME_NOTES", FORMER_NAME_NOTES)
    for rs, fragment in (("rs2279343", "K262R"), ("rs1801214", "codon 500")):
        found = CI.check(rs, former[rs])
        assert found is not None and found["name_mismatch"] and fragment in found["note"], rs
    rs = "rs2279343"
    frame = pd.DataFrame({"chrom": ["19"], "pos": [41515263], "genotype": ["AG"]}, index=pd.Index([rs], name="rsid"))
    rows, _apoe = tier1_lookup(frame, {rs: former[rs]})
    [r] = rows
    assert "K262R" in r["identity_note"] and r["unresolved"] is False and r["risk_copies"] == 1     # flagged, not refused and not neutralized
