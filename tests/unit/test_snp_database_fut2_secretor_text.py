# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The three FUT2 rows of the curated table say what the secretor and B12 evidence says (ledger E-171; the FUT2 B12 wording question left open by E-164 and E-166, decided under the project's 27 November approval).

THE DEFECTS. (1) FUT2 rs601338 (the W143X nonsense variant, written W154X in the row) says non-secretors (AA) have "higher norovirus susceptibility" and "reduced B12 absorption". Both are the reverse of the evidence: non-secretors are highly resistant to symptomatic infection with the common norovirus strains
(Thorven 2005, PMID 16306606; Le Pendu 2006, PMID 16973373) and have HIGHER plasma vitamin B12 (Hazra 2008, PMID 18776911; Chery 2013, PMID 23402911). The program's own immunogenetics module flags the same genotype as protective against norovirus, so the report contradicted itself.
(2) FUT2 rs492602 is named "W154X (secretor status)" although it is a tag, not that variant, and says non-secretors (AA) have "~50% lower serum B12" and may need more B12: the G allele is the one that travels with the non-secretor variant and with HIGHER B12 (Hazra 2008, p 5e-17), the A allele is the secretor-linked one with lower B12, and the
50% has no source. (3) rs602662 stated no direction; the catalog and Tanwar 2013 (PMID 23201895) have its G allele, the table's risk allele, with LOWER B12 and A with higher.
WHAT THIS PINS. The three rows' sentences, their agreement with the immunogenetics module, and that the letters are unchanged. The data only.
"""
from __future__ import annotations

import json
import pathlib
import re

import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[2]
DB = json.loads((ROOT / "data" / "snp_database.json").read_text(encoding="utf-8"))
FUT2 = ("rs492602", "rs601338", "rs602662")


def words(rsid):
    row = DB[rsid]
    return " ".join(str(row.get(k, "")) for k in ("name", "summary", "recommendation")).lower()


def test_the_letters_are_unchanged():
    assert [(DB[r]["risk_allele"], DB[r]["normal_allele"]) for r in FUT2] == [("A", "G"), ("A", "G"), ("G", "A")]


def test_the_nonsecretor_nonsense_row_says_resistance_to_norovirus_and_higher_b12():
    text = words("rs601338")
    assert "resistant" in text and "higher plasma vitamin b12" in text and "type 1 diabetes" in text
    assert "higher norovirus susceptibility" not in text and "reduced b12 absorption" not in text and "monitor b12" not in text
    assert DB["rs601338"].get("provenance_note", "").startswith("E-171 (2026-11-27): the sentences were corrected, the letters were not.")


def test_the_rs492602_tag_row_is_not_called_the_nonsense_variant_and_gives_the_hazra_direction():
    row = DB["rs492602"]
    assert "w154x" not in row["name"].lower() and "tag" in row["name"].lower()
    text = words("rs492602")
    assert "higher plasma vitamin b12" in text and "lower" in text and "50%" not in text and "non-secretors (aa)" not in text and "need higher b12" not in text
    assert row.get("provenance_note", "").startswith("E-171 (2026-11-27): the sentences were corrected, the letters were not.") and "PMID 18776911" in row["provenance_note"]


def test_the_rs602662_row_states_that_the_risk_allele_g_goes_with_lower_b12():
    text = words("rs602662")
    assert "lower b12" in text and "higher b12" in text and "tanwar" in text
    assert DB["rs602662"].get("provenance_note", "").startswith("E-171 (2026-11-27): the sentences were corrected, the letters were not.")


def test_no_row_says_nonsecretors_are_more_susceptible_to_norovirus():
    offenders = sorted(rs for rs, e in DB.items()
                       if re.search(r"non-?secretor", " ".join(str(e.get(k, "")) for k in ("summary", "recommendation")), re.I)
                       and re.search(r"(higher|increased|greater)\s+(norovirus\s+)?susceptib", " ".join(str(e.get(k, "")) for k in ("summary", "recommendation")), re.I))
    assert not offenders, offenders


def test_the_curated_row_and_the_immunogenetics_module_agree_that_nonsecretors_resist_norovirus():
    from wellness import immunogenetics as ig
    frame = pd.DataFrame({"genotype": ["AA"]}, index=pd.Index(["rs601338"], name="rsid"))
    fut2 = next(f for f in ig.analyze_immunogenetics(frame)["findings"] if f["gene"] == "FUT2")
    assert fut2["impact"] == "protective" and "norovirus" in fut2["verdict"].lower()
    assert "resistant" in words("rs601338") and "norovirus" in words("rs601338")
