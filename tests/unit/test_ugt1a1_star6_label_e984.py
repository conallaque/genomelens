# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E-984: rs4148323 is UGT1A1*6, c.211G>A (p.Gly71Arg), a coding missense variant with decreased function (CPIC), not the *28 promoter
TA-repeat. The curated row named it "*28 promoter variant". The author approved correcting only the allele name and the mechanism wording in the
row's name and summary; the risk allele, the effect direction and the dosing advice stay as they were (this public release also corrects the allele name in the
recommendation, *28/*28 to *6/*6, owner-approved)."""
from __future__ import annotations

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def _row() -> dict:
    return json.loads((ROOT / "data" / "snp_database.json").read_text(encoding="utf-8"))["rs4148323"]


def test_the_row_names_star6_the_coding_variant():
    r = _row()
    assert r["name"] == "*6 coding variant (c.211G>A, p.Gly71Arg)"
    assert r["summary"] == ("UGT1A1 *6 (c.211G>A, p.Gly71Arg) reduces bilirubin conjugation (associated with Gilbert's syndrome). Also slows "
                            "irinotecan (chemotherapy) metabolism, causing severe toxicity risk in homozygotes (*6/*6).")
    assert "*28" not in r["name"] + r["summary"] and "promoter" not in r["name"] + r["summary"]


def test_nothing_else_in_the_row_changed():
    r = _row()
    assert (r["gene"], r["risk_allele"], r["normal_allele"], r["significance"], r["category"]) == (
        "UGT1A1", "A", "G", "moderate", "Drug Metabolism/Pharmacogenomics")
    assert r["recommendation"] == (
        "Elevated bilirubin (jaundice) during illness/fasting is usually benign in Gilbert's syndrome. If ever prescribed irinotecan for "
        "cancer, inform oncologist of this variant — dose reduction required in *6/*6. Some antiretrovirals (atazanavir, indinavir) also "
        "affected."), "the recommendation is a protected drug string: unchanged"
