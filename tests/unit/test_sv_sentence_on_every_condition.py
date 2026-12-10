# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""RC7 H-17 / D-A-207: with a structural-variant file read, the nine urinary conditions whose registry entry does not flag deletions printed only
"No pathogenic X variant detected.", because the caller's result was attached only to small-variant-only rows. Every clean row now says what
the caller showed. SYNTHETIC calls -- NOT A REAL PERSON.
"""
from __future__ import annotations

import json
from pathlib import Path

from risk.gene_detection import sv as SV

ROOT = Path(__file__).resolve().parents[2]
NINE = sorted(k for k, v in json.loads((ROOT / "data" / "gene_detection" / "conditions.json").read_text())["conditions"].items()
              if v.get("section") == "urologic" and not v.get("deletions_not_assessed"))


def test_the_nine_rows_are_the_registry_ones():
    assert len(NINE) == 9 and "uro_pax2_rcs" in NINE and "uro_met" in NINE


def test_a_clean_row_with_a_caller_read_states_the_callers_result():
    st, head, note = SV.structural_status("PAX2", ["PAX2"], "none_detected", "No pathogenic PAX2 variant detected.",
                                          {"checked": True, "events": [], "callers": ["Manta"]})
    assert st == "none_detected" and note == ""
    assert head.startswith("No pathogenic PAX2 variant detected.")
    assert "The file's Manta calls show no deletion or duplication of its coding exons" in head and SV.CALLER_LIMIT in head


def test_without_a_caller_nothing_is_added():
    assert SV.structural_status("PAX2", ["PAX2"], "none_detected", "h", {"checked": False, "events": [], "callers": []}) == ("none_detected", "h", "")
