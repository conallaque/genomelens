# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A read-scan alpha-globin row carries the labeled estimate the report holds for that reading (RC7 D-A-112, H-22).

`econ/pathways/read_scan_value._hard_gene_entries` printed "no GenomeLens model prices this screen finding from the reads" for an alpha-globin copy number of three while `row_estimates` held `hba2_triplication` for exactly that
reading: the estimates were built from the modeled-total rows only, so a reading that came from the reads never reached its rule.
"""
from __future__ import annotations

from econ.pathways.read_scan_value import value_read_findings


def _rf(finding: str, gene: str = "HBA2") -> dict:
    return {"available": True, "repeats": {}, "mito": {}, "chip": {}, "hard_genes": {"genes": [{"gene": gene, "findings": [finding]}]}}


def test_three_alpha_globin_copies_carry_the_triplication_estimate_beside_the_no_model_state():
    out = value_read_findings(_rf("3 copies of the alpha-globin gene unit"), {"wtp": 118891.36}, {"sex": "female"})
    (entry,) = out["entries"]
    shown = entry.get("shown_values") or []
    assert shown and shown[0]["estimate"] == "hba2_triplication", entry
    assert "thalassemia" in shown[0]["text"].lower() and shown[0]["basis"], "a labeled estimate with its published basis, never in a total"
    assert entry["state"] == "no_model_yet" or "model" in str(entry["state"]).lower(), "the verdict is unchanged: the estimate is shown beside it"


def test_a_reading_with_no_estimate_stays_exactly_as_it_was():
    out = value_read_findings(_rf("PMS2 1 copy", "PMS2"), {"wtp": 118891.36}, {})
    (entry,) = out["entries"]
    assert not entry.get("shown_values")


def test_four_copies_is_normal_and_gets_no_triplication_estimate():
    out = value_read_findings(_rf("4 copies of the alpha-globin gene unit"), {"wtp": 118891.36}, {})
    assert not out["entries"][0].get("shown_values")


def test_the_pediatric_hbh_row_attaches_only_to_a_reading_of_one_alpha_copy_or_none():
    for finding, attached in (("0 copies of the alpha-globin gene unit", True), ("1 copy of the alpha-globin gene unit", True), ("2 copies of the alpha-globin gene unit", False),
                              ("3 copies of the alpha-globin gene unit", False), ("4 copies of the alpha-globin gene unit", False)):
        out = value_read_findings(_rf(finding), {"wtp": 118891.36}, {"sex": "female"})
        kinds = [v["estimate"] for v in out["entries"][0].get("shown_values") or []]
        assert ("ped_unwired:ped030" in kinds) is attached, (finding, kinds)
