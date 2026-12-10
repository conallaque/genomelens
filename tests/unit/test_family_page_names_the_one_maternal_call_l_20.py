# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""G3 L20: the family page's maternal line names the same haplogroup as the rest of the report, with its source (2026-12-03). PUBLIC GENOME HG00096 reproduction.

The report named H16a1 (whole-genome read scan, HaploGrep 3) in the mitochondrial summary and "haplogroup H" (the 20-position panel) on the reproductive page: two calls for one lineage. The shown call is
`reported_mt_haplogroup` everywhere, and the family block says where it came from.
"""
from __future__ import annotations

from risk.family_planning import analyze_family_planning

MT = {"haplogroup": "H", "reported_haplogroup": "H16a1", "reported_from": "whole_genome", "reported_note": "whole-genome read scan (HaploGrep 3 v3.3.2, PhyloTree 17.3), finer than the 20-position panel's H"}


def _block(mt):
    return analyze_family_planning({"carriers": [], "affected": []}, mt_result=mt, inferred_sex="M")["mtdna"]


def test_the_block_carries_the_reported_call_and_its_source():
    b = _block(MT)
    assert b["haplogroup"] == "H16a1" and b["haplogroup_from"] == "whole_genome" and "HaploGrep" in b["haplogroup_note"]


def test_without_a_whole_genome_call_the_panel_call_stands():
    b = _block({"haplogroup": "H", "reported_haplogroup": "H", "reported_from": "panel", "reported_note": "panel call"})
    assert b["haplogroup"] == "H" and b["haplogroup_from"] == "panel"
    assert _block({"haplogroup": "J"})["haplogroup"] == "J"
