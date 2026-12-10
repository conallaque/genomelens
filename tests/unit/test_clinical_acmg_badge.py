# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The ClinVar section labels each finding from the current ACMG SF list (Lane C on lane B's B7, 2026-11-23).

B7 gives every reportable finding `acmg_secondary` (its gene is on ACMG SF v3.3), `acmg_sf_version`, and, where the
finding's bucket and the list disagree, `acmg_sf_note`. The buckets still follow the engine's older 48-gene map, so the
actionable bucket's heading no longer calls itself "ACMG secondary findings"; each finding carries a badge when its gene is
on the list and B7's note where the two disagree; a result made before B7 renders as before. Synthetic findings only, with
`acmg_secondary` taken from the real list (`risk/acmg_sf.py`).
"""
from __future__ import annotations

import re

from report.pages.clinical import build_clinical_variants_html
from risk import acmg_sf


def _finding(gene, category, *, labeled=True, note=None):
    f = {"gene": gene, "condition": "synthetic condition", "stars": 2, "interpretation": "P/LP variant found.",
         "chrom": "1", "pos": 100, "ref": "A", "alt": "G", "significance": "Pathogenic", "zygosity": "het",
         "inheritance": "AD", "category": category}
    if labeled:
        f.update(acmg_secondary=acmg_sf.is_on_current_list(gene), acmg_sf_version=acmg_sf.VERSION)
        if note:
            f["acmg_sf_note"] = note
    return f


def _cv(buckets):
    n = sum(len(v) for v in buckets.values())
    return {"available": True, "buckets": buckets, "n_plp": n, "n_scanned": 1000, "n_actionable": len(buckets.get("actionable", [])),
            "n_affected": 0, "n_carrier": len(buckets.get("carrier", [])), "n_xlinked": 0, "vus_in_acmg": [],
            "n_vus_in_acmg": 0, "acmg_sf": {"version": acmg_sf.VERSION, "pmid": acmg_sf.PMID}}


def test_each_finding_carries_its_own_acmg_sf_label_and_the_heading_no_longer_claims_the_list():
    note = "CDH1 is not on the ACMG SF v3.3 list, but this finding is in the actionable bucket"
    html = build_clinical_variants_html(_cv({
        "actionable": [_finding("BRCA1", "actionable"), _finding("CDH1", "actionable", note=note)],
        "carrier": [_finding("HFE", "carrier")],
        "dominant_risk": [_finding("TTN", "dominant_risk", note="TTN is on the ACMG SF v3.3 list, but this finding is not "
                                                                 "in the actionable bucket")]}))
    assert acmg_sf.is_on_current_list("BRCA1") and not acmg_sf.is_on_current_list("CDH1")
    on_list = sum(acmg_sf.is_on_current_list(g) for g in ("BRCA1", "CDH1", "HFE", "TTN"))
    assert html.count('class="acmg-sf-badge"') == on_list == 3
    assert f"ACMG SF v{acmg_sf.VERSION}</span>" in html
    assert re.findall(r'class="acmg-sf-note"[^>]*>([^<]+)<', html) == [note + ".", "TTN is on the ACMG SF v3.3 list, but "
                                                                       "this finding is not in the actionable bucket."]
    assert "Actionable (ACMG secondary findings)" not in html and "Actionable (the engine's actionable-gene map)" in html
    assert f"version {acmg_sf.VERSION} (PMID {acmg_sf.PMID})" in html


def test_a_result_made_before_the_label_renders_no_badge_and_no_line_about_it():
    html = build_clinical_variants_html(_cv({"actionable": [_finding("BRCA1", "actionable", labeled=False)]}))
    assert "acmg-sf-badge" not in html and "acmg-sf-intro" not in html and "acmg-sf-note" not in html
    assert "BRCA1" in html
