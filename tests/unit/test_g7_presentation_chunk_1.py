# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""RC7 G7 presentation, chunk 1 (2026-12-03): five print defects, none in AI text or a recommendation string.

A-06  "● None" in a risk-allele column read like Python's None: zero copies now prints "● 0 copies", as one and two copies print "1 copy" and "2 copies".
P-14 / D-A-420  the "Drug-drug-gene interactions" headings looked empty in print because their list sits in a fold the print stylesheet does not open: the fold carries `print-open`.
H-29 / D-A-423  an internal file path was printed on the keratoconus card's window note.
P-01  "Ultra-rapid" in the page's own prose is "Ultrarapid" (CPIC's spelling); CPIC's recommendation strings and the engine's phenotype labels are not touched.
W-01 / D-A-521  a mitochondrial marker row with no genotype printed "NONE" as a call.
"""
from __future__ import annotations

import inspect

import pandas as pd

from report.components.html import risk_indicator


def test_zero_copies_prints_as_a_count_not_as_none():
    html = risk_indicator(0)
    assert "0 copies" in html and "None" not in html
    assert "1 copy" in risk_indicator(1) and "2 copies" in risk_indicator(2) and "not assessable" in risk_indicator(None)


def test_the_ddi_fold_opens_in_print():
    src = inspect.getsource(__import__("report.pages.pgx", fromlist=["x"]))
    assert 'class="sim-ddi print-open"' in src and 'class="sim-ddi"' not in src


def test_the_keratoconus_window_note_names_no_internal_path():
    from econ.pathways.eye import keratoconus_wgs
    src = inspect.getsource(keratoconus_wgs)
    printed = [ln for ln in src.splitlines() if "unmeasured" in ln]
    assert printed and not any("docs/research" in ln for ln in printed)


def test_the_page_prose_spells_ultrarapid_the_way_cpic_does():
    from report import assemble
    from report.pages import pgx
    for mod in (pgx, assemble):
        text = inspect.getsource(mod)
        assert "Poor / Intermediate / Normal / Rapid / Ultra-rapid" not in text and "Rapid /\nUltra-rapid" not in text, mod.__name__
    assert "Poor / Intermediate / Normal / Rapid / Ultrarapid" in inspect.getsource(pgx)


def test_a_mitochondrial_marker_with_no_genotype_is_not_listed_as_a_call():
    from risk.family_planning import _MT_DISEASE_VARIANTS, analyze_family_planning
    rsid = next(iter(_MT_DISEASE_VARIANTS))
    frame = pd.DataFrame([{"rsid": rsid, "chrom": "MT", "pos": 1, "genotype": None}]).set_index("rsid")
    block = analyze_family_planning({"carriers": [], "affected": []}, snps_df=frame, inferred_sex="F")["mtdna"]
    assert block["pathogenic_variants"] == [], block
    ok = pd.DataFrame([{"rsid": rsid, "chrom": "MT", "pos": 1, "genotype": "AG"}]).set_index("rsid")
    assert [v["genotype"] for v in analyze_family_planning({"carriers": [], "affected": []}, snps_df=ok, inferred_sex="F")["mtdna"]["pathogenic_variants"]] == ["AG"]
