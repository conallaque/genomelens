# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Presentation fixes to the main report and its PDF (2026-10-27).

The drug-database list printed every phenotype's CPIC entry joined by " | "; the header and cover said "v6.23.0" on a
v1.11 report; headings carried development tags ("PRO", "V6.12"); the PDF contents page had no page numbers; the cover
tagline was a constant. These tests check what is shown, never what is computed."""
from __future__ import annotations

import pytest

from core import execution_provenance as ep
from core import pdf_export as pe
from report import assemble
from report.pages import pgx

REC = ("CPIC guideline (CYP2C19 and Proton Pump Inhibitors), CPIC level B. "
       "CYP2C19 Intermediate Metabolizer: Initiate standard starting daily dose. (Optional) | "
       "CYP2C19 Poor Metabolizer: Initiate standard starting daily dose. (Optional) | "
       "CYP2C19 Ultrarapid Metabolizer: Increase starting daily dose by 100%. (Optional)")


def _finding(rec=REC, genes=("CYP2C19",)):
    return {"drug": "dexlansoprazole", "genes": list(genes), "matched_snps": [{"rsid": "rs4244285", "genotype": "GA"}],
            "n_matched": 1, "n_markers": 2, "phenotypes": ["intermediate metabolizer"], "recommendation": rec}


def test_the_recommendation_splits_into_its_guideline_and_one_entry_per_phenotype():
    head, entries = pgx._split_recommendation(REC)
    assert head.startswith("CPIC guideline (CYP2C19 and Proton Pump Inhibitors)")
    assert [pairs for pairs, _ in entries] == [[("CYP2C19", "Intermediate Metabolizer")],
                                               [("CYP2C19", "Poor Metabolizer")],
                                               [("CYP2C19", "Ultrarapid Metabolizer")]]


def test_the_persons_phenotype_comes_first_and_the_others_are_folded():
    h = pgx._build_drug_database_html([_finding()], {"CYP2C19": {"phenotype": "Intermediate Metabolizer (IM)",
                                                                  "phenotype_code": "IM"}})
    mine, folded = h.split('<details class="db-drug-other">')
    assert "For your phenotype" in mine and "CYP2C19 Intermediate Metabolizer:" in mine
    assert "Poor Metabolizer" not in mine
    assert "Recommendations for other phenotypes (2)" in folded and "Poor Metabolizer" in folded
    assert " | " not in h


def test_an_undetermined_phenotype_singles_out_no_entry():
    h = pgx._build_drug_database_html([_finding()], {"CYP2C19": {"phenotype": "Indeterminate", "phenotype_code": "IND"}})
    assert "For your phenotype" not in h
    assert "CYP2C19 not determined on this genome" in h
    assert "Guideline entries by phenotype (3)" in h


def test_prose_that_does_not_split_is_shown_whole():
    prose = "The CPIC dosing guideline for ondansetron recommends selecting an alternate drug for ultrarapid metabolizers."
    h = pgx._build_drug_database_html([_finding(prose, ("CYP2D6",))], {})
    # DRUG-HIDE-01: the prose prints as the pointer to the guideline (core/pgx_display_policy.py), still whole, with no fold
    assert prose not in h and "See the CPIC guideline for this drug and phenotype (cpicpgx.org)." in h and "<details" not in h


def test_development_tags_are_removed_and_worded_badges_stay():
    h = ('<h2>Blood Type <span class="pro-pill">V6.10</span></h2><h2>PRS <span class="pro-pill">PRO</span></h2>'
         '<h2>Value <span class="pro-pill">primary</span></h2>')
    out = assemble._INTERNAL_BADGE.sub("", h)
    assert "V6.10" not in out and "PRO" not in out and '<span class="pro-pill">primary</span>' in out


def test_the_version_names_the_release_and_keeps_the_report_format():
    from core.version import REPORT_VERSION, VERSION_LABEL
    assert VERSION_LABEL == f"GenomeLens v2.0 (report format {REPORT_VERSION})"      # the public release is the final v2.0


@pytest.mark.parametrize("model, used, words", [
    ("gpt-oss:120b-cloud", True, "cloud-model interpretation"),
    ("llama3.2:3b", False, "Fully local"),
])
def test_the_cover_tagline_is_the_runs_own(model, used, words):
    ep.record(ep.detect(model, interpretation_used=used))
    try:
        cover = pe._build_cover_page("x.vcf", "abc", "v", "today")
    finally:
        ep.reset()
    assert words in cover and "Professional-grade" not in cover


def test_no_recorded_mode_makes_no_local_claim():
    ep.reset()
    cover = pe._build_cover_page("x.vcf", "abc", "v", "today")
    assert "execution mode not recorded" in cover and "local" not in cover.split("pdf-cover-tagline")[1][:80].lower()


def test_contents_page_numbers_are_read_back_in_order(tmp_path):
    fitz = pytest.importorskip("fitz")
    doc = fitz.open()
    for text in ("cover", "Table of Contents\nAlpha &amp; Co\nBeta", "GENOMELENS-BUILD x\nAlpha & Co", "more", "Beta"):
        doc.new_page().insert_text((72, 72), text)
    pdf = tmp_path / "r.pdf"
    doc.save(str(pdf))
    assert pe._toc_page_numbers(pdf, [("a", "Alpha &amp; Co"), ("b", "Beta")]) == {"a": 3, "b": 5}
