# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""G3 H-08: the clinical-variants (ACMG) page says what the file's structural calls do to its genes (2026-12-03).

The page printed "structural and copy-number variants (for example a large deletion) are not assessed" on a run whose provider delivered a Manta structural-variant file that the condition pages read. When an SV file was read, the page now states which caller, how many events,
and which of them overlap an ACMG SF gene (a call to review, never a classified finding: overlapping a gene is not being a pathogenic variant of it, `core/sv_identity.py`). With no SV file the old wording stands exactly.
"""
from __future__ import annotations

from core.sv_calls import SvCall, SvFile
from report.pages.clinical import build_clinical_variants_html
from risk.acmg_structural import SPANS, structural_summary


def _call(chrom, start, end, svtype="DEL", ok=True, cn=None, id_="MantaDEL:1"):
    return SvCall(chrom=chrom, start=start, end=end, svtype=svtype, svlen=end - start + 1, cn=cn, gt="0/1", filter_pass=ok, qual=100.0, imprecise=False, id=id_)


def _file(calls):
    return SvFile(path="/x/NA.sv.vcf.gz", caller="Manta", build_hint=None, calls=calls, n_records=len(calls), n_unreadable=0)


def test_every_acmg_sf_gene_has_a_span():
    from risk import acmg_sf
    assert set(acmg_sf.genes()) == set(SPANS) and all(v["end"] > v["start"] for v in SPANS.values())


def test_a_deletion_over_an_acmg_gene_is_listed_and_one_elsewhere_is_only_counted():
    lo, hi = SPANS["BRCA1"]["start"], SPANS["BRCA1"]["end"]
    s = structural_summary([_file([_call("17", lo - 5000, hi + 5000), _call("1", 10_000, 12_000), _call("17", lo + 100, lo + 900, ok=False)])])
    assert s["checked"] and s["callers"] == ["Manta"] and s["n_events"] == 2 and s["n_filtered"] == 1
    assert [h["gene"] for h in s["hits"]] == ["BRCA1"] and s["hits"][0]["direction"] == "loss" and s["hits"][0]["whole_gene"] is True


def test_no_sv_file_means_no_summary():
    assert structural_summary([]) is None and structural_summary(None) is None


def _cv(structural):
    return {"available": True, "n_plp": 0, "n_scanned": 3, "buckets": {}, "negative_disclaimer": "x", "disclaimer": "y", "n_actionable": 0, "n_carrier": 0, "n_affected": 0, "vus_in_acmg": [],
            "assay_scope": "WGS", "assay_scope_note": "n", "structural": structural}


def test_the_page_replaces_the_blanket_not_assessed_sentence_only_when_a_file_was_read():
    lo, hi = SPANS["BRCA1"]["start"], SPANS["BRCA1"]["end"]
    html = build_clinical_variants_html(_cv(structural_summary([_file([_call("17", lo - 5000, hi + 5000)])])))
    assert "Manta" in html and "BRCA1" in html and "call to review" in html and "not a classified finding" in html
    assert "are not assessed, so a gene with no finding here" not in html
    plain = build_clinical_variants_html(_cv(None))
    assert "structural and copy-number variants (for example a" in plain and "are not assessed" in plain
