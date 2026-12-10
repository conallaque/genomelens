# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""HLA typed from the reads answers the PGx HLA alleles: present or absent at the resolution the name needs, with the tag result kept beside it. 2026-11-07."""
from __future__ import annotations

import pandas as pd

from interpret.candidates import units_from_hla
from pgx.hla import HLA_TAGS, analyze_hla, apply_direct_typing
from report.pages.wellness import build_hla_html

READS = {"alleles": ["A*02:01", "A*24:02", "B*57:01", "B*44:02", "C*06:02", "C*05:01"], "method": "direct", "resolution": "two_field",
         "source": "T1K v1.0.10 on this WGS alignment: computational typing from the reads, not a clinical laboratory result"}
EMPTY = pd.DataFrame(columns=["rsid", "chromosome", "position", "genotype"])


def _by(res):
    return {r["allele"]: r for r in res["alleles"]}


def test_a_direct_type_answers_class_i_alleles_present_or_absent():
    res = _by(analyze_hla(EMPTY, direct_typing=READS))
    assert res["HLA-B*57:01"]["status"] == "carrier (heterozygous)" and res["HLA-B*57:01"]["typing_method"] == "direct"
    assert res["HLA-B*15:02"]["status"] == "negative" and res["HLA-B*15:02"]["typing_method"] == "direct"     # no tag exists, the reads answer it
    assert res["HLA-A*31:01"]["status"] == "negative" and res["HLA-B*58:01"]["status"] == "negative"
    assert res["HLA-B*27"]["status"] == "negative" and res["HLA-C*06:02"]["status"] == "carrier (heterozygous)"   # one field is covered by two
    assert "HLA-B*57:01" in analyze_hla(EMPTY, direct_typing=READS)["carrier_alleles"]


def test_class_ii_and_a_tag_only_run_keep_the_tag_result():
    res = _by(analyze_hla(EMPTY, direct_typing=READS))
    assert res["HLA-DRB1*15:01"].get("typing_method") != "direct"
    plain = _by(analyze_hla(EMPTY))
    assert all(r.get("typing_method") != "direct" for r in plain.values())
    assert plain["HLA-B*15:02"]["status"] == "no_tag_available"
    assert analyze_hla(EMPTY)["direct_typing"] is None


def test_a_typing_that_does_not_cover_the_locus_or_resolution_changes_nothing():
    only_a = {**READS, "alleles": ["A*02:01", "A*24:02"]}
    assert _by(analyze_hla(EMPTY, direct_typing=only_a))["HLA-B*57:01"].get("typing_method") != "direct"
    one_field = {**READS, "alleles": ["B*57", "B*44"]}
    assert _by(analyze_hla(EMPTY, direct_typing=one_field))["HLA-B*57:01"].get("typing_method") != "direct"
    imputed = {**READS, "method": "imputed"}
    assert _by(analyze_hla(EMPTY, direct_typing=imputed))["HLA-B*57:01"].get("typing_method") != "direct"
    defn = next(d for d in HLA_TAGS if d["allele"] == "HLA-B*57:01")
    row = {"allele": "HLA-B*57:01", "status": "untested"}
    assert apply_direct_typing(row, defn, {"alleles": ["B*57:01"]}) is row     # one allele at the locus is not a genotype


def test_the_card_says_typed_from_the_reads_and_the_model_still_may_not_write_an_absence():
    h = analyze_hla(EMPTY, direct_typing=READS)
    html = build_hla_html(h)
    assert "Not carried (typed from the reads)" in html and "Typed directly from your reads" in html
    units = {u.unit_id.split(":")[1] + ":" + u.unit_id.split(":")[2]: u for u in units_from_hla(h)}
    b1502 = next(u for k, u in units.items() if k.startswith("HLA-B*15:02"))
    assert b1502.may_report_presence and not b1502.may_report_absence and b1502.capability == "direct"
