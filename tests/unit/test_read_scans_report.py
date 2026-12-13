# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The report's read-level section: what it shows, that it escapes everything, that a scan that did not run is never an empty table, and where it sits. 2026-11-07."""
from __future__ import annotations

import html as _html
import re

from core.mito_reads import MitoScan, MtVariant
from core.repeat_calls import RepeatCall, RepeatCallStatus, RepeatCategory
from core.repeat_eh import RepeatScan
from report import renderers
from report.pages.read_scans import render_read_scans_section
from risk import read_findings


def _result():
    htt = RepeatCall("HTT", "HTT", RepeatCallStatus.DIRECT_REPEAT_CALL, repeat_motif="CAG", allele_1_repeat_count=17, allele_2_repeat_count=45,
                     pathogenicity_category=RepeatCategory.PATHOGENIC, read_support=9)
    calm = RepeatCall("AR", "AR", RepeatCallStatus.DIRECT_REPEAT_CALL, repeat_motif="GCA", allele_1_repeat_count=21, allele_2_repeat_count=25,
                      pathogenicity_category=RepeatCategory.NORMAL, read_support=6)
    rep = RepeatScan("called", (htt, calm), sex="female", coverage=34.0, read_length=150, provenance={"tag": "v5.0.0"})
    mito = MitoScan("called", (MtVariant(3243, "A", "G", 0.115, 269, False), MtVariant(1555, "A", "G", 0.039, 279, False)), haplogroup="H2a2a",
                    haplogroup_quality=1.0, contamination="NO", mean_depth=300.0)
    return read_findings.build(rep, mito, None)


def _visible(h: str) -> str:
    return re.sub(r"\s+", " ", _html.unescape(re.sub(r"<[^>]+>", " ", re.sub(r"<(style|script)[^>]*>.*?</\1>", " ", h, flags=re.S))))


def test_empty_when_no_scan_ran():
    assert render_read_scans_section(None) == "" and render_read_scans_section({"available": False}) == ""


def test_the_section_shows_the_flagged_repeat_the_carrier_card_and_the_caveats():
    t = _visible(render_read_scans_section(_result()))
    assert "HTT" in t and "pathogenic range" in t and "Genetic counseling" in t
    # DRUG-HIDE-01: the recommendation prints as the pointer to the guideline (core/pgx_display_policy.py); the variant, its level and the rule stay
    assert "Aminoglycoside antibiotics: avoid" not in t and "Aminoglycoside antibiotics." in t and "See the CPIC guideline for this drug and phenotype (cpicpgx.org)." in t
    assert "m.1555A>G at 3.9%" in t and "never used to soften the advice" in t
    assert "m.3243A>G" in t and "Blood does not bound the level" in t
    assert "Loci in the normal range (1)" in t and "No driver variant" not in t
    assert "Not assessed" in t                                                      # the CHIP scan did not run: one plain line, not an empty table


def test_a_scan_that_did_not_run_says_so_with_its_reason_and_claims_nothing():
    res = read_findings.build(RepeatScan("not_assessed", reason="ExpansionHunter is not installed"), MitoScan("not_assessed", reason="Java 17 is not installed"), None)
    t = _visible(render_read_scans_section(res))
    assert "Not assessed: ExpansionHunter is not installed" in t and "Not assessed: Java 17 is not installed" in t
    assert "normal range" not in t and "No variant on the curated pathogenic list" not in t and "No locus needs attention" not in t


def test_every_dynamic_string_is_escaped():
    res = _result()
    res["mito"]["findings"][0]["disease"] = "<script>alert(1)</script>"
    res["repeats"]["rows"][0]["text"] = "<img src=x onerror=alert(1)>"
    h = render_read_scans_section(res)
    assert "<script>alert" not in h and "<img src=x" not in h and "&lt;script&gt;" in h


def test_it_reaches_the_report_after_ancient_dna_and_is_absent_without_scans():
    base = dict(tier1_results=[], apoe_genotype=None, ai_results={}, exec_summary=None, dna_filepath="/synthetic/t.vcf.gz", no_ai=True, model="none", economics_result={})
    with_scans = renderers.build_html_report(read_findings_result=_result(), **base)
    assert 'id="read-scans"' in with_scans and "href='#read-scans'" in with_scans
    without = renderers.build_html_report(**base)
    assert 'id="read-scans"' not in without and "#read-scans" not in without
