# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""RC9 M-01: the gene-detection screen's 62 conditions each get a labeled value or a specific reason from the economics layer, and the two conditions
supplement safety prices, and any gene the ClinVar route already lists, are never priced a second time."""
from __future__ import annotations

import pytest

from core import provenance_labels as pl
from econ.totals import gene_detection_values as gdv
from econ.totals import unanchored_variants as uv
from risk.gene_detection import analyze_gene_detection

HDR = ("##fileformat=VCFv4.2\n##reference=GRCh38\n##contig=<ID=chr17,length=83257441>\n"
       "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n")
WTP = 118_891.36


@pytest.fixture(scope="module")
def screen(tmp_path_factory):
    p = tmp_path_factory.mktemp("gd") / "t.vcf"
    p.write_text(HDR + "chr17\t43124027\t.\tACT\tA\t50\tPASS\t.\tGT:AD:DP:GQ\t0/1:20,20:40:99\n")
    return analyze_gene_detection(str(p), "grch38", assay_scope="WGS", inferred_sex="female", clinvar_table=None, mask=None)


def test_there_are_sixty_two_conditions_and_each_has_a_disposition_whatever_the_screen_returned(screen):
    assert len(gdv.condition_keys()) == 62
    for res in (None, {}, {"available": False, "reason": "the file is not a variant file"}, screen):
        d = gdv.dispositions(res, wtp=WTP)
        assert set(d) == set(gdv.condition_keys())
        assert all(v["disposition"] in (gdv.VALUED, gdv.VALUED_ELSEWHERE, gdv.REASON) for v in d.values())
        assert all((v.get("reason") or v.get("text")) for v in d.values()), "a disposition says something specific"


def test_an_unavailable_screen_says_why_for_every_condition():
    d = gdv.dispositions({"available": False, "reason": "the file is not a variant file"}, wtp=WTP)
    assert all(v["disposition"] == gdv.REASON and "not read in this run: the file is not a variant file" in v["reason"] for v in d.values())


def test_a_detected_condition_gets_the_labeled_estimate_for_its_gene_and_copy_number(screen):
    d = gdv.dispositions(screen, wtp=WTP)
    assert screen["conditions"]["brca1"]["status"] == "pathogenic_detected"
    b = d["brca1"]
    table, defaults = uv._load(uv.INHERITANCE_PATH), uv._load(uv.DEFAULTS_PATH)
    want = uv.estimate("BRCA1", table, defaults, WTP, zygosity="heterozygous")
    assert b["disposition"] == gdv.VALUED and b["value_usd"] == want["value_usd"] and b["label"] in (pl.CALCULATED_FROM_PUBLISHED, pl.ESTIMATED)
    assert "Not in any total" in b["basis"]
    reasons = [v["reason"] for k, v in d.items() if k != "brca1"]
    assert reasons and all(v["disposition"] == gdv.REASON for k, v in d.items() if k != "brca1")


def test_hfe_and_g6pd_are_never_priced_a_second_time_beside_supplement_safety():
    res = {"available": True, "conditions": {k: {"status": "pathogenic_detected", "genes": [g], "headline_state": "affected", "inheritance": "AR",
                                                  "attention": [{"gene": g, "pathogenic": True, "zygosity": "homozygous"}]}
                                             for k, g in (("hfe_hh", "HFE"), ("g6pd_def", "G6PD"))}}
    d = gdv.dispositions(res, wtp=WTP)
    for k in ("hfe_hh", "g6pd_def"):
        assert d[k]["disposition"] == gdv.VALUED_ELSEWHERE and "supplement safety" in d[k]["reason"] and "value_usd" not in d[k]


def test_a_gene_the_clinvar_route_already_lists_is_not_priced_twice(screen):
    d = gdv.dispositions(screen, clinvar_genes={"BRCA1"}, wtp=WTP)
    assert d["brca1"]["disposition"] == gdv.VALUED_ELSEWHERE and "BRCA1" in d["brca1"]["reason"] and "not priced twice" in d["brca1"]["reason"]


def test_a_gene_with_no_clingen_relationship_gets_a_reason_not_a_silent_drop():
    res = {"available": True, "conditions": {"brca1": {"status": "pathogenic_detected", "genes": ["ZZZ9"], "headline_state": "affected", "inheritance": "AD",
                                                        "attention": [{"gene": "ZZZ9", "pathogenic": True, "zygosity": "heterozygous"}]}}}
    b = gdv.dispositions(res, wtp=WTP)["brca1"]
    assert b["disposition"] in (gdv.VALUED, gdv.REASON) and (b.get("text") or b.get("reason"))


def test_the_section_prints_each_conditions_economics_line_and_the_screens_own_result_is_untouched(screen):
    import copy

    from report.gene_detection_html import build_gene_detection_html, with_economics
    before = copy.deepcopy(screen)
    res = with_economics(screen)
    assert screen == before and all("economics" in c for c in res["conditions"].values())
    html = build_gene_detection_html(res)
    assert html.count('class="gd-economics"') == len(res["conditions"]) - sum(1 for c in res["conditions"].values() if c.get("section") != "condition-detection")
    brca = html[html.index('data-condition="brca1"'):]
    brca = brca[:brca.index("</div>", brca.index("gd-economics")) + 6]
    assert ('data-disposition="valued"' in brca and "Calculated from published data" in brca) or "Estimated" in brca
    assert "it is in no total" in brca and "BRCA1" in brca
    assert 'data-disposition="reason"' in html and "No value:" in html


def test_a_condition_priced_elsewhere_says_so_in_its_line(screen):
    from report.gene_detection_html import build_gene_detection_html, with_economics
    html = build_gene_detection_html(with_economics(screen, clinvar_genes={"BRCA1"}))
    assert 'data-disposition="valued_elsewhere"' in html and "not priced twice" in html


def test_the_payload_carries_the_dispositions_and_the_parity_audit_reads_the_section_against_them(screen):
    from econ.totals.gene_detection_values import dispositions
    from report.gene_detection_html import build_gene_detection_html, with_economics
    from report.payload import build_report_payload
    from tools.audit import econ_parity as ep
    disp = dispositions(screen)
    payload = build_report_payload({}, {}, {}, {}, gene_detection_values=disp)
    assert set(payload.gene_detection_values) == set(gdv.condition_keys()) and payload.gene_detection_values["brca1"]["disposition"] == gdv.VALUED
    nums = ep._estimate_numbers(payload)
    assert round(disp["brca1"]["value_usd"]) in nums
    html = build_gene_detection_html(with_economics(screen))
    art = ep._Artifact("t.html", f"<html><body>{html}</body></html>", whole_scope=True)
    got = ep._audit_artifact(art, {}, {}, detail=False, ratio_scan=False, estimate_numbers=nums)
    brca_rows = [r for r in got["rows"] if abs(r["value"] - disp["brca1"]["value_usd"]) < 1.0]
    assert brca_rows and all(r["kind"] in ("ILLUSTRATIVE", "ESTIMATE") for r in brca_rows)


def test_only_a_valued_line_carries_the_in_no_total_note():
    from report.gene_detection_html import economics_line_html
    valued = economics_line_html({"economics": {"disposition": "valued", "label": pl.ESTIMATED, "text": "$1 over a lifetime"}})
    reason = economics_line_html({"economics": {"disposition": "reason", "reason": "no variant was detected, so there is no finding to value"}})
    elsewhere = economics_line_html({"economics": {"disposition": "valued_elsewhere", "reason": "BRCA1 is priced in the ClinVar section, not priced twice"}})
    assert "in no total" in valued
    assert "No value:" in reason and "in no total" not in reason
    assert "Not priced here:" in elsewhere and "in no total" not in elsewhere
