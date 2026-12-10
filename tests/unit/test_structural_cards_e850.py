# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Cards for the read-depth whole-gene deletions: CYP2A6, UGT2B17, GSTM1 (E-850). SYNTHETIC CALLS, NO REAL PERSON."""
from __future__ import annotations

from core.structural_alleles import LABEL, StructuralCall
from report.pages.read_scans import render_read_scans_section
from risk import read_findings
from risk import structural_cards as sc


def _call(gene, deleted, conf="High", status="called", **kw):
    meaning = {0: f"no copy of the {gene} deletion seen", 1: f"one copy carries the {gene} deletion", 2: f"both copies carry the {gene} deletion"}
    return StructuralCall(gene, "whole-gene deletion", status, "GRCh38", None if deleted is None else 2 - deleted, deleted, None, conf if status == "called" else None,
                          detail={"meaning": meaning, **kw.pop("detail", {})}, **kw)


def _card(scan, gene):
    return next(c for c in sc.build(scan)["cards"] if c["gene"] == gene)


def test_a_scan_that_did_not_run_gives_no_cards():
    assert sc.build(None) == {"available": False, "cards": []}


def test_every_card_carries_the_calls_label_and_confidence():
    scan = {g: _call(g, 2) for g in ("CYP2A6", "UGT2B17", "GSTM1")}
    for c in sc.build(scan)["cards"]:
        assert c["label"] == LABEL == "Calculated from read depth" and c["confidence"] == "High" and c["reading"]
        assert "No recommendation is written" in c["limits"] and "does not name the other copy's allele" in c["limits"]


def test_a_locus_that_could_not_be_counted_is_never_a_normal_copy_number():
    c = _card({"GSTM1": StructuralCall("GSTM1", "whole-gene deletion", "not_assessed", "GRCh38", reason="too few control reads")}, "GSTM1")
    assert c["reading"].startswith("Not assessed") and "not a normal copy number" in c["reading"] and not c["associations"] and c["confidence"] is None


def test_the_association_is_shown_only_for_the_deletion_state_the_study_measured():
    two = _card({"UGT2B17": _call("UGT2B17", 2)}, "UGT2B17")
    assert [a["citation"] for a in two["associations"]] == ["Jakobsson 2006, J Clin Endocrinol Metab, PMID 16332934"] and two["associations"][0]["label"] == "Published"
    one = _card({"UGT2B17": _call("UGT2B17", 1)}, "UGT2B17")
    assert not one["associations"] and "two deleted copies" in one["note"]
    zero = _card({"GSTM1": _call("GSTM1", 0)}, "GSTM1")
    assert not zero["associations"] and "No deletion was seen" in zero["note"]
    null = _card({"GSTM1": _call("GSTM1", 2)}, "GSTM1")
    assert "1.44" in null["associations"][0]["text"] and "PMID 12117698" in null["associations"][0]["citation"]


def test_cyp2a6_names_the_trial_for_the_metabolite_ratio_and_not_the_copy_count():
    c = _card({"CYP2A6": _call("CYP2A6", 1)}, "CYP2A6")
    cites = " ".join(a["citation"] for a in c["associations"])
    assert "PMID 25683822" in cites and "PMID 25588294" in cites
    assert "not this copy count" in c["associations"][1]["text"] and "smokes" in c["economics"]["text"]


def test_economics_is_stated_and_no_dollar_figure_is_formed():
    for g in ("CYP2A6", "UGT2B17", "GSTM1"):
        c = _card({g: _call(g, 2)}, g)
        assert c["economics"]["state"] in ("not_priced", "conditional") and "not priced" in c["economics"]["text"]
        assert not any(k in c for k in ("value_usd", "cost", "qaly"))


def test_the_locus_scale_is_printed_when_it_is_not_one():
    assert _card({"GSTM1": _call("GSTM1", 2, detail={"scale": 0.8})}, "GSTM1")["locus_scale"] == 0.8
    assert _card({"GSTM1": _call("GSTM1", 2, detail={"scale": 1.0})}, "GSTM1")["locus_scale"] is None


def test_the_cards_travel_in_the_read_findings_and_the_page_prints_them():
    scan = {g: _call(g, 2) for g in ("CYP2A6", "UGT2B17", "GSTM1")}
    rf = read_findings.build(None, None, None, structural_scan=scan)
    assert rf["available"] and rf["structural"]["available"] and "structural" not in read_findings.build(None, None, None, structural_scan=None)
    rf["repeats"] = rf.get("repeats") or {}
    html = render_read_scans_section({**rf, "repeats": {"available": False}, "mito": {"available": False}, "chip": {"available": False}})
    assert "Whole-gene deletions counted from read depth" in html and "Calculated from read depth" in html and "PMID 16332934" in html and "High confidence" in html


def test_the_pipeline_hands_the_structural_scan_to_the_read_findings():
    import inspect

    from pipeline.stages import reads
    assert '_scans.get("structural_scan")' in inspect.getsource(reads)


# ── E-880: the conditional cessation estimate for CYP2A6 ─────────────────────────────────────────────────────────────────────────
def _entries(person, deleted=1):
    from econ.pathways.read_scan_value import value_read_findings
    rf = read_findings.build(None, None, None, structural_scan={"CYP2A6": _call("CYP2A6", deleted)})
    return value_read_findings(rf, {"wtp": 118_891.36}, person)["entries"]


def test_a_smoker_gets_a_labeled_conditional_estimate_in_no_total():
    (e,) = [x for x in _entries({"labs": {"smoker": True}, "age": 40}) if x.get("scan") == "structural"]
    (v,) = e["shown_values"]
    assert v["label"] == "Estimated" and v["estimate"] == "cyp2a6_cessation_choice" and 20_000 < v["value_usd"] < 45_000 and e["projected_value"] is None
    assert "5.3 points" in v["text"] and "PMID 25588294" in v["basis"] and "PMID 23343063" in v["basis"] and "Not in any total" in v["basis"] and "not statistically significant" in v["basis"]


def test_unknown_or_no_smoking_status_reads_not_applicable():
    for person in ({}, {"labs": {"smoker": False}}, {"labs": {}}):
        (e,) = [x for x in _entries(person) if x.get("scan") == "structural"]
        assert not e.get("shown_values") and e["pointer"].startswith("Not applicable") and e["projected_value"] is None


def test_no_estimate_without_a_deleted_copy_and_none_outside_the_published_ages():
    assert not [x for x in _entries({"labs": {"smoker": True}}, deleted=0) if x.get("scan") == "structural"]
    (e,) = [x for x in _entries({"labs": {"smoker": True}, "age": 70}) if x.get("scan") == "structural"]
    assert not e.get("shown_values") and "ages 25 to 54" in e["pointer"]


def test_the_page_prints_the_estimate_beside_the_card():
    from econ.pathways.read_scan_value import value_read_findings
    rf = read_findings.build(None, None, None, structural_scan={"CYP2A6": _call("CYP2A6", 1)})
    vals = value_read_findings(rf, {"wtp": 118_891.36}, {"labs": {"smoker": True}, "age": 40})
    html = render_read_scans_section({**rf, "repeats": {"available": False}, "mito": {"available": False}, "chip": {"available": False}}, vals)
    assert "If you smoke: choosing the nicotine patch" in html


def test_gstt1_shows_its_published_association_for_two_deleted_copies_only_and_never_a_normal_result_when_not_assessable():
    two = _card({"GSTT1": _call("GSTT1", 2)}, "GSTT1")
    assert "1.24" in two["associations"][0]["text"] and "PMID 23975364" in two["associations"][0]["citation"] and two["associations"][0]["label"] == "Published"
    assert not _card({"GSTT1": _call("GSTT1", 1)}, "GSTT1")["associations"]
    na = _card({"GSTT1": StructuralCall("GSTT1", "whole-gene deletion", "not_assessed", "GRCh38", reason="the gene lies on an alternate contig")}, "GSTT1")
    assert na["reading"].startswith("Not assessable on this alignment") and "not a normal or a deleted result" in na["reading"] and not na["associations"]
