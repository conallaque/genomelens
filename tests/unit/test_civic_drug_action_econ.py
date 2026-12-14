# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The CIViC drug-response economics: a matched level A or B germline item gets an "Other modeled values" row and, where a cited chance of the cancer exists, a calculated-total term.

SYNTHETIC TEST FIXTURE -- NOT A REAL PERSON. Made-up matches shaped like `core.evidence_packs.civic_file_matches`; the pack is stubbed or absent, and nothing is read from a run.
"""
from __future__ import annotations

import re

import pytest

from econ.adapters.registry import _untraced
from econ.pathways.read_scan_value import with_civic_drug_actions
from econ.research import drug_action_econ as D
from econ.totals import projected_value as PV
from report import calculated_total as CT
from report.pages.economics import research_models as RM

WTP = 118_891.36


def _item(gene="BRCA1", drugs=("Olaparib",), disease="Ovarian Cancer", level="A", variant="Y1853C"):
    return {"gene": gene, "variant": variant, "drugs": list(drugs), "disease": disease, "evidence_level": level, "citation": "Made Up 2020", "pmid": "1", "evidence_id": "9",
            "variant_origin": "Rare Germline", "link": ""}


def _match(*items, kind="protein"):
    return [{"kind": kind, "gene": items[0]["gene"], "hgvs_p": "p.Tyr1853Cys", "zygosity": "heterozygous", "predisposing": [], "treatment": list(items)}]


def test_a_matched_level_a_item_yields_the_priced_row_and_the_calculated_total_entry():
    (a,) = D.civic_assessments(_match(_item()), wtp=WTP)
    inmb = 2.93 * WTP - 152_545.0
    genome = (1 - 0.47) * inmb
    assert a["status"] == "valued" and a["treatment_inmb"] == pytest.approx(inmb, abs=0.01)
    assert a["genome_conditional"] == pytest.approx(genome, abs=0.01) and a["genome_conditional"] < a["treatment_inmb"]
    assert a["chance"] == 0.44 and (a["chance_low"], a["chance_high"]) == (0.36, 0.53)
    assert a["expected"] == pytest.approx(genome * 0.44, abs=0.01)
    assert any("PMID 28632866" in s for s in a["sources"]) and any("PMID 40853608" in s for s in a["sources"]) and any("PMID 32951894" in s for s in a["sources"])
    row = D.civic_research_row_dict(a)
    assert row["status"] == "conditional" and row["main_report"] is True and row["value"] == a["expected"] and row["in_calculated_total"] is True and row["in_engine_total"] is False
    assert not _untraced(D.civic_research_row(a))
    e = D.civic_entry(a)
    assert e["projected_value"] == a["expected"] and e["conditional_value"] == a["genome_conditional"] and e["state"] == "conditional" and e["model_key"] == "civic_drug_action"
    base = PV.projected_values({"findings_with_economics": []}, {"evidence_supported_value": 1234.0}, extra_entries=None)["total"]
    withc = PV.projected_values({"findings_with_economics": []}, {"evidence_supported_value": 1234.0}, extra_entries=[e])["total"]
    assert withc["value"] == pytest.approx(base["value"] + a["expected"], abs=0.01)
    assert withc["evidence_supported"] == base["evidence_supported"] == 1234.0 and withc["civic_drug_action"] == a["expected"] and "civic_drug_action" not in base
    assert "never in the evidence-supported one" in CT.basis_sentence(withc) and "CIViC" not in CT.basis_sentence(base)


def test_the_row_shows_the_treatment_as_context_and_the_genomes_value_apart_and_ends_with_the_pointer():
    (a,) = D.civic_assessments(_match(_item()), wtp=WTP)
    r = D.civic_research_row_dict(a)
    labels = [d["label"] for d in r["details"]]
    assert labels[:2] == ["Treatment, as context", "The genome's value of knowing"] and "Expected value" in labels
    assert r["caveat"].endswith("See the guideline for this drug and cancer type.") and "acting on the finding as the cited guideline describes" in r["caveat"].lower()
    assert D.civic_entry(a)["pointer"].endswith("See the guideline for this drug and cancer type.")
    html = RM.row_html(r)
    assert "Treatment, as context" in html and "calculated total only" in html
    assert "Other modeled values" in RM.render_other_modeled_values_main({"rows": [r], "not_applicable": [], "not_computed": []})


def test_a_level_c_or_d_item_yields_no_row_and_no_entry():
    for level in ("C", "D", "E"):
        assert D.civic_assessments(_match(_item(level=level)), wtp=WTP) == []
    assert with_civic_drug_actions({"entries": []}, []) == {"entries": []} and with_civic_drug_actions(None, []) is None


def test_an_item_with_no_registered_cost_effectiveness_is_a_not_computed_row_with_no_entry():
    for it in (_item(drugs=("Madeupnib",)), _item(drugs=("Olaparib", "Madeupnib")), _item(disease="Made Up Carcinoma")):
        (a,) = D.civic_assessments(_match(it), wtp=WTP)
        assert a["status"] == "no_value" and D.civic_entry(a) is None
        r = D.civic_research_row_dict(a)
        assert r["status"] == "not_computed" and r["value"] is None and r["reason"].endswith("See the guideline for this drug and cancer type.") and "$" not in r["reason"]


def test_with_no_cited_chance_the_conditional_value_is_labeled_and_in_no_total():
    cea = D.TreatmentCea("madeupnib", "made up carcinoma", 1.0, 50_000.0, None, "a synthetic result")
    table = (D.CivicPricing("GENEX", "madeupnib", "made up carcinoma", cea, 0.2, "a synthetic testing rate", None),)
    (a,) = D.civic_assessments(_match(_item(gene="GENEX", drugs=("Madeupnib",), disease="Made Up Carcinoma")), wtp=WTP, table=table)
    assert a["status"] == "conditional" and "expected" not in a and a["genome_conditional"] == pytest.approx(0.8 * (WTP - 50_000.0), abs=0.01)
    r = D.civic_research_row_dict(a)
    assert r["in_calculated_total"] is False and "in no total" in r["display"]["caption"] and "no cited chance" in r["caveat"].lower() and not _untraced(D.civic_research_row(a))
    e = D.civic_entry(a)
    assert e["projected_value"] is None and e["conditional_value"] == a["genome_conditional"] and e["in_calculated_total"] is False
    base = PV.projected_values({"findings_with_economics": []}, {"evidence_supported_value": 10.0})["total"]
    withc = PV.projected_values({"findings_with_economics": []}, {"evidence_supported_value": 10.0}, extra_entries=[e])["total"]
    assert withc["value"] == base["value"] and "civic_drug_action" not in withc


def test_an_unfavorable_treatment_gives_no_genome_value():
    dear = D.TreatmentCea("olaparib", "ovarian cancer", 0.2, 190_000.0, None, "a synthetic expensive result")
    table = (D.CivicPricing("BRCA1", "olaparib", "ovarian cancer", dear, 0.47, "x", None),)
    (a,) = D.civic_assessments(_match(_item()), wtp=WTP, table=table)
    assert a["status"] == "no_value" and "not favorable" in a["reason"]


def test_a_variant_and_drug_appearing_twice_is_priced_once():
    assert len(D.civic_assessments(_match(_item(), _item()), wtp=WTP)) == 1


_WORDS = re.compile(r"\b(avoid\w*|consider\w*|recommend\w*|should|must|reduce\w*|increase\w*|contraindicated|resistance|sensitivity)\b", re.I)
_DOSE = re.compile(r"\b\d+(?:\.\d+)?\s?(?:mg|mcg|ml|iu|units?)\b|\bdoses?\b", re.I)


def test_no_recommendation_text_or_statement_is_printed():
    texts = []
    for it in (_item(), _item(drugs=("Madeupnib",))):
        for a in D.civic_assessments(_match(it), wtp=WTP):
            r = D.civic_research_row_dict(a)
            e = D.civic_entry(a) or {}
            texts += [r["caveat"], r["basis"], r["reason"], r.get("research_caveat") or "", *(d["text"] for d in r["details"]), *r["display"].values(), e.get("pointer", ""), e.get("why", ""),
                      e.get("sound_text", ""), RM.row_html(r) if r["status"] != "not_computed" else ""]
    blob = " ".join(texts)
    assert blob.strip() and not _WORDS.search(blob) and not _DOSE.search(blob)
    item = {**_item(), "statement": "SENTINEL STATEMENT", "significance": "SENTINEL SIGNIFICANCE"}
    for a in D.civic_assessments(_match(item), wtp=WTP):
        assert "SENTINEL" not in repr(a) and "SENTINEL" not in repr(D.civic_research_row_dict(a))


def test_with_the_pack_absent_the_stages_return_their_inputs_untouched(monkeypatch):
    from core import evidence_packs as EP
    from pipeline.stages import render, research_economics
    monkeypatch.setattr(EP, "installed", lambda pack: False)
    res = {"schema": "research_econ/1", "rows": [], "not_computed": []}
    vals = {"entries": [], "label": "x"}
    assert research_economics._with_civic_drug_actions(res, {"gene_detection_result": None, "snps_df": None}) is res
    assert render._with_civic_drug_actions(vals, None, None) is vals and render._with_civic_drug_actions(None, None, None) is None


def test_the_stages_add_the_row_and_the_entry_for_a_matched_item(monkeypatch):
    from pipeline.stages import render, research_economics
    from report import evidence_context as ev
    monkeypatch.setattr(ev, "file_matches", lambda *a, **k: _match(_item(), _item(drugs=("Madeupnib",))))
    out = research_economics._with_civic_drug_actions({"schema": "research_econ/1", "rows": [], "not_computed": []}, {})
    assert [r["model_key"] for r in out["rows"]] == ["civic_drug_action"] and [r["status"] for r in out["not_computed"]] == ["not_computed"]
    vals = render._with_civic_drug_actions(None, None, None)
    assert [e["model_key"] for e in vals["entries"]] == ["civic_drug_action"] and vals["entries"][0]["in_calculated_total"] is True


def test_a_class_match_is_priced_once_per_gene_drug_and_cancer_and_the_row_says_it_is_by_class():
    cls = [{"kind": "class", "gene": "BRCA1", "variant": "p.Pro968fs", "variant_type": "frameshift", "zygosity": "heterozygous", "predisposing": [],
            "treatment": [_item(variant="Loss-of-function"), _item(variant="Mutation", level="B")]}]
    (a,) = D.civic_assessments(cls, wtp=WTP)
    assert a["status"] == "valued" and a["matched_by_class"] is True and a["reported_variant"] == "p.Pro968fs" and a["level"] == "A"
    assert "matched by class; the reported variant is p.Pro968fs" in D.civic_research_row_dict(a)["label"]
    both = _match(_item()) + cls
    assert len(D.civic_assessments(both, wtp=WTP)) == 1, "an exact and a class match of the same gene, drug and cancer are one value, not two"


def test_the_brca1_and_brca2_chances_are_the_cited_cumulative_ovarian_cancer_risks_to_age_80():
    chances = {p.gene: p.chance for p in D.CIVIC_PRICING}
    assert (chances["BRCA1"].value, chances["BRCA1"].low, chances["BRCA1"].high) == (0.44, 0.36, 0.53)
    assert (chances["BRCA2"].value, chances["BRCA2"].low, chances["BRCA2"].high) == (0.17, 0.11, 0.25)
    assert all("PMID 28632866" in c.source for c in chances.values())
    (b2,) = D.civic_assessments(_match(_item(gene="BRCA2")), wtp=WTP)
    assert b2["expected"] == pytest.approx(b2["genome_conditional"] * 0.17, abs=0.01)
