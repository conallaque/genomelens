# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Each polygenic panel and PheWAS trait names the PubMed record of its typed effect sizes (E-426, review round R8-10, 2026-11-28).

THE GAP. `PRS_PANELS` and `PHEWAS_TRAITS` carry an author and a year per panel or trait ("Willer 2013 GLGC + Klarin 2017") and no identifier. `data/validation/effect_size_sources.json` (built by
`tools/research/build_effect_size_sources.py`) holds the PubMed IDs the references identify, how, and what could not be identified; `risk/effect_size_sources.py` reads it, the two analyses carry the IDs on their results, and the
report prints them after the source. These tests hold that nothing is added without its source and that the file says what the code's tables say. They check no number: the typed effect sizes are not the file's business.
"""
from __future__ import annotations

import json
import re

import pandas as pd

from risk import effect_size_sources as S
from risk import phewas, prs
from risk.prs import PRS_PANELS
from tools.research import build_effect_size_sources as B

DOC = json.loads(B.OUT.read_text(encoding="utf-8"))
WORKS = {w["pmid"]: w for w in DOC["works"]}


def test_the_file_covers_exactly_the_panels_and_traits_of_the_code_and_repeats_their_references():
    assert set(DOC["prs"]) == set(PRS_PANELS) and set(DOC["phewas"]) == set(phewas.PHEWAS_TRAITS)
    for name, p in PRS_PANELS.items():
        assert DOC["prs"][name]["reference"] == p["reference"], name
    for name, t in phewas.PHEWAS_TRAITS.items():
        assert DOC["phewas"][name]["reference"] == t["reference"], name


def test_every_entry_has_a_record_or_says_why_it_has_none_and_every_record_is_in_the_file():
    for table in ("prs", "phewas"):
        for name, e in DOC[table].items():
            if e["pmids"]:
                assert all(re.fullmatch(r"\d{5,9}", p) and p in WORKS for p in e["pmids"]), (name, e["pmids"])
                assert e.get("identified_by"), name
            else:
                assert e.get("not_findable"), (name, "neither an ID nor a reason")
    used = {p for t in ("prs", "phewas") for e in DOC[t].values() for p in e["pmids"]}
    assert used == set(WORKS), "the records listed are exactly the ones the entries use"
    assert len(used) >= 45


def test_the_years_a_reference_names_are_the_years_of_its_records_unless_the_entry_says_something_was_not_identified():
    for table in ("prs", "phewas"):
        for name, e in DOC[table].items():
            years = set(re.findall(r"\b(?:19|20)\d\d\b", e["reference"]))
            if not years or not e["pmids"] or e.get("unresolved"):
                continue
            record_years = {WORKS[p]["year"] for p in e["pmids"]}
            assert years <= record_years, (name, e["reference"], sorted(record_years))


def test_every_record_has_a_first_author_a_journal_and_a_title():
    for w in WORKS.values():
        assert w["first_author"] and w["journal"] and len(w["title"]) > 20 and re.fullmatch(r"(19|20)\d\d", w["year"]), w


def test_what_the_reference_names_and_could_not_be_identified_is_recorded_not_dropped():
    assert DOC["phewas"]["Hemoglobin"]["pmids"] == [] and "data set" in DOC["phewas"]["Hemoglobin"]["not_findable"]
    assert DOC["phewas"]["Lipoprotein(a)"]["unresolved"] and "Trinder 2021" in DOC["phewas"]["Lipoprotein(a)"]["unresolved"][0]
    assert "approximate" in DOC["phewas"]["Fasting glucose"]["identified_by"]


def test_ldl_cholesterol_does_not_carry_the_coronary_disease_paper_that_shares_an_author_and_year_with_its_reference():
    """The reference says "Klarin 2017". His 2017 first-author paper (PMID 28714974) is on coronary disease; his lipid paper is 2018 (PMID 30275531). A year and an author are not an identification when the subject differs."""
    ldl = DOC["phewas"]["LDL cholesterol"]
    assert ldl["pmids"] == ["24097068"], "Willer 2013 only"
    assert len(ldl["unresolved"]) == 1 and "Klarin 2017" in ldl["unresolved"][0] and "28714974" in ldl["unresolved"][0] and "30275531" in ldl["unresolved"][0]


#: the subject word each record chosen BY the entry's subject (the author or consortium has more than one paper that year) must carry in its title
SUBJECT_WORDS = {
    ("prs", "Coronary Artery Disease"): ("coronary",),
    ("prs", "Type 2 Diabetes"): ("diabetes",),
    ("phewas", "Lipoprotein(a)"): ("lipoprotein",),
    ("phewas", "25-OH Vitamin D"): ("vitamin d",),
}


def test_a_record_chosen_by_the_subject_is_about_the_subject_and_a_new_such_entry_has_to_name_its_subject_here():
    chosen = {(t, n) for t in ("prs", "phewas") for n, e in DOC[t].items() if "on the panel's subject" in (e.get("identified_by") or "")}
    assert chosen == set(SUBJECT_WORDS), f"entries chosen by subject: {sorted(chosen)}; name the subject word of each in SUBJECT_WORDS"
    for (t, n), words in SUBJECT_WORDS.items():
        for p in DOC[t][n]["pmids"]:
            title = WORKS[p]["title"].lower()
            assert any(w in title for w in words), (n, p, WORKS[p]["title"])


def test_the_file_is_what_the_mapping_and_the_code_say_without_going_to_the_network():
    assert B.main(["--check"]) == 0


def test_the_lookup_gives_ids_text_and_nothing_for_a_name_it_does_not_know():
    assert S.pmids("prs", "Coronary Artery Disease") == ["26343387", "30309464", "28714974"]
    assert S.pmid_text("prs", "Coronary Artery Disease") == "PMIDs 26343387, 30309464, 28714974"
    assert S.pmid_text("phewas", "Height") == "PMID 36224396"
    assert S.pmids("prs", "No Such Panel") == [] and S.pmid_text("phewas", "Hemoglobin") == "" and S.sources("prs", "nothing") == {}


def test_the_two_analyses_carry_the_ids_on_every_panel_and_trait():
    out = prs.analyze_polygenic_scores(pd.DataFrame({"genotype": []}, index=pd.Index([], name="rsid")), sex="female")
    assert {n: p["pmids"] for n, p in out["panels"].items()} == {n: DOC["prs"][n]["pmids"] for n in PRS_PANELS}
    ph = phewas.analyze_phewas(pd.DataFrame({"genotype": []}, index=pd.Index([], name="rsid")), sex="female")
    assert {n: t["pmids"] for n, t in ph["traits"].items()} == {n: DOC["phewas"][n]["pmids"] for n in phewas.PHEWAS_TRAITS}


def test_the_report_prints_the_ids_after_the_source_of_a_panel_and_of_a_trait():
    from report.pages.polygenic import build_phewas_html, build_prs_html
    panel = {"trait_short": "CAD", "description": "d", "reference": PRS_PANELS["Coronary Artery Disease"]["reference"], "pmids": S.pmids("prs", "Coronary Artery Disease"),
             "population_lifetime_risk": "x", "high_tier_implication": "y",
             "result": {"status": "computed", "tier": "Average", "tier_class": "tier-average", "percentile": 50.0, "z_score": 0.0, "callability": 100.0, "confidence": "high", "confidence_note": "",
                        "n_used": 1, "n_expected": 1, "used": [], "missing": []}}
    html = build_prs_html({"panels": {"Coronary Artery Disease": panel}, "headline_findings": []})
    assert "Source: CARDIoGRAMplusC4D Consortium 2015 + Inouye 2018 + Klarin 2017 (PMIDs 26343387, 30309464, 28714974)" in html
    bare = build_prs_html({"panels": {"X": {**panel, "pmids": []}}, "headline_findings": []})
    assert "Klarin 2017</em></div>" in bare, "a panel whose reference identifies no record prints its source as before"
    trait = {"category": "Anthropometric", "unit": "cm", "mean": 170.0, "sd": 9.0, "reference": "Yengo 2022", "pmids": ["36224396"], "variants": [],
             "result": {"status": "ok", "percentile": 55.0, "predicted_value": 171.0, "z_score": 0.1, "used_variants": [], "tier": "Average", "tier_class": "tier-average",
                        "n_used": 1, "n_total": 1}}
    page = {"traits": {"Height": trait}, "by_category": {"Anthropometric": ["Height"]}, "headline": [], "n_traits": 1, "n_scored": 1}
    assert "GWAS source:</em> Yengo 2022 (PMID 36224396)" in build_phewas_html(page)
    page["traits"]["Height"] = {**trait, "pmids": []}
    assert "GWAS source:</em> Yengo 2022</div>" in build_phewas_html(page)
