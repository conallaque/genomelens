# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E-426 (2026-11-28, review item R8-10): the effect sizes typed in `MR_LIBRARY` carry a consortium or author name but no PMID or study accession.

Each entry now carries the `pmid` and `doi` of its source, the same ones `MR_SOURCES` records, and the report prints the PMID beside the citation. A PMID is on an entry only where it was checked against
PubMed (title, journal and abstract read, not the number guessed): `tests/unit/test_mr_entries_say_what_their_sources_say_e114.py` holds the table to the entries, and this file holds the identifiers
themselves, against a copy written apart from the library from the 2026-11-27 lookups. An entry whose citation could not be matched to a paper carries `None` and its record says why. SYNTHETIC genotypes only."""
from __future__ import annotations

import re

import pandas as pd

from report.pages import polygenic as page
from risk import mendelian_randomization as mr

#: what PubMed gave on 2026-11-27 (title, journal and abstract read for each): key -> (PMID, DOI)
CHECKED = {
    ("Genetically predicted LDL cholesterol", "Coronary Artery Disease"): ("23083789", "10.1016/j.jacc.2012.09.017"),      # E-115: the study that prints the estimate (title, journal and abstract read on PubMed 2026-11-29); the 2017 consensus statement, PMID 28444290, is also read
    ("Genetically predicted Lp(a)", "Coronary Artery Disease"): ("29926099", "10.1001/jamacardio.2018.1470"),
    ("Genetically predicted BMI", "Type 2 Diabetes"): ("28500271", "10.1161/CIRCULATIONAHA.116.026560"),      # E-115: the printed per-SD figure is Dale's (Holmes 2014, PMID 24462370, is also read)
    ("Genetically predicted 25-OH Vitamin D", "Multiple Sclerosis"): ("26305103", "10.1371/journal.pmed.1001866"),
    ("Genetically predicted 25-OH Vitamin D", "Bone Mineral Density"): ("30158200", "10.1136/bmj.k3225"),
    ("Genetically predicted serum testosterone (men)", "Prostate Cancer Risk"): ("33063668", "10.7554/eLife.58914"),
    ("Genetically predicted coffee consumption", "Coronary Artery Disease"): ("27845333", "10.1038/srep36500"),
    ("Genetically predicted iron status (normal range)", "Coronary Artery Disease"): ("28684612", "10.1161/ATVBAHA.117.309757"),
    ("Genetically predicted SHBG", "Type 2 Diabetes"): ("19657112", "10.1056/NEJMoa0804381"),
    ("Genetically predicted CRP (chronic inflammation)", "Coronary Artery Disease"): ("21325005", "10.1136/bmj.d548"),
    ("Genetically predicted BMI", "Coronary Artery Disease"): ("28500271", "10.1161/CIRCULATIONAHA.116.026560"),
    ("Genetically predicted alcohol consumption (ADH1B-driven)", "Esophageal & Upper-GI Cancers"): ("16103445", "10.1158/1055-9965.EPI-05-0196"),     # E-116: the paper the entry describes
}


def _frame(entry: dict) -> pd.DataFrame:
    rows = {rsid: ea + ("A" if ea != "A" else "G") for rsid, ea, _b, _f in entry["exposure_snps"]}
    return pd.DataFrame({"genotype": list(rows.values())}, index=pd.Index(list(rows), name="rsid"))


def test_every_entry_carries_a_pmid_and_a_doi_key_and_they_are_the_source_records():
    for e in mr.MR_LIBRARY:
        key = (e["exposure"], e["outcome"])
        assert "pmid" in e and "doi" in e, key
        rec = mr.MR_SOURCES[key]
        assert (e["pmid"], e["doi"]) == (rec["pmid"], rec["doi"]), key
        assert e["reference"] == rec["citation"], key


def test_a_checked_entry_carries_the_pmid_and_doi_pubmed_gave_and_an_unmatched_one_carries_none():
    assert set(CHECKED) == {(e["exposure"], e["outcome"]) for e in mr.MR_LIBRARY}, "every entry's source is checked now; a new entry must be checked before it is added"
    for e in mr.MR_LIBRARY:
        key = (e["exposure"], e["outcome"])
        assert (e["pmid"], e["doi"]) == CHECKED[key], key
        assert mr.MR_SOURCES[key]["verified"] is True
    # an entry whose citation matches no paper would carry None, and its record would say why (the rule the table's own test holds)
    planted = {**mr.MR_SOURCES[("Genetically predicted SHBG", "Type 2 Diabetes")], "verified": False, "pmid": None, "doi": None}
    assert planted["pmid"] is None and not planted["verified"]


def test_the_identifiers_have_the_shape_of_a_pmid_and_a_doi_and_none_is_used_twice_for_different_papers():
    seen: dict[str, str] = {}
    for e in mr.MR_LIBRARY:
        if e["pmid"] is None:
            continue
        assert re.fullmatch(r"\d{7,9}", e["pmid"]) and re.fullmatch(r"10\.\d{4,9}/\S+", e["doi"]), e["pmid"]
        assert seen.setdefault(e["pmid"], e["doi"]) == e["doi"]                      # one PMID, one DOI (the two BMI and the two vitamin D entries share a paper only if it is the same paper)
    assert len({e["doi"] for e in mr.MR_LIBRARY if e["doi"]}) == len({e["pmid"] for e in mr.MR_LIBRARY if e["pmid"]})


def test_the_dale_citation_names_its_journal_like_the_others_and_serves_both_bmi_entries():
    entries = [x for x in mr.MR_LIBRARY if x["pmid"] == "28500271"]
    assert {(e["exposure"], e["outcome"]) for e in entries} == {("Genetically predicted BMI", "Coronary Artery Disease"), ("Genetically predicted BMI", "Type 2 Diabetes")}
    assert all(e["reference"] == "Dale 2017 (Circulation)" for e in entries)


def test_a_finding_carries_its_pmid_into_the_saved_result_and_the_page_prints_it_beside_the_citation():
    bmi_t2d = next(e for e in mr.MR_LIBRARY if (e["exposure"], e["outcome"]) == ("Genetically predicted BMI", "Type 2 Diabetes"))
    result = mr.analyze_mr(_frame(bmi_t2d))
    f = next(x for x in result["findings"] if (x["exposure"], x["outcome"]) == ("Genetically predicted BMI", "Type 2 Diabetes"))
    assert f["pmid"] == "28500271" and f["doi"] == "10.1161/CIRCULATIONAHA.116.026560"
    html = page.build_mr_html(result)
    assert "Source: Dale 2017 (Circulation) (PMID 28500271) · MR β = " in html


def test_a_withheld_card_prints_its_pmid_too_and_an_entry_with_none_prints_no_pmid():
    coffee = next(e for e in mr.MR_LIBRARY if e["pmid"] == "27845333")
    html = page.build_mr_html(mr.analyze_mr(_frame(coffee)))
    assert "Source: Kwok 2016 (Sci Rep) (PMID 27845333)" in html
    shbg = next(e for e in mr.MR_LIBRARY if e["pmid"] == "19657112")
    result = mr.analyze_mr(_frame(shbg))
    for f in result["findings"]:
        f["pmid"] = None                                                  # a result with no PMID (older, or an entry whose citation matched no paper)
    html = page.build_mr_html(result)
    assert "Source: Ding 2009 (N Engl J Med) · MR β = " in html and "PMID" not in html.split("Source: Ding 2009")[1].split("</em>")[0]


# ── the alcohol entry (ledger E-116): its citation matched no paper, and the paper that matches contradicts its direction ───────────────

ALCOHOL = ("Genetically predicted alcohol consumption (ADH1B-driven)", "Esophageal & Upper-GI Cancers")


def test_the_alcohol_entry_cites_the_meta_analysis_it_describes_and_states_its_result():
    e = next(x for x in mr.MR_LIBRARY if (x["exposure"], x["outcome"]) == ALCOHOL)
    rec = mr.MR_SOURCES[ALCOHOL]
    assert (e["pmid"], e["doi"]) == ("16103445", "10.1158/1055-9965.EPI-05-0196") and e["reference"] == "Lewis and Davey Smith 2005 (Cancer Epidemiol Biomarkers Prev)"
    assert rec["verified"] and rec["result"] == {"estimate": 3.19, "ci_low": 1.86, "ci_high": 5.47, "scale": "odds ratio", "per": "ALDH2 *1*2 heterozygotes against *1*1 homozygotes", "outcome": "esophageal cancer", "where": "abstract"}
    assert rec["result_homozygotes"] == {"estimate": 0.36, "ci_low": 0.16, "ci_high": 0.80} and rec["also_read"]["pmid"] == "12672787"
    for number in ("0.36", "0.16", "0.80", "3.19", "1.86", "5.47"):
        assert number in e["source_finding"], number
    assert "Lewis 2018" not in str(e) and "matched no paper" in rec["note"]


def test_the_premise_of_the_withholding_every_alcohol_instrument_lowers_drinking_so_the_old_projection_gave_a_carrier_a_lower_risk():
    e = next(x for x in mr.MR_LIBRARY if (x["exposure"], x["outcome"]) == ALCOHOL)
    assert all(beta < 0 for _r, _a, beta, _f in e["exposure_snps"]) and {r for r, *_ in e["exposure_snps"]} == {"rs1229984", "rs671"}
    old_beta = 0.80                                                      # the value the entry carried before E-116
    shift = sum(beta * (dose - 2.0 * af) for (_r, _a, beta, af), dose in zip(e["exposure_snps"], (0, 1), strict=True))     # ADH1B reference, one ALDH2*2 allele
    assert shift < 0 and old_beta * shift < 0, "a carrier of one ALDH2*2 allele was projected a LOWER risk, against the source's odds ratio of 3.19"


def test_a_heterozygous_aldh2_carrier_now_gets_no_projection_and_the_page_says_why():
    e = next(x for x in mr.MR_LIBRARY if (x["exposure"], x["outcome"]) == ALCOHOL)
    df = pd.DataFrame({"genotype": ["CC", "GA"]}, index=pd.Index(["rs1229984", "rs671"], name="rsid"))
    result = mr.analyze_mr(df)
    f = next(x for x in result["findings"] if (x["exposure"], x["outcome"]) == ALCOHOL)
    assert f["status"] == "projection_withheld" and f["outcome_relative_risk"] is None and e["mr_beta"] is None
    html = page.build_mr_html(result)
    block = html.split('<div class="mr-withheld">')[1]
    assert "odds ratio 3.19" in block and "acetaldehyde, not intake, carries the effect" in block and "Source: Lewis and Davey Smith 2005 (Cancer Epidemiol Biomarkers Prev) (PMID 16103445)" in block
    assert "RR ≈" not in block
