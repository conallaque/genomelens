# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E-114 (2026-11-27): every Mendelian-randomization entry says what its source says, and where the source does not support a projection the program withholds it and states why.

The library gave a projection for pairs whose source found nothing (coffee and coronary disease: odds ratio 0.96, 95% interval 0.80 to 1.14, printed as "MR suggests modest cardio-protective effect"), for a pair the
source never estimated (vitamin D and bone density) and for an exposure the entry did not measure (free testosterone in the source, total testosterone in the entry). A withheld entry now carries the source's own result
(`source_finding`) and the reason (`withheld_reason`), its finding has the status `projection_withheld` with no score and no relative risk, no economic row is built from it, and the report prints both texts.
`MR_SOURCES` holds each entry's source as PubMed gives it, and the checks below hold the library to it: an interval that includes 1 cannot carry a projection, a pinned value is the log of the printed estimate, and
the numbers in an entry's text are the table's. SYNTHETIC genotypes only.
"""
from __future__ import annotations

import math

import pandas as pd

from econ.totals import health_economics as he
from report.pages import polygenic as page
from risk import mendelian_randomization as mr

COFFEE = ("Genetically predicted coffee consumption", "Coronary Artery Disease")


def _entry(key: tuple[str, str]) -> dict:
    return next(e for e in mr.MR_LIBRARY if (e["exposure"], e["outcome"]) == key)


def _frame(entry: dict, dose: int = 1) -> pd.DataFrame:
    """A genome carrying `dose` copies of the effect allele at each of the entry's instruments (a letter that is not the effect allele elsewhere)."""
    rows = {}
    for rsid, ea, _beta, _af in entry["exposure_snps"]:
        other = "A" if ea != "A" else "G"
        rows[rsid] = ea * dose + other * (2 - dose)
    return pd.DataFrame({"genotype": list(rows.values())}, index=pd.Index(list(rows), name="rsid"))


def _finding(result: dict, key: tuple[str, str]) -> dict:
    return next(f for f in result["findings"] if (f["exposure"], f["outcome"]) == key)


def _problems(library: list[dict], sources: dict) -> list[str]:
    """What is wrong between the entries and their sources: the rule the library is held to."""
    out: list[str] = []
    keys = {(e["exposure"], e["outcome"]) for e in library}
    for e in library:
        key = (e["exposure"], e["outcome"])
        withheld = e.get("projection") == "withheld"
        if withheld:
            if e.get("mr_beta") is not None:
                out.append(f"{key}: a withheld entry carries a beta")
            for field in ("source_finding", "withheld_reason"):
                if not str(e.get(field) or "").strip():
                    out.append(f"{key}: a withheld entry has no {field}")
        elif e.get("mr_beta") is None:
            out.append(f"{key}: no beta and not withheld")
        rec = sources.get(key)
        if rec is None:
            continue
        if rec["citation"] != e["reference"]:
            out.append(f"{key}: the entry cites {e['reference']!r}, the source record {rec['citation']!r}")
        res = rec.get("result")
        if not res:
            continue
        if res["ci_low"] < 1.0 < res["ci_high"] and not withheld:          # a printed limit of exactly 1.00 does not cross it (Gill 2017 reports P=0.039 for 0.88 to 1.00)
            out.append(f"{key}: the source's interval includes 1 and the entry still projects")
        if not res.get("where"):
            out.append(f"{key}: the printed result does not say where it is printed")          # the project's rule of 2026-11-28: a printed figure is quoted with its place in the paper
        expected = math.log(res["estimate"]) * (-1.0 if rec.get("per_direction") == "lower" else 1.0)     # a source that prints the effect per SD LOWER gives the beta per SD higher as the inverse
        if rec.get("pins_beta") and not withheld and abs(e["mr_beta"] - expected) > 1e-3:
            out.append(f"{key}: beta {e['mr_beta']:.4f} is not the log of the printed {res['estimate']}")
        text = e["source_finding"] if withheld else e["explanation"]
        for number in (res["estimate"], res["ci_low"], res["ci_high"]):
            # a ratio is quoted to two decimals as the source prints it ("0.96"); a percent reduction as printed ("54.5%"), so a figure may also stand in its shortest form
            if f"{number:.2f}" not in text and (res.get("scale") != "percent reduction in risk" or f"{number:g}%" not in text):
                out.append(f"{key}: the printed {number:.2f} is not in the entry's text")
    out += [f"{key}: a source record with no entry" for key in sources if key not in keys]
    return out


def test_the_library_is_held_to_its_sources():
    assert _problems(mr.MR_LIBRARY, mr.MR_SOURCES) == []


def test_the_check_is_not_vacuous():
    """Plant each fault in a copy and the rule must name it."""
    coffee = _entry(COFFEE)
    projecting = {**coffee, "projection": None, "mr_beta": -0.05}
    assert any("interval includes 1" in p for p in _problems([projecting], mr.MR_SOURCES))
    assert any("carries a beta" in p for p in _problems([{**coffee, "mr_beta": -0.05}], mr.MR_SOURCES))
    assert any("no source_finding" in p for p in _problems([{**coffee, "source_finding": ""}], mr.MR_SOURCES))
    assert any("no withheld_reason" in p for p in _problems([{**coffee, "withheld_reason": " "}], mr.MR_SOURCES))
    assert any("not in the entry's text" in p for p in _problems([{**coffee, "source_finding": "no association"}], mr.MR_SOURCES))
    assert any("cites" in p for p in _problems([{**coffee, "reference": "Kwok 2015"}], mr.MR_SOURCES))
    assert any("no beta and not withheld" in p for p in _problems([{**coffee, "projection": None}], {}))
    assert any("no entry" in p for p in _problems([], mr.MR_SOURCES))
    pinned = {COFFEE: {**mr.MR_SOURCES[COFFEE], "pins_beta": True}}
    assert any("is not the log" in p for p in _problems([{**coffee, "projection": None, "mr_beta": -0.05}], pinned))
    unplaced = {COFFEE: {**mr.MR_SOURCES[COFFEE], "result": {k: v for k, v in mr.MR_SOURCES[COFFEE]["result"].items() if k != "where"}}}
    assert any("does not say where" in p for p in _problems([coffee], unplaced))
    ldl = _entry(LDL_CAD)
    assert any("not in the entry's text" in p for p in _problems([{**ldl, "source_finding": "a 54.5 reduction, 48.8 to 59.5"}], mr.MR_SOURCES)), "a percent figure is held to the form the source prints it in"
    assert _problems([ldl], {LDL_CAD: mr.MR_SOURCES[LDL_CAD]}) == []


# ── coffee and coronary disease: the source found no association ───────────────────────────────────────────────────

def test_coffee_is_the_null_result_the_source_reports_and_carries_no_projection():
    entry = _entry(COFFEE)
    rec = mr.MR_SOURCES[COFFEE]
    assert rec["result"] == {"estimate": 0.96, "ci_low": 0.80, "ci_high": 1.14, "scale": "odds ratio", "per": "genetically predicted coffee consumption", "outcome": "ischemic heart disease", "where": "abstract"}
    assert rec["doi"] == "10.1038/srep36500" and rec["pmid"] == "27845333"
    assert entry["projection"] == "withheld" and entry["mr_beta"] is None and entry["mr_unit"] is None
    assert entry["reference"] == "Kwok 2016 (Sci Rep)"
    assert "0.96" in entry["source_finding"] and "0.80 to 1.14" in entry["source_finding"] and "not associated" in entry["source_finding"]
    assert "cardio-protective" not in entry["explanation"] and "protective" not in entry["source_finding"]


def test_a_withheld_finding_has_a_status_of_its_own_and_no_relative_risk_but_it_keeps_the_persons_score():
    """Since 2026-11-29 (project: "fix ALL hidden values that are calculated"; inventory HV-50) the person's own score is kept on a withheld entry and shown with its provenance
    label; the relative risk stays None, the status stays withheld, and `personal_projection` says why no figure follows where the source gives none (coffee: no unit)."""
    entry = _entry(COFFEE)
    result = mr.analyze_mr(_frame(entry))
    f = _finding(result, COFFEE)
    assert f["status"] == mr.STATUS_WITHHELD == "projection_withheld"
    assert f["outcome_relative_risk"] is None and f["outcome_shift_log_or"] is None
    assert isinstance(f["exposure_z"], float) and isinstance(f["exposure_percentile"], float) and isinstance(f["exposure_shift_sd"], float)
    assert f["personal_projection"] == {"kind": "none", "inability": mr.NO_PROJECTION_POSSIBLE[COFFEE]}
    assert f["n_used"] == len(entry["exposure_snps"]) and f["withheld_reason"] == entry["withheld_reason"]
    assert result["n_total"] == len(result["findings"]) and result["n_computed"] == sum(1 for x in result["findings"] if x["status"] == "ok")
    assert f not in [x for x in result["findings"] if x["status"] == "ok"]


def test_without_its_instrument_a_withheld_entry_is_insufficient_data_as_before():
    f = _finding(mr.analyze_mr(pd.DataFrame({"genotype": ["AA"]}, index=pd.Index(["rs1"], name="rsid"))), COFFEE)
    assert f["status"] == "insufficient_data" and f["n_used"] == 0 and f["outcome_relative_risk"] is None


def test_no_economic_row_is_built_from_a_withheld_finding():
    entry = _entry(COFFEE)
    result = mr.analyze_mr(_frame(entry))
    assert [r for r in he._mr_findings(result) if r["phenotype"] == entry["exposure"]] == []
    # even a withheld finding handed a relative risk by mistake is not valued: the status decides
    forged = {**_finding(result, COFFEE), "outcome_relative_risk": 1.5}
    assert he._mr_findings({"findings": [forged]}) == []


def test_the_report_says_what_the_source_found_and_why_there_is_no_projection():
    entry = _entry(COFFEE)
    html = page.build_mr_html(mr.analyze_mr(_frame(entry)))
    assert "Not projected by the program" in html
    assert "What the source found: Genetically predicted coffee consumption was not associated with ischemic heart disease" in html
    assert "odds ratio 0.96, 95% confidence interval 0.80 to 1.14" in html
    assert "Why the program does not project it: A confidence interval that includes no effect gives no direction to project" in html
    assert "Source: Kwok 2016 (Sci Rep)" in html
    assert "cardio-protective" not in html
    card = html.split('<div class="mr-withheld">')[1]
    assert "RR ≈" not in card and "Your place on the genetic score" not in card


def test_a_report_whose_instruments_cannot_be_read_lists_each_entry_with_what_its_source_found():
    """Inventory HV-59: an entry none of whose variants could be read used to vanish from the page with its source finding, which needs no genotype. It is now listed under 'No
    projection given' with that finding and the plain reason."""
    result = mr.analyze_mr(pd.DataFrame({"genotype": ["AA"]}, index=pd.Index(["rs1"], name="rsid")))
    assert {f["status"] for f in result["findings"]} == {"insufficient_data"}
    html = page.build_mr_html(result)
    assert "mr-withheld" in html and "Not projected by the program" in html
    assert html.count("could be read in your data") == len(mr.MR_LIBRARY)
    for e in mr.MR_LIBRARY:
        found = e.get("source_finding") or e["explanation"]
        assert found[:60].replace("'", "&#x27;") in html or found[:60] in html, e["exposure"]


# ── vitamin D and bone mineral density: the source found no effect on fracture ────────────────────────────────────────

VITAMIN_D_BMD = ("Genetically predicted 25-OH Vitamin D", "Bone Mineral Density")


def test_vitamin_d_to_bone_density_is_withheld_and_the_page_says_the_source_found_no_effect_on_fracture():
    entry = _entry(VITAMIN_D_BMD)
    rec = mr.MR_SOURCES[VITAMIN_D_BMD]
    assert rec["doi"] == "10.1136/bmj.k3225" and rec["pmid"] == "30158200" and entry["reference"] == "Trajanoska 2018 (BMJ)"
    assert entry["projection"] == "withheld" and entry["mr_beta"] is None
    assert "not associated with fracture risk" in entry["source_finding"] and "no evidence for an effect on fracture" in entry["source_finding"]
    assert "+0.20" in entry["withheld_reason"] and "no bone-density projection" in entry["withheld_reason"]
    f = _finding(mr.analyze_mr(_frame(entry)), VITAMIN_D_BMD)
    assert f["status"] == "projection_withheld" and f["outcome_relative_risk"] is None
    html = page.build_mr_html(mr.analyze_mr(_frame(entry)))
    assert "Bone Mineral Density" in html and "no evidence for an effect on fracture" in html and "Source: Trajanoska 2018 (BMJ)" in html
    assert "SD BMD per 1 SD" not in html


# ── CRP and coronary disease: the source's instruments are CRP-gene variants and it found no effect ─────────────────────

CRP = ("Genetically predicted CRP (chronic inflammation)", "Coronary Artery Disease")


def test_crp_is_withheld_because_the_source_found_no_effect_with_variants_the_entry_does_not_use():
    entry = _entry(CRP)
    rec = mr.MR_SOURCES[CRP]
    assert rec["doi"] == "10.1136/bmj.d548" and rec["pmid"] == "21325005" and entry["reference"] == "CCGC 2011 (BMJ)"
    assert rec["result"]["estimate"] == 1.00 and (rec["result"]["ci_low"], rec["result"]["ci_high"]) == (0.90, 1.13)
    assert entry["projection"] == "withheld" and entry["mr_beta"] is None
    assert "1.00 (95% confidence interval 0.90 to 1.13)" in entry["source_finding"]
    # the reason's premise: none of the entry's variants is one of the four CRP-gene variants the source used (they are in IL6 and IL6R)
    assert {rsid for rsid, *_ in entry["exposure_snps"]} == {"rs1800795", "rs2228145"}
    assert {rsid for rsid, *_ in entry["exposure_snps"]}.isdisjoint(rec["instruments"])
    assert "IL6 and IL6R" in entry["withheld_reason"] and "CRP-gene variants" in entry["withheld_reason"]
    f = _finding(mr.analyze_mr(_frame(entry)), CRP)
    assert f["status"] == "projection_withheld" and f["outcome_relative_risk"] is None
    html = page.build_mr_html(mr.analyze_mr(_frame(entry)))
    assert "Source: CCGC 2011 (BMJ)" in html and "1.00 (95% confidence interval 0.90 to 1.13)" in html


# ── testosterone and prostate cancer: the source's exposure is free testosterone, the entry's score is built at the SHBG gene ───

TESTOSTERONE = ("Genetically predicted serum testosterone (men)", "Prostate Cancer Risk")
SHBG_T2D = ("Genetically predicted SHBG", "Type 2 Diabetes")


def test_testosterone_is_withheld_because_the_source_measures_free_testosterone_and_the_score_is_built_at_the_shbg_gene():
    entry = _entry(TESTOSTERONE)
    rec = mr.MR_SOURCES[TESTOSTERONE]
    assert rec["doi"] == "10.7554/eLife.58914" and rec["pmid"] == "33063668" and entry["reference"] == "Mohammadi-Shemirani 2020 (eLife)"
    assert rec["exposure_in_source"] == "free testosterone" and "free testosterone" in entry["source_finding"] and "161,268 men" in entry["source_finding"]
    assert entry["projection"] == "withheld" and entry["mr_beta"] is None and entry["applies_to"] == "male"
    # the reason's premise: the entry's score shares both variants of the SHBG entry (rs1799941, rs6259), so it is built at the SHBG gene
    shbg = {rsid for rsid, *_ in _entry(SHBG_T2D)["exposure_snps"]}
    assert shbg <= {rsid for rsid, *_ in entry["exposure_snps"]}
    assert "free testosterone" in entry["withheld_reason"] and "total testosterone" in entry["withheld_reason"] and "SHBG gene" in entry["withheld_reason"]


def test_testosterone_gets_no_projection_for_a_man_and_no_row_for_a_woman():
    entry = _entry(TESTOSTERONE)
    man = _finding(mr.analyze_mr(_frame(entry), sex="male"), TESTOSTERONE)
    assert man["status"] == "projection_withheld" and man["outcome_relative_risk"] is None
    woman = mr.analyze_mr(_frame(entry), sex="female")
    assert all((f["exposure"], f["outcome"]) != TESTOSTERONE for f in woman["findings"])
    assert [r for r in he._mr_findings(mr.analyze_mr(_frame(entry), sex="male")) if r["condition"] == "Prostate Cancer"] == []
    html = page.build_mr_html(mr.analyze_mr(_frame(entry), sex="male"))
    assert "Source: Mohammadi-Shemirani 2020 (eLife)" in html and "free testosterone" in html and "RR ≈" not in html.split('<div class="mr-withheld">')[1]


# ── iron and coronary disease: the source found higher iron status protective, within the normal range ────────────────────

IRON = ("Genetically predicted iron status (normal range)", "Coronary Artery Disease")


def _hfe_frame(c282y_dose: int, h63d_dose: int = 0) -> pd.DataFrame:
    """rs1800562 (C282Y, effect allele A) and rs1799945 (H63D, effect allele G) at the stated doses."""
    geno = {"rs1800562": "A" * c282y_dose + "G" * (2 - c282y_dose), "rs1799945": "G" * h63d_dose + "C" * (2 - h63d_dose)}
    return pd.DataFrame({"genotype": list(geno.values())}, index=pd.Index(list(geno), name="rsid"))


def test_iron_follows_the_source_protective_for_coronary_disease_and_not_the_overload_claim_it_replaced():
    entry = _entry(IRON)
    rec = mr.MR_SOURCES[IRON]
    assert rec["doi"] == "10.1161/ATVBAHA.117.309757" and rec["pmid"] == "28684612" and entry["reference"] == "Gill 2017 (Arterioscler Thromb Vasc Biol)"
    assert rec["result"] == {"estimate": 0.94, "ci_low": 0.88, "ci_high": 1.00, "scale": "odds ratio", "per": "1 SD higher iron status", "outcome": "coronary artery disease", "where": "abstract"}
    assert rec["pins_beta"] and entry["mr_beta"] == math.log(0.94) < 0
    assert entry["outcome"] == "Coronary Artery Disease" and "normal range" in entry["exposure"] and entry["mr_unit"] == "log-OR per 1 SD higher iron status"
    text = " ".join(str(entry[k]) for k in ("explanation", "source_finding", "exposure", "outcome"))
    for gone in ("Cardiovascular Mortality", "iron-overload", "overload causally", "optimize downward"):
        assert gone not in text
    assert "says nothing about iron overload" in entry["explanation"] and "its interval reaches 1.00" in entry["explanation"]


def test_more_iron_predicted_means_a_lower_projected_risk_and_less_means_a_higher_one():
    entry = _entry(IRON)
    high = _finding(mr.analyze_mr(_hfe_frame(1, 2)), IRON)             # one C282Y and two H63D: the iron score is above average
    low = _finding(mr.analyze_mr(_hfe_frame(0, 0)), IRON)
    assert high["status"] == low["status"] == "ok"
    assert high["exposure_shift_sd"] > 0 > low["exposure_shift_sd"]
    assert high["outcome_relative_risk"] < 1.0 and low["outcome_relative_risk"] >= 1.0
    assert high["outcome_shift_log_or"] == round(entry["mr_beta"] * high["exposure_shift_sd"], 3) or abs(high["outcome_shift_log_or"] - entry["mr_beta"] * high["exposure_shift_sd"]) < 6e-4


def test_two_copies_of_the_c282y_allele_get_no_iron_projection_and_the_page_says_why():
    homozygote = mr.analyze_mr(_hfe_frame(2, 0))
    f = _finding(homozygote, IRON)
    assert f["status"] == "projection_withheld" and f["outcome_relative_risk"] is None and isinstance(f["exposure_z"], float)
    assert "two copies of the HFE C282Y allele" in f["withheld_reason"] and "says nothing about iron overload" in f["withheld_reason"]
    assert f["personal_projection"] == {"kind": "none", "inability": f["withheld_reason"]}
    html = page.build_mr_html(homozygote)
    block = html.split('<div class="mr-withheld">')[1]
    assert "two copies of the HFE C282Y allele" in block and "odds ratio 0.94 per SD" in block and "Source: Gill 2017" in block
    het = _finding(mr.analyze_mr(_hfe_frame(1, 0)), IRON)               # one copy is within the range of the source's variation: computed
    assert het["status"] == "ok" and het["outcome_relative_risk"] is not None


def test_no_economic_row_is_built_for_iron_even_when_a_low_iron_score_raises_the_relative_risk():
    entry = _entry(IRON)
    f = _finding(mr.analyze_mr(_hfe_frame(0, 0)), IRON)
    assert entry["economic_row"] is False and f["economic_row"] is False
    forged = {**f, "outcome_relative_risk": 1.5}
    assert he._mr_findings({"findings": [forged]}) == []
    control = {**forged}
    control.pop("economic_row")
    (row,) = he._mr_findings({"findings": [control]})                   # the flag is what keeps it out: without it the same finding would book a row
    assert row["condition"] == "Coronary Artery Disease"


# ── SHBG and type 2 diabetes: the value is the one the source prints ─────────────────────────────────────────────────

def test_shbg_uses_the_printed_value_for_women_and_names_the_mens_and_the_variants_it_scores():
    entry = _entry(SHBG_T2D)
    rec = mr.MR_SOURCES[SHBG_T2D]
    assert rec["doi"] == "10.1056/NEJMoa0804381" and rec["pmid"] == "19657112" and entry["reference"] == "Ding 2009 (N Engl J Med)"
    assert rec["result"]["estimate"] == 0.28 and (rec["result"]["ci_low"], rec["result"]["ci_high"]) == (0.13, 0.58)
    assert rec["result_men"] == {"estimate": 0.29, "ci_low": 0.15, "ci_high": 0.58}
    assert entry["mr_beta"] == math.log(0.28) and round(entry["mr_beta"], 2) == -1.27           # it was -0.40, an odds ratio of 0.67 that the source does not print
    assert "0.29 (0.15 to 0.58) among men" in entry["explanation"] and "uses the women's estimate" in entry["explanation"]
    assert "hepatic insulin" not in entry["explanation"] and "free-hormone" not in entry["explanation"]          # a mechanism the abstract does not state
    # the entry scores rs6259 and rs1799941; the source's own variants are rs6259 and rs6257, and the text says so
    assert {rsid for rsid, *_ in entry["exposure_snps"]} == {"rs6259", "rs1799941"} and "rs6259 and rs1799941" in entry["explanation"]


def test_shbg_projection_is_the_printed_odds_ratio_per_sd_of_the_shift():
    entry = _entry(SHBG_T2D)
    one_sd = {}
    for rsid, ea, beta, _af in entry["exposure_snps"]:
        one_sd[rsid] = ea * 2 if beta > 0 else ("A" if ea != "A" else "G") * 2
    frame = pd.DataFrame({"genotype": list(one_sd.values())}, index=pd.Index(list(one_sd), name="rsid"))
    f = _finding(mr.analyze_mr(frame), SHBG_T2D)
    shift = sum(beta * (one_sd[rsid].count(ea) - 2.0 * af) for rsid, ea, beta, af in entry["exposure_snps"])
    assert f["exposure_shift_sd"] == round(shift, 3) and f["outcome_relative_risk"] == round(0.28 ** shift, 2)       # RR = 0.28 ** (shift in SD): the printed odds ratio per SD
    assert f["outcome_relative_risk"] < 1.0


# ── the citations, and the table's coverage ─────────────────────────────────────────────────────────────────────────

def test_the_two_wrong_journals_are_corrected_to_the_ones_pubmed_gives():
    ldl = ("Genetically predicted LDL cholesterol", "Coronary Artery Disease")
    assert _entry(ldl)["reference"] == "Ference 2012 (J Am Coll Cardiol)"                 # E-115: the study that prints the estimate with its interval; the 2017 consensus statement stays on the record as also read
    assert mr.MR_SOURCES[ldl]["also_read"]["citation"] == "Ference 2017 (Eur Heart J)"
    bmi_t2d = ("Genetically predicted BMI", "Type 2 Diabetes")
    assert _entry(bmi_t2d)["reference"] == "Dale 2017 (Circulation)"                      # E-115: the printed per-SD figure is Dale's; Holmes 2014 stays on the record as also read
    assert mr.MR_SOURCES[bmi_t2d]["also_read"]["citation"] == "Holmes 2014 (Am J Hum Genet)"
    wrong = ("Nature Reviews Cardiology", "PLoS Genetics")
    assert not any(w in e["reference"] for e in mr.MR_LIBRARY for w in wrong)
    assert mr.MR_SOURCES[ldl]["doi"] == "10.1016/j.jacc.2012.09.017" and mr.MR_SOURCES[ldl]["also_read"]["doi"] == "10.1093/eurheartj/ehx144"
    assert mr.MR_SOURCES[bmi_t2d]["also_read"]["doi"] == "10.1016/j.ajhg.2013.12.014"


def test_every_entry_has_one_source_record_and_a_record_that_is_not_checked_says_so():
    keys = [(e["exposure"], e["outcome"]) for e in mr.MR_LIBRARY]
    assert len(set(keys)) == len(keys) == len(mr.MR_SOURCES) and set(keys) == set(mr.MR_SOURCES)
    for key, rec in mr.MR_SOURCES.items():
        if rec["verified"]:
            assert rec["doi"] and rec["pmid"], key                  # checked against PubMed: the DOI and the PMID are on the record
        else:
            assert rec.get("note"), key                              # not checked: the record says what is open


ALCOHOL = ("Genetically predicted alcohol consumption (ADH1B-driven)", "Esophageal & Upper-GI Cancers")


LPA_CAD = ("Genetically predicted Lp(a)", "Coronary Artery Disease")


LDL_CAD = ("Genetically predicted LDL cholesterol", "Coronary Artery Disease")


def test_the_pairs_withheld_are_exactly_the_seven_whose_source_does_not_support_a_projection():
    withheld = {(e["exposure"], e["outcome"]) for e in mr.MR_LIBRARY if e.get("projection") == "withheld"}
    assert withheld == {COFFEE, VITAMIN_D_BMD, CRP, TESTOSTERONE, ALCOHOL, LPA_CAD, LDL_CAD}
    projected = [e for e in mr.MR_LIBRARY if (e["exposure"], e["outcome"]) not in withheld]
    assert len(projected) == 5 and all(isinstance(e["mr_beta"], float) for e in projected)
