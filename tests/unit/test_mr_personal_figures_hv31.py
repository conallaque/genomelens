# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The person's own figure for every Mendelian-randomization entry, labeled, beside the source's result (inventory HV-31, 32, 49, 50, 59, 63).

The project's ruling of 2026-11-29 ("fix ALL hidden values that are calculated"; then "visible but marked ... the whole point of the calculations was to show it"):
a withheld entry shows the person's place on its score and the figure the source's own result gives them, each with a provenance label and its basis in small text, or the
plain reason there is none. NONE of it is a relative risk the program stands behind: `outcome_relative_risk` stays None, the status stays `projection_withheld`, and no finding row,
ranking or total moves. The ALDH2 entry's known sign error (it scored the alleles that lower drinking and projected a lower risk for a carrier) is corrected first: the person's figure
is a lookup of their own genotype in the source's genotype-specific table.
"""
from __future__ import annotations

import html as _html
import re
from math import exp, log

import pandas as pd
import pytest

from core import provenance_labels as pl
from econ.totals import health_economics as he
from report.pages import polygenic as page
from risk import mendelian_randomization as mr

_OTHER = {"A": "G", "C": "T", "G": "A", "T": "C"}
LDL = ("Genetically predicted LDL cholesterol", "Coronary Artery Disease")
LPA = ("Genetically predicted Lp(a)", "Coronary Artery Disease")
ALCOHOL = ("Genetically predicted alcohol consumption (ADH1B-driven)", "Esophageal & Upper-GI Cancers")
CRP = ("Genetically predicted CRP (chronic inflammation)", "Coronary Artery Disease")
BMI_T2D = ("Genetically predicted BMI", "Type 2 Diabetes")
VITD_MS = ("Genetically predicted 25-OH Vitamin D", "Multiple Sclerosis")


def _frame(doses: dict[str, int]) -> pd.DataFrame:
    rows = []
    for entry in mr.MR_LIBRARY:
        for rsid, effect, _beta, _af in entry["exposure_snps"]:
            d = doses.get(rsid, 0)
            rows.append((rsid, "1", 1000 + len(rows), effect * d + _OTHER[effect] * (2 - d)))
    return pd.DataFrame(rows, columns=["rsid", "chromosome", "position", "genotype"]).drop_duplicates("rsid").set_index("rsid", drop=False)


def _find(result: dict, key: tuple[str, str]) -> dict:
    return next(f for f in result["findings"] if (f["exposure"], f["outcome"]) == key)


def _text(h: str) -> str:
    return _html.unescape(re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", h)))


DOSES = {"rs646776": 2, "rs693": 1, "rs671": 1, "rs1800795": 2, "rs10455872": 1, "rs9939609": 2}


@pytest.fixture(scope="module")
def result():
    return mr.analyze_mr(_frame(DOSES))


# ── ALDH2: the sign error corrected first, then shown with its label ───────────────────────────────────────────────────────────────

@pytest.mark.parametrize("dose,genotype,rr,lo,hi", [(0, "*1/*1", 1.00, None, None), (1, "*1/*2", 3.19, 1.86, 5.47), (2, "*2/*2", 0.36, 0.16, 0.80)])
def test_the_alcohol_entry_gives_the_persons_own_genotype_odds_ratio_from_the_sources_table(dose, genotype, rr, lo, hi):
    f = _find(mr.analyze_mr(_frame({"rs671": dose})), ALCOHOL)
    pp = f["personal_projection"]
    assert f["status"] == mr.STATUS_WITHHELD and f["outcome_relative_risk"] is None, "the per-SD projection that E-116 withheld stays withheld"
    assert pp["kind"] == "genotype" and pp["label"] == pl.PUBLISHED and pp["genotype"] == genotype
    assert (pp["rr"], pp["rr_low"], pp["rr_high"]) == (rr, lo, hi)
    assert "Lewis and Davey Smith 2005" in pp["basis"] and "PMID 16103445" in pp["basis"]


def test_a_carrier_of_the_allele_that_lowers_drinking_is_at_higher_risk_not_lower():
    """The sign error E-116 found: the entry scored the alleles that LOWER drinking and so projected a lower risk for a heterozygous carrier."""
    f = _find(mr.analyze_mr(_frame({"rs671": 1})), ALCOHOL)
    assert f["exposure_shift_sd"] < 0, "the score tracks predicted DRINKING, which ALDH2*2 lowers"
    assert f["personal_projection"]["rr"] > 1.0, "the figure shown is the source's: acetaldehyde, not intake, carries the effect"


def test_an_unreadable_aldh2_genotype_is_said_not_guessed():
    frame = _frame({}).drop(index="rs671")
    pp = _find(mr.analyze_mr(frame), ALCOHOL)["personal_projection"]
    assert pp["kind"] == "none" and "rs671" in pp["inability"] and "could not be read" in pp["inability"]


# ── CRP: the IL6/IL6R score's figure beside the source's risk ratio 1.00 ───────────────────────────────────────────────────────────

def test_crp_shows_the_persons_scaled_figure_beside_the_sources_null_result(result):
    f = _find(result, CRP)
    pp = f["personal_projection"]
    assert f["status"] == mr.STATUS_WITHHELD and f["outcome_relative_risk"] is None
    s = f["exposure_shift_sd"]
    assert pp["kind"] == "scaled" and pp["label"] == pl.CALCULATED_FROM_PUBLISHED
    assert pp["rr"] == 1.0
    assert (pp["rr_low"], pp["rr_high"]) == (round(min(exp(log(0.90) * s), exp(log(1.13) * s)), 2), round(max(exp(log(0.90) * s), exp(log(1.13) * s)), 2))
    assert "CCGC 2011" in pp["basis"] and "IL6 and IL6R" in pp["basis"] and "not the source's own instrument" in pp["basis"]


# ── LDL: derived by one stated step, with the assumption named ─────────────────────────────────────────────────────────────────────

def test_ldl_is_derived_from_the_printed_per_mmol_l_estimate_by_the_named_assumption(result):
    f = _find(result, LDL)
    pp = f["personal_projection"]
    assert f["outcome_relative_risk"] is None and pp["kind"] == "derived" and pp["label"] == pl.DERIVED_FROM_PUBLISHED
    s = f["exposure_shift_sd"] * mr.ASSUMED_EXPOSURE_SD[LDL]["sd"]
    assert pp["rr"] == round(exp(-log(1 - 0.545) * s), 2)
    lo, hi = (round(exp(-log(1 - c / 100) * s), 2) for c in (59.5, 48.8))
    assert (pp["rr_low"], pp["rr_high"]) == (min(lo, hi), max(lo, hi))
    assert "population standard deviation of LDL cholesterol, 32 mg/dL (0.83 mmol/L; a rough value the program holds, not a cited one)" in pp["basis"]   # D-A-510
    assert "Ference 2012" in pp["basis"] and "PMID 23083789" in pp["basis"]


def test_entries_with_no_possible_conversion_say_why_instead_of_a_number(result):
    for key in (("Genetically predicted 25-OH Vitamin D", "Bone Mineral Density"),      # Lp(a) has a derived figure since D-A-510 ("Genetically predicted serum testosterone (men)", "Prostate Cancer Risk"),
                ("Genetically predicted coffee consumption", "Coronary Artery Disease")):
        pp = _find(result, key)["personal_projection"]
        assert pp == {"kind": "none", "inability": mr.NO_PROJECTION_POSSIBLE[key]}, key
        assert pp["inability"].endswith(".")


# ── every withheld entry keeps the person's score; nothing becomes a relative risk or an economic row ─────────────────────────────────

def test_every_withheld_entry_keeps_the_persons_score_and_no_relative_risk(result):
    withheld = [f for f in result["findings"] if f["status"] == mr.STATUS_WITHHELD]
    assert len(withheld) >= 6, "anti-vacuity: the library's withheld entries reach the producer"
    for f in withheld:
        assert isinstance(f["exposure_z"], float) and isinstance(f["exposure_shift_sd"], float) and f["personal_projection"] is not None, f["exposure"]
        assert f["outcome_relative_risk"] is None and f["outcome_shift_log_or"] is None, f["exposure"]


def test_nothing_in_the_new_figures_reaches_an_economic_row(result):
    rows = he._mr_findings(result)
    assert all(r["phenotype"] not in {"Genetically predicted Lp(a)", "Genetically predicted LDL cholesterol", "Genetically predicted CRP (chronic inflammation)"} for r in rows)
    ok_exposures = {f["exposure"] for f in result["findings"] if f["status"] == "ok"}
    assert {r["phenotype"] for r in rows} <= ok_exposures


# ── the source's printed interval, carried to the person's shift ───────────────────────────────────────────────────────────────────

def test_a_computed_entry_carries_the_sources_interval_scaled_to_the_shift(result):
    f = _find(result, BMI_T2D)
    s = f["exposure_shift_sd"]
    lo, hi = sorted((exp(log(1.41) * s), exp(log(2.78) * s)))
    assert f["outcome_relative_risk_interval"] == (round(lo, 2), round(hi, 2))
    assert f["outcome_relative_risk_interval"][0] <= f["outcome_relative_risk"] <= f["outcome_relative_risk_interval"][1]


def test_an_interval_printed_per_sd_lower_is_inverted_to_the_entrys_per_sd_higher_direction(result):
    f = _find(result, VITD_MS)          # the source prints 2.0 (1.7 to 2.5) per SD LOWER; the entry states -log(2.0) per SD higher
    s = f["exposure_shift_sd"]
    lo, hi = sorted((exp(log(1 / 2.5) * s), exp(log(1 / 1.7) * s)))
    assert f["outcome_relative_risk_interval"] == (round(lo, 2), round(hi, 2))


# ── the page: labels, basis in small text, no hover, nothing behind a fold ─────────────────────────────────────────────────────────

def test_the_page_shows_each_figure_with_its_label_and_basis(result):
    html = page.build_mr_html(result)
    t = _text(html)
    assert "Your place on this entry's genetic score" in t and t.count(pl.CALCULATED_FROM_PUBLISHED) >= 7
    assert "For you: your rs671 genotype is *1/*2: odds ratio 3.19 (1.86 to 5.47)" in t and pl.PUBLISHED in t
    assert "The source's result scaled to you (not a projection): RR ≈ 1.00" in t and "(0.98 to 1.02)" in t
    assert "The source's result scaled to you (not a projection): RR ≈ 1.09" in t and pl.DERIVED_FROM_PUBLISHED in t
    assert "odds ratio 0.942 per 10 mg/dL lower Lp(a)" in t        # D-A-510: a derived figure from the SD the profile holds
    assert "the source's own 95% interval carried to your predicted shift; not a personal prediction interval" in t
    assert "title=" not in html and "<details" not in html
    assert html.count('class="prov-label"') >= 12 and 'data-prov="published"' in html and 'data-prov="derived"' in html and 'data-prov="computed"' in html
    assert "not as a relative risk the program stands behind; it feeds no finding or total" in t


def test_the_stated_relative_risks_of_computed_entries_are_unchanged_in_place(result):
    html = page.build_mr_html(result)
    for f in result["findings"]:
        if f["status"] == "ok":
            assert f'RR ≈ {f["outcome_relative_risk"]}' in html, f["exposure"]


def test_an_entry_missing_some_variants_is_scored_from_the_rest_and_one_missing_all_of_them_says_so():
    result = mr.analyze_mr(_frame({"rs671": 2}).drop(index=["rs1229984"]))      # the ADH1B variant is missing, rs671 is readable: the score comes from the one that is
    assert _find(result, ALCOHOL)["status"] == mr.STATUS_WITHHELD and _find(result, ALCOHOL)["n_used"] == 1
    none_readable = _find(mr.analyze_mr(_frame({"rs671": 2}).drop(index=["rs1229984", "rs671"])), ALCOHOL)
    assert none_readable["status"] == "insufficient_data" and none_readable["personal_projection"]["kind"] == "none"
    assert "could not be read" in none_readable["personal_projection"]["inability"]
