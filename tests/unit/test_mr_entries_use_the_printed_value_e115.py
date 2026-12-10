# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E-115 (2026-11-28, the coordinator's ruling): a Mendelian-randomization entry uses its source's printed value only when that is the estimand the entry states, and is withheld, with the reason shown, when the
source needs a conversion it does not give.

Vitamin D and multiple sclerosis carried -0.50 per SD higher vitamin D, outside the interval its source prints (a 2.0-fold increase in the odds per SD of log-transformed 25-hydroxyvitamin D LOWER, 1.7 to 2.5), so it now
carries the inverse of the printed odds ratio, -log(2.0). BMI and coronary disease carried 0.40 (odds ratio 1.49) where Dale 2017 prints 1.36 (1.22 to 1.52) per SD of BMI, and BMI and type 2 diabetes carried 0.85 from a
conversion of Holmes 2014's per-kg/m2 figure that neither paper states, where Dale 2017 prints 1.98 (1.41 to 2.78) per SD: both now carry the log of the printed figure. Lp(a) and coronary disease carried 0.30 per SD
where Burgess 2018 prints its estimate per 10 mg/dL and gives no standard deviation, so the entry is withheld and shows the source's own result. LDL cholesterol and coronary disease carried 0.50 per SD, cited to a
consensus statement that prints its estimate per mmol/L and no per-SD figure, so it is withheld too and shows the printed result of Ference 2012 (a 54.5% lower risk of coronary heart disease per mmol/L lower, 48.8% to
59.5%). Every printed result says where it is printed (the project's rule of 2026-11-28). SYNTHETIC genotypes only."""
from __future__ import annotations

import math

import pandas as pd
import pytest

from report.pages import polygenic as page
from risk import mendelian_randomization as mr

VIT_D_MS = ("Genetically predicted 25-OH Vitamin D", "Multiple Sclerosis")
BMI_CAD = ("Genetically predicted BMI", "Coronary Artery Disease")
BMI_T2D = ("Genetically predicted BMI", "Type 2 Diabetes")
LPA_CAD = ("Genetically predicted Lp(a)", "Coronary Artery Disease")
LDL_CAD = ("Genetically predicted LDL cholesterol", "Coronary Artery Disease")
PRINTED = {                                   # key -> (printed estimate, 95% limits, odds ratio per SD LOWER?)  [PubMed abstracts, read 2026-11-28]
    VIT_D_MS: (2.0, (1.7, 2.5), True),
    BMI_CAD: (1.36, (1.22, 1.52), False),
    BMI_T2D: (1.98, (1.41, 2.78), False),
}


def _entry(key: tuple[str, str]) -> dict:
    return next(e for e in mr.MR_LIBRARY if (e["exposure"], e["outcome"]) == key)


def _frame(entry: dict, doses: dict[str, int] | None = None, dose: int = 2) -> pd.DataFrame:
    rows = {}
    for rsid, ea, _b, _f in entry["exposure_snps"]:
        d = (doses or {}).get(rsid, dose)
        rows[rsid] = ea * d + ("A" if ea != "A" else "G") * (2 - d)
    return pd.DataFrame({"genotype": list(rows.values())}, index=pd.Index(list(rows), name="rsid"))


def _finding(key: tuple[str, str], frame: pd.DataFrame) -> dict:
    return next(f for f in mr.analyze_mr(frame)["findings"] if (f["exposure"], f["outcome"]) == key)


@pytest.mark.parametrize("key", list(PRINTED))
def test_the_beta_is_the_log_of_the_printed_value_and_lies_inside_the_printed_interval(key):
    estimate, (low, high), lower = PRINTED[key]
    beta = _entry(key)["mr_beta"]
    sign = -1.0 if lower else 1.0
    assert beta == pytest.approx(sign * math.log(estimate), abs=1e-12)
    lo, hi = sorted((sign * math.log(low), sign * math.log(high)))
    assert lo <= beta <= hi
    rec = mr.MR_SOURCES[key]
    assert rec["pins_beta"] is True and rec["result"]["estimate"] == estimate and (rec["result"]["ci_low"], rec["result"]["ci_high"]) == (low, high)
    assert rec["result"]["where"].startswith("abstract")
    assert (rec.get("per_direction") == "lower") is lower


def test_the_printed_odds_per_sd_lower_is_the_same_estimand_per_sd_higher_inverted():
    """Mokry 2015 prints 2.0 per SD of log-transformed 25OHD LOWER; the entry is per SD higher, so one SD lower gives back exactly 2.0 and one SD higher 0.50."""
    beta = _entry(VIT_D_MS)["mr_beta"]
    assert math.exp(-beta) == pytest.approx(2.0) and math.exp(beta) == pytest.approx(0.5)
    assert "per SD lower" in _entry(VIT_D_MS)["explanation"] and "0.50 per SD higher" in _entry(VIT_D_MS)["explanation"]


@pytest.mark.parametrize("key", list(PRINTED))
def test_a_projection_is_the_printed_odds_ratio_raised_to_the_shift_in_the_exposure(key):
    estimate, _limits, lower = PRINTED[key]
    entry = _entry(key)
    f = _finding(key, _frame(entry))
    shift = sum(beta * (2 - 2.0 * af) for _r, _a, beta, af in entry["exposure_snps"])
    assert f["exposure_shift_sd"] == round(shift, 3)
    assert f["outcome_relative_risk"] == round(estimate ** (-shift if lower else shift), 2)


def test_the_two_bmi_entries_and_the_vitamin_d_entry_say_only_what_their_abstract_says():
    for key in PRINTED:
        text = _entry(key)["explanation"]
        for old_claim in ("2.3-fold", "~1.5", "other autoimmune", "independent of", "strong evidence", "beyond mere"):
            assert old_claim not in text, (key, old_claim)
    for key in (BMI_CAD, BMI_T2D):
        assert "97 variants" in _entry(key)["explanation"] and "4.6 kg/m²" in _entry(key)["explanation"]


def test_the_diabetes_entry_cites_dale_and_keeps_holmes_on_the_record_as_also_read():
    entry, rec = _entry(BMI_T2D), mr.MR_SOURCES[BMI_T2D]
    assert entry["reference"] == rec["citation"] == "Dale 2017 (Circulation)" and entry["pmid"] == rec["pmid"] == "28500271"
    assert rec["also_read"] == {"citation": "Holmes 2014 (Am J Hum Genet)", "doi": "10.1016/j.ajhg.2013.12.014", "pmid": "24462370"}


def test_lp_a_is_withheld_with_the_sources_own_result_and_the_reason():
    entry, rec = _entry(LPA_CAD), mr.MR_SOURCES[LPA_CAD]
    assert entry["projection"] == "withheld" and entry["mr_beta"] is None and entry["mr_unit"] is None
    assert rec["result"] == {"estimate": 0.942, "ci_low": 0.933, "ci_high": 0.951, "scale": "odds ratio", "per": "10 mg/dL lower genetically predicted Lp(a)",
                             "outcome": "coronary heart disease", "where": "abstract (Results)"}
    assert "0.942" in entry["source_finding"] and "0.933 to 0.951" in entry["source_finding"] and "10-mg/dL" in entry["source_finding"]
    assert "per 10 mg/dL" in entry["withheld_reason"] and "no standard deviation" in entry["withheld_reason"] and "no relative risk" in entry["withheld_reason"]
    f = _finding(LPA_CAD, _frame(entry))
    assert f["status"] == mr.STATUS_WITHHELD and f["outcome_relative_risk"] is None and f["withheld_reason"] == entry["withheld_reason"]
    for old_claim in ("residual cardiovascular", "late-stage", "siRNA", "0.30"):
        assert old_claim not in str(entry), old_claim


def test_ldl_is_withheld_with_the_printed_result_per_mmol_l_and_the_reason():
    """The entry carried 0.50 per SD, cited to a consensus statement whose full text prints the estimate per mmol/L (54% over 40 years of exposure, the note of its Table 2) and no standard deviation.
    Ference 2012 prints that estimate with its interval in its abstract, also per mmol/L, so a per-SD value would be derived: the entry is withheld and shows the printed result."""
    entry, rec = _entry(LDL_CAD), mr.MR_SOURCES[LDL_CAD]
    assert entry["projection"] == "withheld" and entry["mr_beta"] is None and entry["mr_unit"] is None
    assert entry["reference"] == rec["citation"] == "Ference 2012 (J Am Coll Cardiol)"
    assert entry["pmid"] == rec["pmid"] == "23083789" and entry["doi"] == rec["doi"] == "10.1016/j.jacc.2012.09.017"
    assert rec["result"] == {"estimate": 54.5, "ci_low": 48.8, "ci_high": 59.5, "scale": "percent reduction in risk", "per": "1 mmol/L (38.7 mg/dL) lower LDL cholesterol",
                             "outcome": "coronary heart disease", "where": "abstract (Results)"}
    assert rec["also_read"] == {"citation": "Ference 2017 (Eur Heart J)", "doi": "10.1093/eurheartj/ehx144", "pmid": "28444290"}
    for needle in ("54.5%", "48.8% to 59.5%", "312,321 participants", "each mmol/L (38.7 mg/dL) lower LDL cholesterol"):
        assert needle in entry["source_finding"], needle
    assert entry["explanation"] == entry["source_finding"]
    assert "per mmol/L" in entry["withheld_reason"] and "not per standard deviation" in entry["withheld_reason"] and "no relative risk" in entry["withheld_reason"]
    f = _finding(LDL_CAD, _frame(entry))
    assert f["status"] == mr.STATUS_WITHHELD and f["outcome_relative_risk"] is None and isinstance(f["exposure_shift_sd"], float) and f["withheld_reason"] == entry["withheld_reason"]
    # the person's own figure is DERIVED from the printed per-mmol/L estimate by one stated step and an assumption it names (inventory HV-31); it is not a relative risk of the program's
    pp = f["personal_projection"]
    assert pp["kind"] == "derived" and pp["label"] == "Derived from published" and "population standard deviation of LDL cholesterol" in pp["basis"]   # D-A-510
    for old_claim in ("strongest piece", "foundation of", "lifelong-LDL-lowering"):
        assert old_claim not in " ".join(str(entry[k]) for k in ("explanation", "source_finding", "withheld_reason")), old_claim


def test_the_page_prints_each_changed_entry_with_its_citation_and_pmid():
    for key, citation in ((BMI_T2D, "Dale 2017 (Circulation) (PMID 28500271)"), (BMI_CAD, "Dale 2017 (Circulation) (PMID 28500271)"), (VIT_D_MS, "Mokry 2015 (PLoS Medicine) (PMID 26305103)")):
        html = page.build_mr_html(mr.analyze_mr(_frame(_entry(key))))
        assert f"Source: {citation} · MR β = " in html, key
    html = page.build_mr_html(mr.analyze_mr(_frame(_entry(LPA_CAD))))
    block = html.split('<div class="mr-withheld">')[1]
    assert "odds ratio 0.942" in block and "gives no standard deviation" in block and "Source: Burgess 2018 (JAMA Cardiology) (PMID 29926099)" in block
    assert "RR ≈" not in block.split("</div>")[0]
    block = page.build_mr_html(mr.analyze_mr(_frame(_entry(LDL_CAD)))).split('<div class="mr-withheld">')[1]
    assert "54.5% reduction" in block and "48.8% to 59.5%" in block and "not per standard deviation" in block and "Source: Ference 2012 (J Am Coll Cardiol) (PMID 23083789)" in block
    assert "RR ≈" not in block.split("</div>")[0]


def test_every_printed_result_in_the_table_says_where_it_is_printed():
    located = [k for k, rec in mr.MR_SOURCES.items() if rec.get("result")]
    assert len(located) == 10 and all(mr.MR_SOURCES[k]["result"].get("where") for k in located)
