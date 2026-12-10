# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E-113 (2026-11-27, Lane A): the Mendelian randomization projection multiplies the published effect per SD of the EXPOSURE by the shift in the exposure the person's alleles predict, not by their z on the genetic score.

THE DEFECT. `analyze_mr` computed `outcome_log_or = mr_beta x z`, where `z` is the person's place on the genetic score in SD of the SCORE (`(score - expected) / SD of the score`), and `mr_beta` is the published
causal effect per SD of the EXPOSURE ("log-OR per 1 SD higher BMI"). A handful of variants explain a few percent of an exposure's variance, so one SD of the score is only 0.05 to 0.22 SD of the exposure for the
library's instruments, and every projection was overstated 4 to 19 times in the exponent: the most extreme three-variant BMI genotype gave a relative risk of 14.56 for type 2 diabetes where the literature's own
effect implies 1.33; the median genome carried 2.08, the report page printed "RR = 2.1" and the narrative "BMI to type 2 diabetes: RR about 14.56". The weights are the alleles' effects in SD of the exposure, so the
person's predicted shift in the exposure is `sum(weight x (dose - 2 x frequency))`, and that is what the published per-SD effect multiplies. SYNTHETIC genotypes only.
"""
from __future__ import annotations

import math

import pandas as pd
import pytest

from report.pages import polygenic as page
from risk import mendelian_randomization as mr


def _frame(doses: dict[str, str]) -> pd.DataFrame:
    return pd.DataFrame({"genotype": list(doses.values())}, index=pd.Index(list(doses), name="rsid"))


def _genotypes(entry: dict, high: bool) -> dict[str, str]:
    """Every instrument at its most extreme dose: two copies of each effect allele when `high` (a positive weight raises the exposure), none when not."""
    out = {}
    for rsid, ea, beta, _af in entry["exposure_snps"]:
        other = "A" if ea != "A" else "G"
        carries = (beta > 0) == high
        out[rsid] = ea * 2 if carries else other * 2
    for rule in entry.get("scope_excludes", ()):                    # a genotype the source's analysis does not cover is withheld (E-114): the extreme is the most the source covers
        if out[rule["rsid"]].count(rule["allele"]) >= rule["dose"]:
            out[rule["rsid"]] = rule["allele"] * (rule["dose"] - 1) + ("A" if rule["allele"] != "A" else "G") * (2 - (rule["dose"] - 1))
    return out


def _finding(entry: dict, genotypes: dict[str, str]) -> dict:
    res = mr.analyze_mr(_frame(genotypes))
    return next(f for f in res["findings"] if f["exposure"] == entry["exposure"] and f["outcome"] == entry["outcome"])


def _expected_shift(entry: dict, genotypes: dict[str, str]) -> float:
    return sum(beta * (genotypes[rsid].count(ea) - 2.0 * af) for rsid, ea, beta, af in entry["exposure_snps"])


BMI_T2D = next(e for e in mr.MR_LIBRARY if e["exposure"].endswith("BMI") and e["outcome"].startswith("Type 2"))
PROJECTED = [e for e in mr.MR_LIBRARY if e.get("projection") != "withheld"]                # a withheld entry has no beta and no projection (E-114)


def test_the_projection_is_the_published_effect_times_the_shift_in_the_exposure():
    """Independent arithmetic: the expected shift from the weights and frequencies, the log odds ratio, the relative risk."""
    for entry in PROJECTED:
        for high in (True, False):
            geno = _genotypes(entry, high)
            f = _finding(entry, geno)
            shift = _expected_shift(entry, geno)
            assert f["exposure_shift_sd"] == pytest.approx(shift, abs=6e-4), (entry["exposure"], entry["outcome"], high)
            assert f["outcome_shift_log_or"] == pytest.approx(entry["mr_beta"] * shift, abs=6e-4)
            assert f["outcome_relative_risk"] == pytest.approx(math.exp(entry["mr_beta"] * shift), abs=6e-3)


def test_the_most_extreme_bmi_genotype_no_longer_projects_a_14_fold_diabetes_risk():
    f = _finding(BMI_T2D, _genotypes(BMI_T2D, True))
    assert f["exposure_z"] == pytest.approx(3.15, abs=0.01) and f["exposure_percentile"] > 99.8        # the person's rank on the score is unchanged
    assert f["exposure_shift_sd"] == pytest.approx(0.338, abs=0.002)                                   # but the exposure itself moves a third of an SD, not three
    assert f["outcome_relative_risk"] == pytest.approx(1.26, abs=0.01) and f["outcome_relative_risk"] < 14.56 / 10        # 1.98 ** 0.338 (E-115: the printed per-SD odds ratio of Dale 2017)


def test_no_projection_can_exceed_what_the_published_effect_allows_for_the_alleles_the_instrument_holds():
    """The bound the old formula broke by up to ten times: |log RR| <= |mr_beta| x sum(2 x |weight|), the shift of a person carrying every allele against one carrying none."""
    for entry in PROJECTED:
        bound = abs(entry["mr_beta"]) * sum(2.0 * abs(beta) for _r, _a, beta, _f in entry["exposure_snps"])
        for high in (True, False):
            f = _finding(entry, _genotypes(entry, high))
            assert abs(f["outcome_shift_log_or"]) <= bound + 6e-4, (entry["exposure"], entry["outcome"], f["outcome_shift_log_or"], bound)


def test_more_effect_alleles_means_a_higher_projection_for_a_harmful_exposure():
    entry = BMI_T2D
    none = _finding(entry, _genotypes(entry, False))["outcome_relative_risk"]
    some = _finding(entry, {**_genotypes(entry, False), entry["exposure_snps"][0][0]: entry["exposure_snps"][0][1] * 2})["outcome_relative_risk"]
    every = _finding(entry, _genotypes(entry, True))["outcome_relative_risk"]
    assert none < some < every


def test_the_score_z_and_the_percentile_are_what_they_were_and_the_old_two_value_scorer_still_answers():
    """`exposure_z` and `exposure_percentile` rank the person on the score (unchanged); `_score_exposure` keeps its two-value answer for the callers that unpack it."""
    geno = _genotypes(BMI_T2D, True)
    z, n_used = mr._score_exposure(_frame(geno), BMI_T2D["exposure_snps"])
    z3, n3, shift = mr._score_exposure_detail(_frame(geno), BMI_T2D["exposure_snps"])
    assert (z, n_used) == (z3, n3) and shift == pytest.approx(_expected_shift(BMI_T2D, geno))
    assert z == pytest.approx(shift / math.sqrt(sum(b * b * 2 * af * (1 - af) for _r, _e, b, af in BMI_T2D["exposure_snps"])))
    assert mr._score_exposure(_frame({}), BMI_T2D["exposure_snps"]) == (None, 0)
    assert mr._score_exposure_detail(_frame({}), BMI_T2D["exposure_snps"]) == (None, 0, None)


def test_a_genome_with_no_instrument_has_no_shift_either():
    res = mr.analyze_mr(_frame({"rs1": "AA"}))
    assert all(f["status"] == "insufficient_data" and f["exposure_shift_sd"] is None and f["outcome_relative_risk"] is None for f in res["findings"])


def test_the_report_page_shows_the_shift_beside_the_place_on_the_score():
    html = page.build_mr_html(mr.analyze_mr(_frame(_genotypes(BMI_T2D, True))))
    assert "Predicted shift in the exposure itself" in html and "+0.34</strong> SD" in html
    assert "SD of the score" in html and "Your exposure PRS" not in html
    old = mr.analyze_mr(_frame(_genotypes(BMI_T2D, True)))
    for f in old["findings"]:
        f.pop("exposure_shift_sd", None)                                                                  # a result saved before E-113 has no shift: the page must still build
    assert "Predicted shift in the exposure itself" not in page.build_mr_html(old)


def test_the_most_extreme_genotypes_of_the_whole_library_stay_in_a_believable_range():
    """The library's worst case before the fix was 15.02 (Lp(a) to coronary disease) and 14.56 (BMI to type 2 diabetes): no instrument of 1 to 4 variants can move a risk like that. The largest now is 2.22
    (a person carrying every LDL-lowering or alcohol-reducing allele at two copies, an extreme genotype)."""
    worst = 0.0
    for entry in PROJECTED:
        for high in (True, False):
            rr = _finding(entry, _genotypes(entry, high))["outcome_relative_risk"]
            worst = max(worst, rr, 1 / rr)
    assert worst < 2.5, worst
