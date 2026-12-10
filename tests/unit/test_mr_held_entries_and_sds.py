# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""D-A-509 and D-A-510: the Mendelian-randomization held entries say what their figure is, use the SDs the program holds, and the
estimate for the person's sex.

D-A-509: a held entry printed "Projection for you: RR ≈ ..." under "No projection given" and above "Why there is no projection ... no
relative risk". The figure stays (the project's rule); it is named as the source's result scaled to the person, not a projection.
D-A-510: the Lp(a) entry said "the program holds none" and the LDL entry "no cited standard deviation is recorded" while the biomarker
profile holds an SD for both (risk/phewas.py, rough population values); SHBG to type 2 diabetes used the women's estimate for a man
although the source prints the men's.
"""
from __future__ import annotations

import html as _html
import re
from math import exp, log

import pandas as pd

from report.pages import polygenic as page
from risk import mendelian_randomization as mr
from risk import phewas

_OTHER = {"A": "G", "C": "T", "G": "A", "T": "C"}
LDL = ("Genetically predicted LDL cholesterol", "Coronary Artery Disease")
LPA = ("Genetically predicted Lp(a)", "Coronary Artery Disease")
SHBG = ("Genetically predicted SHBG", "Type 2 Diabetes")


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


DOSES = {"rs646776": 2, "rs693": 1, "rs10455872": 1, "rs1799941": 2, "rs6259": 1}


def test_no_held_block_calls_its_figure_a_projection():
    html = page.build_mr_html(mr.analyze_mr(_frame(DOSES)))
    held = html.split('class="mr-withheld"', 1)[1]
    t = _text(held)
    assert "Projection for you" not in t and "No projection given" not in t
    assert "The source's result scaled to you (not a projection)" in t
    assert "Not projected by the program" in t and "Why the program does not project it:" in t


def test_the_ldl_figure_uses_the_sd_the_biomarker_profile_holds():
    f = _find(mr.analyze_mr(_frame(DOSES)), LDL)
    pp = f["personal_projection"]
    sd = phewas.PHEWAS_TRAITS["LDL cholesterol"]["sd"]
    assert pp["kind"] == "derived" and f"{sd:g} mg/dL" in pp["basis"] and "no cited standard deviation" not in pp["basis"]
    assert pp["shift_in_unit"] == round(f["exposure_shift_sd"] * sd / mr.MG_DL_PER_MMOL_L_LDL, 3)


def test_the_lpa_entry_gives_a_labeled_figure_from_the_sd_the_program_holds():
    f = _find(mr.analyze_mr(_frame(DOSES)), LPA)
    pp = f["personal_projection"]
    assert pp["kind"] == "derived", pp
    sd_mg = phewas.PHEWAS_TRAITS["Lipoprotein(a)"]["sd"] / mr.LPA_NMOL_PER_MG
    want = exp(-log(0.942) / 10.0 * f["exposure_shift_sd"] * sd_mg)
    assert pp["rr"] == round(want, 2) and "nmol/L" in pp["basis"] and "assum" in pp["basis"]
    assert "33115266" in pp["basis"] and "19.6 nmol/L" in pp["basis"] and "skewed" in pp["basis"]   # M-20: the published distribution is cited
    assert f["status"] == mr.STATUS_WITHHELD and f["outcome_relative_risk"] is None, "still no relative risk the program stands behind"
    assert "the program holds none" not in str(mr.NO_PROJECTION_POSSIBLE.get(LPA, ""))


def test_shbg_uses_the_estimate_for_the_persons_sex():
    men = _find(mr.analyze_mr(_frame(DOSES), sex="male"), SHBG)
    women = _find(mr.analyze_mr(_frame(DOSES), sex="female"), SHBG)
    assert abs(men["mr_beta"] - log(0.29)) < 1e-9 and abs(women["mr_beta"] - log(0.28)) < 1e-9
    assert "men's estimate" in men["explanation"] and "women's estimate" in women["explanation"]
    assert men["outcome_relative_risk_interval"] == tuple(sorted((round(exp(log(0.15) * men["exposure_shift_sd"]), 2),
                                                                  round(exp(log(0.58) * men["exposure_shift_sd"]), 2))))


def test_the_coffee_entry_names_the_unit_the_full_text_gives_and_still_projects_nothing():
    coffee = ("Genetically predicted coffee consumption", "Coronary Artery Disease")
    why = mr.NO_PROJECTION_POSSIBLE[coffee]
    assert "cups per day" in why and "27845333" in why and "includes no effect" in why and "gives no unit" not in why
