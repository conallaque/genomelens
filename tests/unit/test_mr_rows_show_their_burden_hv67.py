# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Every computed Mendelian-randomization row shows its attributable burden on the MR page, labeled, and the economic findings still list one
row per outcome (inventory HV-67).

`_mr_findings` computed `(RR - 1) x 10-year baseline risk x cost of illness` for every "ok" row above RR 1 and then dropped the rows under
$100 and the smaller rows of a shared outcome, and an outcome with no cost row (vitamin D to multiple sclerosis) got nothing said. The project's
ruling of 2026-11-29 ("fix ALL hidden values that are calculated"; "visible but marked"): one function (`mr_attributable_burdens`) computes
every row and marks the one per outcome the economic findings list; the MR card prints each row's figure under `Calculated from published
data`, with its basis in small text, and says whether the economic findings carry it (its scenario value is then a term of the labeled
projected total, as before), which listed row it overlaps (not additive, in no total), or why there is no figure. Nothing new joins the
economic findings or a total (ruling c). Synthetic rows only.
"""
from __future__ import annotations

import html as _html
import re

import pandas as pd
import pytest

from core import provenance_labels as pl
from econ.totals import health_economics as he
from econ.totals import projected_value as PV
from report.pages.polygenic import build_mr_html


def _f(exposure, outcome, rr, z=1.0):
    return {"status": "ok", "exposure": exposure, "outcome": outcome, "outcome_relative_risk": rr, "exposure_z": z, "exposure_percentile": 70,
            "n_used": 6, "explanation": "e", "reference": "ref", "mr_beta": 0.1, "mr_unit": "per SD", "outcome_shift_log_or": rr - 1}


MR = {"findings": [
    _f("BMI", "Type 2 Diabetes", 1.20),
    _f("SHBG", "Type 2 Diabetes", 1.10, z=-1.0),
    _f("LDL cholesterol", "Coronary Artery Disease", 1.005),
    _f("Vitamin D", "Bone Mineral Density", 1.30, z=-1.0),
    _f("Coffee consumption", "Coronary Artery Disease", 0.95),
]}


def _text(h: str) -> str:
    return _html.unescape(re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", h)))


def test_every_row_above_rr_1_gets_a_burden_and_one_row_per_outcome_is_kept():
    b = he.mr_attributable_burdens(MR)
    assert set(b) == {0, 1, 2, 3}, "the row at RR 0.95 has no excess burden"
    t2d = he.MR_OUTCOME_COSTS["T2D"]
    assert b[0]["burden"] == round(0.20 * t2d["baseline_10yr"] * t2d["cost"]) and b[0]["kept"]
    assert b[1]["burden"] == round(0.10 * t2d["baseline_10yr"] * t2d["cost"]) and not b[1]["kept"]
    assert 0 < b[2]["burden"] < 100 and b[2]["kept"], "R-07: no $100 floor; the only row of its outcome is listed however small"
    assert b[3] == {"outcome": "Bone Mineral Density", "exposure": "Vitamin D", "rr": 1.30, "no_cost_row": True}


def test_the_economic_findings_still_list_only_the_kept_rows():
    rows = he._mr_findings(MR)
    assert [(r["phenotype"], r["condition"]) for r in rows] == [("BMI", "Type 2 Diabetes"), ("LDL cholesterol", "Coronary Artery Disease")]
    assert rows[0]["outcome_value"] == he.mr_attributable_burdens(MR)[0]["burden"]


def test_the_shown_overlapping_rows_add_nothing_to_the_projected_total():
    """R-07 (2026-12-02): the small CAD row is listed too (no $100 floor), so it is a term of the labeled projected total like the BMI row; the
    overlapping SHBG row, which is shown on the card, adds nothing."""
    r = he.analyze_health_economics({"pgx_summary": {}}, pd.DataFrame(), mr_result=MR)
    two = he.analyze_health_economics({"pgx_summary": {}}, pd.DataFrame(), mr_result={"findings": [MR["findings"][0], MR["findings"][2]]})
    pv, pv2 = PV.projected_values(r, {}, None), PV.projected_values(two, {}, None)
    assert pv["total"] == pv2["total"] and pv["total"]["n_projected_findings"] == 2, "the overlapping row adds nothing"
    assert len([f for f in r["findings_with_economics"] if f.get("kind") == "mr"]) == 2


@pytest.fixture(scope="module")
def card():
    return build_mr_html(MR)


def test_the_card_prints_each_rows_figure_under_its_label(card):
    t = _text(card)
    b = he.mr_attributable_burdens(MR)
    for i in (0, 1, 2):
        assert f"Attributable burden over 10 years: about ${b[i]['burden']:,.0f}" in t
    assert t.count(pl.CALCULATED_FROM_PUBLISHED) >= 3
    assert t.count("an attributable burden, not an averted cost; in no total") == 1, "the overlapping row"
    assert t.count("an attributable burden, not an averted cost; not in the evidence headline") == 2, "the two listed rows are projected-total terms"
    assert "Heidenreich (2011) Circulation" in t and "ADA (2018) Diabetes Care" in t
    assert 'data-prov="computed"' in card and "<details" not in card


def test_the_card_says_which_row_is_listed_which_overlaps_and_why_there_is_none(card):
    t = _text(card)
    assert ("The economic findings list this row as the outcome's hypothetical figure; its scenario value is a term of the labeled projected "
            "total, never the evidence headline") in t
    assert "It overlaps the BMI row for Type 2 Diabetes, which the economic findings list; the two are not additive" in t
    assert "Below $100, the floor" not in t, "R-07: no $100 floor"
    assert "not calculated, because the program has no cost-of-illness row for Bone Mineral Density" in t
    coffee = t[t.index("Coffee consumption"):]
    coffee = coffee[:coffee.index("Source:")]
    assert "Attributable burden" not in coffee, "no excess burden below RR 1"


def test_each_figure_passes_the_audit_and_a_planted_neighbor_does_not(card):
    from tools.audit import econ_parity as ep
    html = f"{card}<p>A figure of $9,876 planted beside it.</p>"
    art = ep._Artifact("t.html", html, whole_scope=True)
    b = he.mr_attributable_burdens(MR)
    for i in (0, 1, 2):
        s = art.doc.text.index(f"${b[i]['burden']:,.0f}")
        assert art.is_illustrative(s, s + 4)
    j = art.doc.text.index("$9,876")
    assert not art.is_illustrative(j, j + 6)


def test_a_small_qaly_loss_is_not_printed_as_zero():
    card = _text(build_mr_html({"findings": [_f("LDL cholesterol", "Coronary Artery Disease", 1.005)]}))
    assert "0.00 QALY" not in card and "and 0.00075 QALY" in card, "0.005 x 0.10 x 1.5 QALY, unrounded"


def test_multiple_sclerosis_has_a_cost_of_illness_row_labeled_estimated():
    """RC2: the MS row (Bebo 2022 cost, Orme 2007 utility, the UK lifetime baseline) replaces "not calculated"; it is an estimate with its
    assumptions named, and only its attributable burden is shown (no action is attached)."""
    ms = {"findings": [_f("Vitamin D", "Multiple Sclerosis", 1.30, z=-1.0)]}
    b = he.mr_attributable_burdens(ms)[0]
    row = he.MR_OUTCOME_COSTS["MS"]
    assert "no_cost_row" not in b and b["burden"] == round(0.30 * row["baseline_10yr"] * row["cost"]) and b["burden"] > 100
    assert "ESTIMATED" in row["src"] and "PMID 35418457" in row["src"] and "7 life-years" in row["src"]
    assert row["cost"] > 1_000_000 and 7.0 < row["qaly_loss"] < 8.0


def test_the_esophageal_and_upper_gi_outcome_has_a_labeled_cost_row():
    """M-22: SEER-Medicare phase-of-care costs (PMID 31347306) and the SEER lifetime risks, ESTIMATED and said so in the source text."""
    b = he.mr_attributable_burdens({"findings": [_f("Alcohol", "Esophageal & Upper-GI Cancers", 1.30)]})[0]
    oc = he.MR_OUTCOME_COSTS["Esophageal & Upper-GI Cancers"]
    assert b["burden"] == round(0.30 * oc["baseline_10yr"] * oc["cost"]) > 0 and "no_cost_row" not in b
    assert oc["baseline_10yr"] == 0.013 and "31347306" in oc["src"] and "ESTIMATED" in oc["src"] and "default" in oc["src"]
