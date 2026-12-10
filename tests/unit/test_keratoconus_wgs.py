# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Keratoconus from whole-genome sequencing alone (2026-10-13): econ/keratoconus_wgs.py, tools/keratoconus_impact.py."""
from __future__ import annotations

import json
import math
import pathlib

import pytest

from econ import keratoconus_wgs as K

ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = json.loads((ROOT / "docs" / "research" / "keratoconus" / "kc_inputs.json").read_text(encoding="utf-8"))
ENTRY = {e["id"]: e for e in SRC["entries"]}


def test_every_input_matches_the_verified_source_file():
    """A transcription guard: the constants are the numbers the 80-of-80 quote check was run on."""
    assert K.INPUTS["prevalence"].value == pytest.approx(ENTRY["epi_hashemi_prevalence"]["value"] / 1000)
    assert K.INPUTS["prevalence"].low == pytest.approx(ENTRY["epi_kennedy_prevalence"]["value"] / 1e5)
    assert K.INPUTS["prevalence"].high == pytest.approx(ENTRY["epi_godefrooij_prevalence"]["value"] / 1e5)
    assert K.INPUTS["or_per_sd"].value == ENTRY["gen_he2025_prs"]["value"]
    assert K.INPUTS["share_late"].value == ENTRY["late_presentation"]["value"]
    assert K.INPUTS["cxl_qaly"].low == ENTRY["util_lindstrom_qaly"]["value"]
    assert K.INPUTS["cxl_saving"].low == 39671 - 30994 and K.INPUTS["cxl_saving"].high == 38897
    for k, i in K.INPUTS.items():
        assert i.tier in ("published", "derived", "proxy_published", "assumption") and i.source and i.basis, k
        assert i.low <= i.value <= i.high, k


def test_the_or_range_is_the_published_auc_range_converted():
    nd = K.ND
    for auc, orsd in ((0.705, K.INPUTS["or_per_sd"].low), (0.771, K.INPUTS["or_per_sd"].high)):
        assert math.exp(math.sqrt(2) * nd.inv_cdf(auc)) == pytest.approx(orsd, abs=0.006)


def test_cms_amounts_are_the_rvu_times_the_conversion_factor():
    cf = 33.4009
    for code, rvu in (("92025", 1.11), ("92004", 4.48), ("92014", 3.81)):
        assert K.CPT[code][0] == pytest.approx(rvu * cf, abs=0.006)


def test_the_calibrated_model_reproduces_the_prevalence():
    for prev, orsd in ((0.00138, 2.28), (0.000545, 2.14), (0.00265, 2.86)):
        assert K.tier_risks(prev, orsd)["mean_risk"] == pytest.approx(prev, rel=1e-6)


def test_risk_rises_with_the_score_and_the_model_matches_the_literature():
    tr = K.tier_risks(K.INPUTS["prevalence"].value, K.INPUTS["or_per_sd"].value)
    assert tr["top_1pct"]["risk"] > tr["top_5pct"]["risk"] > tr["top_10pct"]["risk"] > tr["mean_risk"] > tr["top_10pct"]["rest_risk"]
    # consistency with what was published: AUC 0.705 to 0.771; top-decile odds ratio inside 3.85 (1.21-12.22)
    assert 0.705 <= tr["implied_auc"] <= 0.771
    assert 1.21 <= tr["top_10pct"]["odds_ratio_vs_rest"] <= 12.22
    # even the top 1% is overwhelmingly unaffected
    assert tr["top_1pct"]["risk"] < 0.02


def test_a_person_at_a_percentile_has_the_matching_risk():
    r97, r50, r3 = (K.risk_at_percentile(p) for p in (97, 50, 3))
    assert r97["lifetime_risk"] > r50["lifetime_risk"] > r3["lifetime_risk"]
    assert r97["relative_to_average"] > 1.0 > r3["relative_to_average"]
    with pytest.raises(ValueError):
        K.risk_at_percentile(100)


def test_the_ceiling_is_the_published_arithmetic():
    I = K.INPUTS
    risk, age = 0.01, 31.0
    cv = K.ceiling_value(risk, age, "lindstrom")
    expected = risk * I["share_late"].value * (I["cxl_qaly"].low * K.WTP + K._cxl_saving_price_year())
    assert cv["per_person"] == pytest.approx(expected)               # treatment age 31: no discounting to a 31-year-old
    assert K.ceiling_value(risk, age, "rapuano")["per_person"] > cv["per_person"]
    # a younger person's benefit is discounted back from the treatment age
    assert K.ceiling_value(risk, 18.0)["per_person"] == pytest.approx(expected * 1.03 ** -13)
    assert K._cxl_saving_price_year() > I["cxl_saving"].low                 # restated from 2019 dollars


def test_programme_costs_are_ordered_and_the_break_even_is_cost_over_ceiling():
    r = K.impact(18)
    for tier, row in r["tiers"].items():
        c = [row["programs"][p]["cost_pv"] for p in K.PROGRAMS]
        assert c[0] < c[1] < c[2], tier
        for p in K.PROGRAMS:
            x = row["programs"][p]
            assert x["lindstrom"]["break_even_share"] == pytest.approx(x["cost_pv"] / x["lindstrom"]["per_person"])
            assert x["lindstrom"]["net_at_ceiling"] == pytest.approx(x["lindstrom"]["per_person"] - x["cost_pv"])
    one = r["tiers"]["everyone"]["programs"]["one topography added to a routine eye exam"]["cost_pv"]
    assert one == pytest.approx(K.CPT["92025"][0])                    # at 18: no discounting, no exam
    # ranking by the score lowers the break-even share by the risk ratio
    p = "one topography added to a routine eye exam"
    be = lambda t: r["tiers"][t]["programs"][p]["lindstrom"]["break_even_share"]
    assert be("everyone") / be("top_1pct") == pytest.approx(r["tiers"]["top_1pct"]["lifetime_risk"] / r["tiers"]["everyone"]["lifetime_risk"])


def test_past_the_window_a_genome_result_changes_nothing():
    r = K.impact(45)
    assert r["window_open"] is False and "past 40" in r["window_note"]
    for row in r["tiers"].values():
        for p in row["programs"].values():
            assert p["cost_pv"] == 0.0 and p["lindstrom"]["per_person"] == 0.0 and p["lindstrom"]["break_even_share"] is None
    assert K.schedule("once", 45) == () and K.schedule("biennial", 45) == ()
    assert K.schedule("once", 5) == (18.0,) and K.schedule("biennial", 5)[0] == 10.0 and K.schedule("biennial", 30)[-1] == 40.0


def test_rare_variants_are_flagged_for_their_own_condition_never_as_a_risk():
    cvr = {"buckets": {"actionable": [], "uncertain_inheritance": [{"gene": "VSX1", "condition": "Keratoconus", "zygosity": "heterozygous"},
                                                                    {"gene": "CFTR", "condition": "Cystic fibrosis", "zygosity": "heterozygous"}],
                       "dominant_risk": [{"gene": "MIR184", "condition": "EDICT syndrome", "zygosity": "heterozygous"}]}}
    flags = K.rare_variant_flags(cvr)
    assert {f["gene"] for f in flags} == {"VSX1", "MIR184"}
    assert all("never as a keratoconus risk" in f["note"] for f in flags)
    assert K.rare_variant_flags(None) == [] and K.rare_variant_flags({"buckets": {}}) == []


def test_nothing_is_priced_into_the_persons_total():
    from econ import modeled_total as MT
    assert not [c for c in MT.CARRIER_VALUES if "kerato" in c.key.lower() or "kerato" in c.label.lower()]


def test_the_report_tool_runs_and_states_its_limits():
    from tools import keratoconus_impact as T
    text = T.render((18, 30), 97)
    for needle in ("no keratoconus test", "puts **nothing** into the person's total", "Even the top 1% is 99% unaffected", "PGS002292",
                   "A person at the 97th percentile", "a ceiling, not an estimate"):
        assert needle in text, needle
    assert "### A person aged 18" in text and "### A person aged 30" in text
