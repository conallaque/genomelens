# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The FH penetrance is read from Abul-Husn 2016 (DiscovEHR), not an unsourced 0.50.

Source: the author's reading notes on the paywalled full text (project-attested; not distributed). The supplementary
tables were not in the PDF.
"""
import pytest

from econ.methods import penetrance_horizon as ph
from econ.parameters import fh_discovehr as fh
from econ.parameters import gene_anchors as ga
from econ.parameters import penetrance_table as pt

GENES = ("LDLR", "APOB", "PCSK9")


def test_the_printed_figures_are_kept_as_printed():
    assert (fh.CARRIERS_SEVERE, fh.CARRIERS_WITH_LDL) == (112, 204)
    assert round(fh.CARRIERS_SEVERE / fh.CARRIERS_WITH_LDL, 3) == 0.549 == fh.OVERALL_PENETRANCE
    assert fh.MAX_LDL_QUARTILES["LDLR"] == (196.5, 240.3, 303.5)
    assert fh.MAX_LDL_QUARTILES["APOB"] == (148.0, 178.0, 210.0)
    assert fh.MAX_LDL_QUARTILES["PCSK9"] == (107.5, 155.0, 173.0)
    assert fh.CAD_ODDS_RATIOS["ANY_FH"]["general"] == (2.6, 2.0, 3.5)
    assert fh.CAD_ODDS_RATIOS["LDLR"]["general"] == (5.5, 3.4, 8.7) and fh.CAD_ODDS_RATIOS["LDLR"]["premature"][0] == 10.3
    assert fh.CAD_ODDS_RATIOS["APOB"]["general"] == (1.9, 1.2, 3.1)
    assert "PCSK9" not in fh.CAD_ODDS_RATIOS


def test_each_band_follows_from_the_printed_quartiles_and_the_point_is_the_midpoint():
    low, high = fh.BANDS["LDLR"]
    assert fh.MAX_LDL_QUARTILES["LDLR"][0] > fh.THRESHOLD_MG_DL and (low, high) == (0.75, 1.0)
    q1, med, q3 = fh.MAX_LDL_QUARTILES["APOB"]
    assert med < fh.THRESHOLD_MG_DL < q3 and fh.BANDS["APOB"] == (0.35, 0.45)
    assert fh.MAX_LDL_QUARTILES["PCSK9"][2] < fh.THRESHOLD_MG_DL and fh.BANDS["PCSK9"] == (0.0, 0.25)
    assert {g: fh.derived_penetrance(g) for g in GENES} == {"LDLR": 0.875, "APOB": 0.40, "PCSK9": 0.125}


def test_the_gene_points_agree_with_the_printed_overall_figure_within_a_few_points():
    n = {"LDLR": 88, "APOB": 92, "PCSK9": 24}
    mix = sum(fh.derived_penetrance(g) * n[g] for g in n) / sum(n.values())
    assert abs(mix - fh.OVERALL_PENETRANCE) < 0.05


@pytest.mark.parametrize("gene", GENES)
def test_the_table_chooses_the_genotype_first_estimate_and_uses_it_as_published(gene):
    e = pt.chosen(gene)
    assert e is not None and e.basis is pt.Basis.GENOTYPE_FIRST and e.pmid == "28008010" and e.to_age is None
    assert "owner-attested" in e.read and "abul-husn-2016-fh-discovehr.md" in e.read and "Derived" in e.why
    for sex in ("m", "f", None):
        r = pt.resolve(gene, sex, literature=0.5)
        assert r.tabled and r.multiplier is None and r.value == fh.lifetime_excess_probability(gene, sex)


def test_no_anchor_gene_is_left_untabled_and_the_fh_genes_still_have_no_age_window():
    assert frozenset() == pt.UNTABLED_ANCHOR_GENES and not pt.UNTABLED_REASON
    for g in GENES:
        assert ph.to_horizon(g, 0.5, 10.0, 40.0) == (None, ph.UNCONVERTED_REASON)


@pytest.mark.parametrize("gene", GENES)
def test_the_anchor_says_where_its_penetrance_comes_from(gene):
    a = ga.anchor_for(gene)
    assert "UNSOURCED penetrance" not in a["src"] and "Abul-Husn" in a["src"] and "28008010" in a["src"]
    assert a["penetrance"] == fh.lifetime_excess_probability(gene) and "Derived from published" in a["src"]
    assert a["lipid_severe_share"] == fh.derived_penetrance(gene) and "10023892" in a["src"]
    assert a["cad_odds_ratio"]["gene"] == ("ANY_FH" if gene == "PCSK9" else gene)
    assert (gene == "PCSK9") == bool(a["cad_odds_ratio"].get("borrowed"))


def test_the_sourcing_leads_for_the_fh_genes_are_closed():
    assert not set(GENES) & set(ga.PENETRANCE_SOURCING_LEADS)


def test_the_baseline_is_the_cited_us_lifetime_risk_of_a_coronary_event():
    """Lloyd-Jones 1999 (PMID 10023892), Framingham, age 40, isolated angina excluded: 42.4% men, 24.9% women."""
    assert fh.BASELINE_PMID == "10023892" and fh.BASELINE_LIFETIME_CAD_RISK == {"m": 0.424, "f": 0.249}


def test_the_event_probability_is_the_odds_ratio_applied_to_that_baseline():
    """Odds, not probability, are multiplied: p = OR x b / (1 - b + OR x b). LDLR 5.5 on 42.4% is about 0.80 for a man, 0.65 for a woman."""
    for g, key in (("LDLR", "LDLR"), ("APOB", "APOB"), ("PCSK9", "ANY_FH")):
        odds_ratio = fh.CAD_ODDS_RATIOS[key]["general"][0]
        for sex, b in fh.BASELINE_LIFETIME_CAD_RISK.items():
            odds = odds_ratio * b / (1 - b)
            assert fh.lifetime_event_probability(g, sex) == pytest.approx(odds / (1 + odds), abs=1e-4)
    assert fh.lifetime_event_probability("LDLR", "m") == pytest.approx(0.802, abs=1e-3)
    assert fh.lifetime_event_probability("LDLR", "f") == pytest.approx(0.646, abs=1e-3)
    # sex unknown: the lower figure, never the higher; and a carrier is always above the baseline it started from
    for g in GENES:
        assert fh.lifetime_event_probability(g) == fh.lifetime_event_probability(g, "f")
        for sex, b in fh.BASELINE_LIFETIME_CAD_RISK.items():
            assert b < fh.lifetime_event_probability(g, sex) < 1.0


def test_the_priced_figure_is_the_excess_over_the_baseline_and_the_absolute_risk_is_context():
    """E-563 ruling: the value of finding FH is what treatment can change, (carrier probability - non-carrier baseline) x the treatment effect."""
    for g in GENES:
        for sex, b in fh.BASELINE_LIFETIME_CAD_RISK.items():
            assert fh.lifetime_excess_probability(g, sex) == pytest.approx(fh.lifetime_event_probability(g, sex) - b, abs=1e-4)
            assert 0.0 < fh.lifetime_excess_probability(g, sex) < fh.lifetime_event_probability(g, sex)
        assert fh.lifetime_excess_probability(g) == min(fh.lifetime_excess_probability(g, s) for s in ("m", "f"))
        a = ga.anchor_for(g)
        ctx = a["carrier_event_probability"]
        assert a["penetrance"] < min(ctx["m"], ctx["f"])            # what is priced is smaller than the context beside it
        assert ctx["m"] == fh.lifetime_event_probability(g, "m") and ctx["f"] == fh.lifetime_event_probability(g, "f")
        assert ctx["baseline"] == fh.BASELINE_LIFETIME_CAD_RISK and ctx["label"] == "Derived from published data"
        assert "EXCESS" in a["src"] and "carrier_event_probability" in a["src"]
    # the printed example: LDLR on 42.4% (men) is 0.802 absolute, 0.378 excess; the value is excess x effect x event value, not absolute
    assert fh.lifetime_excess_probability("LDLR", "m") == pytest.approx(0.378, abs=1e-3)
    anchor = ga.anchor_for("LDLR")
    priced = anchor["penetrance"] * anchor["rrr"] * anchor["outcome_value"]
    absolute = anchor["carrier_event_probability"]["f"] * anchor["rrr"] * anchor["outcome_value"]
    assert priced == pytest.approx(0.3779 * 0.50 * 200_000, rel=1e-3) and priced < absolute


def test_the_event_probability_is_not_the_lipid_share():
    """The anchors multiply by a cardiac-event value, so they take an event probability (the excess); the lipid share is kept for lipid-treatment decisions."""
    for g in GENES:
        a = ga.anchor_for(g)
        assert a["penetrance"] != a["lipid_severe_share"] and a["carrier_event_probability"]["m"] != a["lipid_severe_share"]
        assert "not a cardiac event" in a["src"]
