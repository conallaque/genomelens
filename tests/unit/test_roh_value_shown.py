# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Everything behind the ROH value is on the page (decision D-037: "we need to show all of this. i am a health
economist"): the value of an averted birth and its parts, the uptake rates, the acting breakeven, the risk for related
parents, and every input with its source, in both the economics card and the ROH section."""
from econ.pathways.reproductive.roh_panel_value import roh_panel_value
from econ.voi.value_of_information import assess_carrier_panel_prior
from report.pages.economics.voi import roh_value_card
from report.pages.roh import build_roh_html


def _chip_roh() -> dict:
    return {"runs": [], "f_roh": 0.002, "n_runs": 0, "total_roh_mb": 0.0, "long_roh_mb": 0.0, "f_roh_long": 0.0,
            "short": [], "medium": [], "long": [], "n_short": 0, "n_medium": 0, "n_long": 0,
            "population_context": "", "context_tier": "no_recent_relatedness", "parameters": {}}


def _shown(html: str) -> None:
    v = roh_panel_value(None)
    for text in (f"${v['value_per_averted_birth']:,.2f}", f"${v['treatment_cost_saved_per_averted_birth']:,.2f}",
                 f"A${v['treatment_cost_saved_per_averted_birth_aud']:,.2f}", f"{v['qaly_per_averted_birth']:.3f} QALYs",   # a birth and its parts
                 f"${v['lifetime_cost_per_affected_child']:,.2f}",                                                        # the average, shown for reference
                 "UNDEFINED IN THE SOURCE", "Eur J Hum Genet 2025;33:1180-1187, Table 1",                                  # the QALY flag and its citation (D2)
                 "termination of an affected pregnancy", "59%", "90%", "50%",    # the uptake rates
                 "even if acting on a result cost nothing",                      # the breakeven, none tier
                 "first cousins", "2.19 times", "3.63%",                         # related parents, Sheridan 2013
                 "PMID 27533158", "PMID 40240435", "PMID 23830354",              # the sources
                 "Hypothetical, based on assumptions", "not clinically supported", "In no total"):
        assert text in html, text


def test_the_economics_card_shows_everything_for_an_assessed_and_an_unassessed_scan():
    for r in (_chip_roh(), None):
        _shown(roh_value_card(assess_carrier_panel_prior(r)))


def test_the_roh_section_shows_everything_too():
    html = build_roh_html(_chip_roh())
    _shown(html)
    assert "Economic value:" in html


def test_an_unassessed_scan_still_prints_no_reading():
    html = roh_value_card(assess_carrier_panel_prior(None))
    assert "ROH not assessed for this input" in html and "F<sub>ROH</sub>" not in html
