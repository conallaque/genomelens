# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""D2 (project decision of 2026-11-28, review R2 F1): the value of an averted birth pairs the marginal cost saving with the marginal QALYs, and the QALY figure is shown as undefined in its source, with the paper beside it.

The engine priced an averted affected birth at 750,730 USD: the all-conditions AVERAGE treatment cost of an affected birth (A$245,310, dominated by cystic fibrosis and spinal muscular atrophy, which the 3-gene panel
already averts) plus the MARGINAL 4.76 QALYs of the expanded panel against the 3-gene panel; and 75% of that was a QALY figure the source never defines (Table 1's life-years fall with screening while its QALYs
rise). The cost saved is now the marginal one from Table 1 (about 50,000 USD, A$66,414), the value 615,910 USD, the QALYs stay and are flagged on the row and on both pages that print it. Published figures only."""
from __future__ import annotations

import pytest

from econ.parameters import params as ep
from econ.pathways.reproductive import roh_panel_value as R
from econ.voi.value_of_information import assess_carrier_panel_prior
from report.pages.economics.voi import roh_value_card
from report.pages.roh import build_roh_html

CITATION = "Schofield D et al., Eur J Hum Genet 2025;33:1180-1187, Table 1 (p. 1183) and Supplementary Tables 2 and 4, PMID 40240435"


def _chip_roh() -> dict:
    return {"runs": [], "f_roh": 0.002, "n_runs": 0, "total_roh_mb": 0.0, "long_roh_mb": 0.0, "f_roh_long": 0.0,
            "short": [], "medium": [], "long": [], "n_short": 0, "n_medium": 0, "n_long": 0,
            "population_context": "", "context_tier": "no_recent_relatedness", "parameters": {}}


def test_every_tier_values_a_birth_at_the_marginal_saving_plus_the_qalys_not_at_the_average_plus_the_qalys():
    wtp = float(ep.value("wtp_per_qaly"))
    for tier in ("none", "founder", "recent", None):
        v = R.roh_panel_value(tier)
        assert v["value_per_averted_birth"] == pytest.approx(R.MARGINAL_COST_SAVING_USD + R.QALY_PER_AVERTED_BIRTH * wtp, abs=0.02)
        average_pairing = R.LIFETIME_COST_USD + R.QALY_PER_AVERTED_BIRTH * wtp
        assert average_pairing - v["value_per_averted_birth"] > 100_000                        # the 750 thousand figure the review found, 135 thousand above the marginal pairing
        assert v["treatment_cost_saved_per_averted_birth"] == pytest.approx(R.MARGINAL_COST_SAVING_USD, abs=0.01)


def test_the_marginal_saving_lies_inside_what_tables_1_rounding_allows():
    """Total costs are printed to the nearest 0.01 billion (1.71 and 1.70), so the difference of the treatment costs is 0.1217 to 0.1417 billion over 1,983 births: A$61 to 71 thousand."""
    low = (0.1217e9) / 1_983
    high = (0.1417e9) / 1_983
    assert low < R.MARGINAL_COST_SAVING_AUD < high
    assert low > 61_000 and high < 71_600
    assert R.MORE_BIRTHS_AVERTED == 1_983 and R.TREATMENT_COST_3GENE_AUD > R.TREATMENT_COST_EXPANDED_AUD


def test_the_qaly_figure_is_flagged_undefined_with_the_paper_beside_it_on_the_row_and_on_both_pages():
    v = R.roh_panel_value("recent")
    assert v["qaly_per_averted_birth"] == pytest.approx(9_438 / 1_983, abs=0.001)                  # kept, as the author decided
    assert v["qaly_per_averted_birth_flag"].startswith("UNDEFINED IN THE SOURCE") and "life-years fall" in v["qaly_per_averted_birth_flag"]
    # the supplement (read 2026-11-30) does not settle it either, and the flag says what it does and does not give
    assert "the supplement does not define it either" in v["qaly_per_averted_birth_flag"] and "39 negative entries" in v["qaly_per_averted_birth_flag"]
    assert v["qaly_per_averted_birth_citation"] == CITATION
    qaly_input = next(row for row in v["inputs"] if row[0].startswith("QALYs per averted affected birth"))
    assert "UNDEFINED IN THE SOURCE" in qaly_input[0] and CITATION in qaly_input[2]
    for html in (roh_value_card(assess_carrier_panel_prior(_chip_roh())), build_roh_html(_chip_roh())):
        assert "treatment cost saved at the margin" in html and "UNDEFINED IN THE SOURCE" in html and CITATION in html
        assert "is shown in the inputs and is not used" in html


def test_the_average_stays_on_the_row_for_reference_and_is_labeled_not_used():
    v = R.roh_panel_value("none")
    labels = [row[0] for row in v["inputs"]]
    assert any(label.startswith("treatment cost saved per extra averted birth, USD (USED)") for label in labels)
    assert any(label.startswith("lifetime treatment cost per affected child, USD (for reference, NOT used)") for label in labels)
    assert v["lifetime_cost_per_affected_child_aud"] == pytest.approx(245_310.25, abs=0.01)


def test_with_the_marginal_pairing_no_tier_pays_for_itself_at_its_base_multiplier_and_the_row_says_so():
    for tier in ("none", "founder", "recent"):
        v = R.roh_panel_value(tier)
        assert v["panel_net"] < 0 and v["acting_breakeven"] is None
        assert "does not pay for itself here even if acting on a result cost nothing" in v["acting_breakeven_note"]
    assert R.roh_panel_value("recent")["panel_net"] == pytest.approx(-12.28, abs=0.05)               # it was a small positive number with the average cost
    assert R.roh_panel_value("none")["in_totals"] is False
