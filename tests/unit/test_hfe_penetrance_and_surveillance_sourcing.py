# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""HFE penetrance and surveillance cost, sourced -- and what stays unsourced.

Two parameters moved and one did not, and the distinction between them is the
point of this file.

**Penetrance.** The model asks for a two-rung ladder: P(biochemical
expression | genotype) x P(organ involvement | biochemical expression).
Neither rung is sourced and neither can be invented. Allen 2008 (PMID
18199861, HealthIron) measures the COMBINED endpoint directly -- 28.4% of male
and 1.2% of female C282Y homozygotes developed iron-overload-related disease.
Consuming that endpoint is legitimate. Multiplying a biochemical figure from
one cohort by a clinical figure from another would not be: the product is a
number no study measured. So the decomposition stays unresolved while the
quantity the model needs becomes available, and both facts stay visible.

**Sex.** The combined endpoint carries no point value. A factor-of-24
difference cannot be averaged into a figure that describes neither group.

**Surveillance cost.** Built from derived Medicare CLFS unit costs (WV Medicaid rate / 0.90). It is the
laboratory component only, so it is a LOWER BOUND, and it sits on the cost
side of the arm -- understating it overstates net monetary benefit. A floor
used as a floor is fine; a floor used as an estimate is not.

**Phlebotomy cost.** Still unsourced. CPT 99195 is a Physician Fee Schedule
code and is not in the laboratory fee schedule this build-up comes from.
"""

import pytest

from econ.hfe_iron_pathways import (CLINICAL_ABSOLUTE_DIRECT, HFE_LADDER,
                                    HFE_MODEL, IRON_PANEL_CLFS_2025,
                                    IRON_PANEL_CLFS_SOURCE,
                                    IRON_SURVEILLANCE_LAB_COST,
                                    clinical_absolute_for_sex)


# ── penetrance ────────────────────────────────────────────────────────────

def test_the_decomposition_is_still_unsourced():
    """The rungs were not quietly filled in with the combined figure."""
    assert HFE_LADDER.clinical_absolute is None
    assert len(HFE_LADDER.unresolved) == 2


def test_the_combined_endpoint_is_sourced_as_an_interval():
    assert HFE_LADDER.direct_range == (0.012, 0.284)
    assert CLINICAL_ABSOLUTE_DIRECT.is_sourced is True
    assert "18199861" in CLINICAL_ABSOLUTE_DIRECT.source


def test_the_combined_endpoint_carries_no_point_value():
    """A factor-of-24 sex difference has no honest midpoint."""
    assert CLINICAL_ABSOLUTE_DIRECT.value is None
    assert HFE_MODEL.penetrance_state["combined_endpoint_point"] is None


def test_a_known_sex_resolves_to_the_published_figure():
    assert clinical_absolute_for_sex("male") == 0.284
    assert clinical_absolute_for_sex("Female") == 0.012


def test_an_unknown_sex_is_none_rather_than_a_pooled_figure():
    """The failure this prevents: a female homozygote scored at a male's
    risk, or the reverse, because the model averaged over a fact it lacked."""
    assert clinical_absolute_for_sex(None) is None
    assert clinical_absolute_for_sex("") is None
    assert clinical_absolute_for_sex("unknown") is None


def test_penetrance_state_keeps_all_three_facts_separate():
    """A single boolean would lose two of them."""
    st = HFE_MODEL.penetrance_state
    assert st["decomposition_sourced"] is False
    assert st["combined_endpoint_sourced"] is True
    assert st["combined_endpoint_range"] == (0.012, 0.284)
    assert "sex" in st["why_no_point"].lower()


# ── costs ─────────────────────────────────────────────────────────────────

def test_the_surveillance_cost_is_the_sum_of_its_three_unit_costs():
    """Not a round anchor. Ferritin + serum iron + TIBC, derived CLFS."""
    assert IRON_PANEL_CLFS_2025["82728"][0] == 13.63
    assert IRON_PANEL_CLFS_2025["83540"][0] == 6.47
    assert IRON_PANEL_CLFS_2025["83550"][0] == 8.74
    assert IRON_SURVEILLANCE_LAB_COST == 28.84
    assert HFE_MODEL.surveillance_cost == IRON_SURVEILLANCE_LAB_COST


def test_the_iron_unit_costs_are_wv_medicaid_rates_over_090():
    """Derived, not read: the WV BMS CY2025 file has only a WV Medicaid
    rate column, and WV pays 90% of Medicare (re-read 2026-10-11)."""
    wv = {"82728": 12.27, "83540": 5.82, "83550": 7.87}
    for cpt, rate in wv.items():
        assert IRON_PANEL_CLFS_2025[cpt][0] == round(rate / 0.90, 2), cpt
    assert "DERIVED" in IRON_PANEL_CLFS_SOURCE
    assert "divided by 0.90" in IRON_PANEL_CLFS_SOURCE
    assert "Medicare Rate" not in IRON_PANEL_CLFS_SOURCE
    assert "derived (WV Medicaid rate / 0.90)" in \
        HFE_MODEL.surveillance_cost_source[:120], (
        "the decision registry keeps only the first 120 characters")


def test_the_old_generic_anchor_is_gone():
    """200.0 was a cost-of-acting anchor from an unrelated pathway."""
    assert HFE_MODEL.surveillance_cost != 200.0


def test_the_surveillance_cost_is_labelled_a_lower_bound():
    """It excludes the clinician encounter. It sits on the cost side, so
    understating it overstates net monetary benefit -- the label is what
    stops a floor being read as an estimate."""
    assert HFE_MODEL.surveillance_cost_is_lower_bound is True
    assert "LOWER BOUND" in HFE_MODEL.surveillance_cost_source


def test_transferrin_saturation_is_priced_as_the_two_tests_it_is_computed_from():
    """It is a ratio, not a billable assay. Pricing it as one test would
    understate the order."""
    assert {"83540", "83550"} <= set(IRON_PANEL_CLFS_2025)


# ── what is still blocked ─────────────────────────────────────────────────

def test_phlebotomy_cost_is_sourced_to_the_physician_fee_schedule():
    """CPT 99195 is a Physician Fee Schedule code and is absent from the laboratory fee schedule the surveillance unit costs come from, so its price is
    read from the Physician Fee Schedule file itself (2.94 RVUs x the 2026 conversion factor 33.4009 = $98.20), not inferred from the laboratory one."""
    assert HFE_MODEL.phlebotomy_cost == 98.20 and HFE_MODEL.phlebotomy_cost_year == 2026
    assert "therapeutic phlebotomy cost" not in HFE_MODEL.unresolved_parameters
    assert round(2.94 * 33.4009, 2) == HFE_MODEL.phlebotomy_cost


def test_the_surveillance_cost_no_longer_appears_as_unresolved():
    assert not any("surveillance" in u
                   for u in HFE_MODEL.unresolved_parameters)
