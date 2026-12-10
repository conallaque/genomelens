# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The MSUD child's lifetime cost, rebuilt at 3% from Bessey's supplementary Tables S2f, S3a and S3b, to the health-care sector (2026-11-30).

The project's decision ("include papers") supplied the supplement of Bessey et al., Int J Neonatal Screen 2020;6:93 (PMID 33233828). These tests
pin the transcription (each cell typed against its components, the two cells that are not their components named), the rule that the
health-care-sector figure leaves Table S3c (health and social care in one figure) out, the discounting on the same survival basis as the
newborn model's QALYs, and the check against Table 1 that says the totals are NOT reproduced. No person, no genome.
"""
from __future__ import annotations

import pytest

from econ.pathways.reproductive import msud_lifetime_cost as M


def test_every_management_band_is_its_components_and_only_the_1_to_5_band_differs_from_its_printed_total():
    off = [(lo, hi, a + b + d, p) for lo, hi, a, b, d, p in M.MANAGEMENT_BANDS if a + b + d != p]
    assert off == [(1, 5, 11_645.0, 11_654.0)], "Table S2f: 480 + 313 + 10,852 = 11,645 against 11,654 printed"
    assert sum(M.DIAGNOSIS) == 475.0 and M.management_cost(0) == 9_111.0 and M.management_cost(3) == 11_645.0 and M.management_cost(70) == 17_565.0


def test_the_preventive_admissions_are_frequency_times_the_admission_and_the_age_1_dystonic_cell_is_not():
    assert M.admission_cost("asymptomatic") == 1_321.0 and M.admission_cost("dystonic") == 3_181.0
    for lo, _hi, episodes, asym, dyst in M.PREVENTIVE:
        assert episodes * 1_321.0 == pytest.approx(asym, abs=1.0) or (lo >= 7 and asym == 0.0)
        if lo > 1:
            assert episodes * 3_181.0 == pytest.approx(dyst, abs=1.0)
    assert M.PREVENTIVE[0][4] == 3_391.0 != 4 * 3_181.0, "the printed age-1 cell is kept, the components are used"
    assert M.preventive_cost(0, True) == 4 * 3_181.0 and M.preventive_cost(6, False) == 0.0 and M.preventive_cost(6, True) == 2 * 3_181.0
    assert M.preventive_cost(12, True) == 0.0, "nothing after age 12"


def test_the_health_care_sector_figure_leaves_the_s3c_social_care_out_and_shows_it():
    c = M.screened_child(0.03)
    assert c["health_care_sector"] == pytest.approx(c["diagnosis"] + c["management"] + c["preventive_admissions"])
    assert c["disability_care_not_counted"] > 0 and c["health_care_sector"] < c["health_care_sector"] + c["disability_care_not_counted"]
    assert 4.6e5 < c["health_care_sector"] < 4.8e5 and 2.2e5 < c["disability_care_not_counted"] < 2.4e5


def test_a_cost_of_one_a_year_is_the_newborn_models_discounted_life_expectancy():
    """One survival basis for cost and QALYs: costing 1 a year gives the newborn model's L(r)."""
    from econ.program.newborn_iem import life_expectancy
    for r in (0.0, 0.015, 0.03):
        assert M.present_value(lambda _a: 1.0, r) == pytest.approx(life_expectancy(r), rel=1e-9)


def test_discounting_at_3_percent_costs_less_than_at_1_5():
    assert M.screened_child(0.03)["health_care_sector"] < M.screened_child(0.015)["health_care_sector"]


def test_table1_is_not_reproduced_and_the_check_says_how_far():
    chk = M.table1_check()
    assert chk["printed_management"] == 531_328.0 and chk["printed_impact"] == 432_070.0
    assert 1.25 < chk["management_ratio"] < 1.40 and 0.80 < chk["impact_ratio"] < 0.95


def test_the_outcome_shares_are_one_copy_shared_with_the_newborn_model():
    from econ.program import newborn_iem as N
    for (sub, route), shares in M.SHARES.items():
        assert N.val(f"shares_{sub}_{route}") is shares and sum(shares) == pytest.approx(1.0)
    assert N.val("mortality_classic") is M.MORTALITY_CLASSIC
    assert (N.val("msud_classic_cases"), N.val("msud_variant_cases")) == (M.CASE_MIX["classic"], M.CASE_MIX["variant"]) == (22, 11)
