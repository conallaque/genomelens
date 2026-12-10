# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The reproductive module with an unassessed ROH scan (2026-09-27).

Every public-genome run logged "Reproductive module failed: '>' not supported
between instances of 'NoneType' and 'float'": a variant-only callset leaves
the ROH scan unassessed, `f_roh_long` is None, and the second threshold
compared it with 0.015. The module -- and the report's reproductive section --
was lost in every sample. The fix states the missing assessment; it never
substitutes zero.
"""
from risk.reproductive import analyze_reproductive

CARRIER = {"carriers": [{"gene": "CFTR", "variant": "F508del", "disease": "Cystic fibrosis",
                         "inheritance": "Autosomal recessive",
                         "carrier_frequency": "European ~1:25", "dosage": 1}],
           "affected": []}
UNASSESSED = {"runs": [], "f_roh": 0.0, "f_roh_long": None, "n_runs": 0,
              "total_roh_mb": 0.0, "context_tier": "unavailable"}


def test_an_unassessed_scan_no_longer_raises_and_is_stated_not_zeroed():
    r = analyze_reproductive(CARRIER, UNASSESSED)
    assert r["available"] and r["n_scenarios"] == 1
    assert r["roh_assessed"] is False
    assert "not assessed" in r["roh_context"] and "not a finding of none" in r["roh_context"]


def test_the_carrier_scenario_is_computed_whatever_the_roh_state():
    r = analyze_reproductive(CARRIER, UNASSESSED)
    (pop,) = r["scenarios"][0]["by_population"]
    assert abs(pop["partner_carrier_freq"] - 1 / 25) < 1e-12
    assert abs(pop["p_affected_child"] - 0.25 / 25) < 1e-12


def test_an_assessed_scan_still_states_its_tier():
    assessed = dict(UNASSESSED, f_roh_long=0.05, context_tier="elevated")
    import risk.roh as roh
    orig = roh.was_assessed
    roh.was_assessed = lambda r: True
    try:
        r = analyze_reproductive(CARRIER, assessed)
    finally:
        roh.was_assessed = orig
    assert r["roh_assessed"] is True and "Elevated F_ROH (0.0500)" in r["roh_context"]
