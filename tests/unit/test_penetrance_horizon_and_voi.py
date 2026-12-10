# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Three claims withdrawn or corrected because each rested on the wrong thing.

PENETRANCE. Gene anchors carry cumulative risk to a stated age -- PALB2 35%
by 70, Lynch MLH1 52% by 70 -- and the economics fed that in as the
probability of the event OVER THE MODEL HORIZON. Different quantities.
Crediting four decades of risk to a ten-year window claims events that
cannot happen in it, and the horizon then moved only the discount factor:
cases averted stayed invariant as the horizon changed, which is the
signature of the bug.

EVPPI ON A THRESHOLD. Willingness-to-pay is the decision maker's own
threshold, not an uncertain fact about the world, so no study resolves it
and its EVPPI is meaningless. It was also the only parameter surveyed, so
the surrounding text generalized "every parameter" from a survey of one.

EVPI ROBUSTNESS. The verdict flipped with an unsourced spread constant.
"""

import pytest

from econ.penetrance_horizon import (NO_AGE_REASON, PENETRANCE_WINDOWS,
                                     UNCONVERTED_REASON, to_horizon)


# ── the conversion ────────────────────────────────────────────────────────

def test_a_shorter_horizon_yields_a_smaller_probability():
    """THE DEFECT. These were previously equal, which is what made cases
    averted invariant to the horizon."""
    ten, _ = to_horizon("PALB2", 0.40, 10, current_age=40)
    thirty, _ = to_horizon("PALB2", 0.40, 30, current_age=40)
    assert ten < thirty < 0.40


def test_the_full_remaining_window_is_the_conditional_risk_not_the_quote():
    """Audit round 6 (2026-09-26): the quote is a risk FROM BIRTH to 70. From
    40 to 70 an unaffected carrier faces only the part that accrues after 40,
    which is less than the quote (the old test asserted the full quote)."""
    p, _ = to_horizon("PALB2", 0.40, 30, current_age=40)
    assert 0.0 < p < 0.40


def test_a_horizon_beyond_the_window_does_not_exceed_the_quoted_risk():
    """Extrapolating past the age a source quotes to would invent a curve
    it never published."""
    p, _ = to_horizon("PALB2", 0.40, 50, current_age=40)
    assert p < 0.40
    assert p == to_horizon("PALB2", 0.40, 30, current_age=40)[0]   # capped at 70


def test_the_last_decade_before_the_quote_age_is_not_the_whole_lifetime_risk():
    """Audit round 6: the old form priced the full lifetime risk in the ten
    years 60-70 (the inversion). The window risk follows the printed curve
    (Antoniou 2014: 14% by 50, 35% by 70) and stays below the quote."""
    p60, _ = to_horizon("PALB2", 0.40, 10, current_age=60)
    p30, _ = to_horizon("PALB2", 0.40, 10, current_age=30)
    assert p60 < 0.40 and p30 < p60          # risk rises with age on the curve
    assert to_horizon("PALB2", 0.40, 10, current_age=69)[0] < p60   # window closes


def test_past_the_window_refuses():
    assert to_horizon("PALB2", 0.40, 10, current_age=75)[0] is None


# ── what it refuses, and why refusing beats falling back ──────────────────

def test_no_age_means_no_conversion_and_no_fallback():
    """A model-default age must not produce a person-specific risk, and
    returning the unconverted lifetime figure is the defect itself."""
    p, reason = to_horizon("PALB2", 0.40, 10, current_age=None)
    assert p is None
    assert reason == NO_AGE_REASON


def test_an_unverified_window_refuses_rather_than_assuming_seventy():
    """LDLR's cited sources report no gene-specific penetrance window.
    Assuming a conventional 70 or 80 would reintroduce the same class of
    error this module removes. (BRCA1 was the example until round 7, when
    Kuchenbaecker 2017's quote to age 80 was verified at the abstract.)"""
    p, reason = to_horizon("LDLR", 0.50, 10, current_age=40)
    assert p is None
    assert reason == UNCONVERTED_REASON
    assert PENETRANCE_WINDOWS["LDLR"].to_age is None
    assert PENETRANCE_WINDOWS["LDLR"].verified is False


def test_brca_windows_are_the_genotype_first_estimates():
    """A18 (review B4): the chosen BRCA estimate is Gabai-Kapara 2014's, carriers ascertained irrespective of personal or family
    history (breast or ovarian cancer to 80). Kuchenbaecker 2017's breast-only figures (72% and 69%) stay in the table as the
    clinic-ascertained comparison, not as the quote."""
    from econ.penetrance_horizon import QUOTED
    for g, q in (("BRCA1", 0.83), ("BRCA2", 0.76)):
        w = PENETRANCE_WINDOWS[g]
        assert w.to_age == 80 and w.verified and "25192939" in w.source
        assert QUOTED[g] == {"f": q}
        p, _ = to_horizon(g, q, 60, current_age=20)
        assert p == pytest.approx(q, abs=1e-6)


@pytest.mark.parametrize("gene,age", [("PALB2", 70), ("MLH1", 70), ("MSH2", 70), ("MSH6", 70), ("PMS2", 80)])
def test_the_verified_windows_carry_their_evidence(gene, age):
    """PMS2's window is 80, not 70, since A18: its chosen estimate (ten Broeke 2018, ascertainment-adjusted) is quoted to age 80."""
    w = PENETRANCE_WINDOWS[gene]
    assert w.verified is True
    assert w.to_age == age
    assert len(w.source) > 40


def test_verified_and_unverified_windows_both_exist():
    """Anti-vacuity both ways: if everything were verified the refusal path
    would be untested, and if nothing were, the conversion would be."""
    ages = {g: w.to_age for g, w in PENETRANCE_WINDOWS.items()}
    assert any(v is not None for v in ages.values())
    assert any(v is None for v in ages.values())


# ── value of information ──────────────────────────────────────────────────

def test_evppi_is_not_reported_for_a_decision_threshold():
    """It ranked willingness-to-pay as the highest-value parameter and told
    the reader that is where a confirmatory test pays."""
    from econ.value_of_information import analyze_evppi
    r = analyze_evppi([{"kind": "coi", "coi_key": "Pathogenic",
                        "p_event": 0.2, "rrr": 0.3, "qaly": 0.5,
                        "confidence": "moderate", "horizon": 25,
                        "intervention": 500.0}],
                      n=200, seed=3)
    assert r["available"] is False
    assert r["reason_code"] == "NOT_A_RESEARCHABLE_PARAMETER"
    assert r["highest_value_parameter"] is None
    assert r["by_parameter"] == []


def test_the_evppi_refusal_names_where_the_real_computation_lives():
    from econ.value_of_information import analyze_evppi
    r = analyze_evppi([{"kind": "coi", "coi_key": "Pathogenic",
                        "p_event": 0.2, "rrr": 0.3, "qaly": 0.5,
                        "confidence": "moderate", "horizon": 25,
                        "intervention": 500.0}],
                      n=200, seed=3)
    assert "econ.methods.evppi" in r["interpretation"]


def test_the_evpi_robustness_verdict_is_withdrawn():
    """It flipped with an unsourced constant, so it described the constant."""
    from econ.value_of_information import analyze_evpi
    r = analyze_evpi([{"kind": "coi", "coi_key": "Pathogenic",
                       "p_event": 0.2, "rrr": 0.3, "qaly": 0.5,
                       "confidence": "moderate", "horizon": 25,
                        "intervention": 500.0}],
                     300.0, n=300, seed=1)
    assert r["decision_robust"] is None
    assert r["decision_robust_withheld_because"]


def test_evpi_still_reports_its_magnitude_with_the_caveat():
    """Withdrawing a verdict is not withdrawing the number. The magnitude
    is informative; the claim that it proves robustness was not."""
    from econ.value_of_information import analyze_evpi
    r = analyze_evpi([{"kind": "coi", "coi_key": "Pathogenic",
                       "p_event": 0.2, "rrr": 0.3, "qaly": 0.5,
                       "confidence": "moderate", "horizon": 25,
                        "intervention": 500.0}],
                     300.0, n=300, seed=1)
    assert "evpi" in r
    # The caveat used to be "this spread is stipulated by _CONFIDENCE_CONC".
    # It is now a coverage disclosure: which quantities were drawn from cited
    # intervals, and how many were held because no citation supports a spread.
    assert r["evpi_spread_is_stipulated"] is False
    assert "_CONFIDENCE_CONC" not in r["evpi_spread_basis"]
    assert "econ.params" in r["evpi_spread_basis"]
    assert "tier != 'assumption'" in r["evpi_spread_basis"]
    assert str(r["registry_coverage"]["quantities_licensed"]) in \
        r["evpi_spread_basis"]
