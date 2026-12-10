# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The reproductive arm: high yield, published economics, separate ledger."""

from __future__ import annotations

import pytest

from econ import params as ep

from econ.reproductive_value import (AVERT_COST_UNSOURCED, AVERT_COST_USD,
                                     AVERTED_OUTCOMES, COST_PARTNER_SCREEN_USD,
                                     P_AFFECTED_BOTH_CARRIERS,
                                     P_AVERT_GIVEN_SCREENED, averted_value,
                                     value_carrier_findings)


def test_the_arm_is_never_added_to_the_individuals_nmb():
    """The non-identity principle, enforced in the return value.

    The benefit accrues to a prospective child. Computing it is right;
    summing it into the sequenced person's own net benefit is not, and the
    engine's individual-sheet refusal is deliberately left untouched.
    """
    r = value_carrier_findings(["CFTR"])
    assert r["additive_to_individual_nmb"] is False
    assert r["beneficiary"] == "prospective_child"
    assert r["conditional_on"] == "planning a pregnancy"
    assert len(r["why_separate"]) > 80


def test_outcome_magnitudes_are_era_correct_not_placeholders():
    """The defect this table exists to fix.

    `CARRIER_ECONOMICS` prices an affected CF child at $300,000 plus 5.0
    QALYs -- $800,000 at a $100,000 threshold. One CF modulator costs about
    $300,000 a year at US list, so three years of one drug exceeds the whole
    registered lifetime figure.
    """
    from econ.health_economics import CARRIER_ECONOMICS as CE
    placeholder = (CE["Cystic Fibrosis"]["outcome_affected"]
                   + CE["Cystic Fibrosis"]["qaly_affected"] * 100_000)
    assert placeholder == 800_000

    av = averted_value("CFTR")
    assert av["total_averted_value"] > 8_000_000
    # An order of magnitude, not a rounding difference.
    assert av["total_averted_value"] / placeholder > 10


def test_a_multi_year_therapy_is_discounted_not_charged_once():
    """Fifty years of a $300,000 drug is not a $300,000 cost, and it is not a
    $15,000,000 one either."""
    av = averted_value("CFTR")
    assert 7_000_000 < av["therapy_cost_pv"] < 8_500_000   # PV, 3%, 50y
    # One-time gene therapy is charged at face value, not annuitized.
    assert averted_value("SMN1")["therapy_cost_pv"] == 2_100_000.0


def test_list_price_is_exposed_as_a_lever_not_buried():
    """The therapy term dominates and payers do not pay list. A confidential
    net price is not sourceable here, so it is a parameter rather than a
    guess."""
    full = value_carrier_findings(["CFTR", "SMN1", "HBB"])
    half = value_carrier_findings(["CFTR", "SMN1", "HBB"],
                                  net_price_factor=0.5)
    # Read on the BENEFIT side. `total_nmb` is None while the cost of
    # averting is unsourced, and a lever that only showed up in a net figure
    # would be untestable exactly when the net figure is withheld.
    assert half["gross_benefit"] < full["gross_benefit"]
    assert full["net_price_factor"] == 1.0
    for f in AVERTED_OUTCOMES.values():
        assert f.cost_src.strip() and f.cost_tier.strip()


def test_a_condition_with_no_therapy_carries_only_the_qaly_term():
    """Tay-Sachs has no disease-modifying therapy, so there is no cost to
    avert. Its entire value is the life the child does not lose."""
    av = averted_value("HEXA")
    assert av["therapy_cost_pv"] == 0.0
    assert av["qaly_loss_pv"] > 25          # a full discounted life expectancy
    assert av["cost_tier"] == "no_therapy_exists"


def test_ancestry_changes_the_answer_and_an_absent_frequency_is_refused():
    """Carrier frequency varies more than tenfold across populations, so a
    population average would be wrong for almost everyone."""
    eur = value_carrier_findings(["HEXA"], ancestry="European")
    ashk = value_carrier_findings(["HEXA"], ancestry="Ashkenazi Jewish")
    assert ashk["gross_benefit"] > eur["gross_benefit"] * 5

    missing = value_carrier_findings(["HEXA"], ancestry="Not A Population")
    assert missing["n_valued"] == 0
    assert "tenfold" in missing["unpriced"][0]["reason"]


def test_the_uptake_cascade_is_derived_and_labelled_as_such():
    """Schofield reports one third of affected births averted at 50% uptake;
    0.333/0.50 is our division, not the paper's number."""
    assert P_AVERT_GIVEN_SCREENED == pytest.approx(0.667, abs=0.001)
    assert P_AFFECTED_BOTH_CARRIERS == 0.25
    r = value_carrier_findings(["CFTR"])
    assert r["findings"][0]["p_avert_basis"] == "derived_from_published"


def test_partner_screening_is_charged():
    """Charged, and still not the only cost the decision incurs."""
    r = value_carrier_findings(["CFTR"])
    f = r["findings"][0]
    assert f["partner_screen_cost"] == pytest.approx(COST_PARTNER_SCREEN_USD, abs=0.01)
    # It nets against the gross benefit in the breakeven, and in `nmb` since the averting price was sourced (2026-11-24).
    assert f["breakeven_avert_cost"] == pytest.approx(
        (f["gross_benefit"] - COST_PARTNER_SCREEN_USD)
        / f["expected_avert_episodes"], abs=0.01)


# ── the cost of ACTING, which is not the cost of finding out ──────────────

def test_the_net_figure_is_published_now_the_averting_cost_is_a_sourced_upper_bound():
    """THE DEFECT THIS FILE GUARDS, CLOSED (2026-11-24, B11). Both benefit terms are scaled by P_AVERT_GIVEN_SCREENED -- the share of affected births a program prevents -- and preventing
    them takes IVF with preimplantation diagnosis, prenatal diagnosis, donor gametes or forgoing conception. Charging the partner panel and stopping there priced finding out and not acting,
    so no net figure was published until a price for acting was sourced. It is: IVF with PGT-M to one live birth, 29,609 USD in 2021 dollars (Combs 2023, PMID 37719105), restated, charged on
    every averting couple. It is an UPPER BOUND for the pathway mix, so the net figure is a LOWER BOUND, and the finding says so."""
    from econ.pathways.reproductive import ivf_pgt_cost
    assert pytest.approx(ivf_pgt_cost.COST_PER_USE_USD, abs=0.01) == AVERT_COST_USD == pytest.approx(33_402.26, abs=0.01)
    r = value_carrier_findings(["CFTR"])
    f = r["findings"][0]
    assert r["total_nmb"] is not None and r["expected_value"] is not None and r["why_no_total"] == "" and r["avert_cost_blocker"] == ""
    assert f["nmb"] == pytest.approx(f["gross_benefit"] - COST_PARTNER_SCREEN_USD - f["expected_avert_episodes"] * AVERT_COST_USD, abs=0.01)
    assert "a lower bound" in f["nmb_is"]


def test_with_no_price_registered_no_net_figure_is_published(monkeypatch):
    """The guard B11 kept: take the price away and the arm returns to refusing, exactly as it did before a price was sourced."""
    import econ.reproductive_value as rvmod
    monkeypatch.setattr(rvmod, "AVERT_COST_USD", None)
    r = value_carrier_findings(["CFTR"])
    assert r["total_nmb"] is None
    assert r["expected_value"] is None
    assert r["findings"][0]["nmb"] is None
    assert AVERT_COST_UNSOURCED in r["why_no_total"]


def test_the_blocker_names_the_pathway_mix_and_not_just_a_price():
    """What would settle it is not one number. IVF+PGD and forgoing
    conception differ by tens of thousands, and Schofield 2023 does not say
    which produced its 0.667 -- so a single quoted price would not resolve
    this even if one were sourced."""
    assert "WHAT WOULD SETTLE IT" in AVERT_COST_UNSOURCED
    assert "PATHWAY MIX" in AVERT_COST_UNSOURCED
    assert "0.667" in AVERT_COST_UNSOURCED


def test_refusing_a_net_figure_is_not_refusing_to_compute():
    """The benefit half is sourced and is still reported. A None total must
    not read as 'nothing is known here'."""
    r = value_carrier_findings(["CFTR"])
    f = r["findings"][0]
    # was 58,483.43 at WTP $100,000 and 60,048.64 once D-038 moved the QALY term; 61,127.53 with the 2025 list price restated (L2-03)
    assert r["gross_benefit"] == pytest.approx(61_127.53, abs=0.01)
    assert f["gross_benefit"] == pytest.approx(
        f["expected_qaly"] * float(ep.value("wtp_per_qaly")) + f["expected_cost_averted"], abs=0.01)


def test_the_breakeven_decides_the_direction_without_the_price():
    """The `econ/hfe_joint_decision.py` construction, for the same reason:
    a breakeven orders of magnitude above any real price settles the
    decision even though the point estimate is not publishable."""
    r = value_carrier_findings(["CFTR"])
    be = r["breakeven_avert_cost"]["CFTR"]
    # (gross benefit - partner screen) / episodes: was 2,177,536.73, then 2,236,202.77; the restated costs give 2,275,146.18 (L2-03)
    assert be == pytest.approx(2_275_146.18, abs=0.01)
    # A full IVF+PGD cycle is tens of thousands, not millions.
    assert be > 20 * 100_000


def test_the_averting_cost_is_charged_per_episode_not_per_affected_fetus():
    """A couple who choose IVF+PGD pay for it whether or not the conception
    they avoided would have been the one-in-four affected. So the Mendelian
    0.25 and the penetrance weight the BENEFIT and not this cost."""
    f = value_carrier_findings(["CFTR"])["findings"][0]
    assert f["expected_avert_episodes"] == pytest.approx(
        f["p_partner_carrier"] * P_AVERT_GIVEN_SCREENED, abs=1e-9)
    assert f["expected_avert_episodes"] > f["p_affected_child"]


def test_a_different_averting_price_moves_the_net_figure_by_exactly_its_difference():
    """Anti-vacuity: the arithmetic is exercised with prices other than the registered one, and the restored default gives the original figure back."""
    import econ.reproductive_value as rvmod
    f = value_carrier_findings(["CFTR"])["findings"][0]
    orig = rvmod.AVERT_COST_USD
    try:
        rvmod.AVERT_COST_USD = 20_000.0
        r = value_carrier_findings(["CFTR"])
        assert r["total_nmb"] is not None
        assert r["expected_value"] is not None
        assert r["why_no_total"] == ""
        assert r["total_nmb"] == pytest.approx(
            f["gross_benefit"] - COST_PARTNER_SCREEN_USD
            - f["expected_avert_episodes"] * 20_000.0, abs=0.01)
        # And at the breakeven it nets to zero, which is what a breakeven is.
        rvmod.AVERT_COST_USD = f["breakeven_avert_cost"]
        assert value_carrier_findings(["CFTR"])["total_nmb"] == pytest.approx(
            0.0, abs=0.01)
    finally:
        rvmod.AVERT_COST_USD = orig
    assert value_carrier_findings(["CFTR"])["total_nmb"] == pytest.approx(f["nmb"], abs=0.01)


def test_every_source_is_registered():
    r = value_carrier_findings(["CFTR"])
    assert any("36789890" in s for s in r["src"])
    assert any("40240435" in s for s in r["src"])
    assert any("37637488" in s for s in r["src"])
