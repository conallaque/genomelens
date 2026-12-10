# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Each attribution payoff is its pathway's own chain, each chain is its sources', and the tables that copy it agree with it.

The four attribution payoffs in econ/attribution_model.py were the pathway formula typed in as constants. When the abacavir pathway's
inputs were checked against Schackman 2008 (AIDS 22(15):2025-33, PMID 18784465, open access PMC2648845) three of them, and the
citation, turned out not to be the source's; on 2026-10-14 the other four pathways were read against theirs and none of their
inputs was either. This holds the payoffs to their pathways, every pathway input to the arithmetic its source supports, and the
production tables that carry the same quantities (econ/health_economics.PGX_ECONOMICS, econ/value_of_information.PGX_CEA) to the
pathways -- with each difference that is allowed declared, and why.
"""
from __future__ import annotations

import pytest

from core.clinical_state import ParameterFit
from econ import attribution_model as am
from econ import pgx_pathways as pp
from econ.health_economics import PGX_ECONOMICS
from econ.intervention_effect import EFFECTS
from econ.parameters import params as _params


def _p(gene):
    return next(x for x in pp.DRUG_GENE_PATHWAYS if x.gene == gene)


_WTP = _params.value("wtp_per_qaly")      # the one threshold, in the price year (2026) dollars (D-038): 118,891.36, was 100,000


def _formula(p, wtp=_WTP):
    return (p.qaly_intervention - p.qaly_comparator) * wtp - (p.cost_intervention - p.cost_comparator)


@pytest.mark.parametrize("pathway,gene", [("cyp2c19_clopidogrel", "CYP2C19"), ("hla_b_5701_abacavir", "HLA-B*57:01"),
                                          ("dpyd_fluoropyrimidine", "DPYD"), ("tpmt_nudt15_thiopurine", "TPMT")])
def test_an_attribution_payoff_is_its_pathway_formula(pathway, gene):
    """The thiopurine attribution is TPMT's chain: NUDT15's effect is not established."""
    assert am.ATTRIBUTIONS[pathway].payoff_if_triggered == pytest.approx(_formula(_p(gene)), abs=0.1)


def test_every_attribution_is_held_to_a_pathway():
    """'Every' means every: no attribution payoff exists without a pathway behind it."""
    assert set(am.ATTRIBUTIONS) == {"cyp2c19_clopidogrel", "hla_b_5701_abacavir", "dpyd_fluoropyrimidine", "tpmt_nudt15_thiopurine"}


def test_the_abacavir_inputs_are_the_sources():
    p = _p("HLA-B*57:01")
    assert p.p_event_given_exposure == 0.479                       # Table 1, confirmed HSR if HLA-B*5701 positive
    weighted_cost = 0.585 * 105 + 0.408 * 3566 + 0.007 * 31999       # severity shares and costs, all from the source
    # Schackman reports 2006 US dollars; every cost is restated to 2024 by CPI-U medical care (review F10, 2026-10-16)
    from econ.currency import inflate_usd
    to_2024 = inflate_usd(1.0, 2006)
    assert p.event_cost == pytest.approx(weighted_cost * to_2024, abs=1) and pp.ABACAVIR_EVENT_COST_2006 == pytest.approx(weighted_cost, abs=0.01)
    derived_qaly = 0.585 * 0.01 / 12 + 0.408 * 0.04 / 12 + 0.007 * (0.18 / 12 + 16.23)
    assert p.qaly_loss_per_event == pytest.approx(derived_qaly, abs=0.001)
    assert p.relative_risk_reduction == EFFECTS["abacavir"].published_rrr == 1.0   # PREDICT-1, 0% vs 2.7%
    # the cost of acting: the confirmatory direct typing a tag-proxy call needs (CLFS 81381, the price the attribution model
    # charges), plus the switch's own drug cost -- $4 a month more for the tenofovir regimen ($1,139 vs $1,135, 2008 prices)
    # over the 7.9 years on first-line treatment, discounted 3% (an annuity on a mean duration, so an approximation)
    from econ.attribution_model import CLFS_2025
    from econ.shared_test_cost import CONFIRMATORY_REQUIRED
    assert "HLA-B*57:01" in CONFIRMATORY_REQUIRED
    annuity = (1 - 1.03 ** -7.9) / 0.03
    # the CY2025 CLFS fee restated to the price year (2026, x1.02149: D-038; it was "already current" when the price year was 2024); the
    # drug difference is 2006 dollars, restated by `to_2024` (which is now the 2006 -> 2026 factor, since inflate_usd defaults to the price year)
    from econ.currency import usd
    assert p.act_cost == pytest.approx(usd(CLFS_2025["81381"][0], 2025) + 4 * 12 * annuity * to_2024, abs=1)
    # and its own harm: treatment-limiting nephrotoxicity in 2.1%, $194 and a mild reaction's decrement (0.01 for a month)
    assert p.switch_harm_cost == pytest.approx(0.021 * 194 * to_2024, abs=0.01)
    assert p.switch_harm_qaly == pytest.approx(0.021 * 0.01 / 12, abs=1e-7)
    assert "AIDS" in p.source and "18784465" in p.source and "cost-saving" not in p.source.replace("Not cost-saving", "")


def test_the_dpyd_inputs_reproduce_brooks_2022():
    """Brooks GA et al., Clin Colorectal Cancer 2022, PMID 35668003, open access: Table 1 and the abstract.

    The event cost and the QALY loss are BACK-SOLVED, so they hold only at exactly this p and rrr: the chain must give the source's
    averted hospitalization cost and QALY gain per identified carrier."""
    p = _p("DPYD")
    assert p.p_event_given_exposure == 0.73                         # grade 3-4 toxicity, variant carrier, standard dose
    assert p.relative_risk_reduction == pytest.approx(1 - 0.39 / 0.73, abs=0.001)
    averted = p.relative_risk_reduction * p.p_event_given_exposure
    from econ.currency import inflate_usd
    assert averted * p.event_cost == pytest.approx((0.297 - 0.188) * 15_524.04 * inflate_usd(1.0, 2020), abs=2)   # Brooks's 2020 USD, restated to 2024 (review F10)
    assert averted * p.qaly_loss_per_event == pytest.approx(0.0038 / (0.063 * 0.99), abs=0.0005)
    assert p.act_cost == 100.0                                      # the declared act cost, not the $174.42 test fee
    assert "35668003" in p.source and "cost-saving" not in p.source.replace("Not cost-saving", "")


def test_the_dpyd_variant_table_is_its_sources_and_brackets_the_single_figure():
    """Lee 2014 (N0147, PMID 25381393) and Lee 2016 (PMID 26658227) for the standard-dose risks, Henricks 2018 (PMID 30348537)
    for the reductions. The pathway's one figure must sit inside what the well-measured variants it reads give."""
    t = pp.DPYD_VARIANT_EFFECTS
    assert t["c.1905+1G>A (DPYD*2A)"]["p_event"] == pytest.approx(0.880, abs=0.001)
    assert t["c.2846A>T (D949V)"]["p_event"] == pytest.approx(0.815, abs=0.001)
    assert t["c.1679T>G (I560S, *13)"]["p_event"] == 0.5 and t["c.1679T>G (I560S, *13)"]["n_carriers_risk"] == 4
    assert t["c.1236G>A / HapB3"]["p_event"] == pytest.approx(0.410, abs=0.001)
    assert t["c.1905+1G>A (DPYD*2A)"]["rrr"] == pytest.approx(1 - 1.31 / 2.87)
    assert t["c.2846A>T (D949V)"]["rrr"] == pytest.approx(1 - 2.00 / 3.11)
    assert t["c.1236G>A / HapB3"]["rrr"] == pytest.approx(1 - 1.69 / 1.72)
    assert t["c.1236G>A / HapB3"]["read_here"], "HapB3 is read since 2026-11-23 (through its exonic tag), so the table says so"
    v = pp.dpyd_variant_payoffs()
    single = _formula(_p("DPYD"))
    assert v["c.2846A>T (D949V)"] < single < v["c.1905+1G>A (DPYD*2A)"]
    assert v["c.1236G>A / HapB3"] < 100, "the dose reduction studied barely moves HapB3"


def test_the_severe_myelosuppression_cost_is_its_sources_and_pairs_only_with_nudt15():
    """Roberts 2025's 23.5% of severe episodes admitted x the 2024 Medicare national average total payment for MS-DRG 809
    ($13,282.31, 9,404 discharges), where drug-induced agranulocytosis with IBD as a CC groups. NUDT15's endpoint is that
    severe one; TPMT's (TOPIC) is a milder laboratory threshold with no known admission share, so it does not take this cost.
    WAS no averted cost for TPMT (2026-10-14). Since 2026-10-15 (the project's rule: everything has a cost) it carries a
    LABELED DEFAULT for managing the milder reaction: one office visit (CPT 99213, $85.37) and two blood counts with draws
    (85025 $7.59 + 36415 $8.49), CY2024 Medicare national average allowed amounts, the counts assumed."""
    # the CY2024 Medicare figures are restated 2024 -> 2026 (x1.05095, D-038): NUDT15 3,121.34 -> 3,280.02, TPMT 117.53 -> 123.52
    from econ.currency import usd
    assert _p("NUDT15").event_cost == pytest.approx(usd(0.235 * 13_282.31, 2024), abs=1)
    assert _p("TPMT").event_cost == pytest.approx(usd(85.37 + 2 * (7.59 + 8.49), 2024), abs=0.005)
    assert PGX_ECONOMICS["TPMT"]["adr_cost"] == _p("TPMT").event_cost
    assert "labeled default" in PGX_ECONOMICS["TPMT"]["adr_cost_label"]
    assert _p("TPMT").event_cost < _p("NUDT15").event_cost, "the milder endpoint must not take the severe episode's cost"
    assert PGX_ECONOMICS["NUDT15"]["adr_cost"] == _p("NUDT15").event_cost
    assert PGX_ECONOMICS["NUDT15"].get("adr_cost_established", True)


def test_the_clopidogrel_base_is_a_lifetime_horizon_and_its_sign_is_a_band():
    """THE BASE CASE MOVED FROM A ONE-YEAR TO A LIFETIME HORIZON ON 2026-10-15 (project-approved). WAS -$3,419, a horizon artifact. The
    event is TAILOR-PCI's composite, so its consequence is the mix of its components (Ingraham 2023 Table 3, control arm, normalized), each
    with its lifetime QALY (Vilain 2026; Limdi's 0.12 decrement for the non-fatal events; stroke 2.0 a labeled default) and its CY2024
    Medicare index-admission cost counted once. The sign is NOT established: the band is laid out by `clopidogrel_lifetime_scenarios`."""
    s = pp.clopidogrel_lifetime_scenarios()
    # 2026 dollars (D-038). Every figure below moved by LEVERAGE, not by one ratio: the QALY term x the threshold (x1.18891), the 2024-dollar costs
    # x1.05095, the 2023-dollar survivor cost x1.0792 -- and the payoff is the difference of large terms, so +139.36 became +698.56. The old figures
    # are in each comment.
    assert s["base_first_event_hr_0_66"] == pytest.approx(_formula(_p("CYP2C19")), abs=0.01) == pytest.approx(698.56, abs=0.01)   # was 139.36
    assert s["events_averted_first_event"] == 0.02006 and s["events_averted_cumulative"] == 0.0273
    # what the sign depends on
    # SIGN CHANGED: -198.44 -> +334.02. The lifetime cost of the added life-years ($147,343, a 2023 figure, now restated 2023 -> 2026, x1.0792,
    # to $159,011) takes 364.54 off the base (it took 337.80 before), and the base rose by 559.20, so the sign no longer flips on it
    assert s["base_counting_survivor_costs"] == pytest.approx(334.02, abs=0.01)
    assert s["base_if_nonfatal_decrement_fades_0_577"] == pytest.approx(-290.85, abs=0.01)  # 0.12 for year one, 0.04 after; was -692.84 (still negative)
    assert s["first_event_hr_0_43_lower_ci"] == pytest.approx(4_258.43, abs=0.01) and s["first_event_hr_1_02_upper_ci"] == pytest.approx(-4_873.40, abs=0.01)   # was 3,171.13 and -4,606.02
    # the cumulative-event analysis is a NAMED SCENARIO, not the effect gate
    assert s["scenario_cumulative_hr_0_61"] == pytest.approx(2_597.86, abs=0.01)                    # was 1,756.90
    assert s["scenario_cumulative_counting_survivor_costs"] == pytest.approx(2_101.74, abs=0.01)    # was 1,297.19
    assert s["cumulative_hr_0_41_lower_ci"] > 0 > s["cumulative_hr_0_89_upper_ci"]
    # the break-even QALY per cardiovascular death FALLS (a higher threshold makes the switch pay at a smaller QALY): 9.85 -> 7.90 and 4.83 -> 3.46
    assert s["break_even_qaly_per_cv_death_first_event"] == 7.9 and s["break_even_qaly_per_cv_death_cumulative"] == 3.46
    # the one-year figure it replaced is recomputable from Limdi's inputs on the same effect
    c = _p("CYP2C19")
    events = c.p_event_given_exposure * c.relative_risk_reduction
    one_year = (events * 0.12 - c.switch_harm_qaly) * 100_000 - (pp.CLOPIDOGREL_ACT_COST_FULL_2016 + pp.CLOPIDOGREL_SWITCH_HARM_COST_2016 - events * 27_840.0)
    assert one_year == pytest.approx(s["one_year_limdi_for_comparison"], abs=0.5) and one_year < 0
    from econ.intervention_effect import EffectGate, gate_for
    assert gate_for("clopidogrel") is EffectGate.EFFECT_NOT_SIGNIFICANT, "the gate is not flipped by the cumulative analysis"


def test_the_clopidogrel_inputs_are_tailor_pci_and_limdi_2020():
    p = _p("CYP2C19")
    # conventional-arm LOF carriers: 5.9% at 12 months as reported, a cumulative rate; the crude 54/946 is 5.7%
    assert p.p_event_given_exposure == 0.059 and 54 / 946 == pytest.approx(0.057, abs=0.0005)
    assert p.relative_risk_reduction == pytest.approx(1 - 0.66)             # HR 0.66, 95% CI 0.43-1.02: not significant
    assert EFFECTS["clopidogrel"].published_rrr is None                     # so the effect registry publishes none
    # THE LIFETIME EVENT (2026-10-15; WAS Limdi Table 2's $27,840 and its one-year 0.12): the composite's components, weighted
    # the CY2024 index-admission cost restated to the price year (2026): 23,847.18 -> 25,062.25 (x1.05095, D-038)
    from econ.currency import usd
    assert p.event_cost == pp.CLOPIDOGREL_COST_PER_EVENT == usd(23_847.18, 2024) == 25_062.25 and p.qaly_loss_per_event == pp.CLOPIDOGREL_QALY_PER_EVENT == 1.9957
    assert sum(v[0] for v in pp.CLOPIDOGREL_COMPONENTS.values()) == 70      # Ingraham 2023 Table 3, control arm: the components overlap
    assert pp.CLOPIDOGREL_COMPONENTS["cv_death"][:2] == (8, 10.46) and pp.CLOPIDOGREL_COMPONENTS["mi"][1] == pytest.approx(0.12 * 14.12, abs=0.001)
    assert pp.CLOPIDOGREL_ACT_COST_FULL_2016 == 12 * (360 - 10)             # ticagrelor less generic clopidogrel, per month, Limdi's 2016 dollars
    from econ.currency import inflate_usd
    assert pp.CLOPIDOGREL_ACT_COST_FULL == pytest.approx(4_200 * inflate_usd(1.0, 2016), abs=0.01)   # restated to 2024 (review F10)
    assert p.act_cost == pp.CLOPIDOGREL_ACT_COST == round(pp.CLOPIDOGREL_ACT_COST_FULL * 764 / 903, 2)   # intention-to-treat: TAILOR-PCI's carriers took it 764/903
    # the switch's own harm: TAILOR-PCI's carriers bled 1.9% vs 1.6%; each bleed costed and valued from Limdi Table 2, weighted
    # by its annual major-extracranial (0.023) and minor (0.02) risks
    major = 0.023 / (0.023 + 0.02)
    per_bleed_cost = major * 10_120 + (1 - major) * 79
    per_bleed_qaly = major * 0.2 * 14 / 365 + (1 - major) * 0.2 * 2 / 365
    assert pp.CLOPIDOGREL_SWITCH_HARM_COST_2016 == pytest.approx((0.019 - 0.016) * per_bleed_cost, abs=0.01)   # Limdi's 2016 dollars
    assert p.switch_harm_cost == pytest.approx(pp.CLOPIDOGREL_SWITCH_HARM_COST_2016 * inflate_usd(1.0, 2016), abs=0.01)   # restated to 2024 (review F10)
    assert p.switch_harm_qaly == pytest.approx((0.019 - 0.016) * per_bleed_qaly, abs=1e-7)
    assert "32840598" in p.source and "32042096" in p.source and "paywalled" in p.source
    # WAS < 0 ("counted with the drug-cost difference, the switch does not pay at $100,000/QALY"), true on a one-year horizon only
    # was 139.36 ("marginally"): +698.56 in 2026 dollars (leverage: see the lifetime-horizon test), still positive, and the sign is still not established
    assert _formula(p) == pytest.approx(698.56, abs=0.01), "on the lifetime event the switch pays; the sign is not established"


def test_the_thiopurine_genes_are_separate_and_nudt15_is_unpriced():
    tp, nu = _p("TPMT"), _p("NUDT15")
    assert tp.p_event_given_exposure == 0.229                                # TOPIC control-arm carriers
    assert tp.relative_risk_reduction == EFFECTS["thiopurines_azathioprine_6_mercaptopurine"].published_rrr == 0.89
    roberts = 0.765 * 0.292 * 38.5 / 365 + 0.235 * (0.70 * 7 / 365 + 0.292 * 31.5 / 365)
    assert tp.qaly_loss_per_event == nu.qaly_loss_per_event == pytest.approx(roberts, abs=0.001)
    from econ.currency import usd
    assert tp.event_cost == usd(117.53, 2024) == 123.52   # (117.53 in 2024 dollars, x1.05095) TOPIC's milder endpoint: a labeled default (NUDT15's severe one is $3,121); WAS 0.0
    assert nu.p_event_given_exposure == pytest.approx(27 / 239, abs=0.001)   # Roberts 2025, severe myelosuppression
    assert nu.parameter_fit is ParameterFit.MISSING and nu.relative_risk_reduction == 0.0
    assert "Relling" not in tp.source and "Relling" not in nu.source         # a dosing guideline is no economic source
    assert tp.economic_benefit_id == nu.economic_benefit_id


def test_every_pathway_states_its_switch_harm():
    """The project's rule (2026-10-01): a switch's own harms and costs count, and a row must state them even when zero -- a
    silent zero and a measured or assumed one read the same on a page."""
    for p in pp.DRUG_GENE_PATHWAYS:
        assert p.switch_harm_cost >= 0 and p.switch_harm_qaly >= 0, p.gene
        assert len(p.switch_harm_basis.strip()) > 20, p.gene
        if p.switch_harm_cost == 0 and p.switch_harm_qaly == 0:
            assert any(w in p.switch_harm_basis for w in ("Zero", "Not priced")), p.gene
    assert "ASSUMPTION" in _p("DPYD").switch_harm_basis      # Brooks assumes it; nobody measured it


def _priced():
    return [p for p in pp.DRUG_GENE_PATHWAYS if p.parameter_fit.supports_value_alone]


@pytest.mark.parametrize("gene", ["CYP2C19", "HLA-B*57:01", "DPYD", "TPMT"])
def test_one_payoff_across_registry_gateway_and_attribution(gene):
    """THE IDENTITY, in one place. The decision registry builds its arms from the raw fields and the gateway from the pathway's
    properties; when the switch harm entered one and not the other, the two would have reported different payoffs for one
    decision. Every surface must give the pathway's own formula."""
    from core.clinical_state import PathwayOwner
    from core.hla_state import HlaTypingMethod, resolve_hla_state
    from core.use_context import EMPTY_CONTEXT
    from econ.decision_registry import pgx_decisions
    from econ.gateway import resolve_economic_pathway
    p = _p(gene)
    phen = ("POSITIVE for HLA-B*57:01 tag" if gene.startswith("HLA") else "Poor Metabolizer (PM)")
    d = next(x for x in pgx_decisions({gene: phen}, currently_exposed=(p.drug,))
             if x.decision_id == f"pgx:{gene}:{p.drug}")
    assert d.action_value == pytest.approx(_formula(p), abs=0.01), "registry"
    if gene.startswith("HLA"):      # typed directly, so its identity is verified and the payoff is reported
        finding = resolve_hla_state(gene, present=True, typing_method=HlaTypingMethod.DIRECT)["finding"]
    else:
        from pgx.state import resolve_pgx_state
        finding = resolve_pgx_state(gene, diplotype="*2/*2", phenotype=phen, callset="synthetic").finding
    r = resolve_economic_pathway(finding, pp.spec_for(p), context=EMPTY_CONTEXT, evaluating_route=PathwayOwner.PGX)
    assert r.conditional.value_if_triggered == pytest.approx(_formula(p), abs=0.01), "gateway"
    att = {"CYP2C19": "cyp2c19_clopidogrel", "HLA-B*57:01": "hla_b_5701_abacavir", "DPYD": "dpyd_fluoropyrimidine",
           "TPMT": "tpmt_nudt15_thiopurine"}[gene]
    assert am.ATTRIBUTIONS[att].payoff_if_triggered == pytest.approx(_formula(p), abs=0.1), "attribution"


def test_the_identity_covers_every_priced_pathway():
    assert {p.gene for p in _priced()} == {"CYP2C19", "HLA-B*57:01", "DPYD", "TPMT"}


# ── the tables that carry the same quantities ──────────────────────────────

#: pathway field -> PGX_ECONOMICS field, where the two MEAN the same thing.
_SAME = {"p_event_given_exposure": "p_adr", "relative_risk_reduction": "rrr", "event_cost": "adr_cost",
         "qaly_loss_per_event": "qaly_gain", "population_p_rx": "p_rx"}

#: Differences allowed, and why. Nothing else may differ.
_ALLOWED = {
    # PGX_ECONOMICS carries TPMT's measured 0.89 for NUDT15 as a labeled research gap (econ/pgx_value_qualification.py: absence
    # of a measurement is not a measured null); the pathway, an evidence surface, marks the parameter MISSING and holds 0.0.
    ("NUDT15", "relative_risk_reduction"),
}


@pytest.mark.parametrize("gene", ["CYP2C19", "HLA-B*57:01", "TPMT", "NUDT15"])
def test_the_production_table_carries_the_pathway_figures(gene):
    p, e = _p(gene), PGX_ECONOMICS[gene]
    differs = {(gene, f) for f, g in _SAME.items() if getattr(p, f) != pytest.approx(e[g])}
    assert differs == {x for x in _ALLOWED if x[0] == gene}


def test_the_production_cost_field_is_a_test_price_not_the_act_cost():
    """`cost` in PGX_ECONOMICS is what `shared_test_cost.pgx_booking` allocates -- a test price -- while the pathway's `act_cost` is
    the cost of acting. They differ by design, and for clopidogrel by the whole drug-cost difference of switching."""
    # the act cost is Limdi's 2016 $4,200 x 85% intention-to-treat, restated to the price year (2026): 4,321.13 -> 4,541.31 (x1.05095)
    assert PGX_ECONOMICS["CYP2C19"]["cost"] == 250 and _p("CYP2C19").act_cost == pp.CLOPIDOGREL_ACT_COST == 4_541.31


def test_dpyd_has_a_production_row_and_it_is_the_pathways():
    """WAS `test_dpyd_has_no_production_row` (the effect registry had not reviewed DPYD). The author approved a production row on
    2026-10-15 once a sourced effect and utility existed (Brooks 2022): every figure is the pathway's own."""
    e, p = PGX_ECONOMICS["DPYD"], _p("DPYD")
    assert (e["p_adr"], e["rrr"], e["adr_cost"], e["qaly_gain"], e["p_rx"]) == (
        p.p_event_given_exposure, p.relative_risk_reduction, p.event_cost, p.qaly_loss_per_event, p.population_p_rx)


def test_the_cea_resolution_records_the_live_production_values():
    """`KEYS` records what the other registry holds so a divergence is visible where it is consumed. Typed in, it went stale: it
    recorded 0.50 for abacavir's utility long after the production table had moved. Held to the live table here."""
    from econ.pgx_cea_resolution import KEYS
    for key, gene in (("HLA-B*57:01/abacavir", "HLA-B*57:01"), ("CYP2C19/clopidogrel", "CYP2C19"),
                      ("TPMT-NUDT15/thiopurine", "TPMT")):
        assert KEYS[key].qaly_other_registry == PGX_ECONOMICS[gene]["qaly_gain"], key
        assert KEYS[key].cost_other_registry == PGX_ECONOMICS[gene]["adr_cost"], key


def test_no_value_of_information_key_prices_on_figures_its_pathway_contradicts():
    """`PGX_CEA` was not synced on 2026-10-14 because nothing reads it into a price: every key is refused. The moment one becomes
    priceable, its probability, effect, event cost and utility must first equal its pathway's."""
    from econ.pgx_cea_resolution import KEYS, priceable
    from econ.value_of_information import PGX_CEA
    gene = {"HLA-B*57:01/abacavir": "HLA-B*57:01", "CYP2C19/clopidogrel": "CYP2C19", "TPMT-NUDT15/thiopurine": "TPMT",
            "DPYD/fluoropyrimidine": "DPYD"}
    for key in KEYS:
        if not priceable(key)[0] or key not in gene:
            continue
        p, c = _p(gene[key]), PGX_CEA[key]
        assert (c["p_adr"], c["rrr"], c["adr_cost"], c["qaly"]) == pytest.approx(
            (p.p_event_given_exposure, p.relative_risk_reduction, p.event_cost, p.qaly_loss_per_event)), key
