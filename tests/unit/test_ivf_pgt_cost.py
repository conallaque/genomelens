# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The cost of acting on a carrier result by IVF with preimplantation testing is sourced and charged (route 09, lane B, B11, 2026-11-24).

Before B11 the reproductive arm booked the benefit of averting an affected birth and charged nothing for averting one: the legacy path refused to publish a net figure
(`AVERT_COST_UNSOURCED`) and the canonical records carried the cost as a MISSING placeholder that "overstates net benefit". The price now exists: Combs et al., F&S Reports 2023 (PMID 37719105),
"IVF + PGT-M cost to live birth", 29,609 USD in 2021 dollars, an aggregate of nine published US sources. It is the cost of one use of the averting pathway, an UPPER BOUND for the pathway mix (IVF with
PGT-M is the costliest route and every averting couple is charged it), so every net figure is a LOWER BOUND, and the records say so.

SYNTHETIC records and the engine's own constants; nothing here reads a genome.
"""
from __future__ import annotations

from dataclasses import replace

import pytest

from econ.parameters import currency
from econ.pathways.reproductive import ivf_pgt_cost as ivf
from econ.pathways.reproductive import reproductive_canonical as rc
from econ.pathways.reproductive import reproductive_value as rv

ANCESTRIES = (None, "European", "African American", "East Asian")
GENES = ["CFTR", "GBA", "HEXA", "ASPA", "SMPD1"]


# ── the price ─────────────────────────────────────────────────────────────────────────────────────────────────────────────────────

def test_the_price_is_the_published_figure_restated_with_the_engines_own_index():
    assert ivf.COST_TO_LIVE_BIRTH_2021_USD == 29_609.0 and ivf.CURRENCY_YEAR == 2021 and ivf.JURISDICTION == "US"
    assert round(currency.inflate_usd(29_609.0, 2021), 2) == ivf.COST_PER_USE_USD
    assert ivf.COST_PER_USE_USD > ivf.COST_TO_LIVE_BIRTH_2021_USD


def test_the_source_and_its_tier_are_stated_and_the_notes_carry_no_dollar_sign():
    d = ivf.as_dict()
    assert "PMID:37719105" in d["source"] and "10.1016/j.xfre.2023.06.001" in d["source"] and d["tier"] == "derived_from_published"
    assert any("PMID:21130988" in c for c in d["corroboration"])
    # a quoted figure is written "N USD": the dollar sign is for money this engine computed (test_econ_report scrapes rendered HTML for it)
    for text in (ivf.NOTE, ivf.SOURCE, *ivf.CORROBORATION):
        assert "$" not in text


def test_the_note_says_what_kind_of_number_it_is_so_it_is_used_as_one():
    n = ivf.NOTE
    for needed in ("UPPER BOUND", "LOWER BOUND", "WHAT STAYS UNSOURCED", "insurance coverage is not modeled", "more than three transfers", "59%", "not an estimate of the true spread"):
        assert needed in n, needed


def test_the_range_is_the_sources_own_sensitivity_range_and_is_labeled_that_way():
    lo, hi = ivf.COST_PER_USE_RANGE_USD
    assert lo == pytest.approx(ivf.COST_PER_USE_USD * 0.8, abs=0.01) and hi == pytest.approx(ivf.COST_PER_USE_USD * 1.2, abs=0.01)
    r = ivf.as_dict()["range"]
    assert r["tier"] == "assumption_range" and "sensitivity range" in r["basis"] and (r["low"], r["high"]) == (lo, hi)


# ── the canonical records ───────────────────────────────────────────────────────────────────────────────────────────────────────────

def test_the_component_is_the_same_price_and_the_missing_placeholders_are_gone():
    c = rc._IVF_PGT_USE
    assert c.present_value() == ivf.COST_PER_USE_USD and c.tier is rc.EvidenceTier.DERIVED_FROM_PUBLISHED and c.is_known
    assert c.jurisdiction == "US" and c.currency_year == 2021 and {"PMID:37719105", "PMID:36789890"} <= set(c.source_ids)
    for gene, rec in rc.CANONICAL_RECORDS.items():
        assert rec.acting_costs == (c,), gene
        assert all(d.label != "reproductive_intervention_ivf_pgt" for d in rec.decision_costs), f"{gene}: the MISSING placeholder must not remain beside the real component"


@pytest.mark.parametrize("gene", sorted(rc.CANONICAL_RECORDS))
@pytest.mark.parametrize("ancestry", ANCESTRIES)
def test_every_record_charges_the_price_per_averting_episode_and_nothing_else_moves(gene, ancestry):
    rec = rc.CANONICAL_RECORDS[gene]
    with_cost, without = rec.evaluate(ancestry=ancestry), replace(rec, acting_costs=()).evaluate(ancestry=ancestry)
    carrier, uptake = rec.probability.carrier_freq(ancestry), rec.probability.uptake
    assert with_cost["acting_episodes"] == pytest.approx(carrier * uptake, abs=1e-6)
    assert with_cost["acting_cost"] == pytest.approx(carrier * uptake * ivf.COST_PER_USE_USD, abs=0.01)
    assert without["acting_cost"] == 0.0 and without["acting_components"] == []
    assert without["nmb"] - with_cost["nmb"] == pytest.approx(with_cost["acting_cost"], abs=0.011)
    for k in ("weight", "expected_cost_averted", "expected_qaly", "decision_cost", "cost_pv_per_case", "qaly_pv_per_case", "partner_carrier"):
        assert with_cost[k] == without[k], k                                           # the benefit side and the decision cost are untouched
    (row,) = with_cost["acting_components"]
    assert row["label"] == "reproductive_intervention_ivf_pgt" and row["pv"] == ivf.COST_PER_USE_USD and row["jurisdiction"] == "US"


def test_the_charge_follows_the_ancestry_specific_carrier_frequency_not_a_default():
    hbb = rc.CANONICAL_RECORDS["HBB"]
    high, low = hbb.evaluate(ancestry="African American"), hbb.evaluate(ancestry="European")
    assert high["acting_cost"] / low["acting_cost"] == pytest.approx(0.083 / 0.008, rel=0.02)
    assert high["carrier_freq_is_ancestry_specific"] and low["carrier_freq_is_ancestry_specific"]


def test_the_charge_does_not_depend_on_penetrance_or_the_mendelian_quarter():
    """A couple that averts pays for the pathway whether or not the conception it avoided would have been affected; penetrance and the one in four belong to the benefit."""
    rec = rc.CANONICAL_RECORDS["SERPINA1"]
    lo, hi = rec.evaluate(penetrance=0.3), rec.evaluate(penetrance=0.7)
    assert lo["acting_cost"] == hi["acting_cost"] > 0 and lo["acting_episodes"] == hi["acting_episodes"]
    assert hi["expected_cost_averted"] > lo["expected_cost_averted"]


@pytest.mark.parametrize("gene", sorted(rc.CANONICAL_RECORDS))
def test_every_named_scenario_charges_it_so_each_is_a_lower_bound_on_that_side(gene):
    rec = rc.CANONICAL_RECORDS[gene]
    with_cost, without = rc.scenarios(rec), rc.scenarios(replace(rec, acting_costs=()))
    acting = rec.evaluate()["acting_cost"]
    assert acting > 0
    named = [k for k in with_cost if not k.startswith("_")]
    assert named == ["conservative_published_costs_only", "conservative_plus_qaly", "estimated_net_price_50pct", "upper_list_price"]
    for k in named:
        assert without[k]["nmb"] - with_cost[k]["nmb"] == pytest.approx(acting, abs=0.011), k
    assert "IS charged in every scenario" in with_cost["_range"]["why_no_reference"]
    assert "IVF/PGT intervention cost would lower it" not in with_cost["_range"]["why_no_reference"]


def test_the_waterfall_ends_at_the_records_value_with_the_charge_as_its_last_step():
    rows = rc.waterfall(rc.CFTR_RECORD)
    label, delta, total = rows[-1]
    assert "cost of acting" in label and delta < 0
    assert total == pytest.approx(rc.CFTR_RECORD.evaluate()["nmb"], abs=0.02)
    assert -delta == pytest.approx(rc.CFTR_RECORD.evaluate()["acting_cost"], abs=0.02)


def test_the_arms_own_numbers_are_the_ones_the_tests_above_hold():
    """CFTR, European: the charge is the carrier frequency (0.04) times the averting share (0.667) times the price."""
    r = rc.CFTR_RECORD.evaluate(ancestry="European")
    assert r["acting_cost"] == pytest.approx(0.04 * 0.667 * ivf.COST_PER_USE_USD, abs=0.01)
    assert 0 < r["acting_cost"] < 0.05 * r["expected_cost_averted"], "the charge is small against the benefit, which is why it does not flip the sign for CFTR"


# ── the legacy path ─────────────────────────────────────────────────────────────────────────────────────────────────────────────────

def test_the_legacy_arm_now_registers_the_price_and_publishes_a_net_figure():
    assert rv.AVERT_COST_USD == ivf.COST_PER_USE_USD and rv.AVERT_COST_BASIS == ivf.BASIS
    r = rv.value_carrier_findings(GENES)
    assert r["avert_cost"] == ivf.COST_PER_USE_USD and r["avert_cost_blocker"] == "" and r["why_no_total"] == ""
    assert r["total_nmb"] is not None and r["total_nmb"] == pytest.approx(sum(f["nmb"] for f in r["findings"]), abs=0.02)
    d = r["avert_cost_detail"]
    assert d["cost_per_use"] == ivf.COST_PER_USE_USD and d["tier"] == "derived_from_published" and "UPPER BOUND" in d["note"]
    assert r["avert_cost_basis"] == ivf.BASIS


@pytest.mark.parametrize("gene", GENES)
def test_each_legacy_net_figure_is_gross_less_the_screen_less_episodes_times_the_price(gene):
    (f,) = rv.value_carrier_findings([gene])["findings"]
    assert f["pathway"] == "avert_birth" and f["avert_cost"] == ivf.COST_PER_USE_USD
    assert f["nmb"] == pytest.approx(f["gross_benefit"] - f["partner_screen_cost"] - f["expected_avert_episodes"] * ivf.COST_PER_USE_USD, abs=0.02)
    assert "a lower bound" in f["nmb_is"] and "IVF with PGT-M" in f["nmb_is"]
    assert f["breakeven_avert_cost"] > ivf.COST_PER_USE_RANGE_USD[1], "the decision survives the price even at the top of its own range"


@pytest.mark.parametrize("gene", GENES)
def test_the_legacy_net_figure_carries_its_own_sensitivity_range_around_the_price(gene):
    (f,) = rv.value_carrier_findings([gene])["findings"]
    rng = f["nmb_across_avert_cost_range"]
    base = f["gross_benefit"] - f["partner_screen_cost"]
    assert rng["tier"] == "assumption_range" and rng["low"] < f["nmb"] < rng["high"]
    assert rng["low"] == pytest.approx(base - f["expected_avert_episodes"] * ivf.COST_PER_USE_USD * 1.2, abs=0.02)
    assert rng["high"] == pytest.approx(base - f["expected_avert_episodes"] * ivf.COST_PER_USE_USD * 0.8, abs=0.02)


def test_a_monitored_finding_is_untouched_because_nothing_is_averted():
    (f,) = rv.value_carrier_findings(["HFE"])["findings"]
    assert f["pathway"] == "monitor" and f["avert_cost"] is None and f["nmb_across_avert_cost_range"] is None
    assert f["breakeven_avert_cost"] is None and "nothing is averted" in f["nmb_is"] and f["nmb"] is not None


def test_with_no_price_registered_the_old_refusal_returns(monkeypatch):
    """The guard is kept: take the price away and the arm publishes no net figure and says why, exactly as before B11."""
    monkeypatch.setattr(rv, "AVERT_COST_USD", None)
    r = rv.value_carrier_findings(["CFTR"])
    assert r["total_nmb"] is None and r["avert_cost"] is None and rv.AVERT_COST_UNSOURCED in r["why_no_total"]
    assert r["avert_cost_blocker"] == rv.AVERT_COST_UNSOURCED and r["avert_cost_detail"] is None
    (f,) = r["findings"]
    assert f["nmb"] is None and f["nmb_across_avert_cost_range"] is None and "not published" in f["nmb_is"]


def test_the_two_paths_charge_the_same_price_per_use():
    """The legacy arm and the canonical records are one price: a gene on either path pays the same per averting episode."""
    assert rv.AVERT_COST_USD == rc._IVF_PGT_USE.present_value() == ivf.COST_PER_USE_USD
