# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The one defensible economic link from ROH: the carrier-panel prior and, since decision D-036, its value.

Runs of homozygosity name a real decision (buy an expanded / ancestry-matched carrier panel, or a minimal one). Until
2026-11-06 the link carried no dollar figure; the author then asked for a valuation ("as a health economist we are supposed
to put a valuation behind it"). The contracts these tests defend now:

* the tier, recommendation and rationale stay categorical: the money lives only in `valuation`, which is labeled
  hypothetical, carries its caveat and is in no total;
* the value is on the panel decision, not a risk to children; no per-person risk figure is derived from F_ROH, and the
  one risk figure shown (related parents, Sheridan 2013) is conditional on a partner's relationship (D-037);
* an unassessed scan has no tier and no F_ROH, and its valuation is the population expectation.
"""
from __future__ import annotations

from econ import value_of_information as voi


def _roh(f_roh=0.0, f_long=0.0, n_long=0, tier="no_recent_relatedness"):
    return {"f_roh": f_roh, "f_roh_long": f_long, "n_long": n_long,
            "context_tier": tier}


# ── the valuation contract (decision D-036) ──────────────────────────────────

def test_money_lives_only_in_the_labeled_valuation():
    for r in (_roh(), _roh(0.02), _roh(0.06, 0.05, 4, "first_cousin_or_closer")):
        out = voi.assess_carrier_panel_prior(r)
        bad = [k for k in out if k != "valuation"
               and any(s in k.lower() for s in ("cost", "value", "usd", "dollar", "nmb", "price", "saving", "benefit",
                                                "icer", "qaly"))]
        assert not bad, f"monetary-looking field(s) outside the valuation: {bad}"
        assert not [k for k, v in out.items() if k != "valuation" and isinstance(v, int | float)
                    and not isinstance(v, bool) and v > 100]
        val = out["valuation"]
        assert val["label"] == "Hypothetical, based on assumptions" and "not clinically supported" in val["caveat"]
        assert val["in_totals"] is False


def test_monetized_flag_is_true_and_explained():
    out = voi.assess_carrier_panel_prior(_roh(0.03))
    assert out["monetized"] is True
    assert "parents' relatedness" in out["valuation_note"] and "hypothetical" in out["valuation_note"]


def test_the_value_rises_with_the_tier_and_is_zero_where_roh_changes_nothing():
    none, founder, recent = (voi.assess_carrier_panel_prior(r)["valuation"]
                             for r in (_roh(0.002), _roh(0.030), _roh(0.06, 0.05, 4)))
    assert none["roh_value"] == 0.0 < founder["roh_value"] < recent["roh_value"]
    assert none["panel_net"] < 0          # an expanded panel does not pay for itself on yield alone at US prices


def test_no_per_person_risk_figure_is_derived_from_f_roh():
    # D-037 shows the published risk for related parents; it is conditional on a partner, so it must not move with the
    # person's own F_ROH, and nothing else in the result may be a risk figure.
    outs = [voi.assess_carrier_panel_prior(r) for r in (_roh(0.002), _roh(0.03), _roh(0.06, 0.05, 4), None)]
    assert not [k for o in outs for k in o if "risk" in k.lower()]
    assert not [k for o in outs for k in o["valuation"] if "risk" in k.lower()]
    rows = [o["valuation"]["partner_relationship"] for o in outs]
    assert all(r == rows[0] for r in rows)


# ── tiering behavior ────────────────────────────────────────────────────────

def test_outbred_profile_recommends_no_change():
    out = voi.assess_carrier_panel_prior(_roh(0.002))
    assert out["available"] and out["tier"] == "none"


def test_threshold_clears_the_observed_outbred_range():
    # CALIBRATION GUARD. Eleven real public genomes (PGP Harvard) measured
    # F_ROH 0.0113-0.0161 with zero long runs. An earlier 0.010 cutoff fired on
    # all eleven, making the founder tier meaningless. The threshold must stay
    # above that observed range or the recommendation becomes universal.
    assert voi.ROH_FOUNDER_F_THRESHOLD > 0.0161, (
        "threshold has dropped back into the ordinary outbred range")


def test_observed_outbred_values_do_not_trigger_founder_tier():
    for f_roh in (0.01134, 0.01243, 0.01388, 0.01485, 0.01614):   # real samples
        out = voi.assess_carrier_panel_prior(_roh(f_roh))
        assert out["tier"] == "none", f"F_ROH {f_roh} should not flag founder"


def test_founder_background_is_distinguished_from_recent_relatedness():
    # High total burden but NO long runs -> founder tier, not "recent".
    founder = voi.assess_carrier_panel_prior(_roh(0.030, 0.0, 0))
    assert founder["tier"] == "founder"
    assert "related" not in founder["recommendation"].lower()
    # Long runs present -> recent tier.
    recent = voi.assess_carrier_panel_prior(_roh(0.055, 0.050, 4))
    assert recent["tier"] == "recent"


def test_long_roh_dominates_even_at_modest_total_burden():
    out = voi.assess_carrier_panel_prior(_roh(0.009, 0.008, 1))
    assert out["tier"] == "recent"


def test_every_tier_names_the_decision_and_cites_a_source():
    for r in (_roh(0.001), _roh(0.03), _roh(0.06, 0.05, 3)):
        out = voi.assess_carrier_panel_prior(r)
        assert "panel" in out["decision"].lower()
        assert "Kirin" in out["src"]
        assert len(out["rationale"]) > 80


def test_founder_tier_does_not_imply_parental_relatedness():
    # The false positive the old blended-F_ROH tiers produced.
    out = voi.assess_carrier_panel_prior(_roh(0.030, 0.0, 0))
    assert "says nothing about" in out["rationale"].lower()


# ── degradation ──────────────────────────────────────────────────────────────

def test_missing_or_unavailable_roh_degrades_cleanly():
    for r in (None, {}, {"context_tier": "unavailable"}):
        out = voi.assess_carrier_panel_prior(r)
        assert out["available"] is False
        assert "tier" not in out and "f_roh" not in out
        assert out["valuation"]["assessed"] is False and out["valuation"]["tier"] is None


# ── integration with the economic model ──────────────────────────────────────

def _econ():
    return {"findings_with_economics": [
        {"finding": "CYP2C19 poor metabolizer", "category": "Pharmacogenomics",
         "confidence": "high", "outcome_value": 5000, "qaly_gain": 0.3}]}


def test_panel_prior_is_attached_to_the_voi_result():
    r = voi.analyze_value_of_information(_econ(), None, None,
                                         roh_result=_roh(0.03), n_mc=200, seed=1)
    assert r["carrier_panel_prior"]["available"] is True
    assert r["carrier_panel_prior"]["tier"] == "founder"


def test_panel_prior_does_not_change_any_dollar_total():
    kw = dict(economics_result=_econ(), clinical_variants_result=None,
              novel_variants_result=None, n_mc=600, seed=5)
    without = voi.analyze_value_of_information(**kw)
    with_roh = voi.analyze_value_of_information(
        roh_result=_roh(0.06, 0.05, 4), **kw)
    for key in ("voi_expost_point", "voi_expost_mean", "marginal_chip_to_wgs",
                "chip_value_point", "n_findings"):
        assert without.get(key) == with_roh.get(key), (
            f"{key} changed when ROH was supplied — the prior must be "
            f"qualitative and must not enter any total")


def test_panel_prior_stays_out_of_the_nmb_table():
    r = voi.analyze_value_of_information(_econ(), None, None,
                                         roh_result=_roh(0.06, 0.05, 4),
                                         n_mc=200, seed=1)
    labels = " ".join(row["label"].lower() for row in r["nmb_rows"])
    assert "homozygosity" not in labels and "roh" not in labels.split()


def test_missing_roh_does_not_break_the_model():
    r = voi.analyze_value_of_information(_econ(), None, None, n_mc=200, seed=1)
    assert r["available"] is True
    assert r["carrier_panel_prior"]["available"] is False
    assert r["fully_computed"] is True     # absent ROH is not a degradation
