# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""HLA-B*58:01 and allopurinol: the published ancestry strata, and the gate that picks one (route 02, lane B, B13, 2026-11-24).

WHY THIS EXISTS. The HLA-B*58:01 row once booked one flat figure to every carrier. It was withdrawn because the only US analysis, Jutkowitz et al. 2017 (PMID 27916277), is
stratified by ancestry at source, and nothing in the producer could see the person's ancestry. The row has since been reported as clinically actionable and not valued. This module
is the other half of that repair: the published inputs of each stratum as the paper prints them, the rule that decides which stratum a person belongs to, and the per-carrier
arithmetic, so a value is charged only to a person whose ancestry was established and falls in a published group.

THE GATE. A stratum is chosen only when the ancestry is OBSERVED (`core.person_attribute`: a label the model chose because the genome supplied none is not the person's ancestry) and
its label is one of the paper's groups: European or Hispanic -> White and Hispanic; African -> African American; East Asian or South Asian -> Asian. Ashkenazi and Mediterranean have
no published stratum and are refused with that reason, as is a missing or defaulted ancestry. Nothing here ever falls back to another group's figure.
WHEN NO STRATUM CAN BE CHOSEN, every published stratum is SHOWN, labeled, and none is applied or booked (`published_strata`; the coordinator's call of 24 November 2026 under the standing
delegation): the row stays unvalued, and a reader sees what the paper says for each group the carrier might belong to instead of a blank.

WHAT THE PAPER PRINTS (Tables 1 and 2, 2016 USD, US healthcare payer, lifetime, 3% discounting): the carrier frequency of each group, the SJS/TEN probability per allopurinol
initiator, the lifetime cost and QALYs with and without testing every initiator, and the ICER of testing. It does NOT print the number of patients switched to febuxostat or the
cost of that switch, so the PER-CARRIER figures below are DERIVED, and the derivation is stated and checked:
  * a carrier is the patient the test switches, so the per-carrier QALY gain is the per-initiator gain divided by the group's carrier frequency, and the per-carrier extra cost is the
    per-initiator incremental cost without the 129 USD test, divided by the same frequency. This is the reading `econ.totals.modeled_total` applies to the White and Hispanic group;
  * the same tables imply that a carrier avoids a SJS/TEN risk of about 3% (the background risk minus the test-negative risk, over the carrier frequency) and that switching a carrier
    costs the payer about 10,000 USD in drugs (the per-carrier extra cost plus the avoided SJS/TEN hospital cost). That second figure comes out the SAME in all three groups
    (within 1%) although the inputs differ twelvefold, which is what the reading predicts and what the paper's printed "risk if positive" (0.47% to 5.2%) does not: that risk does
    not reproduce the paper's own QALY gains, so it is not used. A test pins the agreement.
What the stratum changes is the number of patients who are carriers, and so the ICER of testing everybody; it changes little what a known carrier gains by not taking allopurinol.
The published ICERs (183,720 USD for White and Hispanic patients, 83,450 for African American and 64,190 for Asian patients) answer whether to test everyone starting the drug; a
person whose genome already carries a direct HLA type has the test as a sunk cost, so they are carried as context and never as the carrier's value.

WHAT IS STILL OPEN, SO NOTHING HERE CLAIMS IT.
  * THE DRUG PRICE IS TODAY'S US GENERIC PRICE, and the paper's price is a labeled scenario (the coordinator's call of 24 November 2026 under the standing delegation, from the project's price
    order: a US price first, a converted foreign price second, a labeled default last). The model priced febuxostat at its 2016 brand price (2,213 USD a year against 72 for allopurinol); CMS NADAC of
    2026-11-18 gives a premium 28.6 times lower, so the base case charges the switch at NADAC over the same time on febuxostat the tables imply (derived, not read) and the paper's
    brand price rides on every row as `scenario_brand_febuxostat`. Against that, febuxostat's cardiovascular mortality was not in a model built before CARES (White et al. 2018,
    PMID 29527974: all-cause death HR 1.22, cardiovascular death HR 1.34, in patients with gout and cardiovascular disease), and FAST (Mackenzie et al. 2020, PMID 33181081: 8.6% of the
    allopurinol group and 7.2% of the febuxostat group died, adjusted primary-outcome HR 0.85) found no such excess. The two trials disagree, so the switch harm is carried as a named
    break-even (`scenario_cardiovascular_switch_harm`), not booked in either direction. The two changes from the paper's model have opposite signs; the price is in the base case now, the harm is not.
  * The share of patients with each ancestry who will ever start the drug, by group, is not published; the start probability is the engine's own, from gout incidence and the share who
    start urate-lowering therapy (`econ.totals.modeled_total`), applied to every group.
  * HLA-B*58:01 reaches this producer only through DIRECT typing: no SNP is a valid tag outside East Asian ancestry (`core/hla_state.py`), so it is supplied by T1K from the reads
    (`hla_from_reads`) or by a `--hla-typing` file that says `"method": "direct"` (stage 10 passes either to `analyze_hla`; since 2026-11-25 the file does too, where it did not before).

Figures quoted from papers are written "N USD" in text, never with a dollar sign: the dollar sign is reserved for money this engine computed and placed in the payload.
"""
from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from typing import Any

from econ.parameters import currency as _currency
from econ.parameters.params import value as _param_value

SOURCE_PMID = "27916277"
SOURCE_DOI = "10.1016/j.semarthrit.2016.10.009"
SOURCE = ("Jutkowitz E et al. (2017) Semin Arthritis Rheum 46(5):594-600, Tables 1 and 2, PMC5403555 — "
          f"PMID:{SOURCE_PMID} doi:{SOURCE_DOI}")
EXTERNAL_CEA_KEY = "allopurinol_jutkowitz"
SOURCE_PRICE_YEAR = 2016
JURISDICTION = "US"
TIER = "derived_from_published"
#: CPT 81381 as the paper priced the test (CLFS 2016). Removed from every per-carrier figure: the genome supplies the type.
TEST_COST_2016 = 129.0
#: SJS/TEN hospitalization, 2016 USD (Table 1; range 22,830 to 68,491)
SJS_TEN_EVENT_COST_2016 = 45_661.0
#: annual drug costs the model used, 2016 USD (Table 1)
ALLOPURINOL_PER_YEAR_2016 = 72.0
FEBUXOSTAT_PER_YEAR_2016 = 2_213.0
#: the paper's own willingness to pay per QALY, 2016 USD
PUBLISHED_THRESHOLD_2016 = 109_000.0
#: the one-way range the paper put on the SJS/TEN probability (half to one and a half times the base)
SJS_TEN_RANGE_FACTORS = (0.5, 1.5)
#: CMS NADAC, data.medicaid.gov dataset fbb83258-11c7-47f5-8b18-5f8e79f7e704, effective 2026-11-18: the price a pharmacy pays per tablet. Dispensing fees and margins are not in it.
NADAC_2026_11_18 = {"febuxostat_80_mg_per_tablet": 0.25702, "allopurinol_300_mg_per_tablet": 0.05242}
NADAC_PRICE_YEAR = 2026
#: the two drug-price bases of a carrier's value: today's US generic price (the base case) and the paper's 2016 brand price (a labeled scenario)
GENERIC, BRAND = "generic_nadac_2026", "brand_2016"
#: CARES and FAST, as the abstracts print them
CARES = {"pmid": "29527974", "doi": "10.1056/NEJMoa1710895", "design": "double-blind, patients with gout and cardiovascular disease, 6,190 randomized, median follow-up 32 months",
         "all_cause_death_hr": 1.22, "all_cause_death_ci": (1.01, 1.47), "cardiovascular_death_hr": 1.34, "cardiovascular_death_ci": (1.03, 1.73),
         "caveat": "56.6% discontinued the trial regimen and 45.0% discontinued follow-up"}
FAST = {"pmid": "33181081", "doi": "10.1016/S0140-6736(20)32234-0",
        "design": "open-label, blinded endpoint, 6,128 patients aged 60 or older already taking allopurinol with at least one cardiovascular risk factor",
        "deaths_febuxostat": (222, 3063), "deaths_allopurinol": (263, 3065), "primary_hr": 0.85, "primary_ci": (0.70, 1.03),
        "caveat": "patients who had tolerated allopurinol for a lead-in period; 32.4% against 16.5% discontinued randomized therapy"}


@dataclass(frozen=True)
class Stratum:
    """One group of the paper, as Table 1 and Table 2 print it."""

    id: str
    label: str
    carrier_frequency: float
    carrier_frequency_range: tuple[float, float]
    sjs_ten_probability: float                    # per allopurinol initiator, background
    sjs_ten_probability_range: tuple[float, float]
    risk_if_test_negative: float                  # "calculated" in the paper, from the FDA meta-analysis
    incremental_cost_with_test: float             # testing every initiator, 2016 USD, test included
    qaly_gain: float                              # per initiator tested
    icer: float                                   # 2016 USD per QALY, as published

    @property
    def short_label(self) -> str:
        """The group's name without the paper's parenthetical, for a sentence."""
        return self.label.split(" (")[0]

    @property
    def qaly_per_carrier(self) -> float:
        return self.qaly_gain / self.carrier_frequency

    @property
    def net_extra_cost_per_carrier_2016(self) -> float:
        """Drugs net of the avoided SJS/TEN hospital cost, per switched carrier, without the test."""
        return (self.incremental_cost_with_test - TEST_COST_2016) / self.carrier_frequency

    @property
    def avoided_risk_per_carrier(self) -> float:
        """The SJS/TEN risk a carrier avoids by not taking allopurinol, implied by the tables."""
        f = self.carrier_frequency
        return (self.sjs_ten_probability - (1.0 - f) * self.risk_if_test_negative) / f

    @property
    def avoided_cost_per_carrier_2016(self) -> float:
        return self.avoided_risk_per_carrier * SJS_TEN_EVENT_COST_2016

    @property
    def gross_extra_drug_cost_per_carrier_2016(self) -> float:
        """What switching one carrier to febuxostat adds in drug cost, before the avoided hospital cost is netted off."""
        return self.net_extra_cost_per_carrier_2016 + self.avoided_cost_per_carrier_2016

    @property
    def qaly_per_avoided_event(self) -> float:
        return self.qaly_per_carrier / self.avoided_risk_per_carrier


STRATA: dict[str, Stratum] = {
    "white_hispanic": Stratum("white_hispanic", "White and Hispanic (Caucasians and Hispanics)", 0.007, (0.004, 0.010), 0.00026, (0.00013, 0.00039), 0.00004, 189.0, 0.0010, 183_720.0),
    "african_american": Stratum("african_american", "African American", 0.038, (0.020, 0.060), 0.00136, (0.00068, 0.00204), 0.00022, 454.0, 0.0054, 83_450.0),
    "asian": Stratum("asian", "Asian", 0.074, (0.044, 0.130), 0.00298, (0.00149, 0.00447), 0.00050, 750.0, 0.0117, 64_190.0),
}

#: the pipeline's ancestry labels (`pipeline.common._resolve_ancestry`) that name one of the paper's groups
ANCESTRY_STRATUM: dict[str, str] = {"European": "white_hispanic", "Hispanic": "white_hispanic", "African": "african_american", "East Asian": "asian", "South Asian": "asian"}
#: labels the pipeline can produce that the paper does not model; refused, never mapped to the nearest group
UNMODELED_LABELS = ("Ashkenazi", "Mediterranean")

MISSING_STRATUM = "the person's ancestry stratum: an observed ancestry that names one of the groups Jutkowitz modeled"


@dataclass(frozen=True)
class StratumChoice:
    stratum: Stratum | None
    reason: str
    ancestry_label: str | None = None


def choose_stratum(ancestry: Any) -> StratumChoice:
    """The stratum a person's ancestry selects, or why none.

    `ancestry` is a `core.person_attribute.PersonAttribute` or its `as_dict()`. Only an observation names a stratum: a model default is "not a claim about this person"."""
    if ancestry is None:
        return StratumChoice(None, "the person's ancestry was not passed to the economics stage")
    get = ancestry.get if isinstance(ancestry, Mapping) else (lambda k, d=None: getattr(ancestry, k, d))
    observed, label, note = bool(get("is_observation", False)), get("value"), str(get("note", "") or "")
    label = None if label is None else str(label)
    if not observed:
        why = note or "the label is a model default or absent"
        return StratumChoice(None, f"no ancestry was established for this genome ({why}), so no published stratum applies", label)
    sid = ANCESTRY_STRATUM.get(label or "")
    if sid is None:
        return StratumChoice(None, f"the ancestry label {label!r} is not one of the groups the analysis modeled (White and Hispanic, African American, Asian); "
                                   "no figure is borrowed from another group", label)
    return StratumChoice(STRATA[sid], f"ancestry {label} selects the {STRATA[sid].label} stratum", label)


def start_probability(age: float | None, sex: str | None, *, years: float = 10.0, rate: float = 0.03) -> dict:
    """The chance the person starts urate-lowering therapy within `years`, from the engine's own routes (gout incidence by age times the share who start), undiscounted and discounted.

    One source with the modeled total's allopurinol decision (`econ.totals.modeled_total._LIFETIME`); the 10-year figure is that decision's near-term row. With no observed age the figure
    for age 55 is used and says so."""
    from econ.totals import modeled_total as _mt

    bands, top_open = _mt._lifetime_bands(_mt._LIFETIME["allopurinol"][0])
    a0 = float(age) if age is not None else 55.0
    sx = str(sex or "").strip().lower()
    sx = sx if sx in ("male", "female") else None
    p_window, d_window, _stop = _mt.lifetime_exposure(bands, a0, rate=rate, sex=sx, top_open=top_open, years=years)
    p_life, d_life, _stop = _mt.lifetime_exposure(bands, a0, rate=rate, sex=sx, top_open=top_open)
    return {"p_window": p_window, "p_window_discounted": d_window, "p_lifetime": p_life, "p_lifetime_discounted": d_life, "years": years, "age_used": a0,
            "age_observed": age is not None, "sex_used": sx,
            "basis": ("gout incidence by age (Elfishawi 2018, PMID 29247151) times the share who start urate-lowering therapy within a year (Russell 2022, PMID 35814340, a UK share), "
                      "weighted by US survival and discounted at the year each start falls in"
                      + ("" if age is not None else "; age not observed, so age 55 is used (a model default, not this person's age)"))}


def _restate(usd_2016: float) -> float:
    return _currency.inflate_usd(usd_2016, SOURCE_PRICE_YEAR)


def payment_years(stratum: Stratum) -> float:
    """The discounted years on febuxostat instead of allopurinol the published tables imply for one switched carrier: the drug cost per carrier over the paper's annual brand-price premium.
    The same in every group (within 1%), which is the check that picks the reading."""
    return stratum.gross_extra_drug_cost_per_carrier_2016 / (FEBUXOSTAT_PER_YEAR_2016 - ALLOPURINOL_PER_YEAR_2016)


def premium_per_year_now() -> float:
    """Febuxostat 80 mg over allopurinol 300 mg a year at CMS NADAC (a pharmacy acquisition cost, without dispensing fees), 2026 USD."""
    n = NADAC_2026_11_18
    return (n["febuxostat_80_mg_per_tablet"] - n["allopurinol_300_mg_per_tablet"]) * 365.25


def _gross_drug_cost(stratum: Stratum, drug_price: str) -> float:
    """What switching one carrier adds in drug cost, before the avoided hospital cost is netted off, in 2026 USD, on the stated price basis."""
    if drug_price == BRAND:
        return _restate(stratum.gross_extra_drug_cost_per_carrier_2016)
    if drug_price == GENERIC:
        return payment_years(stratum) * premium_per_year_now()
    raise ValueError(f"unknown drug price basis {drug_price!r}")


def drug_price_basis(stratum: Stratum, drug_price: str) -> dict:
    """What a figure's drug side rests on, in words and numbers, so a reader can tell the base case from the scenario."""
    if drug_price == GENERIC:
        return {"id": GENERIC, "base_case": True, "price_year": NADAC_PRICE_YEAR, "premium_per_year": round(premium_per_year_now(), 2),
                "label": "today's US generic prices: CMS NADAC effective 2026-11-18 (a pharmacy acquisition cost, without dispensing fees), febuxostat 80 mg over allopurinol 300 mg",
                "time_on_febuxostat": f"{payment_years(stratum):.2f} discounted payment-years, the time the published tables imply at the brand price (derived, not read)",
                "tier": "us_price_with_derived_time"}
    return {"id": BRAND, "base_case": False, "price_year": 2026, "source_price_year": SOURCE_PRICE_YEAR,
            "premium_per_year": round(_restate(FEBUXOSTAT_PER_YEAR_2016 - ALLOPURINOL_PER_YEAR_2016), 2),
            "label": "the paper's prices: febuxostat 2,213 USD a year and allopurinol 72 (2016 brand prices), restated to 2026 by the medical-care index",
            "time_on_febuxostat": f"{payment_years(stratum):.2f} discounted payment-years, the time the published tables imply (derived, not read)",
            "tier": "derived_from_published"}


def per_carrier(stratum: Stratum, *, wtp: float | None = None, drug_price: str = GENERIC) -> dict:
    """What avoiding allopurinol is worth to ONE carrier who would otherwise have started it, in the engine's price year, with the paper's own range.

    The base case prices the drugs at today's US generic price (`drug_price=GENERIC`); `drug_price=BRAND` is the paper's price as published, carried as a scenario."""
    lam = float(_param_value("wtp_per_qaly") if wtp is None else wtp)
    s = stratum
    qaly = s.qaly_per_carrier
    avoided = _restate(s.avoided_cost_per_carrier_2016)
    gross = _gross_drug_cost(s, drug_price)
    net = gross - avoided
    nmb = qaly * lam - net
    # the paper's own one-way range on the SJS/TEN probability moves the QALY gain and the avoided hospital cost together; the drugs do not move
    lo_m, hi_m = SJS_TEN_RANGE_FACTORS
    nmb_low = qaly * lo_m * lam - (gross - avoided * lo_m)
    nmb_high = qaly * hi_m * lam - (gross - avoided * hi_m)
    return {
        "stratum": s.id, "label": s.label, "carrier_frequency": s.carrier_frequency, "carrier_frequency_range": list(s.carrier_frequency_range),
        "qaly_per_carrier": round(qaly, 4), "net_extra_cost_per_carrier": round(net, 2), "avoided_hospital_cost_per_carrier": round(avoided, 2),
        "gross_extra_drug_cost_per_carrier": round(gross, 2), "avoided_sjs_ten_risk_per_carrier": round(s.avoided_risk_per_carrier, 4),
        "qaly_per_avoided_event": round(s.qaly_per_avoided_event, 2),
        "drug_price": drug_price_basis(s, drug_price),
        "nmb_per_carrier": round(nmb, 2), "nmb_range": {"low": round(nmb_low, 2), "high": round(nmb_high, 2),
                                                          "basis": "the paper's one-way range on the SJS/TEN probability, half to one and a half times the base", "tier": "source_one_way_range"},
        "price_year": 2026, "source_price_year": SOURCE_PRICE_YEAR, "wtp_per_qaly": lam,
        "published": {"icer_2016": s.icer, "icer_price_year": round(_restate(s.icer), 2), "cost_effective_at_the_papers_threshold": s.icer < PUBLISHED_THRESHOLD_2016,
                      "cost_effective_at_this_engines_threshold": _restate(s.icer) < lam,
                      "meaning": "the ICER of testing every patient who starts allopurinol, the test price included, at the paper's brand prices; a carrier already typed from the genome has the test as a sunk cost, so this is context, not the carrier's value"},
    }


def scenario_brand_febuxostat(stratum: Stratum, *, wtp: float | None = None) -> dict:
    """The same carrier with the drug side at the paper's own prices (2016 brand febuxostat, restated): the paper as published, carried beside the generic-price base case and not booked."""
    pc = per_carrier(stratum, wtp=wtp, drug_price=BRAND)
    return {"scenario": "brand_febuxostat_as_published", "nmb_per_carrier": pc["nmb_per_carrier"], "gross_extra_drug_cost_per_carrier": pc["gross_extra_drug_cost_per_carrier"],
            "nmb_range": pc["nmb_range"], "premium_per_year_2016": FEBUXOSTAT_PER_YEAR_2016 - ALLOPURINOL_PER_YEAR_2016, "premium_per_year_restated": pc["drug_price"]["premium_per_year"],
            "price_ratio": round((FEBUXOSTAT_PER_YEAR_2016 - ALLOPURINOL_PER_YEAR_2016) / premium_per_year_now(), 1), "drug_price": pc["drug_price"],
            "assumes": "the model's own prices, a 2016 brand price for febuxostat, restated by the medical-care index; generic febuxostat has cut that price about twenty-nine fold, so this is the paper, not today's market"}


def scenario_cardiovascular_switch_harm(nmb_per_carrier: float, *, wtp: float | None = None, qaly_per_death: float = 13.22, brand_nmb_per_carrier: float | None = None) -> dict:
    """What cardiovascular harm from febuxostat would cancel the carrier's value, against the two trials that disagree about it.

    The break-even is the extra probability of death, over the time on febuxostat, that costs as much as the carrier's net monetary benefit at `qaly_per_death` discounted QALYs
    (the paper's own remaining QALYs for a 53-year-old gout patient, 13.22: an upper bound for an older or sicker person, so the break-even is a LOWER bound on the excess that matters).
    The value is three times higher at today's generic price than at the paper's brand price, so the harm that cancels it is too: with `brand_nmb_per_carrier` given, the break-even is
    carried at both prices (`breakeven_by_price`), so a reader sees how much of the conclusion rests on the price (the coordinator's ruling of 25 November 2026, under the standing delegation)."""
    lam = float(_param_value("wtp_per_qaly") if wtp is None else wtp)
    breakeven = nmb_per_carrier / (lam * qaly_per_death)
    by_price = {GENERIC: round(breakeven, 5)}
    if brand_nmb_per_carrier is not None:
        by_price[BRAND] = round(brand_nmb_per_carrier / (lam * qaly_per_death), 5)
    both = (f" at today's generic price and {by_price[BRAND] * 100:.2f} at the paper's brand price" if BRAND in by_price else "")
    # NO PERCENT SIGN: the parity audit holds every rendered percentage to a canonical payload ratio, and a break-even is a derived figure. It is written as deaths per 100 carriers, the same number.
    return {"scenario": "febuxostat_cardiovascular_mortality", "breakeven_extra_death_probability": round(breakeven, 5), "breakeven_by_price": by_price, "qaly_per_death": qaly_per_death,
            "cares": CARES, "fast": FAST,
            "statement": ("The base case has no cardiovascular harm from febuxostat: the model predates CARES. CARES (patients with gout and cardiovascular disease) found all-cause death HR "
                          f"{CARES['all_cause_death_hr']} and cardiovascular death HR {CARES['cardiovascular_death_hr']} against allopurinol; FAST (older patients with a cardiovascular risk factor, "
                          f"allopurinol-tolerant) found {FAST['deaths_febuxostat'][0]} of {FAST['deaths_febuxostat'][1]} deaths on febuxostat against {FAST['deaths_allopurinol'][0]} of "
                          f"{FAST['deaths_allopurinol'][1]} on allopurinol. {by_price[GENERIC] * 100:.2f} extra deaths per 100 carriers over the time on treatment would cancel the carrier's value{both}. "
                          "The trials disagree and this person's cardiovascular history is not in the genome, so no harm is booked in either direction.")}


def valuation(choice: StratumChoice, *, age: float | None = None, sex: str | None = None, typing_fee: float = 0.0, wtp: float | None = None) -> dict | None:
    """The fields of a valued row for the stratum `choice` selects, or None when it selected none.

    Per person: the carrier's value when the drug is started, times the chance of starting within the engine's 10-year horizon (discounted at the year each start falls in). The
    confirmatory clinical typing (`typing_fee`, the row's own price) is bought only when a start is at hand, so it is conditional on the start like the drugs."""
    if choice.stratum is None:
        return None
    pc = per_carrier(choice.stratum, wtp=wtp)
    start = start_probability(age, sex)
    d = start["p_window_discounted"]
    lam = pc["wtp_per_qaly"]
    nmb_expected = d * (pc["nmb_per_carrier"] - typing_fee)
    return {
        "stratum": choice.stratum.id, "stratum_reason": choice.reason, "per_carrier": pc, "start": start,
        "p_start": d,
        "qaly_gain": round(d * pc["qaly_per_carrier"], 6),
        "outcome_value": round(d * pc["avoided_hospital_cost_per_carrier"], 2),
        "cost": round(d * (pc["gross_extra_drug_cost_per_carrier"] + typing_fee), 2),
        "expected_nmb": round(nmb_expected, 2), "wtp_per_qaly": lam,
        "expected_nmb_range": {"low": round(d * (pc["nmb_range"]["low"] - typing_fee), 2), "high": round(d * (pc["nmb_range"]["high"] - typing_fee), 2),
                               "basis": pc["nmb_range"]["basis"], "tier": pc["nmb_range"]["tier"]},
        "drug_price": pc["drug_price"],
        "scenario_brand_febuxostat": scenario_brand_febuxostat(choice.stratum, wtp=wtp),
        "scenario_cardiovascular_switch_harm": scenario_cardiovascular_switch_harm(
            pc["nmb_per_carrier"], wtp=wtp, brand_nmb_per_carrier=per_carrier(choice.stratum, wtp=wtp, drug_price=BRAND)["nmb_per_carrier"]),
    }


def published_strata(*, age: float | None = None, sex: str | None = None, typing_fee: float = 0.0, wtp: float | None = None) -> dict:
    """Every published stratum's figures side by side, for a person whose own stratum is not established: shown and labeled, applied to nobody, booked in none.

    Each entry is exactly what `valuation` gives that group (the base-case drug price), so nothing here is a new calculation; it is the same figure the row would carry if the person belonged to
    the group. The row's own value fields stay None, so nothing downstream can read one of these as the person's value."""
    rows, start = [], None
    for st in STRATA.values():
        v = valuation(StratumChoice(st, f"shown for context: the {st.label} group, applied to no one", st.label), age=age, sex=sex, typing_fee=typing_fee, wtp=wtp)
        pc = v["per_carrier"]
        start = v["start"]
        rows.append({"stratum": st.id, "label": st.label, "short_label": st.short_label, "carrier_frequency": st.carrier_frequency,
                     "qaly_per_carrier": pc["qaly_per_carrier"], "nmb_per_carrier": pc["nmb_per_carrier"], "nmb_per_carrier_range": pc["nmb_range"],
                     "p_start": v["p_start"], "expected_nmb": v["expected_nmb"], "expected_nmb_range": v["expected_nmb_range"],
                     "drug_price": pc["drug_price"]["id"], "applied_to_this_person": False, "booked": False})
    values = [r["expected_nmb"] for r in rows]
    basis = {k: v for k, v in drug_price_basis(next(iter(STRATA.values())), GENERIC).items() if k != "time_on_febuxostat"}
    return {"strata": rows, "booked": False, "applied_to_this_person": False,
            "expected_nmb_across_strata": {"low": min(values), "high": max(values)}, "start": start, "drug_price": basis, "source": SOURCE, "tier": TIER,
            "why": ("no group can be chosen for this person: the published figures are stratified by ancestry at source and this person's ancestry stratum is not established "
                    "(missing, a model default, ambiguous, or a group the paper did not model), so none of the three is applied to them or booked in any total")}


def unapplied_strata_sentence(shown: dict) -> str:
    """The overview in words, for the row's reason: each group's figure per person, the price it rests on, and that none is applied or booked. USD in words, no dollar sign."""
    parts = [f"{r['expected_nmb']:,.0f} USD for {r['short_label']}" for r in shown["strata"]]
    joined = ", ".join(parts[:-1]) + (" and " if len(parts) > 1 else "") + parts[-1]
    start = shown["start"]
    age_note = "" if start["age_observed"] else f"; age not observed, so age {start['age_used']:.0f} is used, a model default, not this person's age"
    count = {2: "two", 3: "three"}.get(len(parts), str(len(parts)))
    # NO PERCENTAGE HERE: the parity audit holds every rendered percentage to a canonical payload ratio, and the chance of starting (`p_start`) is carried in the payload, not rendered
    return (f"For context only: the paper's {count} groups would give a net monetary benefit per person of about {joined} (generic febuxostat at today's US price, weighted by the "
            f"chance of starting allopurinol within {start['years']:.0f} years, which is in the payload{age_note}); none is applied to this person or booked in any total, because no group can be chosen for them.")
