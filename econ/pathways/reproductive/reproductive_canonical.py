# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Canonical, componentized reproductive/carrier economics.

## Why this module replaces three overlapping ones

Three tables priced the same or closely related affected-child outcome:

* `health_economics._AFFECTED_CHILD_COST` -- $300,000 for CF, no citation, no
  currency year, no discounting, and an uncited $150,000 generic default behind
  eight named entries. **Dead code**: its consumer coerces
  `child_clinical_risk` with `float(str(x))`, while `family_planning` emits a
  `(low, high)` tuple, so every recessive record raises ValueError and is
  skipped. Verified against a live CFTR carrier: one `recessive_item` in,
  zero records out.
* `health_economics.CARRIER_ECONOMICS[...].outcome_affected` -- $300,000 for CF,
  documented as "lifetime value of the averted outcome for ONE affected
  person". Byte-identical to the row above with no shared citation, which is
  what copying looks like. Its `src` names Middleton 2019 (Trikafta) while the
  magnitude is pre-Trikafta -- and Trikafta alone costs about $300,000 A YEAR.
* `reproductive_value.AVERTED_OUTCOMES` -- $7,718,929 for CF. Cited and
  discounted, but **modulator acquisition ONLY**. It omits disease management
  and supportive care entirely, so it is simultaneously 25.7x larger than the
  others and incomplete on scope.

The lesson is that a single "affected child value" cannot be audited. Each
component has its own construct, probability basis, citation, currency year and
discount treatment, and collapsing them hides exactly the errors above.

## The optimization this module serves

Maximum DEFENSIBLE captured value. That cuts both ways and the second direction
matters more here: hunting undervaluation is as much the job as hunting
overvaluation. Two components were missing entirely from the largest table, and
adding them RAISES the result. A component is not omitted because including it
increases the number, and a lower estimate is not preferred merely for being
conservative. But every component must be evidence-supported, non-overlapping,
and labeled with what it rests on. `None` is a legitimate value; an invented
number is not.

## The probability tree, written out

For a tested individual already known to carry a recessive pathogenic variant,
the expected value of one averted affected birth is

    E[X] = P(partner carrier)
         x P(affected genotype | both carriers)      = 0.25, Mendelian
         x P(clinical disease | affected genotype)   = penetrance
         x P(outcome averted | at-risk couple found) = uptake cascade
         x X                                          for X in {cost, QALY, LY}

P(tested individual carrier) is 1.0 by conditioning -- they have been found.
P(conception) is deliberately NOT modeled: the whole arm is already reported
as conditional on planning a pregnancy, so folding in a fertility probability
would double-discount the same condition.

**The same weight applies to every X.** The old `_ACC` path weighted cost by
`p_carrier x p_child` and QALYs by `p_child` alone, in the same record, which
inflated the implied QALY value by `1/p_carrier` -- 25x at a 4% carrier
frequency. Cost and health arise from one event and take one probability.
"""

from __future__ import annotations

# Restructure Phase 5: `econ.reproductive_canonical` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402

if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.reproductive_canonical"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "reproductive_canonical", _sys.modules[__name__])

from dataclasses import dataclass, field
from enum import Enum

from econ.parameters import currency as _currency
from econ.parameters.params import value as _param_value
from econ.pathways.reproductive import ivf_pgt_cost as _ivf


class PriceBasis(str, Enum):
    LIST = "list"
    ESTIMATED_NET = "estimated_net"
    OBSERVED = "observed"
    PUBLISHED_COST = "published_cost"
    UNKNOWN = "unknown"


class EvidenceTier(str, Enum):
    PUBLISHED_CUA = "published_cua"
    PUBLISHED_COST_OF_ILLNESS = "published_cost_of_illness"
    PUBLISHED_LIST_PRICE = "published_list_price"
    DERIVED_FROM_PUBLISHED = "derived_from_published"
    ASSUMPTION = "assumption"
    MISSING = "missing"


#: Components that exist to AUDIT a cost rather than to charge one. They are
#: excluded from every total. Without this a cross-check would be summed and
#: the arm would pay twice for the same resource -- a cross-check that
#: inflates the thing it was added to measure is worse than no cross-check.
_CROSSCHECK_LABELS = frozenset({"partner_carrier_screening_us_crosscheck"})


@dataclass(frozen=True)
class CostComponent:
    """One cost stream, with everything needed to audit it.

    `annual_usd` with `years` is a recurring stream discounted as an annuity;
    `one_time_usd` is charged at face value. A component with both None is a
    KNOWN GAP and is reported in `missing_components`, never silently zero --
    zero and unknown are different claims and only one of them is honest.
    """
    label: str
    annual_usd: float | None = None
    years: int | None = None
    one_time_usd: float | None = None
    #: Years from birth before this stream starts. Non-zero lets an
    #: age-structured source be modeled faithfully instead of being flattened
    #: into one average. PKU is the case that forced it: costs are $19,057/yr
    #: to age 11, $54,147 for 12-17, $40,705 thereafter (PMID:31660292), so a
    #: level annuity would charge the expensive adult years from birth and
    #: OVERSTATE present value -- an error in the unsafe direction.
    start_year: int = 0
    currency_year: int | None = None
    source_ids: tuple[str, ...] = ()
    tier: EvidenceTier = EvidenceTier.MISSING
    price_basis: PriceBasis = PriceBasis.UNKNOWN
    jurisdiction: str = ""
    notes: str = ""

    @property
    def is_known(self) -> bool:
        return self.annual_usd is not None or self.one_time_usd is not None

    @property
    def restatement_factor(self) -> float:
        """From `currency_year` US dollars to the price year's, by CPI-U medical care (decision D-038); 1.0 for a component that
        states no price year (an assumption typed without one is carried as typed). The year was stored and never applied until
        2026-11-19 (HEOR-RWE review 2026-11-18, L2-03)."""
        return 1.0 if self.currency_year is None else _currency.inflate_usd(1.0, self.currency_year)

    def present_value(self, rate: float = 0.03,
                      net_price_factor: float = 1.0) -> float | None:
        """Present value in the price year's dollars: the stream as typed, in `currency_year` dollars, restated by
        `restatement_factor`."""
        if not self.is_known:
            return None
        pv = 0.0
        if self.annual_usd and self.years:
            # Annuity, deferred by `start_year`. At start_year=0 this is the
            # plain immediate annuity, so records that predate the field are
            # arithmetically unchanged.
            pv += (self.annual_usd * (1.0 - (1.0 + rate) ** -self.years)
                   / rate) * (1.0 + rate) ** -self.start_year
        if self.one_time_usd:
            pv += self.one_time_usd * (1.0 + rate) ** -self.start_year
        # Net-price scaling applies only where a LIST price was used.
        if self.price_basis is PriceBasis.LIST:
            pv *= net_price_factor
        return round(pv * self.restatement_factor, 2)


@dataclass(frozen=True)
class HealthComponent:
    """QALY or life-year loss per affected case, kept UNMONETIZED.

    Monetization is the consumer's job at its own WTP. Bundling health into a
    dollar figure inside the table is what made an earlier comparison of
    "$8.99M against $300,000" meaningless -- one side included health at
    $100,000/QALY and the other did not.
    """
    label: str
    per_year: float | None = None
    years: int | None = None
    #: An ALREADY-DISCOUNTED lifetime total, for entering a published CUA
    #: result as the paper reports it. A Markov model that reports "1.96
    #: QALYs gained, 3% annual discount" has done the discounting; splitting
    #: that back into a per-year figure and re-annuitizing it here would
    #: discount it twice and silently shrink a sourced number. Mutually
    #: exclusive with per_year/years.
    discounted_total: float | None = None
    currency_year: int | None = None
    source_ids: tuple[str, ...] = ()
    tier: EvidenceTier = EvidenceTier.MISSING
    notes: str = ""

    def __post_init__(self):
        if self.discounted_total is not None and (
                self.per_year is not None or self.years is not None):
            raise ValueError(
                f"{self.label}: discounted_total is already discounted, so "
                f"pairing it with per_year/years would discount twice")

    @property
    def is_known(self) -> bool:
        return (self.discounted_total is not None
                or (self.per_year is not None and self.years is not None))

    def present_value(self, rate: float = 0.03) -> float | None:
        if self.discounted_total is not None:
            return round(self.discounted_total, 4)   # already discounted
        if not self.is_known:
            return None
        return round(self.per_year * (1.0 - (1.0 + rate) ** -self.years)
                     / rate, 4)


@dataclass(frozen=True)
class ProbabilityBasis:
    """The tree, with each factor's own provenance."""
    partner_carrier: float | None
    partner_carrier_basis: str
    #: Per-ancestry partner carrier frequency. Carrier frequency is the single
    #: most ancestry-dependent term in the whole tree -- HBB is 0.083 in
    #: African-American ancestry against 0.008 European, a TEN-FOLD spread --
    #: so a record with one hardcoded figure reports the wrong expected value
    #: for everyone it was not written for. `partner_carrier` stays as the
    #: default for callers that pass no ancestry, which keeps records written
    #: before this field arithmetically unchanged.
    partner_carrier_by_ancestry: dict = field(default_factory=dict)
    inheritance: float = 0.25
    inheritance_basis: str = "Mendelian, autosomal recessive"
    penetrance: float | None = None
    penetrance_basis: str = ""
    #: The registered (low, high) penetrance, for a record whose spread is too
    #: wide for its midpoint to stand alone (2026-11-22, lane B, B3). GBA's
    #: (0.30, 0.90) and SERPINA1's (0.30, 0.70) in
    #: `risk.family_planning._RECESSIVE_CARRIER_FREQ` were collapsed to a
    #: midpoint, which discarded a two- to three-fold spread. When set,
    #: `scenarios` widens its range to the envelope over both ends; `penetrance`
    #: stays the point the named scenarios use. None leaves a record unchanged.
    penetrance_range: tuple[float, float] | None = None
    uptake: float | None = None
    uptake_basis: str = ""
    partner_status_known: bool = False

    def carrier_freq(self, ancestry: str | None = None) -> float | None:
        """Partner carrier frequency for `ancestry`, else a conservative floor.

        Three cases, deliberately distinguished. `ancestry=None` means the
        caller did not ask to condition, and the record's stated default
        applies -- behavior unchanged for every caller predating this field.
        A RECOGNIZED ancestry uses its own frequency. An UNRECOGNIZED one --
        the caller asked, and resolution failed -- TAKES THE LOWEST
        REGISTERED FREQUENCY, not the record's default. The defaults here are the frequency each record was
        written around -- 0.083 for HBB, the African-American figure -- and
        falling back to that would hand the MAXIMUM expected value to every
        sample whose ancestry could not be resolved. Across a ten-fold spread
        that is not a rounding difference; it is the largest single number in
        the record chosen by accident.

        The floor under-claims for most samples, which is the safe direction
        and consistent with the rest of this engine. Callers can see which
        happened through `carrier_freq_is_ancestry_specific`.
        """
        table = self.partner_carrier_by_ancestry or {}
        if ancestry is None or not table:
            # The caller did not ask for conditioning at all. Use the
            # record's stated default and leave its behavior unchanged.
            return self.partner_carrier
        hit = table.get(ancestry)
        if hit is not None:
            return hit
        # The caller DID ask and the ancestry did not resolve. Falling back to
        # the record default here would be the accident described above, so
        # take the floor instead.
        return min(table.values())

    def carrier_freq_is_ancestry_specific(self, ancestry: str | None) -> bool:
        return bool(ancestry and
                    ancestry in (self.partner_carrier_by_ancestry or {}))

    def weight_for(self, ancestry: str | None = None,
                   penetrance: float | None = None) -> float | None:
        """The weight for `ancestry`; `penetrance` replaces the record's point
        value when given (one end of `penetrance_range`)."""
        parts = [self.carrier_freq(ancestry), self.inheritance,
                 self.penetrance if penetrance is None else penetrance,
                 self.uptake]
        if any(p is None for p in parts):
            return None
        w = 1.0
        for p in parts:
            w *= float(p)
        return w

    @property
    def weight(self) -> float | None:
        """The ONE weight applied to every component."""
        parts = [self.partner_carrier, self.inheritance, self.penetrance,
                 self.uptake]
        if any(p is None for p in parts):
            return None
        w = 1.0
        for p in parts:
            w *= float(p)
        return w


@dataclass(frozen=True)
class ReproductiveRecord:
    condition: str
    gene: str
    finding_class: str
    economic_construct: str
    basis: str                       # per averted affected birth, etc.
    probability: ProbabilityBasis
    costs: tuple[CostComponent, ...] = ()
    health: tuple[HealthComponent, ...] = ()
    decision_costs: tuple[CostComponent, ...] = ()
    #: The cost of ACTING on a carrier result (IVF with preimplantation testing), charged per averting episode (the partner's carrier frequency times the averting share), not per couple screened.
    #: Kept apart from `decision_costs`, which is the cost of offering and doing the screen.
    acting_costs: tuple[CostComponent, ...] = ()
    treatment_era: str = ""
    discount_rate_costs: float = 0.03
    discount_rate_health: float = 0.03
    time_horizon_note: str = ""
    notes: str = ""

    @property
    def missing_components(self) -> tuple[str, ...]:
        out = [c.label for c in self.costs if not c.is_known]
        out += [h.label for h in self.health if not h.is_known]
        return tuple(out)

    def evaluate(self, *, wtp: float = _param_value("wtp_per_qaly"),
                 net_price_factor: float = 1.0,
                 include: tuple[str, ...] | None = None,
                 ancestry: str | None = None,
                 penetrance: float | None = None) -> dict:
        """Expected value of averting one affected birth.

        `include` restricts to named cost components, which is how a
        conservative scenario is expressed -- by naming what it counts rather
        than by scaling an aggregate. `penetrance` replaces the record's point
        value (one end of its registered range).
        """
        w = self.probability.weight_for(ancestry, penetrance)
        cost_rows, cost_pv = [], 0.0
        for c in self.costs:
            if include is not None and c.label not in include:
                continue
            pv = c.present_value(self.discount_rate_costs, net_price_factor)
            cost_rows.append({"label": c.label, "pv": pv,
                              "tier": c.tier.value,
                              "price_basis": c.price_basis.value,
                              "currency_year": c.currency_year,
                              "restatement_factor": round(c.restatement_factor, 6),
                              "source_ids": list(c.source_ids),
                              "jurisdiction": c.jurisdiction})
            if pv:
                cost_pv += pv
        health_rows, qaly_pv = [], 0.0
        for h in self.health:
            pv = h.present_value(self.discount_rate_health)
            health_rows.append({"label": h.label, "pv": pv,
                                "tier": h.tier.value,
                                "source_ids": list(h.source_ids)})
            if pv and "qaly" in h.label.lower():
                qaly_pv += pv
        dec = 0.0
        for d in self.decision_costs:
            if d.label in _CROSSCHECK_LABELS:
                continue
            pv = d.present_value(self.discount_rate_costs)
            if pv:
                dec += pv
        # THE COST OF ACTING, per averting episode: a couple that averts pays for the pathway whether or not the conception it avoided would have been the one in four that is affected, so the Mendelian
        # 0.25 and the penetrance belong to the benefit and not to this charge (the legacy arm's `expected_avert_episodes`, the same convention).
        carrier = self.probability.carrier_freq(ancestry)
        episodes = None if carrier is None or self.probability.uptake is None else carrier * float(self.probability.uptake)
        acting, acting_rows = 0.0, []
        for a in self.acting_costs:
            pv = a.present_value(self.discount_rate_costs)
            acting_rows.append({"label": a.label, "pv": pv, "tier": a.tier.value, "price_basis": a.price_basis.value, "currency_year": a.currency_year,
                                "restatement_factor": round(a.restatement_factor, 6), "source_ids": list(a.source_ids), "jurisdiction": a.jurisdiction})
            if pv and episodes is not None:
                acting += episodes * pv
        return {
            "condition": self.condition, "gene": self.gene,
            "construct": self.economic_construct, "basis": self.basis,
            "weight": None if w is None else round(w, 8),
            "cost_pv_per_case": round(cost_pv, 2),
            "qaly_pv_per_case": round(qaly_pv, 4),
            "expected_cost_averted": None if w is None else round(w * cost_pv, 2),
            "expected_qaly": None if w is None else round(w * qaly_pv, 6),
            "decision_cost": round(dec, 2),
            "acting_cost": round(acting, 2),
            "acting_episodes": None if episodes is None else round(episodes, 6),
            "acting_components": acting_rows,
            "nmb": None if w is None else round(
                w * cost_pv + w * qaly_pv * wtp - dec - acting, 2),
            "wtp": wtp, "net_price_factor": net_price_factor,
            "ancestry": ancestry,
            "partner_carrier": self.probability.carrier_freq(ancestry),
            "carrier_freq_is_ancestry_specific":
                self.probability.carrier_freq_is_ancestry_specific(ancestry),
            "cost_components": cost_rows, "health_components": health_rows,
            "missing_components": list(self.missing_components),
            "treatment_era": self.treatment_era,
        }


# ── Currency conversion, stated rather than buried ───────────────────────────
# A foreign figure is converted at its source year's Federal Reserve G.5A annual average into that year's US dollars, and
# `CostComponent.present_value` restates it to the price year by CPI-U medical care: the order `econ.parameters.currency`
# applies to every figure (decision D-038; the project's 2026-10-15 exchange-rate rule). These were fixed rates (EUR 1.107,
# AUD 0.65) with no inflation applied until 2026-11-19, which understated the components by 9-22% (review 2026-11-18, L2-03).
_EUR_USD_2016 = _currency.usd_per_unit("EUR", 2016)
#: AUD 595 per couple screened (Schofield 2023, PMID:36789890), in 2023 US dollars at the G.5A 2023 annual average.
_PARTNER_SCREEN_AUD_2023 = 595.0
_PARTNER_SCREEN_2023_USD = round(_PARTNER_SCREEN_AUD_2023 * _currency.usd_per_unit("AUD", 2023), 2)
_PARTNER_SCREEN_NOTE = _currency.to_usd(_PARTNER_SCREEN_AUD_2023, "AUD", 2023).label

# PMID:30949989 -- Frey & Stargardt, Pharmacoeconomics 2019. German sickness-fund
# claims, control-group design, 2016 EUR. Direct medical caused by CF averaged
# EUR 17,551 per patient-year, of which EUR 12,869 was outpatient drugs. The
# residual EUR 4,682 is the non-drug direct medical stream -- clinics,
# hospitalization, exacerbations. The paper states that if all eligible patients
# received mutation-specific drugs the national burden would "more than triple",
# which is direct evidence that the EUR 12,869 drug figure is PRE-modulator and
# that modulator cost is additional to it, not a substitute for it.
_CF_TOTAL_DIRECT_2016_EUR = 17_551.0
_CF_DRUG_2016_EUR = 12_869.0
_CF_NONDRUG_2016_EUR = _CF_TOTAL_DIRECT_2016_EUR - _CF_DRUG_2016_EUR
#: The conversion as `econ.parameters.currency` states it (rate, inflator, PPP sensitivity, LOWER BOUND), for the record's notes.
_INFLATION_NOTE = _currency.to_usd(_CF_NONDRUG_2016_EUR, "EUR", 2016, country="DEU").label

#: The cost of one use of the averting pathway: IVF with PGT-M to one unaffected live birth (B11, 2026-11-24; `ivf_pgt_cost`). Every canonical record is an autosomal recessive averted-birth construct and
#: charges it, at the record's own partner carrier frequency and averting share. An UPPER BOUND for the pathway mix, so each net figure below is a lower bound on that side.
_IVF_PGT_USE = CostComponent(
    label="reproductive_intervention_ivf_pgt",
    one_time_usd=_ivf.COST_TO_LIVE_BIRTH_2021_USD, currency_year=_ivf.CURRENCY_YEAR,
    source_ids=("PMID:37719105", "PMID:36789890"),
    tier=EvidenceTier.DERIVED_FROM_PUBLISHED, price_basis=PriceBasis.PUBLISHED_COST, jurisdiction=_ivf.JURISDICTION,
    notes=_ivf.NOTE)

CFTR_RECORD = ReproductiveRecord(
    condition="Cystic fibrosis",
    gene="CFTR",
    finding_class="recessive carrier, class I/II pathogenic (e.g. G542X, F508del)",
    economic_construct="expected value of averting one affected birth",
    basis="per averted affected birth",
    treatment_era="CFTR modulator era (post-2019 ELX-TEZ-IVA)",
    time_horizon_note=("50 years of therapy and 30 years of health loss. Both "
                       "are assumptions; CF median predicted survival is still "
                       "rising and no registered source pins either."),
    probability=ProbabilityBasis(
        partner_carrier=0.04,
        partner_carrier_by_ancestry={
            "European": 0.04, "Ashkenazi Jewish": 0.042, "Hispanic": 0.022,
            "African American": 0.016, "East Asian": 0.011,
        },
        partner_carrier_basis=("European carrier frequency from "
                               "risk.family_planning._RECESSIVE_CARRIER_FREQ; "
                               "ancestry-specific and NOT a population average"),
        inheritance=0.25,
        penetrance=0.975,
        penetrance_basis=("midpoint of the (0.95, 1.0) range registered for "
                          "CFTR; CF is near-fully penetrant given two "
                          "pathogenic copies"),
        uptake=0.667,
        uptake_basis=("PMID:36789890 reports one third of affected births "
                      "averted at 50% screening uptake, so 0.333/0.50 = 0.667 "
                      "conditional on a couple being screened. The division is "
                      "ours; the paper reports the aggregate and the uptake"),
    ),
    costs=(
        CostComponent(
            label="modulator_acquisition",
            annual_usd=300_000.0, years=50, currency_year=2025,
            source_ids=("ELX-TEZ-IVA US list price", "PMID:41290032"),
            tier=EvidenceTier.PUBLISHED_LIST_PRICE,
            price_basis=PriceBasis.LIST, jurisdiction="US",
            notes=("US list. Payers do not pay list and net prices are "
                   "confidential, so this scales with net_price_factor rather "
                   "than being guessed at. PMID:41290032 reviews 34 modulator "
                   "ICERs from US$378,503 to US$4,898,079 per QALY, which is "
                   "corroboration that the annual cost is six figures."),
        ),
        CostComponent(
            label="disease_management_nondrug",
            annual_usd=round(_CF_NONDRUG_2016_EUR * _EUR_USD_2016, 2),
            years=50, currency_year=2016,
            source_ids=("PMID:30949989",),
            tier=EvidenceTier.PUBLISHED_COST_OF_ILLNESS,
            price_basis=PriceBasis.PUBLISHED_COST, jurisdiction="Germany",
            notes=("EUR 17,551 total direct medical less EUR 12,869 outpatient "
                   "drugs. Clinics, hospitalization, exacerbations. "
                   "JURISDICTION TRANSFER REQUIRED: German payer costs are "
                   "materially below US ones, so this understates a US "
                   "figure. " + _INFLATION_NOTE),
        ),
        CostComponent(
            label="standard_of_care_drugs_nonmodulator",
            annual_usd=round(_CF_DRUG_2016_EUR * _EUR_USD_2016, 2),
            years=50, currency_year=2016,
            source_ids=("PMID:30949989",),
            tier=EvidenceTier.PUBLISHED_COST_OF_ILLNESS,
            price_basis=PriceBasis.PUBLISHED_COST, jurisdiction="Germany",
            notes=("EUR 12,869 outpatient drugs in a PRE-modulator cohort: "
                   "dornase alfa, hypertonic saline, inhaled antibiotics. "
                   "Additional to modulator cost, not replaced by it -- "
                   "PMID:38153868 studies whether these can be discontinued "
                   "ON modulators, which presupposes they are normally "
                   "continued. Same transfer and inflation caveats."),
        ),
        CostComponent(
            label="supportive_palliative_care",
            tier=EvidenceTier.MISSING,
            notes=("KNOWN GAP. No registered source for end-of-life and "
                   "supportive care in CF. Reported as missing rather than "
                   "zero: zero would assert a measurement nobody made. "
                   "Direction of the eventual correction is UP."),
        ),
        CostComponent(
            label="downstream_complications",
            tier=EvidenceTier.MISSING,
            notes=("KNOWN GAP. CF-related diabetes, liver disease and "
                   "transplant are partly inside PMID:30949989's severity "
                   "strata, so a separate component risks double counting. "
                   "Left missing until the overlap can be resolved."),
        ),
    ),
    health=(
        HealthComponent(
            label="qaly_loss",
            per_year=0.65, years=30, currency_year=None,
            source_ids=(),
            tier=EvidenceTier.ASSUMPTION,
            notes=("ASSUMPTION, not sourced. 0.65 utility decrement over 30 "
                   "years. No CF-specific EQ-5D utility is registered in this "
                   "repo. This is the weakest component in the record and it "
                   "drives roughly a seventh of the value at $100,000/QALY."),
        ),
        HealthComponent(
            label="life_year_loss",
            per_year=None, years=None,
            tier=EvidenceTier.MISSING,
            notes=("KNOWN GAP. CF median predicted survival is in the fifties "
                   "and rising against ~80 general population, implying "
                   "roughly 30 life-years, but no registered source pins it "
                   "and it would partly overlap qaly_loss. Reported "
                   "separately from QALYs when a source exists, never summed "
                   "into them."),
        ),
    ),
    acting_costs=(_IVF_PGT_USE,),
    decision_costs=(
        CostComponent(
            label="partner_carrier_screening",
            one_time_usd=_PARTNER_SCREEN_2023_USD, currency_year=2023,
            source_ids=("PMID:36789890",),
            tier=EvidenceTier.PUBLISHED_COST_OF_ILLNESS,
            price_basis=PriceBasis.PUBLISHED_COST, jurisdiction="Australia",
            notes=("Per couple screened: " + _PARTNER_SCREEN_NOTE + ". It moves the result by under a percent because the "
                   "cost is orders below the averted value."),
        ),
        CostComponent(
            label="partner_carrier_screening_us_crosscheck",
            one_time_usd=556.60, currency_year=2025,
            source_ids=("CMS-CLFS-2025:81220",),
            tier=EvidenceTier.PUBLISHED_LIST_PRICE,
            price_basis=PriceBasis.PUBLISHED_COST, jurisdiction="US",
            notes=("JURISDICTION CROSS-CHECK, NOT A SECOND CHARGE. This "
                   "component is excluded from the decision-cost total by "
                   "`_CROSSCHECK_LABELS`; it exists to size an inconsistency "
                   "rather than to add to it.\n\n"
                   "The priced component above is AUD 595 per couple "
                   "converted at an assumed FX rate, from an Australian "
                   "study. Every other cost in this engine is US -- the "
                   "Medicare Clinical Laboratory Fee Schedule, 2025 annual "
                   "update. CPT 81220, CFTR gene common variants, pays "
                   "$556.60 on that schedule: about 44% more than the "
                   "AUD-derived figure.\n\n"
                   "DIRECTION MATTERS. Partner screening is a DECISION COST, "
                   "so understating it OVERSTATES net benefit. Carrying a "
                   "non-US cost inside a US-perspective model biases the "
                   "arm in the favorable direction, which is why the "
                   "mismatch is recorded rather than left to be noticed."),
        ),
        CostComponent(
            label="genetic_counselling",
            one_time_usd=400.0, currency_year=None,
            source_ids=(),
            tier=EvidenceTier.ASSUMPTION,
            notes=("`health_economics.GENETIC_COUNSELING_COST`, carried here "
                   "so the decision cost is complete. Uncited in its own "
                   "table. Note the retired _ACC path charged $700 total "
                   "(300 test + 400 counseling) against this record's "
                   "$786.75, so the old path understated the decision cost "
                   "too."),
        ),
    ),
    notes=("Replaces _AFFECTED_CHILD_COST (uncited, and dead code -- its "
           "consumer cannot parse the tuple its producer emits) and is "
           "reported separately from CARRIER_ECONOMICS, which prices a "
           "different construct: the value of acting on an ALREADY-AFFECTED "
           "individual's own diagnosis."),
)

# ── Spinal muscular atrophy ─────────────────────────────────────────────────
# Added 2026-09-22. SMA is the clearest case on the panel where averting an
# affected birth averts a very large, well-documented cost: SMA1 carries the
# highest per-patient annual direct medical cost in the published literature,
# and the disease-modifying therapies are among the most expensive drugs ever
# launched.
SMN1_RECORD = ReproductiveRecord(
    condition="Spinal muscular atrophy, type 1",
    gene="SMN1",
    finding_class="recessive carrier, SMN1 exon-7 deletion (dosage-detected)",
    economic_construct="expected value of averting one affected birth",
    basis="per averted affected birth",
    treatment_era=("disease-modifying era: nusinersen 2016, onasemnogene "
                   "abeparvovec 2019, risdiplam 2020"),
    time_horizon_note=(
        "20 years of care. THIS IS AN ASSUMPTION AND IT IS THE WEAKEST PART "
        "OF THE RECORD. Untreated SMA1 median survival is under two years; "
        "on disease-modifying therapy children now survive into school age "
        "and beyond, but no registered source pins a treated-era life "
        "expectancy. 20 years is deliberately short of a full lifetime, so "
        "the direction of the eventual correction is UP."),
    probability=ProbabilityBasis(
        partner_carrier=0.021,
        partner_carrier_by_ancestry={
            "European": 0.021, "Ashkenazi Jewish": 0.02,
            "African American": 0.014, "East Asian": 0.017,
            "Hispanic": 0.017,
        },
        partner_carrier_basis=(
            "European carrier frequency from "
            "risk.family_planning._RECESSIVE_CARRIER_FREQ; ancestry-specific "
            "and NOT a population average. NOTE the partner test is SMN1 "
            "copy-number dosage, not sequencing -- a sequencing-based panel "
            "does not detect this carrier state, and roughly 2% of carriers "
            "are missed by dosage anyway because of 2+0 silent-carrier "
            "configurations, so the true residual risk after a negative "
            "partner test is not zero."),
        inheritance=0.25,
        penetrance=0.975,
        penetrance_basis=("midpoint of the (0.95, 1.0) range registered for "
                          "SMN1; SMN2 copy number shifts severity rather "
                          "than presence of disease"),
        uptake=0.667,
        uptake_basis=(
            "TRANSFERRED from the CFTR record's PMID:36789890-derived figure, "
            "not measured for SMA. The transfer is defensible because uptake "
            "is a property of the SCREENING PROGRAM rather than the "
            "disease, and SMN1 sits on the same expanded carrier panels as "
            "CFTR. It is still a transfer and is flagged as one."),
    ),
    costs=(
        CostComponent(
            label="direct_medical_all_in_sma1",
            annual_usd=324_410.0, years=20, currency_year=2018,
            source_ids=("PMID:33576939",),
            tier=EvidenceTier.PUBLISHED_COST_OF_ILLNESS,
            price_basis=PriceBasis.PUBLISHED_COST, jurisdiction="US",
            notes=(
                "Highest per-patient annual direct medical cost of illness in "
                "the systematic review (SMA type I, USA), reported in 2018 "
                "USD. ALL-IN: it is a claims-derived total, so it already "
                "contains whatever disease-modifying therapy those patients "
                "received. That is why gene therapy is registered separately "
                "and EXCLUDED from the conservative arm -- adding a list "
                "price on top of a claims total would double count."),
        ),
        CostComponent(
            label="gene_therapy_acquisition",
            one_time_usd=2_125_000.0, currency_year=2019,
            source_ids=("onasemnogene abeparvovec US list price",),
            tier=EvidenceTier.PUBLISHED_LIST_PRICE,
            price_basis=PriceBasis.LIST, jurisdiction="US",
            notes=(
                "US list for a single infusion. OVERLAPS the claims component "
                "above for any patient who received it, so the two are never "
                "both in the conservative arm; the upper arm counts both and "
                "is therefore an over-estimate in that respect as well as "
                "being a list price. Scales with net_price_factor because "
                "payers do not pay list and net prices are confidential."),
        ),
        CostComponent(
            label="direct_non_medical",
            tier=EvidenceTier.MISSING,
            notes=(
                "KNOWN GAP. PMID:33576939 reports direct NON-medical costs "
                "between $25,880 and $136,800 per patient-year across "
                "countries -- respite care, home adaptation, equipment -- but "
                "gives no US-specific figure, and the cross-country spread is "
                "five-fold. Reported missing rather than picking one. "
                "Direction of the eventual correction is UP."),
        ),
        CostComponent(
            label="caregiver_productivity_loss",
            tier=EvidenceTier.MISSING,
            notes=(
                "KNOWN GAP, and a large one for an infantile-onset condition "
                "requiring continuous care. PMID:33576939 reports indirect "
                "costs of $9,440-$74,910 per patient-year; no US figure. "
                "Also a different perspective -- societal, not payer -- so it "
                "must not be silently added to a payer total. Direction UP."),
        ),
    ),
    health=(
        HealthComponent(
            label="qaly_loss",
            tier=EvidenceTier.MISSING,
            notes=(
                "KNOWN GAP, and the largest one here. Untreated SMA1 is fatal "
                "in infancy, so the health loss averted is close to a whole "
                "life; no SMA-specific utility is registered in this "
                "repository and none is invented. The CFTR record carries an "
                "assumption-tier 0.65 decrement; copying it to a condition "
                "with a completely different natural history would be worse "
                "than reporting nothing. Every figure in this record is "
                "therefore COSTS ONLY and understates the case."),
        ),
    ),
    acting_costs=(_IVF_PGT_USE,),
    decision_costs=(
        CostComponent(
            label="partner_carrier_screening",
            one_time_usd=_PARTNER_SCREEN_2023_USD, currency_year=2023,
            source_ids=("PMID:36789890",),
            tier=EvidenceTier.PUBLISHED_COST_OF_ILLNESS,
            price_basis=PriceBasis.PUBLISHED_COST, jurisdiction="Australia",
            notes=(
                "TRANSFERRED from the CFTR record: AUD 595 per couple, converted "
                "as there. In practice SMN1 dosage is bundled into the same "
                "expanded panel as CFTR, so the marginal cost of adding it is "
                "lower than this and the decision cost is overstated -- which "
                "biases the result DOWN, the safe direction."),
        ),
    ),
    notes=(
        "COSTS ONLY. The health term is missing, so every scenario here is a "
        "floor. Read alongside the CFTR record, which does carry an "
        "assumption-tier QALY: the two are not comparable on NMB."),
)


# ── Sickle cell disease ─────────────────────────────────────────────────────
# Added 2026-09-22. The highest carrier frequency on the whole panel (8.3% in
# African-American ancestry) and the only condition here with a US lifetime
# attributable cost estimated from matched controls.
HBB_SCD_RECORD = ReproductiveRecord(
    condition="Sickle cell disease",
    gene="HBB",
    finding_class="recessive carrier, HbS (Glu6Val) sickle trait",
    economic_construct="expected value of averting one affected birth",
    basis="per averted affected birth",
    treatment_era=(
        "hydroxyurea standard of care; gene therapies (exa-cel, lovo-cel) "
        "approved December 2023 and NOT reflected in the cost source"),
    time_horizon_note=(
        "0-64 years, taken directly from the source rather than assumed. "
        "PMID:35575558 estimates lifetime attributable cost over the "
        "NONELDERLY lifetime only, so costs after 65 are excluded entirely "
        "and the figure understates a true lifetime. Direction UP."),
    probability=ProbabilityBasis(
        partner_carrier=0.083,
        partner_carrier_by_ancestry={
            # Verbatim from risk.family_planning._RECESSIVE_CARRIER_FREQ["HBB"].
            "African American": 0.083, "South Asian": 0.04,
            "Mediterranean": 0.033, "East Asian": 0.033, "European": 0.008,
        },
        partner_carrier_basis=(
            "ANCESTRY-RESOLVED from "
            "risk.family_planning._RECESSIVE_CARRIER_FREQ; the default below "
            "is the African-American carrier frequency from "
            "risk.family_planning._RECESSIVE_CARRIER_FREQ -- the HIGHEST on "
            "this panel, and strongly ancestry-specific: the registered "
            "European figure is 0.008, a ten-fold difference. Using one "
            "number for a mixed population would be wrong in both "
            "directions. THIS RECORD IS ANCESTRY-CONDITIONAL and must not be "
            "quoted as a population average."),
        inheritance=0.25,
        penetrance=0.975,
        penetrance_basis=(
            "midpoint of the (0.95, 1.0) range registered for HBB. Note that "
            "two pathogenic HBB copies give sickle-cell disease OR "
            "beta-thalassemia depending on the variant pair; this record "
            "prices the sickle-cell outcome only."),
        uptake=0.667,
        uptake_basis=(
            "TRANSFERRED from the CFTR record's PMID:36789890-derived figure, "
            "not measured for hemoglobinopathy screening. Flagged as a "
            "transfer. Hemoglobinopathy screening is long-established and "
            "antenatal uptake may well differ; no registered source pins it."),
    ),
    costs=(
        CostComponent(
            label="lifetime_attributable_medical",
            annual_usd=25_384.62, years=65, currency_year=2018,
            source_ids=("PMID:35575558",),
            tier=EvidenceTier.PUBLISHED_COST_OF_ILLNESS,
            price_basis=PriceBasis.PUBLISHED_COST, jurisdiction="US",
            notes=(
                "1.65 million USD total attributable cost over ages 0-64, spread evenly "
                "($1,650,000 / 65). Source reports $1.6M (95% CI $1.3M-$1.9M) "
                "for females and $1.7M (95% CI $1.4M-$2.1M) for males with no "
                "significant difference between sexes; the midpoint is used. "
                "MarketScan commercial claims 2007-2018, 20,891 cases against "
                "33,588 matched controls, Kaplan-Meier sample-average costs. "
                "TWO STATED APPROXIMATIONS. (1) The even spread is ours -- the "
                "paper reports costs PEAKING at ages 13-24 and declining, so "
                "flattening them pushes spend later and the 3% discount bites "
                "harder, which UNDERSTATES present value. (2) Commercially "
                "insured only, about a third of US patients; the paper warns "
                "Medicaid and uninsured costs may be higher. Both point UP."),
        ),
        CostComponent(
            label="curative_gene_therapy",
            tier=EvidenceTier.MISSING,
            notes=(
                "KNOWN GAP, deliberately not priced. Exagamglogene "
                "autotemcel and lovotibeglogene autotemcel were approved in "
                "December 2023 at multi-million-dollar list prices, well "
                "after the 2007-2018 claims window, so there is no double "
                "count risk -- but pricing them would need an uptake rate "
                "among eligible patients that no registered source provides. "
                "A list price multiplied by a guessed uptake is a guess. "
                "Direction UP."),
        ),
        CostComponent(
            label="out_of_pocket_burden",
            tier=EvidenceTier.MISSING,
            notes=(
                "MEASURED BUT DELIBERATELY NOT COUNTED. PMID:35575558 reports "
                "$42,395 (females) and $45,091 (males) in out-of-pocket costs "
                "over the same horizon. Excluded because this arm takes a "
                "PAYER perspective and OOP is a patient-perspective cost -- "
                "adding it would mix perspectives inside one total. Recorded "
                "here so the omission is visible and the number is available "
                "to anyone computing a societal figure."),
        ),
    ),
    health=(
        HealthComponent(
            label="qaly_loss",
            discounted_total=1.96,
            source_ids=("PMID:37719105",),
            tier=EvidenceTier.PUBLISHED_CUA,
            notes=(
                "SOURCED 2026-09-22, replacing a declared gap. PMID:37719105 "
                "(F&S Reports 2023) is a Markov cost-utility model of IVF "
                "with PGT-M against standard care for a naturally conceived "
                "SCD-affected individual: 10,000 hypothetical patients, "
                "lifetime horizon, 3% discount on costs and outcomes. It "
                "reports a gain of 1.96 QALYs and 3.69 life years, with "
                "IVF+PGT-M the optimal strategy in 93.17% of iterations and "
                "an incremental saving of 137,594 USD. "
                "ENTERED AS A DISCOUNTED TOTAL, not per-year: the paper "
                "already applied its 3% discount, and re-annuitizing the "
                "figure here would discount a sourced number twice. "
                "ESTIMAND CHECK: the paper's comparison is per affected "
                "individual averted, which is this record's basis, so the "
                "denominators match. Its 137,594 USD saving is NOT imported -- "
                "that is a different cost structure from this record's, and "
                "importing both the health gain and the cost saving from one "
                "model beside this record's own cost components would double "
                "count."),
        ),
    ),
    acting_costs=(_IVF_PGT_USE,),
    decision_costs=(
        CostComponent(
            label="partner_carrier_screening",
            one_time_usd=_PARTNER_SCREEN_2023_USD, currency_year=2023,
            source_ids=("PMID:36789890",),
            tier=EvidenceTier.PUBLISHED_COST_OF_ILLNESS,
            price_basis=PriceBasis.PUBLISHED_COST, jurisdiction="Australia",
            notes=(
                "TRANSFERRED from the CFTR record. Hemoglobinopathy partner "
                "evaluation is CBC with MCV plus electrophoresis, which is "
                "CHEAPER than the sequencing-based panel this figure covers, "
                "so the decision cost is overstated and the result biased "
                "DOWN -- the safe direction."),
        ),
    ),
    notes=(
        "ANCESTRY-CONDITIONAL. The partner carrier frequency is resolved per "
        "ancestry; the African-American figure is ten-fold the European one "
        "and gives a correspondingly larger expected value. "
        "NO LONGER COSTS ONLY: the health term was a declared gap until "
        "2026-09-22 and now rests on PMID:37719105, a published cost-utility "
        "model. Costs remain incomplete in one direction only -- curative "
        "gene therapy is unpriced for want of an uptake rate -- so the "
        "figures are still a floor, but a smaller one."),
)


# ── Phenylketonuria ─────────────────────────────────────────────────────────
# Added 2026-09-22. PKU is the estimand-interesting case on this panel, and
# the reason is worth stating before the numbers.
#
# US newborn screening detects PKU essentially universally, and dietary
# phenylalanine restriction started in the first weeks prevents the
# intellectual disability that defines untreated PKU. So averting a PKU birth
# does NOT avert the disease's historical health burden -- that burden is
# already averted, by screening, for children who are born. What it averts is
# a LIFETIME OF TREATMENT COST.
#
# That makes the costs-only framing used here APPROPRIATE rather than a
# limitation, which is the opposite of its status in the SMN1 and HBB records
# where a missing QALY term genuinely understates the case. Same structure,
# different meaning; the difference is recorded so a reader does not "correct"
# for a gap that is not there.
PAH_RECORD = ReproductiveRecord(
    condition="Phenylketonuria",
    gene="PAH",
    finding_class="recessive carrier, classical PKU-causing PAH variant",
    economic_construct=("expected TREATMENT COST averted by averting one "
                        "affected birth; health burden is already averted by "
                        "newborn screening"),
    basis="per averted affected birth",
    treatment_era=("universal US newborn screening; dietary restriction plus "
                   "sapropterin where responsive"),
    time_horizon_note=(
        "0-64 years, modeled in the three age bands the source reports "
        "rather than flattened to one average. The bands are taken from the "
        "data; extending past 64 is not, so costs after 65 are excluded and "
        "the figure understates a full lifetime. Direction UP."),
    probability=ProbabilityBasis(
        partner_carrier=0.02,
        partner_carrier_by_ancestry={
            "European": 0.02, "Mediterranean": 0.023,
            "African American": 0.008, "East Asian": 0.012,
        },
        partner_carrier_basis=(
            "European carrier frequency from "
            "risk.family_planning._RECESSIVE_CARRIER_FREQ; the registered "
            "Mediterranean figure is 0.023 and African-American 0.008, so "
            "this is ancestry-specific and not a population average."),
        inheritance=0.25,
        penetrance=0.975,
        penetrance_basis=(
            "midpoint of the (0.95, 1.0) range registered for PAH. PKU is "
            "highly penetrant BIOCHEMICALLY -- two pathogenic copies give "
            "hyperphenylalaninemia -- which is what drives treatment cost. "
            "Clinical penetrance of intellectual disability is near zero "
            "under treatment, and that distinction is the whole point of "
            "this record's construct."),
        uptake=0.667,
        uptake_basis=(
            "TRANSFERRED from the CFTR record's PMID:36789890-derived figure. "
            "Flagged as a transfer, not measured for PAH screening."),
    ),
    costs=(
        CostComponent(
            label="pku_care_age_0_11",
            annual_usd=19_057.0, years=12, start_year=0, currency_year=2019,
            source_ids=("PMID:31660292",),
            tier=EvidenceTier.PUBLISHED_COST_OF_ILLNESS,
            price_basis=PriceBasis.PUBLISHED_COST, jurisdiction="US",
            notes=("Mean annual medical expenditure, ages 0-11, n=396, "
                   "privately-insured claims. Currency year is not stated in "
                   "the source abstract; the 2019 publication year is used "
                   "and no deflator is applied."),
        ),
        CostComponent(
            label="pku_care_age_12_17",
            annual_usd=54_147.0, years=6, start_year=12, currency_year=2019,
            source_ids=("PMID:31660292",),
            tier=EvidenceTier.PUBLISHED_COST_OF_ILLNESS,
            price_basis=PriceBasis.PUBLISHED_COST, jurisdiction="US",
            notes=("Mean annual medical expenditure, ages 12-17, n=140 -- the "
                   "PEAK band, nearly three times the childhood figure. "
                   "Deferred 12 years, which is why CostComponent carries a "
                   "start_year: charging this band from birth would overstate "
                   "present value."),
        ),
        CostComponent(
            label="pku_care_age_18_plus",
            annual_usd=40_705.0, years=47, start_year=18, currency_year=2019,
            source_ids=("PMID:31660292",),
            tier=EvidenceTier.PUBLISHED_COST_OF_ILLNESS,
            price_basis=PriceBasis.PUBLISHED_COST, jurisdiction="US",
            notes=("Mean annual medical expenditure, adults 18+, n=454, "
                   "carried to 64. Medication is 61-81% of total cost across "
                   "all three bands and sapropterin is 85-92% of that, so "
                   "THIS ALREADY CONTAINS DRUG COST -- the source's separate "
                   "sapropterin totals ($88,855 child, $191,382 adult) apply "
                   "to the treated subset and are NOT added here, because "
                   "doing so would double count the dominant component."),
        ),
        CostComponent(
            label="low_protein_food_and_formula_oop",
            tier=EvidenceTier.MISSING,
            notes=("MEASURED BUT DELIBERATELY NOT COUNTED. The source reports "
                   "annual out-of-pocket low-protein food costs of $1,651 "
                   "(child) and $967 (adult). Excluded because this arm is "
                   "PAYER perspective and these are patient costs; mixing "
                   "perspectives inside one total is the error this record "
                   "structure exists to prevent. Recorded so the omission is "
                   "visible."),
        ),
        CostComponent(
            label="caregiver_time",
            tier=EvidenceTier.MISSING,
            notes=("MEASURED BUT NOT MONETIZED. Families reported over 300 "
                   "hours per year shopping for and preparing diet foods "
                   "(PMID:31660292). Converting hours to dollars needs a wage "
                   "rate this repository does not register, and it is a "
                   "societal not a payer cost. Direction UP for a societal "
                   "figure; correctly zero for a payer one."),
        ),
    ),
    health=(
        HealthComponent(
            label="qaly_loss",
            per_year=0.0, years=1,
            source_ids=("PMID:31660292",),
            tier=EvidenceTier.ASSUMPTION,
            notes=("DELIBERATELY ZERO, and this is a claim rather than a gap. "
                   "Under universal newborn screening and early dietary "
                   "treatment, PKU's defining outcome -- intellectual "
                   "disability -- is very largely prevented, so averting a "
                   "PKU birth averts treatment cost and not health loss. "
                   "Zero is an ASSUMPTION tier because residual effects under "
                   "good control are documented and no utility source is "
                   "registered; the true value is small and NEGATIVE-leaning "
                   "(some loss remains), so this understates slightly."),
        ),
    ),
    acting_costs=(_IVF_PGT_USE,),
    decision_costs=(
        CostComponent(
            label="partner_carrier_screening",
            one_time_usd=_PARTNER_SCREEN_2023_USD, currency_year=2023,
            source_ids=("PMID:36789890",),
            tier=EvidenceTier.PUBLISHED_COST_OF_ILLNESS,
            price_basis=PriceBasis.PUBLISHED_COST, jurisdiction="Australia",
            notes="TRANSFERRED from the CFTR record; PAH partner testing is "
                  "full-gene sequencing, comparable in kind.",
        ),
    ),
    notes=(
        "TREATMENT COST AVERTED, not health loss averted. Newborn screening "
        "already averts the health burden for children who are born, so a "
        "missing QALY term here is correct rather than a gap -- unlike the "
        "SMN1 and HBB records, where it is a real understatement."),
)


# ── Alpha-1 antitrypsin deficiency ──────────────────────────────────────────
# Added 2026-11-22 (lane B, B3; docs/evidence/opportunities/REPRODUCTIVE-SCAN.md,
# candidate 1). The only gene on the legacy single-figure path with an observed
# US cost-of-illness study, so the only one whose range can rest on a
# conservative floor. Its registered penetrance spans (0.30, 0.70), so the
# record carries that range rather than a midpoint standing alone.
SERPINA1_RECORD = ReproductiveRecord(
    condition="Alpha-1 antitrypsin deficiency",
    gene="SERPINA1",
    finding_class=("carrier of a SERPINA1 deficiency allele (Z or S); the disorder is "
                   "codominant rather than cleanly recessive"),
    economic_construct="expected value of averting one affected birth",
    basis="per averted affected birth",
    treatment_era=("augmentation therapy exists for established emphysema; one patient "
                   "in eight in the cost source received it"),
    time_horizon_note=(
        "40 years of cost and 30 years of health loss, carried from the legacy row "
        "(`reproductive_value.AVERTED_OUTCOMES`). Both are assumptions; no registered "
        "source pins either."),
    probability=ProbabilityBasis(
        partner_carrier=0.040,
        partner_carrier_by_ancestry={
            "European": 0.040, "Mediterranean": 0.030,
            "African American": 0.010, "East Asian": 0.002,
        },
        partner_carrier_basis=("European carrier frequency from "
                               "risk.family_planning._RECESSIVE_CARRIER_FREQ; "
                               "ancestry-specific and NOT a population average"),
        inheritance=0.25,
        inheritance_basis=(
            "Mendelian. The disorder is codominant; as in the legacy row and the carrier "
            "registry, a child with two deficiency alleles is counted as the affected "
            "genotype"),
        penetrance=0.50,
        penetrance_basis=(
            "midpoint of the (0.30, 0.70) range registered for SERPINA1 in "
            "risk.family_planning._RECESSIVE_CARRIER_FREQ: lung and liver disease in "
            "the affected genotype depend heavily on smoking. The named scenarios use "
            "the midpoint; the reported range spans both ends"),
        penetrance_range=(0.30, 0.70),
        uptake=0.667,
        uptake_basis=(
            "TRANSFERRED from the CFTR record's PMID:36789890-derived figure, not "
            "measured for alpha-1 antitrypsin deficiency. Uptake is a property of the "
            "screening program rather than the disease, but it is still a transfer."),
    ),
    costs=(
        CostComponent(
            label="direct_medical_all_aatd_patients",
            annual_usd=22_975.0, years=40, currency_year=2017,
            source_ids=("PMID:30775420",),
            tier=EvidenceTier.PUBLISHED_COST_OF_ILLNESS,
            price_basis=PriceBasis.PUBLISHED_COST, jurisdiction="US",
            notes=(
                "OptumLabs claims for 9,117 patients with alpha-1 antitrypsin deficiency "
                "over 53,872 person-years, 2017 USD by the medical-care CPI. The COHORT "
                "AVERAGE across all patients, the matching denominator for a case averted "
                "when the case is not selected for severity. Only 1,142 (12.5%) received "
                "augmentation therapy; their $127,537 a year (the drug is $82,002 of it) "
                "is the figure for a patient known to be on therapy, not for an averted "
                "case. ALL-IN: a claims total, so it already contains the augmentation, "
                "transplant and other care the cohort received. TIMING NOT MODELED: the "
                "cohort is patients already diagnosed, so this annual cost belongs to the "
                "years after diagnosis, yet it is charged as a level stream from birth. "
                "That OVERSTATES present value, the unsafe direction (the PKU record's "
                "`start_year` note explains why). No registered source gives an age at "
                "diagnosis, so none is invented here."),
        ),
        CostComponent(
            label="productivity_and_caregiver_loss",
            tier=EvidenceTier.MISSING,
            notes=(
                "KNOWN GAP. Lost work from lung disease is not in a claims total, and it "
                "belongs to a societal rather than a payer perspective, so it must not be "
                "added silently. Direction of the eventual correction is UP."),
        ),
    ),
    health=(
        HealthComponent(
            label="qaly_loss",
            per_year=0.20, years=30, currency_year=None,
            source_ids=(),
            tier=EvidenceTier.ASSUMPTION,
            notes=("ASSUMPTION, not sourced: the legacy row's 0.20 utility decrement over "
                   "30 years. No condition-specific utility is registered in this "
                   "repository."),
        ),
    ),
    acting_costs=(_IVF_PGT_USE,),
    decision_costs=(
        CostComponent(
            label="partner_carrier_screening",
            one_time_usd=_PARTNER_SCREEN_2023_USD, currency_year=2023,
            source_ids=("PMID:36789890",),
            tier=EvidenceTier.PUBLISHED_COST_OF_ILLNESS,
            price_basis=PriceBasis.PUBLISHED_COST, jurisdiction="Australia",
            notes=(
                "TRANSFERRED from the CFTR record: AUD 595 per couple for an expanded "
                "panel. The partner test the carrier registry names here is SERPINA1 "
                "genotyping plus a serum level, priced nowhere in this repository; a "
                "panel price probably overstates it, which biases the result DOWN, the "
                "safe direction."),
        ),
    ),
    notes=(
        "PENETRANCE IS THE WIDEST TERM. The record's range spans the (0.30, 0.70) "
        "registered penetrance as well as the scenarios, so its spread comes mostly from "
        "who in the affected genotype becomes ill, not from a therapy price: no list "
        "price is in it."),
)


CANONICAL_RECORDS: dict[str, ReproductiveRecord] = {
    "CFTR": CFTR_RECORD,
    "SMN1": SMN1_RECORD,
    "HBB": HBB_SCD_RECORD,
    "PAH": PAH_RECORD,
    "SERPINA1": SERPINA1_RECORD,
}


# ── Structural uncertainty ───────────────────────────────────────────────────
# The PSA varies parameters WITHIN a chosen model. It cannot express the choice
# between models, and the choice is worth more than the parameters: the CFTR
# result moves 37x across defensible structures and the PSA interval does not
# contain that. These scenarios are reported side by side and are deliberately
# NOT pooled into one distribution -- averaging a published-cost-only structure
# with a list-price structure would produce a number no source supports.

#: The conservative arm counts components that rest on an observed cost study.
#: A list price is a market fact but not an observation of what anyone paid,
#: so it is excluded here and carried in the upper arm instead.
_OBSERVED_COST_TIERS = (EvidenceTier.PUBLISHED_COST_OF_ILLNESS,
                        EvidenceTier.PUBLISHED_CUA)


def conservative_labels(record: ReproductiveRecord) -> tuple[str, ...]:
    """Cost components resting on an observed study rather than a list price.

    DERIVED FROM THE COMPONENTS, not from a hand-maintained list. This used to
    be the module constant `_PUBLISHED_COST_ONLY`, hardcoded to CFTR's three
    label strings -- so a second record would have silently produced an empty
    conservative arm and a scenario range computed over nothing. Reading the
    tier each component already declares means the scenario structure cannot
    drift from the evidence it claims to summarize.
    """
    return tuple(c.label for c in record.costs
                 if c.is_known and c.tier in _OBSERVED_COST_TIERS
                 and c.price_basis is not PriceBasis.LIST)


def all_known_labels(record: ReproductiveRecord) -> tuple[str, ...]:
    """Every cost component with a number attached, list prices included."""
    return tuple(c.label for c in record.costs if c.is_known)


def _qaly_labels(record: ReproductiveRecord) -> list[str]:
    return [h.label for h in record.health
            if h.is_known and "qaly" in h.label.lower()]


def _cite(record: ReproductiveRecord,
          labels: tuple[str, ...]) -> str:
    """The sources the named components actually rest on."""
    ids: list[str] = []
    for c in record.costs:
        if c.label in labels:
            ids += [i for i in c.source_ids if i not in ids]
    return ", ".join(ids) if ids else "no registered source"


def _scenario_nmbs(record: ReproductiveRecord, *, wtp: float, ancestry: str | None,
                   penetrance: float | None = None) -> dict[str, float | None]:
    """The net monetary benefit of each named scenario, at the record's point
    penetrance or at `penetrance`. One computation for the named scenarios and
    for the ends of a penetrance range, so the two cannot drift apart."""
    cons, known = conservative_labels(record), all_known_labels(record)
    r = record.evaluate(wtp=wtp, include=cons, ancestry=ancestry, penetrance=penetrance)
    r50 = record.evaluate(wtp=wtp, net_price_factor=0.5, include=known, ancestry=ancestry,
                          penetrance=penetrance)
    rl = record.evaluate(wtp=wtp, net_price_factor=1.0, include=known, ancestry=ancestry,
                         penetrance=penetrance)
    return {"conservative_published_costs_only": round(r["expected_cost_averted"] - r["decision_cost"] - r["acting_cost"], 2),
            "conservative_plus_qaly": r["nmb"],
            "estimated_net_price_50pct": r50["nmb"],
            "upper_list_price": rl["nmb"]}


def _penetrance_envelope(record: ReproductiveRecord, low: float, high: float, *, wtp: float,
                         ancestry: str | None) -> tuple[float, float, dict]:
    """The range's ends and its penetrance keys. Unchanged for a record with no `penetrance_range`; otherwise the lowest
    scenario at the low penetrance and the highest at the high one, with the scenarios-only range kept beside them."""
    pr = record.probability.penetrance_range
    if pr is None:
        return low, high, {}
    at_lo = [v for v in _scenario_nmbs(record, wtp=wtp, ancestry=ancestry, penetrance=pr[0]).values() if v is not None]
    at_hi = [v for v in _scenario_nmbs(record, wtp=wtp, ancestry=ancestry, penetrance=pr[1]).values() if v is not None]
    return min(at_lo), max(at_hi), {
        "penetrance_range": [pr[0], pr[1]], "penetrance_basis": record.probability.penetrance_basis,
        "structure_only": {"low": low, "high": high, "why": "the scenarios alone, at the point penetrance"}}


def scenarios(record: ReproductiveRecord, *,
              wtp: float = _param_value("wtp_per_qaly"), ancestry: str | None = None) -> dict:
    """Conservative, reference and upper structures for one record.

    No scenario is selected as "the" answer here. Selection is a judgment about
    evidence and it belongs to whoever reports the number, stated out loud.

    A record that declares `penetrance_range` gets a range over the scenarios
    AND both ends of that range: the low end is the lowest scenario at the low
    penetrance, the high end the highest at the high penetrance (every term
    rises with penetrance, so that is the envelope). The named scenarios stay
    at the record's point penetrance.
    """
    out = {}
    _PUBLISHED_COST_ONLY = conservative_labels(record)
    _ALL_KNOWN = all_known_labels(record)
    _list_priced = [c.label for c in record.costs
                    if c.is_known and c.price_basis is PriceBasis.LIST]
    _qalys = _qaly_labels(record)
    if not _PUBLISHED_COST_ONLY:
        # Refuse rather than return a range computed over nothing.
        return {"_unavailable": {
            "reason": (f"{record.gene}: no cost component rests on an "
                       f"observed cost study, so there is no conservative "
                       f"floor to anchor a range. Known components: "
                       f"{list(_ALL_KNOWN) or 'none'}."),
            "missing_components": list(record.missing_components)}}
    nmb = _scenario_nmbs(record, wtp=wtp, ancestry=ancestry)
    # Conservative: only components resting on a published cost-of-illness
    # study, and no health term, because this record's QALY figure is
    # assumption-tier. This is the floor of what the evidence compels.
    out["conservative_published_costs_only"] = {
        "nmb": nmb["conservative_published_costs_only"],
        "counts": list(_PUBLISHED_COST_ONLY),
        "excludes": ([f"{lbl} (list price)" for lbl in _list_priced]
                     + [f"{lbl} (assumption tier)" for lbl in _qalys]),
        "why": (f"Everything here rests on {_cite(record, _PUBLISHED_COST_ONLY)}"
                f". Nothing rests on a list price or an uncited utility."),
    }
    out["conservative_plus_qaly"] = {
        "nmb": nmb["conservative_plus_qaly"],
        "counts": list(_PUBLISHED_COST_ONLY) + _qalys,
        "why": ("Adds the QALY term, which is assumption-tier and unsourced. "
                "Shown because omitting health entirely also misstates the "
                "case."),
    }
    # Estimated net price. 0.5 is a LEVER, not a finding -- confidential net
    # prices are not sourceable, and this repo does not invent them.
    out["estimated_net_price_50pct"] = {
        "nmb": nmb["estimated_net_price_50pct"],
        "counts": list(_ALL_KNOWN) + _qalys,
        "why": (f"All known components with "
                f"{' and '.join(_list_priced) or 'any list-priced component'} "
                f"at half of list. The factor is a stated lever, not "
                f"evidence; payers do not pay list and the discount is "
                f"confidential."),
    }
    out["upper_list_price"] = {
        "nmb": nmb["upper_list_price"],
        "counts": list(_ALL_KNOWN) + _qalys,
        "why": ("All known components at US list. Evidence-supported -- list "
                "prices are published market facts -- but an upper bound, not "
                "a central estimate."),
    }
    vals = [v["nmb"] for v in out.values() if v["nmb"] is not None]
    low, high, spread = _penetrance_envelope(record, min(vals), max(vals), wtp=wtp, ancestry=ancestry)
    out["_range"] = {
        "low": low, "high": high,
        # A ratio of a negative or zero low end means nothing (at a low carrier
        # frequency the decision cost can exceed the benefit), so none is given.
        "ratio": round(high / max(1.0, low), 1) if low > 0 else None,
        **({} if low > 0 else {"ratio_note": "no ratio: the low end is not positive"}),
        **spread,
        "reference_case": None,
        "why_no_reference": (
            "No scenario is defensible as THE reference case yet. The largest "
            "component is a list price whose net is unknowable from public "
            "sources, the health term is uncited, and two components are "
            "missing and would raise the result -- supportive care and downstream "
            "complications would raise the result. The cost of acting (IVF with "
            "PGT-M for every averting couple, an upper bound for the pathway mix) IS charged in every scenario since 2026-11-24, so each is a lower bound on that side. "
            "Reporting a single point estimate would assert a precision the evidence "
            "does not support."),
        "structural_uncertainty_not_in_psa": True,
        "ancestry": ancestry,
        "carrier_freq_used": record.probability.carrier_freq(ancestry),
        "carrier_freq_is_ancestry_specific":
            record.probability.carrier_freq_is_ancestry_specific(ancestry),
    }
    return out


def waterfall(record: ReproductiveRecord, *, wtp: float = _param_value("wtp_per_qaly")) -> list:
    """What moves the CFTR result from the retired path to the canonical one.

    Each step is one mechanism, applied cumulatively, so the reader can see
    which assumption carries which dollars rather than being handed a delta.
    """
    p = record.probability
    # The retired _ACC path, in its own framework, for the starting point.
    acc_cost, acc_qaly_per_child, acc_decision = 300_000.0, 2.0, 700.0
    w_sym = p.weight
    rows = []

    # 0. Retired path as it stood: cost weighted by p_partner x p_child, QALYs
    #    by p_child alone, $700 decision cost.
    p_child = p.inheritance * (p.penetrance or 1.0)
    start = (p.partner_carrier * p_child * acc_cost
             + p_child * acc_qaly_per_child * wtp * 0.0   # never reached pricing
             - acc_decision)
    rows.append(("retired _ACC path (dead code, cost-only, $700 decision)",
                 round(start, 2), round(start, 2)))

    # 1. Symmetric probability weighting, and uptake introduced.
    v = p.partner_carrier * p.inheritance * (p.penetrance or 1.0) * (p.uptake or 1.0)
    step1 = v * acc_cost - acc_decision
    rows.append(("+ symmetric weighting and uptake cascade (0.667)",
                 round(step1 - start, 2), round(step1, 2)))

    # 2. Treatment-era cost: $300k pre-modulator -> modulator-era components.
    mod = next(c for c in record.costs if c.label == "modulator_acquisition")
    pv_mod = mod.present_value(record.discount_rate_costs, 1.0) or 0.0
    step2 = v * pv_mod - acc_decision
    rows.append(("+ treatment-era cost (modulator at list, replaces $300k)",
                 round(step2 - step1, 2), round(step2, 2)))

    # 3. The components that were missing entirely.
    pv_extra = sum((c.present_value(record.discount_rate_costs) or 0.0)
                   for c in record.costs
                   if c.label in conservative_labels(record))
    step3 = v * (pv_mod + pv_extra) - acc_decision
    rows.append(("+ omitted components (disease mgmt + non-modulator drugs)",
                 round(step3 - step2, 2), round(step3, 2)))

    # 4. Health term.
    q = next((h.present_value(record.discount_rate_health) for h in record.health
              if h.label == "qaly_loss"), 0.0) or 0.0
    step4 = v * (pv_mod + pv_extra) + v * q * wtp - acc_decision
    rows.append((f"+ QALY assumption ({q:.1f} PV at ${wtp:,.0f}/QALY)",
                 round(step4 - step3, 2), round(step4, 2)))

    # 5. Decision cost corrected.
    dec = sum((c.present_value(record.discount_rate_costs) or 0.0)
              for c in record.decision_costs
              if c.label not in _CROSSCHECK_LABELS)
    step5 = v * (pv_mod + pv_extra) + v * q * wtp - dec
    rows.append((f"+ decision cost corrected (${acc_decision:,.0f} -> ${dec:,.2f})",
                 round(step5 - step4, 2), round(step5, 2)))

    # 6. The cost of acting (B11): IVF with PGT-M for every averting couple, at the partner carrier frequency times the averting share.
    if record.acting_costs:
        pv_acting = sum((c.present_value(record.discount_rate_costs) or 0.0) for c in record.acting_costs)
        step6 = step5 - p.partner_carrier * (p.uptake or 1.0) * pv_acting
        rows.append((f"+ cost of acting (IVF with PGT-M for every averting couple, ${pv_acting:,.0f} per use)", round(step6 - step5, 2), round(step6, 2)))
    return rows
