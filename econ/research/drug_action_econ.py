# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""What acting on a drug-response finding is worth against not acting, in QALYs and dollars, with the guideline's own text left out.

Layer: L2 economics. Pure functions and frozen data: nothing here reads a run, a file or the network, and nothing prints advice.

THE OWNER'S RULE (project, 2026-12-13): price the drug-response flags as acting versus not acting while the drug recommendations stay hidden
(`core/pgx_display_policy.py`: DRUG-HIDE-01). So every row built from this module names the finding and the drug, the QALYs and dollars of
the two arms, each cited input and the uncertainty, and describes the action only as `GENERIC_ACTION`, then ends with `POINTER`. No
recommendation, dose figure or phenotype instruction is read from, or written into, any data file here.

WHAT IS PRICED, AND WHAT IS NOT
- UGT1A1 poor metabolizer and irinotecan (`ugt1a1_irinotecan_action`): the person-level value the engine had withheld. Hulshof 2022 measured
  febrile neutropenia in poor metabolizers on a reduced starting exposure (6.5%) against 24% in historical poor metabolizers at the full
  one; it is non-randomized, so the effect is flagged. The cost of an episode is the engine's own 2024 Medicare payment (DRG 809), the QALY
  loss an episode's utility decrement (Nafees 2008) over the length of a US stay (Tai 2017). The chance the drug is ever prescribed is the
  program's labeled ten-year default (`econ.methods.exposure_semantics.PROPOSED_TEN_YEAR_P_RX`), not a measurement; the figure is a
  conditional value (a value if irinotecan is prescribed) and its expectation at that labeled chance.
- CYP2C19 and an antidepressant: NOT priced. `CYP2C19_ANTIDEPRESSANT_GAP` names the missing input (a genotype-specific effect of
  acting on remission, adverse events or cost); the only evaluations are per patient tested with a panel.
- Drug-drug-gene interactions (`DDGI_TABLE`): none is priced. A genotype alone fires them (the run never knows a co-medication), so each is
  priced only where an inhibitor changes the action AND a cited chance of co-prescription AND a measured effect exist. None has both; the table
  names what is missing, and `ddgi_expected` is the arithmetic for the day one does. A flag the engine already prices from the genotype
  alone is `counted_by` that decision, so a second price would count it twice.
- A genome's CIViC predictive evidence (`civic_action_value`): a pure function over a frozen item, level A or B only. The treatment's
  own incremental net monetary benefit is reported separately from the genome's incremental value, because standard care tests germline
  BRCA already.

TWO TOTALS (owner, 2026-12-13: "one engine total and one for the calculated total"). The engine's evidence-qualified total is unchanged:
nothing here enters it. A priced row here is an entry in the projected-value vocabulary (`econ/totals/projected_value`), summed only in the
calculated total, under its own labels. `drug_action_entries` is the one hook, called from `projected_values`.
"""
from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from typing import Any

#: what an economics row says in place of the action (DRUG-HIDE-01)
GENERIC_ACTION = "acting on the finding as the cited guideline describes"
POINTER = "See the CPIC guideline for this drug and phenotype (cpicpgx.org)."

#: the labeled ten-year chance of a prescription is the program's own default; it is not a measurement
IRINOTECAN_P_RX_KEY = "irinotecan_dosing"


@dataclass(frozen=True)
class Input:
    """One cited input: a value, where it comes from, and how firm it is."""

    name: str
    value: float
    source: str                       # the paper's own words and PMID, or the program table it is read from
    kind: str = "published"           # published | calculated | program_default | program_registry
    price_year: int | None = None     # for a dollar input: the year its dollars are stated in
    low: float | None = None
    high: float | None = None
    flag: str = ""


# ── the arithmetic of acting against not acting ──────────────────────────────────────────────────────────────────────────

@dataclass(frozen=True)
class EventAction:
    """A flag whose action changes the chance of one costly event: the chance with and without the action, the event's cost and QALY
    loss, and the cost of the action itself. Every term is an `Input`."""

    key: str
    gene: str
    drug: str
    finding: str
    event: str
    p_not_acting: Input
    p_acting: Input
    event_cost_usd: Input             # restated to the price year by the caller (see `restated`)
    event_disutility: Input           # utility decrement while the event lasts
    event_duration_days: Input
    act_extra_cost_usd: Input
    discount_years: float = 0.25      # events fall in the first treatment cycles; discounted to the middle of the first six months
    exposure: Input | None = None     # the chance the drug is ever prescribed (a labeled default), for the expectation only
    flags: tuple[str, ...] = ()


@dataclass(frozen=True)
class ActResult:
    """Both arms and the difference, per person who is prescribed the drug (a value if prescribed)."""

    qaly_not_acting: float            # a loss, negative
    qaly_acting: float
    cost_not_acting: float            # expected event cost
    cost_acting: float                # expected event cost plus the cost of the action
    dqaly: float                      # QALYs gained by acting
    dcost: float                      # dollars spent by acting (negative when acting saves)
    nmb: float                        # dqaly x the threshold less dcost
    discount_factor: float


def qaly_per_event(a: EventAction) -> float:
    return float(a.event_disutility.value) * float(a.event_duration_days.value) / 365.25


def discount_factor(rate: float, years: float) -> float:
    return 1.0 / (1.0 + float(rate)) ** float(years)


def price_event_action(a: EventAction, *, wtp: float, rate: float, p_acting: float | None = None,
                       event_cost: float | None = None) -> ActResult:
    """The two arms of `a` at the program's willingness to pay and discount rate. `p_acting` and `event_cost` override the base inputs
    (the uncertainty scenarios); nothing else varies."""
    p0, p1 = float(a.p_not_acting.value), float(a.p_acting.value if p_acting is None else p_acting)
    cost = float(a.event_cost_usd.value if event_cost is None else event_cost)
    q, df = qaly_per_event(a), discount_factor(rate, a.discount_years)
    qn, qa = -p0 * q * df, -p1 * q * df
    cn, ca = p0 * cost * df, p1 * cost * df + float(a.act_extra_cost_usd.value)
    dq, dc = qa - qn, ca - cn
    return ActResult(round(qn, 6), round(qa, 6), round(cn, 2), round(ca, 2), round(dq, 6), round(dc, 2),
                     round(dq * float(wtp) - dc, 2), round(df, 6))


def clopper_pearson(k: int, n: int, alpha: float = 0.05) -> tuple[float, float]:
    """The exact binomial interval for k events in n, by bisection on the binomial tail (no table, no library)."""
    if n <= 0 or not 0 <= k <= n:
        raise ValueError("k events in n, with 0 <= k <= n")

    def cdf(x: int, p: float) -> float:           # P(X <= x)
        return sum(math.comb(n, i) * p ** i * (1.0 - p) ** (n - i) for i in range(x + 1))

    def bisect(rising: bool, f) -> float:        # the p where f(p) = alpha / 2
        lo, hi = 0.0, 1.0
        for _ in range(80):
            mid = (lo + hi) / 2.0
            above = f(mid) > alpha / 2.0
            lo, hi = (lo, mid) if above == rising else (mid, hi)
        return (lo + hi) / 2.0

    lower = 0.0 if k == 0 else bisect(True, lambda p: 1.0 - cdf(k - 1, p))     # P(X >= k) rises with p
    upper = 1.0 if k == n else bisect(False, lambda p: cdf(k, p))              # P(X <= k) falls with p
    return lower, upper


# ── UGT1A1 poor metabolizer and irinotecan ───────────────────────────────────────────────────────────────────────────────

HULSHOF = "Hulshof EC et al., Eur J Cancer 2022;162:148-157 (PMID 34998046)"
NAFEES = "Nafees B et al., Health Qual Life Outcomes 2008;6:84 (PMID 18939982), Table 2 of the full text: febrile neutropenia -0.09002 (SE 0.01633)"
TAI = "Tai E et al., J Oncol Pract 2017;13(6):e552-e561 (PMID 28437150): adult cancer-related neutropenia stays, mean 9.6 days, $24,770 per stay in 2012"
_PMN = 31                                  # UGT1A1 poor metabolizers who received the reduced starting exposure (Hulshof 2022)
_PMK = 2                                   # 6.5% of 31 is 2.0 febrile neutropenia episodes (calculated from the printed rate)


def ugt1a1_irinotecan_action(*, event_cost_2024_usd: float, event_cost_year: int, high_cost_2012_usd: float = 24_770.0,
                             p_rx_ten_year: float | None = None) -> EventAction:
    """The UGT1A1 *28/*28 (or *28/*93) poor metabolizer on irinotecan, acting against not acting. `event_cost_*` is the engine's own febrile
    neutropenia admission (2024 Medicare, DRG 809) already restated by the caller to the price year."""
    lo, hi = clopper_pearson(_PMK, _PMN)
    return EventAction(
        key="irinotecan_person_level", gene="UGT1A1", drug="irinotecan", finding="UGT1A1 poor metabolizer and irinotecan",
        event="febrile neutropenia in the first two cycles",
        p_not_acting=Input("chance of febrile neutropenia, not acting", 0.24, f"{HULSHOF}: 24% in historical UGT1A1 poor metabolizers at the full starting exposure",
                           flag="a historical control, not a concurrent one"),
        p_acting=Input("chance of febrile neutropenia, acting", 0.065, f"{HULSHOF}: 6.5% (2 of 31 poor metabolizers), P = 0.04 against the historical 24%",
                       low=round(lo, 4), high=round(hi, 4),
                       flag="non-randomized; the interval is the exact binomial interval for 2 of 31, calculated here"),
        event_cost_usd=Input("cost of a febrile neutropenia admission", float(event_cost_2024_usd),
                             "the engine's cost registry: febrile neutropenia admission, Medicare fee-for-service, MS-DRG 809, 2024", "program_registry",
                             price_year=event_cost_year, low=float(event_cost_2024_usd), high=float(high_cost_2012_usd),
                             flag=f"the high end is {TAI}, restated to the price year"),
        event_disutility=Input("QALY decrement while febrile neutropenia lasts", 0.09002, NAFEES, "published", low=0.09002 - 1.96 * 0.01633,
                               high=0.09002 + 1.96 * 0.01633, flag="UK general-public standard gamble in second-line lung cancer, not colorectal"),
        event_duration_days=Input("days a febrile neutropenia episode lasts", 9.6, TAI, "published",
                                  flag="the mean length of a US stay; a lower bound on the episode"),
        act_extra_cost_usd=Input("extra cost of acting, beyond the event costs", 0.0,
                                 "the genotype is already in hand from the sequencing; the reduced starting exposure adds no priced item", "calculated"),
        exposure=(None if p_rx_ten_year is None else
                  Input("ten-year chance irinotecan is prescribed", float(p_rx_ten_year),
                        "the program's labeled derived default (econ.methods.exposure_semantics.PROPOSED_TEN_YEAR_P_RX); not a measurement", "program_default",
                        flag="no US count of irinotecan patients was found (the national drug-use survey omits infused drugs)")),
        flags=("Hulshof 2022 is a prospective non-randomized study with historical controls and 31 poor metabolizers",
               "the study's 183 euro saving is per patient tested, not per poor metabolizer, and is not used",
               "a reduced exposure left SN-38 exposure 32% above a standard-dosed cohort and tumor response was not the endpoint, so no efficacy "
               "harm is priced: a gap, not a zero"))


def ugt1a1_scenarios(a: EventAction, *, wtp: float, rate: float, high_cost_restated: float) -> dict[str, ActResult]:
    """Low, base and high: the effect's exact interval and the two event costs (the engine's Medicare payment and the 2012 US hospital cost)."""
    return {"low": price_event_action(a, wtp=wtp, rate=rate, p_acting=a.p_acting.high),
            "base": price_event_action(a, wtp=wtp, rate=rate),
            "high": price_event_action(a, wtp=wtp, rate=rate, p_acting=a.p_acting.low, event_cost=high_cost_restated)}


# ── CYP2C19 and an antidepressant: the gap ───────────────────────────────────────────────────────────────────────────────

CYP2C19_ANTIDEPRESSANT_GAP = (
    "no value is estimated: the evidence that exists prices a pharmacogenomic panel per patient tested (PRIME Care, Oslin et al., JAMA 2022, "
    "PMID 35819423: remission over 24 weeks, odds ratio 1.28, 95% CI 1.05 to 1.57, in 1,944 veterans, no result by CYP2C19 phenotype), "
    "so the missing input is a genotype-specific effect of acting on remission, adverse events or cost for a CYP2C19 poor or ultrarapid "
    "metabolizer; allocating the panel's effect to one gene would need a printed ratio by phenotype, and none was found")


# ── drug-drug-gene interactions ──────────────────────────────────────────────────────────────────────────────────────────

@dataclass(frozen=True)
class Ddgi:
    """An interaction in which an inhibitor can change a gene's functional phenotype for a drug. Never read from the program's static
    `ddi` lists: those carry recommendation text. Citations are the trial or guideline that names the interaction."""

    key: str
    drug: str
    gene: str
    inhibitors: str                    # the class, in plain words
    effect_measured: str               # "null" | "none" : what is known of acting on the interaction
    production: tuple[str, ...]        # the engine's own decisions that price the flag from the genotype alone
    p_coprescribed: Input | None       # a cited chance the inhibitor is co-prescribed: None where none was found
    reason: str
    citations: tuple[str, ...]


DDGI_TABLE: tuple[Ddgi, ...] = (
    Ddgi("clopidogrel_cyp2c19_ppi", "clopidogrel", "CYP2C19", "proton-pump inhibitors that inhibit CYP2C19", "null",
         ("clopidogrel", "clopidogrel_stroke"), None,
         "a randomized trial of clopidogrel with omeprazole against placebo found no difference in cardiovascular events (hazard ratio 0.99, "
         "95% CI 0.68 to 1.44; COGENT, PMID 20925534), so no effect of acting on this interaction is measured; the CPIC guideline "
         "(PMID 35034351) is genotype-based. The missing input is a cited chance of co-prescription and a measured effect",
         ("PMID 20925534", "PMID 35034351")),
    Ddgi("warfarin_cyp2c9_inhibitors", "warfarin", "CYP2C9", "drugs that inhibit CYP2C9", "none", ("warfarin",), None,
         "no study located measures the effect on bleeding or clotting of acting on a CYP2C9 inhibitor beyond genotype; the CPIC guideline "
         "(PMID 28198005) is genotype-based. The missing inputs are a cited chance of co-prescription and a measured effect",
         ("PMID 28198005",)),
    Ddgi("codeine_tramadol_cyp2d6_inhibitors", "codeine or tramadol", "CYP2D6", "strong CYP2D6 inhibitors", "none", (), None,
         "a normal metabolizer on a strong inhibitor behaves like a reduced-function one; the engine already prices a reduced-function "
         "CYP2D6 result for these opioids at zero, from the measured null it found, so the interaction would inherit that zero; the CPIC guideline "
         "(PMID 33387367) is genotype-based. The missing input is a cited chance of co-prescription",
         ("PMID 33387367",)),
    Ddgi("tamoxifen_cyp2d6_inhibitors", "tamoxifen", "CYP2D6", "strong CYP2D6 inhibitors", "none", (), None,
         "the CPIC guideline (PMID 29385237) reports lower endoxifen and a higher chance of recurrence in some studies of strong inhibitors; "
         "no randomized comparison of acting against not acting on the interaction was located. The missing inputs are a cited chance "
         "of co-prescription and a measured effect on recurrence",
         ("PMID 29385237",)),
    Ddgi("ssri_cyp2c19_inhibitors", "citalopram, escitalopram or sertraline", "CYP2C19", "drugs that inhibit CYP2C19", "none", (), None,
         "the same missing input as the CYP2C19 finding itself (a genotype-specific effect of acting), compounded by the missing chance of "
         "co-prescription", ("PMID 35819423",)),
)


def ddgi_expected(entry: Ddgi, value_if_flagged: float, p_coprescribed: float) -> float:
    """The expectation of a phenoconverted flag: the value the engine gives the same flag from the genotype alone, times the chance the
    inhibitor is co-prescribed. Priced only for an entry with a measured effect and a cited chance; here the arithmetic, for the day both exist."""
    if not 0.0 <= float(p_coprescribed) <= 1.0:
        raise ValueError("a probability is between 0 and 1")
    if entry.effect_measured == "none":
        raise ValueError(f"{entry.key}: no measured effect of acting on this interaction, so it is not priced")
    if entry.effect_measured == "null":
        return 0.0                                  # a measured null: no effect to price, whatever the chance of co-prescription
    return round(float(value_if_flagged) * float(p_coprescribed), 2)


def ddgi_status(entry: Ddgi, *, code: str, priced_decisions: Sequence[str]) -> tuple[str, str, str | None]:
    """(kind, reason, counted_by) for one interaction on this genome: `counted_by` names the engine's decision that already prices the
    flag from the genotype alone, else None. kind is "counted" or "gap"."""
    held = next((d for d in entry.production if d in set(priced_decisions)), None)
    if held and code in ("PM", "IM"):
        return ("counted",
                f"this genome's genotype alone already puts the flag in the engine's own decision ({held}); an inhibitor can only move a "
                "normal metabolizer toward it, so a second price would count the same flag twice", held)
    return "gap", f"not priced: {entry.reason}", None


# ── the engine's own priced flags, restated as acting against not acting ─────────────────────────────────────────────────

@dataclass(frozen=True)
class ProductionFlag:
    decision: str
    gene: str
    dqaly: float
    dcost: float
    nmb: float
    sources: tuple[str, ...]
    status: str


def production_flags(modeled_total: Mapping[str, Any] | None, *, wtp: float) -> list[ProductionFlag]:
    """Each decision the engine prices from a genotype, as the QALYs gained and the dollars spent by acting (its own `health_if_exposed`, the
    cost recovered from the net monetary benefit identity: nmb = dqaly x threshold less dcost). Restated, never recomputed."""
    out = []
    for d in (modeled_total or {}).get("decisions") or ():
        h, v = d.get("health_if_exposed"), d.get("value_if_exposed")
        if not isinstance(h, Mapping) or h.get("dqaly") is None or v is None:
            continue
        dq = float(h["dqaly"])
        out.append(ProductionFlag(str(d.get("decision") or ""), "/".join(d.get("genes") or ()), dq, round(dq * float(wtp) - float(v), 2),
                                  round(float(v), 2), tuple(str(s) for s in d.get("sources") or ()), str(d.get("status") or "")))
    return out


# ── CIViC predictive evidence ────────────────────────────────────────────────────────────────────────────────────────────

@dataclass(frozen=True)
class CivicEvidence:
    """One CIViC evidence item reduced to what the arithmetic needs."""

    gene: str
    variant: str
    drug: str
    evidence_level: str                # A or B only is valued
    disease: str
    evidence_type: str = "PREDICTIVE"
    significance: str = "SENSITIVITYRESPONSE"
    direction: str = "SUPPORTS"
    pmid: str = ""


@dataclass(frozen=True)
class TreatmentCea:
    """A published cost-effectiveness result for the drug in the disease: the treatment against the usual alternative, per patient treated."""

    drug: str
    disease: str
    dqaly: float
    dcost_usd: float
    price_year: int | None
    source: str
    flags: tuple[str, ...] = ()


@dataclass(frozen=True)
class CivicValue:
    eligible: bool
    reason: str
    treatment_dqaly: float | None = None
    treatment_dcost: float | None = None              # in the price year when the source states its year; else as printed
    treatment_inmb: float | None = None               # the treatment's own incremental net monetary benefit, per patient treated
    icer: float | None = None
    favorable: bool | None = None
    p_standard_care_tests: float | None = None
    genome_incremental: float | None = None           # the genome's value to a person who develops the disease, never added to the treatment's
    notes: tuple[str, ...] = field(default_factory=tuple)


def civic_action_value(ev: CivicEvidence, cea: TreatmentCea, *, wtp: float, p_standard_care_tests: float,
                       to_price_year: Any = None) -> CivicValue:
    """The value of acting on a CIViC predictive finding, in two figures kept apart.

    1. `treatment_inmb`: the treatment's incremental net monetary benefit against usual care, per patient treated, at the threshold. It is the
       treatment's, whoever finds the variant, so a costly drug can be unfavorable here whatever the genome did.
    2. `genome_incremental`: what the genome adds. Standard care already tests germline BRCA at a published rate, so the genome changes
       the course only for the share standard care would miss: (1 - rate) x the treatment's net benefit where that is positive, and zero where it
       is not (a finding does not make an unfavorable therapy favorable). It applies once the person develops the disease; the chance of that
       is not in this function.

    Only level A or B, predictive, supports, sensitivity or response evidence is valued. `to_price_year(amount, year)` restates a dollar figure
    whose year is stated; a figure with no stated year is used as printed and flagged."""
    if str(ev.evidence_level).strip().upper() not in ("A", "B"):
        return CivicValue(False, f"evidence level {ev.evidence_level!r} is not A or B")
    if (ev.evidence_type.upper(), ev.significance.upper(), ev.direction.upper()) != ("PREDICTIVE", "SENSITIVITYRESPONSE", "SUPPORTS"):
        return CivicValue(False, "not predictive evidence that the variant supports sensitivity or response to the drug")
    if ev.drug.strip().lower() != cea.drug.strip().lower() or ev.disease.strip().lower() != cea.disease.strip().lower():
        return CivicValue(False, "the cost-effectiveness result is for another drug or disease than the evidence item")
    if not 0.0 <= float(p_standard_care_tests) <= 1.0:
        raise ValueError("a probability is between 0 and 1")
    notes = list(cea.flags)
    dcost = float(cea.dcost_usd)
    if cea.price_year is not None and to_price_year is not None:
        dcost = float(to_price_year(dcost, int(cea.price_year)))
    else:
        notes.append("the source's price year is not stated in the abstract, so its dollars are used as printed, not restated")
    inmb = float(cea.dqaly) * float(wtp) - dcost
    icer = None if cea.dqaly <= 0 else dcost / float(cea.dqaly)
    genome = max(inmb, 0.0) * (1.0 - float(p_standard_care_tests))
    return CivicValue(True, "level A or B predictive evidence", round(float(cea.dqaly), 4), round(dcost, 2), round(inmb, 2),
                      None if icer is None else round(icer, 2), inmb > 0, float(p_standard_care_tests), round(genome, 2), tuple(notes))


# ── the hook into the calculated total ───────────────────────────────────────────────────────────────────────────────────

def _price_year_dollars(amount: float, year: int) -> float:
    from econ.parameters.currency import usd
    return float(usd(float(amount), int(year)))


def ugt1a1_action_for_run() -> tuple[EventAction, dict[str, ActResult], dict[str, float]]:
    """The UGT1A1 model with the program's own registry cost and labeled chance, at the program's threshold and rate."""
    from econ.methods.exposure_semantics import PROPOSED_TEN_YEAR_P_RX
    from econ.parameters.cost_utility_registry import COSTS
    from econ.parameters.params import PRICE_YEAR, value
    item = COSTS["febrile_neutropenia_admission"]
    wtp, rate = float(value("wtp_per_qaly")), float(value("discount_rate"))
    cost = _price_year_dollars(item.value, item.price_year)
    a = ugt1a1_irinotecan_action(event_cost_2024_usd=cost, event_cost_year=int(PRICE_YEAR),
                                 p_rx_ten_year=PROPOSED_TEN_YEAR_P_RX.get(IRINOTECAN_P_RX_KEY))
    high = _price_year_dollars(24_770.0, 2012)
    return a, ugt1a1_scenarios(a, wtp=wtp, rate=rate, high_cost_restated=high), {"wtp": wtp, "rate": rate, "high_cost": high}


def ugt1a1_entry(base: Mapping[str, Any]) -> dict[str, Any]:
    """The UGT1A1 finding's entry in the projected-value vocabulary: a CONDITIONAL value (if irinotecan is prescribed) and its expectation at the
    program's labeled ten-year chance, which is what the calculated total sums. The base entry's own shown values stay."""
    from econ.totals import projected_value as pv
    a, sc, ctx = ugt1a1_action_for_run()
    r = sc["base"]
    p = float(a.exposure.value) if a.exposure else None
    ins = {"chance of febrile neutropenia, not acting": a.p_not_acting.value, "chance of febrile neutropenia, acting": a.p_acting.value,
           "QALYs gained by acting": r.dqaly, "dollars spent by acting (negative is a saving)": r.dcost,
           "value if irinotecan is prescribed (USD)": r.nmb, **({"ten-year chance irinotecan is prescribed (labeled default)": p} if p else {})}
    return {**base, "state": pv.CONDITIONAL, "why": "", "sound_text": "Conditional: a value exists only if irinotecan is prescribed",
            "conditional_value": r.nmb, "context": "irinotecan is prescribed",
            "projected_value": None if p is None else round(r.nmb * p, 2), "projected_terms": {"inputs": ins, "net": r.nmb},
            "assumptions": [*(a.flags), "the ten-year chance of a prescription is the program's labeled derived default, not a measurement"],
            "source": "; ".join([HULSHOF, NAFEES, TAI, a.event_cost_usd.source]),
            "pointer": f"{GENERIC_ACTION}: {r.nmb:,.2f} USD per person prescribed irinotecan. {POINTER}", "decision": "irinotecan_person_level"}


def drug_action_entries(entries: list[dict], modeled_total: Mapping[str, Any] | None, economics_result: Mapping[str, Any] | None = None) -> list[dict]:
    """`entries` with the drug-action findings priced: the UGT1A1 poor-metabolizer row the engine withheld becomes a conditional value that the
    calculated total sums at the program's labeled chance. Entries of any other state, gene or phenotype are returned unchanged and in order;
    the evidence-qualified total is never touched."""
    out = []
    for e in entries:
        gene = str(e.get("gene") or "").strip().upper()
        text = str(e.get("finding") or "").lower()
        if gene == "UGT1A1" and e.get("state") == "no_model_yet" and "poor" in text and "irinotecan" in text:
            e = ugt1a1_entry(e)
        out.append(e)
    return out


# ── CIViC drug-response items, priced from a genome's matched level A or B items ────────────────────────────────────────

def civic_pointer() -> str:
    """The row's last sentence: the only pointer a CIViC drug-response row carries (the guideline's own text is never read or printed). It lives in `core/pgx_display_policy.py`."""
    from core.pgx_display_policy import cancer_treatment_pointer
    return cancer_treatment_pointer()


CIVIC_KEY = "civic_drug_action"
CIVIC_CATEGORY = "Cancer drug response (germline)"
_CIVIC_LEVELS = ("A", "B")


@dataclass(frozen=True)
class CancerChance:
    """A cited probability that a carrier develops the cancer, with the paper's own 95% interval."""

    value: float
    low: float
    high: float
    source: str


@dataclass(frozen=True)
class CivicPricing:
    """What is needed to price one gene, drug and cancer type: the treatment's published cost-effectiveness, the published share of patients standard care already tests
    for germline BRCA, and, where one is cited, the chance a carrier develops the cancer."""

    gene: str
    drug: str
    disease: str
    cea: TreatmentCea
    p_standard_care_tests: float
    p_tests_source: str
    chance: CancerChance | None


_OLAPARIB_CEA = TreatmentCea(
    "olaparib", "ovarian cancer", 2.93, 152_545.0, None,
    "Cost-effectiveness of olaparib maintenance against surveillance, newly diagnosed advanced ovarian cancer with a BRCA1/2 mutation, US payer, lifetime horizon "
    "(Gynecol Oncol 2020, PMID 32951894, doi 10.1016/j.ygyno.2020.08.013: +2.93 QALYs, +152,545 USD)",
    ("the model covers a germline or somatic BRCA mutation, not germline alone",))
_BRCA_TESTING = ("Shi L et al., Breast Cancer Res Treat 2025 (PMID 40853608, doi 10.1007/s10549-025-07618-5): 47% of commercially insured women aged 18 to 64 with "
                 "newly diagnosed epithelial ovarian cancer had germline BRCA testing, 2016-2021")
_KUCHENBAECKER = ("Kuchenbaecker KB et al., JAMA 2017;317:2402-2416 (PMID 28632866, doi 10.1001/jama.2017.7112): cumulative ovarian cancer risk to age 80, {g} carriers, "
                  "{v}% (95% CI {lo}% to {hi}%)")

#: the priced combinations. A gene and cancer type with no entry here, or an entry with no `chance`, gets no expected value.
CIVIC_PRICING: tuple[CivicPricing, ...] = (
    CivicPricing("BRCA1", "olaparib", "ovarian cancer", _OLAPARIB_CEA, 0.47, _BRCA_TESTING,
                 CancerChance(0.44, 0.36, 0.53, _KUCHENBAECKER.format(g="BRCA1", v=44, lo=36, hi=53))),
    CivicPricing("BRCA2", "olaparib", "ovarian cancer", _OLAPARIB_CEA, 0.47, _BRCA_TESTING,
                 CancerChance(0.17, 0.11, 0.25, _KUCHENBAECKER.format(g="BRCA2", v=17, lo=11, hi=25))),
)


def _pricing_for(gene: str, drugs: Sequence[str], disease: str, table: Sequence[CivicPricing]) -> CivicPricing | None:
    if len(drugs) != 1:                      # a combination or a list of alternatives is not the monotherapy the cost-effectiveness result is for
        return None
    for p in table:
        if (p.gene.upper() == gene.strip().upper() and p.drug.lower() == drugs[0].strip().lower() and p.disease.lower() == disease.strip().lower()):
            return p
    return None


def civic_assessments(matches: Sequence[Mapping[str, Any]] | None, *, wtp: float | None = None, to_price_year: Any = None,
                      table: Sequence[CivicPricing] | None = None) -> list[dict]:
    """One assessment per distinct level A or B drug-response item of the genome's matched CIViC entries (`core.evidence_packs.civic_file_matches`; the matching rules are that
    function's, unchanged). Each is a dict with `status`: "valued" (a conditional value and a cited chance: an expected value), "conditional" (a conditional value, no cited
    chance: in no total) or "no_value" (with its reason). Only the gene, variant name, drug names, disease and level of an item are read; its statement and significance never are."""
    if wtp is None:
        from econ.parameters.params import value as _value
        wtp = float(_value("wtp_per_qaly"))
    if to_price_year is None:
        to_price_year = _price_year_dollars
    tbl = CIVIC_PRICING if table is None else tuple(table)
    out: list[dict] = []
    seen: set[tuple] = set()
    for m in matches or ():
        for e in m.get("treatment") or ():
            level = str(e.get("evidence_level") or "").strip().upper()
            if level not in _CIVIC_LEVELS:
                continue
            gene, variant, disease = str(e.get("gene") or ""), str(e.get("variant") or ""), str(e.get("disease") or "")
            drugs = [str(d) for d in e.get("drugs") or ()]
            key = (gene.upper(), tuple(sorted(d.lower() for d in drugs)), disease.lower())      # the value depends on the gene, drug and cancer only: one row, whichever item or class matched
            if not gene or not drugs or key in seen:
                continue
            seen.add(key)
            base = {"gene": gene, "variant": variant, "drugs": drugs, "disease": disease, "level": level, "pmid": str(e.get("pmid") or ""),
                    "evidence_id": str(e.get("evidence_id") or ""),
                    "matched_by_class": m.get("kind") == "class", "reported_variant": str(m.get("variant") or m.get("hgvs_p") or "")}
            pr = _pricing_for(gene, drugs, disease, tbl)
            if pr is None:
                out.append({**base, "status": "no_value", "reason": "no published cost-effectiveness result for this drug in this cancer is registered, so no value is computed"})
                continue
            v = civic_action_value(CivicEvidence(gene, variant, drugs[0], level, disease, pmid=base["pmid"]), pr.cea, wtp=wtp,
                                   p_standard_care_tests=pr.p_standard_care_tests, to_price_year=to_price_year)
            if not v.eligible:
                out.append({**base, "status": "no_value", "reason": v.reason})
                continue
            if not v.genome_incremental:
                out.append({**base, "status": "no_value", "treatment_inmb": v.treatment_inmb, "icer": v.icer,
                            "reason": "the treatment is not favorable at the program's willingness to pay, so the genome adds no value by this model"})
                continue
            ch = pr.chance
            a = {**base, "status": "valued" if ch else "conditional", "treatment_dqaly": v.treatment_dqaly, "treatment_dcost": v.treatment_dcost,
                 "treatment_inmb": v.treatment_inmb, "icer": v.icer, "genome_conditional": v.genome_incremental, "p_standard_care_tests": pr.p_standard_care_tests,
                 "notes": list(v.notes), "sources": [pr.cea.source, pr.p_tests_source] + ([ch.source] if ch else []), "wtp": float(wtp)}
            if ch:
                a.update({"chance": ch.value, "chance_low": ch.low, "chance_high": ch.high,
                          "expected": round(v.genome_incremental * ch.value, 2), "expected_low": round(v.genome_incremental * ch.low, 2),
                          "expected_high": round(v.genome_incremental * ch.high, 2)})
            out.append(a)
    return out


def _civic_label(a: Mapping[str, Any]) -> str:
    named = f"{a['gene']} {a['variant']}".strip()
    by = f" (matched by class; the reported variant is {a['reported_variant']})" if a.get("matched_by_class") and a.get("reported_variant") else ""
    return f"{named}{by}: {', '.join(a['drugs'])} in {a['disease']} (CIViC level {a['level']})"


def civic_entry(a: Mapping[str, Any]) -> dict | None:
    """The assessment in the projected-value vocabulary, or None when it has no value. A "valued" one carries its expected value (the conditional value times the cited chance), which the
    calculated total sums and no other total does; a "conditional" one carries only the conditional value, never summed."""
    if a["status"] not in ("valued", "conditional"):
        return None
    from econ.totals import projected_value as pv
    ctx = f"the person develops {a['disease']}"
    ins = {"treatment net monetary benefit, per patient treated (USD)": a["treatment_inmb"], "share standard care already tests": a["p_standard_care_tests"],
           "value to the genome if the cancer develops (USD)": a["genome_conditional"], **({"chance a carrier develops the cancer": a["chance"]} if "chance" in a else {})}
    assumptions = [*a["notes"], "the chance is the cited cumulative risk to age 80, not adjusted for the person's age"] if "chance" in a else \
        [*a["notes"], "no cited chance that a carrier develops the cancer, so no expected value"]
    return {"finding": _civic_label(a), "gene": a["gene"], "category": CIVIC_CATEGORY,
            "why": "a level A or B CIViC drug-response item for a variant this file carries; priced as acting against not acting", "label": "Calculated from published inputs, conditional",
            "state": pv.CONDITIONAL, "sound_value": None, "sound_text": f"Conditional: a value exists only if {ctx}", "conditional_value": a["genome_conditional"], "context": ctx,
            "projected_value": a.get("expected"), "projected_terms": {"inputs": ins, "net": a["genome_conditional"]}, "assumptions": assumptions,
            "source": "; ".join(a["sources"]), "pointer": f"{GENERIC_ACTION}. {civic_pointer()}", "model_key": CIVIC_KEY,
            "in_engine_total": False, "in_calculated_total": "expected" in a}


def civic_research_row(a: Mapping[str, Any]):
    """The "Other modeled values" row (`econ/adapters/rows.py`): the treatment's net benefit as context, the genome's value as acting against not acting, and the expected value where a
    cited chance exists. A no-value assessment is a not-computed row with its reason."""
    from econ.adapters import rows as AR
    mods = ("econ.research.drug_action_econ",)
    label = _civic_label(a)
    if a["status"] == "no_value":
        return AR.no_value_row(adapter=CIVIC_KEY, source_module=mods[0], model_key=CIVIC_KEY, label=label, status=AR.NOT_COMPUTED,
                               reason=f"{a['reason']}. {GENERIC_ACTION[0].upper() + GENERIC_ACTION[1:]}. {civic_pointer()}", modules=mods, modules_used=mods, genes=(a["gene"],))
    exact = AR.exact_usd_text
    t_text, t_fig = exact(a["treatment_inmb"])
    g_text, g_fig = exact(a["genome_conditional"])
    valued = a["status"] == "valued"
    figs = [t_fig, g_fig, round(a["p_standard_care_tests"] * 100), round((1 - a["p_standard_care_tests"]) * 100), round(a["treatment_dqaly"], 2), a["wtp"]]
    details = [AR.Detail("Treatment, as context", f"net monetary benefit {t_text} per patient treated against usual care (incremental QALYs {a['treatment_dqaly']:.2f}); "
                         "this is the treatment's own value, whoever finds the variant, and is not added to the genome's", (t_fig, round(a["treatment_dqaly"], 2))),
               AR.Detail("The genome's value of knowing", f"{g_text} if the person develops {a['disease']}: acting against not acting, for the {round((1 - a['p_standard_care_tests']) * 100)}% "
                         "of patients standard care would not already test", (g_fig, round((1 - a["p_standard_care_tests"]) * 100)))]
    if valued:
        e_text, e_fig = exact(a["expected"])
        lo_text, lo_fig = exact(a["expected_low"])
        hi_text, hi_fig = exact(a["expected_high"])
        pc, pl, ph = round(a["chance"] * 100), round(a["chance_low"] * 100), round(a["chance_high"] * 100)
        figs += [e_fig, lo_fig, hi_fig, pc, pl, ph, 80, 95]
        details.append(AR.Detail("Chance a carrier develops the cancer", f"{pc}% (95% CI {pl}% to {ph}%), cumulative risk to age 80", (pc, pl, ph, 80)))
        details.append(AR.Detail("Expected value", f"{g_text} times {pc}% = {e_text}", (g_fig, pc, e_fig)))
        value, low, high = float(a["expected"]), float(a["expected_low"]), float(a["expected_high"])
        units, kind = "USD, expected (the conditional value times the cited chance of the cancer)", "the cited 95% interval of the chance of the cancer; the treatment's own net benefit has no interval"
        tail = ("The expected value is in the calculated total and in no engine total. ")
        display = (("value", e_text), ("interval", f"range {lo_text} to {hi_text}"), ("caption", "Expected value to the genome"))
    else:
        value, low, high = float(a["genome_conditional"]), None, None
        units, kind = "USD, if the person develops the cancer (conditional)", ""
        tail = "No cited chance that a carrier develops this cancer exists in the registry, so there is no expected value and this figure is in no total. "
        display = (("value", g_text), ("caption", f"Conditional on developing {a['disease']}; in no total"))
    caveat = (f"Conditional on the person developing {a['disease']}. The cost-effectiveness source states no price year, so its dollars are used as printed. " + tail
              + f"{GENERIC_ACTION[0].upper() + GENERIC_ACTION[1:]}. {civic_pointer()}")
    return AR.ResearchRow(
        adapter=CIVIC_KEY, source_module=mods[0], model_key=CIVIC_KEY, label=label, quantity=AR.NMB, status=AR.CONDITIONAL, genes=(a["gene"],), value=value, units=units, low=low, high=high,
        interval_kind=kind, price_year=AR.price_year(), perspective=AR.PAYER, main_report=True, modules=mods, modules_used=mods, caveat=caveat,
        basis="; ".join(a["sources"]) + ". " + " ".join(a["notes"]), sources=tuple(a["sources"]), model_grade=AR.grade(CIVIC_KEY)["line"], model_grade_level=AR.grade(CIVIC_KEY)["level"],
        display=display, details=tuple(details), figures=tuple(float(f) for f in figs))


def civic_research_row_dict(a: Mapping[str, Any]) -> dict | None:
    r = civic_research_row(a)
    d = r.as_dict()
    d["in_calculated_total"] = a["status"] == "valued"
    d["in_engine_total"] = False
    if d.get("research_caveat"):
        d["research_caveat"] = ("Research model, not clinically supported: " + ("added to the calculated total only; never added to the engine total or to any headline."
                                                                                 if a["status"] == "valued" else "shown beside its reason and added to no total or headline."))
    return d
