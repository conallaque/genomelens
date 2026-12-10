# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The modeled value of every finding, combined once. NOT the qualified total.

PROJECT DECISION, 2026-09-24. Every finding is priced and reaches a headline.
Where a parameter has no source the model's default is used and the value is
labeled as resting on it; where a trial measured the effect and found none,
the measured result is used; a finding with no disease model of its own is
NOT given the generic one -- it waits for a reviewed, sourced anchor in
`REVIEWED_ANCHORS`.

WHAT THIS IS NOT. This figure is modeled and unresolved. The authoritative
qualified total (`QualifiedEconomics.total()`) is untouched and still reports
None when nothing qualifies. The two are published side by side and are never
added.

ONE ESTIMAND. Findings acting on the same disease may only be combined by the
pooled engine (`engine.evaluate_pools`), which combines them on the risk scale
and charges one cost of illness; adding them one by one prevents the same
event several times. Drug-response findings have no disease pool, so each
gene-drug pair is restated as a net monetary benefit on the pooled engine's own
horizon, mid-horizon discounting and marginal-cost convention, from the same
curated parameters the report displays. The test is sunk for a genome already
sequenced (project, 2026-09-25): its price does not change whether acting on a
finding is worth it, so it is not charged. The value net of it is reported
beside as an OBSERVED-FINDINGS figure -- this genome's findings less the price
paid, retrospective -- and never as the expected value for someone deciding
whether to be sequenced, which is a prospective population average and a
different question (`report.payload.AnalysisBasis`). With
`sequencing_sunk=False` the test is charged exactly once.

EVERY ROW CARRIES ITS SOURCES. Each published row lists every number it rests
on (`inputs`), each with its tier and citation, and its basis is the weakest of
them. Model structure -- horizon, discount rate, willingness to pay, the
marginal-cost convention and the price of the test -- is listed once.

RECONCILES BY CONSTRUCTION. The total equals the sum of the published rows --
one per disease pool and one per drug-gene pair -- less the test only when it
is charged. A set of rows that may not be added to one another (two crediting
one consequence, or one on a basis another contradicts) has no total at all:
`econ.additivity` refuses it, the figure is None with its reason in
`not_summed`, never $0.
"""
from __future__ import annotations

# Restructure Phase 5: `econ.modeled_total` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys

if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.modeled_total"] = _sys.modules[__name__]
    _sys.modules["econ"].modeled_total = _sys.modules[__name__]

import contextvars
import math
import re
from dataclasses import dataclass
from typing import NamedTuple

from core import provenance_labels as _pl
from econ.methods import engine as _ee
from econ.parameters import curated_field_sources as _cfs
from econ.parameters import instrument_check as _ic
from econ.parameters import params as _ep
from econ.parameters.currency import cpi_medical_care as _cpi_medical_care
from econ.pathways.cancer import lynch_surveillance as _ls
from econ.pathways.iron import hfe_degraaff2017 as _hfe

#: THE ENGINE'S RATE for the leading HFE row (the source's 5% is the published-source row beside it), the one factor that calibrates
#: its untreated morbidity to the Melbourne cohort, and the share of homozygous men a UK usual-care pathway diagnoses by 80 (Lucas 2024,
#: PMID 38479735), the netting scenario's one input (A19).
_HFE_DISCOUNT = 0.03
_HFE_K = _hfe.calibrated_p23_scale()
_HFE_USUAL_CARE_DIAGNOSED_BY_80 = 0.564

#: WHAT QUESTION `value_net_of_test` ANSWERS. It counts the findings this genome
#: actually contains (retrospective: the sequencing happened and found what it
#: found). It is NOT `PROSPECTIVE_EXPECTED_YIELD`, the population-average
#: expectation for someone deciding whether to test. The string equals
#: `report.payload.AnalysisBasis.OBSERVED_FINDINGS.value`; a test pins them.
NET_OF_TEST_BASIS = "observed_findings"

#: The basis a published value rests on. Structural: every row carries one,
#: and the renderers refuse to print a value without it.
BASIS_SOURCED = "sourced"
BASIS_DERIVED = "derived from published estimates"
BASIS_DEFAULT = "default assumption"
BASIS_MEASURED_NULL = "measured null"
BASIS_NO_CHANGE = "no change in care (guideline)"
BASES = (BASIS_SOURCED, BASIS_DERIVED, BASIS_DEFAULT, BASIS_MEASURED_NULL,
         BASIS_NO_CHANGE)

#: Why a finding is not in the total. Listed with the total, never dropped.
EXCL_DUPLICATE = "duplicate of a finding already counted"
EXCL_OTHER_BENEFICIARY = "value belongs to another beneficiary"
EXCL_MODIFIER = "modifies another finding rather than carrying its own"
EXCL_NO_MODEL = "no disease model of its own yet"
EXCL_SUPPRESSED = "hypothetical-panel duplicate"

_GENERIC_ANCHORS = frozenset({"", "Pathogenic"})


# ── the source ledger ────────────────────────────────────────────────────
# EVERY NUMBER A ROW RESTS ON, WITH ITS TIER AND CITATION. The basis used to
# be read off two fields (`penetrance_basis`, `rrr_basis`), so a pool whose
# penetrance was "gene specific" was labeled sourced while its anchor said
# "UNSOURCED penetrance", and its cost of acting, QALY loss and pooling
# penalty were never looked at. The label is now the weakest input.

TIER_PUBLISHED, TIER_DERIVED, TIER_ASSUMPTION = _ep.TIERS


@dataclass(frozen=True)
class Input:
    """One number a published value rests on, and where it comes from.

    `citation` is empty exactly when `tier` is assumption: a source that does
    not give the value is not a citation for it (the registry's own rule)."""

    name: str
    value: float
    tier: str
    citation: str = ""
    ref: str = ""
    #: "usd", "cad" or "eur" for a money amount, "" for a probability,
    #: ratio or count.
    unit: str = ""
    #: What KIND of gap an assumption-tier input is, which decides the row's
    #: evidence status: "default" (a model default standing in for a
    #: parameter), "modeled" (a derivation step, transfer or unobserved
    #: person attribute), "decision_impact" (no evidence that the genomic
    #: result itself changes the decision). Empty for a cited input.
    gap: str = ""

    def as_dict(self) -> dict:
        return {"name": self.name, "value": self.value, "tier": self.tier,
                "citation": self.citation, "ref": self.ref, "unit": self.unit,
                "gap": self.gap}


GAP_DEFAULT, GAP_MODELLED, GAP_DECISION = "default", "modeled", "decision_impact"


def _cited(name: str, value: float, citation: str, ref: str = "",
           tier: str = TIER_PUBLISHED, unit: str = "") -> Input:
    return Input(name, float(value), tier, citation, ref, unit)


def _assumed(name: str, value: float, ref: str, unit: str = "",
             gap: str = GAP_MODELLED) -> Input:
    return Input(name, float(value), TIER_ASSUMPTION, "", ref, unit, gap)


#: THE RUN'S AGE, WHEN IT IS A STATED ASSUMPTION (2026-09-27). `--age` is the
#: person's self-report; `--age-source` declares it an age stated for the run
#: (one demonstration age for every sample). An age-dependent value computed
#: at a stated age rests on an assumed input, exactly as one computed with no
#: age at all does ("age not observed"), so it carries the input below and is
#: research. Set by `build()`; empty when the age is observed or absent.
_STATED_AGE: contextvars.ContextVar = contextvars.ContextVar(
    "modeled_total_stated_age", default="")
AGE_STATED_INPUT = "age stated, not observed"


def _stated_age(age) -> list[Input]:
    """The input an age-reading row adds when the run's age is stated."""
    why = _STATED_AGE.get()
    if age is None or not why:
        return []
    return [_assumed(AGE_STATED_INPUT, float(age), why)]


def _param(name: str, key: str, value: float | None = None) -> Input:
    """A registry parameter as an input. A row value that differs from the
    parameter it claims to come from is not sourced by it."""
    p = _ep.get(key)
    unit = "usd" if str(p.units).startswith("$") else ""
    v = _ep.restate(p.value, key)      # a dollar figure with a price year, in the price year (D-039)
    if value is not None and abs(float(value) - v) > 1e-9:
        return _assumed(name, value, f"{key} (row value differs from the registry)",
                        unit, GAP_DEFAULT)
    return Input(name, v, p.tier,
                 p.citation if p.sourced else "", key, unit,
                 "" if p.sourced else GAP_DEFAULT)


#: Gene-anchor fields checked against a primary source: (gene, field) ->
#: (tier, citation). A field absent here is an assumption. An anchor's single
#: `src` names a paper; naming a paper is not the paper giving the number
#: (penetrance_horizon.py: Manchanda 2015 is a testing-policy model and
#: reports no BRCA penetrance window).
VERIFIED_ANCHOR_FIELDS: dict[tuple[str, str], tuple[str, str]] = {
    # SURVEILLANCE EFFECT, SOURCED AND ADJUDICATED (2026-09-26; docs/
    # public_demo/LYNCH_PMS2_MSH6_ADJUDICATION_2026-09-26.md). The Lynch
    # anchors carried an uncited 0.45-0.50. Three candidates, judged on
    # estimand and population before any value was computed: Kang 2022's
    # hazard ratio is fitted jointly with a no-surveillance risk inside
    # PLSD, Bonadona 2011 and Jarvinen 2000 (the pool's structure: a relative
    # cut on a risk); Jarvinen's 62% is the only controlled comparison but
    # in MLH1 founder families with five biases toward a larger effect (the
    # high scenario); Kastrinos's ~65% is arithmetic on a perfect-adherence
    # model's lifetime totals. Kang wins: 1 - HR at each gene's protocol
    # interval (MLH1 yearly 0.487, MSH2 2-yearly 0.535, MSH6/PMS2 3-yearly
    # 0.587). PMS2's is the source's own assumption (equal to MSH6).
    **{(g, "rrr"): (TIER_DERIVED, "PMID 35809086 (Kang 2022) Appendix 1.2: "
                    "fitted HR for first CRC under 3-yearly colonoscopy vs "
                    "none 0.587/0.585/0.587 (MLH1/MSH2/MSH6), 0.05 lower "
                    "per year shorter interval")
       for g in ("MLH1", "MSH2", "MSH6")},
    ("PMS2", "rrr"): (TIER_ASSUMPTION, "PMID 35809086 (Kang 2022) Appendix "
                      "1.2: the source set PMS2's hazard ratio equal to "
                      "MSH6's (0.587, 3-yearly)"),
}


def _anchor_field(name: str, gene: str, field: str, value: float) -> Input:
    tier, cite = VERIFIED_ANCHOR_FIELDS.get((gene.upper(), field),
                                            (TIER_ASSUMPTION, ""))
    # ONE MAP, TWO READERS (HEOR-RWE review 2026-11-18, L2-02): a field whose own source prints it, in the map the
    # provenance audit counts from, is cited here too; an adjudicated entry above keeps its own reading
    fs = (None if (gene.upper(), field) in VERIFIED_ANCHOR_FIELDS
          else _cfs.source_of("GENE_ANCHORS", gene.upper(), field, value))
    if fs is not None:
        tier, cite = (TIER_PUBLISHED if fs.status == _cfs.SOURCED else TIER_DERIVED), f"{fs.basis} ({fs.id})"
    return Input(name, float(value), tier, cite, f"gene anchor {gene} {field}",
                 "usd" if field == "cost" else "",
                 GAP_DEFAULT if tier == TIER_ASSUMPTION else "")


def basis_of(inputs, *, declared: str | None = None) -> str:
    """The weakest input decides. `declared` is what the value is once every
    input is cited -- a measured null, a guideline no-change, a derivation;
    without one, all-published is sourced and any derived input is derived."""
    tiers = {i.tier for i in inputs}
    if TIER_ASSUMPTION in tiers:
        return BASIS_DEFAULT
    if declared == BASIS_SOURCED and TIER_DERIVED in tiers:
        return BASIS_DERIVED          # a restated price is a derivation step
    if declared is not None:
        return declared
    return BASIS_DERIVED if TIER_DERIVED in tiers else BASIS_SOURCED


#: EVIDENCE STATUS (project evidence brief, 2026-09-25). Only the first five
#: enter the evidence-supported value; the next three are research value,
#: shown but never summed with it; NOT CALCULATED carries no number at all.
STATUS_VERIFIED = "VERIFIED"
STATUS_DERIVED = "DERIVED — VERIFIED INPUTS"
STATUS_NULL = "MEASURED NULL"
STATUS_NO_CHANGE = "NO CHANGE IN CARE (GUIDELINE)"
STATUS_NEGATIVE = "NEGATIVE"
STATUS_MODELLED = "EXPECTED / MODELED"
STATUS_EXPECTED = "EXPECTED ONCE VALIDATED"
STATUS_DEFAULT = "DEFAULT / ASSUMPTION"
STATUS_NOT_CALCULATED = "NOT CALCULATED"
EVIDENCE_SUPPORTED = frozenset({STATUS_VERIFIED, STATUS_DERIVED, STATUS_NULL,
                                STATUS_NO_CHANGE, STATUS_NEGATIVE})
RESEARCH = frozenset({STATUS_MODELLED, STATUS_EXPECTED, STATUS_DEFAULT})


def status_of(basis: str, inputs=(), value: float | None = None) -> str:
    """The evidence status of a value from its basis and its inputs: the
    weakest gap decides (a model default, then an unshown decision impact,
    then a modeled step); a fully sourced value is VERIFIED or DERIVED, a
    measured zero is NULL or NO CHANGE, a fully sourced loss is NEGATIVE."""
    gaps = set()
    for i in inputs:
        d = i.as_dict() if isinstance(i, Input) else i
        if d.get("tier") == TIER_ASSUMPTION:
            gaps.add(d.get("gap") or GAP_DEFAULT)
    if GAP_DEFAULT in gaps or (basis == BASIS_DEFAULT and not gaps):
        return STATUS_DEFAULT
    if GAP_DECISION in gaps:
        return STATUS_EXPECTED
    if gaps:
        return STATUS_MODELLED
    if basis == BASIS_MEASURED_NULL:
        return STATUS_NULL
    if basis == BASIS_NO_CHANGE:
        return STATUS_NO_CHANGE
    if value is not None and value < 0:
        return STATUS_NEGATIVE
    return STATUS_VERIFIED if basis == BASIS_SOURCED else STATUS_DERIVED


# ── one dollar year ──────────────────────────────────────────────────────
#: BLS CPI-U, medical care (series CUUR0000SAM), annual averages, from the BLS public API, pinned with its retrieval date in
#: data/econ/currency_conversion.json (the one series; 2025 is the mean of 11 months and 2026 the mean of January to
#: September, both labeled partial there). Costs are restated to PRICE_YEAR, the year the willingness to pay is stated in
#: (Vanness 2021, $104,000 in 2019 USD, restated to PRICE_YEAR by this same index), so the QALY term and the cost term are in
#: one dollar year. The QALY term is never inflated.
CPI_MEDICAL_CARE: dict[int, float] = _cpi_medical_care()     # data/econ/currency_conversion.json, the one series
PRICE_YEAR = _ep.price_year()     # the registry's one price year; every dollar is restated to it
_BLS = "BLS CPI-U medical care, CUUR0000SAM, annual average"


def price_factor(year: int | None) -> float:
    return (CPI_MEDICAL_CARE[PRICE_YEAR] / CPI_MEDICAL_CARE[year]
            if year in CPI_MEDICAL_CARE else 1.0)


def restated_dcost(d: Decision) -> float:
    """A decision's cost term in the price year's dollars: the source's cost times the index factor for the year its source prints (no factor where the
    year is not printed). Every place that nets a Decision's cost against the threshold directly, rather than through `_per_exposed_health`, takes the
    cost through here (E-102: the CAD statin decisions did not, and netted a 2019-dollar saving against a 2026 threshold)."""
    return d.dcost_usd * price_factor(d.cost_year)


def _price_input(year: int | None) -> list[Input]:
    """The restatement of a cost to PRICE_YEAR, as an input of its own."""
    if year is None:
        return [_assumed("price year of the source's costs", 0.0,
                         "not printed in the source; costs not restated")]
    if year == PRICE_YEAR:
        return []
    return [_cited(f"medical-care price index {year} to {PRICE_YEAR}",
                   round(price_factor(year), 4), _BLS, tier=TIER_DERIVED)]


def _param_price_input(key: str) -> list[Input]:
    """The restatement of a registry dollar parameter from its source's price year (D-039), as an input of its own; nothing
    for one with no price year, which is used as typed (an assumed input here would mark every row that uses it a default)."""
    py = _ep.get(key).price_year
    return _price_input(py) if py is not None else []


def _dedup(inputs) -> list[Input]:
    seen, out = set(), []
    for i in inputs:
        k = (i.name, i.ref, round(i.value, 9), i.citation)
        if k not in seen:
            seen.add(k)
            out.append(i)
    return out


def _source_inputs(name: str, sources) -> tuple[Input, ...]:
    """A zero-valued finding's inputs: the measured result or the guideline
    statement it rests on, one per source."""
    return tuple(_cited(name, 0.0, s) for s in sources)


@dataclass(frozen=True)
class ReviewedAnchor:
    """A disease model for a finding the engine refuses today.

    Added only after its sources were opened and checked; `sources` carries
    the PMIDs or DOIs. `p_event`, `rrr` and `qaly` of None mean the row's own
    captured value (the model default) is used, and the basis says so.
    """

    coi_key: str
    basis: str
    p_event: float | None = None
    rrr: float | None = None
    qaly: float | None = None
    intervention_cost: float | None = None
    sources: tuple[str, ...] = ()
    note: str = ""


#: Keyed on (gene, condition keyword), never on display text. Empty entries
#: are deliberate: a refused finding enters the total only through here.
REVIEWED_ANCHORS: dict[tuple[str, str], ReviewedAnchor] = {
    # Empty on purpose after the 2026-09-24 research: every refused finding
    # studied so far resolved to a decision, a measured null or a guideline
    # no-change (below), each with a verified source. TREM2 was here at model
    # defaults until ACMG/NSGC 2011 was checked: susceptibility testing "is
    # not clinically recommended due to limited clinical utility and poor
    # predictive value" -- a sourced no-change, which beats a default.
}


def _anchor_value(name: str, anchor: ReviewedAnchor, value: float,
                  unit: str = "") -> Input:
    """A value a reviewed anchor supplies: cited to its sources, unless the
    anchor itself rests on a default."""
    if anchor.basis == BASIS_DEFAULT or not anchor.sources:
        return _assumed(name, value, f"reviewed anchor {anchor.coi_key}", unit)
    return _cited(name, value, "; ".join(anchor.sources),
                  f"reviewed anchor {anchor.coi_key}", unit=unit)


# ── decisions, verified against their sources on 2026-09-24 ─────────────
# research/VERIFIED-PARAMETERS.md holds the quoted source text for every
# number below. A finding whose gene is listed here is priced by its
# DECISIONS, not by a disease or drug-table row, so it is never counted twice.

def _over_horizon(p_window: float, window_years: float, horizon: float) -> float:
    """A cumulative probability over `window_years` restated over `horizon`,
    assuming a constant hazard. A derivation step, stated as one."""
    return 1.0 - (1.0 - p_window) ** (horizon / window_years)


#: Discounted (3%) quality-adjusted life expectancy by age: NCHS US life
#: table 2024 (NVSR 75-5, Table 1) x Jiang 2021 US EQ-5D-5L norms (PMC7952367,
#: Table 3); research/gap_closers.md, gap_sources/qale_calc.py (reproduces
#: NCHS e_x exactly). Replaces a flat 15 (audit m2, 2026-09-26).
_QALE_DISC3 = {20: 23.62, 25: 22.53, 30: 21.33, 35: 19.98, 40: 18.82, 45: 17.53, 50: 16.21, 55: 14.77, 60: 13.24, 65: 11.65, 70: 9.93, 75: 8.11, 80: 6.35, 85: 4.75, 90: 3.39, 95: 2.39}


def qale_at(age: float) -> float:
    """Discounted QALE at an age, linear between the 5-year points."""
    a = min(max(float(age), 20.0), 95.0)
    lo = int(a // 5 * 5)
    hi = min(lo + 5, 95)
    if hi == lo:
        return _QALE_DISC3[lo]
    return _QALE_DISC3[lo] + (a - lo) / 5.0 * (_QALE_DISC3[hi] - _QALE_DISC3[lo])


_QALE_INPUT = Input(
    name="discounted QALYs remaining at the exposure age (3%)",
    value=_QALE_DISC3[55], tier=TIER_DERIVED,
    citation="NCHS NVSR 75-5 (2024); PMC7952367",
    ref="US life table x EQ-5D-5L norms: 21.3 / 18.8 / 16.2 / 13.2 / 9.9 at "
        "30 / 40 / 50 / 60 / 70, applied at each exposure age")


def lifetime_exposure(bands, age: float, *, rate: float, sex: str | None = None,
                      top_open: bool = False, years: float | None = None,
                      mortality: dict | None = None,
                      count: bool = False,
                      weight=None) -> tuple[float, float, float]:
    """(P(first start over the remaining lifetime), its discounted expectation,
    the age counting stopped at), from annual first-start hazards by age band,
    (lo, hi, hazard) with lo inclusive and hi exclusive, weighted by US
    survival (the engine's life table, m_x) and discounted at the year each
    start falls in, never at mid-horizon.

    NO EXTRAPOLATION PAST THE SOURCE: counting stops at the top of the last
    printed band unless that band is printed open ("75+"), which then runs to
    the end of the life table. Below the first band nothing is counted (an
    understatement). `years` caps the window (the 10-year check)."""
    mx = mortality if mortality is not None else _ee.life_table(sex or "Total")
    bands = sorted((float(lo), float(hi), float(h)) for lo, hi, h in bands)
    last = (max(mx) + 1.0) if (top_open and mx) else bands[-1][1]
    if mx:                       # never past the life table's last age
        last = min(last, max(mx) + 1.0)
    stop = last if years is None else min(last, float(age) + float(years))
    alive, not_started, p_life, d_life = 1.0, 1.0, 0.0, 0.0
    t, x = 0, float(age)
    while x < stop - 1e-9:
        span = min(1.0, stop - x)
        h = next((b[2] for b in bands if b[0] <= x < b[1]), None)
        if h is None and top_open and x >= bands[-1][0]:
            h = bands[-1][2]
        m = float(mx.get(int(x), mx[max(mx)] if mx else 0.0)) if mx else 0.0
        q = 1.0 - math.exp(-m * span)
        p = 1.0 - math.exp(-(h or 0.0) * span)
        # A start and a death in the same year: half the deaths come first.
        # count=True: every exposure counts (an anesthetic), so the hazard is
        # an expected number a year and nothing is depleted by a first one.
        start = alive * (h or 0.0) * span * (1.0 - q / 2.0) if count else (
            alive * not_started * p * (1.0 - q / 2.0))
        p_life += start
        w = float(weight(x + span / 2.0)) if weight is not None else 1.0
        d_life += w * start / (1.0 + rate) ** (t + span / 2.0)
        if not count:
            not_started *= 1.0 - p
        alive *= 1.0 - q
        t, x = t + 1, x + span
    return p_life, d_life, x


#: 2020 annual average, Canadian dollars per US dollar (Federal Reserve G.5A,
#: released 2021-01-04).
CAD_PER_USD_2020 = 1.3422
_FRB_G5A = "Federal Reserve G.5A 2021-01-04"


@dataclass(frozen=True)
class Decision:
    """One clinical decision a genotype can change, priced for an adult with
    no current prescription. `exposure` is P(the drug is started within the
    model horizon); the per-exposed QALY and cost are what the decision is
    worth once it is in play. None means the quantity is not sourced.

    `basis` is what the value is once every input is cited; the published
    basis is computed from `inputs`, so an uncited input makes it a default."""

    key: str
    label: str
    basis: str
    exposure_window: tuple[float, float] | None   # (probability, years)
    dqaly: float = 0.0
    dcost_usd: float = 0.0            # negative = saving
    acting_cost: bool = False         # charge the registered cost of acting
    once_per_genome: bool = False
    #: Apply the marginal-cost fraction to the saving. True for an averted
    #: event priced at an AVERAGE cost (the engine's convention); False for a
    #: saving a published model already computed from service costs.
    marginal_fraction: bool = True
    #: Discount from the model start to mid-horizon, when the decision comes
    #: into play. False for a value a published model already states as a
    #: present value at the moment the finding is known.
    discount_to_exposure: bool = True
    sources: tuple[str, ...] = ()
    note: str = ""
    #: Every number the per-exposed value uses, each with its tier and
    #: citation; `exposure_inputs` are the numbers behind P(exposure).
    inputs: tuple[Input, ...] = ()
    exposure_inputs: tuple[Input, ...] = ()
    #: P(exposure) by age band and horizon, (age, years, probability), where
    #: the source allows for risk rising with age; the band nearest the
    #: observed age is used, and with no observed age the value is modeled.
    exposure_at: tuple[tuple[float, float, float], ...] = ()
    #: The ages an `exposure_window` was measured in; outside them, or with
    #: no observed age, the value today is modeled rather than verified.
    exposure_ages: tuple[float, float] | None = None
    #: The year the source's costs are in (None = not printed).
    cost_year: int | None = None
    #: The actionable-carrier share IN THE SOURCE MODEL. Set only where the
    #: strategy changes care for carriers alone, so the per-tested value is
    #: the carriers' value diluted by non-carriers who gain and pay nothing;
    #: a genome that carries the finding is owed the undiluted figure.
    carrier_share: Input | None = None
    #: A per-carrier value is owed only to a carrier: the decision is priced
    #: only when a finding names one of these drugs (the actionable
    #: drug-response row), never on the gene alone.
    trigger_drugs: tuple[str, ...] = ()
    #: The source values the decision in people STARTING the drug, so a
    #: start stated at intake (--planned-drugs) is exposure 1, now, with no
    #: discount. `start_drugs` are the names intake is matched against
    #: (default `trigger_drugs`); a current user of one is past the start.
    values_a_start: bool = False
    start_drugs: tuple[str, ...] = ()
    #: Every use is its own start (an anesthetic), so current use does not
    #: mean the start the source values has passed.
    each_use_a_start: bool = False
    #: The QALY term is QALYs lost per death x deaths averted: valued at the
    #: discounted QALE of the age each exposure happens, not at age 55.
    qale_scaled: bool = False
    #: The age the stored dqaly is valued at (its QALE reference).
    qale_base_age: float = 55.0
    #: LIFETIME HORIZON (project, 2026-09-25): routes to a first start, each
    #: (incidence bands per 100,000 a year as (lo, hi, rate), top band open?,
    #: share starting the drug by age as (lo, hi, share)). Summed across
    #: routes; counted only over the printed ages (`lifetime_exposure`).
    #: Empty: the decision stays on the 10-year horizon, labeled.
    lifetime: tuple = ()
    lifetime_inputs: tuple[Input, ...] = ()
    #: The decision applies to one sex only (the indication is one sex's
    #: disease): it is not the other sex's decision, and for a sex this input
    #: does not resolve it is shown as not calculated, never priced as that
    #: sex (SEX CONTEXT STATES, 2026-09-26).
    sex_only: str = ""
    #: A drug start STATED at intake is one start, claimed by the decision that
    #: values a start. A decision that does not value one yields to it rather
    #: than adding a population expected value for the same drug.
    yields_to_stated_start: bool = False


#: THE ONE DESCRIPTION OF PRIME CARE (closure pass, 2026-09-28): both
#: co-primaries and the week-24 result, on every surface that cites it
PRIME_CARE_SUMMARY = (
    "PRIME Care (Oslin, JAMA 2022, PMID 35819423; 1,944 VA patients) met both co-primary "
    "outcomes. Estimated risk of a none/moderate/substantial drug-gene interaction: "
    "59.3/30.0/10.7% guided vs 25.7/54.6/19.7% usual care (OR 4.32). Remission across 24 "
    "weeks: OR 1.28 (P = .02; risk difference 2.8 points); at week 24, not significant (1.5 "
    "points, P = .45). Follow-up ended at 24 weeks; the authors: 'small nonpersistent effects'")


DECISIONS: dict[str, Decision] = {
    "opioid_analgesia": Decision(
        key="opioid_analgesia",
        label="CYP2D6-guided opioid analgesia (codeine, tramadol)",
        basis=BASIS_MEASURED_NULL,
        exposure_window=(0.095, 4.0), exposure_ages=(40.0, 64.0),
        sources=("PMID 41719044", "PMID 39921243", "PMID 27764192"),
        note=("randomized: no analgesia benefit (acute pain P = .80; "
              "chronic pain p = 0.74); codeine incident use 9.5% over 4 years, "
              "insured adults 40-64. The switch is between generic "
              "analgesics, so no cost of acting is charged"),
        exposure_inputs=(_cited("P(codeine started), 4 years", 0.095,
                                "PMID 27764192"),),
        inputs=(_cited("effect of genotype-guided analgesia (measured null)",
                       0.0, "PMID 41719044; PMID 39921243"),)),
    # RE-AUDIT 2026-09-25 (research/sprint_antidepressant.md): the only
    # trial-based estimate for depression is +0.010 QALY per guided patient
    # (PREPARE psychiatry); Ghanbarian's 0.381 rests on remission gains
    # persisting and compounding for 20 years, which no trial past 24 weeks
    # shows. Split like the lifetime rows: the trial-supported part is its
    # own row, the model's remainder a separate research row. Same total.
    "antidepressant_selection": Decision(
        key="antidepressant_selection",
        label="Pharmacogenomic-guided antidepressant selection (PREPARE psychiatry estimate)",
        basis=BASIS_DERIVED,
        exposure_window=(0.033, 4.0), exposure_ages=(40.0, 64.0),
        dqaly=0.935 - 0.925, dcost_usd=0.0,
        once_per_genome=True, marginal_fraction=False,
        sources=("PMID 38364700", "PMID 36111494", "PMID 27764192"),
        note=("Skokou 2024 (EBioMedicine, the PREPARE psychiatry arm): 0.935 vs "
              "0.925 QALYs in PGx-guided vs control patients with major "
              "depressive disorder; remission RR 1.41 (1.15-1.74, 13-trial "
              "meta-analysis). The trial's cost reduction is not counted "
              "(Greek prices). Exposure: starting citalopram, 3.3% over 4 years "
              "(insured adults 40-64). Counted once per genome"),
        exposure_inputs=(_cited("P(citalopram started), 4 years", 0.033,
                                "PMID 27764192"),
                         _assumed("indication of the start", 1.0,
                                  "citalopram starts for any indication stand for "
                                  "starts for major depressive disorder, the "
                                  "trial's population")),
        inputs=(_cited("QALYs, PGx-guided (major depressive disorder)", 0.935,
                       "PMID 38364700"),
                _cited("QALYs, control", 0.925, "PMID 38364700"),
                # audit M5: the Greek arm was allocated sequentially (not
                # concurrent), utilities were a visual analogue scale (not
                # preference-based), no significance reported
                _assumed("comparison valid as a QALY difference", 1.0,
                         "sequential allocation and VAS utilities in the "
                         "source; not a randomized, preference-based estimate"))),
    # ONE STRATEGY, TWO MODELS (review 2026-09-28): this row and the PREPARE
    # row were published as disjoint windows of one value (the model's total
    # less the trial arm), which the ledger's own rule forbids for a second
    # MODEL of the same consequence. Each is now a model of the one strategy;
    # the selection chooses on evidence, and the other is shown, never added.
    # (PRIME_CARE_SUMMARY, below, is the one description of that trial)
    "antidepressant_long_horizon": Decision(
        key="antidepressant_long_horizon",
        label="Pharmacogenomic-guided antidepressant selection (Ghanbarian 2023, 20-year model)",
        basis=BASIS_DERIVED,
        exposure_window=(0.033, 4.0), exposure_ages=(40.0, 64.0),
        dqaly=0.381, dcost_usd=0.0,
        once_per_genome=True, marginal_fraction=False,
        # PRIME Care bounds the model's persistence assumption; it is not a
        # source of the value (closure pass, 2026-09-28)
        sources=("PMID 37963621", "PMID 27764192"),
        note=("Ghanbarian 2023 (British Columbia model, moderate-severe "
              "depression, 20 years, per patient tested across genotypes): "
              "+0.381 QALY per guided patient; the model's CA$ saving is not "
              "counted. It assumes remission gains persist and prevent "
              "refractory depression for 20 years. Evidence bounding that "
              "assumption: " + PRIME_CARE_SUMMARY),
        exposure_inputs=(_cited("P(citalopram started), 4 years", 0.033,
                                "PMID 27764192"),
                         _assumed("indication of the start", 1.0,
                                  "citalopram starts for any indication stand for "
                                  "starts for moderate-severe depression, the "
                                  "model's population")),
        inputs=(_cited("QALYs gained per guided patient (Canadian model)", 0.381,
                       "PMID 37963621", "Ghanbarian 2023, Table 2 (printed)"),
                _assumed("remission gains persist and compound for 20 years",
                         1.0, PRIME_CARE_SUMMARY),
                _assumed("source discount rate", 0.015,
                         "Ghanbarian discounts at 1.5%, the engine at 3%; not "
                         "restated (the model's time profile is not printed), so "
                         "the value is overstated by an unknown amount"))),
    "tacrolimus": Decision(
        key="tacrolimus", label="CYP3A5-guided tacrolimus dosing",
        basis=BASIS_MEASURED_NULL, exposure_window=None,
        sources=("PMID 26714287", "PMID 33751414"),
        note=("randomized: the trial's pharmacokinetic primary (target "
              "concentration at day 3) was not improved (37.4% vs 35.6%, p = "
              "0.79) and rejection, an underpowered secondary endpoint, did "
              "not differ (p = 0.82); a meta-analysis "
              "found no clinical-endpoint difference (acute rejection RR 1.00, "
              "95% CI 0.64 to 1.55) although it did find more patients in the "
              "target range at steady state (RR 1.40, 95% CI 1.14 to 1.72); "
              "CPIC (strong) advises a 1.5 to 2 times starting dose for "
              "expressers because they are less likely to reach target "
              "concentrations, a drug-level rationale; "
              "exposure not sourced, so no cost of acting is charged"),
        inputs=_source_inputs("effect of genotype-guided dosing (measured null)",
                              ("PMID 26714287", "PMID 33751414"))),
    "naltrexone": Decision(
        key="naltrexone", label="OPRM1-guided naltrexone",
        basis=BASIS_MEASURED_NULL, exposure_window=None,
        sources=("PMID 25760804",),
        note=("randomized: genotype x treatment P = .32; exposure not "
              "sourced, so no cost of acting is charged"),
        inputs=_source_inputs("genotype x treatment effect (measured null)",
                              ("PMID 25760804",))),
    "isoniazid": Decision(
        key="isoniazid", label="NAT2-guided isoniazid dosing",
        basis=BASIS_DERIVED,
        exposure_window=(0.000125, 1.0),
        dqaly=23.0 / 1000.0, dcost_usd=11_064.0 / 1000.0,
        marginal_fraction=False, cost_year=2018,
        values_a_start=True, start_drugs=("isoniazid",),
        sources=("PMID 31905381", "PMID 29084120", "PMID 23150149"),
        note=("Rens 2020: genotype-guided dosing gained 23 QALYs and cost "
              "$11,064 per 1,000 patients (Brazil, 2018 US$, test included, "
              "so conservative); a transfer from tuberculosis treatment. "
              "Azuma 2013 RCT: liver injury 78% vs 0% in slow acetylators. "
              "Exposure 12.5 per 100,000 insured per year"),
        exposure_inputs=(_cited("P(isoniazid started), 1 year", 0.000125,
                                "PMID 29084120"),),
        inputs=(_cited("QALYs gained per 1,000 guided patients", 23.0,
                       "PMID 31905381"),
                _cited("added cost per 1,000 guided patients, 2018 USD",
                       11_064.0, "PMID 31905381", unit="usd"),
                _assumed("transfer from active-TB treatment in Brazil to US "
                         "latent-TB isoniazid", 1.0,
                         "different regimen, population and costs"))),

    # ── per-drug decisions from research/pgx_decisions_2.md, verified
    # 2026-09-24 against each abstract or table (research/verify_pgx_
    # decisions.txt, PMC7417282.xml, PMC5403555.xml). The per-patient value
    # is the source model's, per patient TESTED (averaged over genotypes, so
    # a known carrier's own value is higher). The exposure probabilities are
    # the research agent's derivations for a 55-year-old over 10 years and
    # rest on assumed drug shares: uncited until those shares are sourced.
    "clopidogrel": Decision(
        key="clopidogrel",
        label="CYP2C19-guided antiplatelet therapy after a coronary stent",
        basis=BASIS_DERIVED, exposure_window=(0.0153, 10.0),
        exposure_at=((40.0, 10.0, 0.0029), (40.0, 20.0, 0.012),
                     (55.0, 10.0, 0.0153), (55.0, 20.0, 0.0303)),
        # THE QALY DIFFERENCE FROM THE PRINTED ICER (review 2026-09-28): the
        # printed QALYs (0.959, 0.948) are rounded; $446 at $42,365/QALY
        # gives 0.010528, the engine's convention for rounded QALYs
        dqaly=(6493.0 - 6047.0) / 42_365.0, dcost_usd=(6493.0 - 94.0) - 6047.0,
        marginal_fraction=False, cost_year=2016,
        carrier_share=_cited("loss-of-function carriers escalated in the model",
                             640_976 / 2_000_000, "PMID 32042096",
                             "Table 1: 640,976 of 2,000,000 switched to ticagrelor"),
        trigger_drugs=("clopidogrel",), values_a_start=True,
        sources=("PMID 32042096", "PMID 27751900", "PMID 41848042"),
        note=("Limdi 2020, Tables 1 and 3: genotype-guided escalation vs "
              "universal clopidogrel, 0.959 vs 0.948 QALYs and $6,493 vs "
              "$6,047 (test $94, sunk here) per patient; only the 32% who "
              "carry a loss-of-function allele change treatment, so a carrier "
              "is owed the per-patient value divided by that share. The "
              "ticagrelor price is inside the cost difference. EFFECT EVIDENCE (final correction, 2026-10-23, audit F7): the model's "
              "effect is a real-world, observational ratio in a one-year model; the randomized TAILOR-PCI trial (hazard ratio 0.66, 95% "
              "confidence interval 0.43 to 1.02) did not establish it, and this engine's pathway model for the same drug treats the sign as "
              "not established. 'Evidence-qualified' here means every input is sourced, not that the effect is established"),
        exposure_inputs=(
            _cited("first heart attack per 100,000 a year, ages 25-54 / 55-74",
                   299.3, "PMID 27751900",
                   "Reynolds 2017, Table 2, 2008: 56.9 and 299.3"),
            _cited("clopidogrel share after a heart attack treated with a stent",
                   0.514, "PMID 41848042", "Fath 2026, 2023"),
            _assumed("P(stent | heart attack) not applied", 1.0,
                     "offset in part by stents placed outside a heart attack, "
                     "not counted; neither is sourced yet")),
        inputs=(_cited("QALYs, genotype-guided escalation", 0.959, "PMID 32042096"),
                _cited("QALYs, universal clopidogrel", 0.948, "PMID 32042096"),
                _cited("ICER, genotype-guided escalation vs universal clopidogrel",
                       42_365.0, "PMID 32042096",
                       "abstract: $42,365/QALY; the QALY difference is the $446 cost "
                       "difference over it, the printed QALYs being rounded",
                       unit="usd"),
                _cited("cost, genotype-guided escalation, 2016 USD", 6493.0,
                       "PMID 32042096", unit="usd"),
                _cited("of which the test", 94.0, "PMID 32042096", unit="usd"),
                _cited("cost, universal clopidogrel, 2016 USD", 6047.0,
                       "PMID 32042096", unit="usd"))),
    # ── research/stroke_route_pricing.md (2026-09-26): the second
    # clopidogrel decision, after a minor ischemic stroke or TIA. CHANCE-2
    # (PMID 34708996): ticagrelor-aspirin vs clopidogrel-aspirin in CYP2C19
    # loss-of-function carriers, 90-day stroke HR 0.77. Applied to the US
    # baseline (POINT 90-day stroke on DAPT 4.6%, via PMID 38533952 Table 1)
    # rather than CHANCE-2's Han Chinese one: ARR 1.06 points.
    "clopidogrel_stroke": Decision(
        key="clopidogrel_stroke",
        label="CYP2C19-guided antiplatelet therapy after a minor stroke or TIA",
        basis=BASIS_DERIVED, exposure_window=None,
        # QALYs lost per recurrent stroke 3.4 at 65, scaled by QALE at each
        # start age (audit round 2; raised from an assumed 1.9 on the project's
        # word, 2026-10-30, from the 2026-10-01 research -- see the input
        # below); the averted event cost is an average
        # cost, so the marginal-cost fraction applies (engine convention)
        dqaly=0.046 * (1 - 0.77) * 3.4 - 0.028 * 0.01,
        # the 2026 NADAC price is carried into this row's 2023 dollars with
        # the medical-care index (2026 to 2023); the event cost is the
        # source's 2023 USD
        dcost_usd=(41.13 * CPI_MEDICAL_CARE[2023] / CPI_MEDICAL_CARE[2026]
                   - 0.046 * (1 - 0.77) * 99_950.0
                   * float(_ep.value("marginal_cost_fraction"))),
        marginal_fraction=False, cost_year=2023,
        qale_scaled=True, qale_base_age=65.0,
        trigger_drugs=("clopidogrel",),
        sources=("PMID 34708996", "PMID 38181311", "PMID 38533952"),
        note=("CHANCE-2: stroke 6.0% vs 7.6% at 90 days (HR 0.77), benefit "
              "entirely in the first 90 days, moderate-severe bleeding not "
              "increased. Recurrent-stroke utilities and severity mix from the "
              "US JAHA 2024 CEA (POINT); lifetime event cost ~$99,950 (2023 "
              "USD); generic ticagrelor adds $41 per 90 days (NADAC 2026)"),
        inputs=(_cited("90-day recurrent stroke on clopidogrel-aspirin, US (POINT)",
                       0.046, "PMID 38533952", "Table 1"),
                _cited("hazard ratio, ticagrelor vs clopidogrel in LOF carriers",
                       0.77, "PMID 34708996"),
                _cited("QALYs lost per recurrent stroke at 65, case fatality inside",
                       3.4, "PMID 35656996; PMID 31676160",
                       "DERIVED, not printed by any source: POINT severity mix "
                       "(mRS 0 17.1%, 1-2 44.4%, 3-5 31.8%, death 6.7%) with US "
                       "tariff utilities 0.92 / 0.81 / 0.40 and Shavelle 2019 life "
                       "expectancy by mRS, 3% discount; a published trial "
                       "evaluation prints 3.3. Range 2.0-4.5. Death is INSIDE the "
                       "figure: no separate stroke-death term may be added. The "
                       "earlier 1.9 sat below every US-parameterized construction "
                       "(2.8-4.3); Chinese models near 1.1 assign no loss to the "
                       "62% of recurrences ending at mRS 0-2",
                       tier=TIER_DERIVED),
                _cited("lifetime cost of a recurrent stroke, 2023 USD", 99_950.0,
                       "PMID 38533952", "Table 2 x Table S1, aggregated",
                       tier=TIER_DERIVED, unit="usd"),
                _cited("ticagrelor minus clopidogrel, 90 days, generic", 41.13,
                       "CMS NADAC 2026-09-23",
                       "a 2026 price, restated to this row's 2023 dollars with "
                       "the medical-care index", unit="usd"),
                # the two terms that enter the arithmetic, listed (D13)
                # read through the registry, so its tier is the registry's: an assumption since decision D-045
                _param("marginal-cost fraction applied to the averted event cost", "marginal_cost_fraction"),
                _cited("extra bleeding events with ticagrelor, percentage points", 2.8,
                       "PMID 34708996", "CHANCE-2: any bleeding 5.3% vs 2.5%"),
                _assumed("QALY per extra minor bleed", 0.01,
                         "any bleeding +2.8 points; not sourced"))),
    "warfarin": Decision(
        key="warfarin",
        label="Genotype-guided warfarin dosing (CYP2C9, VKORC1)",
        basis=BASIS_SOURCED, exposure_window=(0.0043, 10.0),
        exposure_at=((40.0, 10.0, 0.0021), (40.0, 20.0, 0.0053),
                     (55.0, 10.0, 0.0043), (55.0, 20.0, 0.0119)),
        dqaly=0.003, dcost_usd=162.0 - 400.0, marginal_fraction=False,
        cost_year=2007,
        values_a_start=True, start_drugs=("warfarin",),
        sources=("PMID 20014877", "PMID 28973620"),
        note=("Meckley 2010 US policy model: +0.003 QALYs, +$162 (2007 USD) "
              "with the test included; the test (about $400 then, assumed) is "
              "removed because it is sunk here; GIFT composite RR 0.73 "
              "(0.56-0.95). Exposure is small because direct oral "
              "anticoagulants have displaced warfarin"),
        exposure_inputs=(
            _cited("AF per 1,000 person-years, white men 55-59", 4.1,
                   "PMID 30002066", "Mou 2018 (ARIC), Table 2"),
            _cited("first VTE per 1,000 a year, ages 50-59", 3.35,
                   "PMID 33423245", "Wendelboe 2021, Table 2"),
            _cited("warfarin started within 12 months of new AF, 2020", 0.020,
                   "PMID 36399339", "Ko 2022: 436 of 21,603 (Medicare "
                   "Advantage, mean age 77)"),
            _assumed("warfarin share after a first VTE", 0.105,
                     "Iyer 2023 (PMID 36947039) not re-verified")),
        inputs=(_cited("QALYs gained per guided patient", 0.003, "PMID 20014877"),
                _cited("added cost per guided patient, 2007 USD", 162.0,
                       "PMID 20014877", unit="usd"),
                # The test is sunk for a sequenced genome; Meckley's own test
                # price is not printed in what was opened.
                _assumed("of which the test, 2007 USD (sunk here)", 400.0,
                         "Meckley's not printed; the contemporaneous price, "
                         "Eckman 2009 (PMID 19153410) 'about $400', Patrick "
                         "2009 '$400 to $550'"))),
    "allopurinol": Decision(
        key="allopurinol",
        label="HLA-B*58:01-guided urate-lowering therapy (allopurinol)",
        basis=BASIS_DERIVED, exposure_window=(0.0073, 10.0),
        exposure_at=((40.0, 10.0, 0.0025), (40.0, 20.0, 0.0081),
                     (55.0, 10.0, 0.0073), (55.0, 20.0, 0.017)),
        dqaly=13.2258 - 13.2248, dcost_usd=189.0 - 129.0,
        marginal_fraction=False, cost_year=2016,
        carrier_share=_cited("HLA-B*58:01 prevalence in the model", 0.007,
                             "PMID 27916277", "Table 2, White and Hispanic"),
        trigger_drugs=("allopurinol",), values_a_start=True,
        sources=("PMID 27916277", "PMID 29247151", "PMID 35814340"),
        note=("Jutkowitz 2017, Table 2, the White/Hispanic stratum (the "
              "lowest; ancestry is not modeled): +0.0010 QALYs and +$189 "
              "including the $129 test (2016 USD) per patient; only the 0.7% "
              "who carry HLA-B*58:01 change treatment (febuxostat), so a "
              "carrier is owed that value divided by 0.007"),
        exposure_inputs=(
            _cited("gout per 100,000 a year, ages 50-59", 155.5, "PMID 29247151",
                   "Elfishawi 2018, Table 3, 2009-2010"),
            _cited("urate-lowering therapy started within 12 months (UK)", 0.366,
                   "PMID 35814340", "Russell 2022, 2019; a UK share applied to "
                   "US incidence", tier=TIER_DERIVED)),
        inputs=(_cited("QALYs gained per tested patient", 0.0010, "PMID 27916277"),
                _cited("added cost per tested patient, 2016 USD", 189.0,
                       "PMID 27916277", unit="usd"),
                _cited("of which the test", 129.0, "PMID 27916277", unit="usd"))),
    "abacavir": Decision(
        key="abacavir", label="HLA-B*57:01-guided abacavir",
        basis=BASIS_DERIVED, exposure_window=(0.00003, 10.0),
        exposure_at=((40.0, 10.0, 5.7e-5), (40.0, 20.0, 9.4e-5),
                     (55.0, 10.0, 2.7e-5), (55.0, 20.0, 3.5e-5)),
        # the $110 includes the $68 test, sunk here (research/uncertainty_by_row.md)
        dqaly=0.04 / 12.0, dcost_usd=110.0 - 68.0, marginal_fraction=False,
        cost_year=2006, values_a_start=True, start_drugs=("abacavir",),
        sources=("PMID 18784465", "PMID 18256392"),
        note=("Schackman 2008: testing added 0.04 quality-adjusted months at "
              "$110; PREDICT-1 hypersensitivity 0% vs 2.7%, P<0.001"),
        exposure_inputs=(_cited(
            "abacavir share of first antiretroviral regimens, ART-naive",
            0.04, "PMID 35134850", "Ma 2022 (CNICS 2019-20), verified "
            "2026-09-25 (research/lifetime_exposure.md)"),),
        inputs=(_cited("quality-adjusted months gained", 0.04, "PMID 18784465"),
                _cited("added cost per tested patient, 2006 USD", 110.0,
                       "PMID 18784465", unit="usd"),
                _cited("of which the test", 68.0, "PMID 18784465",
                       "primary-analysis test cost", unit="usd"))),
    "irinotecan": Decision(
        key="irinotecan", label="UGT1A1-guided irinotecan dosing",
        basis=BASIS_DERIVED, exposure_window=(0.00085, 10.0),
        exposure_at=((40.0, 10.0, 0.00015), (40.0, 20.0, 0.001),
                     (55.0, 10.0, 0.00085), (55.0, 20.0, 0.0027)),
        dqaly=0.0002, dcost_usd=-580.0 * 1.10, marginal_fraction=False,
        values_a_start=True, start_drugs=("irinotecan", "folfiri"),
        sources=("PMID 26098842",),
        note=("Butzke 2016 (German payer): +0.0002 QALYs and EUR 580 saved "
              "per patient; the price year is not printed, so the exchange "
              "rate is an assumption"),
        exposure_inputs=(_assumed(
            "irinotecan share of metastatic colorectal treatment", 1.0,
            "second-line share not re-verified"),),
        inputs=(_cited("QALYs gained per tested patient", 0.0002, "PMID 26098842"),
                _cited("cost saved per tested patient, EUR", 580.0,
                       "PMID 26098842", unit="eur"),
                _assumed("USD per EUR", 1.10,
                         "price year not printed in the source"))),
    "statin_slco1b1": Decision(
        key="statin_slco1b1", label="SLCO1B1-guided statin prescribing",
        basis=BASIS_MEASURED_NULL, exposure_window=None,
        sources=("PMID 33270123",),
        note=("I-PICC, the only randomized trial of SLCO1B1-guided "
              "prescribing: LDL-C difference -1.1 mg/dL (90% CI -4.1 to 1.8); "
              "no per-patient cost-utility estimate exists"),
        inputs=_source_inputs("effect of genotype-guided prescribing "
                              "(measured null)", ("PMID 33270123",))),
    # NOT A MEASURED NULL FOR A CARRIER (2026-09-27). TOPIC's intention-to-
    # treat null answers "genotype everyone": about 90% of its patients were
    # non-carriers, dosed exactly as the control arm. In its carriers,
    # hematologic reactions fell from 22.9% to 2.6% (RR 0.11, 0.01-0.85).
    # A known carrier is owed the trial's increment divided by the carrier
    # share -- the carrier-share rule the clopidogrel model already applies
    # -- with the genotyping it charged removed as sunk.
    "thiopurine": Decision(
        key="thiopurine", label="TPMT/NUDT15-guided thiopurine dosing",
        basis=BASIS_DERIVED, exposure_window=None,
        dqaly=0.001, dcost_usd=(161.0 - 150.0) * 1.1069,
        marginal_fraction=False, cost_year=2016,
        carrier_share=_cited("TPMT variant carriers in TOPIC's intervention arm",
                             40.0 / 381.0, "PMID 30698675",
                             "Sluiter 2019 Table 1: 40 of 381 (10.5%)"),
        sources=("PMID 26072396", "PMID 30698675"),
        note=("TOPIC (Coenen 2015; trial-based CEA Sluiter 2019): intention to "
              "treat, hematologic reactions 7.4% vs 7.9%, RR 0.93 (0.57-1.52), "
              "but in carriers 2.6% vs 22.9%, RR 0.11 (0.01-0.85). Per carrier: "
              "the healthcare-perspective increment (+0.001 QALYs, 95% "
              "percentiles -0.009 to 0.010; +EUR 161 with EUR 150 genotyping, "
              "2016, 20 weeks) over the 10.5% carrier share, genotyping removed "
              "as sunk. A carrier of NUDT15 alone is not valued on this TPMT "
              "trial (NOT_ESTABLISHED_FOR_GENE)"),
        inputs=(_cited("QALYs gained per patient tested (TOPIC CEA, 20 weeks)",
                       0.001, "PMID 30698675", "Table 3: 0.302 vs 0.301"),
                _cited("incremental healthcare cost per patient tested, 2016 EUR "
                       "(with EUR 150 genotyping)", 161.0, "PMID 30698675",
                       "Table 4, without productivity losses", unit="eur"),
                _cited("genotyping in that cost, 2016 EUR (sunk here)", 150.0,
                       "PMID 30698675", "Methods: EUR 150 per patient", unit="eur"),
                _cited("USD per EUR, 2016 annual average", 1.1069,
                       "FRED EXUSEU (Federal Reserve H.10), 2016 annual average"),
                _cited("hematologic reactions in carriers, genotype-guided vs "
                       "standard dosing (RR)", 0.11, "PMID 26072396",
                       "abstract: 2.6% vs 22.9%, 95% CI 0.01-0.85"),
                _assumed("the trial's increment arises in carriers only", 1.0,
                         "non-carriers in the intervention arm were dosed as "
                         "controls; the QALY interval spans zero"),
                _assumed("20-week trial horizon; no later effect counted", 1.0,
                         "the trial's own horizon; longer-term effects of an "
                         "averted myelotoxicity are not sourced"))),
    # ── research/pgx_all_pairs.md, verified 2026-09-24 ──────────────────
    # Per carrier if exposed; no sourced US start rate exists for these
    # drugs, so the value today is not calculated (shown as such, never $0).
    "dpyd": Decision(
        key="dpyd", label="DPYD-guided fluorouracil / capecitabine dosing",
        basis=BASIS_DERIVED, exposure_window=None,
        dqaly=0.0038, dcost_usd=78.0 - 174.42, marginal_fraction=False,
        cost_year=2020,
        carrier_share=_cited("DPYD deleterious-variant carriers in the model",
                             0.063, "PMID 35668003", "Brooks 2022, Table 1"),
        trigger_drugs=("fluorouracil", "capecitabine", "fluoropyrimidine",
                       "5-fu"), values_a_start=True,
        sources=("PMID 35668003", "PMID 30348537", "PMID 26573078"),
        note=("Brooks 2022 US CEA (stage III colon cancer, 5 years, 2020 "
              "USD): genotyping +$78 and +0.0038 QALYs per patient including "
              "the $174.42 test; only the 6.3% carriers are dose-reduced, so "
              "a carrier is owed the value divided by 0.063 (false-positive "
              "harm in non-carriers is charged to carriers: conservative). "
              "Effect from prospective genotype-guided dosing against "
              "historical controls (toxicity 73% to 28%)"),
        inputs=(_cited("QALYs gained per tested patient", 0.0038, "PMID 35668003"),
                _cited("added cost per tested patient, 2020 USD", 78.0,
                       "PMID 35668003", unit="usd"),
                _cited("of which the test", 174.42, "PMID 35668003", unit="usd"))),
    # A SECOND DPYD DECISION WITH ITS OWN KEY (project, 2026-10-30: built from
    # the 2026-10-01 evidence table): Chiddarwar 2026 prices the strategy at
    # about three times the colon QALY gain, in other patients, so it never
    # re-prices the colon row. Women only; it yields to a stated start.
    "dpyd_breast": Decision(
        key="dpyd_breast",
        label="DPYD-guided capecitabine dosing, metastatic breast cancer",
        basis=BASIS_DERIVED, exposure_window=None,
        dqaly=0.012, dcost_usd=155.0 - 174.81, marginal_fraction=False,
        cost_year=2024, sex_only="female", yields_to_stated_start=True,
        carrier_share=_cited("DPYD variant carriers in the model", 0.063,
                             "PMID 41902937",
                             "Chiddarwar 2026 Table 1: 0.063 (range 3%-8%)"),
        trigger_drugs=("fluorouracil", "capecitabine", "fluoropyrimidine",
                       "5-fu"),
        sources=("PMID 41902937", "PMID 30348537"),
        note=("Chiddarwar 2026 US CEA (62-year-old women newly diagnosed with "
              "metastatic breast cancer on capecitabine, lifetime, 3%, 2024 "
              "USD, US payer): genotyping +$155 and +0.012 QALYs per tested "
              "patient including the $174.81 test (CPT 81232); only the 6.3% "
              "carriers are dose-reduced (to 75%), so a carrier is owed the "
              "value divided by 0.063. Its own, second decision key, never the "
              "colon row: that row is priced at Brooks 2022 colon values, about "
              "a third of this QALY gain, and the two sources model different "
              "patients. A planned start is NOT valued here, so the colon row "
              "remains the only one a stated start can claim"),
        inputs=(_cited("QALYs gained per tested patient", 0.012, "PMID 41902937",
                       "Table 2: 1.162 vs 1.15"),
                _cited("added cost per tested patient, 2024 USD", 155.0,
                       "PMID 41902937", "Table 2: $2,832 vs $2,677", unit="usd"),
                _cited("of which the test", 174.81, "PMID 41902937",
                       "Table 1: CPT 81232, CMS Clinical Lab Fee Schedule",
                       unit="usd"))),
    "carbamazepine_b1502": Decision(
        key="carbamazepine_b1502",
        label="HLA-B*15:02-guided carbamazepine (avoid in carriers)",
        basis=BASIS_DERIVED, exposure_window=None,
        dqaly=0.0299 * 0.0814 * _QALE_DISC3[55], qale_scaled=True, dcost_usd=-(0.0299 * 30_990.0),
        marginal_fraction=False, trigger_drugs=("carbamazepine",),
        values_a_start=True,
        sources=("PMID 21428768", "PMID 27039263"),
        note=("Chung 2011 (Taiwan, prospective): historical SJS/TEN 0.23% "
              "among all users, 7.7% carried HLA-B*15:02, none after "
              "screening, so 3.0% per carrier; Hsu 2016 (US inpatients): "
              "incidence-weighted mortality 8.1% and cost $30,990 per case"),
        inputs=(_cited("SJS/TEN in carbamazepine users, historical", 0.0023,
                       "PMID 21428768"),
                _cited("HLA-B*15:02 carriers among users", 0.077, "PMID 21428768"),
                _cited("mortality per SJS/TEN case, weighted", 0.0814,
                       "PMID 27039263", tier=TIER_DERIVED),
                _cited("cost per SJS/TEN admission, weighted", 30_990.0,
                       "PMID 27039263", tier=TIER_DERIVED, unit="usd"),
                _QALE_INPUT,
                _assumed("price year of the admission cost", 0.0,
                         "NIS 2009-2012; not printed"),
                # THE COMPARATOR IS AN ASSUMPTION (final correction, 2026-10-23, audit F6): the value is avoiding carbamazepine in a carrier
                # against no HLA-B*15:02 screening, but the CPIC guideline (PA166251448) already recommends genotype-guided prescribing, and
                # the alternative drug's own cost and harms are not charged
                _assumed("comparator: no HLA-B*15:02 screening", 0.0,
                         "the CPIC guideline already recommends genotype-guided prescribing, so where testing precedes carbamazepine this "
                         "overstates the increment; the alternative drug's cost and harms are not charged either"))),
    "ryr1_anesthesia": Decision(
        key="ryr1_anesthesia",
        label="RYR1/CACNA1S: non-triggering anesthesia (malignant hyperthermia)",
        basis=BASIS_DERIVED, exposure_window=None,
        dqaly=1.70e-3 * 0.055 * _QALE_DISC3[55], dcost_usd=0.0, qale_scaled=True, marginal_fraction=False,
        values_a_start=True, each_use_a_start=True,
        start_drugs=("general anesthe", "general anesthe", "sevoflurane",
                     "desflurane", "isoflurane", "succinylcholine"),
        sources=("PMID 29672336", "PMID 24195946", "PMID 30550426"),
        note=("per triggering anesthetic: 5.85 MH cases per million general "
              "anesthetics over a carrier prevalence of 3 in 870 exomes gives "
              "0.17% per carrier; mortality 1 to 10% (midpoint 5.5% used). The "
              "strategy's anesthesia preparation, the dantrolene an averted "
              "episode saves and the counseling of returning the finding are "
              "charged (Bennette 2015 Table 1); non-fatal harm and ICU costs "
              "are not sourced and are left out (understates)"),
        inputs=(_cited("MH cases per general anesthetic", 5.85e-6,
                       "PMID 29672336"),
                _cited("MHS-variant carriers in unselected exomes", 3 / 870,
                       "PMID 24195946"),
                _cited("MH mortality, midpoint of the printed 1 to 10%", 0.055,
                       "PMID 30550426", "\"Overall mortality was 1 to 10%\"; "
                       "the top of the range was used before 2026-09-26"),
                _QALE_INPUT)),
}

_LT = "research/lifetime_exposure.md (verified 2026-09-25)"
#: BANDED INPUTS (release review, 2026-09-28): a banded rate's displayed value
#: is the band that applies at the assumed age 45; every band is in its note,
#: and the chain applies each band at its own age


def _held(what: str) -> Input:
    return Input(name=f"{what} held at its latest printed value for life",
                 value=1.0, tier=TIER_ASSUMPTION, ref="treatment shares drift "
                 "over decades; no lifetime trend is sourced", gap=GAP_MODELLED)


_AMI = ((25, 55, 56.9), (55, 75, 299.3), (75, 110, 827.7))
_PCI = ((0, 55, 0.837), (55, 65, 0.689), (65, 75, 0.638), (75, 110, 0.460))
_AF = ((45, 55, 95.6), (55, 60, 241.8), (60, 65, 421.5), (65, 70, 746.7),
       (70, 75, 1215.3), (75, 80, 1889.3), (80, 85, 2978.4), (85, 90, 4482.1))
_VTE = ((18, 40, 81.0), (40, 50, 216.0), (50, 60, 335.0), (60, 70, 510.0),
        (70, 80, 776.0), (80, 110, 1316.0))
_VTE_OAC = ((0, 75, 0.523 * 0.108), (75, 80, 0.511 * 0.108), (80, 110, 0.454 * 0.108))
_GOUT = ((18, 30, 31.0), (30, 40, 68.6), (40, 50, 67.3), (50, 60, 155.5),
         (60, 70, 243.8), (70, 80, 294.0), (80, 110, 369.7))
_HIV = ((13, 25, 12.8), (25, 35, 30.3), (35, 45, 19.8), (45, 50, 11.5),
        (50, 55, 10.2), (55, 60, 8.0), (60, 65, 5.6), (65, 70, 3.2),
        (70, 75, 1.6), (75, 80, 0.8), (80, 85, 0.4), (85, 110, 0.2))
_CRC = ((40, 45, 22.5), (45, 50, 43.9), (50, 55, 68.0), (55, 60, 70.3),
        (60, 65, 88.4), (65, 70, 113.6), (70, 75, 134.1), (75, 80, 161.1),
        (80, 85, 207.2), (85, 90, 252.6), (90, 110, 232.7))
_CRC_FP = ((0, 50, 0.58), (50, 65, 0.49), (65, 75, 0.44), (75, 110, 0.26))
#: Metastatic breast cancer per 100,000 adult women a year, a floor: US breast
#: cancer deaths by age (SEER) over Census female population by band.
_MBC = ((20, 35, 0.25), (35, 45, 1.81), (45, 55, 4.52), (55, 65, 8.56),
        (65, 75, 12.70), (75, 85, 20.52), (85, 110, 42.16))
#: Minor ischemic stroke discharged on clopidogrel-aspirin, per 100,000 a
#: year: BASIC ischemic incidence (PMID 22445684) x 0.652 minor (GWTG) x
#: 0.455 DAPT (GWTG, PMIDs 35900761, 41565167); midpoints of the bands.
_MINOR_STROKE_DAPT = ((45, 50, 14.5), (50, 55, 27.5), (55, 60, 35.0),
                      (60, 65, 62.0), (65, 70, 65.0), (70, 75, 103.0),
                      (75, 80, 154.5), (80, 85, 224.5), (85, 90, 287.5),
                      (90, 110, 390.0))
_LIFETIME = {
    "clopidogrel": (
        ((_AMI, True, tuple((lo, hi, sh * 0.514) for lo, hi, sh in _PCI)),),
        (_cited("first heart attack per 100,000 a year, 25-54 / 55-74 / 75+",
                56.9, "PMID 27751900", "Reynolds 2017 Table 2, 2008: 56.9 / "
                "299.3 / 827.7 (75+ open)"),
         _cited("P(stent | first heart attack) by age, 2018", 0.837,
                "PMC9496437", "Worcester, Table 5: 0.837 / 0.689 / 0.638 / 0.460"),
         _cited("clopidogrel share after a heart attack treated with a stent",
                0.514, "PMID 41848042", "Fath 2026, 2023"),
         _held("the clopidogrel share"))),
    "warfarin": (
        ((_AF, False, ((0, 110, 0.020),)), (_VTE, True, _VTE_OAC)),
        (_cited("incident AF per 100,000 a year, 45-54 to 85-89", 95.6,
                "PMID 30002066", "Mou 2018 (ARIC) Table 2, pooled; top band "
                "85-89 closed; misses outpatient AF (understates)"),
         _cited("warfarin started within 12 months of incident AF", 0.020,
                "PMID 36399339", "Ko 2022: 436 of 21,603 (Medicare Advantage)"),
         _cited("VTE per 100,000 a year, 18-39 to 80+", 216.0, "PMID 33423245",
                "Wendelboe 2021 Table 2 (80+ open)"),
         _cited("oral anticoagulant within 30 days of VTE, 65-74 / 75-79 / 80+",
                0.523, "PMC12005561", "Medicare 2015-19: 0.523 / 0.511 / 0.454"),
         _cited("warfarin share of anticoagulated VTE, 2019", 0.108,
                "PMC12005561"),
         _assumed("anticoagulant share after VTE under 65", 0.523,
                  "not printed; the 65-74 share used"),
         _held("the warfarin shares"))),
    "allopurinol": (
        ((_GOUT, True, ((0, 110, 0.366),)),),
        (_cited("gout per 100,000 a year, 18-29 to 80+", 67.3, "PMID 29247151",
                "Elfishawi 2018 Table 3, 2009-10 (80+ open, 39 cases)"),
         _cited("urate-lowering therapy started within 12 months (UK)", 0.366,
                "PMID 35814340", "Russell 2022; no US share found",
                tier=TIER_DERIVED),
         _held("the urate-lowering share"))),
    "clopidogrel_stroke": (
        ((_MINOR_STROKE_DAPT, True, ((0, 110, 1.0),)),),
        (_cited("minor ischemic stroke discharged on clopidogrel-aspirin, per "
                "100,000 a year, 45-49 to 90+", 14.5,
                "PMID 22445684; PMID 35900761; PMID 41565167",
                "BASIC incidence (PMID 22445684) x 0.652 minor x 0.44-0.47 DAPT "
                "(GWTG-Stroke); counts all incident strokes (overstates first "
                "events; recent rates 15-25% lower at older ages)",
                tier=TIER_DERIVED),
         _held("the DAPT share"))),
    "dpyd": (
        ((_CRC, True, _CRC_FP),),
        (_cited("colorectal cancer per 100,000 a year, 40-44 to 90+", 43.9,
                "SEER*Explorer 2019-2023", "delay-adjusted, both sexes; "
                "22.5 / 43.9 / 68.0 / 70.3 / 88.4 / 113.6 / 134.1 / 161.1 / "
                "207.2 / 252.6 / 232.7 (90+ open)"),
         _cited("share starting a fluoropyrimidine, <50 / 50-64 / 65-74 / 75+",
                0.49, "PMC2893553; PMC8575307; PMC9177898; PMC6943094; "
                "PMC3960341; PMC9857024",
                "receipt by stage and age (CanCORS stage III; NCDB stage II "
                "and III; SEER stage IV 64.01%; SEER-Medicare; Flatiron "
                "0.935 of treated mCRC) weighted by the SEER*Explorer stage "
                "mix by age: 0.58 / 0.49 / 0.44 / 0.26", tier=TIER_DERIVED),
         _held("the fluoropyrimidine share"))),
    "dpyd_breast": (
        ((_MBC, True, ((0, 110, 0.226),)),),
        (_cited("metastatic breast cancer per 100,000 adult women a year, "
                "20-34 to 85+", 31.0, "SEER Cancer Stat Facts; US Census 2024",
                "DERIVED floor: estimated US breast cancer deaths (42,140) over "
                "women 18+ (136,045,641), banded by SEER share of deaths by age; "
                "dated at death, so the oldest bands run high",
                tier=TIER_DERIVED),
         _cited("ever starting capecitabine among women starting first-line "
                "therapy for metastatic disease", 0.226, "PMID 42554864",
                "Traina 2026 (claims 2016-2023, PD-L1-negative triple-negative "
                "cohort, transferred): first line 12.7% + second line 44.5% x "
                "16.2% + third line 16.0% x 16.8%, each line's share read as a "
                "share of that line; sourced bracket 0.053-0.397",
                tier=TIER_DERIVED),
         _assumed("capecitabine start counted at any line, valued as the "
                  "first-line use the source models", 1.0,
                  "the CEA prices first-line use; later lines are counted as if "
                  "they were, which overstates the value"),
         _held("the capecitabine share"))),
    "carbamazepine_b1502": (
        ((((18, 110, 70.5),), True, ((0, 110, 1.0),)),),
        (_cited("new carbamazepine recipients per 100,000 a year", 70.5,
                "PMC6563578", "Chanfreau-Coffinier 2019 (VHA FY2012-17): "
                "32,868 of 7,769,359 over 6 years"),
         _assumed("the rate is the same at every adult age", 70.5,
                  "not printed by age; a VHA population (mean age 58)"))),
    "abacavir": (
        ((_HIV, True, ((0, 110, 0.04),)),),
        (_cited("HIV diagnoses per 100,000 a year by age, 2024", 8.0,
                "CDC AtlasPlus 2024", "13-24 to 85+ (85+ open)"),
         _cited("abacavir share of first regimens, ART-naive, 2019-20", 0.04,
                "PMID 35134850", "Ma 2022 (CNICS)"),
         _held("the abacavir share"))),
}


_LIFE_TABLE_INPUT = Input(
    name="US survival, period life table 2015 (m_x)", value=2015.0,
    tier=TIER_DERIVED, citation="Human Mortality Database, USA 2015",
    ref="data/LifeTable_USA_Mx_2015.csv (via DARTH)")


#: NHSR No. 11 (Cullen 2009, revised), Figure 4: ambulatory surgery
#: procedures per 1,000 a year by age, male / female; 34.7 million visits for
#: 53.3 million procedures; general anesthesia alone at 30.7% of visits.
_ASC_PROC = {"male": ((15, 45, 75.0), (45, 65, 237.0), (65, 75, 465.0), (75, 110, 491.0)),
             "female": ((15, 45, 129.0), (45, 65, 300.0), (65, 75, 503.0), (75, 110, 396.0))}
_GA_PER_PROC = (34.7 / 53.3) * 0.307
_RYR1_INPUTS = (
    _cited("ambulatory surgery procedures per 1,000 a year, 45-64 (M / F)", 237.0,
           "NCHS NHSR No. 11", "Cullen 2009 (2006, revised), Figure 4: "
           "M 75 / 237 / 465 / 491, F 129 / 300 / 503 / 396 (15-44 to 75+)"),
    _cited("ambulatory surgery visits per procedure", 34.7 / 53.3,
           "NCHS NHSR No. 11", "34.7 million visits, 53.3 million procedures",
           tier=TIER_DERIVED),
    _cited("visits with general anesthesia alone", 0.307, "NCHS NHSR No. 11",
           "all ages; not printed by age"),
    _assumed("general-anesthesia share the same at every age", 0.307,
             "printed for all ages only"),
    _assumed("inpatient anesthetics not counted", 0.0,
             "NHDS not opened; understates the count"))


#: THE STRATEGY'S OWN COSTS, from the same source as the alternative model of
#: this strategy (Bennette 2015 Table 1, 2013 USD; worked comparison,
#: docs/public_demo/RYR1_WORKED_COMPARISON_hu04B1AE_2026-09-26.md): the chain
#: charged nothing, while Bennette's model of the same strategy charges the
#: anesthesia preparation, credits the dantrolene an averted episode saves,
#: and (as every Bennette row here does) the post-test counseling and variant
#: review of returning the finding. Non-fatal harm and ICU costs of an
#: episode stay unpriced (not sourced; understates).
_RYR1_PREP_2013, _RYR1_DANTROLENE_2013 = 75.0, 2340.0
_RYR1_P_EPISODE = 1.70e-3
_RYR1_COST_INPUTS = (
    _cited("anesthesia preparation per anesthetic (charcoal filter), 2013 USD",
           _RYR1_PREP_2013, "PMID 25394171", "Bennette 2015 Table 1 ($50-125)",
           unit="usd"),
    _cited("dantrolene for an episode averted (36 vials), 2013 USD",
           _RYR1_DANTROLENE_2013, "PMID 25394171", "Bennette 2015 Table 1",
           unit="usd"),
    _cited("post-test counseling and variant review, once, 2013 USD",
           250.0 + 95.0, "PMID 25394171", "Bennette 2015 Table 1: $250 + $95",
           unit="usd"),
    *_price_input(2013))


#: THE VALUE'S SIGN RESTS ON THIS INPUT (worked comparison, 2026-09-26): the
#: per-carrier risk is a US incidence over ClinSeq's 3/870 "predicted
#: pathogenic" carriers (2013 criteria; 95% CI about 0.07-1.0%), set against a
#: ClinVar P/LP finding -- a looser definition than the finding's. Iceland's
#: 1 in 1,450 actionable carriers (Fridriksdottir 2021) would make the value
#: positive (about +$221 at 45 for a man), but would divide a US incidence by
#: an Icelandic prevalence. Stated, not changed.
_RYR1_PREVALENCE_CAVEAT = _assumed(
    "carrier prevalence (the value's sign rests on it)", 3 / 870,
    "ClinSeq 3/870 'predicted pathogenic' (2013) against a ClinVar P/LP "
    "finding; Iceland's 1 in 1,450 (Fridriksdottir 2021) would make the value "
    "positive; the fraction of MH episodes in identifiable carriers is not "
    "sourced")


def _ryr1_bands(sex: str | None) -> list:
    """Expected general anesthetics a year, by age (per 100,000 units for
    `_lifetime_bands`, so rate x share / 100,000 = anesthetics a year)."""
    sx = str(sex or "").strip().lower()
    if sx in _ASC_PROC:
        rows = _ASC_PROC[sx]
    else:
        rows = tuple((lo, hi, (m + f) / 2.0) for (lo, hi, m), (_l, _h, f)
                     in zip(_ASC_PROC["male"], _ASC_PROC["female"], strict=False))
    return [(lo, hi, r / 1000.0 * _GA_PER_PROC) for lo, hi, r in rows]


def _lifetime_bands(routes) -> tuple[list, bool]:
    """One band set of first-start hazards per year: each route's incidence
    times its share, summed, over the union of their breakpoints."""
    cuts = sorted({float(x) for inc, _o, sh in routes
                   for band in (inc, sh) for lo, hi, _v in band for x in (lo, hi)})
    out = []
    for lo, hi in zip(cuts, cuts[1:], strict=False):
        h = 0.0
        for inc, top_open, share in routes:
            r = next((v for a, b, v in inc if a <= lo < b), None)
            if r is None and top_open and lo >= inc[-1][0]:
                r = inc[-1][2]
            f = next((v for a, b, v in share if a <= lo < b), 0.0)
            h += (r or 0.0) / 100_000.0 * f
        if h:
            out.append((lo, hi, h))
    return out, any(o for _i, o, _s in routes)


_MUJWARA_QALY, _MUJWARA_COST = 0.011, 181.0
_ARAGAM_IN_BAND, _ARAGAM_BAND, _ARAGAM_ALL = 652, 5890, 16002
#: Where Aragam's counts come from (full text checked 2026-11-09): pooled
#: across three US biobanks. UK Biobank appears there only as cited prior work.
_ARAGAM_COHORT = "Partners, Penn and Mount Sinai BioMe biobanks, pooled; transferred"

#: Polygenic panels priced by a derived decision value (per high-score
#: adult, already a 10-year present value in its source).
PRS_DECISIONS: dict[str, Decision] = {
    "Coronary Artery Disease": Decision(
        key="prs_cad_statin",
        label="CAD polygenic score: statin decision in the borderline-intermediate band",
        basis=BASIS_DERIVED, exposure_window=(1.0, 1.0), cost_year=2019,
        # audit M4 (2026-09-26): Mujwara assumes every high-score adult
        # starts a statin; MI-GENES measured the change disclosure makes,
        # 39% vs 22%, so only the 17-point increment is credited.
        dqaly=(_MUJWARA_QALY / (_ARAGAM_IN_BAND / _ARAGAM_BAND)
               * (_ARAGAM_IN_BAND / _ARAGAM_ALL) / 0.20) * (0.39 - 0.22),
        dcost_usd=-(_MUJWARA_COST / (_ARAGAM_IN_BAND / _ARAGAM_BAND)
                    * (_ARAGAM_IN_BAND / _ARAGAM_ALL) / 0.20) * (0.39 - 0.22),
        marginal_fraction=False, discount_to_exposure=False,
        sources=("PMID 35699184", "PMID 32498804 (PMC7346975)"),
        note=("Mujwara 2022: +0.011 QALY and -$181 per person in the 5-20% "
              "10-year risk band over 10 years (2019 US$, 3%); Aragam 2020: "
              "652 of 5,890 in-band adults are top-fifth PRS without a statin "
              "(4.1% of 16,002 primary-prevention adults). Restated per "
              "top-fifth adult. Source funded by a PRS vendor; the independent "
              "US CEA (Jarmul 2018) found testing generally not cost-effective"),
        inputs=(_cited("QALYs gained per in-band adult, 10 years",
                       _MUJWARA_QALY, "PMID 35699184"),
                _cited("cost saved per in-band adult, 2019 USD", _MUJWARA_COST,
                       "PMID 35699184", unit="usd"),
                _cited("in-band top-fifth adults without a statin",
                       _ARAGAM_IN_BAND, "PMID 32498804", _ARAGAM_COHORT,
                       tier=TIER_DERIVED),
                _cited("in-band adults", _ARAGAM_BAND, "PMID 32498804",
                       _ARAGAM_COHORT, tier=TIER_DERIVED),
                _cited("primary-prevention adults", _ARAGAM_ALL,
                       "PMID 32498804", _ARAGAM_COHORT,
                       tier=TIER_DERIVED),
                _cited("statins started after disclosing a genetic risk score "
                       "(vs 22% with a conventional score)", 0.39,
                       "PMID 26915630", "MI-GENES RCT, Kullo 2016: the score "
                       "changes the decision"),
                _cited("statins started with a conventional risk score", 0.22,
                       "PMID 26915630", "MI-GENES control arm; only the "
                       "difference is credited"),
                _cited("share of adults in the top fifth of the score", 0.20,
                       "PMID 32498804",
                       "definition of the high-score group in the source"))),
}

#: THE CAD STATIN DECISION, GATED (2026-09-26). Mujwara's population is
#: adults 40-75 in primary prevention with a 10-year pooled-cohort risk of
#: 5-<20% and no statin. Inside it, a top-fifth score is worth the source's
#: in-band value restated per reclassified adult (Aragam's 652 of 5,890) times
#: the MI-GENES uptake increment; outside it the score changes nothing, since
#: conventional risk already decides. Measured labs make the gate executable.
from econ.methods import pce as _pce
from econ.parameters.params import value as _param_value  # noqa: E402

CAD_IN_BAND = Decision(
    key="prs_cad_statin",
    label="CAD polygenic score: statin decision, risk measured in the five-to-under-twenty-percent band",
    cost_year=2019,                       # Mujwara 2022 prints 2019 US$ (E-102: it was left undeclared and the saving was never restated)
    basis=BASIS_DERIVED, exposure_window=(1.0, 1.0),
    dqaly=_MUJWARA_QALY / (_ARAGAM_IN_BAND / _ARAGAM_BAND) * (0.39 - 0.22),
    dcost_usd=-_MUJWARA_COST / (_ARAGAM_IN_BAND / _ARAGAM_BAND) * (0.39 - 0.22),
    marginal_fraction=False, discount_to_exposure=False,
    sources=("PMID 35699184", "PMID 32498804 (PMC7346975)", "PMID 26915630",
             "PMID 24222018"),
    note=("Mujwara 2022 in-band value per top-fifth adult without a statin "
          "(Aragam 2020: 652 of 5,890 in-band adults), times the MI-GENES "
          "uptake increment (39% vs 22%). Gated on the person's own pooled "
          "cohort risk. Source funded by a PRS vendor"),
    inputs=(_cited("QALYs gained per in-band adult, 10 years", _MUJWARA_QALY,
                   "PMID 35699184"),
            _cited("cost saved per in-band adult, 2019 USD", _MUJWARA_COST,
                   "PMID 35699184", unit="usd"),
            _cited("in-band top-fifth adults without a statin", _ARAGAM_IN_BAND,
                   "PMID 32498804", _ARAGAM_COHORT, tier=TIER_DERIVED),
            _cited("in-band adults", _ARAGAM_BAND, "PMID 32498804",
                   _ARAGAM_COHORT, tier=TIER_DERIVED),
            _cited("statins started after disclosing a genetic risk score",
                   0.39, "PMID 26915630", "MI-GENES RCT, Kullo 2016"),
            _cited("statins started with a conventional risk score", 0.22,
                   "PMID 26915630", "MI-GENES control arm")))

#: A ClinVar loss-of-function call in a pharmacogene names the drug its
#: decision is for, so the per-carrier drug decision can fire on it.
_PGX_CLINVAR_DRUGS = {"DPYD": "fluorouracil"}


def _PGX_CLINVAR_DRUG_ROWS(rows) -> list[dict]:
    return [{"drug": _PGX_CLINVAR_DRUGS[g]} for r in rows
            if not _refused(r) and _state(r) in _DECISION_STATES
            for g in _genes(r) if g in _PGX_CLINVAR_DRUGS]


def _base(key: str) -> str:
    return key[:-len("_after_10y")] if key.endswith("_after_10y") else key


def _reproductive_genes(rows, extra_genes=()) -> list[str]:
    return sorted({g for r in rows or () if _state(r) == "recessive_carrier"
                   for g in _genes(r)} | {str(g).upper() for g in extra_genes or ()})


def reproductive_information(rows, extra_genes=()) -> list[dict]:
    """One partner-testing decision record per recessive carrier gene."""
    from econ.pathways.reproductive import reproductive_information as _ri
    out = []
    for g in _reproductive_genes(rows, extra_genes):
        rec = _ri.partner_testing(g)
        if rec is not None:
            out.append(rec)
    return out


def reproductive_unresolved(rows, extra_genes=()) -> list[dict]:
    """A recessive carrier gene with NO partner-testing record, and why
    (2026-09-27): these carriers used to vanish from the reproductive ledger
    (an HBA2 and a MUTYH carrier in the public cohort). The partner's carrier
    probability is the missing input, so the decision is technically
    unresolved, not absent."""
    from econ.pathways.reproductive import reproductive_information as _ri
    out = []
    for g in _reproductive_genes(rows, extra_genes):
        if _ri.partner_testing(g) is not None:
            continue
        if g in _ri.NOT_MEASURABLE:
            why = ("the partner's carrier probability is not measurable from "
                   "SNV-level population data for this copy-number, repeat or "
                   "pseudogene-driven gene")
        elif g not in _ri._table():
            why = ("the partner's carrier probability is not tabulated: the "
                   "gene is not on the carrier-screening panel the frequency "
                   "source covers (Gruzin 2025, gnomAD v4 x ClinVar P/LP)")
        else:
            why = "no pathogenic allele frequency is tabulated for the partner"
        out.append({"gene": g, "decision": "partner carrier testing",
                    "missing": "partner carrier probability", "reason": why,
                    "method": "NOT_ASSESSABLE", "sources": [_ri.SOURCE]})
    return out


#: THE DISCOVERY QUEUE, SEARCHED (research/sprint_queue_genes_2026_09_26.md):
#: genes whose pathogenic findings reach the engine with no economic anchor,
#: and the exact link the literature does not supply for an UNSELECTED
#: carrier. Listed as evidence insufficient after a search, not as a gap.
QUEUE_RESEARCH: dict[str, str] = {
    "APC": ("no colorectal cancer incidence for genotype-first carriers without "
            "polyposis (MyCode: a small minority had polyposis, PMID 37542411); no CEA of "
            "carriers found by screening"),
    "CDH1": ("no CEA; penetrance (roughly a third to two-fifths by 80) comes from clinically tested "
             "families; the effect of surveillance on life expectancy is unknown"),
    "RET": ("genotype-first carriers are mostly ATA moderate-risk with no excess "
            "mortality (West 2025, underpowered); US surveillance and "
            "thyroidectomy costs and utility are not sourced"),
    "VHL": ("penetrance of VHL variants found by screening is not known; no CEA"),
    "PTEN": ("lifetime risks come from clinic-selected patients; the only CEA "
             "tests Cowden-like cancer patients"),
    "STK11": ("only pancreatic-screening ICERs are available, without "
              "per-person increments; no genotype-first data"),
    "LMNA": ("no unselected-cohort penetrance for strict P/LP variants; no CEA "
             "and no ICD trial"),
    "TP53": ("the one US model (Tak 2019) counts life-years, not QALYs, for "
             "family-ascertained carriers from birth; genome-first adults have "
             "a median first cancer at 66-67"),
    "TTR": ("the value of surveillance or earlier diagnosis is not estimated; "
            "tafamidis itself is about $880,000 per QALY at list price"),
    # searched 2026-09-27: care changes (2021 international TSC consensus,
    # Northrup, PMID 34399110) and the schedule's cost is computable; the
    # health effect for an incidentally found adult is what no source gives
    "TSC2": ("care changes (2021 international consensus: abdominal MRI every "
             "1-3 years for life, chest CT for LAM in women, yearly kidney "
             "function), but no source gives its health effect for an "
             "adult found by screening (not because of symptoms or family history): genotype-first penetrance is low and "
             "record-based (Fasham 2026, PMID 42151584: about a third of the "
             "genotype-first carriers had a recorded TSC diagnosis and about "
             "half no recorded manifestation) and no "
             "study measures what surveillance changes in angiomyolipoma "
             "bleeding, kidney failure or LAM for them; no CEA exists"),
}
QUEUE_RESEARCH.setdefault("TSC1", QUEUE_RESEARCH["TSC2"])

#: A family-context value (conditional) and the decision an INCIDENTALLY
#: found carrier faces, which no source prices (2026-09-27 research).
GENOTYPE_FIRST_GAP: dict[str, tuple[str, str]] = {
    "carrier_lqt_b45": (
        "Long QT variant found by screening: ECG evaluation, beta-blocker if "
        "the QTc is prolonged",
        "care changes (a P/LP variant diagnoses LQTS in ESC 2022; beta-blockers "
        "with QT prolongation), and the costs are Medicare-priced (ECG, "
        "cardiology visit, generic nadolol); the missing input is the "
        "sudden-death risk of an incidentally found carrier, with and without "
        "QTc prolongation, which no genotype-first study reports: a minority "
        "of genotype-first carriers have a prolonged QTc (Choi 2021, PMID "
        "34319147), and none of the carriers diagnosed within a year of return "
        "in eMERGE-III received a defibrillator (Glazer 2022, PMID 34930020). "
        "The family-context value is the Bennette model, which assumes "
        "defibrillators for about a third of carriers and a family-derived "
        "sudden-death risk"),
}

#: Actionable pharmacogenes no priced decision covers, with the exact gap
#: (2026-09-27). A carrier row routed "owned by the PGx route" reached no
#: PGx decision, so "duplicate of a finding already counted" was untrue.
UNANCHORED_ACTIONABLE: dict[str, str] = {
    "G6PD": ("CPIC expanded G6PD guideline (PMID 36049896): a G6PD-deficient "
             "person should avoid high-risk drugs (rasburicase, pegloticase, "
             "dapsone, primaquine, tafenoquine; strong), and a heterozygous "
             "woman's risk is variable; no economic evaluation of G6PD-guided "
             "prescribing for a US adult is registered and the chance of "
             "exposure to these drugs is not sourced"),
}


#: A queue entry written for ONE condition of a gene must not be attached to a
#: finding reported for another (RET: medullary thyroid cancer / MEN2 versus
#: Hirschsprung disease). Genes absent here apply to any condition of the gene.
QUEUE_CONDITIONS = {"RET": "multiple endocrine neoplasia type 2 and medullary thyroid cancer"}
_QUEUE_CONDITION_TOKENS = {
    "RET": ("MULTIPLE ENDOCRINE", "MEN2", "MEN 2", "MEDULLARY", "PHEOCHROMOCYTOMA",
            "PARAGANGLIOMA", "THYROID CARCINOMA", "HYPERPARATHYROIDISM")}


def _cond_text(r: dict) -> str:
    return " ".join(str(r.get(k) or "") for k in ("clinvar_condition", "condition")
                    ).replace("_", " ")


def _queue_applies(gene: str, r: dict) -> bool:
    toks = _QUEUE_CONDITION_TOKENS.get(gene)
    cond = _cond_text(r).upper()
    return not toks or not cond.strip() or any(x in cond for x in toks)


def _unanchored_exclusion(r: dict) -> dict:
    """The exclusion entry for an unanchored actionable finding: its own
    refusal first (a low-fraction TP53 call), then the searched gap, then the
    discovery queue."""
    lab, genes = str(r.get("label") or ""), sorted(_genes(r))
    why = str(r.get("refusal_reason") or "")
    if why.startswith("low allele fraction"):
        return {"label": lab, "reason": why, "genes": genes,
                "method": "NOT_ASSESSABLE"}
    for g in genes:
        if g in QUEUE_RESEARCH and not _queue_applies(g, r):
            return {"label": lab, "genes": genes,
                    "reason": (f"{g}'s registry entry concerns " + QUEUE_CONDITIONS[g]
                               + "; this variant is reported for a different "
                               f"condition ({_cond_text(r).strip().title() or 'unstated'}), "
                               "for which no economic anchor exists"),
                    "method": "ACTIONABLE_FINDING_NO_ECONOMIC_ANCHOR"}
        if g in QUEUE_RESEARCH:
            return {"label": lab, "genes": genes,
                    "reason": ("evidence insufficient after a search "
                               "(2026-09-26): " + QUEUE_RESEARCH[g]),
                    "method": "EVIDENCE_INSUFFICIENT"}
    return {"label": lab, "reason": EXCL_NO_ANCHOR, "genes": genes}


EXCL_LABS_DECIDE = ("the measured labs already lead to the same care, so "
                    "the genome adds no incremental value")
EXCL_NO_ANCHOR = ("actionable finding with no economic anchor yet: in the "
                  "monetization discovery queue")
#: the same finding when a held registry model covers it (decision D-006): not "no model yet", and never summed
EXCL_HELD_MODEL = ("actionable finding valued only by a GenomeLens model held as not clinically supported: its value is shown "
                   "beside the reason it is held and is never summed")
EXCL_CAD_DECIDED = ("conventional risk already decides the statin question, "
                    "so the score changes nothing")
_STATINS = ("statin", "atorvastatin", "rosuvastatin", "simvastatin",
            "pravastatin", "lovastatin", "fluvastatin", "pitavastatin",
            "lipitor", "crestor", "zocor")
_BP_DRUGS = ("lisinopril", "enalapril", "ramipril", "losartan", "valsartan",
             "olmesartan", "irbesartan", "amlodipine", "nifedipine",
             "hydrochlorothiazide", "chlorthalidone", "metoprolol", "atenolol",
             "carvedilol", "spironolactone")
_DM_DRUGS = ("metformin", "insulin", "semaglutide", "empagliflozin",
             "dapagliflozin", "glipizide", "sitagliptin", "liraglutide")


def _drug_in(text, names) -> bool:
    """Does a stated medicine name one of `names`, as a whole word (final correction, 2026-10-24: the bare stem 'statin' matched nystatin,
    Sandostatin, cilastatin and pentostatin, so an LDLR carrier on an antifungal lost the familial-hypercholesterolemia value)?"""
    t = str(text or "").lower()
    return any(re.search(rf"(?<![a-z]){re.escape(n)}s?(?![a-z])", t) for n in names)


def cad_statin_gate(*, labs, age, sex, current) -> dict:
    """Is this person in the population the CAD score's value applies to?

    state "in_band" (value applies), "decided" (conventional risk or an
    existing statin settles it: the score changes nothing), or "unknown"
    (the gate cannot be evaluated; `why` names the missing input). Unknown
    binary inputs are spanned, never defaulted (econ.pce.risk_interval)."""
    labs = labs or {}
    cur = {str(x).lower() for x in current or ()}
    if any(_drug_in(c, _STATINS) for c in cur):
        return {"state": "decided", "why": "already taking a statin"}
    if age is None:
        return {"state": "unknown", "why": "age not observed"}
    if not 40.0 <= float(age) <= 75.0:
        return {"state": "decided", "why": f"age {float(age):g} is outside 40-75"}
    ldl = labs.get("ldl")
    if ldl is not None and float(ldl) >= 190:
        return {"state": "decided", "why": "LDL >= 190 mg/dL: statin indicated "
                                           "whatever the score"}
    a1c, fg = labs.get("hba1c"), labs.get("fasting_glucose")
    diabetes = None
    if any(_drug_in(c, _DM_DRUGS) for c in cur) or (
            a1c is not None and float(a1c) >= 6.5) or (
            fg is not None and float(fg) >= 126):
        return {"state": "decided", "why": "diabetes: statin indicated 40-75"}
    if a1c is not None and float(a1c) < 5.7:
        diabetes = False
    tc = labs.get("total_cholesterol")
    if tc is None and ldl is not None and labs.get("hdl") is not None \
            and labs.get("triglycerides") is not None:
        tc = float(ldl) + float(labs["hdl"]) + float(labs["triglycerides"]) / 5.0
    bp = True if any(_drug_in(c, _BP_DRUGS) for c in cur) else None
    iv = _pce.risk_interval(sex=sex, age=age, tc=tc, hdl=labs.get("hdl"),
                            sbp=labs.get("systolic_bp"), race=labs.get("race"),
                            bp_treated=bp if bp is not None else labs.get("bp_treated"),
                            smoker=labs.get("smoker"), diabetes=diabetes)
    if not iv["available"]:
        why = ("inputs outside the equations' validated range"
               if iv.get("out_of_domain") else
               "not measured: " + ", ".join(iv["missing"]))
        return {"state": "unknown", "why": why}
    lo, hi = iv["low"], iv["high"]
    if lo >= 0.05 and hi < 0.20:
        return {"state": "in_band", "low": lo, "high": hi, "why": ""}
    if hi < 0.05 or lo >= 0.20:
        return {"state": "decided", "low": lo, "high": hi,
                "why": f"10-year risk {lo:.1%}-{hi:.1%}, outside the five-to-under-twenty-percent band"}
    return {"state": "unknown", "low": lo, "high": hi,
            "why": (f"10-year risk {lo:.1%}-{hi:.1%} spans the band edge; "
                    "needed: " + ", ".join(iv["unknown"]))}


#: PROJECT CRITERION, 2026-09-24, for every polygenic panel: priced only on
#: "published evidence establishing a decision-relevant change in management
#: and associated incremental outcomes; otherwise excluded from the qualified
#: economic total." Only the CAD panel has it (PRS_DECISIONS). The T2D,
#: Alzheimer's, breast and prostate panels used to enter their disease pools
#: at the model's default risk and effect; they are now listed as excluded,
#: with this reason, until such evidence is registered.
EXCL_NO_DECISION_EVIDENCE = ("no published evidence of a decision-relevant "
                             "change in management with incremental outcomes")


# ── polygenic panels, research/polygenic_expected.md (2026-09-24) ───────
# DECISION LABELS ARE THE RESEARCH NOTE'S OWN TEXT (2026-10-23, owner flag F4): eight were stored cut at 110 characters ("... (FINDRISC 1",
# "... program (", "... instea"); each is restored in full, to its first clause where the note's whole text is a paragraph, with a
# threshold written in words where the note prints a bare percentage (a ratio no payload carries fails RATIO_PARITY).
# EXPECTED ONCE VALIDATED, every one: no trial shows the score itself
# changes the decision priced (the project's criterion keeps them out of the
# QUALIFIED total; here they show, labeled). Values are the expected value
# today for a top-decile adult over 10 years at ages 40 and 55, each from a
# published cost-effectiveness model (sources title-checked). Panels sharing
# one decision count once; the CAD statin decision (PRS_DECISIONS) owns the
# statin share.

@dataclass(frozen=True)
class PolygenicExpected:
    key: str
    keywords: tuple[str, ...]
    decision: str
    sex: str | None
    value_age40: float
    value_age55: float
    sources: tuple[str, ...]
    shared: str | None = None


POLYGENIC_EXPECTED: dict[str, PolygenicExpected] = {
    "t2d_prs": PolygenicExpected("t2d_prs", ('type 2 diabetes', 'type-2-diabetes', 't2d'), 'lifestyle intervention + medical therapy when a top-decile PRS lifts an intermediate-clinical-risk (FINDRISC ten-to-twenty-percent band) adult to a ten-year type 2 diabetes risk of twenty percent or more (Martikainen strategy)', None, 2101.0, 2101.0, ('PMID 36186460',), 't2d'),
    "breast_prs": PolygenicExpected("breast_prs", ('breast',), 'annual instead of biennial DBT screening for a top-decile woman (from 40, or from 55); NCCN/ACR threshold of a twenty-percent lifetime risk', 'female', 855.0, 902.0, ('PMID 41771133',), None),
    "prostate_prs": PolygenicExpected("prostate_prs", ('prostate',), 'age 40: begin biennial PSA at 45 instead of 50; age 55: quadrennial PSA 55-69 (PSA>10 biopsy threshold) instead of declining under USPSTF SDM', 'male', 190.0, 463.0, ('PMID 34023874', 'PMID 27010943'), None),
    "af_prs": PolygenicExpected("af_prs", ('atrial',), 'start wearable AF screening (PPG -> 1L ECG -> patch) at 55 (age-55 person) or at 50 (age-40 person) instead of 65', None, 0.0, 1507.0, ('PMID 36003419',), None),
    "alzheimers_prs": PolygenicExpected("alzheimers_prs", ('alzheimer',), 'enrol in a FINGER-type multidomain prevention program at 60, with the PRS as the at-risk trigger', None, 0.0, 3709.0, ('PMID 35841619',), None),
    "ischemic_stroke_prs": PolygenicExpected("ischemic_stroke_prs", ('stroke',), 'statin in a borderline adult (five-to-under-seven-and-a-half-percent ten-year ASCVD risk), with the top-decile stroke PRS as a risk enhancer', None, 519.0, 519.0, ('PMID 26172894',), 'statin'),
    "hypertension_sbp_prs": PolygenicExpected("hypertension_sbp_prs", ('hypertension', 'systolic'), 'start antihypertensive drugs at BP 130-139/80-89 in an adult currently advised lifestyle only', None, -43.0, -43.0, ('PMID 40827400',), None),
    "ckd_prs": PolygenicExpected("ckd_prs", ('chronic kidney', 'ckd'), 'one-time albuminuria (UACR) screening at 55 plus SGLT2i if positive, for a person not otherwise screened', None, 0.0, 4238.0, ('PMID 37216661',), 'ckd'),
    "mdd_prs": PolygenicExpected("mdd_prs", ('depress',), 'screen for subthreshold depression and offer minimal-contact CBT (indicated prevention); MDD screening itself is already universal', None, 242.0, 242.0, ('PMID 21853053',), None),
    "ibd_prs": PolygenicExpected("ibd_prs", ('inflammatory bowel',), 'tested: skip fecal-calprotectin triage and go straight to endoscopy for a PRS-high symptomatic adult', None, 0.0, 0.0, ('PMID 23883663',), None),
    "asthma_prs": PolygenicExpected("asthma_prs", ('asthma',), 'tested: lower symptom threshold for diagnostic spirometry (bronchodilator reversibility) in a top-decile adult-onset-asthma PRS adult', None, 0.0, 0.0, ('PMID 37663543',), None),
    "ra_prs": PolygenicExpected("ra_prs", ('rheumatoid',), 'tested: RF/anti-CCP testing and early rheumatology referral at a lower symptom threshold for a top-decile RA PRS adult', None, 0.0, 0.0, (), None),
    "bmi_obesity_prs": PolygenicExpected("bmi_obesity_prs", ('bmi', 'obesity'), 'refer an overweight (BMI 25-29.9) top-decile BMI-PRS adult to a counselor-led intensive lifestyle program (USPSTF refers only BMI>=30)', None, 189.0, 189.0, ('PMID 31773873',), None),
    "biomarker_lipids": PolygenicExpected("biomarker_lipids", ('lipid',), 'measure Lp(a) and lipids now; statin if a risk enhancer is found in the borderline five-to-under-seven-and-a-half-percent band', None, 346.0, 346.0, ('PMID 26172894',), 'statin'),
    "biomarker_glucose": PolygenicExpected("biomarker_glucose", ('glucose',), 'none beyond ADA universal glycemic screening every <=3 years from 35 (already applies at 40 and 55)', None, 0.0, 0.0, ('PMID 20356621',), 't2d'),
    "biomarker_crp": PolygenicExpected("biomarker_crp", ('inflammat', 'crp'), 'measure hsCRP in a borderline-risk adult with high genetically predicted CRP', None, -1.0, -1.0, ('PMID 40827400',), None),
    "biomarker_kidney": PolygenicExpected("biomarker_kidney", ('kidney',), 'measure UACR/eGFR: identical to ckd_prs (COUNT ONCE)', None, 0.0, 4238.0, ('PMID 37216661',), 'ckd'),
    "biomarker_liver": PolygenicExpected("biomarker_liver", ('liver',), 'measure liver panel/FIB-4 now for a person with high genetically predicted liver fat or ALT', None, -15.0, -15.0, ('PMID 40827400',), None),
    "biomarker_hematology": PolygenicExpected("biomarker_hematology", ('hematolog', 'hematolog'), 'measure CBC now', None, -15.0, -15.0, ('PMID 40827400',), None),
    "biomarker_body_composition": PolygenicExpected("biomarker_body_composition", ('body composition',), 'none: BMI/waist are measured at routine visits at zero marginal cost; downstream priced in bmi_obesity_prs', None, 0.0, 0.0, (), None),
}
_POLYGENIC_CATEGORIES = ("polygenic", "pgs", "phewas", "biomarker")


#: the percentile at which a polygenic score is "top decile", the trigger of every polygenic decision priced below
TOP_DECILE_PERCENTILE = 90.0

#: THE AGES THE POLYGENIC VALUES ARE FOR (final correction, 2026-10-23, independent review). Each panel is valued at 40 and at 55
#: (`value_age40`, `value_age55`) and the nearer is used. A person more than this many years from both is outside what the evidence
#: addresses, so the decision is not priced (the finding stays visible) rather than described as "valued for age 85".
PRS_REFERENCE_AGES = (40.0, 55.0)
PRS_AGE_TOLERANCE = 10.0


def polygenic_rows(fwe_rows, *, sex, age, cad_priced: bool, skipped: list | None = None) -> tuple[list, list]:
    """(decision rows, labels matched) for the polygenic findings present. A top-decile finding left unpriced because its age is outside what
    the values address is recorded in `skipped` (label and reason) when the caller passes a list: it appears in the payload's exclusions."""
    sx = str(sex or "").strip().lower()
    out, matched, used = [], [], set()
    for r in fwe_rows or ():
        cat = " ".join(str(r.get(k) or "") for k in ("kind", "category",
                                                     "source_category")).lower()
        if r.get("kind") != "prs" and not any(c in cat for c in _POLYGENIC_CATEGORIES):
            continue
        if str(r.get("condition") or "") in PRS_DECISIONS:
            continue
        text = " ".join(str(r.get(k) or "") for k in ("condition", "finding",
                                                      "category")).lower()
        pe = next((p for p in POLYGENIC_EXPECTED.values()
                   if any(w in text for w in p.keywords)), None)
        if pe is None:
            continue
        matched.append(str(r.get("finding") or ""))
        slot = pe.shared or pe.key
        if slot in used or (slot == "statin" and cad_priced):
            continue
        # round 6 (S2): a sex-specific panel is valued only for that sex;
        # with sex unresolved it is not valued (the person cannot realize
        # both the breast and the prostate decision)
        if pe.sex and not sx.startswith(pe.sex[0]):
            continue
        # THE STATED TRIGGER, ENFORCED (final audit C1): every polygenic decision here is valued "when a top-decile score lifts" the
        # person into it. A score below the 90th percentile, or one carrying no numeric percentile, does not meet that trigger, so
        # the decision is not priced (the finding stays visible, and its curated figures show under the hypothetical tier)
        _pct = r.get("prs_percentile")
        if not isinstance(_pct, (int, float)) or isinstance(_pct, bool) or float(_pct) < TOP_DECILE_PERCENTILE:
            continue
        if age is not None and min(abs(float(age) - a) for a in PRS_REFERENCE_AGES) > PRS_AGE_TOLERANCE:
            if skipped is not None:
                skipped.append({"label": str(r.get("finding") or ""),
                                "reason": (f"the polygenic values are for ages {PRS_REFERENCE_AGES[0]:g} and {PRS_REFERENCE_AGES[1]:g}; an age of "
                                           f"{float(age):g} is more than {PRS_AGE_TOLERANCE:g} years from both, so this top-decile score is not "
                                           "priced (the finding stays visible)")})
            continue
        used.add(slot)
        v = (min(pe.value_age40, pe.value_age55) if age is None
             else pe.value_age40 if float(age) < 47.5 else pe.value_age55)
        inputs = [_cited("expected value today, top decile, 10 years",
                         v, "; ".join(pe.sources) or "research/polygenic_expected.md",
                         tier=TIER_DERIVED, unit="usd"),
                  _assumed("the score changes this decision", 1.0,
                           "no trial shows it yet: expected once validated",
                           gap=GAP_DECISION)] + _stated_age(age)
        if pe.sex and not sx.startswith(pe.sex[0]):
            inputs.append(_assumed(f"sex taken as {pe.sex}", 1.0,
                                   "this input does not resolve sex"))
        out.append({"decision": f"prs_{pe.key}", "label": pe.decision,
                    "decision_key": ("statin_initiation" if pe.shared == "statin"
                                     else "breast_screening"
                                     if pe.key == "breast_prs"
                                     else pe.shared or pe.key),
                    "priority": 3,
                    "genes": [], "basis": basis_of(inputs), "exposure": None,
                    "nmb": round(v, 2), "value_if_exposed": None,
                    "if_exposed_basis": None, "sources": list(pe.sources),
                    "note": ("valued at the lower of ages 40 and 55 (no observed "
                             "age)" if age is None else
                             f"valued with the reference value for age {40 if float(age) < 47.5 else 55} (the nearer of the two ages the "
                             f"evidence addresses, 40 and 55) for a stated age of {age:g}"),
                    "inputs": [i.as_dict() for i in inputs]})
    return out, matched


#: Gene -> the decisions its findings change. Keyed on gene; the finding's
#: own phenotype decides whether it is actionable upstream.
GENE_DECISIONS: dict[str, tuple[str, ...]] = {
    "CYP2D6": ("opioid_analgesia", "antidepressant_selection",
               "antidepressant_long_horizon"),
    "CYP2C19": ("antidepressant_selection", "antidepressant_long_horizon",
                "clopidogrel", "clopidogrel_stroke"),
    "CYP3A5": ("tacrolimus",),
    "OPRM1": ("naltrexone",),
    "NAT2": ("isoniazid",),
    "CYP2C9": ("warfarin",), "VKORC1": ("warfarin",), "CYP4F2": ("warfarin",),
    "SLCO1B1": ("statin_slco1b1",),
    "TPMT": ("thiopurine",), "NUDT15": ("thiopurine",),
    "UGT1A1": ("irinotecan",),
    "HLA-B*57:01": ("abacavir",), "HLA-B*58:01": ("allopurinol",),
    "DPYD": ("dpyd", "dpyd_breast"), "HLA-B*15:02": ("carbamazepine_b1502",),
    "RYR1": ("ryr1_anesthesia",), "CACNA1S": ("ryr1_anesthesia",),
}

#: Wellness-trait findings carry no gene (UNKEYED_WELLNESS_ROWS), so they are
#: matched on their pathway id plus a trait keyword. Both have a measured
#: null in a randomized outcome trial.
WELLNESS_NULLS: dict[str, tuple[str, str, tuple[str, ...]]] = {
    "b12": ("wellness_trait:nutrition",
            "B12 supplementation RCT in older adults: no evidence of an effect "
            "on neurologic function", ("PMID 26135351",)),
    "vitamin d": ("wellness_trait:nutrition",
                  "VITAL: vitamin D3 did not lower fractures (HR 0.98, "
                  "0.89-1.08)", ("PMID 35939577",)),
}

#: WHO EACH NULL TRIAL ENROLLED (2026-09-27). A measured null is evidence
#: about its trial's population; below the enrollment age it is not the
#: person's decision's evidence, and the finding goes to the no-change table
#: under the guideline that covers that age. `min_age` by sex; an unresolved
#: sex takes the lower. `ages` is the stated or observed age used.
WELLNESS_TRIAL: dict[str, dict] = {
    "vitamin d": {
        "min_age": {"male": 50.0, "female": 55.0},
        "trial": ("VITAL enrolled men 50 and older and women 55 and older "
                  "(LeBoff 2022, PMID 35939577)"),
        "guideline": ("Endocrine Society 2024 (Demay, PMID 38828931): for adults "
                      "younger than 50 it suggests against empiric vitamin D "
                      "beyond the dietary reference intake and against routine "
                      "25(OH)D testing"),
        "sources": ("PMID 38828931", "PMID 35939577")},
    "b12": {
        "min_age": {"male": 75.0, "female": 75.0},
        "trial": ("the only trial of this decision enrolled adults 75 and older "
                  "(Dangour 2015, PMID 26135351)"),
        "guideline": ("no guideline cited here recommends B12 testing or "
                      "supplementation for an asymptomatic adult on the basis "
                      "of a genotype"),
        "sources": ("PMID 26135351",)},
}


def wellness_outside_trial(key: str, age, sex) -> bool:
    spec = WELLNESS_TRIAL.get(key)
    if not spec or age is None:
        return False
    sx = str(sex or "").strip().lower()
    lo = spec["min_age"].get("male" if sx.startswith("m") else
                             "female" if sx.startswith("f") else "",
                             min(spec["min_age"].values()))
    return float(age) < lo


#: The drug a curated drug-response row is about -> the decision that prices
#: it. A row for a drug NOT listed here keeps its own curated pricing (e.g.
#: CYP2C19/clopidogrel), even when its gene also changes a listed decision.
DRUG_DECISION: dict[str, str] = {
    "codeine": "opioid_analgesia", "tramadol": "opioid_analgesia",
    "tacrolimus": "tacrolimus", "isoniazid": "isoniazid",
    "naltrexone": "naltrexone",
    # the model that prices the antidepressant strategy (the 20-year model is
    # selected over PREPARE on evidence; review 2026-09-28), so a duplicate
    # claim names the decision that actually counts
    "citalopram": "antidepressant_long_horizon",
    "escitalopram": "antidepressant_long_horizon",
    "sertraline": "antidepressant_long_horizon",
    "amitriptyline": "antidepressant_long_horizon",
    "antidepressants": "antidepressant_long_horizon",
    "clopidogrel": "clopidogrel", "warfarin": "warfarin",
    "simvastatin": "statin_slco1b1", "atorvastatin": "statin_slco1b1",
    "rosuvastatin": "statin_slco1b1", "statins": "statin_slco1b1",
    "azathioprine": "thiopurine", "mercaptopurine": "thiopurine",
    "thiopurines": "thiopurine", "irinotecan": "irinotecan",
    "abacavir": "abacavir", "allopurinol": "allopurinol",
    "fluorouracil": "dpyd", "capecitabine": "dpyd",
    "carbamazepine": "carbamazepine_b1502",
}

#: Findings a guideline says should not change care on their own. Priced at
#: zero incremental cost and QALYs -- a sourced price, not a refusal.
NO_CHANGE_IN_CARE: dict[str, tuple[str, tuple[str, ...]]] = {
    "COMT": ("no CPIC guideline doses citalopram or escitalopram by COMT "
             "genotype: the CPIC antidepressant guideline's genes are CYP2D6, "
             "CYP2C19, CYP2B6, SLC6A4 and HTR2A, and COMT is not among them; a "
             "multi-gene panel's benefit belongs to the panel's guideline genes",
             ("PMID 37032427",)),
    "GBA": ("no intervention with a measured disease-modifying effect for a "
            "Parkinson's susceptibility carrier; communicating genetic risk "
            "does not change physical activity (SMD -0.03)",
            ("PMID 26979548",)),
    "GBA1": ("no intervention with a measured disease-modifying effect for a "
             "Parkinson's susceptibility carrier; communicating genetic risk "
             "does not change physical activity (SMD -0.03)",
             ("PMID 26979548",)),
    "LRRK2": ("no intervention with a measured disease-modifying effect for a "
              "Parkinson's carrier; communicating genetic risk does not change "
              "physical activity (SMD -0.03)", ("PMID 26979548",)),
    "TREM2": ("ACMG/NSGC 2011: susceptibility testing is not clinically "
              "recommended due to limited clinical utility and poor predictive "
              "value", ("PMID 21577118",)),
    "BIN1": ("ACMG/NSGC 2011: susceptibility testing is not clinically "
             "recommended due to limited clinical utility and poor predictive "
             "value", ("PMID 21577118",)),
    "CHEK2": ("ACMG 2023: p.(Ile157Thr) penetrance is low and in isolation "
              "not at a level of clinical actionability above population "
              "screening", ("PMID 37490054",)),
    "PTPN22": ("no guideline ties an action to a single R620W allele in an "
               "asymptomatic adult; USPSTF rates thyroid screening "
               "insufficient evidence", ("PMID 25798805",)),

}

# ── research/associations.md, verified 2026-09-24 (every PMID checked
# against its PubMed title). Each finding resolved to a guideline no-change
# or a measured null in the decision it could trigger.
_CELIAC = ("USPSTF 2017: insufficient evidence to screen asymptomatic people "
           "for celiac disease (I statement); ACG 2023 recommends against "
           "mass screening, HLA typing being used to rule celiac out",
           ("PMID 28350936", "PMID 36602836"))
_APOE = ("ACMG/NSGC 2011, reaffirmed: APOE testing for Alzheimer's risk is not "
         "clinically recommended; the FINGER trial found no APOE effect "
         "modification, and communicating genetic risk does not change "
         "behavior. Anti-amyloid labels require their own APOE test",
         ("PMID 21577118", "PMID 29356827", "PMID 26979548"))
_PSYCH = ("ISPG 2019: common psychiatric risk variants are individually of no "
          "clinical significance and should not be tested for",
          ("https://ispg.net/genetic-testing-statement/",))
_MTHFR = ("ACMG 2013, reaffirmed 2020: MTHFR polymorphism testing is not "
          "indicated; lowering homocysteine with B vitamins had no vascular "
          "benefit", ("PMID 23288205", "PMID 32533132", "PMID 20937919"))
_CHRNA5 = ("USPSTF recommends cessation pharmacotherapy for every adult who "
           "smokes, whatever the genotype, and no guideline changes cessation care "
           "by CHRNA5 genotype; a genotype-stratified RCT (Chen 2020) found no "
           "CHRNA5-by-treatment interaction in European-ancestry smokers but a "
           "significant one in African American smokers", ("PMID 33464343", "PMID 32602170"))
_TESTIS = ("USPSTF: do not screen asymptomatic men for testicular cancer "
           "(grade D)", ("PMID 21464350",))
_STONES = ("AUA guidance covers people who have formed stones; a randomized "
           "hydration program did not prevent stones even in them",
           ("PMID 24857648", "PMID 41864748"))
_SPORT = ("Consensus statements: genetic tests have no role in training or "
          "talent identification", ("PMID 26582191", "PMID 27899345"))
_OMEGA3 = ("VITAL: marine n-3 fatty acids did not prevent cardiovascular "
           "disease or cancer", ("PMID 30415637",))
_NUTRI = ("Food4Me and DIETFITS: genotype-based diet advice changed neither "
          "behavior nor weight loss", ("PMID 27524815", "PMID 29466592"))
for _genes_, _entry in (
        (("HLA-DQA1", "HLA-DQB1"), _CELIAC), (("APOE",), _APOE),
        (("DRD2", "ANKK1", "BDNF", "FAAH", "CNR1", "FKBP5", "CRHR1"), _PSYCH),
        (("MTHFR",), _MTHFR), (("CHRNA5",), _CHRNA5),
        (("KITLG", "SPRY4"), _TESTIS), (("CLDN14", "CASR", "SLC34A1"), _STONES),
        (("ACTN3", "ACE"), _SPORT), (("FADS1", "FADS2"), _OMEGA3),
        (("FTO", "TCF7L2", "PPARG", "ADRB2", "FABP2"), _NUTRI)):
    for _g in _genes_:
        NO_CHANGE_IN_CARE.setdefault(_g, _entry)


def resolve_gene_route(gene: str, drug: str | None = None) -> tuple[str, str] | None:
    """Where the modeled total already decides a gene (2026-09-26): (method
    state, reason) for a row another surface would otherwise call
    hypothetical. None when no decision or guideline covers the gene."""
    g = str(gene or "").strip().upper()
    if g in NO_CHANGE_IN_CARE:
        return ("ZERO_DECISION_DELTA", "Valued at zero: the genotype does not "
                "change care. " + NO_CHANGE_IN_CARE[g][0])
    decs = GENE_DECISIONS.get(g)
    if not decs:
        return None
    dname = str(drug or "").strip().lower()
    key = DRUG_DECISION.get(dname) or next(
        (v for k, v in DRUG_DECISION.items() if dname and k in dname), None)
    if dname and key is None:
        return None          # a named drug no registered decision values
    if key is not None and key not in decs:
        return None
    ds = [DECISIONS[k] for k in ((key,) if key else decs) if k in DECISIONS]
    if ds and all(d.basis == BASIS_MEASURED_NULL for d in ds):
        return ("DEMONSTRATED_NULL", "valued at zero: a trial measured the "
                "effect and found none (" + "; ".join(d.label for d in ds) + ")")
    return ("COUNTED_ELSEWHERE", "priced in the modeled total by the clinical "
            "decision it changes (" + "; ".join(d.label for d in ds) + ")")


def guideline_no_change(row: dict) -> str:
    """The guideline no-change reason for a row's gene, or "".

    ONE TABLE FOR EVERY SURFACE (audit round 9, P6): the modeled total valued
    DRD2, BDNF, APOE and the other genes below at $0 under their guideline,
    while the per-finding table, the pooled reference case and page one gave
    the same finding a second, positive price from a curated entry. The
    per-finding producer now refuses by this function, so every surface
    reads the one valuation. The source-scoped conditions (CHEK2 I157T only;
    GBA not a Gaucher homozygote) apply here too."""
    for g in sorted(_genes(row)):
        if g not in NO_CHANGE_IN_CARE:
            continue
        if g in _NO_CHANGE_ONLY_IF and not _NO_CHANGE_ONLY_IF[g](row):
            continue
        why, srcs = NO_CHANGE_IN_CARE[g]
        return (f"No change in care (guideline): {why} "
                f"({'; '.join(srcs)}).")
    return ""


def _genes(row: dict) -> frozenset[str]:
    return frozenset(g.strip().upper()
                     for g in str(row.get("gene") or "").replace(",", "/")
                     .split("/") if g.strip())


def _reviewed_anchor(row: dict) -> ReviewedAnchor | None:
    cond = str(row.get("condition") or row.get("label") or "").lower()
    for gene in _genes(row):
        for (g, kw), anchor in REVIEWED_ANCHORS.items():
            if g == gene and kw in cond:
                return anchor
    return None


EXCL_BY_DECISION = "priced by the clinical decision it changes"
EXCL_NO_CHANGE_ROW = "valued at no change in care (guideline), in the table below"
#: Genes whose carrier value competes with their drug decision (audit M9).
_CARRIER_COMPETES = frozenset({"RYR1", "CACNA1S"})

# ── carriers of a high-penetrance variant, verified 2026-09-24 ──────────
# research/monogenic.md, checked against the PMC full texts (PMC7596578,
# PMC9926472, PMC9673900). Each value is restated PER CARRIER from a US
# population-screening model: the incremental QALYs and cost per person
# screened, test ($200 in all three models) removed because it is sunk here,
# divided by the model's carrier prevalence. Valid because non-carriers'
# care is identical in both arms. A lifetime present value at the age the
# carrier is identified, so it is neither exposure-weighted nor discounted
# again. The engine's gene anchors cited Manchanda 2015 for BRCA values that
# paper does not report; these replace them.

#: The fields a person-perspective row (pediatric registry, 2026-10-05) carries
#: beside its value: the insurer's cost, not charged, and the row's NMB at full
#: cost. Every list a row can move to (conditional, alternative) keeps them, so no
#: surface renders the person's value without the cost it leaves out (F1, 2026-10-09).
PAYER_KEYS = ("perspective", "payer_cost", "payer_cost_note", "nmb_full_cost", "citations",
              "headline_refused")

#: NEVER A HEADLINE (project, 2026-10-09): the gene-therapy rows whose value to the person is
#: positive only because the insurer's cost is not netted (full-cost NMB negative). Shown on
#: every surface with that cost beside them, and kept in the research value (his decision the
#: same day); never the figure a page leads with.
NOT_HEADLINED = {
    "carrier_ped_ped069": "RPE65 gene therapy (voretigene neparvovec)",
    "carrier_ped_ped093": "AADC gene therapy (eladocagene exuparvovec)",
    # added in the final audit (R2 F2): the same rule applies. The row's action is pre-symptomatic gene therapy at the
    # $4.25M therapy price, a positive person value of $711,810 against a full-cost NMB of -$1.4M to -$1.7M, and it is the
    # registry's largest person value, so without this it could lead a page.
    "carrier_ped_ped074": "MLD gene therapy (atidarsagene autotemcel)",
}
NOT_HEADLINED_REASON = ("never headlined (owner, 2026-10-09): a gene-therapy value to the person "
                        "that nets no insurer's cost, negative at full cost")

@dataclass(frozen=True)
class CarrierValue:
    key: str
    label: str
    genes: frozenset
    #: "female" when the source models women only; None for both sexes.
    sex: str | None
    #: (age at identification, QALYs per person screened, cost per person
    #: screened including the test). QALYs are backed out of the printed
    #: incremental cost and ICER where the printed QALY is rounded.
    rows: tuple[tuple[float, float, float], ...]
    prevalence: float
    test_cost: float
    source: str
    cost_year: int
    #: The printed figures each row is computed from, for the provenance.
    printed: tuple[str, ...] = ()
    note: str = ""
    #: Cascade testing of relatives, per person screened: (age, QALYs, cost).
    #: Their gain, shown beside the person's value and never added to it.
    cascade: tuple[tuple[float, float, float], ...] = ()
    decision_key: str = ""
    #: Clinical states the value applies to (empty: any state).
    states: frozenset = frozenset()
    #: Upper-case tokens that disqualify a row: a compound heterozygote is
    #: not the homozygote the source models.
    exclude_tokens: tuple = ()
    #: Rows hold QALYs and cost PER CARRIER IDENTIFIED (a replication of the
    #: source model), not per person screened: no division by prevalence.
    per_identified: bool = False
    #: Also claim a row its producer left inert only because it waits for a
    #: state-specific pathway -- this value is that pathway.
    claims_pending: bool = False
    #: Why the value is EXPECTED / MODELED at every age, if it is, and the
    #: name that caveat carries in the report.
    modelled_reason: str = ""
    modelled_name: str = "treatment arm"
    #: Ages the source itself reports; other rows are model extensions.
    source_ages: frozenset = frozenset()
    #: Exclusion reason for the sex the source gives no usable value for.
    other_sex_reason: str = ""
    #: Further cited inputs shown with the value.
    extra_inputs: tuple = ()
    #: False: the value is ADDED beside the finding's disease row, which
    #: stays priced (a gynecological decision beside a colorectal pool);
    #: True: the value replaces that row.
    routes: bool = True
    #: Oldest age at identification the value applies to (the source's
    #: optimal strategy acts by then); older: no value.
    max_age: float | None = None
    #: Why there is no value above max_age, as the source says (default:
    #: EXCL_NO_VALUE_AT_AGE)
    no_value_at_age_reason: str = ""
    #: (share, citation, ref) of carriers who take up the source's strategy,
    #: for a source that values the strategy as if every carrier followed it.
    uptake: tuple | None = None
    #: Rows read off a published figure rather than printed: modeled.
    digitized_ages: frozenset = frozenset()
    #: The row must name the condition (e.g. "LONG QT"): a gene shared by
    #: several conditions (SCN5A: Brugada) is not this value's.
    require_tokens: tuple = ()
    #: The value is for a gain-of-function allele (ABCC8/KCNJ11 neonatal
    #: diabetes): a truncating allele (ClinVar's consequence, or a frameshift
    #: by the finding's own alleles) cannot activate the channel and does not
    #: fire it, whatever ClinVar's condition list names.
    activating_only: bool = False
    #: The value is for a LOSS-OF-FUNCTION allele (a haploinsufficiency
    #: mechanism: COL2A1 Stickler type 1): only an allele with POSITIVE evidence
    #: of truncation (`_lof_evidence`) fires it. ClinVar joins every submitter's
    #: trait, so a glycine-substitution record that names "Stickler syndrome
    #: type 1; SEDC" cannot be told from a stop-gained one by name; the
    #: consequence can. NOT the plain complement of `activating_only`: that flag
    #: refuses on `_loss_of_function`, whose length rule also catches intronic
    #: and UTR indels (harmless for a row that refuses them, but under lof_only
    #: it would ADMIT them and credit the value to a c.609+4del). Each flag errs
    #: toward no value for its own row: a non-empty ClinVar MC decides, and the
    #: length rule applies only when the MC is empty. A table distilled without
    #: the mc column therefore admits only indels (a nonsense or splice SNV is
    #: missed).
    lof_only: bool = False
    #: The value is for a recessive genotype whose EVERY allele is null (project decision 2026-10-12, MLD: two null ARSA alleles predict the
    #: late-infantile form, PMID 20571983, the only genotype the screen can read as early-onset). Each allele the row carries must show
    #: positive evidence of truncation (`_lof_evidence`), and a row that is not homozygous must carry at least two alleles, so a
    #: null/residual-activity genotype (juvenile or adult onset) and a compound heterozygote with an unlisted second allele do not fire it.
    null_genotype_only: bool = False
    #: ALLELE GATES (2026-10-13), normalized "chrom-pos-ref-alt" keys from the engine's ClinVar table. `allele_exclude`: alleles that are not
    #: the branch (a late-onset, non-classic, risk or varying-consequence allele): a dominant row ignores such an allele, and a recessive row
    #: refuses any genotype that carries one (classic/non-classic is non-classic). `allele_include`: an allowlist (MEN2: RET codons 634, 883,
    #: 918): the row fires only on a listed allele and refuses a finding with no position.
    allele_exclude: frozenset = frozenset()
    allele_include: frozenset = frozenset()
    #: Diseases (coi_key) this value owns: a present row of ANY gene for one
    #: of them is routed out, so no pool prices the same outcome twice.
    diseases: frozenset = frozenset()
    #: The context the source's carriers are in, when it is NOT an
    #: incidentally identified carrier's (release gate 2026-09-26): the value
    #: is shown in the conditional ledger for that context and enters neither
    #: total. Empty: the value applies to the person identified.
    conditional_context: str = ""
    #: The same model under the highest defensible alternative inputs, per
    #: row age: shown in the scenario envelope only, never in a total.
    scenario_rows: tuple = ()
    scenario_assumption: str = ""
    #: Why the scenario above is NOT a defensible alternative (final correction, 2026-10-23, audit F5): a scenario whose defining input the
    #: engine itself calls biased, or whose comparator is not the decision's, is shown as a scenario but never enters the "highest
    #: defensible scenario" uplift. Empty: the scenario is a defensible alternative.
    scenario_not_defensible: str = ""
    #: An engine-built per-carrier model of a returned secondary finding is
    #: charged the post-test counseling and variant review once (Bennette
    #: 2015 Table 1), as every Bennette row is; a source value that already
    #: includes it, or a row priced beside one that charges it, is not.
    charges_disclosure: bool = False
    #: A decision that exists for one sex only (prostate screening): the
    #: other sex's finding is not "unpriced" because this value is not theirs.
    sex_only_decision: bool = False
    #: The strategy this value implements, when the decision has several
    #: (default: the decision itself). Alternatives are selected by NMB.
    strategy: str = ""
    #: WHERE THE MODEL'S PENETRANCE COMES FROM, cited (release review round 2,
    #: 2026-09-28): "genotype-first", "family-based, ascertainment-corrected",
    #: "family-based, not corrected", or "" when the source does not say. The
    #: model ranking reads this field, never a caveat's wording.
    penetrance_basis: str = ""
    penetrance_ref: str = ""
    #: (age, undiscounted life-years gained per carrier identified), where
    #: the model states them.
    ly_rows: tuple = ()
    #: Why a MODEL's per-identified value may rise with the age at
    #: identification (a protocol that starts at a fixed age is discounted
    #: from further away; a hazard that rises with age). Empty: it may not.
    rises_with_age: str = ""
    #: Youngest age the value applies to. None: the adult default
    #: (PEDIATRIC_MAX_AGE), because every adult source models a person
    #: identified as an adult; a value built for children states its own.
    min_age: float | None = None
    #: The finding is on the X chromosome, so the person's hemizygous or
    #: heterozygous state (the clinical-variants `xl_state`) decides whether
    #: this value is theirs. Candidates are built from the ClinVar X-linked
    #: bucket for the genes of such a value.
    xlinked: bool = False
    #: The value is for a person at a stated stage of life, so an unobserved
    #: age is refused rather than valued at the oldest age the model runs.
    requires_age: bool = False
    #: The value is built by this engine from published components, not
    #: printed by a source: its cost is DERIVED, never "published".
    engine_built: bool = False
    #: Drug-name fragments that, stated at intake as CURRENT medication, mean
    #: the decision this value prices has already been taken (an earlier start
    #: is not available): the row is refused rather than valued.
    excluded_if_current: tuple = ()
    #: Measured values that settle the decision this value prices, as (lab key, threshold at or above which it is settled, reason): stated at
    #: intake, they mean the decision does not wait on the genotype, so the row is refused rather than valued (final correction, 2026-10-23).
    excluded_if_labs: tuple = ()
    #: PEDIATRIC REGISTRY (2026-10-05): the value is the CONSUMER's, with insurance
    #: coverage assumed; the payer's cost per carrier is reported beside it and is
    #: not charged. (id, label, url) of every source the value rests on.
    payer_cost: float | None = None
    perspective: str = ""
    citations: tuple = ()
    #: A DOSAGE GATE (SMA, 2026-10-13): (gene, copies). The value's branch is a visible allele in trans with a deletion short reads cannot
    #: see; a copy-number call read for the gene (core.smn_calls) prices it in the totals at exactly `copies`, refuses it at any other
    #: count, and leaves it conditional (conditional_context) when no call was read.
    copy_number_gate: tuple = ()
    #: PEDIATRIC AGE RULE (final audit R2 F1): the row's entry in data/pediatric_registry/age_rules.json, or None. The registry value is per carrier
    #: identified at birth; the rule says to what age it stands and what a child past it is told.
    age_rule: dict | None = None
    #: The rows are this engine's own model run at each age (the Lynch lifetime model), so the value at the person's age is RECOMPUTED
    #: for them, not read from a source or carried from another age; and `trace_fn(age, wtp, factor, disclosure)` returns the
    #: model's year-by-year course for the chart of acting against not acting, reconciling to the row's own value.
    recomputed_at_age: bool = False
    trace_fn: object = None
    #: HELD (decision D-006): a registry model the research standard keeps out of the engine, with the reason. Such a value is built
    #: only into HELD_VALUES and shown beside its reason by `held_rows`; it is never a decision row, a term of a total or a headline.
    held_reason: str = ""

    def at(self, age: float | None):
        """The row for an observed age: the youngest row at or above it. The
        value falls with age at identification, so a row at or above the
        person's age understates rather than overstates. None with no
        observed age, or above the oldest age the source reports."""
        if age is None:
            return None
        rows = sorted(self.rows)
        if float(age) > rows[-1][0]:
            return None
        # audit round 3: the NEAREST row within this source (ties: the older)
        return min(rows, key=lambda r: (abs(r[0] - float(age)), -r[0]))

    def interp(self, age: float | None):
        """(row, touches_digitized) for an observed age (audit round 4): the
        source's printed rows interpolated linearly in QALY and cost between
        the two that bracket the age -- a derivation from printed numbers,
        never the younger row stretched over an older person. Below the first
        row: the first row (the value falls with age, so this understates).
        Above the last: None."""
        if age is None:
            return None, False
        a = float(age)
        rows = sorted(self.rows)
        if a > rows[-1][0]:
            return None, False
        if a <= rows[0][0]:
            return rows[0], rows[0][0] in self.digitized_ages
        for lo, hi in zip(rows, rows[1:], strict=False):
            if lo[0] <= a <= hi[0]:
                if a == lo[0]:
                    return lo, lo[0] in self.digitized_ages
                if a == hi[0]:
                    return hi, hi[0] in self.digitized_ages
                w = (a - lo[0]) / (hi[0] - lo[0])
                row = (a, lo[1] + w * (hi[1] - lo[1]), lo[2] + w * (hi[2] - lo[2]))
                return row, (lo[0] in self.digitized_ages
                             or hi[0] in self.digitized_ages)
        return rows[-1], rows[-1][0] in self.digitized_ages


#: SEX CONTEXT STATES (2026-09-26). Sex is resolved once, upstream, in the
#: order verified public metadata > validated genomic inference > unresolved,
#: and the state travels with its provenance. An unresolved sex is NEVER
#: read as "no value": every sex-dependent pathway is priced on both
#: branches and the range is published.
SEX_KNOWN_FEMALE = "SEX_KNOWN_FEMALE"
SEX_KNOWN_MALE = "SEX_KNOWN_MALE"
SEX_UNRESOLVED = "SEX_UNRESOLVED"


def sex_state(sex) -> str:
    s = str(sex or "").strip().lower()
    return (SEX_KNOWN_FEMALE if s.startswith("f") else
            SEX_KNOWN_MALE if s.startswith("m") else SEX_UNRESOLVED)


#: A man with a BRCA1/BRCA2 finding: actionable, with no male economic model
#: in this repository -- recorded as that, never as "no value".
EXCL_HBOC_RANGE = ("Outside the economic model's range, not clinically "
                   "irrelevant: the source values identification at 30 and "
                   "45, and a value for an older woman would carry the "
                   "45-year-old's lifetime horizon to a shorter one. The "
                   "finding remains actionable (risk-reducing surgery and "
                   "surveillance per NCCN); no value is computed here.")
EXCL_MALE_BRCA = ("BRCA1/2 in a man, breast pathway: actionable (NCCN: breast "
                  "self-exam and annual clinical breast exam from 35), but no "
                  "economic evaluation of male breast surveillance exists "
                  "(searched 2026-09-26). Prostate screening is priced "
                  "separately, from the UK NSC's commissioned model; the "
                  "relatives' value is not part of this row: where the source "
                  "covers the age, it is a separate row valued for the "
                  "relatives (cascade testing of female relatives), never the "
                  "person's")


CARRIER_VALUES: tuple[CarrierValue, ...] = (
    CarrierValue(
        key="carrier_hboc", diseases=frozenset({"BreastOvarian"}), claims_pending=True, label="BRCA1/BRCA2 carrier identified: risk-reducing "
        "surgery and surveillance", genes=frozenset({"BRCA1", "BRCA2"}),
        sex="female",
        other_sex_reason=EXCL_MALE_BRCA,
        rows=((30.0, 240.0 / 92_600.0, 240.0), (45.0, 250.0 / 354_500.0, 250.0)),
        prevalence=0.00495, test_cost=200.0, source="PMID 33119106",
        cost_year=2019,
        printed=("Table 2 without cascade testing: $240 and $250 per woman "
                 "screened at 30 and 45; text: ICER without cascade $92,600 "
                 "(30) and $354,500 (45); Table 1: HBOC prevalence 0.495%; "
                 "test $200"),
        note=("Guzauskas 2020 (US, lifetime, 2019 USD), without cascade "
              "testing. The HBOC gene mix averages BRCA1 with lower-risk genes"),
        # the source's figures, as quoted for the men's cascade (econ/brca_men
        # CASCADE_ROWS): 25 and 27 QALYs and $0.9M and $1.0M per 100,000
        # without cascade at 30 and 45 (they were rounded to 30; review 2026-09-28)
        cascade=((30.0, 25.0 / 100_000, 9.0), (45.0, 27.0 / 100_000, 10.0)),
        decision_key="breast_screening",
        # 2026-10-01: the source prints identification at 30 and 45 only. Above
        # 45 the 45 row was carried unchanged to women of 51-80 (research-
        # labeled, but a value for a different remaining horizon). The finding
        # is kept; the value is outside the model's range (the FH precedent,
        # closure pass 2026-09-28). NOT "clinically irrelevant".
        max_age=45.0,
        no_value_at_age_reason=EXCL_HBOC_RANGE),
    CarrierValue(
        key="carrier_fh", claims_pending=True, label="Familial hypercholesterolemia variant identified: "
        "statin treatment", genes=frozenset({"LDLR", "APOB", "PCSK9"}),
        sex=None,
        rows=((20.0, 111.0 / 100_000.0, 181_000.0 * 111.0 / 100_000.0),
              (35.0, 84.0 / 100_000.0, 234_000.0 * 84.0 / 100_000.0)),
        # THE AGE-45/60/75 ROWS ARE REMOVED (closure pass, 2026-09-28): their
        # QALY gain was back-calculated as the assumed $200 cost divided by an
        # ICER read from Figure 3, not an independently sourced health effect,
        # and the figure-reading record is not in this repository. Above 35 the
        # source prints no value, so the finding is kept and its NMB is
        # unquantified at that age (no published value at this age). Bennette
        # 2015's post-sequencing FH base case (0 QALY, $0) is not substituted:
        # its comparator assumes every FH carrier is already found by lipid
        # screening, which does not hold for a genome-first finding.
        max_age=35.0,
        no_value_at_age_reason=(
            "no published value at this age: Spencer 2022 prints QALYs and costs at "
            "screening ages 20 and 35 only (value falls with age); an older age's "
            "health gain would have to be back-calculated from an assumed cost and a "
            "figure-read ICER, so the finding is kept and its NMB is not quantified; "
            "Bennette 2015's post-sequencing base case (no incremental QALY and no "
            "incremental cost) assumes every carrier is already found by lipid "
            "screening, which does not hold for a genome-first finding"),
        prevalence=0.004, test_cost=200.0, source="PMID 35961838",
        cost_year=2021,
        printed=("Table 2: 111 and 84 QALYs per 100,000 screened at 20 and "
                 "35, ICERs $181,000 and $234,000 (the $20,000,000 incremental "
                 "cost is rounded, so it is backed out of the ICER); FH "
                 "variant prevalence 0.4%; test $200"),
        note="Spencer 2022 (US, lifetime, 2021 USD); no cascade module",
        # THE DECISION MAY HAVE BEEN TAKEN (final correction, 2026-10-23, independent review): the value prices starting a statin because
        # the finding is returned. A person already taking one has taken it; a person whose measured LDL cholesterol is 190 mg/dL or
        # higher is treated whatever the genotype (the reasoning the CAD score's own gate already applies)
        excluded_if_current=_STATINS,
        excluded_if_labs=(("ldl", 190.0, "LDL cholesterol of 190 mg/dL or higher (stated at intake): a statin is indicated whatever the genotype"),),
        decision_key="statin_initiation"),
    CarrierValue(
        key="carrier_lynch", diseases=frozenset({"Colorectal"}), claims_pending=True,
        penetrance_basis="family-based, ascertainment-corrected",
        penetrance_ref=("colorectal incidence from a logistic model fit to Bonadona 2011's "
                        "family estimates, which used the genotype-restricted likelihood "
                        "accounting for ascertainment bias; validated against the PLSD "
                        "(Guzauskas 2022, Methods)"),
        label="Lynch syndrome carrier identified: colonoscopy "
        "surveillance", genes=frozenset({"MLH1", "MSH2"}),
        sex=None,
        rows=((30.0, 234.0 / 153_200.0, 234.0),),
        prevalence=0.003, test_cost=200.0, source="PMID 35227606",
        cost_year=2021,
        printed=("Table 1: $246 per person screened at 30 with cascade "
                 "testing; scenario without cascade: cost and QALYs per "
                 "100,000 lower by about $1.2 million and 33, ICER $153,200; "
                 "LS prevalence 0.3%; test $200"),
        note=("Guzauskas 2022 (US, lifetime, Feb 2021 USD). The base case "
              "includes relatives' cascade gains; the person's own value uses "
              "the no-cascade scenario (age 30 only). Four genes pooled; "
              "applied to MLH1 and MSH2 only, whose risk is above the average"),
        cascade=((30.0, 33.0 / 100_000.0, 1_200_000.0 / 100_000.0),),
        decision_key="colorectal_surveillance"),
    # HFE C282Y/C282Y, men. ESTIMAND: QALYs per homozygote IDENTIFIED versus
    # today's care, from a replication of the source model (econ/
    # hfe_degraaff2017.py). The rows above divide a screening CEA's
    # per-person figure by prevalence, which is the same estimand when the
    # source tests everyone and a conservative one when it does not; this
    # source's program reaches 40% of homozygotes, so its per-person figure
    # divided by prevalence (0.61 QALY) would average in the 60% it never
    # identifies.
    # THE LEADING HFE ROW (A19, 2026-11-24; review B3, decided by the coordinator on the project's delegation): de Graaff's model with its
    # untreated Category 2 -> 3 move scaled by one factor so that the untreated symptomatic share over 52-81 equals the Melbourne
    # cohort's observed 28.4% (the source's own parameters give 72.4%: ledger entry `hfe_untreated_morbidity_melbourne`, a miss), and
    # valued at the engine's 3% (the source's 5% is a labeled published-source scenario: the row beside it). Carriers found by
    # genotyping a whole cohort (Melbourne) are a genotype-first basis, so the model ranking selects this row to lead and the
    # source's own parameters stay in the selection record beside it. A usual-care diagnosis hazard from the UK is a labeled
    # scenario, never the base.
    CarrierValue(
        key="carrier_hh_male", diseases=frozenset({"IronOverload"}),
        label="HFE C282Y homozygote identified (man): iron studies and venesection, morbidity calibrated to Melbourne, 3%",
        genes=frozenset({"HFE"}), sex="male",
        rows=tuple((float(a), round(_hfe.per_identified_qaly("male", a, discount=_HFE_DISCOUNT, p23_scale=_HFE_K), 3), 0.0)
                   for a in (30, 40, 45, 50, 55, 60, 65)),
        prevalence=_hfe.PREVALENCE, test_cost=0.0,
        source=f"{_hfe.SOURCE}; {_hfe.SCREENING_CEA}; PMID 18199861", cost_year=2015,
        printed=("PMC5691808 Table 2 (untreated Category 1->2 0.071/yr, 2->3 0.0625/yr scaled by the calibration factor, utilities "
                 "0.88/0.85/0.59/0.59, venesection adherence 90.5% falling to 29.3% from year 10); Allen 2008 (PMID 18199861): "
                 "28.4% (95% CI 18.8 to 40.2) of 95 Melbourne male C282Y homozygotes with documented iron-overload disease over "
                 "about 12 years"),
        note=(f"de Graaff 2017's model re-run with the untreated Category 2 -> 3 move scaled by {_HFE_K:.3f} so that the untreated "
              "share in Category 3 or 4 over ages 52-81 equals the Melbourne cohort's 28.4%, discounted at the engine's 3%. The "
              "source's own parameters (72.4% in that state; 5% discounting) are the published-source row beside it. A calibration "
              "to one cohort, not a validation: the morbidity now matches by construction, it costs the model its consistency with "
              "UK Biobank's mortality (untreated excess death 1.04 against an interval of 1.10 to 1.48; a recorded miss), and the treated "
              "arm is still not validated. Costs: a net saving at every venesection cost tried, not claimed (cost term 0)"),
        decision_key="hfe_venesection",
        states=frozenset({"recessive_affected"}),
        exclude_tokens=("H63D", "S65C", "COMPOUND", "HIS63ASP", "SER65CYS",
                        "C.187C>G", "RS1799945", "C.193A>T", "RS1800730"),
        per_identified=True, claims_pending=True,
        modelled_reason=("the treated arm is not validated: the source's time-in-states table fits an untreated cohort, and the "
                         "value rests on the one figure that tests treatment (the screening CEA's 0.00414 QALY per man screened, "
                         "reproduced only if adherence is a fresh probability each year). The untreated morbidity is calibrated "
                         "to one cohort (Melbourne), so it matches that cohort by construction and is not a test of the model, and the calibrated "
                         "model's untreated mortality no longer reaches UK Biobank's interval (ledger: a miss)"),
        source_ages=frozenset(),
        engine_built=True, recomputed_at_age=True,
        rises_with_age=("a model built per homozygote identified, not a source's rows: with the untreated progression slowed to the "
                        "observed pace most of the gain comes late in life, so identified at 30 it is discounted from further away "
                        "and the value peaks near 40 before it falls"),
        penetrance_basis="genotype-first",
        penetrance_ref=("the untreated morbidity is calibrated to the Melbourne Collaborative Cohort Study (Allen 2008, PMID "
                        "18199861), whose homozygotes were found by genotyping the whole cohort, not through disease"),
        other_sex_reason=("the source's female utilities rise from Category 1 "
                          "to 2 (0.71 to 0.77), so it scores treatment as a "
                          "loss; no usable value for women"),
        extra_inputs=(
            _cited("untreated Category 2 -> 3 move, as a multiple of the source's Table 2 value (calibrated so that the untreated "
                   "symptomatic share over 52-81 is the Melbourne cohort's)", round(_HFE_K, 4), "PMID 18199861",
                   "Allen 2008: 28.4% (95% CI 18.8 to 40.2); the source model gives 72.4%", tier=TIER_DERIVED),
            _cited("low end: QALYs per man identified at 30 if venesection dropouts never resume", round(
                       _hfe.per_identified_qaly("male", 30, "dropout", discount=_HFE_DISCOUNT, p23_scale=_HFE_K), 3),
                   _hfe.SOURCE, "replication, dropout mechanics; does not reproduce the screening CEA", tier=TIER_DERIVED),
            _assumed("comparator: usual care diagnoses no one after the source's age 30", 1.0,
                     "in routine care 12.1% of homozygous men are diagnosed, at a mean age of 57, and 56.4% by 80 (PMID 38479735, UK "
                     "Biobank), so for a man identified at 40 or later this overstates the increment; the netted value is the "
                     "scenario beside the row", gap=GAP_MODELLED)),
        # THE USUAL-CARE-NETTED SCENARIO, LABELED (the coordinator's rule: a UK diagnosis hazard standing in for US usual care is a
        # scenario, never the base): every homozygous man usual care would diagnose by 80 is taken to be treated as well as an
        # identified one, an upper bound of the netting. It lowers the value, so it is not an uplift scenario either.
        scenario_rows=tuple((float(a), round(_hfe.per_identified_qaly("male", a, discount=_HFE_DISCOUNT, p23_scale=_HFE_K)
                                              * (1.0 - _HFE_USUAL_CARE_DIAGNOSED_BY_80), 3), 0.0)
                            for a in (30, 40, 45, 50, 55, 60, 65)),
        scenario_assumption=("a UK diagnosis hazard stands in for US usual care: 56.4% of homozygous men are diagnosed by age 80 "
                             "(Lucas 2024, UK Biobank, PMID 38479735), and every one is taken to be treated as well as a man identified "
                             "at the age shown (an upper bound of the netting)"),
        scenario_not_defensible=("a UK hazard is not US usual care, so the netting is a labeled scenario and never the base; it lowers "
                                 "the value, so it is not an uplift scenario either")),
    CarrierValue(
        key="carrier_hh_male_degraaff", diseases=frozenset({"IronOverload"}), label="HFE C282Y homozygote identified (man), de Graaff 2017 as published: "
        "iron studies and venesection", genes=frozenset({"HFE"}),
        sex="male",
        rows=tuple((float(a), round(_hfe.per_identified_qaly("male", a), 3), 0.0)
                   for a in (30, 40, 45, 50, 55, 60, 65)),
        prevalence=_hfe.PREVALENCE, test_cost=0.0,
        source=f"{_hfe.SOURCE}; {_hfe.SCREENING_CEA}", cost_year=2015,
        printed=("PMC5691808 Table 2: untreated Category 1->2 0.071/yr and "
                 "2->3 0.0625/yr (men), utilities 0.88/0.85/0.59/0.59, "
                 "venesection adherence 90.5% falling to 29.3% from year 10, "
                 "5% discounting; PMID 28035629: AUD 63 for AUD 15,233/QALY "
                 "per man screened at 30, 40% vs 3% of homozygotes identified"),
        note=("THE PUBLISHED SOURCE'S OWN PARAMETERS, kept beside the calibrated row that leads (A19; review B3): "
              "de Graaff 2017 (Australia, government perspective, lifetime, "
              "5%), re-run from its published parameters. Reproduces the "
              "published untreated life expectancy and time in each "
              "category, and the screening CEA's implied 0.00414 QALY per man "
              "screened. Costs: a net saving at every venesection cost tried, "
              "not claimed (cost term 0)"),
        decision_key="hfe_venesection",
        states=frozenset({"recessive_affected"}),
        exclude_tokens=("H63D", "S65C", "COMPOUND", "HIS63ASP", "SER65CYS",
                        "C.187C>G", "RS1799945", "C.193A>T", "RS1800730"),
        per_identified=True, claims_pending=True,
        modelled_reason=("the source's published outputs do not validate its "
                         "treated arm: the time-in-states table fits an "
                         "untreated cohort, and the value rests on the one "
                         "figure that tests treatment (the screening CEA's "
                         "0.00414 QALY per man screened, reproduced only if "
                         "adherence is a fresh probability each year). "
                         "Outcome evidence (research/hfe_treated_arm.md, "
                         "2026-09-25) supports the mechanism but not the size: "
                         "the treated arm adds 0.96 undiscounted life-years, and "
                         "most of the 1.6 QALY (5% discounted) is quality of "
                         "life resting on the model's penetrance, above the "
                         "~28% disease penetrance seen in men (PMID 18199861); "
                         "mortality alone supports ~0.08 QALY at the source's 5% "
                         "(about 0.2 at 3%)"),
        source_ages=frozenset({30.0}),
        # THE VALUE IS THIS ENGINE'S RUN OF A PUBLISHED MODEL, NOT A PRINTED RESULT (final correction, 2026-10-23, independent review): the
        # source prints no per-homozygote QALY at any age (the screening analysis prints a figure per man screened), and the rows at 40 to
        # 65 are the replication run at ages the source does not report, so the row is built here from the source's parameters
        engine_built=True, recomputed_at_age=True,
        other_sex_reason=("the source's female utilities rise from Category 1 "
                          "to 2 (0.71 to 0.77), so it scores treatment as a "
                          "loss; no usable value for women"),
        extra_inputs=(
            _cited("low end: QALYs per man identified at 30 if venesection "
                   "dropouts never resume", round(
                       _hfe.per_identified_qaly("male", 30, "dropout"), 3),
                   _hfe.SOURCE, "replication, dropout mechanics; does not "
                   "reproduce the screening CEA", tier=TIER_DERIVED),
            # audit M6/M11: the source discounts at 5%, not the engine's 3%
            _assumed("source discount rate", 0.05,
                     "de Graaff 2017 discounts at 5% (the engine at 3%); at 3% "
                     "the age-30 value would be about 2.64 QALY"),
            _assumed("comparator: usual care diagnoses no one after the source's age 30", 1.0,
                     "in routine care 12.1% of homozygous men are diagnosed, at a mean age of 57, and 56.4% by 80 (PMID 38479735), so for "
                     "a man identified at 40 or later this overstates the increment", gap=GAP_MODELLED)),),
)
# MSH6 and PMS2, women: gynecological risk reduction, from Wright 2021
# (JAMA Netw Open, PMID 34499134; eTable 4 of its supplement, the PMC open-
# access file jamanetwopen-e2123616-s001.pdf). US health-care perspective,
# 2020 USD, 3%, women with the variant from age 25, gynecological cancers
# only. The comparator is its "No Intervention" arm -- a carrier who does not
# know. The finding's own row keeps pricing the colorectal side, so this is
# ADDED beside it (routes=False). The source values each strategy as if
# every carrier followed it; the US uptake of risk-reducing surgery in
# Lynch syndrome (Waggoner 2026, all genes, two centers) scales it.
_LYNCH_GYN_UPTAKE = (round(32 / 65, 3), "PMID 42102522",
                     "Waggoner 2026, US safety-net and university centers: "
                     "risk-reducing surgery in 19/28 and 13/37 women with "
                     "Lynch syndrome; all mismatch-repair genes pooled")
_LYNCH_GYN_WHY = ("the surgery uptake is pooled across mismatch-repair genes "
                  "at two US centers and transferred to this gene")
CARRIER_VALUES = CARRIER_VALUES + (
    CarrierValue(
        key="carrier_msh6_gyn", label="MSH6 carrier identified (woman): "
        "hysterectomy with salpingectomy at 40, oophorectomy at 50",
        genes=frozenset({"MSH6"}), sex="female",
        rows=((25.0, round(22.49 - 21.72, 2), round(15_302.99 - 19_308.78, 2)),),
        prevalence=0.0, test_cost=0.0, source="PMID 34499134", cost_year=2020,
        printed=("eTable 4, MSH6: No Intervention 21.72 QALYs, 44.11 "
                 "life-years, $19,308.78; Two-Stage Approach 22.49, 46.06, "
                 "$15,302.99 (the optimal strategy)"),
        note=("Wright 2021 (US, 2020 USD, 3%), optimal strategy vs no "
              "intervention; the colorectal side stays with the finding's "
              "own row"),
        decision_key="gynecologic_risk_reduction", per_identified=True,
        modelled_reason=_LYNCH_GYN_WHY, modelled_name="surgery uptake", source_ages=frozenset({25.0}),
        routes=False, max_age=40.0, uptake=_LYNCH_GYN_UPTAKE),
    CarrierValue(
        key="carrier_pms2_gyn", label="PMS2 carrier identified (woman): "
        "hysterectomy with salpingo-oophorectomy at 50",
        genes=frozenset({"PMS2"}), sex="female",
        rows=((25.0, round(23.04 - 22.82, 2), round(4_470.24 - 4_676.97, 2)),),
        prevalence=0.0, test_cost=0.0, source="PMID 34499134", cost_year=2020,
        printed=("eTable 4, PMS2: No Intervention 22.82 QALYs, 46.76 "
                 "life-years, $4,676.97; Hyst-BSO at 50 23.04, 47.36, "
                 "$4,470.24 (the optimal strategy; all others dominated)"),
        note=("Wright 2021 (US, 2020 USD, 3%), optimal strategy vs no "
              "intervention; the colorectal side stays with the finding's "
              "own row"),
        decision_key="gynecologic_risk_reduction", per_identified=True,
        modelled_reason=_LYNCH_GYN_WHY, modelled_name="surgery uptake", source_ages=frozenset({25.0}),
        routes=False, max_age=50.0, uptake=_LYNCH_GYN_UPTAKE),
)


# ── PMS2 / MSH6 colonoscopy surveillance, lifetime, per carrier identified
# ADJUDICATED 2026-09-26 on validity, not direction (docs/public_demo/
# LYNCH_PMS2_MSH6_ADJUDICATION_2026-09-26.md). The ten-year pool this
# replaces priced a lifetime program on its least favorable decade, from
# a risk measured UNDER surveillance and shrunk by a BRCA-derived factor, and
# then took the surveillance effect off it again; its generic 2.5 QALYs per
# case also fails the only US gene-specific model (Kastrinos 2021), in which
# PMS2 and MSH6 surveillance is cost-effective. Rebuilt from one source's
# jointly fitted no-surveillance risk and hazard ratio (Kang 2022), the US
# model's case fatality, the same source's stage shift, the US life table
# and QALE, and the engine's cost per case. A CORRECTED ACCOUNTING RESULT,
# NOT NEW CLINICAL EVIDENCE. PMS2 rests on the source's own assumption that
# its hazard ratio equals MSH6's, so PMS2 is modeled; MSH6 is derived.
def _lynch_lifetime(gene: str, sex: str, **kw) -> tuple:
    inc, mort = _ls.KASTRINOS_NONE[gene]
    return _ls.lifetime_rows(
        gene, sex, qale=qale_at, case_fatality=round(mort / inc, 4),
        ages=range(20, 76),
        cost_per_case=float(_ep.restated_base("coi_colorectal")),
        marginal_cost_fraction=float(_ep.base("marginal_cost_fraction")),
        adherence=_ls.lynch_adherence(gene), scope_cost_factor=price_factor(2019), **kw)


def _lynch_ly(gene: str, sex: str) -> tuple:
    inc, mort = _ls.KASTRINOS_NONE[gene]
    return _ls.lifetime_ly_rows(
        gene, sex, qale=qale_at, case_fatality=round(mort / inc, 4),
        cost_per_case=float(_ep.restated_base("coi_colorectal")),
        marginal_cost_fraction=float(_ep.base("marginal_cost_fraction")),
        adherence=_ls.lynch_adherence(gene))


def _lynch_lifetime_scenario(gene: str, sex: str) -> tuple:
    return _ls.lifetime_rows(
        gene, sex, qale=qale_at, hr=_ls.JARVINEN_HR, ages=range(20, 76),
        cost_per_case=float(_ep.restated_base("coi_colorectal")),
        marginal_cost_fraction=float(_ep.base("marginal_cost_fraction")),
        adherence=_ls.lynch_adherence(gene), scope_cost_factor=price_factor(2019))


def _lynch_inputs(gene: str, sex: str) -> tuple:
    inc, mort = _ls.KASTRINOS_NONE[gene]
    o = _ls.OPTIMAL[gene]
    return (
        _cited("first-CRC risk to 80 without surveillance", dict(
            _ls.KANG_NONE[(gene, sex)])[80], _ls.KANG,
            f"Table S3, {sex}, {gene} (" + ("ten Broeke 2018, the source's "
            "no-surveillance surrogate" if gene == "PMS2" else "the source's "
            "best-fitting set") + "); remaining risk from the person's age, "
            "constant hazard inside each printed decade", tier=TIER_DERIVED),
        _cited(f"hazard ratio, colonoscopy every {o.interval_years} years vs "
               "none", _ls.hazard_ratio(gene, o.interval_years), _ls.KANG,
               f"Appendix 1.2: fitted {_ls.KANG_HR_3Y[gene]:.3f} (3-yearly), 0.05 lower per year "
               "shorter" + ("; PMS2 set equal to MSH6 by the source"
                            if gene in _ls.KANG_HR_ASSUMED else ""),
               tier=TIER_DERIVED),
        _cited("case fatality without surveillance", round(mort / inc, 4),
               _ls.CEA, f"Results: lifetime CRC incidence {inc:.2%} and "
               f"mortality {mort:.2%} with no intervention ({gene}); "
               "mortality / incidence", tier=TIER_DERIVED),
        _cited("stage shift: CRC death risk under surveillance / without",
               round(_ls.crc_death_risk(55.0, True)
                     / _ls.crc_death_risk(55.0, False), 3), _ls.KANG,
               "Table S9: stage mix 0.156/0.369/0.362/0.113 without and "
               "0.686/0.105/0.128/0.081 under surveillance; Lynch 5-year "
               "survival 0.925/0.846/0.424/0.095; net of US background "
               "survival (value shown at 55)", tier=TIER_DERIVED),
        _QALE_INPUT,
        _cited("colonoscopy with polypectomy, 2019 Medicare",
               _ls.COLONOSCOPY_WITH_POLYPECTOMY_COST, _ls.CEA,
               f"Table 1; every {o.interval_years} years from identification "
               f"(or {o.start_age}) to 75, the source's optimal protocol",
               unit="usd", tier=TIER_DERIVED),
        _param("cost of illness per case averted", "coi_colorectal"),
        *_param_price_input("coi_colorectal"),
        _param("marginal cost fraction", "marginal_cost_fraction"),
        _cited("adherence to the protocol, identified Lynch carriers",
               _ls.lynch_adherence(gene), _ls.KANG,
               f"Table S8: 90.6% take part x "
               f"{_ls.KANG_ADHERENCE_INTERVAL[o.interval_years]:.1%} keep a "
               f"{o.interval_years}-yearly interval (Engel 2018 and others)",
               tier=TIER_DERIVED),
        _cited("survival from other causes", 1.0, _ls.LIFE_TABLE,
               "l(x) and e(x), total population", tier=TIER_DERIVED),
    )


def _lynch_kwargs(gene: str) -> dict:
    """The anchors every run of the Lynch lifetime model shares (the rows, the trace, the sensitivity analysis)."""
    inc, mort = _ls.KASTRINOS_NONE[gene]
    return dict(qale=qale_at, case_fatality=round(mort / inc, 4), cost_per_case=float(_ep.restated_base("coi_colorectal")),
                marginal_cost_fraction=float(_ep.base("marginal_cost_fraction")), adherence=_ls.lynch_adherence(gene))


def _lynch_trace(gene: str, sex: str, age: float, wtp: float, factor: float, disclosure: float) -> dict:
    """THE MODEL'S YEAR-BY-YEAR COURSE, acting (surveillance as adhered) against not acting, per carrier identified at `age`: the
    cumulative discounted QALYs lost to colorectal-cancer death and the cumulative discounted cost of each arm, and the net monetary
    benefit of acting, which ends at the row's own value. The adherent share (Kang 2022 Table S8) follows the protocol; the rest are
    credited nothing, as in the row. Computed by `econ.lynch_surveillance.lifetime_value` itself; `tools/lynch_trace_check.R`
    recomputes it independently."""
    kw = _lynch_kwargs(gene)
    tr: list = []
    _ls.lifetime_value(gene, sex, age, trace=tr, scope_cost_factor=price_factor(2019), **kw)
    A, cpc = kw["adherence"], kw["cost_per_case"] * kw["marginal_cost_fraction"]
    years = [x for x in tr if x["kind"] == "year"]
    scopes = sorted((x["age"], x["pv"]) for x in tr if x["kind"] == "scope")
    ends, l0, l1, k0, k1 = [], [], [], [], []
    s0 = s1 = c0 = c1 = scope = 0.0
    nxt = 0
    for y in years:
        s0 += y["qaly_lost_none"]
        s1 += y["qaly_lost_surveilled"]
        c0 += y["cases_none"] * y["discount"] * cpc
        c1 += y["cases_surveilled"] * y["discount"] * cpc
        while nxt < len(scopes) and scopes[nxt][0] < y["to"] - 1e-9:
            scope += scopes[nxt][1]
            nxt += 1
        ends.append(y["to"])
        l0.append(s0)
        l1.append(s0 - A * (s0 - s1))
        k0.append(c0 * factor)
        k1.append((c0 - A * (c0 - c1)) * factor + A * scope + disclosure)
    nmb = [round(wtp * (a - b) - (d - c), 2) for a, b, c, d in zip(l0, l1, k0, k1, strict=False)]
    return {"gene": gene, "sex": sex, "age": age, "adherence": A, "wtp": wtp, "disclosure": round(disclosure, 2),
            "first_scope": scopes[0][0] if scopes else None, "last_scope": scopes[-1][0] if scopes else None,
            "years": ends, "qaly_lost_inaction": [round(x, 6) for x in l0], "qaly_lost_action": [round(x, 6) for x in l1],
            "cost_inaction": [round(x, 2) for x in k0], "cost_action": [round(x, 2) for x in k1], "nmb": nmb,
            "method": "the lifetime model's own per-year course (econ.lynch_surveillance.lifetime_value)"}


def _lynch_cv(gene: str, sex: str) -> CarrierValue:
    o = _ls.OPTIMAL[gene]
    return CarrierValue(
        key=f"carrier_lynch_{gene.lower()}_{sex}",
        label=(f"{gene} carrier identified ({'man' if sex == 'male' else 'woman'}):"
               f" colonoscopy every {o.interval_years} years to 75 (GenomeLens model, hypothetical)"),
        genes=frozenset({gene}), sex=sex,
        rows=_lynch_lifetime(gene, sex), max_age=75.0, ly_rows=_lynch_ly(gene, sex),
        prevalence=0.0, test_cost=0.0,
        source="PMID 35809086; PMID 33839100", cost_year=PRICE_YEAR,
        printed=(f"Kang 2022 Table S3/S9 and Appendix 1.2; Kastrinos 2021 "
                 f"Table 1 and Results ({gene} no-intervention incidence and "
                 "mortality); NCHS 2024 life table"),
        note=("lifetime to 80 (the printed ages), surveillance vs none, per "
              "carrier identified: first CRCs averted and the earlier stage "
              "of those still diagnosed, valued at the US case fatality x "
              "discounted QALE; morbidity and stage-specific treatment cost "
              "not credited. A corrected accounting result (horizon, "
              "surveillance counted twice, per-case value), not new "
              "clinical evidence"),
        decision_key="colorectal_surveillance", per_identified=True, engine_built=True, recomputed_at_age=True,
        trace_fn=lambda age, wtp, factor, disclosure, _g=gene, _s=sex: _lynch_trace(_g, _s, age, wtp, factor, disclosure),
        penetrance_basis="family-based, ascertainment-corrected",
        penetrance_ref=("Kang 2022 fits the no-surveillance risk jointly with the surveillance hazard ratio, inside Bonadona 2011's "
                        "ascertainment-adjusted unsurveilled risk and the Prospective Lynch Syndrome Database's surveilled incidence "
                        "(Appendix 1.2)"),
        claims_pending=True, diseases=frozenset({"Colorectal"}),
        modelled_reason=("the source set PMS2's surveillance hazard ratio "
                         "equal to MSH6's" if gene in _ls.KANG_HR_ASSUMED else ""),
        modelled_name="surveillance effect",
        # THE COMPARATOR IS NOBODY'S (review 2026-09-28; this module's own
        # UNRESOLVED["comparator"]): surveillance against none, where an
        # identified carrier would otherwise have average-risk screening
        extra_inputs=tuple(_lynch_inputs(gene, sex)) + (_assumed(
            "comparator: no surveillance", 0.0,
            "an unidentified carrier would receive average-risk screening, so surveillance against none overstates the increment"),),
        scenario_rows=_lynch_lifetime_scenario(gene, sex), charges_disclosure=True,
        rises_with_age=("the protocol starts at a fixed age, so an earlier "
                        "identification is the same program discounted "
                        "from further away, and the colorectal hazard rises "
                        "with age, so later years of surveillance yield more"),
        scenario_assumption=("Jarvinen 2000's controlled effect (HR 0.387; "
                             "five biases toward a larger effect, Kang "
                             "Appendix 1.2) with Kang's own Lynch stage "
                             "survival in place of the US case fatality"),
        scenario_not_defensible=("its effect estimate carries five biases toward a larger effect (Kang Appendix 1.2): an upper "
                                 "bound, not a defensible alternative"))


#: A VALUE'S MODEL BASIS (project, 2026-10-23: "match the published model ... list it as hypothetical/assumption based if there is no other
#: published model"). PUBLISHED: a published model of the decision whose printed result is the value; HYPOTHETICAL: no published model of
#: the decision exists, so the value is built here from components, an analyst scenario or a first-pass economist model, and rests on
#: assumptions. (A published model of a DIFFERENT question, such as Kastrinos 2021's comparison of surveillance schedules among known
#: carriers, is not a value of this decision: it is carried beside the decision as a published-strategy comparison, never as its value.)
BASIS_PUBLISHED, BASIS_HYPOTHETICAL = "PUBLISHED", "HYPOTHETICAL"
_HYPOTHETICAL_SOURCES = ("analyst scenario", "econ/pediatric_models.py", "a decision model assembled from published components")


def model_basis(cv: CarrierValue) -> str:
    src = str(cv.source or "")
    if cv.engine_built or src.startswith(_HYPOTHETICAL_SOURCES):
        return BASIS_HYPOTHETICAL
    return BASIS_PUBLISHED


_KASTRINOS_CITE = "Kastrinos 2021, PMID 33839100"
SECONDARY_COMPARISON_LABEL = "Secondary published-strategy comparison"
PRIMARY_COMPARISON_LABEL = "Primary decision-relevant comparison"


def _strategy_name(r) -> str:
    return f"colonoscopy every {r[1]} years from age {r[2]}"


def _classify(rows: list) -> tuple:
    """(status of each strategy, the efficiency frontier) for strategies given as (name, QALYs, cost), from the totals alone. A strategy is
    STRONGLY dominated when another costs no more and gains no fewer QALYs (and is better on one); of those left, EXTENDEDLY dominated when a
    mix of its neighbors on the frontier beats it (the incremental ratios along the frontier must rise). The frontier is ordered by cost."""
    order = sorted(range(len(rows)), key=lambda i: (rows[i][2], -rows[i][1]))
    keep, best = [], float("-inf")
    for i in order:
        if rows[i][1] > best + 1e-12:
            keep.append(i)
            best = rows[i][1]
    hull: list = []
    for i in keep:
        while len(hull) >= 2:
            a, b = rows[hull[-2]], rows[hull[-1]]
            if (b[2] - a[2]) * (rows[i][1] - b[1]) >= (rows[i][2] - b[2]) * (b[1] - a[1]):
                hull.pop()
            else:
                break
        hull.append(i)
    status = {}
    for i in range(len(rows)):
        status[i] = "frontier" if i in hull else ("extended-dominated" if i in keep else "dominated")
    return status, hull


def _printed_icer(text: str):
    t = str(text).replace("$", "").replace(",", "")
    try:
        return float(t)
    except ValueError:
        return None


def lynch_published_strategy_comparison(gene: str, wtp: float = _param_value("wtp_per_qaly")) -> dict:
    """THE SECONDARY PUBLISHED-STRATEGY COMPARISON OF ONE LYNCH GENE: Kastrinos 2021 (PMID 33839100), Table 2, as printed. It compares
    SURVEILLANCE SCHEDULES AMONG CARRIERS WHO ARE ALREADY KNOWN, not identification against no identification: the table has no 'not
    identified' arm (its no-intervention outcomes are in Supplemental Table S4, which this release could not retrieve), and the least
    intensive schedule it lists is the management for a family history of colorectal cancer. So it is carried BESIDE a decision, never as its
    value and never in a total. Two comparisons, each with its own comparator, each in net monetary benefit (NMB = threshold x incremental
    QALYs - incremental cost, from the printed totals):
      * against the next efficient strategy: the source's own incremental comparison along its frontier;
      * against the least intensive strategy listed (which the source rates dominated): the optimal schedule against family-history care.
    The same strategy's incremental NMB against one comparator is not its NMB against another; each figure carries its comparator.
    QALYs print to three decimals, so an increment of a few hundredths carries a rounding error of several percent; each printed ICER is
    set beside the one recomputed from the printed totals, and a printed ICER the totals cannot reproduce is reported as one."""
    g = str(gene).upper()
    S = [r for r in _ls.KASTRINOS_TABLE2 if r[0] == g]
    if not S:
        return {}
    # The printed costs are 2019 US dollars (the source's). The net monetary benefit sets them against the threshold, which is in
    # PRICE_YEAR dollars, so the cost term is restated; the printed costs and ICERs are carried as printed.
    pf = price_factor(2019)
    icers = [i for r, i in zip(_ls.KASTRINOS_TABLE2, _ls.KASTRINOS_TABLE2_ICER, strict=False) if r[0] == g]
    status, hull = _classify([(r, r[3], r[5]) for r in S])
    ref = S[hull[0]]                                   # the frontier's reference strategy ("--" in the table)
    least = S[0]                                       # the least intensive strategy listed
    o = _ls.OPTIMAL[g]
    opt_i = next(i for i, r in enumerate(S) if r[1] == o.interval_years and r[2] == o.start_age)
    opt = S[opt_i]
    steps = []
    for k in range(1, len(hull)):
        cur, prev = S[hull[k]], S[hull[k - 1]]
        dq, dc = cur[3] - prev[3], cur[5] - prev[5]
        printed = _printed_icer(icers[hull[k]])
        recomputed = dc / dq if dq else None
        lo, hi = (dc / (dq + 0.001), dc / (dq - 0.001)) if dq > 0.001 else (None, None)      # three-decimal rounding of both QALYs
        steps.append({"strategy": _strategy_name(cur), "against": _strategy_name(prev), "dqaly": round(dq, 3), "dcost_2019": round(dc, 2),
                      "icer_printed": printed, "icer_recomputed": None if recomputed is None else round(recomputed, 2),
                      "printed_reproduced": (printed is not None and lo is not None and lo - 1.0 <= printed <= hi + 1.0),
                      "dqaly_implied_by_printed_icer": None if not printed else round(dc / printed, 4)})
    comps = []
    if opt_i in hull and hull.index(opt_i) > 0:
        prev = S[hull[hull.index(opt_i) - 1]]
        dq, dc = opt[3] - prev[3], opt[5] - prev[5]
        comps.append({"id": "against_next_efficient", "optimal": _strategy_name(opt), "comparator": _strategy_name(prev),
                      "comparator_is": "the next efficient strategy on the source's frontier",
                      "answers": "what intensifying surveillance adds among carriers already known (the source's own incremental comparison)",
                      "dqaly": round(dq, 3), "dcost_2019": round(dc, 2), "nmb_at_wtp": round(wtp * dq - dc * pf, 2)})
    else:
        comps.append({"id": "against_next_efficient", "optimal": _strategy_name(opt), "comparator": None,
                      "comparator_is": "the next efficient strategy on the source's frontier",
                      "answers": "what intensifying surveillance adds among carriers already known (the source's own incremental comparison)",
                      "dqaly": None, "dcost_2019": None, "nmb_at_wtp": None,
                      "note": "the optimal strategy is the frontier's reference strategy: no cheaper efficient strategy exists to compare it with"})
    dq, dc = opt[3] - least[3], opt[5] - least[5]
    comps.append({"id": "against_least_intensive", "optimal": _strategy_name(opt), "comparator": _strategy_name(least),
                  "comparator_is": ("the least intensive strategy the source lists: current management for a family history of colorectal "
                                    "cancer (the source rates it dominated)"),
                  "answers": ("what the gene-specific optimal schedule adds over family-history care among carriers already known; "
                              "not the value of identifying the carrier"),
                  "dqaly": round(dq, 3), "dcost_2019": round(dc, 2), "nmb_at_wtp": round(wtp * dq - dc * pf, 2)})
    table = []
    for i, r in enumerate(S):
        table.append({"strategy": _strategy_name(r), "qaly": r[3], "cost_2019": r[5], "crc_incidence": r[4], "class": status[i],
                      "icer_printed": icers[i],
                      "nmb_vs_frontier_reference": round(wtp * (r[3] - ref[3]) - (r[5] - ref[5]) * pf, 2),
                      "nmb_vs_least_intensive": round(wtp * (r[3] - least[3]) - (r[5] - least[5]) * pf, 2)})
    best_by_nmb = max(range(len(S)), key=lambda i: wtp * (S[i][3] - ref[3]) - (S[i][5] - ref[5]) * pf)
    printed_flags_match = all((icers[i] == "Dominated") == (status[i] != "frontier") and (icers[i] == "--") == (i == hull[0])
                              for i in range(len(S)))
    return {"label": SECONDARY_COMPARISON_LABEL, "source": _KASTRINOS_CITE + ", Table 2 (base case by gene)", "gene": g,
            "question": "which surveillance schedule is best for a carrier whose status is already known; NOT the value of identifying the carrier",
            "setting": _ls.KASTRINOS_SETTING, "wtp": wtp, "optimal_strategy": _strategy_name(opt),
            "optimal_by_nmb_at_wtp": _strategy_name(S[best_by_nmb]), "reference_strategy": _strategy_name(ref),
            "least_intensive_strategy": _strategy_name(least), "frontier": [_strategy_name(S[i]) for i in hull],
            "strategies": table, "icer_steps": steps, "comparisons": comps,
            "cost_restatement": f"printed costs are 2019 USD; the net monetary benefit restates them to {_ep.price_year_label()} (x{pf:.4f})",
            "reproduction": {"classification_matches_printed_column": printed_flags_match,
                             "optimal_matches_highest_nmb_at_wtp": best_by_nmb == opt_i,
                             "printed_icers_reproduced": sum(1 for x in steps if x["printed_reproduced"]),
                             "printed_icers_not_reproduced": sum(1 for x in steps if not x["printed_reproduced"])},
            "not_retrieved": ("the source's no-intervention outcomes (Supplemental Table S4) and its full strategy tables (Supplemental "
                              "Table S5) could not be retrieved, so the optimal strategy cannot be compared with no surveillance here"),
            "in_totals": False}



# F6 (project, 2026-10-23: "recalculate the Lynch lead at the stated age instead of carrying the age-30 result"): MLH1 and MSH2 are valued by
# the same age-conditional model as PMS2 and MSH6, at the person's own age. Guzauskas 2022's age-30 per-person row stays a candidate of the
# same strategy and is ranked against it like any other (a source age 30 carried to the person's age is an applicability caveat it carries
# and this model does not).
CARRIER_VALUES = CARRIER_VALUES + tuple(
    _lynch_cv(g, sx) for g in ("MLH1", "MSH2", "PMS2", "MSH6") for sx in ("male", "female"))


# ── BRCA2 in a man: PSA-based prostate screening (2026-09-26). The only
# printed economics for the decision is the UK NSC's commissioned model
# (econ/brca2_male_prostate): seven strategies from one model under one set
# of assumptions, so they are ALTERNATIVE STRATEGIES of one decision and the
# highest expected NMB at this engine's threshold is selected; the family-
# history scenario is the UK NSC's recommended group, shown in its context.
from econ.pathways.cancer import brca2_male_prostate as _bp

_BP_TRANSFER = ("a UK gray-literature model: NHS 2022/23 costs at the 2022 "
                "exchange rate (US prices are higher, so costs are understated), "
                "3.5% discounting, per man invited at 36% uptake, UK Biobank "
                "penetrance (the report says it may understate risk)")
_BP_INPUTS = (_cited("USD per GBP, 2022", _bp.USD_PER_GBP_2022, _bp.FX_SOURCE,
                     tier=TIER_DERIVED),
              _assumed("source discount rate", 0.035,
                       "the source discounts at 3.5%, the engine at 3%"))


def _bp_cv(name, start, dc_gbp, dq, inmb, *, context="", scenario="Scenario 1 "
           "(UK Biobank risk, 36% uptake), Table 45"):
    slug = "".join(ch if ch.isalnum() else "_" for ch in name.lower()).strip("_")
    return CarrierValue(
        key=("carrier_brca2_prostate_" + slug + ("_family_history" if context else "")),
        label=f"BRCA2 carrier identified (man): {name}",
        genes=frozenset({"BRCA2"}), sex="male", sex_only_decision=True,
        rows=((float(start), dq, round(dc_gbp * _bp.USD_PER_GBP_2022, 2)),),
        prevalence=0.0, test_cost=0.0, source=_bp.SOURCE, cost_year=_bp.PRICE_YEAR_GBP,
        printed=(f"{scenario}, per man invited: +GBP {dc_gbp:,.2f} and +{dq:g} "
                 f"QALY against no screening; iNMB GBP {inmb:,.2f} at GBP 20,000",),
        note=("prostate screening (PSA, then MRI, then biopsy) against no "
              "screening, per man with a known BRCA2 variant; lifetime, UK NHS "
              "perspective; male breast surveillance has no economic evidence"),
        decision_key="prostate_screening", strategy=name, per_identified=True,
        claims_pending=True,
        modelled_reason=_BP_TRANSFER, modelled_name="transfer from a UK model",
        max_age=float(start), source_ages=frozenset({float(start)}),
        extra_inputs=_BP_INPUTS, charges_disclosure=True,
        conditional_context=context)


CARRIER_VALUES = CARRIER_VALUES + tuple(
    _bp_cv(*row) for row in _bp.SCENARIO1) + (
    _bp_cv("biennial PSA screening 45-61", 45, *_bp.SCENARIO4_BIENNIAL_45_61,
           context=("a family history of breast, ovarian, pancreatic or prostate "
                    "cancer, the UK NSC's recommended group (Nyberg risk, OR "
                    "5.83), with full uptake"),
           scenario="Table 47, the run p.211 attributes to Scenario 4 (Nyberg "
                    "risk, full uptake)"),)


# ── Bennette 2015 (Genet Med, PMID 25394171, PMC4430464), Table 2: returning
# each incidental finding to a generally healthy 45-year-old, per carrier,
# lifetime, payer, 3%, 2013 USD, SEQUENCING EXCLUDED ("we did not include the
# cost of sequencing because we assumed it was ordered as part of the
# diagnostic workup") -- this engine's estimand. The per-carrier figures
# exclude post-test counseling and variant review, which Table 1 prices at
# $250 + $95 and which are charged here. Every usable row is wired, the
# negative ones too (project, 2026-09-25). FH is not: its base case is $0.
# ── BRCA by age, a SCENARIO beside the row (project chose "show both",
# 2026-09-25): Guzauskas 2020 (PMID 33119106) eTable "Expanded Model
# Results", every age 20-99, per woman screened, 2019 USD, WITH cascade
# testing of relatives (so an upper bound on the woman's own value), QALYs
# printed to 4 decimals (about +/- $1,000 per carrier at older ages).
# Restated per carrier: (QALY x WTP - (cost - $200 test)) / 0.495%. Shown
# beside the carrier row; never in either total.
_GUZ2020_ETABLE = {  # age: (cost per woman screened $, QALYs per woman screened)
    20: (245, 0.0027), 21: (245, 0.0028), 22: (245, 0.0028),
    23: (245, 0.0028), 24: (245, 0.0029), 25: (246, 0.0029),
    26: (247, 0.0029), 27: (248, 0.0029), 28: (249, 0.0029),
    29: (251, 0.0029), 30: (252, 0.0029), 31: (252, 0.0028),
    32: (253, 0.0027), 33: (253, 0.0026), 34: (254, 0.0024),
    35: (255, 0.0023), 36: (255, 0.0022), 37: (255, 0.002), 38: (256, 0.0019),
    39: (256, 0.0017), 40: (257, 0.0016), 41: (258, 0.0015),
    42: (258, 0.0014), 43: (258, 0.0012), 44: (259, 0.0011), 45: (261, 0.001),
    46: (261, 0.0009), 47: (262, 0.0008), 48: (262, 0.0007),
    49: (263, 0.0006), 50: (265, 0.0005), 51: (265, 0.0005),
    52: (264, 0.0005), 53: (264, 0.0004), 54: (264, 0.0004),
    55: (263, 0.0003), 56: (262, 0.0003), 57: (261, 0.0003),
    58: (260, 0.0002), 59: (259, 0.0002), 60: (257, 0.0002),
    61: (256, 0.0001), 62: (255, 0.0001), 63: (254, 0.0001),
    64: (253, 0.0001), 65: (250, 0.0001), 66: (249, 0.0), 67: (248, 0.0),
    68: (246, 0.0), 69: (245, 0.0), 70: (243, -0.0001), 71: (242, -0.0001),
    72: (241, -0.0001), 73: (239, -0.0001), 74: (238, -0.0001),
    75: (239, -0.0001), 76: (237, -0.0001), 77: (236, -0.0001),
    78: (235, -0.0001), 79: (234, -0.0001), 80: (231, -0.0002),
    81: (230, -0.0002), 82: (228, -0.0002), 83: (227, -0.0002),
    84: (225, -0.0002), 85: (224, -0.0002), 86: (223, -0.0002),
    87: (221, -0.0002), 88: (220, -0.0002), 89: (219, -0.0002),
    90: (216, -0.0002), 91: (214, -0.0002), 92: (213, -0.0002),
    93: (212, -0.0002), 94: (211, -0.0002), 95: (208, -0.0002),
    96: (206, -0.0002), 97: (205, -0.0002), 98: (202, -0.0002),
    99: (199, -0.0002),
}


def brca_age_scenario(age, wtp: float) -> float | None:
    """The eTable value at an observed age, per carrier, or None."""
    if age is None:
        return None
    a = int(round(float(age)))
    if a not in _GUZ2020_ETABLE:
        return None
    cost, q = _GUZ2020_ETABLE[a]
    return round((q * wtp - (cost - 200.0)) / 0.00495, 2)


_BENNETTE = "PMID 25394171"
_BENNETTE_COUNSEL = 250.0 + 95.0


_BENNETTE_PENETRANCE = ("the source: \"current estimates of prevalence and penetrance are "
                        "derived primarily from selected high-risk populations and may not "
                        "appropriately reflect estimates in unselected populations\" "
                        "(Bennette 2015, Discussion)")


def _bennette(key, label, genes, cost, qaly, decision_key, *, sex=None,
              why="", name="penetrance", max_age=None, require=(), context="",
              other_sex_reason="", penetrance_ref=_BENNETTE_PENETRANCE,
              penetrance_basis="family-based, not corrected",
              no_value_at_age_reason=""):
    return CarrierValue(max_age=max_age, require_tokens=tuple(require),
        no_value_at_age_reason=no_value_at_age_reason,
        penetrance_basis=penetrance_basis, penetrance_ref=penetrance_ref,
        other_sex_reason=other_sex_reason,
        conditional_context=context,
        key=key, label=label, genes=frozenset(genes), sex=sex,
        rows=((45.0, qaly, cost + _BENNETTE_COUNSEL),),
        prevalence=0.0, test_cost=0.0, source=_BENNETTE, cost_year=2013,
        printed=(f"Table 2, generally healthy, age 45: incremental ${cost:,.0f} "
                 f"and {qaly:g} QALYs per carrier (2013 USD); Table 1: post-test "
                 "counseling $250 and variant review $95, added here",),
        note=("Bennette 2015 (US, lifetime, payer, 3%, 2013 USD), per carrier "
              "identified, sequencing excluded"),
        decision_key=decision_key, per_identified=True, claims_pending=True,
        modelled_reason=why, modelled_name=name,
        diseases=frozenset({"BreastOvarian"} if decision_key == "breast_screening"
                           else {"Colorectal"} if decision_key ==
                           "colorectal_surveillance" else set()),
        source_ages=frozenset({45.0}))


CARRIER_VALUES = CARRIER_VALUES + (
    # PENETRANCE, NOT POPULATION (review round 2, 2026-09-28; CORRECTIONS_LOG
    # C14). Bennette's "generally healthy" people were sequenced because
    # "family members have been identified with genomic risk factors or family
    # history indicates risk of a specific disease" -- a reason UNRELATED to
    # the incidental finding ("screening for IFs is considered opportunistic",
    # Methods). Both readings hold: they were tested because of a relative's
    # finding in another condition, so they are unselected with respect to
    # the incidental finding, the genome-first case. What limits the row is
    # each model's cited penetrance (release pass 3, 2026-09-28: the field
    # is set per row from its source model), and the source's own caveat: its
    # "estimates of prevalence and penetrance are derived primarily from
    # selected high-risk populations and may not appropriately reflect
    # estimates in unselected populations" (Discussion). That is a validity
    # tier in the model ranking (_PENETRANCE_RANK), so it is a model of the
    # strategy that ranks below the genotype-first model, whose colorectal
    # incidence is fitted to ascertainment-corrected family estimates
    # (Bonadona 2011, genotype-restricted likelihood).
    _bennette("carrier_lynch_b45", "Lynch syndrome carrier identified "
              "(Bennette 2015)", ("MLH1", "MSH2"), 3_500.0, 0.95,
              "colorectal_surveillance",
              why=("its penetrance, a 40% colorectal cancer risk by 70 (range "
                   "25-53%) from the EGAPP review's estimate for relatives with "
                   "Lynch syndrome, is not formally corrected for ascertainment, "
                   "and the CDC model it adapts (Mvundura 2010) was later "
                   "corrected by its authors, lowering life-years gained per "
                   "adherent carrier from 1.07 to 0.80; its QALY gain is one "
                   "figure for both sexes"),
              name=("penetrance not corrected for ascertainment; its source "
                    "model was later corrected downward"),
              penetrance_ref=("Mvundura 2010 (Genet Med), the CDC model Bennette "
                              "adapts: a 40% cumulative colorectal cancer "
                              "incidence to age 70 among carriers (range 25-53%), "
                              "from the EGAPP review (Palomaki 2009) for relatives "
                              "with Lynch syndrome, not formally corrected for "
                              "ascertainment; the authors' correction (PMC4511954) "
                              "lowered life-years gained per adherent carrier "
                              "from 1.07 to 0.80. " + _BENNETTE_PENETRANCE)),
    _bennette("carrier_hboc_b45", "BRCA1/BRCA2 carrier identified, woman "
              "(Bennette 2015)", ("BRCA1", "BRCA2"), -5_300.0, 0.19,
              "breast_screening", sex="female", other_sex_reason=EXCL_MALE_BRCA,
              why=("the source's HBOC figure comes from NICE CG164, where it is "
                   "per woman offered testing (51.8% decline) and NICE's cost is "
                   "positive, not Bennette's -$5,300 (research/"
                   "supplements_by_age.md)"), name="source reconciliation",
              max_age=45.0, no_value_at_age_reason=EXCL_HBOC_RANGE),
    # APPLICABILITY, NOT DIRECTION (2026-09-26): Bennette Table 1 prints
    # 0.00174 as the "Risk of death given MH susceptibility plus surgery",
    # about 18x the population-attributable death risk per anesthetic in a
    # GENOME-FIRST carrier (5.85e-6 MH per general anesthetic over a 3/870
    # carrier prevalence, x 5.5% case fatality = 9.35e-5), which this engine's
    # ryr1_anesthesia decision prices from published inputs. The engine's
    # chain is the expected value for an incidentally found carrier; this
    # source value holds for an MH-susceptible carrier and is shown, never
    # counted, as that context's scenario.
    _bennette("carrier_mh_b45", "Malignant hyperthermia susceptibility "
              "identified (Bennette 2015)", ("RYR1", "CACNA1S"), -900.0, 0.09,
              "ryr1_anesthesia",
              why=("the source's death risk per surgery (0.00174, Table 1) is "
                   "for an MH-susceptible carrier, about 18x the genome-first "
                   "death risk per anesthetic"),
              name="mortality input", max_age=50.0,
              context=("an MH-susceptible carrier (a prior reaction or a "
                       "positive family history): the source's death risk per "
                       "surgery, 0.00174 (range 0.000205-0.003275), applies; "
                       "for a carrier found by screening (not because of symptoms or family history) the genome-first "
                       "risk chain is the expected value")),
    _bennette("carrier_hcm_b45", "Hypertrophic cardiomyopathy variant "
              "identified: surveillance (Bennette 2015)",
              ("MYBPC3", "MYH7", "TNNT2", "TNNI3", "TPM1", "MYL3", "ACTC1",
               "MYL2"), 65_500.0, 1.85, "hcm_surveillance",
              why=("the source model (Wordsworth 2010) screens relatives and "
                   "gives every carrier an HCM risk state; genotype-first "
                   "penetrance is about 11%, against 57% in relatives found by "
                   "cascade screening (PMID 37929589), so this is an upper bound"),
              require=("HYPERTROPHIC", "HCM"),
              penetrance_ref=("Wordsworth 2010 (PMID 20299350), the model Bennette "
                              "reconstructs: family screening of relatives; "
                              "Topriceanu 2024 (PMID 37929589): penetrance 57% in "
                              "relatives found by cascade screening, about 11% in "
                              "carriers found by screening"),
              context=("a carrier with a family history or phenotype like the "
                       "source model's relatives found by family screening; for "
                       "a carrier found by screening (not because of symptoms or family history) penetrance is far lower and "
                       "the sign may reverse")),
    _bennette("carrier_arvc_b45", "Arrhythmogenic cardiomyopathy variant "
              "identified: surveillance (Bennette 2015)",
              ("PKP2", "DSP", "DSG2", "DSC2", "TMEM43"), 169_500.0, 0.55,
              "arvc_surveillance",
              why=("the source's inputs are labeled expert opinion and it "
                   "states no penetrance or ascertainment; genotype-first ARVC "
                   "penetrance is estimated at 6.0% (PMID 31638835)"),
              name="effect of surveillance",
              require=("ARRHYTHMOGENIC", "ARVC", "ARVD"),
              penetrance_basis="",
              penetrance_ref=("Bennette 2015 Table 1: the ARVC model's inputs are "
                              "labeled expert opinion; no penetrance source is "
                              "stated. Carruth 2019 (PMID 31638835): 'an estimated "
                              "penetrance of 6.0%' in a genotype-first cohort"),
              context=("a carrier with a family history or a phenotype; for a "
                       "carrier found by screening (not because of symptoms or family history) genotype-first penetrance is "
                       "low (6.0%, PMID 31638835), which lowers this negative "
                       "value further")),
    _bennette("carrier_lqt_b45", "Long QT syndrome (types 1-3) variant "
              "identified: beta-blocker (Bennette 2015)",
              ("KCNQ1", "KCNH2", "SCN5A"), 91_900.0, 0.35, "lqt_treatment",
              why=("the source model (Perez 2011) is for an asymptomatic "
                   "10-year-old first-degree relative of a patient with "
                   "clinically evident long QT syndrome; in a genotype-first "
                   "cohort, arrhythmia diagnoses were 17% in variant carriers "
                   "against 13% in non-carriers (P = .35; PMID 26746457), so "
                   "this is an upper bound"),
              require=("LONG QT", "LQT", "ROMANO"),
              penetrance_ref=("Perez 2011 (PMID 21139095), the model Bennette "
                              "reconstructs: an asymptomatic 10-year-old "
                              "first-degree relative of a patient with clinically "
                              "evident long QT syndrome"),
              context=("a carrier with a family history or phenotype like the "
                       "source model's relatives of an affected patient; for a "
                       "carrier found by screening (not because of symptoms or family history) penetrance is far lower, "
                       "which lowers this negative value further")),
)
# PALB2 in women (2026-09-26): a natural-history value built from CISNET
# outcomes, US unit costs and measured US MRI uptake (econ/palb2_surveillance).
# Negative at $100,000/QALY; research, because the treatment-cost change from
# stage shift is not sourced.
from econ.pathways.cancer import palb2_surveillance as _palb2

CARRIER_VALUES = CARRIER_VALUES + (
    CarrierValue(
        key="carrier_palb2_surveillance", diseases=frozenset({"BreastOvarian"}),
        claims_pending=True,
        label="PALB2 carrier identified (woman): annual breast MRI from 30",
        genes=frozenset({"PALB2"}), sex="female",
        rows=_palb2.carrier_rows(), prevalence=1.0, test_cost=0.0,
        source=("a decision model assembled from published components, not a published cost-effectiveness result: "
                f"{_palb2.LOWRY}; {_palb2.GUZ20}; {_palb2.COTT}"),
        cost_year=2019, printed=_palb2.LOWRY_PRINTED, engine_built=True,
        note=("Annual MRI from 30 (or the first printed start at or after "
              "identification) plus mammography from 40, against annual "
              "mammography 40-74. Lowry 2022 CISNET outcomes; US costs; "
              f"about $280,000-$310,000 per QALY, so negative at {_ep.wtp_text()}. "
              "Risk-reducing surgery is a separate, preference-conditioned "
              "strategy shown beside it"),
        decision_key="breast_screening", per_identified=True,
        uptake=(_palb2.UPTAKE, _palb2.KURIAN,
                "9 of 19 carriers of a high-risk variant report consistent "
                "annual MRI; 44.2% (19/43) in year one, 51.2% ever"),
        modelled_reason=("the change in cancer treatment cost from stage shift "
                         "is omitted: no source gives the stage distribution by "
                         "strategy for all cancers, and its sign is not "
                         "established"),
        modelled_name="treatment-cost change", max_age=40.0, charges_disclosure=True,
        other_sex_reason=("no breast screening change is recommended for a "
                          "male PALB2 carrier"),
        source_ages=frozenset({25.0, 30.0, 35.0, 40.0}),
        extra_inputs=(
            _cited("MRI per screening year, 2019 USD", _palb2.MRI_COST_2019,
                   _palb2.GUZ20, "Table 1 intense screening", unit="usd"),
            _cited("diagnostic MRI per false-positive recall, 2010 USD",
                   _palb2.DIAG_MRI_2010, _palb2.COTT, unit="usd"),
            _cited("MRI-guided biopsy, 2010 USD", _palb2.MRI_BIOPSY_2010,
                   _palb2.COTT, unit="usd"),
            _QALE_INPUT)),
)

from econ.pathways.kidney import alport_pathway as _alport

#: ACE inhibitors and angiotensin-receptor blockers (generic and common brand
#: fragments): stated at intake as current medication, they mean earlier
#: blockade is not a decision this person still has.
_RAAS_DRUGS = ("ramipril", "lisinopril", "enalapril", "captopril", "perindopril",
               "benazepril", "quinapril", "fosinopril", "trandolapril",
               "moexipril", "losartan", "valsartan", "irbesartan", "candesartan",
               "telmisartan", "olmesartan", "azilsartan", "eprosartan",
               "altace", "zestril", "prinivil", "vasotec", "lotensin", "accupril",
               "cozaar", "diovan", "avapro", "atacand", "micardis", "benicar")

CARRIER_VALUES = CARRIER_VALUES + (
    CarrierValue(
        key="carrier_xl_alport_early_raas", diseases=frozenset(),
        claims_pending=True,
        label="COL4A5 X-linked Alport, male identified before kidney failure "
              "and not yet treated: RAAS blockade from the hematuria / "
              "microalbuminuria stage",
        genes=frozenset({"COL4A5"}), sex="male",
        states=frozenset({"pathogenic", "likely_pathogenic"}),
        rows=_alport.carrier_rows(), prevalence=1.0, test_cost=0.0,
        source=("a decision model assembled from published components, not a "
                f"published cost-effectiveness result: {_alport.GROSS12}; "
                f"{_alport.GROSS20}; {_alport.ZENG23}; {_alport.USRDS24}; "
                f"{_alport.USRDS25}; {_alport.USRDS25C}; {_alport.WYLD12}; "
                f"{_alport.NADAC}"),
        cost_year=2022, engine_built=True, charges_disclosure=True,
        note=("Earlier ramipril against blockade started at the proteinuria "
              "stage (usual care; dialysis at a median age of 40). Kidney "
              "failure is a Weibull time-to-event. The trial's hazard ratio "
              "0.51 (95% CI 0.12-2.20, not significant) is for progression to "
              "the next ALBUMINURIA stage; it is read as slowing progression "
              "toward proteinuria and the induced delay is carried to kidney "
              "failure (both arms are treated from the age usual care would "
              "start). That reading, the age usual care starts treatment and "
              "the shape of the time to proteinuria are ASSUMPTIONS: the value "
              "is structure-driven (a no-carry-over reading is about half of "
              "it; other readings several times larger). Conditional on a boy "
              "who is not yet diagnosed or treated, whose family starts and "
              "keeps up daily ramipril. See docs/pathways/ALPORT_METHODS.md"),
        decision_key="alport_early_raas", per_identified=True,
        modelled_reason=("the effect of earlier blockade on KIDNEY FAILURE is "
                         "not measured: the trial's hazard ratio is for "
                         "albuminuria-stage progression, and its carry-over to "
                         "kidney-failure timing is assumed"),
        modelled_name="surrogate transfer (albuminuria progression to kidney failure)",
        min_age=0.0, max_age=_alport.MAX_AGE, xlinked=True, requires_age=True,
        excluded_if_current=_RAAS_DRUGS,
        no_value_at_age_reason=("At or after the age (assumed 15) at which "
                                "usual care would start RAAS blockade, an "
                                "earlier start is not modeled, and for an "
                                "adult the kidney status is not an input, so "
                                "no value is computed. The finding is "
                                "clinically important at any age."),
        other_sex_reason=("A heterozygous woman has X-linked Alport syndrome "
                          "of variable severity with a different and milder "
                          "natural history (kidney failure before 40 in about "
                          "12%, against 90% in men; Jais 2003), and no "
                          "treatment-effect evidence specific to her was "
                          "found. No value is computed."),
        rises_with_age=("the value falls with the age at identification (a "
                        "shorter time before usual care would start treatment "
                        "to delay), reaching zero at the assumed age usual care "
                        "starts, and rises slightly from birth under the "
                        "window reading; this is a model run at each age, not "
                        "a source's printed rows"),
        scenario_rows=_alport.scenario_rows(),
        scenario_assumption=("the same structure and comparator under the "
                             "meta-analysis hazard ratio 0.32 (0.22-0.48, "
                             "comparator no blockade)"),
        scenario_not_defensible=("its hazard ratio is against no blockade, but the decision compares earlier with usual-care "
                                 "blockade, so it overstates the contrast"),
        extra_inputs=(
            _cited("median age at kidney failure, usual care (blockade at the "
                   "proteinuria stage)", 40.0, _alport.GROSS12,
                   "registry cohort, mixed genotypes", unit="years"),
            _cited("hazard ratio, earlier blockade, albuminuria progression "
                   "(base)", 0.51, _alport.GROSS20, "95% CI 0.12-2.20, not "
                   "significant; 22 children randomized"),
            _cited("US in-center hemodialysis cost per person-year, 2022 USD",
                   99_369.0, _alport.USRDS24, unit="usd"),
            _cited("US kidney transplant cost per person-year, 2022 USD",
                   45_128.0, _alport.USRDS24, unit="usd"),
            _cited("pre-failure CKD cost per person-year, 2023 USD (an all-CKD "
                   "Medicare FFS average, age 66+; a poor proxy for a child)",
                   31_176.0, _alport.USRDS25C, unit="usd"),
            _cited("ramipril per year, 2026 USD (pharmacy acquisition cost)",
                   18.77, _alport.NADAC, unit="usd"),
            _cited("all-cause mortality per person-year, dialysis (age 18-44) "
                   "and transplant (all ages)", 0.0737, _alport.USRDS25,
                   "73.7 and 49.7 per 1,000"),
            _cited("utility, dialysis / transplant / pre-treatment CKD",
                   0.70, _alport.WYLD12, "0.70 / 0.82 / 0.79, adult time trade-off"),
            _assumed("Weibull shape of age at kidney failure", 3.0,
                     "no source reports it; varied 2-5", gap=GAP_DEFAULT),
            _assumed("Weibull shape of the time to proteinuria progression", 3.0,
                     "no source reports it; it turns the hazard ratio into a "
                     "delay; varied 1-5", gap=GAP_DEFAULT),
            _assumed("age at which usual care starts blockade (proteinuria stage)",
                     15.0, "not sourced for X-linked males; varied 10-25; after "
                     "it both arms are treated", gap=GAP_DEFAULT),
            _assumed("share of kidney failure managed by transplant", 0.5,
                     "no Alport-specific US share was found; varied 0-1",
                     gap=GAP_DEFAULT),
            _assumed("monitoring cost of earlier treatment", 0.0,
                     "omitted (no source found); this raises the value",
                     gap=GAP_DEFAULT),
        )),
)

# PEDIATRIC REGISTRY VALUES (2026-10-05): rows for a CHILD built from
# data/pediatric_registry (a validated calculation slot, and the TP53 newborn
# model of Kunst 2022 under two stated assumptions). See
# econ/pediatric_registry_values.py.
from econ.parameters import pediatric_registry_values as _prv

_ADULT_REASONS = {g: "evidence insufficient after a search (2026-09-26): " + why for g, why in QUEUE_RESEARCH.items()}
CARRIER_VALUES = CARRIER_VALUES + _prv.build(
    CarrierValue, _cited, _assumed, tiers=(TIER_PUBLISHED, TIER_DERIVED),
    adult_reasons=_ADULT_REASONS)
#: HELD MODELS (decision D-006): the registry models held out of the engine on the evidence, built the same way and kept apart.
#: Only `held_rows` reads them, so no total, routing decision or headline can.
HELD_VALUES = _prv.build(CarrierValue, _cited, _assumed, tiers=(TIER_PUBLISHED, TIER_DERIVED), adult_reasons=_ADULT_REASONS,  # decision D-006
                         held=True)

EXCL_SEX_SPECIFIC = ("the published value is for women and this input does "
                     "not resolve sex")
EXCL_NO_VALUE_AT_AGE = "no published value at this age or sex"


def _printed_ref(cv: CarrierValue) -> str:
    """The printed figures behind a value, as one reference string. Most
    values pass `printed=("..." "...")`, a parenthesized STRING rather than a
    tuple, and joining a string joined its characters: the references read
    "T; a; b; l; e; ..." in every payload and report (found 2026-09-27)."""
    p = cv.printed
    return p if isinstance(p, str) else "; ".join(p)


def _scenario_row_at(rows, age: float):
    """The scenario row at `age`: the printed row when the age is on the grid,
    otherwise linear between the two that bracket it (as the base row is), so a
    fractional age is not shown a scenario from a different age than its
    base (the nearest-row rule left a cliff at the end of a model's range)."""
    rows = sorted(rows)
    for r in rows:
        if r[0] == age:
            return r
    for lo, hi in zip(rows, rows[1:], strict=False):
        if lo[0] < age < hi[0]:
            w = (age - lo[0]) / (hi[0] - lo[0])
            return (age, lo[1] + w * (hi[1] - lo[1]), lo[2] + w * (hi[2] - lo[2]))
    return min(rows, key=lambda r: abs(r[0] - age))


#: A per-person cost that is not printed but derived from two printed figures (final correction, 2026-10-23, audit F11: the 234 below was tagged
#: "published" although the source prints 246 with cascade testing and a difference of about 1.2 million per 100,000 without it)
_COST_DERIVED_FROM_PRINTED = {
    "carrier_lynch": "printed 246 per person screened with cascade testing, less about 12 (the printed 1.2 million per 100,000 that the "
                     "scenario without cascade testing removes)"}


def _carrier_value(cv: CarrierValue, row, wtp: float) -> tuple[float, list]:
    a, q, c = row
    factor = price_factor(cv.cost_year)
    if cv.per_identified:
        # A COST THAT IS NOT THE PRINTED FIGURE IS DERIVED (release review,
        # 2026-09-28): Bennette's adds Table 1's counseling to Table 2's
        # figure; a UK row is converted from pounds
        _cost_derived = (cv.source == _BENNETTE or cv.engine_built
                         or any(str(getattr(i, "name", "")).startswith("USD per")
                                for i in cv.extra_inputs))
        inputs = [_cited(f"QALYs gained per carrier identified at {a:g}", q,
                         cv.source, _printed_ref(cv), tier=TIER_DERIVED),
                  _cited("cost term per carrier identified, USD (net saving "
                         "not claimed)" if not c else "incremental cost per "
                         # a row that adds post-test counseling states its cost before it (second reading, 2026-10-23: the input read 1,709
                         # beside a headline cost of +2,114, and nothing said the 405 between them is the counseling)
                         f"carrier identified{', before post-test counseling,' if cv.charges_disclosure else ','} {cv.cost_year} USD (negative "
                         "is a saving)", c, cv.source,
                         unit="usd" if c else "",
                         # a zero the engine sets by its own rule is derived, not printed (R4 M1, 2026-10-24: the HFE row's zero was "published")
                         tier=TIER_DERIVED if (_cost_derived and (c or cv.engine_built)) else TIER_PUBLISHED),
                  *cv.extra_inputs]
        if cv.modelled_reason:
            inputs.append(_assumed(cv.modelled_name, 1.0, cv.modelled_reason))
        if cv.source_ages and a not in cv.source_ages:
            inputs.append(_assumed("age extension", a, "the source reports "
                                   f"identification at {', '.join(f'{x:g}' for x in sorted(cv.source_ages))}; "
                                   "this row runs its model from a later age"))
        share = 1.0
        if cv.uptake:
            share, cite, ref = cv.uptake
            inputs.append(_cited("share of carriers who take up the strategy",
                                 share, cite, ref, tier=TIER_DERIVED))
        if c:
            inputs += _price_input(cv.cost_year)
        disclosure = 0.0
        if cv.charges_disclosure:
            # every carrier identified is counseled, whatever the uptake
            disclosure = _BENNETTE_COUNSEL * price_factor(2013)
            inputs += [_cited("post-test counseling and variant review, once, "
                              "2013 USD", _BENNETTE_COUNSEL, _BENNETTE,
                              "Bennette 2015 Table 1: $250 + $95", unit="usd"),
                       *(_price_input(2013) if cv.cost_year != 2013 else [])]
        return share * (q * wtp - c * factor) - disclosure, inputs
    dq = q / cv.prevalence
    dc = (c - cv.test_cost) / cv.prevalence * factor
    inputs = [_cited(f"QALYs gained per person screened, age {a:g}", q, cv.source,
                     _printed_ref(cv), tier=TIER_DERIVED),
              _cited(f"cost per person screened, age {a:g}, {cv.cost_year} USD",
                     c, cv.source, _COST_DERIVED_FROM_PRINTED.get(cv.key, ""), unit="usd",
                     tier=TIER_DERIVED if cv.key in _COST_DERIVED_FROM_PRINTED else TIER_PUBLISHED),
              _cited("of which the test", cv.test_cost, cv.source, unit="usd"),
              _cited("carrier prevalence in the model", cv.prevalence, cv.source),
              *_price_input(cv.cost_year)]
    return dq * wtp - dc, inputs


#: Below this age a carrier value is not computed: every registered source
#: models a person identified as an adult.
PEDIATRIC_MAX_AGE = 18.0


def _within_max_age(age, max_age, exclusive: bool = False) -> bool:
    """Whether `age` is inside a row's maximum age. The 18-year pediatric ceiling is EXCLUSIVE (a person aged exactly 18.0 belongs to the
    adult rows, whose lower bound is 18): inclusive on both sides priced a familial-hypercholesterolemia carrier twice at exactly 18.0
    ($5,600 + $27,534 = $33,134, final audit R2 F3). A row's own smaller limit (TP53, Stickler: 1.0) keeps its inclusive meaning."""
    if max_age is None or age is None:
        return True
    a, m = float(age), float(max_age)
    return a < m or (a == m and m != PEDIATRIC_MAX_AGE and not exclusive)


def _cv_within(cv, age) -> bool:
    """`_within_max_age` for a registered value. A pediatric `lead_window` row (data/pediatric_registry/age_rules.json) gives no value once the
    child's age has reached the age at which usual care acts: `scenario_results` has window 0 there, so its limit is EXCLUSIVE (final audit R2 F1)."""
    rule = getattr(cv, "age_rule", None) or {}
    return _within_max_age(age, cv.max_age, exclusive=rule.get("kind") == "lead_window")


def _age_refusal(cv, age) -> tuple[str, str]:
    """(reason, state) for a child the age rule refuses: state is "closed" (usual care or the first event comes first: no lead) or "reduced"
    (the modeled action starts too late for the whole value; no age-specific effect is published). Both withhold the value."""
    base = cv.no_value_at_age_reason or EXCL_NO_VALUE_AT_AGE
    rule = getattr(cv, "age_rule", None) or {}
    if not rule or rule.get("kind") == "existing_max_age":
        return base, "existing"
    a = float(age)
    if a >= PEDIATRIC_MAX_AGE:          # an adult: the registry row is a child's; the adult classification stands as it was
        return base, "adult"
    closes, through = rule.get("closes_at"), rule.get("valued_through")
    if rule.get("kind") == "lead_window" or (closes is not None and a >= float(closes)):
        state = "closed"
        why = (f"closed at {a:g} years: in this model usual care or the first event comes at {float(closes):g} years, so a result now adds no "
               f"lead over usual care")
    else:
        state = "reduced"
        why = (f"not established at {a:g} years: the modeled value assumes the action starts by {float(through):g} years; later, part of it "
               f"cannot be delivered and no age-specific effect is published")
    return (why + "; the value for a result at birth is kept as a reference scenario only, never as this child's benefit"
            + (f"; {base}" if cv.no_value_at_age_reason else "")), state


def _reference_at_birth(cv) -> dict:
    """The historical at-birth value of a registered pediatric row, carried beside a withheld one. Never in a total or a headline."""
    age, qaly, cost = sorted(cv.rows)[0]
    return {"label": "reference scenario: valued for a result at birth, not this child's value", "age": age, "qaly": qaly,
            "cost_to_person": cost, "payer_cost": cv.payer_cost}
CODE_PEDIATRIC = "EXCL_PEDIATRIC_ECON_NOT_ESTABLISHED"
EXCL_PEDIATRIC_DEFERRED = (
    "Clinically important finding; no current economic value is established "
    "for a child. The sources behind this value model a person identified in "
    "adulthood, where the intervention (surveillance or risk-reducing care) "
    "begins, so applying them to a child would present an adult intervention "
    "as a current one. Management is deferred to the age the guideline starts "
    "it, and any value to relatives is not part of this row.")


def carrier_rows(disease_rows, *, wtp: float, sex, age, current=frozenset(), labs=None, values=None
                 ) -> tuple[list, list, set, list]:
    """Carrier decisions for the high-penetrance findings present, the rows
    they replace, and the relatives' cascade value (other beneficiaries).

    FAIL-CLOSED ON THE PERSON (project evidence brief): the value is for a
    carrier identified at the source's age. With no observed age -- or an
    age above the oldest the source reports, or a sex the source does not
    model resolved as unknown -- the conditional value is still shown, and
    the person's value is EXPECTED / MODELED with the gap named.

    `values`: the carrier values read (CARRIER_VALUES by default; `held_rows` passes HELD_VALUES).

    Stage: the modeled total's carrier ledger, called by `_carrier_ledger` and, for a display-only pass over
    HELD_VALUES, by `held_rows`. Inputs: the disease rows (only `kind == "coi"` rows are read), the threshold `wtp`,
    the person's sex and age (either may be None), and the medicines (`current`) and lab results (`labs`) stated at
    intake. Output: (decision rows, findings excluded with their reasons, labels of the findings a routing value
    claims, the relatives' cascade rows). Each value is matched to the findings it fires on, then refused where the
    person's age, sex, intake or copy-number call rules it out (the finding excluded with the reason where nothing
    else prices it), or priced at the person's age; the helpers below do each step.
    """
    present, pending = _carrier_findings(disease_rows, age)
    sx = str(sex or "").strip().lower()
    out, excluded, routed, others = [], [], set(), []
    # a decision a row for the person's own sex covers is not "no value for
    # this sex" because the other sex's row does not apply (sex-paired rows)
    sex_covered = {(c.decision_key, g) for c in CARRIER_VALUES for g in c.genes
                   if c.sex is None or (c.sex == "female" and sx.startswith("f"))
                   or (c.sex == "male" and sx.startswith("m"))}
    for cv in (CARRIER_VALUES if values is None else values):
        pool = present + (pending if cv.claims_pending else [])
        hits = [r for r in pool if _genes(r) & cv.genes
                and (_state(r) in cv.states if cv.states
                     else _state(r) in _CARRIER_STATES)
                and _identity_ok(r)
                and _allele_ok(cv, r)
                and (not cv.null_genotype_only or _null_genotype(r))
                and _allele_gate(cv, r)]
        if not hits:
            continue
        # A CHILD IS NOT AN ADULT IDENTIFIED YOUNG (2026-10-01). Every
        # registered source models identification in adulthood (its youngest
        # row is 20 or older), and `interp` hands any age below the first row
        # that row -- so a child carrying an adult-onset variant was priced at the
        # age-30 adult value, as if a current intervention existed. The
        # finding is kept, visible and routed; the value is not established.
        if age is not None and float(age) < (
                PEDIATRIC_MAX_AGE if cv.min_age is None else cv.min_age):
            _defer_child_carrier(cv, hits, age=age, sx=sx, wtp=wtp, excluded=excluded, routed=routed, others=others)
            continue
        if _refused_at_intake(cv, hits, age=age, current=current, labs=labs, excluded=excluded, routed=routed, wtp=wtp):
            continue
        if _outside_age_or_sex(cv, hits, age=age, sx=sx, sex_covered=sex_covered, excluded=excluded, routed=routed):
            continue
        _cn_ctx, _cn_input, _cn_read = _copy_number_gate(cv, hits)
        if _cn_ctx is _CN_REFUSED:
            excluded += [{"label": str(r.get("label") or ""), "genes": sorted(_genes(r) & cv.genes),
                          "code": "EXCL_COPY_NUMBER_NOT_BRANCH", "method": "ZERO_DECISION_DELTA", "reason": _cn_input} for r in hits]
            continue
        row, digitized, caveats = _identification_row(cv, age)
        _lo_hi, _age_basis = _age_basis_of(cv, age, row, caveats)
        _figure_read_caveats(cv, row, digitized, caveats)
        terms = _carrier_value_terms(cv, row, caveats, wtp=wtp, age=age, _cn_input=_cn_input, _lo_hi=_lo_hi)
        if cv.routes:
            # audit M8 + round 2: ONLY once the value fires, every present
            # row of the same gene, and of any gene for the same disease,
            # is this value's, so no pool prices that outcome a second time
            routed |= {str(r.get("label") or "") for r in present
                       if _genes(r) & cv.genes
                       or str(r.get("coi_key") or "") in cv.diseases}
        out.append(_carrier_decision_row(cv, hits, row, caveats, terms, age=age, sx=sx, _cn_ctx=_cn_ctx,
                                         _cn_read=_cn_read, _age_basis=_age_basis))
        _relatives_cascade(cv, row, caveats, age=age, wtp=wtp, _age_basis=_age_basis, others=others)
    return out, excluded, routed, others


def _carrier_findings(disease_rows, age) -> tuple[list, list]:
    """(present, pending): the person's coi rows a carrier value may read, and the inert rows only a state-specific value claims."""
    # A row that is not this person's finding (a hypothetical-panel or
    # signal-only record) carries no value by ANY route, a carrier value
    # included (2026-09-26). An eligibility (pool) refusal is NOT that: the
    # lifetime per-carrier value below still applies (audit round 8).
    # EXCEPT a recessive carrier whose gene has a CARRIER-STATE value (SMA, 2026-10-13): the lone visible allele of a genotype whose
    # other allele short reads cannot see; that value is conditional (it names the test that would establish it)
    coi = [r for r in disease_rows or () if r.get("kind") == "coi"
           and (not _typed_first(r) or _reads_carrier_state(r, age))
           and str(r.get("registry_basis") or "") not in _NOT_A_FINDING_BASES]
    # A row refused ONLY by the ten-year pool rule (no window, no observed
    # age or sex, no protocol in the window: econ.pool_inputs.refusal_reason)
    # is still a carrier finding. The per-carrier values here are lifetime
    # estimates with their own person rules below; the pool refusal says
    # nothing about them (audit round 8 follow-up: it had zeroed Spencer FH,
    # Bennette and Guzauskas rows -- the round-2 over-blocking shape).
    # EXCEPT "past the quoted age" (audit round 9, P8): the lifetime risk
    # has been run, and admitting it priced MLH1 women of 70-90 at Bennette's
    # age-45 value beside "nothing left to price".
    present = [r for r in coi if not r.get("econ_inert")
               or (str(r.get("refusal_reason") or "").startswith(
                   "Not priced for this person: ")
                   and "past the age the penetrance is quoted to"
                   not in str(r.get("refusal_reason") or ""))]
    # A row its producer left inert ONLY because it waits for a
    # state-specific pathway (the HFE homozygote) is claimed by a carrier
    # value that is that pathway; an inert duplicate or policy exclusion
    # never is.
    pending = [r for r in coi if r.get("econ_inert") and str(
        r.get("econ_status") or "") == "econ_needs_state_specific_pathway"]
    return present, pending


def _finding_text(r) -> str:
    """The row's text a value's tokens are matched against: label, finding, condition, pathway and variant fields, in capitals."""
    return " ".join(str(r.get(k) or "") for k in (
        "label", "finding", "condition", "economic_pathway_id",
        "canonical_benefit_id", "hgvs", "variant", "rsid",
        "clinvar_condition")).upper().replace("_", " ")


def _allele_ok(cv, r) -> bool:
    """Whether any one of the row's alleles passes the value's tokens and its mechanism rule (loss of function refused or required)."""
    # ONE ALLELE AT A TIME (groupC F1, 2026-10-09): a row carrying several
    # findings of its gene (clinvar_alleles) fires when any one allele
    # passes the value's tokens and mechanism; a row without them is its
    # own single allele, as before
    for a in (r.get("clinvar_alleles") or [None]):
        x = r if a is None else {**r, "clinvar_condition": a.get("condition", ""),
                                 "ref": a.get("ref", ""), "alt": a.get("alt", ""), "mc": a.get("mc", "")}
        if any(t in _finding_text(x) for t in cv.exclude_tokens):
            continue
        if (cv.require_tokens and _genes(r) & _SHARED_GENES
                and not any(t in _finding_text(x) for t in cv.require_tokens)):
            continue
        # A ROW THAT REFUSES LOSS OF FUNCTION NEEDS TO SEE THE ALLELE (2026-10-21): a record carrying no consequence and no VCF
        # alleles cannot be told from a truncating one, and the documented direction of this gate is toward no value
        if cv.activating_only and (_loss_of_function(x) or not _has_allele_detail(x)):
            continue
        if cv.lof_only and not _lof_evidence(x):
            continue
        return True
    return False


def _sex_paired(cv, sex_covered):
    """Whether the value's decision is sex-specific, or a value for the person's own sex covers it for one of its genes (sex-paired rows)."""
    return cv.decision_key and (cv.sex_only_decision or any(
        (cv.decision_key, g) in sex_covered for g in cv.genes))


def _age_paired(cv, age, sx) -> bool:
    """Whether another value for the same decision and gene applies at this age and sex (a later-starting strategy)."""
    # another value for the same decision and gene still applies at this
    # age and sex (a later-starting strategy), so this one's age limit
    # does not leave the finding unpriced
    return age is not None and any(
        c is not cv and c.decision_key == cv.decision_key and c.genes & cv.genes
        and not c.conditional_context
        and _cv_within(c, age)
        and (c.sex is None or (c.sex == "male" and sx.startswith("m"))
             or (c.sex == "female" and sx.startswith("f")))
        for c in CARRIER_VALUES)


def _other_value_applies(cv, age, sx, registry_only=False) -> bool:
    """Whether another value for the same gene (with `registry_only`, a pediatric registry one) covers this age and sex."""
    # another registered value for the same gene covers this person's age
    # and sex (a conditional one included), so this value's age window
    # does not leave the finding unpriced
    return age is not None and any(
        c is not cv and c.genes & cv.genes
        and (not registry_only or c.key.startswith("carrier_ped_"))
        and float(age) >= (PEDIATRIC_MAX_AGE if c.min_age is None else c.min_age)
        and _cv_within(c, age)
        and (c.sex is None or (c.sex == "male" and sx.startswith("m"))
             or (c.sex == "female" and sx.startswith("f")))
        for c in CARRIER_VALUES)


def _defer_child_carrier(cv, hits, *, age, sx, wtp, excluded, routed, others) -> None:
    """A child below the value's minimum age: findings routed, excluded as not established where no pediatric value applies; relatives apart."""
    if cv.routes:
        routed |= {str(r.get("label") or "") for r in hits}
    for r in hits:
        lab = str(r.get("label") or "")
        if _other_value_applies(cv, age, sx, registry_only=True):
            continue
        if not any(e.get("label") == lab and e.get("code") ==
                   CODE_PEDIATRIC for e in excluded):
            excluded.append({
                "label": lab, "reason": EXCL_PEDIATRIC_DEFERRED,
                "code": CODE_PEDIATRIC,
                "genes": sorted(_genes(r) & cv.genes),
                "method": "ACTIONABLE_FINDING_NO_ECONOMIC_ANCHOR"})
    # THE RELATIVES' VALUE IS NOT THE CHILD'S (2026-10-01). When the
    # source models cascade testing, a finding in a child is still the
    # route to its parents and other relatives. Shown in the others
    # ledger, research tier, independent of the child's sex, and never
    # added to the child's own value (which is deferred).
    if cv.cascade and not any(o.get("key") == f"{cv.key}_cascade_child"
                              for o in others):
        _a, cq, cc = sorted(cv.cascade)[0]
        val = (cq / cv.prevalence) * wtp - (cc / cv.prevalence) * price_factor(
            cv.cost_year)
        ci = [_cited("relatives' QALYs per carrier identified (cascade)",
                     cq / cv.prevalence, cv.source, _printed_ref(cv),
                     tier=TIER_DERIVED),
              _cited("relatives' cost per carrier identified (cascade)",
                     cc / cv.prevalence, cv.source, unit="usd",
                     tier=TIER_DERIVED),
              *_price_input(cv.cost_year),
              _assumed("an adult proband's relatives applied to a child "
                       "proband's", 1.0,
                       f"the source's index is an adult identified at "
                       f"{_a:g}; a child's relatives are its parents "
                       "(whose age is not an input), siblings and "
                       "their relatives, so the structure differs and "
                       "the figure is transferred, not recalculated"),
              *_stated_age(age)]
        cb = basis_of(ci, declared=BASIS_DERIVED)
        others.append({
            "key": f"{cv.key}_cascade_child",
            "label": f"{cv.label}: cascade testing of relatives "
                     "(finding in a child)",
            "beneficiary": "parents and other first-degree relatives, "
                           "not the child",
            "value": round(val, 2), "basis": cb,
            "status": status_of(cb, ci, val),
            "code": "OTHER_BENEFICIARY_CHILD_PROBAND",
            "sources": [cv.source],
            "health": {"dqaly": round(cq / cv.prevalence, 6),
                       "dcost_2019": round(cc / cv.prevalence
                                           * price_factor(cv.cost_year), 2),
                       "dly": None},
            "inputs": [i.as_dict() for i in ci]})


def _resolve_and_share(pgx_excluded, fwe_rows, _appl_outcome, decisions, routed_out, excluded) -> None:
    """Restate the suppressed top-drug duplicates against what was priced, then give a duplicate the values its decision's row shows."""
    _resolve_suppressed_duplicates(pgx_excluded, fwe_rows, _appl_outcome, *_priced_decision_index(decisions, pgx_excluded))
    _share_shown_values(routed_out, excluded, pgx_excluded)


def _share_shown_values(*lists) -> None:
    """A finding that sits in the excluded list twice under different labels (the decision's own row, and the top-drug row the pharmacogenomic
    table raises for the same gene) shows the same values on both (HV-64): values under one label and "no model yet" under the other would
    contradict each other. Matched by the same reason and a shared gene; an entry that already has values keeps them."""
    entries = [e for lst in lists for e in lst]
    donors = [e for e in entries if e.get("shown_values")]
    for e in entries:
        if e.get("shown_values"):
            continue
        genes = set(e.get("genes") or ()) | ({str(e["gene"])} if e.get("gene") else set())
        for dn in donors:
            if e.get("reason") == dn.get("reason") and genes & set(dn.get("genes") or ()):
                e["shown_values"] = dn["shown_values"]
                break


def _value_by_age_shown(cv, wtp: float) -> list[dict]:
    """The value at several ages the model runs, for a finding whose value needs an age and none was observed (project, 2026-11-29: "fix ALL
    hidden values that are calculated"; inventory HV-41). One default age would be a guess that moves the figure several-fold (the Alport boy's
    net value falls from about $62,000 at identification at birth to near zero at 15), so the series is shown, labeled, and no single age is
    chosen. The values are the ones `_carrier_value` gives a person of that age; nothing here enters a total."""
    rows = sorted(r for r in cv.rows if cv.max_age is None or r[0] <= cv.max_age)
    if not cv.per_identified or not rows:
        return []
    pick = rows if len(rows) <= 4 else [rows[round(i * (len(rows) - 1) / 3)] for i in range(4)]
    parts = []
    for r in pick:
        v = _carrier_value(cv, r, wtp)[0]
        parts.append(f"at age {r[0]:g}, {'-' if v < 0 else ''}${abs(v):,.0f}")
    reason = f"; {cv.modelled_reason}" if cv.modelled_reason else ""
    return [{
        "label": _pl.CALCULATED_FROM_PUBLISHED,
        "basis": f"the model's own calculation for {cv.label}{reason}; research tier, in no total",
        "text": ("Net value per carrier identified, by age: " + "; ".join(parts) + ". No age was observed for this input, so no single "
                 "age is chosen")}]


def _refused_at_intake(cv, hits, *, age, current, labs, excluded, routed, wtp=None) -> bool:
    """Whether a medicine or lab result stated at intake, or a missing age, refuses the value; its findings are then excluded."""
    if cv.excluded_if_current and any(_drug_in(x, cv.excluded_if_current) for x in (current or ())):
        if cv.routes:
            routed |= {str(r.get("label") or "") for r in hits}
        for r in hits:
            excluded.append({
                "label": str(r.get("label") or ""),
                "reason": ("Already taking a medicine of the class this "
                           "decision starts (stated at intake): an earlier "
                           "start is not available, so no value is "
                           "computed. The finding stands."),
                "code": "EXCL_ALREADY_TREATED",
                "genes": sorted(_genes(r) & cv.genes),
                "method": "ACTIONABLE_FINDING_NO_ECONOMIC_ANCHOR"})
        return True
    _settled = next(((k, thr, why) for k, thr, why in cv.excluded_if_labs
                     if (labs or {}).get(k) is not None and float(labs[k]) >= thr), None)
    if _settled:
        if cv.routes:
            routed |= {str(r.get("label") or "") for r in hits}
        for r in hits:
            excluded.append({
                "label": str(r.get("label") or ""),
                "reason": (f"{_settled[2][:1].upper() + _settled[2][1:]}: the decision this value prices does not wait on the genotype, "
                           "so no value is computed. The finding stands."),
                "code": "EXCL_DECIDED_BY_LAB",
                "genes": sorted(_genes(r) & cv.genes),
                "method": "ACTIONABLE_FINDING_NO_ECONOMIC_ANCHOR"})
        return True
    if cv.requires_age and age is None:
        if cv.routes:
            routed |= {str(r.get("label") or "") for r in hits}
        shown = _value_by_age_shown(cv, wtp) if wtp is not None else []
        for r in hits:
            excluded.append({
                "label": str(r.get("label") or ""),
                "reason": ("The value depends on the person's stage of life "
                           "and no age was observed for this input, so it "
                           "is not computed; the finding stands."),
                "code": "EXCL_AGE_REQUIRED",
                "genes": sorted(_genes(r) & cv.genes),
                "method": "ACTIONABLE_FINDING_NO_ECONOMIC_ANCHOR",
                **({"shown_values": shown} if shown else {})})
        return True
    return False


def _outside_age_or_sex(cv, hits, *, age, sx, sex_covered, excluded, routed) -> bool:
    """Whether the value falls outside the person's age range or sex (excluded where nothing else prices it); a routing value routes first."""
    if not cv.routes:
        # Added beside the disease row, which keeps its own price: no
        # routing, and no exclusion when this value does not apply.
        if ((cv.sex == "female" and sx.startswith("m"))
                or (cv.sex == "male" and sx.startswith("f"))
                or (cv.max_age is not None and age is not None
                    and not _cv_within(cv, age))):
            return True
    else:
        routed |= {str(r.get("label") or "") for r in hits}
        if (cv.max_age is not None and age is not None
                and not _cv_within(cv, age)):
            if not _age_paired(cv, age, sx) and not (cv.key.startswith("carrier_ped_") and _other_value_applies(cv, age, sx)):
                _why_age, _age_state = _age_refusal(cv, age)
                for r in hits:
                    e = {"label": str(r.get("label") or ""),
                         "reason": _why_age,
                         "code": "EXCL_AGE_MODEL_RANGE"}
                    if cv.age_rule and _age_state in ("closed", "reduced"):
                        e.update(age_rule_state=_age_state, reference_at_birth=_reference_at_birth(cv))
                    if cv.no_value_at_age_reason or cv.age_rule:
                        # a stated, sourced reason: the finding is actionable and
                        # its value at this age is not established (not "insufficient")
                        e.update(genes=sorted(_genes(r) & cv.genes),
                                 method=("EVIDENCE_INSUFFICIENT" if cv.no_value_at_age_reason.startswith(
                                     "evidence insufficient after a search")
                                     else "ACTIONABLE_FINDING_NO_ECONOMIC_ANCHOR"))
                    excluded.append(e)
            return True
    if cv.sex == "female" and sx.startswith("m"):
        if not _sex_paired(cv, sex_covered):
            excluded += [{"label": str(r.get("label") or ""),
                          "reason": cv.other_sex_reason or EXCL_NO_VALUE_AT_AGE}
                         for r in hits]
        return True
    if cv.sex == "male" and sx.startswith("f"):
        if not _sex_paired(cv, sex_covered):
            excluded += [{"label": str(r.get("label") or ""),
                          "reason": cv.other_sex_reason or EXCL_NO_VALUE_AT_AGE}
                         for r in hits]
        return True
    return False


def _identification_row(cv, age) -> tuple:
    """(row, digitized, caveats): the source row the value is read at for this age, with the caveats on how the age was matched."""
    caveats: list[Input] = []
    row, digitized = cv.interp(age)
    oldest = sorted(cv.rows)[-1]
    if age is None:
        # the oldest PRINTED row: a digitized one never stands in for an
        # unobserved age
        printed = [r for r in cv.rows if r[0] not in cv.digitized_ages]
        oldest = sorted(printed or cv.rows)[-1]
        row = oldest
        caveats.append(_assumed("age not observed", oldest[0],
                                f"valued as identified at {oldest[0]:g}, the "
                                "oldest age the source reports"))
    elif row is None:
        row = oldest
        caveats.append(_assumed("age at identification", float(age),
                                f"older than the oldest age registered from "
                                f"the source ({oldest[0]:g}); that row is used"))
    caveats += _stated_age(age)
    _rule = cv.age_rule or {}
    if (_rule.get("kind") == "lead_window" and age is not None
            and float(age) > float(_rule["params"]["report_age"])):
        caveats.append(_assumed("effect not re-estimated for the child's age", float(age),
                                f"the model gives the same benefit anywhere in its lead window (now {float(_rule['closes_at']) - float(age):g} of "
                                f"{float(_rule['window_years_at_report']):g} years left); it is not rescaled to the child's age"))
    # THE AGE BASIS OF THE VALUE (closure pass, 2026-09-28): a value
    # carried unchanged from another age, or interpolated between two, is
    # not "every input sourced at the assumed age"; any gap is a proxy
    # (the old 5-year tolerance let the age-30 Lynch row pass at 25)
    if (age is not None and float(row[0]) != float(age)
            and not any(c.name == "age at identification" for c in caveats)
            and row[0] in {r[0] for r in cv.rows}):
        caveats.append(_assumed("age at identification", float(age),
                                f"the source's value for age {row[0]:g}, carried "
                                f"unchanged to {float(age):g}; assumed, not recalculated"))
    return row, digitized, caveats


def _age_basis_of(cv, age, row, caveats) -> tuple:
    """(_lo_hi, age basis): the printed ages an interpolated row lies between (noted among the caveats), and the value's age basis."""
    printed_ages = {r[0] for r in cv.rows}
    _lo_hi = None
    if row[0] not in printed_ages:
        lo = max(a for a in printed_ages if a <= row[0])
        hi = min(a for a in printed_ages if a >= row[0])
        _lo_hi = (lo, hi)
        caveats.append(_assumed("interpolated between the source's rows",
                                row[0], (f"linear in QALY and cost between this engine's runs of the source's model at ages {lo:g} and "
                                         f"{hi:g} ({cv.source}); the source prints no value at {row[0]:g}" if cv.engine_built else
                                         f"linear in QALY and cost between the source's "
                                         f"values at ages {lo:g} and {hi:g} ({cv.source}); the source "
                                         f"reports no value at {row[0]:g}")))
    if age is None:
        _age_basis = {"class": "TRANSFERRED", "source_age": row[0],
                      "note": f"age not observed: the source's value for age {row[0]:g}"}
    elif (cv.recomputed_at_age and _lo_hi is None and float(row[0]) == float(age)
          and (float(age) not in cv.source_ages or cv.engine_built)):
        # an engine-built row is the engine's run of the source's model at EVERY age it prints, the source's own age included (R4 M1,
        # 2026-10-24: the HFE row at 30 said "reported for age 30", and the source prints no per-carrier result at any age)
        _age_basis = {"class": "RECOMPUTED", "source_age": row[0],
                      "note": (f"recomputed by the engine's model at age {float(age):g} from the published inputs "
                               + ("(the source prints no per-carrier result at any age)" if float(age) in cv.source_ages else
                                  "(the source's own result is for another age)"))}
    elif _lo_hi is not None:
        _age_basis = {"class": "INTERPOLATED", "source_age": list(_lo_hi),
                      "note": ((f"interpolated between this engine's runs of the source's model at ages {_lo_hi[0]:g} "
                                f"and {_lo_hi[1]:g}; the source prints no value at {float(age):g}") if cv.engine_built else
                               (f"interpolated between the source's values at ages {_lo_hi[0]:g} "
                                f"and {_lo_hi[1]:g}; the source reports no value at {float(age):g}"))}
    elif float(row[0]) == float(age):
        _age_basis = {"class": "AGE_SPECIFIC", "source_age": row[0],
                      "note": f"reported for age {float(age):g}"}
    else:
        _age_basis = {"class": "TRANSFERRED", "source_age": row[0],
                      "note": (f"the source's value for age {row[0]:g}, carried unchanged to "
                               f"{float(age):g}; assumed, not recalculated")}
    return _lo_hi, _age_basis


def _figure_read_caveats(cv, row, digitized, caveats) -> None:
    """The caveats on a value read from the source's figure, and on a cost held at the test price at such an age."""
    if digitized or row[0] in cv.digitized_ages:
        # THE SOURCE'S OWN FIGURE, READ (2026-09-26): a value digitized
        # from the source's published figure (documented in
        # research/supplements_by_age.md) is the source's estimate with a
        # reading error, not an engine assumption. It was tiered as an
        # assumption, which held a source-derived value to a stricter
        # standard than a printed one for no reason in the evidence.
        caveats.append(_cited("value read from the source's figure", row[0],
                              cv.source, "read from the source's figure; reading "
                              "uncertainty about +/-10% of the plotted value",
                              tier=TIER_DERIVED))
        # THE COST AT A READ AGE IS NOT READ (review 2026-09-28): Spencer
        # 2022's Figure 3 plots the ICER by age; QALYs and costs are printed
        # only at 20 and 35 (Table 2). Where the row holds the cost at the
        # test price, that is an assumption about the unprinted age.
        if cv.test_cost and abs(float(row[2]) - float(cv.test_cost)) < 1e-9:
            caveats.append(_assumed(
                "cost per person screened at this age", float(row[2]),
                "not printed at this age: held at the test price, as at the "
                "source's printed ages; the QALY gain is that cost over the "
                "ICER read from the figure"))


class _CarrierTerms(NamedTuple):
    """A fired value's terms: its value and inputs, health and cost terms, value by age, year-by-year trace, scenario value."""
    per: float
    inputs: list
    health: dict | None
    by_age: list | None
    trace: dict | None
    scen: float | None


def _carrier_value_terms(cv, row, caveats, *, wtp, age, _cn_input, _lo_hi) -> _CarrierTerms:
    """The value at the row and its inputs, its health and cost terms reported apart, the value by age and trace, the scenario value."""
    per, inputs = _carrier_value(cv, row, wtp)
    if _cn_input is not None:
        inputs = list(inputs) + [_cn_input]
    if any(c.name == "cost per person screened at this age" for c in caveats):
        # ONE TIER FOR ONE NUMBER (review 2026-09-28): at a read age the
        # held cost is the assumption stated in the caveats, not a
        # published figure; the "published" copy of it is dropped
        inputs = [i for i in inputs
                  if not i.name.startswith("cost per person screened, age ")]
    health = None
    _by_age, _trace = None, None
    if not cv.per_identified and cv.prevalence:
        # a per-person-screened source, restated per carrier identified:
        # the same terms `_carrier_value` nets, reported apart (2026-09-27)
        health = {"dqaly": round(row[1] / cv.prevalence, 6),
                  "dcost_2019": round((row[2] - cv.test_cost) / cv.prevalence
                                      * price_factor(cv.cost_year), 2),
                  "dly": None}
    if cv.per_identified:
        # the row's own health and cost terms, reported apart from its NMB
        _share = cv.uptake[0] if cv.uptake else 1.0
        _disc = (_BENNETTE_COUNSEL * price_factor(2013)
                 if cv.charges_disclosure else 0.0)
        _ly = dict(cv.ly_rows).get(row[0]) if cv.ly_rows else None
        health = {"dqaly": round(_share * row[1], 6),
                  "dcost_2019": round(_share * row[2] * price_factor(cv.cost_year)
                                      + _disc, 2),
                  "dly": None if _ly is None else round(_share * _ly, 6)}
        if cv.recomputed_at_age:
            # THE VALUE BY AGE AT IDENTIFICATION (the model is run at every age): the series for the value-by-age chart, and, at
            # the person's own age, the model's year-by-year course for the chart of acting against not acting
            _by_age = [[r_[0], round(_carrier_value(cv, r_, wtp)[0], 2)] for r_ in sorted(cv.rows)]
            _trace = (cv.trace_fn(float(age), wtp, price_factor(cv.cost_year), _disc)
                      if cv.trace_fn is not None and age is not None and _lo_hi is None and float(row[0]) == float(age) else None)
    scen = None
    if cv.scenario_rows:
        srow = _scenario_row_at(cv.scenario_rows, row[0])
        scen, _si = _carrier_value(cv, srow, wtp)
    return _CarrierTerms(per, inputs, health, _by_age, _trace, scen)


def _carrier_decision_row(cv, hits, row, caveats, terms, *, age, sx, _cn_ctx, _cn_read, _age_basis) -> dict:
    """The decision row of a fired carrier value: its context, basis and status, age basis, sources, payer cost and terms."""
    per, inputs, health, _by_age, _trace, scen = terms
    # UNRESOLVED SEX IS NOT A WOMAN (release gate 2026-09-26): a value the
    # source gives for one sex is shown as conditional on that sex, never
    # priced for a person whose sex this input does not resolve.
    _sex_ctx = ""
    if cv.sex == "female" and not sx.startswith("f"):
        _sex_ctx = ("the person is female (sex is not resolved from this "
                    "input; the source models women)")
    if cv.sex == "male" and not sx.startswith("m"):
        _sex_ctx = ("the person is male (sex is not resolved from this "
                    "input; the source's value is for men)")
    # THE VALUE'S OWN CAVEATS (review 2026-09-28): the value "if identified
    # at the source row's age" is limited by what limits the value (a held
    # cost, a source population), not by the person's age
    _value_caveats = [c for c in caveats if c.name not in (
        "age stated, not observed", "age at identification", "age not observed")]
    if_basis = basis_of(list(inputs) + _value_caveats, declared=BASIS_DERIVED)
    return {"decision": cv.key, "label": cv.label,
            "model_basis": model_basis(cv),
            "penetrance_basis": cv.penetrance_basis,
            "penetrance_ref": cv.penetrance_ref,
            "conditional_context": (cv.conditional_context if _cn_ctx is None else _cn_ctx) or _sex_ctx,
            **({"copy_number": _cn_read} if _cn_read else {}),
            "decision_key": cv.decision_key,
            "strategy": cv.strategy or cv.decision_key,
            "genes": sorted(g for r in hits for g in _genes(r)
                            if g in cv.genes),
            **_lynch_comparison_field(cv, hits),
            "basis": basis_of(inputs + caveats, declared=BASIS_DERIVED),
            "exposure": 1.0, "nmb": round(per, 2),
            "value_if_exposed": round(per, 2),
            "if_exposed_basis": if_basis,
            "if_exposed_status": status_of(if_basis, list(inputs) + _value_caveats, per),
            "if_exposed_label": f"if identified at {row[0]:g}",
            "age_at_identification": row[0],
            "age_basis": dict(_age_basis, assumed_age=age),
            "sources": [cv.source] + [f"{c[1]} <{c[2]}>" for c in cv.citations], "note": cv.note,
            **({"perspective": cv.perspective, "payer_cost": round(cv.payer_cost * price_factor(cv.cost_year), 2),
                "payer_cost_note": "borne by the insurer under assumed full coverage; not charged to the person",
                # THE SAME ROW AT FULL COST (review 2026-10-09, F1): the person's value
                # less the insurer's cost, both in the price year (D-038). Displayed beside the person's
                # value on every surface; never a value, an addend or a total of its own
                "nmb_full_cost": round(per - cv.payer_cost * price_factor(cv.cost_year), 2),
                **({"headline_refused": NOT_HEADLINED_REASON} if cv.key in NOT_HEADLINED else {}),
                "citations": [{"id": c[0], "label": c[1], "url": c[2]} for c in cv.citations]}
               if cv.payer_cost is not None else {}),
            **({"health": health} if health else {}),
            **({"by_age": _by_age} if _by_age else {}),
            **({"trace": _trace} if _trace else {}),
            **({"scenario_value": round(scen, 2),
                "scenario_assumption": cv.scenario_assumption,
                **({"scenario_not_defensible": cv.scenario_not_defensible} if cv.scenario_not_defensible else {})}
               if scen is not None else {}),
            "inputs": [i.as_dict() for i in inputs + caveats]}


def _relatives_cascade(cv, row, caveats, *, age, wtp, _age_basis, others) -> None:
    """The relatives' cascade value at the carrier row's age, where the source models one, added to the other beneficiaries."""
    casc = [c for c in cv.cascade if c[0] == row[0]]
    if casc:
        _a, cq, cc = casc[0]
        val = (cq / cv.prevalence) * wtp - (cc / cv.prevalence) * price_factor(
            cv.cost_year)
        ci = [_cited("relatives' QALYs per person screened (cascade)", cq,
                     cv.source, _printed_ref(cv), tier=TIER_DERIVED),
              _cited("relatives' cost per person screened (cascade)", cc,
                     cv.source, unit="usd"),
              _cited("carrier prevalence in the model", cv.prevalence,
                     cv.source), *_price_input(cv.cost_year),
              # read at the carrier's age at identification, with the
              # same age caveat as the carrier row it comes from
              *[c for c in caveats if c.name in ("age at identification",
                                                  "age not observed")],
              *_stated_age(age)]
        cb = basis_of(ci, declared=BASIS_DERIVED)
        others.append({"key": f"{cv.key}_cascade",
                       "label": f"{cv.label}: cascade testing of relatives",
                       "beneficiary": "first-degree relatives",
                       "value": round(val, 2), "basis": cb,
                       "status": status_of(cb, ci, val),
                       "age_basis": dict(_age_basis, assumed_age=age),
                       "sources": [cv.source],
                       # per carrier found: the components of the value
                       "health": {"dqaly": round(cq / cv.prevalence, 6),
                                  "dcost_2019": round(cc / cv.prevalence
                                                      * price_factor(cv.cost_year), 2),
                                  "dly": None},
                       "inputs": [i.as_dict() for i in ci]})


def held_rows(disease_rows, *, wtp: float, sex, age, current=frozenset(), labs=None) -> list[dict]:
    """HELD MODELS BESIDE THEIR REASON (project, 2026-10-31: "the results show both the estimated/calculated results and the not clinically
    supported message appear side by side"). Each held registry model this genome's findings fire, read and valued as a priced row is
    (the same genes, states, tokens and price year), for a result at birth: the age every registry model is built for.

    Display only. The rows come from a separate `carrier_rows` pass over HELD_VALUES; they are never decisions, terms of a total,
    routed findings or headlines, and the modeled total carries them only as `held_values`."""
    fired = carrier_rows(disease_rows, wtp=wtp, sex=sex, age=0.0, current=current, labs=labs, values=HELD_VALUES)[0]
    held = {cv.key: cv for cv in HELD_VALUES}
    out = []
    for d in fired:
        cv = held.get(str(d.get("decision") or ""))
        if cv is None:
            continue
        out.append({"decision": cv.key, "label": d["label"], "genes": d["genes"], "held_reason": cv.held_reason,
                    "value_to_person": d["nmb"], "nmb_full_cost": d.get("nmb_full_cost"), "payer_cost": d.get("payer_cost"),
                    "valued_at": "a result at birth",
                    # a person older than the model's window: the at-birth figure is a reference, as for a withheld priced row
                    **({"age_note": f"this person is {float(age):g}; the model values a child up to {cv.max_age:g}, so the figure "
                                     "is a reference for a result at birth"}
                       if age is not None and cv.max_age is not None and float(age) > cv.max_age else {}),
                    "summed": False, "sources": d.get("sources") or [], "inputs": d.get("inputs") or []})
    return out


_LYNCH_GENES = ("MLH1", "MSH2", "MSH6", "PMS2")


def _lynch_comparison_field(cv: CarrierValue, hits) -> dict:
    """The published-strategy comparisons (Kastrinos 2021) carried beside a colorectal-surveillance decision for a Lynch gene: a different
    question from the decision's own, so a labeled block on the record, never its value."""
    if cv.decision_key != "colorectal_surveillance" or cv.conditional_context:
        return {}
    gs = sorted({g for r in hits for g in _genes(r) if g in cv.genes and g in _LYNCH_GENES})
    if not gs:
        return {}
    c = lynch_published_strategy_comparison(gs[0])
    return {"published_strategy_comparison": c} if c else {}


_CN_REFUSED = object()
_CN_METHOD = "Chen 2020, PMID 32066871: SMN1 copy number from genome sequencing at eight SMN1/SMN2 differentiating sites"


def _copy_number_gate(cv: CarrierValue, hits) -> tuple:
    """(context, input, reading) for a value with a dosage gate, from the copy-number call carried on its rows (econ.value_of_information
    copies it from the clinical-variants result). context None = the value's own conditional_context applies (no gate, or no call read);
    "" = the call establishes the branch, so the value is priced in the totals with `input` recording the call; _CN_REFUSED = the call
    excludes the branch, and `input` is the reason (ZERO_DECISION_DELTA: beyond newborn screening the result changes no care)."""
    if not cv.copy_number_gate:
        return None, None, None
    gene, want = cv.copy_number_gate[0], int(cv.copy_number_gate[1])
    read = next((dict(r["copy_number"]) for r in hits if gene in _genes(r) and r.get("copy_number")), None)
    if read is None:
        return None, None, None
    caller = str(read.get("caller") or "copy-number caller")
    n = read.get("copies")
    if n is None:
        return ((cv.conditional_context + "; " if cv.conditional_context else "")
                + f"the {caller} output was read but made no {gene} copy-number call (its differentiating sites did not agree)"), None, read
    n = int(n)
    if n == want:
        return "", _cited(f"{gene} copy number called by the {caller}", n,
                          f"{caller} output for this sample ({read.get('file_format', '')}); method {_CN_METHOD}",
                          tier=TIER_DERIVED, unit="copies"), read
    if n == 0:
        why = (f"Valued at zero for this decision: the {caller} called {gene} copy number 0 (no {gene} copy). That is the homozygous-deletion "
               "genotype of most SMA, which exon-7 newborn screening detects, not the deletion/point-mutation genotype this value prices; a point-mutation call "
               f"with no {gene} copy present is a paralog (SMN2) read. The copy-number call is itself a result to confirm clinically.")
    else:
        why = (f"Valued at zero for this decision: the {caller} called {gene} copy number {n}, so a second {gene} allele is present and the genotype this value "
               f"prices (one {gene} copy, the other allele deleted) is excluded; the point-mutation allele is a carrier finding"
               + (" (the caller also reports a two-copy haplotype, so both copies sit on one chromosome: at most one carries the called "
                  "allele and the child still has a copy without it)" if read.get("smn1_duplication") else "") + ".")
    return _CN_REFUSED, why, read


#: Typed states that decide a row's fate BEFORE any gene routing: one gene
#: can mean two findings (GBA: a Parkinson's susceptibility allele, or a
#: recessive Gaucher carrier whose value belongs to a prospective child).
_TYPED_FIRST_STATES = frozenset({"recessive_carrier", "modifier_allele"})


def _reads_carrier_state(r: dict, age=None) -> bool:
    """A recessive-carrier row of a gene that has a carrier-state value (states == {recessive_carrier}, the SMA registry value) at an
    age that value covers: an adult carrier's value belongs to a prospective child, so outside the value's ages the row stays typed-first."""
    return (str(r.get("clinical_state") or "") == "recessive_carrier"
            and bool(_genes(r) & {g for c in CARRIER_VALUES if c.states == frozenset({"recessive_carrier"})
                                  and _cv_within(c, age) for g in c.genes}))


def _typed_first(r: dict) -> bool:
    return (str(r.get("clinical_state") or "") in _TYPED_FIRST_STATES
            or str(r.get("econ_status") or "") == "econ_duplicate_pathway")


#: Typed states that are NOT a pathogenic dominant carrier (audit C3): the
#: producer emits them precisely so these alleles are not priced as one. An
#: empty state is the curated ACMG / actionable-ClinVar path (pathogenic).
_NOT_PATHOGENIC = {"dominant_risk_het", "susceptibility_allele",
                   "compound_het_candidate", "uncertain", "recessive_carrier",
                   "modifier_allele", "benign", "likely_benign"}
#: ALLOWLIST (audit round 2): the only states a dominant carrier value or a
#: decision may be read from. Empty = the curated ACMG / actionable-ClinVar
#: path, pathogenic by construction; anything else fails closed.
_CARRIER_STATES = {"", "dominant_pathogenic_het", "pathogenic",
                   "likely_pathogenic"}
_DECISION_STATES = _CARRIER_STATES | {"recessive_affected"}


def _state(r: dict) -> str:
    """The typed state; a computational prediction is its own state whatever
    the row says (audit round 4)."""
    if r.get("predictor_ppv") is not None or str(
            r.get("pathogenicity_basis") or "") == "predicted":
        return "predicted_pathogenic"
    return str(r.get("clinical_state") or "").strip().lower()
#: Identity states under which a row may carry value (audit C2, 2026-09-26).
_IDENTITY_OK = {"", "identity_verified"}


_PENDING = "econ_needs_state_specific_pathway"
#: Genes shared by several conditions: their row must name the condition a
#: condition-specific value is for (SCN5A: long QT or Brugada; DSP: ARVC or
#: dilated cardiomyopathy). Production ClinVar rows never name one, so for
#: other genes the gene itself decides (audit round 3).
_SHARED_GENES = frozenset({"SCN5A", "DSP", "ABCC8", "KCNJ11", "SCN1A", "HBB", "RET", "MYBPC3", "MYH7"})


#: ClinVar molecular consequences (MC, Sequence Ontology names) that remove
#: or truncate the protein: such an allele cannot be gain-of-function
_LOF_CONSEQUENCES = frozenset({"nonsense", "stop_gained", "frameshift_variant", "splice_acceptor_variant",
                               "splice_donor_variant", "initiator_codon_variant", "start_lost"})


def _has_allele_detail(r: dict) -> bool:
    """Whether the record says anything about WHICH allele it is: a ClinVar molecular consequence, or both VCF alleles."""
    return bool(str(r.get("mc") or "").strip()) or bool(str(r.get("ref") or "").strip() and str(r.get("alt") or "").strip())


def _loss_of_function(r: dict) -> bool:
    """ClinVar names a truncating consequence for the allele (any transcript),
    or its VCF alleles change the length by a non-multiple of three. The
    length rule also refuses intronic and UTR indels: the error is toward no
    value. A table distilled before the mc column has only the length rule,
    so a nonsense or splice SNV is caught only on a re-distilled table."""
    if _LOF_CONSEQUENCES & {t.strip() for t in str(r.get("mc") or "").split(",")}:
        return True
    ref, alt = str(r.get("ref") or ""), str(r.get("alt") or "")
    return bool(ref and alt) and (len(alt) - len(ref)) % 3 != 0


def _lof_evidence(r: dict) -> bool:
    """POSITIVE evidence that the allele truncates the protein (for `lof_only`). A non-empty ClinVar MC decides: it must name a truncating
    consequence (any transcript), so an intronic indel (c.609+4del, MC intron_variant) or a missense record is refused whatever its VCF alleles
    do. Only when the MC is empty does the VCF length rule apply (a length change that is not a multiple of three). Compare `_loss_of_function`,
    which also lets the length rule override a non-truncating MC: right for a row that REFUSES loss of function (activating_only: the error is
    toward no value), wrong for a row that REQUIRES it."""
    mc = {t.strip() for t in str(r.get("mc") or "").split(",") if t.strip()}
    if mc:
        return bool(_LOF_CONSEQUENCES & mc)
    ref, alt = str(r.get("ref") or ""), str(r.get("alt") or "")
    return bool(ref and alt) and (len(alt) - len(ref)) % 3 != 0


def allele_key(chrom, pos, ref, alt) -> str:
    """Normalized "chrom-pos-ref-alt" (no 'chr', shared leading/trailing bases trimmed), the key of the allele gates."""
    c = str(chrom or "").removeprefix("chr")
    try:
        p = int(pos)
    except (TypeError, ValueError):
        return ""
    ref, alt = str(ref or ""), str(alt or "")
    while len(ref) > 1 and len(alt) > 1 and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        ref, alt, p = ref[1:], alt[1:], p + 1
    return f"{c}-{p}-{ref}-{alt}" if c and ref and alt else ""


def _allele_gate(cv, r: dict) -> bool:
    """The value's allele gates (see CarrierValue.allele_exclude / allele_include) on the alleles this finding carries."""
    if not (cv.allele_exclude or cv.allele_include):
        return True
    alleles = r.get("clinvar_alleles") or [r]
    keys = [allele_key(a.get("chrom"), a.get("pos"), a.get("ref"), a.get("alt")) for a in alleles]
    if cv.allele_include and not any(k and k in cv.allele_include for k in keys):
        return False
    if cv.allele_exclude:
        hit = [k in cv.allele_exclude for k in keys if k]
        if cv.states == frozenset({"recessive_affected"}):
            return not any(hit)                 # a recessive genotype with any non-branch allele is not the branch
        return not hit or not all(hit)          # a dominant finding fires unless every allele it carries is excluded
    return True


def _null_genotype(r: dict) -> bool:
    """Every allele of a recessive genotype is null (for `null_genotype_only`): each allele the row carries has positive evidence of
    truncation, and a row that is not homozygous names at least two alleles."""
    alleles = [{**r, "ref": a.get("ref", ""), "alt": a.get("alt", ""), "mc": a.get("mc", "")} for a in (r.get("clinvar_alleles") or [])] or [r]
    if not all(_lof_evidence(a) for a in alleles):
        return False
    return str(r.get("zygosity") or "") == "homozygous" or len(alleles) >= 2


def _identity_ok(r: dict) -> bool:
    from econ.pathways.pathway import identity_permits_value
    st = r.get("identity_status")
    return st in (None, "") or bool(identity_permits_value(st))


#: HARD refusals: the finding may not carry value by ANY route (audit round
#: 3, 2026-09-26). Everything else the producer refuses -- "cea-refuted",
#: "actionable-unvalued", "source-genre-mismatch", a missing parameter --
#: refuses the GENERIC estimate, which a decision or carrier value exists to
#: replace, so it does not block them.
_HARD_BASES = {"hypothetical", "signal-only", "eligibility-refused",
               "not-valued-by-policy"}
#: bases that say the row is not a finding of this person at all
_NOT_A_FINDING_BASES = {"hypothetical", "signal-only"}
_HARD_STATUSES = {"econ_identity_not_verified", "econ_not_actionable",
                  "econ_not_actionable_at_this_genotype",
                  "econ_excluded_by_policy", "econ_duplicate_pathway",
                  "econ_unmodeled_pending_evidence"}


def _refused(r: dict) -> bool:
    """A row the producer refused outright (identity, hypothetical panel,
    signal-only, eligibility, policy, not actionable, duplicate)."""
    if not _identity_ok(r):
        return True
    if str(r.get("registry_basis") or "") in _HARD_BASES:
        return True
    status = str(getattr(r.get("econ_status"), "value", r.get("econ_status")) or "")
    return status in _HARD_STATUSES


def _txt_up(r: dict) -> str:
    return " ".join(str(r.get(k) or "") for k in
                    ("label", "finding", "variant", "hgvs", "rsid")).upper()


_NO_CHANGE_ONLY_IF = {
    "CHEK2": lambda r: any(t in _txt_up(r) for t in (
        "I157T", "ILE157THR", "C.470T>C", "RS17879961")),
    "GBA": lambda r: str(r.get("clinical_state") or "") != "recessive_affected",
    "GBA1": lambda r: str(r.get("clinical_state") or "") != "recessive_affected",
}


#: Carrier phenotypes by gene (regular expressions on lower-cased text).
_ACTIONABLE_PHENOTYPE = {
    "CYP2C19": {"pos": (r"\bpoor\b", r"\bintermediate\b", r"\((pm|im)\)",
                        r"loss[- ]of[- ]function"),
                "neg": ("ultrarapid", "ultra-rapid", "rapid", "increased",
                        "indeterminate")},
    "DPYD": {"pos": (r"\bpoor\b", r"\bintermediate\b", r"decreased",
                     r"reduced", r"deficien"),
             "neg": ("normal metabolizer", "indeterminate")},
    "HLA-B*58:01": {"pos": (r"positive", r"carrier", r"\bpresent\b",
                            r"(?<!not )detected"),
                    "neg": ("negative", "absent", "not detected")},
    "HLA-B*57:01": {"pos": (r"positive", r"carrier", r"\bpresent\b",
                            r"(?<!not )detected"),
                    "neg": ("negative", "absent", "not detected")},
    "HLA-B*15:02": {"pos": (r"positive", r"carrier", r"\bpresent\b",
                            r"(?<!not )detected"),
                    "neg": ("negative", "absent", "not detected")},
    # CPIC tacrolimus (2015): an EXPRESSOR (*1 carrier) starts at 1.5-2x the
    # dose; a non-expressor (*3/*3, the common genotype) at the standard
    # dose, so the finding changes nothing (2026-09-27: twelve cohort
    # non-expressors were valued as the trial's measured null)
    "CYP3A5": {"pos": (r"\bintermediate\b", r"\bextensive\b", r"\bnormal\b",
                       r"(?<!non-)expressor", r"\((im|nm|em)\)"),
               "neg": ("non-expressor", "nonexpressor", "(pm)", "poor")},
    # DPWG irinotecan (vendored cpic_data/PA166104951.json): *1/*28 "NO
    # action is needed"; a poor metabolizer (*28/*28) starts at a lower dose
    "UGT1A1": {"pos": (r"\bpoor\b", r"\(pm", r"\*28/\*28"),
               "neg": ("intermediate", "(im)", "normal")},
}
#: Phenotype words that mean the row's genotype is NOT the actionable one
#: the source's carrier share describes, by gene.
_NON_ACTIONABLE_PHENOTYPE = {
    "CYP2C19": ("rapid", "ultrarapid", "ultra-rapid", "normal", "extensive"),
    "DPYD": ("normal",),
    "HLA-B*58:01": ("negative", "absent", "not detected"),
    "HLA-B*57:01": ("negative", "absent", "not detected"),
    "HLA-B*15:02": ("negative", "absent", "not detected"),
}


def _non_actionable_phenotype(r: dict) -> bool:
    """ALLOWLIST (audit round 2): for a gene whose decision is valued per
    carrier, the row must name the carrier phenotype; anything else (UM,
    *17/*17, increased function, indeterminate, normal) fails closed."""
    import re as _re
    text = " ".join(str(r.get(k) or "") for k in
                    ("phenotype", "finding", "label")).lower()
    for g in _genes(r):
        if g not in _ACTIONABLE_PHENOTYPE:
            continue
        neg = _ACTIONABLE_PHENOTYPE[g].get("neg", ())
        if any(w in text for w in neg):
            return True
        return not any(_re.search(w, text) for w in _ACTIONABLE_PHENOTYPE[g]["pos"])
    return False


#: PGx calls a SNV/indel callset cannot resolve (2026-09-26). Refused BEFORE
#: any pricer sees them, each with its reason; never a silent drop.
EXCL_CYP2D6_CNV = ("CYP2D6 copy number not assessed: a SNV/indel callset cannot "
                   "see the *5 deletion or gene duplications (the CYP2D7 "
                   "pseudogene region), so this call is technically unresolved; "
                   "only a poor-metabolizer call from two no-function alleles, "
                   "which neither changes, is kept")
EXCL_UGT1A1_TAG_ONLY = (
    "UGT1A1 phenotype not resolved by this input: the panel reads rs887829 (*80), a tag in linkage "
    "disequilibrium with the *28/*37 promoter repeat, and CPIC assigns an unknown function to *80 itself "
    "and no phenotype to a diplotype carrying it. The report states the phenotype the tag implies and how "
    "often the tag is right, labeled an estimate; no dollar value is booked on an inferred genotype")
EXCL_WARFARIN_PARTIAL = ("warfarin dosing needs both CYP2C9 and VKORC1 called; "
                         "{missing} is not called in this input, so the "
                         "warfarin decision is not priced")


CODE_PEDIATRIC_PGX = "EXCL_PEDIATRIC_ECON_NOT_ESTABLISHED"
EXCL_CYP2D6_CHILD = (
    "Actionable finding; no economic value is established for a child. "
    "CYP2D6 guidance exists for children (CPIC atomoxetine dosing for poor "
    "metabolizers; codeine and tramadol are contraindicated under 12 "
    "regardless of genotype), but no economic evaluation of genotype-guided "
    "prescribing in children was found, and the registered decisions model "
    "adults (the opioid null is for ages 40-64). A value is not computed "
    "rather than carried from adults; any value depends on a future drug "
    "exposure that is not established.")


def technically_unresolved_pgx(rows, pgx_called=None, age=None
                               ) -> tuple[list[dict], list[dict]]:
    """(rows kept, exclusions) for PGx rows the input cannot resolve.

    `pgx_called`: the genes the PGx caller typed. The producer merges the
    warfarin genes into ONE row keyed on the drug, so only the caller's own
    list can say whether VKORC1 and CYP2C9 were both called; when it is not
    supplied, the rows present stand in for it."""
    rows = list(rows or ())
    kept, excl = [], []
    def _pheno(r):
        return " ".join(str(r.get(k) or "") for k in ("phenotype", "finding", "label")).lower()
    for r in rows:
        if ("CYP2D6" in _genes(r) and not _awareness_row(r)
                and age is not None and float(age) < PEDIATRIC_MAX_AGE):
            excl.append({"label": str(r.get("label") or r.get("finding") or "CYP2D6"),
                         "reason": EXCL_CYP2D6_CHILD, "code": CODE_PEDIATRIC_PGX,
                         "genes": ["CYP2D6"],
                         "method": "ACTIONABLE_FINDING_NO_ECONOMIC_ANCHOR"})
            continue
        if "CYP2D6" in _genes(r) and not _awareness_row(r) and (
                "poor" not in _pheno(r) and "(pm)" not in _pheno(r)):
            excl.append({"label": str(r.get("label") or r.get("finding") or "CYP2D6"),
                         "reason": EXCL_CYP2D6_CNV})
            continue
        # E-455: a UGT1A1 call that rests on the *80 tag is stated as unresolved, never priced as a measured
        # poor metabolizer and never dropped without its reason.
        if ("UGT1A1" in _genes(r) and not _awareness_row(r)
                and "indeterminate" in _pheno(r)):
            excl.append({"label": str(r.get("label") or r.get("finding") or "UGT1A1"),
                         "reason": EXCL_UGT1A1_TAG_ONLY, "genes": ["UGT1A1"],
                         **({"shown_values": r["shown_values"]} if r.get("shown_values") else {})})
            continue
        kept.append(r)
    have = ({g for g in (pgx_called or ()) if g in ("CYP2C9", "VKORC1")}
            if pgx_called is not None else
            {g for r in kept for g in _genes(r) & {"CYP2C9", "VKORC1"}})
    if len(have) == 1:
        missing = ({"CYP2C9", "VKORC1"} - have).pop()
        out = []
        for r in kept:
            if _genes(r) & have and not (_genes(r) - {"CYP2C9", "VKORC1", "CYP4F2"}):
                excl.append({"label": str(r.get("label") or r.get("finding") or ""),
                             "reason": EXCL_WARFARIN_PARTIAL.format(missing=missing)})
                continue
            out.append(r)
        kept = out
    return kept, excl


def _awareness_row(r: dict) -> bool:
    """A wellness/risk-AWARENESS row (e.g. the detox table's "NAT2 slow
    acetylator -- occupational cancer risk awareness") is not a
    pharmacogenomic call. It rode the gene key into GENE_DECISIONS and priced
    NAT2-guided isoniazid dosing in 27 of 27 public genomes whose NAT2 was
    never called by the PGx module (2026-09-26); only a PGx finding may
    route a drug decision."""
    pid = str(r.get("economic_pathway_id") or r.get("pathway_id") or "").lower()
    text = " ".join(str(r.get(k) or "") for k in ("finding", "label")).lower()
    return pid.startswith(("detox:", "wellness:")) or "risk awareness" in text


#: Vitamin K antagonists named by the top-drug screen that are not marketed
#: in the US (never FDA-approved): no US prescribing decision exists.
NOT_US_MARKETED = frozenset({"acenocoumarol", "phenprocoumon"})

#: Guideline actions for a phenotype the priced decision does not route,
#: keyed (gene, drug): read from the CPIC annotation in cpic_data.
#: NOT A MEASURED NULL FOR A CARRIER (review 2026-09-28). A decision whose
#: only trial answers "genotype everyone" (an intention-to-treat null over a
#: population mostly of non-carriers) has no measured effect for a known
#: carrier -- the rule TOPIC already applies. It is actionable, and the value
#: for a carrier is not estimated.
NOT_A_CARRIER_NULL: dict[str, str] = {
    "statin_slco1b1": (
        "actionable finding with no economic anchor yet: the CPIC statin "
        "guideline (Cooper-DeHoff 2022, PMID 35152405) adjusts the statin and "
        "dose for decreased or poor SLCO1B1 function. The only randomized trial "
        "of SLCO1B1-guided prescribing (I-PICC, PMID 33270123) tested LDL-C "
        "non-inferiority across all randomized patients, most of them "
        "non-carriers; it is not a measured null for a carrier, and no "
        "cost-utility estimate of the myopathy it averts exists"),
}

#: A DECISION WHOSE ECONOMIC EVIDENCE DOES NOT REACH ONE OF ITS GENES
#: (release pass 3, 2026-09-28). The decision stays priced for the genes its
#: evidence tested; a genome whose only finding on it is this gene is
#: actionable and unquantified, with the reason. NUDT15: TOPIC genotyped TPMT
#: only (TPMT*2, *3A, *3C), so its NUDT15 carriers were dosed as controls; the
#: only US economic evaluation that includes NUDT15 (Fuerte 2025) is a
#: 16-week budget impact analysis in pediatric ALL, both genes combined; the
#: UK cost-utility model (Roberts 2025) is per patient tested. A named
#: transfer was not enough (project, 2026-09-28): the transfer is not defensible.
NOT_ESTABLISHED_FOR_GENE: dict[tuple[str, str], str] = {
    ("thiopurine", "NUDT15"): (
        "actionable finding with no economic anchor for this gene: the "
        "trial-based economic evidence for genotype-guided thiopurine dosing "
        "(TOPIC, PMID 26072396; its cost-effectiveness analysis, PMID 30698675) "
        "genotyped TPMT only, so its per-carrier value is not transferred to a "
        "NUDT15 carrier. The US economic evaluation that includes NUDT15 found in the "
        "literature for this report (Fuerte 2025, PMID 39470342) is a 16-week budget impact analysis of "
        "preemptive TPMT and NUDT15 testing in children with acute lymphoblastic "
        "leukemia, the two genes combined, and a UK cost-utility model (Roberts "
        "2025, PMID 40548539) values testing per patient tested; neither gives an "
        "adult carrier's value. CPIC doses NUDT15 intermediate metabolizers with "
        "reduced starting doses, as it does TPMT"),
    # THE ALLOPURINOL MODEL IS STRATUM-BLIND, SO IT BOOKS NOTHING IN A PERSON'S TOTAL: the NUDT15 rule again ("an effect no one measured books nothing"), applied on the coordinator's
    # call of 24 November 2026 under the standing delegation.
    # It prices every carrier from the one published stratum that is lowest (White and Hispanic: Jutkowitz 2017, Table 2, "ancestry is not modeled"), but the source is
    # stratified by ancestry at source, so a carrier of another ancestry is valued on a figure that was not measured for them. The findings row of the HLA producer values the
    # carrier inside the person's own published stratum, when the ancestry was observed (`econ/pathways/pgx/hla_b5801_strata.py`), and is not credited to a total; the allopurinol
    # model books nothing until it takes the person's stratum; the finding says why, in the exclusion list and the monetization queue. The model itself stays in DECISIONS (its ranges
    # and its source context are still audited), it just never reaches a person's total.
    ("allopurinol", "HLA-B*58:01"): (
        "actionable finding with no economic anchor for a person of unknown ancestry: the only US economic evaluation (Jutkowitz 2017, PMID 27916277) is stratified by "
        "ancestry at source, and the allopurinol model prices every carrier from its lowest stratum (White and Hispanic; ancestry is not modeled), so a carrier of any other "
        "ancestry would be valued on a figure that was not measured for them. The HLA finding row values the carrier inside the person's published ancestry stratum when "
        "the ancestry was observed, and that figure is not added to this total. Allopurinol avoidance for a carrier is guideline-directed (CPIC, PMID 23232549 and 26094938)"),
}

#: PERSON-LEVEL APPLICABILITY OF A DRUG DECISION (closure pass, 2026-09-28).
#: A value averaged over everyone tested (a testing strategy) is not a
#: personal genomic value unless a defensible genotype-level decomposition
#: exists (project, 2026-09-28). Each entry: the decision's source estimand;
#: the person-level outcome, by phenotype where the guideline differs; and the
#: source's own per-patient-tested figures, shown only in the testing-strategy
#: ledger (never a total, never a headline). Consulted before model selection,
#: so a removed row enters no selection record. Outcomes:
#:   NO_CHANGE     $0 for the person: the guideline, or current standard care,
#:                 leaves the modeled decision unchanged for this genotype
#:   UNQUANTIFIED  actionable (the guideline changes care), but no evidence
#:                 values the change for this genotype; not $0
APPL_NO_CHANGE, APPL_UNQUANTIFIED = "NO_CHANGE", "UNQUANTIFIED"

_CPIC_SSRI = ("CPIC 2023 SSRI guideline (Bousman 2023, PMID 37032427; vendored PA166127638, "
              "PA166127639)")
_ANTIDEP_IM = (
    "no change in care for this genotype: " + _CPIC_SSRI + " starts a CYP2C19 normal, rapid or "
    "intermediate metabolizer on citalopram, escitalopram or sertraline at the recommended starting "
    "dose, so this genotype does not change the modeled decision; the modeled values (Ghanbarian "
    "2023; PREPARE) are averages per patient tested with a CYP2D6 + CYP2C19 panel, with no result "
    "by genotype, and are shown only as testing-strategy values")
_ANTIDEP_ACT = (
    "actionable finding, person-level value not quantified: {why}; the only economic evaluations "
    "(Ghanbarian 2023; PREPARE) are averages per patient tested with a CYP2D6 + CYP2C19 panel, with "
    "no result by genotype, so no value is estimated for this genotype (shown only as "
    "testing-strategy values)")


def _antidepressant_outcome(ph: dict) -> tuple[str, str]:
    d6, c19 = ph.get("CYP2D6", ""), ph.get("CYP2C19", "")
    if "poor" in d6 or "ultrarapid" in d6:
        return APPL_UNQUANTIFIED, _ANTIDEP_ACT.format(why=(
            "a CYP2D6 poor or ultrarapid metabolizer: " + _CPIC_SSRI + " changes the starting dose "
            "or drug for paroxetine and vortioxetine, and the CPIC tricyclic guideline for "
            "tricyclics (none of them modeled); citalopram is not a CYP2D6 drug"))
    if "poor" in c19 or "ultrarapid" in c19:
        return APPL_UNQUANTIFIED, _ANTIDEP_ACT.format(why=(
            "a CYP2C19 poor or ultrarapid metabolizer: " + _CPIC_SSRI + " recommends considering "
            "an alternative to citalopram or escitalopram"))
    return APPL_NO_CHANGE, _ANTIDEP_IM


PERSON_APPLICABILITY: dict[str, dict] = {
    "antidepressant_long_horizon": {
        "estimand": "per_tested_undecomposable", "outcome": _antidepressant_outcome,
        "guideline_sources": ("PMID 37032427",),
        "testing_strategy": (
            "Ghanbarian 2023 (PMID 37963621): +0.381 QALY and CA$4,926 saved per patient with "
            "moderate-to-severe depression tested with a CYP2D6 + CYP2C19 panel, versus standard "
            "care without testing; Canadian public payer, 20 years, 1.5% discounting; no result by "
            "genotype. Evidence bounding its persistence assumption: " + PRIME_CARE_SUMMARY)},
    "antidepressant_selection": {
        "estimand": "per_tested_undecomposable", "outcome": _antidepressant_outcome,
        "guideline_sources": ("PMID 37032427",),
        "testing_strategy": (
            "PREPARE psychiatry (PMID 38364700) and a pooled meta-analysis (PMID 36111494): "
            "whole-cohort, multi-gene panel comparisons, per patient tested; no result by genotype")},
    "warfarin": {
        "estimand": "per_tested_undecomposable",
        "outcome": lambda ph: (APPL_UNQUANTIFIED, (
            "actionable finding, person-level value not quantified: the CPIC warfarin guideline "
            "(2017, PMID 28198005) gives this CYP2C9/VKORC1 genotype a different starting dose from "
            "the standard dose, but the economic evaluation (Meckley 2010) is an average per "
            "patient starting warfarin, every genotype's dose changed, with no result by genotype, "
            "so no evidence-qualified value is formed for this genotype; a person-level estimate for it, "
            "labeled Estimated and in no total, is shown beside this row when its genes are called, and the "
            "population average is context only (a testing-strategy value)")),
        "testing_strategy": (
            "Meckley 2010 (PMID 20014877): +0.003 QALY and +$162 (2007 USD, the test included) per "
            "patient starting warfarin, genotype-guided versus standard dosing, every genotype; no "
            "result by genotype"),
        "per_tested": (0.003, 162.0, 2007)},
    "irinotecan": {
        "estimand": "per_tested_undecomposable",
        "outcome": lambda ph: (APPL_UNQUANTIFIED, (
            "actionable finding, person-level value not quantified: DPWG starts a UGT1A1 *28/*28 "
            "(poor metabolizer) patient at a reduced irinotecan starting dose, but the economic "
            "evaluation (Butzke 2016) is an average per patient tested whose strategy may also "
            "reduce heterozygotes' doses (for whom DPWG needs no action), with no result for "
            "*28/*28, so no value is estimated for this genotype (shown only as a testing-strategy "
            "value)")),
        "testing_strategy": (
            "Butzke 2016 (PMID 26098842): +0.0002 QALY and EUR 580 saved per patient with "
            "metastatic colorectal cancer tested before irinotecan, versus no testing; German "
            "payer; price year not stated in the abstract (nominal, not restated)")},
    "thiopurine": {
        "estimand": "per_tested_undecomposable",
        "outcome": lambda ph: (APPL_UNQUANTIFIED, (
            "actionable finding, person-level value not quantified: CPIC (2025 update) recommends a "
            "lower than standard thiopurine starting dose for a TPMT intermediate metabolizer; the "
            "trial (TOPIC, PMID 26072396) cut hematological adverse reactions in carriers (RR "
            "0.11), but its cost-effectiveness analysis (Sluiter 2019, PMID 30698675) reports costs "
            "and QALYs only per patient tested and found no difference between carriers and "
            "non-carriers (data not shown), so a per-carrier value divided out of its "
            "noise-dominated per-patient difference is not supportable")),
        "testing_strategy": (
            "TOPIC cost-effectiveness (Sluiter 2019, PMID 30698675): +0.001 QALY (0.302 vs 0.301) "
            "and +EUR 161 per patient from the healthcare perspective (EUR 52 saved from the "
            "societal perspective), EUR 150 genotyping included, 2016 prices, 20 weeks"),
        "per_tested": (0.001, 161.0 * 1.1069, 2016)},
    "abacavir": {
        "estimand": "per_tested_undecomposable", "guideline_sources": ("PMID 24561393",),
        "outcome": lambda ph: (APPL_NO_CHANGE, (
            "no change from current care: US HIV treatment guidelines test HLA-B*57:01 before "
            "abacavir is started, and the CPIC guideline (2014) then recommends against abacavir "
            "for a positive result, so a genome-first finding does not change the decision; the "
            "economic evaluation (Schackman 2008) compared testing with no testing, per patient "
            "tested, and is shown only as a testing-strategy value")),
        "testing_strategy": (
            "Schackman 2008 (PMID 18784465): about +0.0033 QALY and +$42 (2006 USD) per patient "
            "tested before abacavir, versus no testing; the comparator predates universal testing"),
        "per_tested": (0.04 / 12.0, 42.0, 2006)},
}


#: A coding change as the tables and the rows write it: a single-base position and reference (c.7300G), or a deletion or duplication with its span (c.7042_7044delGAG).
#: The deletion form never matched the single-base pattern, so CPIC's in-frame RYR1 deletion left its carrier unquantified (E-841).
_EMHG_TOKEN = r"c\.[0-9_]+(?:del[ACGT]*|dup[ACGT]*|[ACGT])"


def _emhg_key(token: str) -> str:
    """A token as one key: the bases after "del" or "dup" are dropped, so c.7042_7044delGAG and c.7042_7044del name the same change."""
    import re as _re3
    return _re3.sub(r"(del|dup)[ACGT]*$", r"\1", token)


def _emhg_positions() -> frozenset:
    """The RYR1 / CACNA1S alleles CPIC classifies "Malignant Hyperthermia
    associated" (CPIC allele functionality table, CC0: data/cpic_cc0/
    mh_variants.json), as c. position + reference base ("c.7300G").

    NOT THE SAME LIST AS BEFORE. CPIC's current classification rests on
    ClinGen MHS Variant Curation Expert Panel calls (ACMG evidence codes in the
    table's `findings`), not on the EMHG diagnostic list the 2019 guideline
    text names: 84 positions now against 61 scraped from the old annotation,
    so some RYR1 variants move between priced and "no change in care".

    This read the ClinPGx guideline annotation cpic_data/PA166303941.json
    until 2026-10-12, ungated, at import: a ClinPGx file a commercial build may
    not read, and a regex over its whole text that also caught variants the
    text mentions without listing. The in-frame deletion c.7042_7044delGAG has
    no reference base after the position, so it never matches; a person
    carrying it is left unquantified (fail closed), as before."""
    import json as _json
    import os as _os
    import re as _re2
    p = _os.path.join(_os.path.dirname(_os.path.dirname(_os.path.dirname(__file__))), "data", "cpic_cc0", "mh_variants.json")
    try:
        rows = _json.load(open(p)).get("alleles") or []
    except (OSError, ValueError):
        return frozenset()
    return frozenset(_emhg_key(m) for r in rows for m in _re2.findall(_EMHG_TOKEN, str(r.get("allele") or "")))


EMHG_POSITIONS = _emhg_positions()
EMHG_RULE = ("CPIC's malignant hyperthermia guideline (2019, PMID 30499100) designates "
             "susceptibility only for listed RYR1 and CACNA1S variants (at publication, those "
             "the European Malignant Hyperthermia Group lists as diagnostic); this engine uses "
             "CPIC's current allele table, which classifies variants 'Malignant Hyperthermia "
             "associated' from ClinGen MHS expert-panel curation, as that list; a person "
             "negative for those 'should be considered to have uncertain susceptibility'")


def ryr1_emhg_outcome(rows) -> tuple[str, str] | None:
    """None: an EMHG-listed variant is named (the MH value applies).
    Otherwise (outcome, reason): a named non-listed variant is no change in
    care; an unnamed variant is unquantified (fail closed)."""
    import re as _re2
    txt = " ".join(str(r.get(k) or "") for r in rows or () if _genes(r) & {"RYR1", "CACNA1S"}
                   for k in ("label", "finding", "variant", "hgvs", "rsid"))
    named = {_emhg_key(t) for t in _re2.findall(r"c\.[0-9_]+[+\-]?[0-9]*(?:del[ACGT]*|dup[ACGT]*|[ACGT])", txt)}
    if any(n in EMHG_POSITIONS for n in named):
        return None
    if named:
        return APPL_NO_CHANGE, ("no change in care for this variant: " + EMHG_RULE + "; this "
                                "variant is not on that list, so the MH-risk value does not apply")
    return APPL_UNQUANTIFIED, ("finding kept, malignant-hyperthermia value not quantified: " + EMHG_RULE
                               + "; the economic input does not name this variant, so whether it is "
                               "an EMHG diagnostic variant (and whether the MH-risk value applies) "
                               "is not determined here")


def _pgx_phenotypes(fwe_rows) -> dict:
    out: dict[str, str] = {}
    for x in fwe_rows or ():
        if x.get("kind") != "pgx":
            continue
        t = " ".join(str(x.get(k) or "") for k in ("phenotype", "finding", "label")).lower()
        for g in _genes(x):
            out[g] = (out.get(g, "") + " " + t).strip()
    return out


def testing_strategy_value(key: str, wtp: float) -> dict:
    """The source's own per-patient-tested figures (never the engine's
    per-exposed value, which may exclude a test or divide by a share); an NMB
    only where the source's price year is known."""
    spec = PERSON_APPLICABILITY[key]
    out = {"decision": key, "label": DECISIONS[key].label if key in DECISIONS else key,
           "estimand": "per patient tested: a population testing-strategy average, not this "
                       "genotype's value; never added to any total",
           "printed": spec["testing_strategy"], "sources": list(DECISIONS[key].sources)
           if key in DECISIONS else []}
    pt = spec.get("per_tested")
    if pt:
        dq, dc, yr = pt
        dc19 = dc * price_factor(yr)
        # `dcost_2019` is the field's legacy name: it holds the cost restated to the report's price year (`dcost_price_year`, 2026), not
        # 2019 dollars. Renaming it touches the saved payload's key and every reader (46 sites), so it is a change of its own (F8, 2026-11-28).
        out.update(dqaly=round(dq, 6), dcost_2019=round(dc19, 2), dcost_price_year=_ep.price_year(),
                   nmb_per_patient_tested=round(dq * wtp - dc19, 2), price_year=yr)
    else:
        out.update(nmb_per_patient_tested=None,
                   why_no_nmb="the source's cost is in a currency or price year not restated here")
    return out


#: THE EX-ANTE HEREDITARY PANEL (project, 2026-10-20: "hypothetical, based on assumptions"). What screening an unselected
#: adult for Lynch syndrome, HBOC and familial hypercholesterolemia is worth BEFORE the result is known, from the published model's
#: own per-100,000 figures. It is a population average per person screened, never this genome's value, never in any total; the
#: project wording travels with it. Guzauskas 2023 (Ann Intern Med 176:585-595, PMID 37155986): age-30 base case, 495 QALYs and
#: $33.9M incremental cost per 100,000 screened (2020 USD, US payer, lifetime, 3%); $250 assay + $250 follow-up; prevalence 1.5%
#: (Healthy Nevada Project, mainly European ancestry); screening uptake below 100% (the model's decision trees account for persons who declined
#: screening: its methods say so, and each assay dollar adds USD 95,500 per 100,000 screened, not 100,000, see `econ/program/tier1_panel.py`); 14% net
#: cascade uptake. Per-100,000 results are
#: printed only for age 30; other ages print an ICER only.
HEREDITARY_PANEL_LABEL = "Hypothetical, based on assumptions"
HEREDITARY_PANEL_ICER = {20: 72000.0, 30: 68600.0, 40: 89400.0, 50: 135000.0, 60: 242000.0}
#: The one age the source prints per-person (per-100,000) terms for. The row's per-person value is that age's at every age.
HEREDITARY_PANEL_VALUE_AGE = 30
#: The source's own age limit (Results): "the maximum age at which the deterministic result was cost-effective at the
#: $100 000-per-QALY threshold was approximately 43 years" (2020 USD). Shown beside the verdict; the verdict at the threshold
#: the row is built at comes from the ICERs above.
HEREDITARY_PANEL_MAX_AGE_AT_100K = 43


def _panel_icer_at(a: float) -> tuple[float, str, list[float]]:
    """(ICER in the source's 2020 USD, "printed" or "interpolated", the printed ages it rests on). At a printed age, the printed
    ICER; between two, a straight line between them, as the engine interpolates between a source's printed rows (audit round
    4), never the nearer age carried over. An approximation: at $100,000 the line crosses at about 42, where the source
    reports about 43."""
    if a in HEREDITARY_PANEL_ICER:
        return HEREDITARY_PANEL_ICER[a], "printed", [a]
    lo = max(k for k in HEREDITARY_PANEL_ICER if k < a)
    hi = min(k for k in HEREDITARY_PANEL_ICER if k > a)
    w = (a - lo) / (hi - lo)
    return HEREDITARY_PANEL_ICER[lo] + w * (HEREDITARY_PANEL_ICER[hi] - HEREDITARY_PANEL_ICER[lo]), "interpolated", [lo, hi]


def hereditary_panel_ex_ante(age, wtp: float) -> dict | None:
    """The ex-ante testing-strategy row for the three-condition panel, or None outside the source's ages (20-60) or with no age.

    The per-person value is the source's for a 30-year-old screened, the only age it prints per-person terms for, and it is
    labeled so at every age. Beside it: the source's ICER at the person's age and its verdict at the threshold. From about age
    44 the source's own results put screening above the threshold, where the unlabeled age-30 figure showed the opposite sign
    (HEOR-RWE review 2026-11-18, L4-02)."""
    try:
        a = float(age)
    except (TypeError, ValueError):
        return None
    if not 20 <= a <= 60:
        return None
    dq, dc, yr = 495.0 / 100_000, 33_900_000.0 / 100_000, 2020
    pf = price_factor(yr)
    dc19 = dc * pf
    icer, basis, at = _panel_icer_at(a)
    icer_now = icer * pf
    sign = 1 if icer_now <= wtp else -1
    icer_txt = f"${icer:,.0f} per QALY" if basis == "printed" else f"about ${icer:,.0f} per QALY"
    line_txt = ("" if basis == "printed" else
                f" (a straight line between its ${HEREDITARY_PANEL_ICER[at[0]]:,.0f} at {at[0]:g} and "
                f"${HEREDITARY_PANEL_ICER[at[1]]:,.0f} at {at[1]:g})")
    age_verdict = (f"The value is for a 30-year-old screened. At {a:g}, the source's ICER is {icer_txt} in 2020 USD{line_txt}, "
                   f"${icer_now:,.0f} in {_ep.price_year_label()}: " + ("below" if sign > 0 else "above")
                   + f" the ${wtp:,.0f} threshold, so screening at this age is " + ("cost-effective" if sign > 0 else "not cost-effective")
                   + f". The source finds it cost-effective at $100,000 per QALY only up to about age {HEREDITARY_PANEL_MAX_AGE_AT_100K}.")
    # the ICER at the person's age is the verdict's, printed beside the figure; the source note only says whose figure it is
    age_note = "" if a == HEREDITARY_PANEL_VALUE_AGE else "; the source prints per-person results only for 30-year-olds"
    return {"decision": "hereditary_panel_ex_ante",
            "label": "Population screening for Lynch syndrome, hereditary breast and ovarian cancer and familial hypercholesterolemia",
            "finding": f"{HEREDITARY_PANEL_LABEL}: any adult, before results",
            "estimand": ("per person screened, before the result is known: a population average, not this genome's "
                         "value; never added to any total"),
            "printed": (f"{HEREDITARY_PANEL_LABEL}. Guzauskas 2023 (PMID 37155986): 495 QALYs and $33.9M per 100,000 "
                        "screened at age 30 (2020 USD, US payer, lifetime, 3% discounting); assumes a $250 assay and "
                        "$250 follow-up, 1.5% carrier prevalence (mainly European-ancestry data), screening offered to everyone with some declining it, "
                        "60-80% adherence to surveillance or statins and 14% cascade uptake" + age_note),
            "sources": ["PMID 37155986"], "genes": [], "assumption_based": True,
            # `dcost_2019` is the legacy name of a cost in the report's price year (`dcost_price_year`); see the note at the other site (F8)
            "dqaly": round(dq, 6), "dcost_2019": round(dc19, 2), "dcost_price_year": _ep.price_year(),
            "nmb_per_patient_tested": round(dq * wtp - dc19, 2), "price_year": yr,
            # THE AGE THE VALUE IS FOR, AND THE VERDICT AT THE PERSON'S AGE (L4-02): the value is never withheld, it is labeled
            "value_age": HEREDITARY_PANEL_VALUE_AGE, "age": a,
            "icer_at_age": {"source_usd": round(icer, 2), "source_price_year": yr, "usd": round(icer_now, 2), "basis": basis,
                            "printed_ages": at, "printed_icers": [HEREDITARY_PANEL_ICER[k] for k in at]},
            "sign_at_wtp": sign, "threshold_usd": round(wtp, 2),
            "max_age_at_100k": HEREDITARY_PANEL_MAX_AGE_AT_100K, "source_threshold_usd": 100_000.0,
            "age_verdict": age_verdict}


#: the guideline's standard-care phenotypes: the genotype does not change care
PHENOTYPE_ZERO: dict[str, str] = {
    "CYP3A5": ("the CPIC tacrolimus guideline starts a non-expresser (*3/*3) at "
               "the standard recommended dose, so this genotype does not change "
               "the dose"),
    "UGT1A1": ("the DPWG irinotecan guidance needs no action for *1/*28 "
               "(intermediate) or normal function, so this genotype does not "
               "change the dose"),
}

#: A DRUG'S OWN GUIDELINE DECIDES ITS ROW (release review, 2026-09-28). A
#: top-drug row whose phenotype the drug's guideline treats at the standard
#: dose is a sourced zero, whatever another drug of the same gene prices: the
#: antidepressant decision's value (citalopram starts) was printed on the
#: CYP2C19 amitriptyline card of intermediate metabolizers, whom CPIC's
#: tricyclic guideline starts at the recommended dose.
DRUG_PHENOTYPE_ZERO: dict[tuple[str, str], tuple[tuple[str, ...], str]] = {
    ("CYP2C19", "amitriptyline"): (
        ("intermediate",),
        "the CPIC tricyclic guideline (2016 update, PMID 27997040) starts a "
        "CYP2C19 intermediate metabolizer on amitriptyline at the recommended "
        "starting dose, so this genotype does not change the amitriptyline "
        "decision"),
}

UNROUTED_ACTION: dict[tuple[str, str], str] = {
    ("CYP2C19", "amitriptyline"): (
        "CPIC tricyclic guideline, 2016 update (PMID 27997040), Table 3: for a "
        "CYP2C19 ultrarapid or rapid metabolizer, consider an alternative not "
        "metabolized by CYP2C19 (with a CYP2D6 normal or intermediate "
        "metabolizer) or avoid amitriptyline (CYP2D6 ultrarapid or poor), an "
        "optional recommendation"),
}


def unreached_duplicate_reason(e: dict, decision_key: str) -> str:
    """Why a suppressed duplicate is in fact an unmodeled decision."""
    g = str(e.get("gene") or "").upper()
    drug = str(e.get("drug") or "").strip().lower()
    act = UNROUTED_ACTION.get((g, drug))
    return ("actionable finding with no economic anchor yet: its drug "
            f"({drug or 'unnamed'}) belongs to the "
            f"'{DECISIONS[decision_key].label}' decision, which this genome's "
            f"{g or 'gene'} phenotype does not route, so no row values it"
            + (f". {act}" if act else "")
            + "; no economic estimate for this phenotype is registered")


def routed_genes(disease_rows, fwe_rows) -> tuple[set[str], set[str]]:
    """(genes priced by decision, genes priced at no change in care) present
    in this genome's findings, read only from rows no typed state claims and
    no producer refused (audit C2: a refused row used to trigger decisions)."""
    genes, listed = set(), set()
    for r in list(disease_rows or ()) + list(fwe_rows or ()):
        if r.get("registry_basis") == "hypothetical" or _typed_first(r):
            continue
        listed |= _genes(r)          # the no-change table lists refused rows too
        if _awareness_row(r):
            continue                 # never routes a drug decision (2026-09-26)
        # THE PHENOTYPE GATE ROUTES TOO (audit 2026-09-27): a CYP3A5
        # non-expressor or a UGT1A1 intermediate metabolizer changes no
        # dose, so its row must not start the drug decision it names
        if (not _refused(r) and _state(r) in _DECISION_STATES
                and not (r.get("kind") == "pgx" and _non_actionable_phenotype(r))):
            genes |= _genes(r)
    # NO CHANGE IN CARE ONLY WHERE THE SOURCE SAYS SO (audit M1): the CHEK2
    # statement is about p.(Ile157Thr); the GBA one about a Parkinson's
    # susceptibility carrier, not a Gaucher homozygote.
    no_change = {g for g in listed if g in NO_CHANGE_IN_CARE}
    for g, ok in _NO_CHANGE_ONLY_IF.items():
        if g in no_change and not any(
                ok(r) for r in list(disease_rows or ()) + list(fwe_rows or ())
                if g in _genes(r)):
            no_change.discard(g)
    return ({g for g in genes if g in GENE_DECISIONS}, no_change)


def _exposure(d: Decision, horizon: float,
              age: float | None = None) -> tuple[float, list[Input]]:
    """P(the decision comes up within `horizon`) and the inputs its age
    handling adds. By age band where the source gives bands: the band nearest
    an OBSERVED age; with no observed age the age-55 band is used and the
    value is modeled ("age not observed"), never passed off as the person's."""
    extra: list[Input] = []
    if d.exposure_at:
        bands = sorted({a for a, _y, _p in d.exposure_at})
        if age is None:
            band = 55.0 if 55.0 in bands else bands[-1]
            extra.append(_assumed("age not observed", band,
                                  f"probability taken for age {band:g}"))
        else:
            band = min(bands, key=lambda a: abs(a - float(age)))
            # closure pass 2026-09-28: a band more than 5 years away is a
            # transferred probability, labeled (was silent up to 12.5 years)
            if abs(band - float(age)) > 5.0:
                extra.append(_assumed("age outside the source's age bands",
                                      float(age), f"the nearest band's probability, age {band:g}, "
                                      "carried unchanged"))
            extra += _stated_age(age)
        rows = [(y, p) for a, y, p in d.exposure_at if a == band]
        for y, p in rows:
            if abs(y - horizon) < 1e-9:
                return float(p), extra
        y, p = min(rows, key=lambda t: abs(t[0] - horizon))
        return _over_horizon(p, y, horizon), extra
    if d.exposure_ages is not None:
        lo, hi = d.exposure_ages
        if age is None:
            extra.append(_assumed("age not observed", 0.0,
                                  f"probability measured in adults {lo:g}-{hi:g}"))
        elif not lo <= float(age) <= hi:
            extra.append(_assumed("age outside the source population",
                                  float(age), f"measured in adults {lo:g}-{hi:g}"))
        else:
            extra += _stated_age(age)
    return _over_horizon(d.exposure_window[0], d.exposure_window[1],
                         horizon), extra


def _per_exposed(d: Decision, *, wtp: float, mcf: float,
                 cost_per_exposure: float) -> tuple[float, list[Input]]:
    """What the decision is worth to a person for whom it comes up, costs
    restated to PRICE_YEAR, and the inputs that adds."""
    factor = price_factor(d.cost_year) if d.dcost_usd else 1.0
    saving = -d.dcost_usd * factor * (mcf if d.marginal_fraction else 1.0)
    acting = cost_per_exposure if d.acting_cost else 0.0
    per = d.dqaly * wtp + saving - acting
    if d.carrier_share is not None:
        per /= float(d.carrier_share.value)
    inputs = (list(d.inputs)
              + (_price_input(d.cost_year) if d.dcost_usd else [])
              + ([_param("cost of acting per exposed person",
                         "intervention_cost_pgx", cost_per_exposure)]
                 if d.acting_cost else [])
              + ([d.carrier_share] if d.carrier_share is not None else []))
    return per, inputs


def _per_exposed_health(d: Decision, per: float, *, wtp: float, mcf: float,
                        cost_per_exposure: float) -> dict | None:
    """The two terms `_per_exposed` nets, per exposed person: ΔQALY and ΔCost
    (the price year's USD, positive is more spending; the key keeps its old name), recovered from the decision's own
    inputs (2026-09-27: the rows printed an NMB with neither term).

    None for a measured null (its health effect is the trial's estimate, not
    a zero) and for any decision whose recovered terms do not reproduce its
    own value -- a term that disagrees with the figure it explains is not
    published. Life-years are not reported by these sources."""
    if d.basis == BASIS_MEASURED_NULL or not per:
        return None
    factor = price_factor(d.cost_year) if d.dcost_usd else 1.0
    dcost = (d.dcost_usd * factor * (mcf if d.marginal_fraction else 1.0)
             + (cost_per_exposure if d.acting_cost else 0.0))
    dq = d.dqaly
    if d.carrier_share is not None:
        share = float(d.carrier_share.value)
        dq, dcost = dq / share, dcost / share
    if abs(dq * wtp - dcost - per) > 0.01:
        return None
    return {"dqaly": round(dq, 6), "dcost_2019": round(dcost, 2), "dly": None,
            # a zero cost term the source did not supply is not a measured
            # zero: printed as "not counted", with the row's note saying why
            "dcost_counted": bool(d.dcost_usd or d.acting_cost)}


def _scaled_health(h: dict | None, q_weight: float, c_weight: float,
                   nmb: float, wtp: float) -> dict | None:
    """Expected ΔQALY and ΔCost: the per-exposed terms times the chance (and
    discounting) the row's own value applies, QALYs and costs each by their
    own weight. None unless the pair reproduces the row's value."""
    if not h:
        return None
    dq, dc = h["dqaly"] * q_weight, h["dcost_2019"] * c_weight
    if abs(dq * wtp - dc - nmb) > 0.02 + 1e-6 * abs(nmb):
        return None
    return {"dqaly": round(dq, 8), "dcost_2019": round(dc, 4), "dly": None,
            "dcost_counted": h.get("dcost_counted", True)}


def _intake_names(d: Decision, pool) -> list[str]:
    """The intake entries (lower-cased) that name one of `d`'s drugs."""
    names = d.start_drugs or d.trigger_drugs
    return sorted({x for x in (pool or ()) for n in names if n in x})


#: EACH WINDOW LISTS THE BANDS IT USES (release review round 2, 2026-09-28):
#: a banded rate is shown as one input per age band that falls inside the
#: window it prices, so the printed chance can be traced to its rates; one
#: representative value (the band at 45) misled for the later window.
_BAND_TABLES = {
    "first heart attack per 100,000 a year, 25-54 / 55-74 / 75+":
        ("first heart attack per 100,000 a year", _AMI),
    "P(stent | first heart attack) by age, 2018": ("P(stent | first heart attack)", _PCI),
    "minor ischemic stroke discharged on clopidogrel-aspirin, per 100,000 a year, 45-49 to 90+":
        ("minor ischemic stroke discharged on clopidogrel-aspirin, per 100,000 a year",
         _MINOR_STROKE_DAPT),
    "incident AF per 100,000 a year, 45-54 to 85-89": ("incident AF per 100,000 a year", _AF),
    "VTE per 100,000 a year, 18-39 to 80+": ("VTE per 100,000 a year", _VTE),
    "oral anticoagulant within 30 days of VTE, 65-74 / 75-79 / 80+":
        ("oral anticoagulant within 30 days of VTE",
         ((65, 75, 0.523), (75, 80, 0.511), (80, 110, 0.454))),
    "gout per 100,000 a year, 18-29 to 80+": ("gout per 100,000 a year", _GOUT),
    "colorectal cancer per 100,000 a year, 40-44 to 90+":
        ("colorectal cancer per 100,000 a year", _CRC),
    "share starting a fluoropyrimidine, <50 / 50-64 / 65-74 / 75+":
        ("share starting a fluoropyrimidine", _CRC_FP),
    "metastatic breast cancer per 100,000 adult women a year, 20-34 to 85+":
        ("metastatic breast cancer per 100,000 adult women a year", _MBC),
    "HIV diagnoses per 100,000 a year by age, 2024": ("HIV diagnoses per 100,000 a year", _HIV),
}


def _band_label(lo: float, hi: float) -> str:
    return (f"ages {lo:g}+" if hi >= 110 else f"under {hi:g}" if lo <= 0
            else f"ages {lo:g}-{hi - 1:g}")


def _window_inputs(route: list, start: float, end: float) -> list:
    """The route inputs of one window: a banded rate becomes one input per
    band overlapping [start, end); every other input is kept as it is."""
    out = []
    for i in route:
        spec = _BAND_TABLES.get(i.name)
        if not spec:
            out.append(i)
            continue
        base, table = spec
        for lo, hi, v in table:
            if lo < end and hi > start:
                out.append(Input(f"{base}, {_band_label(lo, hi)}", float(v), i.tier,
                                 i.citation, i.ref, i.unit))
    return out


def _lifetime_split(row: dict, d: Decision, lt, per: float, inputs, *,
                    age: float | None, sex: str | None, rate: float,
                    wtp: float = _param_value("wtp_per_qaly")) -> list[dict]:
    """A lifetime decision as two rows: the next 10 years, on the sourced
    routes and the latest printed shares (evidence-supported when every
    input is sourced), and the years after, which hold those shares for life
    (modeled research value). Never one blended figure."""
    bands, _open = _lifetime_bands(lt[0])
    a0 = float(age) if age is not None else 55.0
    sx = str(sex or "").strip().lower()
    sx = sx if sx in ("male", "female") else None
    p_l, d_l, stop = lifetime_exposure(bands, a0, rate=rate, sex=sx)
    p_10, d_10, _s = lifetime_exposure(bands, a0, rate=rate, sex=sx, years=10)
    if d.qale_scaled:
        # the QALY term at each start's own age; the cost term unweighted
        qpart = d.dqaly * wtp
        w = lambda x: qale_at(x) / qale_at(d.qale_base_age)
        dw_l = lifetime_exposure(bands, a0, rate=rate, sex=sx, weight=w)[1]
        dw_10 = lifetime_exposure(bands, a0, rate=rate, sex=sx, years=10,
                                  weight=w)[1]
        v_l = qpart * dw_l + (per - qpart) * d_l
        v_10 = qpart * dw_10 + (per - qpart) * d_10
    else:
        v_l, v_10 = per * d_l, per * d_10
        dw_l, dw_10 = d_l, d_10
    held = [i for i in lt[1] if i.name.endswith("for life")]
    route = [i for i in lt[1] if i not in held]
    age_in = (_stated_age(age) if age is not None else
              [_assumed("age not observed", 55.0, "counted from age 55")])
    first_in = (_window_inputs(route, a0, a0 + 10.0) + [_LIFE_TABLE_INPUT] + age_in
                + list(inputs))
    later_in = (_window_inputs(route, a0 + 10.0, float(stop) + 1.0) + [_LIFE_TABLE_INPUT]
                + age_in + list(inputs) + held)
    h_if = row.get("health_if_exposed")
    first = dict(row, exposure=round(p_10, 6), nmb=round(v_10, 2),
                 horizon="the next 10 years",
                 basis=basis_of(first_in, declared=d.basis),
                 inputs=[i.as_dict() for i in first_in])
    later = dict(row, decision=f"{d.key}_after_10y",
                 decision_key=f"{d.key}_after_10y", decision_base=d.key,
                 label=f"{row['label']} (after the first 10 years)",
                 exposure=round(p_l - p_10, 6),
                 nmb=round(v_l - v_10, 2),
                 horizon=f"after the first 10 years, to age {stop:g}",
                 basis=basis_of(later_in, declared=d.basis),
                 inputs=[i.as_dict() for i in later_in])
    # NO SOURCE INCIDENCE BEFORE ITS YOUNGEST BAND (release review,
    # 2026-09-28): a window that ends before the source's first age band is
    # not a measured zero -- the source says nothing about those ages -- so
    # the first 10 years are not calculated (the stroke bands start at 45)
    lo_src = min(float(inc[0][0]) for inc, _o, _sh in lt[0])
    if a0 + 10.0 <= lo_src:
        first.update(exposure=None, nmb=None, today_missing=True,
                     today_reason=(f"not calculated: the source gives no incidence "
                                   f"below age {lo_src:g}, and the next 10 years "
                                   f"end at {a0 + 10.0:g}"))
    # the expected ΔQALY and ΔCost each window's value nets (2026-09-27)
    for r_ in (first, later):
        r_["age_basis"] = {"class": "RECOMPUTED", "assumed_age": age,
                           "note": "recomputed at this age: age-banded rates, life table and "
                                   "discounting re-evaluated"}
        r_["if_exposed_age_basis"] = {"class": "HELD_NO_AGE_DEPENDENCE",
                                      "note": "the value once the decision arises, at the source "
                                              "population's age: it does not depend on the assumed age"}
    for r_, qw, cw in ((first, dw_10, d_10), (later, dw_l - dw_10, d_l - d_10)):
        if r_["nmb"] is None:
            continue
        h = _scaled_health(h_if, qw, cw, float(r_["nmb"]), wtp)
        if h:
            r_["health"] = h
    # ONE LIFETIME VALUE, ITS WINDOWS AS PARTS (closure pass, 2026-09-28):
    # the two windows are disjoint parts of one decision's lifetime expected
    # value; the canonical total travels on both rows, so no surface can
    # headline one window while another adds both
    parts = [r_ for r_ in (first, later) if r_.get("nmb") is not None and (r_ is first or later["nmb"])]
    if len(parts) > 1:
        tot = round(sum(float(r_["nmb"]) for r_ in parts), 2)
        hs = [r_.get("health") or {} for r_ in parts]
        lh = ({"dqaly": round(sum(float(h["dqaly"]) for h in hs), 6),
               "dcost_2019": round(sum(float(h["dcost_2019"]) for h in hs), 2)}
              if all(isinstance(h.get("dqaly"), (int, float)) and isinstance(h.get("dcost_2019"), (int, float))
                     for h in hs) else None)
        for r_ in (first, later):
            # its own key: `decision_base` marks the later window for identity
            r_.update(lifetime_nmb=tot, lifetime_health=lh, lifetime_base=d.key)
    return [first] + ([later] if later["nmb"] else [])


def decision_rows(genes: set[str], *, wtp: float, horizon: float, rate: float,
                  mcf: float, cost_per_exposure: float,
                  drugs: set[str] | None = None,
                  age: float | None = None,
                  planned: set[str] | None = None,
                  current: set[str] | None = None,
                  sex: str | None = None) -> list[dict]:
    """Each decision the present genes change, priced once: its value if it
    comes up (per exposed person) and its expected value today (that, times
    the chance it comes up, discounted to when it does). A measured null
    carries no benefit; a decision whose chance of coming up is not sourced
    shows its conditional value and is NOT CALCULATED today.

    INTAKE (stated by the person, like --age): a drug about to be started
    (`planned`) is exposure 1, now, undiscounted, where the source values the
    decision in people starting it. A drug already taken (`current`) is past
    the start the source values, so its value now is NOT CALCULATED; the
    population chance of a first start does not describe a current user.

    SEX: a decision for one sex's disease (`sex_only`) is not the other sex's,
    and for a sex the input does not resolve it is NOT CALCULATED."""
    disc = 1.0 / (1.0 + rate) ** (horizon / 2.0)
    out, seen = [], set()
    for g in sorted(genes):
        for key in GENE_DECISIONS.get(g, ()):
            if key in seen:
                continue
            d = DECISIONS[key]
            if d.sex_only and sex_state(sex) not in (SEX_UNRESOLVED,
                                                     sex_state(d.sex_only)):
                continue        # the other sex's disease: not this decision
            if d.yields_to_stated_start and (
                    _intake_names(d, planned) or _intake_names(d, current)):
                continue        # the stated start is claimed once, elsewhere
            if d.trigger_drugs and not any(
                    t in x for t in d.trigger_drugs for x in (drugs or ())):
                continue
            seen.add(key)
            per, inputs = _per_exposed(d, wtp=wtp, mcf=mcf,
                                       cost_per_exposure=cost_per_exposure)
            if_basis = basis_of(inputs, declared=d.basis)
            row = {"decision": d.key, "label": d.label,
                   "genes": sorted(x for x in genes
                                   if key in GENE_DECISIONS.get(x, ())),
                   "value_if_exposed": round(per, 2),
                   "if_exposed_basis": if_basis,
                   "if_exposed_status": status_of(if_basis, inputs, per),
                   "sources": list(d.sources), "note": d.note}
            if d.key in _DECISION_GROUP:
                # a model of a strategy another Decision also values
                row["decision_key"] = row["strategy"] = _DECISION_GROUP[d.key]
            _h_if = _per_exposed_health(d, per, wtp=wtp, mcf=mcf,
                                        cost_per_exposure=cost_per_exposure)
            if _h_if:
                row["health_if_exposed"] = _h_if
            if d.sex_only and sex_state(sex) == SEX_UNRESOLVED:
                # UNRESOLVED SEX IS NOT A WOMAN (release gate 2026-09-26): the
                # value if exposed is shown, and the expected value is not
                # calculated for a person whose sex this input does not resolve
                row.update({"basis": if_basis, "exposure": None,
                            "nmb": None if per else 0.0,
                            "today_missing": bool(per),
                            "today_reason": (
                                "the source models "
                                + {"female": "women", "male": "men"}[d.sex_only]
                                + " and sex is not resolved from this input, so "
                                "the expected value is not calculated"),
                            "inputs": [i.as_dict() for i in inputs]})
                out.append(row)
                continue
            now = ([] if d.each_use_a_start or not d.values_a_start
                   else _intake_names(d, current))
            if now:
                # NOT CALCULATED IS NOT $0 (audit D9, 2026-09-28): the
                # machine-readable row carried nmb 0.0 beside "not calculated"
                row.update({"basis": if_basis, "exposure": None,
                            "nmb": None if per else 0.0,
                            "today_missing": bool(per), "intake": "current",
                            "today_reason": (
                                "already taking it (stated at intake): the "
                                "source values the decision when the drug is "
                                "started, which has passed, so its value now "
                                "is not calculated"),
                            "inputs": [i.as_dict() for i in inputs]})
                out.append(row)
                continue
            if d.values_a_start and _intake_names(d, planned):
                v = per
                if d.qale_scaled and age is not None:
                    q = d.dqaly * wtp
                    v = q * qale_at(age) / qale_at(d.qale_base_age) + (per - q)
                # audit round 5 (I1): intake states the drug, not why; the
                # source values one indication (clopidogrel: after PCI for
                # ACS), so the start is valued as that, labeled
                ins = list(inputs) + [_assumed(
                    "indication of the planned start", 0.0,
                    "not stated at intake; valued as the source's population")] \
                    + (_stated_age(age) if d.qale_scaled else [])
                row.update({"basis": basis_of(ins, declared=d.basis),
                            "exposure": 1.0,
                            "nmb": round(v, 2), "intake": "planned",
                            "exposure_source": ("about to start (stated at "
                                                "intake): the decision is now"),
                            "inputs": [i.as_dict() for i in ins]})
                _qw = (qale_at(age) / qale_at(d.qale_base_age)
                       if d.qale_scaled and age is not None else 1.0)
                _h = _scaled_health(_h_if, _qw, 1.0, float(row["nmb"]), wtp)
                if _h:
                    row["health"] = _h
                out.append(row)
                continue
            if d.key == "ryr1_anesthesia" and per:
                a0 = float(age) if age is not None else 55.0
                sx = str(sex or "").strip().lower()
                n_l, d_l, stop = lifetime_exposure(
                    _ryr1_bands(sx), a0, rate=rate, count=True,
                    sex=sx if sx in ("male", "female") else None,
                    weight=lambda x: qale_at(x) / _QALE_DISC3[55])
                ins = (list(_RYR1_INPUTS) + [_LIFE_TABLE_INPUT]
                       + (_stated_age(age) if age is not None else [_assumed(
                           "age not observed", 55.0, "counted from age 55")])
                       + ([] if sx in ("male", "female") else [_assumed(
                           "sex not resolved", 0.5, "mean of the male and "
                           "female rates")])
                       + inputs)
                # the strategy's costs fall per anesthetic (unweighted,
                # discounted count) and the disclosure once, now
                d_cnt = lifetime_exposure(
                    _ryr1_bands(sx), a0, rate=rate, count=True,
                    sex=sx if sx in ("male", "female") else None)[1]
                _pf = price_factor(2013)
                per_ga = (_RYR1_PREP_2013 - _RYR1_DANTROLENE_2013 * _RYR1_P_EPISODE) * _pf
                disclosure = (250.0 + 95.0) * _pf
                ins = ins + list(_RYR1_COST_INPUTS) + [_RYR1_PREVALENCE_CAVEAT]
                # life-years: deaths averted x remaining life expectancy at
                # each anesthetic's age, undiscounted (NCHS 2024 e(x))
                _ly = lifetime_exposure(
                    _ryr1_bands(sx), a0, rate=0.0, count=True,
                    sex=sx if sx in ("male", "female") else None,
                    weight=lambda x: _ls._ex(x))[1] * _RYR1_P_EPISODE * 0.055
                # ONE INPUT LIST FOR THE VALUE AND ITS STATUS (review
                # 2026-09-28): the per-anesthetic value rests on the same
                # carrier-prevalence assumption as the expected value; its
                # status was computed before that caveat was added
                _if_ins = (list(inputs) + list(_RYR1_COST_INPUTS)
                           + [_RYR1_PREVALENCE_CAVEAT])
                _if_b = basis_of(_if_ins, declared=d.basis)
                row.update({"basis": basis_of(ins, declared=d.basis),
                            "exposure": round(n_l, 4),
                            "nmb": round(d_l * per - d_cnt * per_ga - disclosure, 2),
                            "value_if_exposed": round(per - per_ga, 2),
                            "if_exposed_basis": _if_b,
                            "if_exposed_status": status_of(_if_b, _if_ins, per - per_ga),
                            # per anesthetic: the QALY term and the
                            # preparation net of the dantrolene it saves
                            "health_if_exposed": (
                                {"dqaly": _h_if["dqaly"],
                                 "dcost_2019": round(_h_if["dcost_2019"] + per_ga, 2),
                                 "dly": None, "dcost_counted": True}
                                if _h_if else None),
                            "cost_terms": {"per_anesthetic_2019": round(per_ga, 2),
                                           "discounted_anesthetics": round(d_cnt, 4),
                                           "disclosure_2019": round(disclosure, 2)},
                            "health": {"dqaly": round(d_l * d.dqaly, 6),
                                       "dcost_2019": round(d_cnt * per_ga + disclosure, 2),
                                       "dly": round(_ly, 6)},
                            "exposure_label": "expected general anesthetics",
                            "horizon": f"remaining lifetime, to age {stop:g}",
                            "exposure_10y": round(lifetime_exposure(
                                _ryr1_bands(sx), a0, rate=rate, count=True,
                                sex=sx if sx in ("male", "female") else None,
                                years=10)[0], 4),
                            "inputs": [i.as_dict() for i in ins]})
                out.append(row)
                continue
            if (d.key in _EXPOSURE_GENES
                    and not (set(row["genes"]) & _EXPOSURE_GENES[d.key])):
                # THE EXPOSURE MUST BE THE FINDING'S DRUGS (review 2026-09-28):
                # the sourced chance is citalopram starts, guided by CYP2C19
                # only; for another gene's antidepressants it is not sourced
                row.update({"basis": if_basis, "exposure": None,
                            "nmb": None if per else 0.0,
                            "today_missing": bool(per),
                            "today_reason": (
                                "the sourced chance it arises is citalopram "
                                "starts, which CPIC guides by CYP2C19 only; the "
                                "start rate of the antidepressants this finding "
                                "guides is not sourced, so the expected value is "
                                "not calculated"),
                            "inputs": [i.as_dict() for i in inputs]})
                out.append(row)
                continue
            lt0 = _LIFETIME.get(d.key) if per else None
            if d.exposure_window is None and lt0:
                out.extend(_lifetime_split(row, d, lt0, per, inputs, age=age,
                                           sex=sex, rate=rate, wtp=wtp))
                continue
            if d.exposure_window is None:
                row.update({"basis": if_basis, "exposure": None,
                            "nmb": None if per else 0.0,
                            # Worth this if it comes up; the chance it does is
                            # not sourced, so nothing enters either total --
                            # and the expected value is None, never 0.0
                            "today_missing": bool(per),
                            "inputs": [i.as_dict() for i in inputs]})
                out.append(row)
                continue
            p, age_inputs = _exposure(d, horizon, age)
            if not per:
                age_inputs = []      # a measured zero is zero at any age
            nmb = p * per * (disc if d.discount_to_exposure else 1.0)
            all_inputs = list(d.exposure_inputs) + age_inputs + inputs
            lt = _LIFETIME.get(d.key) if per else None
            if lt:
                # LIFETIME (project, 2026-09-25), split at 10 years.
                out.extend(_lifetime_split(row, d, lt, per, inputs, age=age,
                                           sex=sex, rate=rate, wtp=wtp))
                continue
            row.update({"basis": basis_of(all_inputs, declared=d.basis),
                        "exposure": round(p, 6), "nmb": round(nmb, 2),
                        "inputs": [i.as_dict() for i in all_inputs],
                        "age_basis": (
                            {"class": "HELD_NO_AGE_DEPENDENCE", "assumed_age": age,
                             "note": "a measured null: the same at every age"} if not per else
                            {"class": "TRANSFERRED", "assumed_age": age,
                             "note": "the chance the decision arises is taken from another age "
                                     "band or population; carried unchanged"}
                            if any(i.name.startswith(("age outside", "age not observed"))
                                   for i in age_inputs) else
                            {"class": "AGE_SPECIFIC", "assumed_age": age,
                             "note": "the chance the decision arises is sourced at this age"})})
            _w = p * (disc if d.discount_to_exposure else 1.0)
            _h = _scaled_health(_h_if, _w, _w, float(row["nmb"]), wtp)
            if _h:
                row["health"] = _h
            out.append(row)
    # A COST WHOSE SOURCE PRICE YEAR IS NOT PRINTED IS NOT RESTATED
    # (release review round 2, 2026-09-28): the row says so, and no surface
    # labels it 2019 USD (Butzke 2016's EUR, converted at an assumed rate)
    for r_ in out:
        _d = DECISIONS.get(str(r_.get("decision_base") or r_.get("decision") or ""))
        if _d is not None and _d.dcost_usd and _d.cost_year is None:
            r_["cost_price_year"] = "unknown"
    return out


def brca_men_rows(carriers: list[dict], *, sex, age, wtp: float):
    """(decision rows, relatives' rows, exclusions) for a MAN whose BRCA1/2
    variant a carrier model accepted: pancreatic surveillance (Peters 2024)
    as strategies of one decision with "no screening" among them, and the
    cascade testing of his female relatives (Guzauskas 2020). See
    econ/brca_men.py for the sources and what each figure is."""
    from econ.pathways.cancer import brca_men as _bm
    genes = sorted({g for c in carriers for g in c.get("genes") or ()
                    if g in ("BRCA1", "BRCA2")})
    if not genes or not str(sex or "").strip().lower().startswith("m"):
        return [], [], []
    rows, others, excl = [], [], []
    # E-100 (found by the change audit, 2026-11-25): both sources' costs are 2019 USD and the threshold is in the price year's dollars, so the costs are restated
    # once, here, like every other row's (D-038); without it a net beside a 2026 threshold held a 2019 cost.
    pf = price_factor(_bm.SOURCE_PRICE_YEAR)
    price = _price_input(_bm.SOURCE_PRICE_YEAR)
    if "BRCA2" in genes:
        strat = _bm.pancreas_strategies(age)
        if strat:
            f = strat[0][3]
            base = ([_cited("NCCN v2.2026: consider pancreatic screening for a "
                            "BRCA2 carrier from 50, with no family history "
                            "required", 50.0, "PMID 41671423", "Cheng 2026, "
                            "JNCCN, PANC-A 1 of 2")]
                    + [_cited("present-value factor from the source's cohort "
                              "age (40) to the person's age, 3%", f, _bm.PETERS,
                              _bm.PETERS_REF, tier=TIER_DERIVED)]
                    + list(_stated_age(age)))
            common = {"decision_key": "pancreatic_surveillance", "genes": ["BRCA2"],
                      "exposure": 1.0, "age_at_identification": age,
                      "if_exposed_label": f"if identified at {float(age):g}",
                      "sources": [_bm.PETERS, "PMID 41671423"], "priority": 0}
            for name, dq, dc, _f in strat:
                ins = base + [
                    _cited(f"QALYs gained per man, {name} (QALY-days / 365.25)",
                           dq, _bm.PETERS, _bm.PETERS_REF, tier=TIER_DERIVED),
                    # the source's cost times the present-value factor to
                    # the person's age: derived, not printed (release review)
                    _cited(f"incremental cost per man, {name}, 2019 USD", dc,
                           _bm.PETERS, _bm.PETERS_REF, unit="usd",
                           tier=TIER_DERIVED)] + price
                dc_now = dc * pf
                val = dq * wtp - dc_now
                b = basis_of(ins, declared=BASIS_DERIVED)
                slug = "".join(ch if ch.isalnum() else "_" for ch in name).strip("_")
                rows.append(dict(
                    common, decision=f"carrier_brca2_pancreas_{slug}",
                    label=f"BRCA2 carrier identified (man): pancreatic "
                          f"surveillance, {name}",
                    strategy=name, basis=b, nmb=round(val, 2),
                    value_if_exposed=round(val, 2), if_exposed_basis=b,
                    if_exposed_status=status_of(b, ins, val),
                    note=("MRI/EUS surveillance against no screening, per man "
                          "with a known BRCA2 variant (Peters 2024, the only "
                          f"US model specific to BRCA2 and sex); above {_ep.wtp_text()} "
                          "per QALY"),
                    health={"dqaly": round(dq, 6), "dcost_2019": round(dc_now, 2),
                            "dcost_price_year": _ep.price_year(), "dly": None},
                    inputs=[i.as_dict() for i in ins]))
            ins0 = base + [_cited("no screening, the source's reference strategy",
                                  0.0, _bm.PETERS, _bm.PETERS_REF)]
            b0 = basis_of(ins0, declared=BASIS_DERIVED)
            rows.append(dict(
                common, decision="carrier_brca2_pancreas_no_screening",
                label="BRCA2 carrier identified (man): pancreatic surveillance, "
                      "no screening",
                strategy="no screening", basis=b0, nmb=0.0, value_if_exposed=0.0,
                if_exposed_basis=b0, if_exposed_status=status_of(b0, ins0, 0.0),
                note=("no screening has the highest expected NMB: every strategy "
                      "of the only US model specific to BRCA2 and sex costs more "
                      f"than {_ep.wtp_text()} per QALY against it (Peters 2024); the "
                      "guideline's option to screen from 50 is shown beside it "
                      "with its own negative value"),
                health={"dqaly": 0.0, "dcost_2019": 0.0, "dly": None},
                inputs=[i.as_dict() for i in ins0]))
        else:
            excl.append({"label": "BRCA2 carrier identified (man): pancreatic "
                                  "surveillance",
                         "method": "EVIDENCE_INSUFFICIENT", "genes": ["BRCA2"],
                         "reason": ("evidence insufficient after a search "
                                    "(2026-09-27): the one BRCA2- and "
                                    "sex-specific model (Peters 2024) prices a "
                                    "cohort from 40, with strategies from 50; "
                                    "no value is restated outside 40-49")})
    c = _bm.cascade_row(age)
    if c:
        a0, cc, cq = c
        prev = _bm.HBOC_PREVALENCE
        val = (cq / prev) * wtp - (cc / prev) * pf
        ci = ([_cited(f"relatives' QALYs per woman screened at {a0:g} (cascade "
                      "increment)", cq, _bm.GUZ20, _bm.GUZ20_REF, tier=TIER_DERIVED),
               _cited(f"relatives' cost per woman screened at {a0:g}, 2019 USD",
                      cc, _bm.GUZ20, _bm.GUZ20_REF, unit="usd"),
               _cited("HBOC carrier prevalence in the model (eight genes)", prev,
                      _bm.GUZ20, "Table 1: 0.495%"),
               _assumed("a woman's relatives applied to a man's", 1.0,
                        "the source's index is a woman and counts mothers, "
                        "sisters and daughters; a man's female relatives are "
                        "valued the same way; fathers, brothers and sons are not "
                        "counted (understates)"),
               _assumed("eight HBOC genes pooled", 1.0,
                        "BRCA2 is 0.290 of the source's carriers; a BRCA2-only "
                        "cascade value is not separable")]
              + list(_stated_age(age)) + price)
        cb = basis_of(ci, declared=BASIS_DERIVED)
        others.append({
            "key": "carrier_hboc_men_cascade", "decision": "hboc_relatives_cascade",
            "label": ("BRCA1/2 carrier identified (man): cascade testing of "
                      "female relatives (Guzauskas 2020)"),
            "beneficiary": "first-degree relatives", "value": round(val, 2),
            "basis": cb, "status": status_of(cb, ci, val), "sources": [_bm.GUZ20],
            "health": {"dqaly": round(cq / prev, 6),
                       "dcost_2019": round(cc / prev * pf, 2), "dcost_price_year": _ep.price_year(), "dly": None},
            "inputs": [i.as_dict() for i in ci]})
    return rows, others, excl


#: CURATED ROWS WHOSE ONLY VARIANT IS NOT PATHOGENIC (2026-09-27): a row
#: of the curated carrier panel keyed to a common polymorphism that ClinVar
#: classifies Benign is not a verified finding, so it changes no care. It was
#: "no disease model of its own yet" (evidence insufficient) in 39 of 50
#: cohort samples, a gap that was never a gap. Keyed by (gene, condition).
BENIGN_CURATED: dict[tuple[str, str], tuple[str, tuple[str, ...]]] = {
    ("ATP7B", "wilson disease (variable)"): (
        "ATP7B c.2495A>G p.Lys832Arg (rs1061472), the only variant behind this "
        "row, is classified Benign in ClinVar (Variation 35707) and is a common "
        "polymorphism, not a Wilson disease allele",
        ("ClinVar Variation 35707",)),
}


def _benign_curated(row: dict) -> str:
    cond = str(row.get("condition") or row.get("label") or "").lower()
    for g in _genes(row):
        for (bg, kw), (why, srcs) in BENIGN_CURATED.items():
            if g == bg and kw in cond:
                return (f"Valued at zero: not a pathogenic variant. {why} "
                        f"({'; '.join(srcs)}).")
    return ""


_LABEL_GENE = __import__("re").compile(r"\(([A-Z][A-Z0-9]{1,9})\)")


#: The exclusion of a Mendelian-randomization row (its own refusal, `health_economics._MR_NOT_VALUED`): it begins "no published evidence of a
#: decision-relevant", which `monetization_state.EXCLUSION_STATE` reads as evidence insufficient.
EXCL_MR_NO_INTERVENTION_EFFECT = ("no published evidence of a decision-relevant effect of changing the exposure: a Mendelian-randomization "
                                  "estimate is the population effect of a lifelong exposure, with no intervention and no comparator")


def _is_mr_refusal(refusal_reason: str) -> bool:
    """Whether a refused row's reason is the Mendelian-randomization refusal."""
    from econ.totals.health_economics import _MR_NOT_VALUED
    return bool(refusal_reason) and refusal_reason == _MR_NOT_VALUED


def _no_model_route(row: dict, label: str) -> dict:
    """The exclusion for a row with no disease model: a benign curated
    variant or a guideline no-change when either applies (the gene may be
    named only in the label, as "Folate Metabolism (MTHFR)"), and "no disease
    model of its own yet" only when neither does."""
    why = _benign_curated(row)
    if why:
        return {"label": label, "method": "ZERO_DECISION_DELTA", "reason": why}
    genes = "/".join(sorted(_genes(row) | {m for m in _LABEL_GENE.findall(label)
                                           if m in NO_CHANGE_IN_CARE}))
    gn = guideline_no_change(dict(row, gene=genes)) if genes else ""
    if gn:
        return {"label": label, "method": "ZERO_DECISION_DELTA",
                "reason": "Valued at zero: the genotype does not change care. " + gn}
    return {"label": label, "reason": EXCL_NO_MODEL}


def classify_disease_rows(rows: list[dict]) -> tuple[list[dict], list[dict]]:
    """Split disease-model pathways into (included, excluded).

    Included rows carry, when refused today, `_anchor`. A refused row is a
    duplicate when its genes and disease match a row priced today, or when
    its producer typed it a duplicate pathway; a recessive carrier's value
    belongs to the reproductive arm; a modifier allele modifies another
    finding; any other refused row needs a reviewed anchor. The basis of an
    included row is computed from its inputs by `build`.
    """
    priced = [r for r in rows if r.get("kind") == "coi" and not r.get("econ_inert")
              and r.get("coi_key") not in _GENERIC_ANCHORS]
    priced_keys = {(g, r["coi_key"]) for r in priced for g in _genes(r)}
    included, excluded = [], []
    for r in rows:
        if r.get("kind") != "coi":
            continue
        label = str(r.get("label") or "")
        if not r.get("econ_inert"):
            if r.get("coi_key") in _GENERIC_ANCHORS:
                excluded.append(_no_model_route(r, label))
                continue
            included.append(dict(r))
            continue
        status = str(r.get("econ_status") or "")
        state = str(r.get("clinical_state") or "")
        anchor = _reviewed_anchor(r)
        # SAME BIOLOGY, WITH OR WITHOUT A REVIEWED ANCHOR: a refused row that
        # shares a gene with a row priced today and names that row's disease
        # is the same finding reached twice (the celiac haplotype and an
        # HLA-DQ2/DQ8 carrier row). Pooling both would combine one variant
        # with itself as two independent risk reductions.
        cond = str(r.get("condition") or r.get("label") or "").lower()
        same_biology = any(
            _genes(r) & _genes(p) and str(p["coi_key"]).lower() in cond
            for p in priced) or (anchor is not None and any(
                (g, anchor.coi_key) in priced_keys for g in _genes(r)))
        _rr = str(r.get("refusal_reason") or "")
        if _rr.startswith("Not priced for this person: "):
            # The producer refused it for THIS person by the pool rule
            # (econ.pool_inputs.refusal_reason); say why, not "no model"
            # (audit round 8, R).
            excluded.append({"label": label, "reason": _rr[len(
                "Not priced for this person: "):].rstrip(".")})
        elif (status == "econ_duplicate_pathway" or same_biology) and \
                _genes(r) & set(UNANCHORED_ACTIONABLE):
            _g = sorted(_genes(r) & set(UNANCHORED_ACTIONABLE))[0]
            excluded.append({"label": label, "genes": sorted(_genes(r)),
                             "method": "ACTIONABLE_FINDING_NO_ECONOMIC_ANCHOR",
                             "reason": ("actionable finding with no economic "
                                        "anchor yet: " + UNANCHORED_ACTIONABLE[_g])})
        elif status == "econ_duplicate_pathway" or same_biology:
            excluded.append({"label": label, "reason": EXCL_DUPLICATE})
        elif state == "recessive_carrier":
            excluded.append({"label": label, "reason": EXCL_OTHER_BENEFICIARY})
        elif state == "modifier_allele":
            excluded.append({"label": label, "reason": EXCL_MODIFIER})
        elif _is_mr_refusal(_rr):
            # A MENDELIAN-RANDOMIZATION ROW IS NOT A MISSING MODEL (RC1, 2026-12-04). Its own refusal says what is missing: no intervention, no
            # effect size for changing the exposure, no comparator. That is absent evidence of a decision-relevant effect, and the row now carries a
            # calculated attributable burden beside it (R-07), so "no disease model of its own yet" read as a model nobody had built.
            excluded.append({"label": label, "reason": EXCL_MR_NO_INTERVENTION_EFFECT})
        elif anchor is None:
            excluded.append(_no_model_route(r, label))
        else:
            included.append(dict(r, _anchor=anchor))
    return included, excluded


def _haircut(row: dict, evidence_haircut) -> float:
    """The evidence weight the pooled Finding carries. A row priced today
    keeps its own; a refused row gets its category's weight back (the
    refusal had set it to zero)."""
    if row.get("_anchor") is None:
        hc = row.get("haircut")
        return 1.0 if hc is None else float(hc)
    return float(evidence_haircut(row.get("source_category")))


def _qaly_override(row: dict) -> float | None:
    """The finding-specific QALY loss the pool uses, or None for the
    condition anchor's."""
    a: ReviewedAnchor | None = row.get("_anchor")
    if a is not None:
        return a.qaly
    return (float(row["qaly"]) if row.get("qaly_explicit")
            and row.get("qaly") is not None else None)


def _finding(row: dict, evidence_haircut) -> _ee.Finding:
    """The pooled engine's Finding for an included row.

    A row priced today is built exactly as the reference case builds it. A
    refused row gets its category's evidence weight back and the disease's
    own QALY anchor (the producer had zeroed the stated QALY); a reviewed
    anchor's parameters replace the defaults where it supplies them.
    """
    a: ReviewedAnchor | None = row.get("_anchor")
    coi_key = a.coi_key if a else row["coi_key"]
    p = float(row.get("p_event") or 0.0)
    rrr = float(row.get("rrr") or 0.0)
    cost = float(row.get("intervention") or 0.0)
    if a is not None:
        p = float(a.p_event) if a.p_event is not None else p
        rrr = float(a.rrr) if a.rrr is not None else rrr
        cost = (float(a.intervention_cost) if a.intervention_cost is not None
                else cost)
    return _ee.Finding(label=str(row.get("label") or ""), coi_key=coi_key,
                       p_event=p, rrr=rrr,
                       haircut=_haircut(row, evidence_haircut),
                       intervention_cost=cost,
                       confidence=row.get("confidence", "moderate"),
                       source_category=row.get("source_category", ""),
                       adherence=_ee.adherence_for(coi_key),
                       qaly_override=_qaly_override(row))


def _voi_maps() -> tuple[dict, dict]:
    """The condition baseline and effect parameters the producer used.
    Imported late: value_of_information imports this module."""
    from econ.voi import value_of_information as _voi
    return _voi._BASELINE_PARAM_FOR_COI, _voi._RRR_PARAM_FOR_COI


def disease_inputs(row: dict, evidence_haircut) -> list[Input]:
    """Every number an included disease row rests on, as the pooled engine
    uses it: baseline risk, risk reduction, evidence weight, cost of acting,
    QALY loss, cost of illness and adherence."""
    a: ReviewedAnchor | None = row.get("_anchor")
    coi = a.coi_key if a else row["coi_key"]
    gene = str(row.get("gene") or "")
    base_map, rrr_map = _voi_maps()
    out: list[Input] = []

    p = float(row.get("p_event") or 0.0)
    pb = str(row.get("penetrance_basis") or "")
    if a is not None and a.p_event is not None:
        out.append(_anchor_value("baseline risk over the horizon", a, a.p_event))
    elif pb == "gene_specific":
        out.append(_anchor_field("baseline risk over the horizon", gene,
                                 "penetrance", p))
    elif pb == "condition_registered_parameter" and coi in base_map:
        out.append(_param("baseline risk over the horizon", base_map[coi], p))
    else:
        out.append(_param("baseline risk over the horizon",
                          "baseline_event_probability", p))

    r = float(row.get("rrr") or 0.0)
    rb = str(row.get("rrr_basis") or "")
    if a is not None and a.rrr is not None:
        out.append(_anchor_value("risk reduction of acting", a, a.rrr))
    elif rb == "gene_specific":
        out.append(_anchor_field("risk reduction of acting", gene, "rrr", r))
    elif rb == "condition_trial" and coi in rrr_map:
        out.append(_param("risk reduction of acting", rrr_map[coi], r))
    else:
        out.append(_param("risk reduction of acting", "actionable_rrr", r))

    hc = _haircut(row, evidence_haircut)
    if hc != 1.0:
        out.append(_assumed("evidence weight", hc,
                            f"evidence weight for "
                            f"{row.get('source_category') or 'its source'}"))

    c = float(row.get("intervention") or 0.0)
    if a is not None and a.intervention_cost is not None:
        out.append(_anchor_value("cost of acting", a, a.intervention_cost,
                                 "usd"))
    elif str(row.get("intervention_basis") or "") == "gene_specific":
        out.append(_anchor_field("cost of acting", gene, "cost", c))
    elif str(row.get("intervention_basis") or "") == "protocol_schedule_in_window":
        # The protocol's procedures inside the window at sourced unit prices
        # (econ.pool_inputs.window_cost). No anchor cost field is verified,
        # so it stays an assumption until one is (audit round 8, T: the
        # branch that promised DERIVED could never run).
        out.append(_assumed("cost of acting", c,
                            row.get("intervention_note") or
                            "protocol schedule inside the window"))
    else:
        out.append(_param("cost of acting", "intervention_cost_standard", c))

    cost_key, qaly_key = _ee.COI_KEY_TO_PARAM[coi]
    q = _qaly_override(row)
    if q is None or abs(q - float(_ep.value(qaly_key))) <= 1e-9:
        # The condition anchor's own figure, or a curated figure equal to it.
        out.append(_param("QALYs lost per case", qaly_key))
    else:
        out.append(_assumed("QALYs lost per case", q,
                            "curated finding table (no source for this figure)"))
    out.append(_param("cost of illness per case", cost_key))
    out += _param_price_input(cost_key)
    if coi not in _ee.EFFECT_ALREADY_NET_OF_ADHERENCE:
        out.append(_param("adherence",
                          _ee.ADHERENCE_BY_COI_KEY.get(coi, "adherence_default")))
    return out


#: ONE COURSE OF ACTION PER DISEASE, ITS EFFECT ONCE. Two findings pointing at
#: the same disease lead to the same action (a statin, surveillance); the
#: engine already charges that action's cost once (`intervention_cost`, the
#: most expensive single one). The benefit side follows the same rule: the
#: pool takes the strongest single measured effect, not a combination of the
#: same action with itself. This replaces two uncited parameters -- a 0.5
#: weight on each further signal and a 0.6 cap -- for the modeled total only;
#: the reference case keeps its own rule.
ONE_ACTION_PER_DISEASE = {"correlated_signal_penalty": 0.0,
                          "max_combined_rrr": 1.0}


def _pgx_basis(row: dict) -> str:
    effect = str(row.get("cea_effect_status") or "")
    if effect == "MEASURED_NULL":
        return BASIS_MEASURED_NULL
    if (effect in ("RANDOMISED_CONCURRENT", "PROSPECTIVE_MATCHED_DENOMINATOR")
            and row.get("cea_parameter_status") == "COST_AND_UTILITY_SOURCED"):
        return BASIS_SOURCED
    return BASIS_DEFAULT


_PMID = re.compile(r"PMID[:\s]*(\d{6,9})")


def _pgx_effect_citation(gene: str) -> str:
    """The trial a curated gene-drug effect is read from, when the PGx
    qualification registry records a randomized or prospective one."""
    try:
        from econ.pathways.pgx import pgx_value_qualification as _q
    except ImportError:          # pragma: no cover - registry is in-repo
        return ""
    q = _q.QUALIFICATION.get(gene)
    if q is None or str(getattr(q.tier, "value", q.tier)) not in (
            "RANDOMISED_CONCURRENT", "PROSPECTIVE_MATCHED_DENOMINATOR",
            "MEASURED_NULL"):
        return ""
    m = _PMID.search(q.effect_source)
    return f"PMID {m.group(1)}" if m else ""


def pgx_inputs(gene: str, econ: dict, *, null: bool,
               cost_per_exposure: float) -> list[Input]:
    """Every number a curated gene-drug row rests on: cited where the field's own source prints it (`curated_field_sources`,
    the map the provenance audit counts from; HEOR-RWE review 2026-11-18, L2-02), an assumption otherwise. Every row's exposure
    probability is still an assumption: no source gives one."""
    t = f"curated drug table {gene}"

    def field(name: str, key: str, unit: str = "") -> Input:
        fs = _cfs.source_of("PGX_ECONOMICS", gene, key, econ[key])
        if fs is None:
            return _assumed(name, float(econ[key]), t, unit)
        return _cited(name, float(econ[key]), fs.id, fs.basis,
                      TIER_PUBLISHED if fs.status == _cfs.SOURCED else TIER_DERIVED, unit)

    cite = _pgx_effect_citation(gene)
    rrr = 0.0 if null else float(econ["rrr"])
    effect = (_cited("risk reduction of acting (measured null)"
                     if null else "risk reduction of acting", rrr, cite)
              if cite else _assumed("risk reduction of acting", rrr, t) if null
              else field("risk reduction of acting", "rrr"))
    return [field("P(prescribed)", "p_rx"),
            field("P(adverse event | prescribed)", "p_adr"),
            effect,
            field("cost of an adverse event", "adr_cost", "usd"),
            field("QALYs lost per adverse event", "qaly_gain"),
            _param("cost of acting per exposed person", "intervention_cost_pgx",
                   cost_per_exposure)]


def drug_response_rows(fwe_rows: list[dict], pgx_table: dict, *, wtp: float,
                       horizon: float, rate: float, mcf: float,
                       cost_per_exposure: float) -> tuple[list[dict], list[dict]]:
    """Each curated gene-drug pair as a net monetary benefit on the pooled
    engine's basis, counted once per drug-keyed identity.

    The benefit side is the curated expectation the report displays --
    p_rx x p_adr x rrr x adr_cost and x qaly -- recomputed from the table when
    an upstream refusal zeroed it; a measured null sets the effect to zero,
    leaving the cost of acting. Discounted at mid-horizon and taken at the
    marginal-cost fraction, exactly as `engine.evaluate_pools` does.
    """
    disc = 1.0 / (1.0 + rate) ** (horizon / 2.0)
    out, excluded, seen = [], [], set()
    for r in fwe_rows or ():
        if r.get("kind") != "pgx":
            continue
        label = str(r.get("finding") or "")
        if r.get("registry_basis") in ("hypothetical", "cea-refuted"):
            excluded.append({"label": label, "reason": EXCL_SUPPRESSED,
                             "gene": str(r.get("gene") or ""),
                             "drug": str(r.get("drug") or "")})
            continue
        # A PHENOTYPE THAT DOES NOT CHANGE CARE IS NOT PRICED HERE EITHER
        # (2026-09-26 trio regression: a CYP2C19 rapid metabolizer whose
        # producer row carries the zero-delta reason was re-priced from the
        # legacy table at $301). Soft refusals of the generic estimate still
        # re-price (audit round 3); a zero decision delta never does.
        _zd = (str(r.get("decision_state") or "") == "ZERO_DECISION_DELTA"
               or str(r.get("not_valued_reason") or "").startswith("Valued at zero")
               or _non_actionable_phenotype(r))
        if _zd:
            excluded.append({"label": label, "method": "ZERO_DECISION_DELTA",
                             "gene": str(r.get("gene") or ""),
                             "reason": (str(r.get("not_valued_reason") or "")
                                        or "Valued at zero: this phenotype does "
                                           "not change the prescribing decision")})
            continue
        gene = str(r.get("gene") or "")
        econ = pgx_table.get(gene)
        key = r.get("canonical_benefit_id") or (gene, r.get("drug"))
        if econ is None:
            excluded.append({"label": label, "reason": EXCL_NO_MODEL})
            continue
        if key in seen:
            excluded.append({"label": label, "reason": EXCL_DUPLICATE})
            continue
        seen.add(key)
        null = _pgx_basis(r) == BASIS_MEASURED_NULL
        inputs = pgx_inputs(gene, econ, null=null,
                            cost_per_exposure=cost_per_exposure)
        p_rx, p_adr = float(econ["p_rx"]), float(econ["p_adr"])
        rrr = 0.0 if null else float(econ["rrr"])
        events = p_rx * p_adr * rrr
        cost_averted = events * float(econ["adr_cost"]) * mcf * disc
        qaly = events * float(econ["qaly_gain"]) * disc
        acting = cost_per_exposure * p_rx
        out.append({"label": label, "gene": gene, "drug": r.get("drug", ""),
                    "basis": basis_of(inputs, declared=(
                        BASIS_MEASURED_NULL if null else None)),
                    "cost_averted": round(cost_averted, 2),
                    "qaly_gained": round(qaly, 6),
                    "intervention_cost": round(acting, 2),
                    "nmb": round(qaly * wtp + cost_averted - acting, 2),
                    "inputs": [i.as_dict() for i in inputs]})
    return out, excluded


def structure_inputs(*, horizon: float, rate: float, wtp: float, mcf: float,
                     test_cost: float) -> list[Input]:
    """Model structure, stated once for the whole total: the window events
    are counted in, the discount rate, the value of a QALY, the marginal-cost
    convention and the price of the test."""
    return [_param("horizon, years", "horizon_years_personal", horizon),
            _param("discount rate", "discount_rate", rate),
            _param("willingness to pay per QALY", "wtp_per_qaly", wtp),
            _param("marginal share of an averted cost", "marginal_cost_fraction",
                   mcf),
            _param("price of the test", "cost_wgs", test_cost)]


_STATUS_RANK = {STATUS_VERIFIED: 0, STATUS_DERIVED: 0, STATUS_NEGATIVE: 0,
                STATUS_NULL: 0, STATUS_NO_CHANGE: 0, STATUS_MODELLED: 1,
                STATUS_EXPECTED: 2, STATUS_DEFAULT: 3, STATUS_NOT_CALCULATED: 4}
EXCL_SAME_DECISION = "same clinical decision as a row already counted"


#: Conditional-ledger entries that are ALTERNATIVES for a decision the
#: expected result already prices (so they are never added to it).
#: How a conditional entry relates to the decision it joins: another
#: STRATEGY (de-escalation, surgery) or another MODEL of the same strategy
#: (the default: a carrier value whose key input holds in a stated context).
_CONDITIONAL_RELATION = {"cyp2c19_p2y12_deescalation": "alternative strategies",
                         "palb2_risk_reducing_surgery": "alternative strategies"}
_ALTERNATIVE_FOR = {"cyp2c19_p2y12_deescalation": "clopidogrel",
                    "hfe_venesection_lab_driven": "hfe_venesection",
                    "palb2_risk_reducing_surgery": "carrier_palb2_surveillance"}


def highest_defensible_scenario(mt: dict, *, additive: bool = True,
                                not_summed_reason: str = "") -> dict:
    """THE HIGHEST DEFENSIBLE SCENARIO (project, 2026-09-26), never the expected
    result: for each decision, the best of its defensible alternatives -- the
    expected row, another model of the same strategy, another strategy, a
    value that holds in a stated context, alternative published inputs --
    with not acting ($0) always available, each decision ONCE. Reported as the
    UPLIFT each decision's best alternative would add to its expected row:
    never a grand total, which would add evidence-supported and research
    values together (project rule). Every component names its tier and
    assumption; an envelope for a reader, not a qualified figure.

    `additive` is the guard's verdict on the rows the uplift is built over
    (`econ.additivity`): a sum of increments over rows that may not be added is
    no more a sum than the rows are, so when it is False the uplift is None
    (with the reason) and each component is still listed on its own."""
    comps, uplift = [], 0.0
    counted = EVIDENCE_SUPPORTED | RESEARCH
    # LIKE FOR LIKE (review 2026-09-28): a value that holds per carrier in a
    # stated context can stand beside a per-carrier expected row; a value per
    # clinical event (per primary PCI) cannot be set against an expected value
    # weighted by the chance of that event, so it stays a conditional value
    # and never enters the uplift
    per_carrier = {str(c.get("label")) for c in mt.get("conditional") or ()
                   if c.get("age_at_identification") is not None}
    for rec in mt.get("selection") or ():
        sel = next((c for c in rec["considered"] if c["role"] == ROLE_SELECTED), None)
        exp = (float(sel["nmb"]) if sel and sel.get("nmb") is not None
               and sel.get("status") in counted else 0.0)
        alts = [(0.0, {"label": "not acting", "role": "not acting", "status": "-",
                       "reason": "the status quo is always available"})]
        for c in rec["considered"]:
            if c["role"] == ROLE_CONDITIONAL and str(c.get("label")) not in per_carrier:
                continue
            # a model ranked below on the validity of its evidence is an
            # alternative modeled scenario, not the best defensible one
            # (release review round 2: the Bennette uplift)
            if c.get("validity_demoted"):
                continue
            # a scenario the engine itself calls biased, or whose comparator is not the decision's, is not a defensible alternative
            # (final correction, 2026-10-23, audit F5)
            if c.get("not_defensible"):
                continue
            v = (c.get("nmb") if c["role"] in (ROLE_ALT_MODEL, ROLE_ALT_STRATEGY)
                 else c.get("value") if c["role"] in (ROLE_CONDITIONAL, ROLE_SCENARIO)
                 else None)
            if v is not None:
                alts.append((float(v), c))
        best_v, best = max(alts, key=lambda x: x[0])
        if best_v > exp + 0.005:
            comps.append({"decision": rec["decision_key"], "expected": round(exp, 2),
                          "value": round(best_v, 2), "uplift": round(best_v - exp, 2),
                          "label": best.get("label"), "kind": best.get("role"),
                          "tier": best.get("status"),
                          "assumption": str(best.get("reason") or "")[:300]})
            uplift += best_v - exp
    return {"uplift": round(uplift, 2) if additive else None,
            "uplift_not_summed": None if additive else not_summed_reason,
            "components": comps,
            "note": ("what the best defensible alternative of each decision would "
                     "add to its expected row if its stated assumption held; never "
                     "the expected result, never a qualified figure, never added "
                     "to either total")}


#: THE PROJECT'S THREE SITUATIONS (2026-09-26). Candidates for one clinical
#: decision (`decision_key`) are MODELS OF ONE STRATEGY (the same intervention
#: against the same comparator, valued by different sources or inputs: the
#: primary is chosen on evidence and applicability, never on size, and the
#: others stay visible as labeled alternatives) or ALTERNATIVE STRATEGIES
#: (mutually exclusive courses of action for the decision: the highest
#: expected NMB among the supported ones is chosen; a higher research-only
#: strategy stays visible and never replaces an evidence-supported one).
#: Candidates for DIFFERENT decisions are compatible interventions for
#: different outcomes and each counts; overlap is removed upstream, where a
#: value claims the disease rows it prices. A candidate's strategy is its
#: `strategy` (default: the decision itself, i.e. one strategy).
REL_SINGLE = "single candidate"
REL_MODELS = "models of one strategy"
REL_STRATEGIES = "alternative strategies"
ROLE_SELECTED, ROLE_ALT_MODEL, ROLE_ALT_STRATEGY = (
    "selected", "alternative model", "alternative strategy")
ROLE_NOT_APPLICABLE, ROLE_CONDITIONAL, ROLE_SCENARIO = (
    "not applicable", "conditional", "alternative inputs (scenario)")

#: Inputs saying a row does not fit THIS person as its source measured it.
_APPLICABILITY_CAVEATS = frozenset({"age at identification", "age extension",
                                    "age not observed", "sex not resolved",
                                    "indication of the planned start",
                                    # a source population unlike the person's
                                    # is a fit caveat (review 2026-09-28)
                                    "source population"})

#: EVIDENCE VALIDITY BEFORE FIT (review 2026-09-28). A model whose QALY
#: difference is not a preference-based QALY (a visual analogue scale, a
#: non-randomized comparison) is not a valid input to an NMB; it ranks below
#: a model with preference-based QALYs whatever the counts of fit caveats or
#: assumptions. Written as a rule and applied to every row alike; a model's
#: structural assumptions (a horizon beyond the trials) limit its class but
#: do not make its QALY invalid.
_VALIDITY_CAVEATS = frozenset({"comparison valid as a QALY difference"})


def _invalid_qaly(r: dict) -> int:
    return sum(1 for i in r.get("inputs") or ()
               if i.get("name") in _VALIDITY_CAVEATS)

#: PENETRANCE VALIDITY BEFORE FIT (review round 2, 2026-09-28; release pass
#: 3: read from each model's CITED penetrance source, `penetrance_basis`,
#: never from a caveat string). A model whose penetrance comes from family-
#: based estimates not corrected for ascertainment overstates the value to a
#: carrier found by a genome-first screen; it ranks below a corrected or
#: genotype-first model whatever the counts of fit caveats, the age gap or
#: assumptions. Four categories, kept distinct: genotype-first; family-based,
#: ascertainment-corrected; family-based, not corrected; not stated ("").
#: Rank: corrected or genotype-first first, a source that does not say next,
#: uncorrected family-based last.
_PENETRANCE_RANK = {"genotype-first": 0, "family-based, ascertainment-corrected": 0,
                    "": 1, "family-based, not corrected": 2}


def _unselected_penetrance(r: dict) -> int:
    """The model's penetrance-source rank, from its cited field. A row with no
    penetrance at all (a drug decision) ranks 0."""
    if "penetrance_basis" not in r:
        return 0
    return _PENETRANCE_RANK.get(str(r.get("penetrance_basis") or ""), 1)

#: models of one strategy that are separate Decisions: (group key, strategy)
_DECISION_GROUP = {"antidepressant_selection": "antidepressant_selection",
                   "antidepressant_long_horizon": "antidepressant_selection"}

#: the genes whose drugs the decision's exposure measures: the antidepressant
#: exposure is citalopram starts, which CPIC guides by CYP2C19 only
_EXPOSURE_GENES = {"antidepressant_selection": frozenset({"CYP2C19"}),
                   "antidepressant_long_horizon": frozenset({"CYP2C19"})}


def _applicability(r: dict) -> int:
    return sum(1 for i in r.get("inputs") or ()
               if i.get("name") in _APPLICABILITY_CAVEATS)


def _n_assumed(r: dict) -> int:
    return sum(1 for i in r.get("inputs") or ()
               if i.get("tier") == TIER_ASSUMPTION)


def _model_rank(r: dict) -> tuple:
    """Primary model of one strategy: better evidence, then a valid
    (preference-based) QALY measure, then better fit to the person (fewer
    applicability caveats, a source age closer to theirs), then fewer
    assumption-tier inputs; the name only breaks an exact tie. Neither the
    value nor whether the model is published or built here enters."""
    return (_STATUS_RANK.get(r.get("status"), 5), _invalid_qaly(r),
            _unselected_penetrance(r), _applicability(r),
            round(float(r.get("_age_gap", 0.0)), 6), _n_assumed(r),
            str(r.get("decision")))


_PLAIN_STATUS = {STATUS_VERIFIED: "fully sourced", STATUS_DERIVED: "derived from sourced inputs", STATUS_NEGATIVE: "fully sourced",
                 STATUS_NULL: "a measured null", STATUS_NO_CHANGE: "a guideline-supported no change",
                 STATUS_MODELLED: "modeled with stated assumptions", STATUS_EXPECTED: "expected once validated",
                 STATUS_DEFAULT: "hypothetical, resting on stated assumptions", STATUS_NOT_CALCULATED: "not calculated"}


def _penetrance_basis_words(winner: dict) -> str:
    """What the selected model's penetrance rests on, in the words that are true of it (a model calibrated to a genotype-first cohort is
    not "corrected for ascertainment"; A19)."""
    if str(winner.get("penetrance_basis") or "") == "genotype-first":
        return "from carriers found by genotyping a whole cohort, not through disease"
    return "corrected for ascertainment"


def _lost_on(loser: dict, winner: dict) -> str:
    """Why a model of the strategy was not the one selected, in plain words:
    the evidence reason only, never the ranking's order of precedence
    (release review round 2, 2026-09-28: the reasons printed the rule and its
    tie-break sequence verbatim)."""
    a, b = _model_rank(loser), _model_rank(winner)
    if a[0] != b[0]:
        out = (f"less evidence-supported ({_PLAIN_STATUS.get(loser.get('status'), 'weaker')} against "
               f"{_PLAIN_STATUS.get(winner.get('status'), 'stronger')})")
        # AND ITS VALIDITY, WHERE THAT IS WORSE TOO (R4 M3, 2026-10-24): a model ranked below on status AND on its penetrance is not a
        # defensible alternative either, and the reason says so
        if a[1] > b[1]:
            out += "; and its QALY difference is not a preference-based QALY"
        elif a[2] > b[2]:
            out += ("; and its penetrance comes from family-based estimates not corrected for ascertainment, so it likely overstates the "
                    "value to a carrier found by a genome-first screen"
                    if str(loser.get("penetrance_basis") or "") == "family-based, not corrected" else
                    "; and its source does not state where its penetrance estimates come from, while the selected model's are "
                    + _penetrance_basis_words(winner))
        return out
    if a[1] != b[1]:
        return "its QALY difference is not a preference-based QALY"
    if a[2] != b[2]:
        if str(loser.get("penetrance_basis") or "") == "family-based, not corrected":
            return ("its penetrance comes from family-based estimates not corrected for "
                    "ascertainment, so it likely overstates the value to a carrier found "
                    "by a genome-first screen")
        return ("its source does not state where its penetrance estimates come from, while the selected model's are "
                + _penetrance_basis_words(winner))
    if a[3] != b[3]:
        return ("it fits this person less well ("
                + ", ".join(sorted({i['name'] for i in loser.get('inputs') or ()
                                    if i.get('name') in _APPLICABILITY_CAVEATS}))
                + ")")
    if a[4] != b[4]:
        return "its source age is further from the person's age"
    if a[5] != b[5]:
        return "it rests on more assumptions"
    return "an alternative model of equal standing"


#: Why an alternative model's scenario is never a defensible uplift (A11, the D-045 follow-up). A model that was not selected
#: lost on its evidence, so its scenario cannot be offered as a defensible alternative to the selected model's value;
#: `highest_defensible_scenario` skips any scenario that carries this flag.
ALT_MODEL_SCENARIO_NOT_DEFENSIBLE = (
    "a scenario of a model that was not selected: listed so that it does not disappear, never counted or added, and not "
    "offered as a defensible alternative to the selected model's value")


def _alt_model_scenario(r: dict) -> dict:
    """The scenario of an ALTERNATIVE MODEL (a row that lost the selection), as a selection-record entry (A11, D-045 follow-up).

    The record took scenarios only from counted rows, so a model that was selected before a decision (D-045: the engine's Lynch
    model, once its marginal-cost fraction became an assumption) lost its scenario from the record when it lost the selection.
    The entry names the model's own decision and says in its reason that it is the alternative model's scenario, not the selected
    model's. It is flagged not defensible (the row's own flag, if it has one, is kept beside the standard sentence), so
    `highest_defensible_scenario` never reads it, and it is never in a total."""
    own = str(r.get("scenario_not_defensible") or "").strip()
    return {"decision": r.get("decision"), "label": r.get("label"), "role": ROLE_SCENARIO, "value": r["scenario_value"],
            "status": "SCENARIO", "scenario_of": ROLE_ALT_MODEL,
            "reason": "the alternative model's scenario, not the selected model's: "
                      + str(r.get("scenario_assumption") or "no assumption stated").strip(),
            "not_defensible": ALT_MODEL_SCENARIO_NOT_DEFENSIBLE + (f" (its own flag: {own})" if own else ""),
            "in_total": False}


def _cand(r: dict, role: str, reason: str) -> dict:
    return {"decision": r.get("decision"), "label": r.get("label"),
            "strategy": r.get("strategy") or r.get("decision_key") or r.get("decision"),
            "source": "; ".join(r.get("sources") or ()), "status": r.get("status"),
            "nmb": r.get("nmb"), "value_if_exposed": r.get("value_if_exposed"),
            "role": role, "reason": reason, "in_total": role == ROLE_SELECTED}


def one_per_decision(rows: list[dict]) -> tuple[list[dict], list[dict], list[dict]]:
    """ONE REALIZED CLINICAL COURSE OF ACTION IS VALUED ONCE, however many
    findings or sources point to it (a familial hypercholesterolemia variant,
    a CAD score and an Lp(a) signal all lead to one statin). Returns the rows
    counted, the rows not counted (each naming the one it defers to), and one
    SELECTION RECORD per decision: every candidate considered, its role, and
    why it was or was not selected -- so no candidate disappears silently."""
    # A CARRIER OWNS ITS DECISION (audit M3): a polygenic row's value is for
    # an adult the conventional pathway would not treat; a carrier of the
    # monogenic finding is treated regardless of the score, so the polygenic
    # row does not apply to them, whatever its evidence tier. (Applicability,
    # not a preference for carrier rows: that tie-break is gone, 2026-09-26.)
    carrier_keys = {r.get("decision_key") or r["decision"] for r in rows
                    if r.get("priority") == 0}
    polygenic = [r for r in rows if (r.get("decision_key") or r["decision"])
                 in carrier_keys and int(r.get("priority", 1)) >= 2]
    rows = [r for r in rows if r not in polygenic]
    groups: dict[str, list[dict]] = {}
    for r in rows:
        groups.setdefault(r.get("decision_key") or r["decision"], []).append(r)
    chosen_of: dict[str, dict] = {}
    selection: list[dict] = []
    for k, cands in groups.items():
        by_strategy: dict[str, list[dict]] = {}
        for r in cands:
            by_strategy.setdefault(r.get("strategy") or k, []).append(r)
        primary = {st: min(rs, key=_model_rank) for st, rs in by_strategy.items()}
        prim = sorted(primary.values(), key=_model_rank)
        supported = [r for r in prim if r.get("status") in EVIDENCE_SUPPORTED]
        research = [r for r in prim if r.get("status") in RESEARCH]
        pool = supported or research or prim
        # among strategies: the highest expected NMB of the supported pool
        chosen = max(pool, key=lambda r: float(r.get("nmb") or 0.0)) if len(pool) > 1 else pool[0]
        chosen_of[k] = chosen
        rel = (REL_SINGLE if len(cands) == 1 else REL_MODELS if len(by_strategy) == 1
               else REL_STRATEGIES)
        if rel == REL_SINGLE:
            why = "the only candidate for this decision"
        elif rel == REL_MODELS:
            why = ("primary model of the strategy: the best evidence and fit to "
                   "this person (not the size of its value)")
        else:
            why = ("the highest expected NMB among the "
                   + ("evidence-supported" if supported else "research")
                   + " strategies for this decision")
        considered = [_cand(chosen, ROLE_SELECTED, why)]
        for st, rs in by_strategy.items():
            p = primary[st]
            for r in sorted(rs, key=_model_rank):
                if r is chosen:
                    continue
                if r is not p or st == (chosen.get("strategy") or k):
                    win = primary[st] if r is not primary[st] else chosen
                    _c = _cand(r, ROLE_ALT_MODEL, "another model of the same strategy; "
                               + _lost_on(r, win))
                    # ranked below on the VALIDITY of its evidence (a non-
                    # preference QALY, uncorrected penetrance), not on fit: it
                    # is a sensitivity scenario, never a "defensible" uplift
                    _a, _b = _model_rank(r), _model_rank(win)
                    # WHATEVER ITS TIER (R4 M3, 2026-10-24): at an observed age of 30 the evidence-supported Guzauskas row outranks Bennette on
                    # status, the old tie condition never fired, and Bennette's $90,492 entered the "highest defensible scenario" (+$50,332)
                    _c["validity_demoted"] = bool(_a[1] > _b[1] or _a[2] > _b[2])
                    considered.append(_c)
                    # ITS OWN SCENARIO STAYS IN THE RECORD (A11, the D-045 follow-up); alternative strategies are not covered
                    if r.get("scenario_value") is not None:
                        considered.append(_alt_model_scenario(r))
                    continue
                if (p.get("status") in RESEARCH and chosen.get("status") in EVIDENCE_SUPPORTED
                        and float(p.get("nmb") or 0.0) > float(chosen.get("nmb") or 0.0)):
                    reason = ("a higher research-only strategy: shown with its "
                              "qualification, never in place of the "
                              "evidence-supported one")
                elif p not in pool:
                    reason = f"less evidence-supported ({p.get('status')})"
                else:
                    reason = "a lower expected NMB than the selected strategy"
                considered.append(_cand(p, ROLE_ALT_STRATEGY, reason))
        selection.append({"decision_key": k, "relationship": rel,
                          "selected": chosen.get("decision"),
                          "considered": considered})
    for r in polygenic:
        k = r.get("decision_key") or r["decision"]
        rec = next((x for x in selection if x["decision_key"] == k), None)
        if rec is not None:
            rec["considered"].append(_cand(r, ROLE_NOT_APPLICABLE, (
                "a polygenic value is for an adult the conventional pathway "
                "would not treat; a carrier is treated regardless (audit M3)")))
    out = [r for r in rows if chosen_of.get(r.get("decision_key") or r["decision"]) is r]
    dropped = [{"label": str(r.get("label") or ""),
                "reason": f"{EXCL_SAME_DECISION}: "
                          f"{chosen_of[r.get('decision_key') or r['decision']]['label']}"}
               for r in rows + polygenic if r not in out
               and (r.get("decision_key") or r["decision"]) in chosen_of]
    return out, dropped, selection


# ── PREPARE, an alternative aggregate scenario (never in either total) ──
# Swen 2023 (Lancet, PMID 36739136): pre-emptive 12-gene panel, clinically
# relevant ADRs 21.0% vs 27.7% in actionable patients, OR 0.70 (0.54-0.91).
# Its cost-utility analysis (PMID 41502919): per patient starting a DPWG
# index drug, +0.00178 QALY and about EUR 103.6 saved without the test cost.
# It OVERLAPS the per-drug rows (clopidogrel, warfarin, SSRIs, codeine,
# statins, irinotecan are index drugs), so it is shown as an alternative way
# to value the same pharmacogenomic findings, beside their sum, never added.
PREPARE_TRIAL, PREPARE_CUA = "PMID 36739136", "PMID 41502919"
_PREPARE_P_ANY = {40.0: {10.0: 0.42, 20.0: 0.66}, 55.0: {10.0: 0.55, 20.0: 0.80}}
EUR_PER_USD_NOTE = "Federal Reserve G.5A, 2020 annual average, 1.1410 USD per EUR"


def prepare_scenario(*, age, horizon: float, rate: float, wtp: float,
                     per_drug_sum: float | None) -> dict:
    band = 55.0 if age is None else min(_PREPARE_P_ANY, key=lambda a: abs(a - age))
    p = _PREPARE_P_ANY[band].get(horizon) or _over_horizon(
        _PREPARE_P_ANY[band][10.0], 10.0, horizon)
    # the CUA states no price year: converted at the 2020 rate, NOT restated
    # (closure pass, 2026-09-28: the same rule as Butzke; nominal)
    per = 0.00178 * wtp + 103.6 * 1.1410
    disc = 1.0 / (1.0 + rate) ** (horizon / 2.0)
    inputs = [_cited("QALYs gained per patient starting an index drug", 0.00178,
                     PREPARE_CUA),
              _cited("EUR saved per patient, pre-emptive (test cost excluded)",
                     103.6, PREPARE_CUA, unit="eur"),
              _assumed("price year of the CUA's costs", 0.0,
                       "not stated in the source: euros converted at the 2020 "
                       "rate and not restated (nominal)"),
              _cited("USD per EUR, 2020", 1.1410, EUR_PER_USD_NOTE),
              _assumed("P(starting any DPWG index drug)", p,
                       "VA pharmacy data with an English cohort's age pattern "
                       "(research/pgx_carrier_exposure.md); not re-verified")]
    if age is None:
        inputs.append(_assumed("age not observed", band, f"taken as {band:g}"))
    return {"label": "PREPARE pre-emptive panel (population testing-strategy value)",
            "role": ("a testing-strategy average over everyone tested with the panel, "
                     "not this genotype's value; nominal (source price year not stated); "
                     "never added to either total"),
            "price_basis": "nominal: source price year not stated",
            "value_if_initiating": round(per, 2), "p_any_index_drug": p,
            "value_today": round(p * per * disc, 2),
            "status": status_of(BASIS_DERIVED, inputs, per),
            # None: the per-drug rows are not additive (`econ.additivity`)
            "per_drug_rows_sum": (None if per_drug_sum is None
                                  else round(per_drug_sum, 2)),
            "sources": [PREPARE_TRIAL, PREPARE_CUA],
            "inputs": [i.as_dict() for i in inputs]}


#: A second value of a QALY, shown beside the engine's (project, 2026-09-25):
#: $150,000 is the upper end of the US range ICER reports ($100,000-150,000),
#: a nominal figure ICER applies in current dollars, so it is not restated.
#: A threshold choice, not new evidence; both figures are recomputed in full.
ALT_WTP = _ep.ICER_BENCHMARK_RANGE[1]


def build(*, age_attribute: dict | None = None, **kw) -> dict:
    """The modeled total (see `_build`), with the run's AGE PROVENANCE.

    `age_attribute` is the pipeline's `PersonAttribute` dict for `age`. When
    its provenance is a STATED ASSUMPTION (`--age-source`), every row whose
    value reads the age carries the input "age stated, not observed" and is
    research, never evidence-supported: the value is computed at the stated
    age and shown, and it is not a claim about this person. An observed or
    self-reported age changes nothing. `None` (a nested branch build)
    inherits the enclosing run's state rather than resetting it.
    """
    if age_attribute is None:
        return _build(**kw)
    why = ""
    if (kw.get("age") is not None
            and str(age_attribute.get("provenance") or "") == "stated_assumption"):
        why = str(age_attribute.get("note")
                  or "the age was stated for this run, not observed")
    # the scenario build below must start from the same, unmutated rows
    import copy as _copy
    kw_at = _copy.deepcopy(kw) if why else None
    tok = _STATED_AGE.set(why)
    try:
        out = _build(**kw)
    finally:
        _STATED_AGE.reset(tok)
    if why and out.get("available", True):
        _attach_scenario_at_stated_age(out, _build(**kw_at), float(kw["age"]), why)
    if out.get("available", True):
        out["age_basis"] = {
            "value": kw.get("age"),
            "provenance": str(age_attribute.get("provenance") or ""),
            "note": str(age_attribute.get("note") or ""),
            "stated_assumption": bool(why),
            "rule": ("an age-dependent value computed at a stated age carries "
                     "the input '" + AGE_STATED_INPUT + "' and is research")}
        if why:
            out["age_observed"] = False
    return out


#: The lists whose rows carry a status, and the name each row is keyed by.
_STATUS_LISTS = ("conditions", "drug_response", "decisions", "no_change_in_care",
                 "alternatives", "conditional", "other_beneficiaries")


def _row_name(r: dict) -> str:
    return str(r.get("decision") or r.get("condition") or r.get("key")
               or r.get("gene") or r.get("label") or "")


_CALLS_DISCLAIMER = ("Genomic calls in this proof of concept have not been independently "
                     "confirmed by a clinical laboratory and are not diagnostic results.")


def _public_input_mt() -> bool:
    try:
        from core.input_provenance import PUBLIC_BENCHMARK, current
        return current().kind == PUBLIC_BENCHMARK
    except (ImportError, AttributeError):     # no provenance module, or a recorded object without `kind`
        return False


def _findings_phrase() -> str:
    """The project's framing names public findings only when the input IS a
    declared public genome (review 2026-09-28: the phrase was fixed text)."""
    try:
        from core.input_provenance import PUBLIC_BENCHMARK, current
        if current().kind == PUBLIC_BENCHMARK:
            # the project's replacement wording (release pass 3, 2026-09-28):
            # "verified" implied a clinical confirmation that never happened
            return "genomic findings identified from publicly available research datasets"
    except (ImportError, AttributeError):     # no provenance module, or a recorded object without `kind`
        pass
    return "this genome's findings"


def _attach_scenario_at_stated_age(out: dict, at: dict, age: float,
                                   why: str) -> None:
    """THE STANDARDIZED SCENARIO AT THE STATED AGE (project, 2026-09-27).

    AN ISOLATED HYPOTHETICAL. `at` is a separate build of the same rows as if
    the stated age were the donor's observed age: the same values, only the
    stated-age input absent. Its statuses are therefore the MODEL EVIDENCE at
    that age, kept apart from whether the age -- the context -- matches the
    donor, which it is not shown to. It never writes to the donor's age
    provenance (`age_basis` stays a stated assumption, every age-dependent
    row keeps its "age stated, not observed" input and its research status);
    it only adds `hypothetical_status_if_age_observed` beside each row's own
    status, and this block. Its evidence-supported value is "the modeled net
    monetary benefit at the assumed age": the rows every model input of which
    is sourced, measured nulls and fully sourced losses included.
    """
    at_status = {(k, _row_name(r)): r.get("status")
                 for k in _STATUS_LISTS for r in at.get(k) or ()}
    at_nmb = {(k, _row_name(r)): r.get("nmb")
              for k in _STATUS_LISTS for r in at.get(k) or ()}
    supported, limited, drift = [], [], []
    for k in _STATUS_LISTS:
        for r in out.get(k) or ():
            key = (k, _row_name(r))
            st = at_status.get(key)
            if st is None:
                continue
            r["hypothetical_status_if_age_observed"] = st
            if k in ("conditions", "drug_response", "decisions") and r.get("nmb") is not None:
                if at_nmb.get(key) is not None and abs(float(at_nmb[key])
                                                       - float(r["nmb"])) > 0.005:
                    drift.append(_row_name(r))
                (supported if st in EVIDENCE_SUPPORTED else
                 limited if st in RESEARCH else []).append(_row_name(r))
    u = at.get("uncertainty") or {}
    # A SUPPORTED SET THE GUARD REFUSED HAS NO VALUE EITHER (2026-10-08): not
    # "none supported" (rows exist) and not $0 -- not summed, with its reason
    _refused = (at.get("not_summed") or {}).get("evidence_supported_value")
    out["scenario_at_stated_age"] = {
        "age": age, "provenance": "stated_assumption", "age_note": why,
        "hypothetical": True,
        "isolated_from": ("the donor's age provenance and every row's own "
                          "qualification, which it never changes"),
        "title": ("Standardized economic scenarios: age "
                  f"{age:g}, using " + _findings_phrase()),
        # printed beside the title on every surface (the project's wording)
        "calls_disclaimer": (_CALLS_DISCLAIMER if _public_input_mt() else ""),
        "label": f"Modeled net monetary benefit at assumed age {age:g}",
        # NO SUPPORTED ROW IS NOT $0 (B1, 2026-09-27): an empty set of
        # supported rows has no value; a measured null is a supported row
        "value": at.get("evidence_supported_value") if supported else None,
        "not_summed": _refused if supported else None,
        "none_supported_reason": (_refused if supported and _refused else
                                  "" if supported else
                                  "no decision has every model input sourced at the assumed age, so no value is supported there (an empty set, not a measured zero)"),
        "rows": supported,
        "further_limited_value": at.get("research_value"),
        "further_limited_rows": limited,
        "value_net_of_test": at.get("value_net_of_test"),
        "at_alt_wtp": (at.get("at_alt_wtp") or {}).get("evidence_supported_value"),
        "uncertainty": u.get("evidence"),
        "further_limited_uncertainty": u.get("research"),
        "donor_context": ("not established with available context: the "
                          f"donor's age is not observed; {age:g} is assumed "
                          "for every sample"),
        # the two builds must price every row identically; a difference
        # would mean the scenario is not the same calculation
        "value_drift_rows": drift,
        "rule": ("an isolated hypothetical: the same calculation as if the "
                 "stated age were the donor's observed age; its "
                 "evidence-supported rows are the supported calculation at "
                 "that age. A standardized scenario, not the donor's value: "
                 "the donor's age stays a stated assumption and no row's "
                 "qualification changes")}


def _build(*, disease_rows: list[dict], fwe_rows: list[dict], pgx_table: dict,
          evidence_haircut, wtp: float, test_cost: float,
          carrier_candidates=(), labs: dict | None = None,
          reproductive_carriers=(), held_candidates=(),
          sex: str | None = None, age: float | None = None,
          sequencing_sunk: bool = True,
          planned_drugs=None, current_drugs=None,
          alt_wtp: float | None = ALT_WTP,
          sex_context: dict | None = None,
          pgx_called=None,
          pgx_genotypes: dict | None = None,
          _sex_branch: bool = False) -> dict:
    """The modeled total, its rows and their sources, what was left out and
    why, and how much of it rests on defaults.

    `sequencing_sunk`: the genome has already been sequenced, so its price is
    sunk and does not change what acting on the findings is worth (project,
    2026-09-25). The figure net of the test (`value_net_of_test`) is returned
    beside as a RETROSPECTIVE figure on this genome's observed findings
    (`value_net_of_test_basis`): the findings less the price paid. It is not
    the expected value for someone deciding whether to be sequenced, which
    averages over findings not yet known; with False the test is charged once.

    `planned_drugs` / `current_drugs`: drugs (or a planned general
    anesthetic) the person states at intake; see `decision_rows`."""
    (planned, current, horizon, rate, mcf, per_exposure, _cand_rows, disease_rows, fwe_rows,
     _pgx_unresolved, by_decision, no_change, routed) = _intake_and_routing(
        disease_rows=disease_rows, fwe_rows=fwe_rows, carrier_candidates=carrier_candidates,
        planned_drugs=planned_drugs, current_drugs=current_drugs, pgx_called=pgx_called, age=age)
    wellness_found, wellness_no_change = _wellness_findings(disease_rows, age, sex)
    _routed = _routing_test(routed, by_decision, no_change)
    routed_out = _routed_out_rows(disease_rows, fwe_rows, no_change, wellness_no_change, _routed)
    carriers, carrier_excluded, carrier_labels, other_beneficiaries, conditional = _carrier_ledger(
        disease_rows, _cand_rows, _routed, by_decision, wtp=wtp, sex=sex, age=age,
        current=current, labs=labs)
    carrier_excluded = _iron_lab_gate(carriers, carrier_excluded, conditional, labs, sex)
    conditional = _cyp2c19_deescalation(fwe_rows, conditional, wtp)
    conditional = _palb2_surgery(carriers, carrier_excluded, conditional, sex, wtp)
    routed_out = _route_carrier_labels(carriers, conditional, carrier_labels, carrier_excluded,
                                       disease_rows, _cand_rows, routed_out)
    included, excluded, pgx, pgx_excluded, decisions = _first_ledgers(
        disease_rows, fwe_rows, _routed, carrier_labels, carrier_excluded, pgx_table,
        wtp=wtp, horizon=horizon, rate=rate, mcf=mcf, per_exposure=per_exposure,
        _cand_rows=_cand_rows, by_decision=by_decision, age=age, planned=planned,
        current=current, sex=sex)
    decisions = _drop_not_a_carrier_null(decisions, routed_out, excluded)
    decisions = _drop_not_established_for_gene(decisions, routed_out, excluded)
    decisions, testing_strategy, _appl_no_change, _appl_outcome = _person_applicability(
        decisions, fwe_rows, routed_out, excluded, wtp)
    decisions, conditional = _ryr1_emhg_gate(
        decisions, conditional, disease_rows, fwe_rows, routed_out, carrier_excluded, excluded,
        _appl_outcome, _appl_no_change)
    _zero_routed_by_drug_guideline(routed_out, fwe_rows)
    _resolve_and_share(pgx_excluded, fwe_rows, _appl_outcome, decisions, routed_out, excluded)
    _nat2_unresolved(by_decision, disease_rows, fwe_rows, excluded)
    decisions += carriers
    prs_out = _prs_decisions(fwe_rows, decisions, excluded, conditional, labs=labs, age=age,
                             sex=sex, current=current, wtp=wtp)
    decisions, included, excluded = _polygenic_decisions(
        decisions, carrier_excluded, prs_out, fwe_rows, included, excluded, sex=sex, age=age)
    included, excluded = _prepare_pool_rows(included, excluded, evidence_haircut,
                                            sex=sex, age=age, horizon=horizon)
    unchanged = _no_change_and_wellness(_appl_no_change, no_change, wellness_no_change,
                                        wellness_found, decisions, age)
    included, excluded, conditions = _engine_conditions(
        included, excluded, evidence_haircut, sex=sex, wtp=wtp, horizon=horizon,
        test_cost=test_cost)
    decisions, excluded, selection, _alternatives = _status_and_selection(
        conditions, pgx, decisions, unchanged, fwe_rows, excluded, age=age, wtp=wtp)
    tiers = _additivity_tiers(conditions, pgx, decisions, unchanged, rate=rate,
                              sequencing_sunk=sequencing_sunk)
    totals = _totals_and_coverage(tiers, sequencing_sunk=sequencing_sunk, test_cost=test_cost)
    uncertainty, structure, uncited, citations, pgx_decision_sum = _uncertainty_and_sources(
        tiers, totals, wtp=wtp, age=age, horizon=horizon, rate=rate, mcf=mcf,
        test_cost=test_cost)
    rebuild = dict(disease_rows=disease_rows, fwe_rows=fwe_rows,
                   carrier_candidates=carrier_candidates, labs=labs,
                   reproductive_carriers=reproductive_carriers, pgx_table=pgx_table,
                   evidence_haircut=evidence_haircut, test_cost=test_cost, age=age,
                   sequencing_sunk=sequencing_sunk, planned_drugs=planned_drugs,
                   current_drugs=current_drugs, pgx_called=pgx_called)
    alt = _alt_wtp_values(decisions, wtp=wtp, alt_wtp=alt_wtp, sex=sex, **rebuild)
    out = _assemble_output(
        tiers, totals, included=included, pgx=pgx, decisions=decisions, unchanged=unchanged,
        alt=alt, uncertainty=uncertainty, test_cost=test_cost, sequencing_sunk=sequencing_sunk,
        horizon=horizon, wtp=wtp, rate=rate, age=age, planned=planned, current=current,
        sex=sex, conditions=conditions, conditional=conditional, disease_rows=disease_rows,
        fwe_rows=fwe_rows, _cand_rows=_cand_rows, reproductive_carriers=reproductive_carriers,
        routed_out=routed_out, excluded=excluded, pgx_excluded=pgx_excluded,
        _pgx_unresolved=_pgx_unresolved, other_beneficiaries=other_beneficiaries,
        testing_strategy=testing_strategy, pgx_decision_sum=pgx_decision_sum,
        structure=structure, uncited=uncited, citations=citations)
    inv = _annotate_reference_and_methods(out, decisions, disease_rows, fwe_rows, _cand_rows)
    _attach_sex_context(out, sex_context=sex_context, _sex_branch=_sex_branch, wtp=wtp, sex=sex,
                        **rebuild)
    _merge_selection(out, decisions, selection, _alternatives, inv)
    _finish_output(out, tiers.research, tiers.verdict_all, disease_rows=disease_rows,
                   carrier_candidates=carrier_candidates, held_candidates=held_candidates,
                   wtp=wtp, sex=sex, age=age, current=current, labs=labs, fwe_rows=fwe_rows, pgx_genotypes=pgx_genotypes)
    return out


def _row_estimates_for(out: dict, rows, *, wtp: float, sex, labs=None, pgx_genotypes=None, age=None) -> list[dict]:
    """RC2: labeled estimates for rows that would carry no figure, shown beside their verdicts and never in a total. The half-called
    warfarin gene is read from the build's own excluded rows."""
    from econ.totals import row_estimates as _row_estimates
    return _row_estimates.build(pgx_unresolved=list(out.get("excluded") or ()), rows=rows, wtp=wtp, sex=sex, labs=labs, warfarin_genotypes=pgx_genotypes, age=age)


def _intake_and_routing(*, disease_rows, fwe_rows, carrier_candidates, planned_drugs,
                        current_drugs, pgx_called, age):
    """The stated drugs, the model structure, the technically unresolved PGx rows and the routed genes."""
    planned = {str(x).strip().lower() for x in planned_drugs or () if str(x).strip()}
    current = {str(x).strip().lower() for x in current_drugs or () if str(x).strip()}
    horizon = float(_ep.value("horizon_years_personal"))
    rate = float(_ep.value("discount_rate"))
    mcf = float(_ep.value("marginal_cost_fraction"))
    per_exposure = float(_ep.value("intervention_cost_pgx"))
    _cand_rows = [dict(r, _no_anchor=True) for r in carrier_candidates or ()]
    disease_rows, _unres_d = technically_unresolved_pgx(disease_rows, pgx_called, age)
    fwe_rows, _unres_f = technically_unresolved_pgx(fwe_rows, pgx_called, age)
    _pgx_unresolved = _unres_d + [x for x in _unres_f if x not in _unres_d]
    by_decision, no_change = routed_genes(list(disease_rows) + _cand_rows, fwe_rows)
    routed = by_decision | no_change
    return (planned, current, horizon, rate, mcf, per_exposure, _cand_rows, disease_rows,
            fwe_rows, _pgx_unresolved, by_decision, no_change, routed)


def _wellness_null(r):
    """The wellness-null key a disease row matches, or None."""
    lab = str(r.get("label") or r.get("finding") or "").lower()
    pid = str(r.get("economic_pathway_id") or "")
    return next((k for k, (prefix, _w, _s) in WELLNESS_NULLS.items()
                 if pid.startswith(prefix) and k in lab), None)


def _wellness_findings(disease_rows, age, sex):
    """The wellness nulls found, and those outside their trial's population at this age."""
    wellness_found = sorted({k for r in disease_rows
                             if (k := _wellness_null(r))})
    wellness_no_change = {k for k in wellness_found
                          if wellness_outside_trial(k, age, sex)}
    return wellness_found, wellness_no_change


def _routing_test(routed, by_decision, no_change):
    """The test of whether a row is priced by a routed gene's decision rather than on its own."""
    def _routed(r):
        """A disease row of a routed gene is priced by its decision. A
        drug-response row is, only when its drug IS one of that gene's
        decisions (or names no drug); CYP2C19/clopidogrel keeps its own."""
        if r.get("registry_basis") == "hypothetical" or _typed_first(r):
            return False
        if r.get("kind") != "pgx" and _wellness_null(r):
            return True
        if not (_genes(r) & routed):
            return False
        # audit round 2 (M1): a no-change gene's row is routed to the
        # no-change table only if the row itself is the variant / state the
        # source addresses (CHEK2 c.1100delC beside an I157T row is not)
        if not (_genes(r) & by_decision) and any(
                g in _NO_CHANGE_ONLY_IF and not _NO_CHANGE_ONLY_IF[g](r)
                for g in _genes(r) & no_change):
            return False
        if r.get("kind") != "pgx":
            return True
        drug = str(r.get("drug") or "").strip().lower()
        if not drug or any(g in no_change for g in _genes(r)):
            return True
        dec = DRUG_DECISION.get(drug) or next(
            (v for k, v in DRUG_DECISION.items() if k in drug), None)
        return any(dec in GENE_DECISIONS.get(g, ()) for g in _genes(r))
    return _routed


def decisions_of(drug, genes) -> tuple[str, ...]:
    """The decisions that price a finding, keyed (gene, drug, decision), never on the gene alone (external review, 2026-11-24).

    A finding that names a drug is priced by the decisions of THAT drug at its genes: the drug's registered decision
    (`DRUG_DECISION`), the models of the same strategy (`_DECISION_GROUP`) and every decision whose trigger or start drug the
    name contains. Every drug the finding names counts ("codeine / antidepressants" is two). A finding that names no drug, or a
    drug none of its genes' decisions values, is priced by all of its genes' decisions: the gene is then the only key there is.
    The decisions of another drug of the same gene are never the finding's (CYP2C19 clopidogrel is not priced by the SSRI
    decisions that CYP2C19 also routes), so a verdict about them cannot be written onto it."""
    own = {k for g in set(genes or ()) for k in GENE_DECISIONS.get(g, ())}
    return tuple(sorted((named_decisions(drug) & own) or own))


def named_decisions(drug) -> set[str]:
    """The decisions a drug name keys, whatever the gene: its registered decision (`DRUG_DECISION`), the models of the same strategy
    (`_DECISION_GROUP`) and every decision whose trigger or start drug the name contains, for every drug it names. Empty when it names
    none of them (ondansetron)."""
    named: set[str] = set()
    for n in (x.strip() for x in re.split(r"[/(),;]", str(drug or "").lower())):
        if not n:
            continue
        base = DRUG_DECISION.get(n) or next((v for k, v in DRUG_DECISION.items() if k in n), None)
        if base:
            grp = _DECISION_GROUP.get(base)
            named |= {base} | {k for k, v in _DECISION_GROUP.items() if grp and v == grp}
        named |= {k for k, d in DECISIONS.items() if any(t in n for t in d.trigger_drugs + d.start_drugs)}
    return named


def _adjudicates(e: dict, keys, left) -> bool:
    """Whether an adjudication of decisions `keys` may restate a routed entry's reason.

    Only when it resolves a decision the entry stands for AND none of the entry's decisions is still carried by a row of the
    modeled total: an entry priced by another decision keeps saying so, and the adjudicated decision states its own verdict
    (the no-change table, or an exclusion labeled by that decision). The earlier rule, "the entry's genes are a subset of the
    adjudicated decision's genes", wrote the antidepressant guideline's no-change verdict onto the CYP2C19 clopidogrel row."""
    decs = set(e.get("decisions") or ())
    return bool(decs & set(keys)) and not (decs & set(left))


def _carried_decisions(decisions) -> set[str]:
    """The decision keys (a `_after_10y` split counts as its base) the modeled total still carries a row for."""
    return {str(d.get("decision_base") or d.get("decision") or "") for d in decisions}


def _routed_out_rows(disease_rows, fwe_rows, no_change, wellness_no_change, _routed):
    """The exclusion entry of every finding row routed to a decision or the no-change table."""
    routed_out = []
    for r in list(disease_rows) + [x for x in fwe_rows if x.get("kind") == "pgx"]:
        if not _routed(r):
            continue
        entry = {"label": str(r.get("label") or r.get("finding") or ""),
                 # THE CLAIM NAMES ITS GENES (2026-09-27): "in the table
                 # below" is checkable only against the genes it was routed by
                 # (an "HLA-DQ2/DQ8" label names a serotype, not a gene)
                 "genes": sorted(_genes(r)), "gene": "/".join(sorted(_genes(r))),
                 # audit m6: a no-change gene is not "priced by a decision"
                 "reason": (EXCL_NO_CHANGE_ROW if _genes(r) & no_change
                            or (r.get("kind") != "pgx"
                                and _wellness_null(r) in wellness_no_change)
                            else EXCL_BY_DECISION)}
        # THE ENTRY NAMES ITS DRUG AND ITS DECISIONS (external review, 2026-11-24): an adjudication of one decision of a
        # gene (the antidepressant guideline's no-change verdict) must not restate a row priced by another decision of the
        # same gene (clopidogrel); the entry is keyed (gene, drug, decision)
        if r.get("drug"):
            entry["drug"] = str(r["drug"])
        decs = decisions_of(r.get("drug"), _genes(r))
        if decs:
            entry["decisions"] = list(decs)
        routed_out.append(entry)
    return routed_out


def _carrier_ledger(disease_rows, _cand_rows, _routed, by_decision, *, wtp, sex, age, current,
                    labs):
    """The per-carrier values, their exclusions and other beneficiaries, and the conditional ledger."""
    # audit M9: a carrier value that shares its decision with a drug
    # decision (malignant hyperthermia) competes for it; one_per_decision
    # keeps the better-evidenced row. Other routed rows stay routed.
    _cand = _cand_rows
    conditional: list[dict] = []
    carriers, carrier_excluded, carrier_labels, other_beneficiaries = carrier_rows(
        [r for r in disease_rows
         if not _routed(r) or (_genes(r) & _CARRIER_COMPETES)] + _cand,
        wtp=wtp, sex=sex, age=age, current=current, labs=labs)
    # BRCA1/2 IN A MAN, BEYOND PROSTATE SCREENING (2026-09-27)
    _bm_rows, _bm_others, _bm_excl = brca_men_rows(carriers, sex=sex, age=age,
                                                   wtp=wtp)
    carriers = carriers + _bm_rows
    other_beneficiaries = other_beneficiaries + _bm_others
    carrier_excluded = carrier_excluded + _bm_excl
    # a candidate no per-carrier value claims is listed, never pooled
    _claimed = carrier_labels | {e["label"] for e in carrier_excluded}
    _claimed_genes = {g for c in carriers for g in c.get("genes") or ()}
    carrier_excluded = carrier_excluded + [
        _unanchored_exclusion(r)
        for r in _cand if str(r.get("label") or "") not in _claimed
        and not (_genes(r) & (_claimed_genes | by_decision))]
    for c in [c for c in carriers if c.get("conditional_context")]:
        carriers.remove(c)
        conditional.append({
            "decision": c["decision"], "label": c["label"],
            "genes": list(c.get("genes") or ()),
            "context": c["conditional_context"],
            "value_if_context": c["nmb"], "in_total": False,
            "age_at_identification": c.get("age_at_identification"),
            "age_basis": c.get("age_basis"),
            "sources": list(c.get("sources") or ()),
            # its own evidence, so the qualified layer derives its state from
            # its inputs rather than from its absence (2026-09-27)
            "decision_key": c.get("decision_key"),
            "strategy": c.get("strategy"), "note": c.get("note"),
            "basis": c.get("basis"), "inputs": c.get("inputs"),
            "health": c.get("health"),
            **{k: c[k] for k in PAYER_KEYS if k in c},
            "status": status_of(c.get("basis", ""), c.get("inputs") or (),
                                c.get("nmb"))})
        carrier_excluded = carrier_excluded + [{
            "label": c["label"], "method": "PRICED_CONTEXT_CONDITIONAL",
            "reason": ("valued only in a stated clinical context, shown in the "
                       "conditional ledger: " + c["conditional_context"])}]
        if c["decision"] in GENOTYPE_FIRST_GAP:
            # the decision the incidentally found carrier actually faces
            _lab, _why = GENOTYPE_FIRST_GAP[c["decision"]]
            carrier_excluded = carrier_excluded + [{
                "label": _lab, "genes": list(c.get("genes") or ()),
                "method": "ACTIONABLE_FINDING_NO_ECONOMIC_ANCHOR",
                "reason": "actionable finding with no economic anchor yet: " + _why}]
    for c in carriers:
        c["priority"] = 0
    return carriers, carrier_excluded, carrier_labels, other_beneficiaries, conditional


def _iron_lab_gate(carriers, carrier_excluded, conditional, labs, sex):
    """The HFE carrier values after the measured iron indices; returns the carrier exclusions."""
    # HFE x IRON LABS (genome x lab, 2026-09-26). EASL 2022 (PMID 35662478):
    # in a C282Y homozygote, raised transferrin saturation (>45%) with raised
    # ferritin establishes hemochromatosis with iron overload. Measured
    # overload leads to venesection on the labs themselves -- elevated iron
    # indices prompt HFE testing anyway -- so the genome adds confirmation,
    # not the decision: no genomic credit for treatment (the rule: if the
    # labs alone lead to the same care, genetics gets $0). Normal iron
    # indices are the model's starting state; the genome is then what
    # triggers monitoring, and its value stands, labeled genome x lab.
    _tsat, _fer = (labs or {}).get("transferrin_sat"), (labs or {}).get("ferritin")
    if _tsat is not None and _fer is not None:
        _fer_hi = 300.0 if str(sex or "").lower().startswith("m") else 200.0
        _overload = float(_tsat) > 45.0 and float(_fer) > _fer_hi
        for c in list(carriers):
            if not str(c["decision"]).startswith("carrier_hh"):
                continue
            if _overload:
                carriers.remove(c)
                excluded_iron = {
                    "label": c["label"], "method": "ZERO_DECISION_DELTA",
                    "reason": (f"{EXCL_LABS_DECIDE}: transferrin saturation "
                               f"{float(_tsat):g}% and ferritin {float(_fer):g} "
                               "ng/mL already establish iron overload "
                               "(EASL 2022)")}
                carrier_excluded = carrier_excluded + [excluded_iron]
                conditional.append({
                    "decision": "hfe_venesection_lab_driven", "label": c["label"],
                    "context": "iron overload measured; the treatment value "
                               "belongs to the labs, not the genome",
                    "value_if_context": c["nmb"], "in_total": False,
                    "sources": ["PMID 35662478"] + list(c.get("sources") or ())})
            else:
                c["method"] = "PRICED_GENOME_X_LAB"
                c["inputs"] = list(c.get("inputs") or ()) + [_cited(
                    "iron indices measured normal", float(_tsat), "PMID 35662478",
                    "transferrin saturation <=45% or ferritin not raised: the "
                    "model's starting state; the genome triggers monitoring",
                    tier=TIER_DERIVED).as_dict()]
    return carrier_excluded


def _cyp2c19_deescalation(fwe_rows, conditional, wtp):
    """The conditional CYP2C19 P2Y12 de-escalation value, appended to the conditional ledger."""
    # CYP2C19 P2Y12 SELECTION, THE OTHER COMPARATOR (2026-09-26). The engine's
    # comparator is what a US patient gets without the result -- clopidogrel
    # for most (Limdi 2020; blended share), under which a rapid or
    # ultrarapid metabolizer gains nothing. Where the default is universal
    # ticagrelor/prasugrel (primary PCI), genotype-guided DE-ESCALATION moves
    # non-carriers to clopidogrel: non-inferior for thrombotic events, fewer
    # bleeds (POPular Genetics, HR 0.78). Shown as a scenario, never summed.
    # closure pass 2026-09-28: the value belongs to every NON-CARRIER of a
    # loss-of-function allele (POPular Genetics de-escalated all patients
    # without *2/*3), normal metabolizers included; *17 is irrelevant to it
    _c19 = " ".join(str(r.get("phenotype") or r.get("finding") or "").lower()
                    for r in fwe_rows or () if "CYP2C19" in _genes(r))
    if (_c19 and any(k in _c19 for k in ("normal", "rapid", "ultrarapid", "ultra-rapid"))
            and not any(k in _c19 for k in ("intermediate", "poor", "indeterminate"))):
        _q = 8.98 / 1000.0            # Claassens 2022, per patient, lifetime
        # the 2026 NADAC price is already in the model's price year
        # (price_factor(2026) is 1.0 by construction)
        _pf = price_factor(2026)
        _drug = 4 * 41.13 * _pf       # generic ticagrelor minus clopidogrel, 12 mo
        conditional.append({
            "decision": "cyp2c19_p2y12_deescalation",
            "label": ("No CYP2C19 loss-of-function allele (normal, rapid or ultrarapid "
                      "metabolizer): clopidogrel instead of ticagrelor/prasugrel after "
                      "primary PCI"),
            "context": ("an acute MI treated by primary PCI in a system whose "
                        "default is ticagrelor or prasugrel"),
            "comparator": "universal ticagrelor/prasugrel (POPular Genetics)",
            "engine_comparator": ("universal clopidogrel: value zero for this "
                                  "phenotype (CPIC 2022, PMID 35034351)"),
            "dqaly": round(_q, 5), "dcost_usd": round(-_drug, 2),
            # the row's own terms and inputs, as every other row states them
            # (review 2026-09-28: the card said "not reported separately")
            "health": {"dqaly": round(_q, 5), "dcost_2019": round(-_drug, 2), "dly": None},
            # the price year the cost term is in: the model's, like every other row
            "cost_price_year": _ep.price_year(),
            "inputs": [i.as_dict() for i in (
                _cited("QALYs gained per patient tested (POPular Genetics CEA)", _q,
                       "PMID 34490590", "Claassens 2022: 8.98 QALYs per 1,000 "
                       "patients, lifetime, 1.5% on effects"),
                _cited("generic ticagrelor minus clopidogrel, per 3 months", 41.13,
                       "CMS NADAC 2026-09-23", unit="usd"),
                _cited("months of P2Y12 therapy priced", 12.0, "PMID 31479209",
                       "POPular Genetics: 12 months of P2Y12 inhibitor therapy "
                       "(4 x the 3-month price difference)"),
                _cited("medical-care price index 2026 to the model's price year "
                       "(the NADAC price is already in it)", round(_pf, 4),
                       _BLS, tier=TIER_DERIVED),
                _assumed("source discount rate", 0.015,
                         "Claassens 2022 discounts effects at 1.5%, the engine at "
                         "3%; not restated"),
                _assumed("QALY per patient tested, not per non-carrier", 1.0,
                         "Claassens 2022 reports QALYs per patient tested; not "
                         "divided by the non-carrier share, so the value per "
                         "non-carrier is understated"))],
            "value_if_context": round(_q * wtp + _drug, 2), "in_total": False,
            "transfer": ("QALY: Claassens 2022 per patient tested (Dutch, "
                         "lifetime, 1.5% on effects), not divided by the "
                         "non-carrier share, so it understates the value per "
                         "non-carrier; cost: US generic drug difference only "
                         f"(CMS NADAC 2026-09-23, restated to {_ep.price_year_label()}), bleed "
                         "costs avoided omitted"),
            "sources": ["PMID 31479209", "PMID 34490590",
                        "CMS NADAC 2026-09-23"]})
    return conditional


def _palb2_surgery(carriers, carrier_excluded, conditional, sex, wtp):
    """The conditional PALB2 risk-reducing surgery value, appended to the conditional ledger."""
    # PALB2 risk-reducing surgery: preference-conditioned, shown beside the
    # surveillance value, never summed (econ/palb2_surveillance.WEI_TRANSFER)
    # a woman whose PALB2 finding passed the carrier gates (priced, or
    # refused only for an age past the printed MRI starts)
    if not str(sex or "").strip().lower().startswith("m") and (
            any(c["decision"] == "carrier_palb2_surveillance" for c in carriers)
            or any("PALB2" in e["label"] and e["reason"] == EXCL_NO_VALUE_AT_AGE
                   for e in carrier_excluded)):
        _s = _palb2.surgery_if_chosen(wtp)
        conditional.append({
            "decision": "palb2_risk_reducing_surgery",
            "label": ("PALB2 carrier (woman): risk-reducing mastectomy at 40 "
                      "and salpingo-oophorectomy at 45, if she chooses them"),
            "context": "a carrier who chooses both surgeries",
            "comparator": "high-risk surveillance + tamoxifen from 30",
            "dqaly": round(_s["dqaly"], 4),
            "dcost_usd_2019": round(_s["dcost_usd_2019"], 2),
            "value_if_context": round(_s["value_if_chosen"], 2),
            "health_value": round(_s["health_value"], 2),
            "transfer": _s["transfer"], "preference_sensitive": True,
            # the QALY difference kept separate from the UK cost difference;
            # the cost side rebuilt with US 2019 unit costs (identified at 30)
            "us_reconstructed": {k: (round(v, 2) if isinstance(v, float) else v)
                                 for k, v in _palb2.surgery_us_reconstructed(
                                     wtp).items() if k != "components"}
            | {"components": {k: round(v, 2) for k, v in
                              _palb2.surgery_us_reconstructed(wtp)["components"].items()}},
            "in_total": False,
            "uptake_reference": _s["uptake_reference"],
            "sources": [_s["source"]]})
    return conditional


def _route_carrier_labels(carriers, conditional, carrier_labels, carrier_excluded, disease_rows,
                          _cand, routed_out):
    """The routed-out entry of every carrier finding, priced by a decision or only conditionally."""
    # A CARRIER FINDING WHOSE ONLY VALUE IS CONDITIONAL IS NOT "PRICED BY THE
    # DECISION IT CHANGES" (audit 2026-09-27, KCNQ1): it is valued in a
    # stated context, and the decision an incidental carrier faces is
    # unquantified
    _priced_genes = {g for c in carriers for g in c.get("genes") or ()}
    _cond_by_gene = {g: c for c in conditional if c.get("decision") in GENOTYPE_FIRST_GAP
                     or c.get("decision", "").startswith("carrier_")
                     for g in (c.get("genes") or ())}
    _lab_genes = {str(r.get("label") or ""): _genes(r) for r in list(disease_rows) + _cand}
    for lab in sorted(carrier_labels):
        if lab in {e["label"] for e in carrier_excluded}:
            continue
        gs = _lab_genes.get(lab, set())
        if gs and not (gs & _priced_genes) and gs & set(_cond_by_gene):
            c = _cond_by_gene[sorted(gs & set(_cond_by_gene))[0]]
            routed_out.append({"label": lab, "genes": sorted(gs),
                               "method": "PRICED_CONTEXT_CONDITIONAL",
                               "reason": ("valued only in a stated clinical context "
                                          f"('{c.get('label')}', if {c.get('context')}); "
                                          "for a carrier found by screening (not because of symptoms or family history) the decision "
                                          "is unquantified (listed with its missing input)")})
        else:
            routed_out.append({"label": lab, "reason": EXCL_BY_DECISION})
    return routed_out


def _first_ledgers(disease_rows, fwe_rows, _routed, carrier_labels, carrier_excluded, pgx_table,
                   *, wtp, horizon, rate, mcf, per_exposure, _cand_rows, by_decision, age, planned,
                   current, sex):
    """The pooled disease rows, the drug-response rows and the clinical decisions, before any gate."""
    included, excluded = classify_disease_rows(
        [r for r in disease_rows if not _routed(r)
         and str(r.get("label") or "") not in carrier_labels])
    excluded = carrier_excluded + excluded
    pgx, pgx_excluded = drug_response_rows(
        [r for r in fwe_rows if not _routed(r)], pgx_table, wtp=wtp,
        horizon=horizon, rate=rate, mcf=mcf, cost_per_exposure=per_exposure)
    # A per-carrier decision is triggered only by a row whose phenotype is
    # the one the source's carriers have (audit C1): a CYP2C19 rapid or
    # normal metabolizer names clopidogrel but is not a loss-of-function
    # carrier; a refused row triggers nothing.
    drugs_named = {str(x).strip().lower() for r in list(disease_rows or ())
                   + list(fwe_rows or ()) + _PGX_CLINVAR_DRUG_ROWS(_cand_rows)
                   if r.get("registry_basis") != "hypothetical"
                   and not _refused(r) and not _non_actionable_phenotype(r)
                   for x in (r.get("drug"), r.get("label"), r.get("finding")) if x}
    decisions = decision_rows(by_decision, wtp=wtp, horizon=horizon,
                              rate=rate, mcf=mcf,
                              cost_per_exposure=per_exposure,
                              drugs=drugs_named, age=age,
                              planned=planned, current=current, sex=sex)
    for d in decisions:
        d.setdefault("priority", 1)
    return included, excluded, pgx, pgx_excluded, decisions


def _drop_not_a_carrier_null(decisions, routed_out, excluded):
    """The decisions less those whose trial is not a carrier null, which are listed as unquantified."""
    # a decision whose trial is not a carrier null: actionable, unquantified
    _ncn = [d for d in decisions if str(d.get("decision")) in NOT_A_CARRIER_NULL]
    if _ncn:
        decisions = [d for d in decisions if d not in _ncn]
        # the finding rows routed to it said "priced by the clinical decision
        # it changes": that decision is now unquantified, so they say so
        _left = {str(x.get("decision")) for x in decisions}
        _stated = set()
        for e in routed_out:
            gs = set(e.get("genes") or ())
            if e.get("reason") != EXCL_BY_DECISION or not gs:
                continue
            # the decisions the ENTRY stands for (its drug's), the gene's all where it names none
            owners = set(e.get("decisions") or ()) or {k for g in gs for k in GENE_DECISIONS.get(g, ())}
            moved = owners & set(NOT_A_CARRIER_NULL)
            if moved and not (owners & _left):
                e.update(method="ACTIONABLE_FINDING_NO_ECONOMIC_ANCHOR",
                         reason=NOT_A_CARRIER_NULL[sorted(moved)[0]])
                _stated |= moved
        # the decision itself is listed only where no finding row states it
        for d in _ncn:
            if str(d.get("decision")) in _stated:
                continue
            excluded.append({"label": str(d.get("label") or ""),
                             "genes": list(d.get("genes") or ()),
                             "method": "ACTIONABLE_FINDING_NO_ECONOMIC_ANCHOR",
                             "reason": NOT_A_CARRIER_NULL[str(d.get("decision"))]})
    return decisions


#: WHAT THE EVIDENCE PRINTS FOR THE GENE IT DID TEST, shown beside a carrier of the gene it did not (project, 2026-11-29: "fix ALL hidden
#: values that are calculated"; inventory HV-64). Ruling (b): a number the evidence does not support is replaced by what the source printed,
#: for its own gene and named as such. The text is the source's own figures; it is `Published`, and says it is not a result for the other gene.
PRINTED_FOR_TESTED_GENE: dict[tuple[str, str], dict[str, str]] = {
    ("thiopurine", "NUDT15"): {
        "text": ("In carriers of TPMT variants, genotype-guided thiopurine dosing against standard dosing: hematologic reactions 2.6% vs "
                 "22.9%, RR 0.11 (95% CI 0.01 to 0.85); in the whole trial population, 7.4% vs 7.9%, RR 0.93 (95% CI 0.57 to 1.52). The "
                 "trial genotyped TPMT only, so this is not a result for NUDT15"),
        "basis": "TOPIC, Coenen 2015, PMID 26072396; cost-effectiveness analysis Sluiter 2019, PMID 30698675"},
}


#: WHAT EACH MEASURED NULL'S SOURCE PRINTED (inventory HV-28, 2026-11-29). A measured-null decision is valued at $0 and its curated
#: projection is not printed (the evidence contradicts it, ruling b); the reader saw "Zero / Not projected" without the result the zero
#: follows from. Each entry is the source's own figures only, copied from the decision's `note` (a test holds every figure to it): the
#: estimate with its interval where the source printed one, otherwise its P value or its stated finding, never an interval it did not print.
#: Program remarks in the notes (the exposure, the cost of acting, the guideline's drug-level advice) are not results and are left out.
PRINTED_NULL_RESULT: dict[str, dict[str, str]] = {
    "opioid_analgesia": {
        "text": "No analgesia benefit from genotype-guided analgesia: acute pain P = .80; chronic pain p = 0.74",
        "basis": "randomized trials, PMID 41719044; PMID 39921243"},
    "tacrolimus": {
        "text": ("Target concentration at day 3 (the trial's primary): 37.4% vs 35.6%, p = 0.79; acute rejection in a meta-analysis: RR 1.00 "
                 "(95% CI 0.64 to 1.55)"),
        "basis": "randomized trial and meta-analysis, PMID 26714287; PMID 33751414"},
    "naltrexone": {
        "text": "Genotype x treatment interaction: P = .32",
        "basis": "randomized trial, PMID 25760804"},
    "statin_slco1b1": {
        "text": "LDL-C difference -1.1 mg/dL (90% CI -4.1 to 1.8)",
        "basis": "I-PICC, the only randomized trial of SLCO1B1-guided prescribing, PMID 33270123"},
    "wellness_b12": {
        "text": "No evidence of an effect of B12 supplementation on neurologic function",
        "basis": "randomized trial in older adults, PMID 26135351"},
    "wellness_vitamin_d": {
        "text": "Vitamin D3 did not lower fractures: HR 0.98 (0.89 to 1.08)",
        "basis": "VITAL, PMID 35939577"},
}


def printed_null_shown_values(decision_key: str) -> list[dict]:
    """The measured null's printed result as a shown value (`Published`, its citation as the basis), or [] for a decision with none."""
    printed = PRINTED_NULL_RESULT.get(str(decision_key or ""))
    return [{"label": _pl.PUBLISHED, "basis": printed["basis"], "text": printed["text"]}] if printed else []


def _transferred_shown_values(d: dict, key: str, gene: str) -> list[dict]:
    """The values shown beside a finding whose decision was dropped as not established for its gene: what the source printed for the gene it
    tested (`Published`), and what the model's own arithmetic gives if that effect held for this gene (`Calculated from published data`),
    per person who starts the drug. Never in a total; the exclusion's reason still says the transfer is not established."""
    printed = PRINTED_FOR_TESTED_GENE.get((key, gene))
    if not printed:
        return []          # a refusal of another kind (the allopurinol model's ancestry stratum) is not a transfer between genes
    out = [{"label": _pl.PUBLISHED, "basis": printed["basis"], "text": printed["text"]}]
    v = d.get("value_if_exposed")
    if isinstance(v, int | float):
        out.append({
            "label": _pl.CALCULATED_FROM_PUBLISHED,
            "basis": ("the model's own arithmetic on the tested gene's per-carrier effect, applied to a gene the trial did not test; "
                      "research tier, in no total"),
            "text": (f"If that per-carrier effect held for a carrier of {gene}, the model's net value would be about "
                     f"{'-' if v < 0 else ''}${abs(v):,.0f} per carrier who starts the drug. The effect was not measured for {gene}, and "
                     "the chance of starting the drug is not sourced, so no expected value is calculated for you")})
    return out


def _drop_not_established_for_gene(decisions, routed_out, excluded):
    """The decisions less those whose evidence does not reach the genome's gene."""
    # A DECISION WHOSE EVIDENCE DOES NOT REACH THE GENOME'S GENE is
    # unquantified for it (release pass 3, 2026-09-28: a NUDT15 carrier was
    # valued on a TPMT-only trial); the routed finding rows say why
    def _not_established(d):
        k = str(d.get("decision_base") or d.get("decision") or "")
        gs = set(d.get("genes") or ())
        return bool(gs) and all((k, g) in NOT_ESTABLISHED_FOR_GENE for g in gs)
    _nge = [d for d in decisions if _not_established(d)]
    if _nge:
        decisions = [d for d in decisions if d not in _nge]
        _left = _carried_decisions(decisions)
        for d in _nge:
            k = str(d.get("decision_base") or d.get("decision") or "")
            gs = sorted(set(d.get("genes") or ()))
            why = NOT_ESTABLISHED_FOR_GENE[(k, gs[0])]
            shown = _transferred_shown_values(d, k, gs[0])
            _stated_nge = False
            for e in routed_out:
                if (e.get("reason") == EXCL_BY_DECISION
                        and set(e.get("genes") or ()) and set(e.get("genes") or ()) <= set(gs)
                        and _adjudicates(e, {k}, _left)):
                    e.update(method="ACTIONABLE_FINDING_NO_ECONOMIC_ANCHOR", reason=why, **({"shown_values": shown} if shown else {}))
                    _stated_nge = True
            if not _stated_nge:
                excluded.append({"label": f"{d.get('label')} ({', '.join(gs)})",
                                 "genes": gs, "decisions": [k],
                                 "method": "ACTIONABLE_FINDING_NO_ECONOMIC_ANCHOR",
                                 "reason": why, **({"shown_values": shown} if shown else {})})
    return decisions


def _person_applicability(decisions, fwe_rows, routed_out, excluded, wtp):
    """The decisions less the testing-strategy averages, with their ledger and person-level outcomes."""
    # PERSON-LEVEL APPLICABILITY (closure pass, 2026-09-28): a decision whose
    # source is a testing-strategy average leaves the personal ledger; the
    # person's outcome is the guideline's (no change) or unquantified, and the
    # source's per-patient-tested figures go to the testing-strategy ledger
    _ph = _pgx_phenotypes(fwe_rows)
    _appl = [d for d in decisions
             if str(d.get("decision_base") or d.get("decision") or "") in PERSON_APPLICABILITY]
    testing_strategy: list[dict] = []
    _appl_no_change: list[dict] = []
    _appl_outcome: dict[str, tuple[str, str]] = {}
    if _appl:
        decisions = [d for d in decisions if d not in _appl]
        _left = _carried_decisions(decisions)
        for k in sorted({str(d.get("decision_base") or d.get("decision")) for d in _appl}):
            gs = sorted({g for d in _appl if str(d.get("decision_base") or d.get("decision")) == k
                         for g in d.get("genes") or ()})
            kind, why = PERSON_APPLICABILITY[k]["outcome"](_ph)
            _appl_outcome[k] = (kind, why)
            testing_strategy.append(dict(testing_strategy_value(k, wtp), genes=gs))
            _stated_appl = False
            for e in routed_out:
                # A ROW IS RESTATED BY THE ADJUDICATION OF ITS OWN DECISION ONLY (external review, 2026-11-24): the genes'
                # being a subset of the adjudicated decision's genes also took the CYP2C19 clopidogrel row, which the
                # antidepressant guideline's no-change verdict says nothing about
                if (e.get("reason") == EXCL_BY_DECISION and set(e.get("genes") or ())
                        and set(e.get("genes") or ()) <= set(gs)
                        and _adjudicates(e, {k}, _left)):
                    e.update(method=("ZERO_DECISION_DELTA" if kind == APPL_NO_CHANGE
                                     else "ACTIONABLE_FINDING_NO_ECONOMIC_ANCHOR"),
                             reason=("Valued at zero: " + why) if kind == APPL_NO_CHANGE else why)
                    _stated_appl = True
            if kind == APPL_NO_CHANGE:
                # the GUIDELINE is the source of a no-change row, never the
                # economic model it replaces
                _gsrc = PERSON_APPLICABILITY[k].get("guideline_sources") or ()
                _gins = _source_inputs("guideline: no change in care", _gsrc)
                _appl_no_change.append({
                    "gene": f"{', '.join(gs)} ({DECISIONS[k].label})", "decision": k,
                    "basis": basis_of(_gins, declared=BASIS_NO_CHANGE), "nmb": 0.0, "reason": why,
                    "sources": list(_gsrc), "inputs": [i.as_dict() for i in _gins]})
            elif not _stated_appl:
                excluded.append({"label": f"{DECISIONS[k].label} ({', '.join(gs)})",
                                 "genes": gs, "decisions": [k],
                                 "method": "ACTIONABLE_FINDING_NO_ECONOMIC_ANCHOR",
                                 "reason": why})
    return decisions, testing_strategy, _appl_no_change, _appl_outcome


def _ryr1_emhg_gate(decisions, conditional, disease_rows, fwe_rows, routed_out, carrier_excluded,
                    excluded, _appl_outcome, _appl_no_change):
    """The decisions and conditional values after the RYR1/CACNA1S diagnostic-variant gate."""
    # RYR1/CACNA1S: THE MH VALUE NEEDS AN EMHG DIAGNOSTIC VARIANT (closure
    # pass, 2026-09-28): gene alone routed a splice variant CPIC calls
    # "uncertain susceptibility"; both the anesthesia decision and the
    # MH-susceptible conditional value go when the variant is not shown to be one
    _ry = [d for d in decisions if str(d.get("decision_base") or d.get("decision")) == "ryr1_anesthesia"]
    _ry_c = [c for c in conditional if c.get("decision") == "carrier_mh_b45"]
    if _ry or _ry_c:
        _ry_out = ryr1_emhg_outcome(list(disease_rows or ()) + list(fwe_rows or ()))
        if _ry_out is not None:
            _kind, _why = _ry_out
            decisions = [d for d in decisions if d not in _ry]
            conditional = [c for c in conditional if c not in _ry_c]
            gs = sorted({g for d in _ry + _ry_c for g in d.get("genes") or ()}) or ["RYR1"]
            _appl_outcome["ryr1_anesthesia"] = _ry_out
            _left = _carried_decisions(decisions)
            for e in routed_out + carrier_excluded + excluded:
                if e.get("decisions") and not _adjudicates(e, {"ryr1_anesthesia"}, _left):
                    continue         # a row priced by a decision of its own: the gate's verdict is not its verdict
                if set(e.get("genes") or ()) & {"RYR1", "CACNA1S"} or "Malignant hyperthermia" in str(e.get("label")):
                    if e.get("method") in ("PRICED_CONTEXT_CONDITIONAL", None) or e.get("reason") == EXCL_BY_DECISION:
                        e.update(method=("ZERO_DECISION_DELTA" if _kind == APPL_NO_CHANGE
                                         else "ACTIONABLE_FINDING_NO_ECONOMIC_ANCHOR"),
                                 reason=("Valued at zero: " + _why) if _kind == APPL_NO_CHANGE else _why)
            if _kind == APPL_NO_CHANGE:
                _rins = _source_inputs("guideline: no change in care", ("PMID 30499100",))
                _appl_no_change.append({"gene": f"{', '.join(gs)} (malignant hyperthermia)",
                                        "decision": "ryr1_anesthesia",
                                        "basis": basis_of(_rins, declared=BASIS_NO_CHANGE),
                                        "nmb": 0.0, "reason": _why, "sources": ["PMID 30499100"],
                                        "inputs": [i.as_dict() for i in _rins]})
    return decisions, conditional


def _zero_routed_by_drug_guideline(routed_out, fwe_rows):
    """Marks a routed top-drug row zero where that drug's own guideline doses the phenotype as standard."""
    # A DRUG'S OWN GUIDELINE DECIDES ITS ROW (release review, 2026-09-28):
    # a routed top-drug row whose phenotype that drug's guideline doses as
    # standard is a sourced zero, not "priced by" another drug's decision
    for e in routed_out:
        _lab = str(e.get("label") or "").lower()
        for (_g, _drug), (_words, _why) in DRUG_PHENOTYPE_ZERO.items():
            if _g not in set(e.get("genes") or ()) or f"({_drug})" not in _lab:
                continue
            _phz = " ".join(str(x.get("phenotype") or x.get("finding") or "")
                            for x in fwe_rows or () if x.get("kind") == "pgx"
                            and _g in _genes(x)).lower()
            if any(w in _phz for w in _words):
                e.update(method="ZERO_DECISION_DELTA", reason="Valued at zero: " + _why)


def _priced_decision_index(decisions, pgx_excluded):
    """The decisions priced today, the genes valued at zero, and which decision ran for which gene."""
    # A DUPLICATE CLAIM IS CHECKED AGAINST WHAT WAS PRICED (2026-09-27). A
    # top-drug row is suppressed as a duplicate of the decision its drug
    # belongs to; where that decision never ran for this genome (a CYP2C19
    # rapid metabolizer's amitriptyline row: the antidepressant decision
    # routes intermediate and poor metabolizers only), nothing counted it,
    # and "counted elsewhere" hid an unmodeled decision in 18 cohort samples.
    # a decision whose expected value is not calculated prices nothing today
    # (review 2026-09-28: HG003's amitriptyline claimed a not-calculated row)
    _priced = {str(d.get("decision_base") or d.get("decision") or "")
               for d in decisions if not d.get("today_missing")}
    _priced |= {k[:-len("_after_10y")] for k in _priced if k.endswith("_after_10y")}
    _zero_genes = {str(e.get("gene") or "").upper() for e in pgx_excluded
                   if e.get("method") == "ZERO_DECISION_DELTA"}
    # a decision that RAN for a gene but is not calculated today (its chance
    # of arising is not sourced) still values the drug rows it covers once
    # the decision arises (release review round 2, 2026-09-28: a NUDT15 row
    # was told its thiopurine decision "does not route" beside that decision)
    _ran_for = {(str(d.get("decision_base") or d.get("decision") or ""), g)
                for d in decisions for g in (d.get("genes") or ())}
    _label_of = {str(d.get("decision_base") or d.get("decision") or ""): str(d.get("label") or "")
                 for d in decisions}
    return _priced, _zero_genes, _ran_for, _label_of


def _resolve_suppressed_duplicates(pgx_excluded, fwe_rows, _appl_outcome, _priced, _zero_genes,
                                   _ran_for, _label_of):
    """Restates each suppressed top-drug duplicate against what was actually priced."""
    for e in pgx_excluded:
        if e.get("reason") != EXCL_SUPPRESSED:
            continue
        # a top-drug row names its drug in the label, "(amitriptyline)"
        _drug = (str(e.get("drug") or "").strip().lower() or next(
            iter(__import__("re").findall(r"\(([a-z][a-z -]+)\)\s*$",
                                          str(e.get("label") or "").lower())), ""))
        e["drug"] = _drug
        # A DRUG'S OWN GUIDELINE DECIDES ITS ROW, on the route production uses
        # (release review round 2, CORRECTIONS_LOG C16): the top-drug rows
        # arrive here as hypothetical-panel duplicates, not as routed rows
        _gz = DRUG_PHENOTYPE_ZERO.get((str(e.get("gene") or "").upper(), _drug))
        if _gz:
            _phz = " ".join(str(x.get("phenotype") or x.get("finding") or "")
                            for x in fwe_rows or () if x.get("kind") == "pgx"
                            and str(e.get("gene") or "").upper() in _genes(x)).lower()
            if any(w in _phz for w in _gz[0]):
                e.update(method="ZERO_DECISION_DELTA", reason="Valued at zero: " + _gz[1])
                continue
        _dk = DRUG_DECISION.get(_drug)
        if _dk in _appl_outcome:
            _kind, _why = _appl_outcome[_dk]
            e.update(method=("ZERO_DECISION_DELTA" if _kind == APPL_NO_CHANGE
                             else "ACTIONABLE_FINDING_NO_ECONOMIC_ANCHOR"),
                     reason=("Valued at zero: " + _why) if _kind == APPL_NO_CHANGE else _why)
            continue
        if _drug and not _dk and _drug in NOT_US_MARKETED:
            # a duplicate of nothing: no US decision exists for this drug
            e.update(method="ZERO_DECISION_DELTA",
                     reason=("Valued at zero: " + _drug + " is not marketed in "
                             "the US setting this report models, so no US "
                             "prescribing decision applies; the warfarin model "
                             "values warfarin only"))
            continue
        if _dk in NOT_A_CARRIER_NULL:
            # its decision is actionable and unquantified: the same verdict
            e.update(method="ACTIONABLE_FINDING_NO_ECONOMIC_ANCHOR",
                     reason=NOT_A_CARRIER_NULL[_dk])
            continue
        _g = str(e.get("gene") or "").upper()
        if (_dk, _g) in NOT_ESTABLISHED_FOR_GENE and (_dk, _g) not in _ran_for:
            e.update(method="ACTIONABLE_FINDING_NO_ECONOMIC_ANCHOR",
                     reason=NOT_ESTABLISHED_FOR_GENE[(_dk, _g)])
            continue
        if (_dk and _dk in DECISIONS and _dk not in _priced
                and (_dk, _g) in _ran_for):
            e.update(method="COUNTED_ELSEWHERE",
                     reason=(f"valued once the decision arises, on the "
                             f"'{_label_of.get(_dk) or DECISIONS[_dk].label}' row; its "
                             "expected value today is not calculated, because the "
                             "chance that the decision arises is not sourced"))
            continue
        if not (_dk and _dk in DECISIONS and _dk not in _priced):
            continue
        if ((_g, _drug) not in UNROUTED_ACTION
                and _g in _zero_genes):
            # the phenotype here does not change this drug's decision
            e.update(method="ZERO_DECISION_DELTA",
                     reason=("Valued at zero: this phenotype does not change "
                             f"the prescribing decision for {e.get('drug')}; "
                             f"the '{DECISIONS[_dk].label}' decision prices only "
                             "the actionable phenotypes"))
        else:
            # A GUIDELINE-STANDARD PHENOTYPE IS A SOURCED ZERO (review
            # 2026-09-28): a CYP3A5 non-expresser starts tacrolimus at the
            # standard dose (CPIC); a UGT1A1 *1/*28 needs no irinotecan change
            # (DPWG). Only a phenotype the gate lists as non-actionable; an
            # unknown one stays actionable-unquantified.
            _ph = " ".join(str(x.get("phenotype") or x.get("finding") or "")
                           for x in fwe_rows or ()
                           if x.get("kind") == "pgx" and _g in _genes(x)).lower()
            _neg = _ACTIONABLE_PHENOTYPE.get(_g, {}).get("neg", ())
            if _g in PHENOTYPE_ZERO and any(w in _ph + " " + str(e.get("label") or "").lower()
                                            for w in _neg):
                e.update(method="ZERO_DECISION_DELTA",
                         reason="Valued at zero: " + PHENOTYPE_ZERO[_g])
            else:
                e.update(method="ACTIONABLE_FINDING_NO_ECONOMIC_ANCHOR",
                         reason=unreached_duplicate_reason(e, _dk))


def _nat2_unresolved(by_decision, disease_rows, fwe_rows, excluded):
    """Lists a detox-panel NAT2 slow acetylator without a PGx call as technically unresolved."""
    # NAT2 WITHOUT A PGx CALL IS RECORDED, NOT DROPPED (audit 2026-09-27):
    # the detox panel's slow-acetylator inference does not route isoniazid
    # (only a PGx-module call routes a drug decision); the decision it would
    # change is listed as technically unresolved
    if "NAT2" not in by_decision and any(
            "NAT2" in _genes(r) and _awareness_row(r) and "slow acetylator" in
            str(r.get("label") or r.get("finding") or "").lower()
            for r in list(disease_rows or ()) + list(fwe_rows or ())):
        excluded.append({
            "label": "NAT2 slow acetylator (detox panel): NAT2-guided isoniazid dosing",
            "genes": ["NAT2"], "method": "NOT_ASSESSABLE",
            "reason": ("NAT2 is not called by the PGx module; the detox panel's "
                       "three-marker (*5/*6/*7), phase-unaware inference does not "
                       "route a drug decision. Missing input: a PGx-grade NAT2 "
                       "genotype")})


def _engine_cad_rsids() -> frozenset[str]:
    """The rsIDs of the CAD polygenic panel the engine has now, read at call time and handed to `econ.parameters.instrument_check` (A33, 2026-11-26). That module is engine-side and may
    not import `risk` (A13, `tests/structure/test_engine_boundary.py`), so the product-side caller, this module, supplies the panel."""
    from risk.prs import PRS_PANELS
    return frozenset(v["rsid"] for v in PRS_PANELS[_ic.PANEL]["variants"])


def _cad_transfer_assumptions(fwe_row: dict) -> list:
    """THE THREE ASSUMPTIONS THAT MAKE THE CAD STATIN ROW RESEARCH, NOT EVIDENCE (A19, 2026-11-24; review B1, decided by the coordinator on
    the project's delegation). The row was priced as "derived, verified inputs" from Mujwara 2022 (value per top-fifth adult) and Aragam
    2020 (the top fifth's statin gap), both measured on a genome-wide polygenic score; the engine flags "top fifth" with its own
    short curated score. Nothing shows that score's top fifth carries the source's odds (A25: what the panel's own published effects
    imply is recorded in the outcome ledger and quoted here, below 1.9 in four of five groups), so each transfer is an input that
    says so, and the row is "expected / modeled" with its value beside the caveat, until the engine's score is validated (B5) or the
    engine computes the source's genome-wide score. `1.0` is the factor the assumption applies (carried over unchanged), not a
    measurement."""
    rsids = _engine_cad_rsids()
    basis = str(fwe_row.get("prs_percentile_basis") or "")
    within = basis.startswith("within-ancestry")
    # WHICH PERCENTILE THE ENGINE READS comes from the row, which carries the engine's own statement of it (E-103, A30): the exact rank in the
    # distribution of the panel's own model; a row recorded before E-103 says "normal curve" and keeps saying so
    curve = ("a European-centered normal curve, which " if "normal curve" in basis else
             "European-centered (the exact rank in the distribution of the panel's own model: Hardy-Weinberg, independent variants, European "
             "allele frequencies), and ")
    reference = ("the percentile is the genome's place among 1000 Genomes samples of its own called ancestry group (the group stands in for "
                 "the person); the source's own cohorts are mostly European, so the transfer to other groups is still an assumption"
                 if within else
                 f"the engine's percentile is {curve}"
                 + (_ic.percentile_fill(rsids) or "fills the top fifth of the ancestry groups unevenly (the share of each is not recorded in the outcome ledger for this panel)")
                 + "; no ancestry call was made, so it is applied as it stands")
    return [
        _assumed(f"instrument transfer: the source's value is carried over to this {_ic.panel_size(rsids)}-SNP score", 1.0,
                 "Mujwara 2022 and Aragam 2020 are measured on a genome-wide score (odds 1.9 in the top fifth); the engine's score "
                 "is a short curated panel of common variants, centered on European allele frequencies, and the observed odds of its top "
                 "fifth cannot be measured on public data. " + (_ic.caveat(rsids) or "No measurement of it is recorded in the outcome ledger")),
        _assumed("percentile reference: the score's percentile is read against a reference group", 1.0, reference),
        _assumed("age transfer: none; the in-band value is carried over to the person's age unchanged", 1.0,
                 "the source's population is adults 40-75 in primary prevention and its value is a ten-year present value, applied at "
                 "any age in that range without adjustment"),
    ]


def _cad_instrument_scenario(fwe_row: dict, value: float) -> dict:
    """THE LABELED SCENARIO BESIDE THE CAD ROW (A25, 2026-11-25; E-061, decided by the coordinator on the project's delegation): the row's value scaled by the measured
    shortfall of the engine's instrument against the genome-wide score the value was measured on (`econ.parameters.instrument_check`). Shown beside the base case in the
    selection record (`scenario_value`, `scenario_assumption`), never replacing it, never in a total, never an uplift: it lowers the value. Nothing when the ledger records no
    measurement or the person's group shows no shortfall."""
    sc = _ic.scenario(fwe_row.get("prs_percentile_basis"), _engine_cad_rsids())
    if sc is None:
        return {}
    return {"scenario_value": round(value * sc["factor"], 2), "scenario_assumption": sc["assumption"], "scenario_not_defensible": sc["not_defensible"]}


def _prs_decisions(fwe_rows, decisions, excluded, conditional, *, labs, age, sex, current, wtp):
    """The statin decisions of the polygenic scores; returns the scores with no decision evidence."""
    prs_out = []
    for r in fwe_rows or ():
        if r.get("kind") != "prs":
            continue
        panel, label = str(r.get("condition") or ""), str(r.get("finding") or "")
        if panel == "Coronary Artery Disease" and any(
                d.get("decision_key") == "statin_initiation"
                and d.get("priority") == 0 for d in decisions):
            # a monogenic carrier (FH) owns the statin decision: treated
            # whatever the score (audit M3)
            excluded.append({"label": label, "reason": f"{EXCL_SAME_DECISION}: "
                             "a carrier's statin decision"})
            continue
        if panel == "Coronary Artery Disease":
            g = cad_statin_gate(labs=labs, age=age, sex=sex, current=current)
            val = CAD_IN_BAND.dqaly * wtp - restated_dcost(CAD_IN_BAND)
            if g["state"] == "in_band":
                ins = list(CAD_IN_BAND.inputs) + _price_input(CAD_IN_BAND.cost_year) + [_cited(
                    "10-year ASCVD risk (pooled cohort equations)",
                    round(g["high"], 4), _pce.SOURCE,
                    f"{g['low']:.1%}-{g['high']:.1%} over the unknown inputs; "
                    "inside the five-to-under-twenty-percent band", tier=TIER_DERIVED),
                    *_cad_transfer_assumptions(r)]
                b = basis_of(ins, declared=BASIS_DERIVED)
                decisions.append({
                    "decision": "prs_cad_statin", "label": CAD_IN_BAND.label,
                    "decision_key": "statin_initiation", "priority": 2,
                    "method": "PRICED_GENOME_X_LAB", "genes": [], "basis": b,
                    "exposure": 1.0, "value_if_exposed": round(val, 2),
                    "if_exposed_basis": b,
                    "if_exposed_status": status_of(b, ins, val),
                    "if_exposed_label": "10-year risk measured in the five-to-under-twenty-percent band",
                    "nmb": round(val, 2), "sources": list(CAD_IN_BAND.sources),
                    "note": CAD_IN_BAND.note,
                    **_cad_instrument_scenario(r, val),
                    "inputs": [i.as_dict() for i in ins]})
                continue
            if g["state"] == "decided":
                excluded.append({"label": label, "reason": EXCL_CAD_DECIDED
                                 + ": " + g["why"], "method": "ZERO_DECISION_DELTA"})
                continue
            # not evaluable: the value if the context holds, never summed,
            # and the expectation over strata (Aragam's US-biobank shares) as research
            conditional.append({
                "decision": "prs_cad_statin", "label": CAD_IN_BAND.label,
                "context": ("10-year ASCVD risk of five to under twenty percent on the pooled cohort "
                            "equations, age 40-75, LDL <190 mg/dL, no diabetes, "
                            "not taking a statin"),
                "missing": g["why"], "value_if_context": round(val, 2),
                "sources": list(CAD_IN_BAND.sources)})
        if panel in PRS_DECISIONS:
            d = PRS_DECISIONS[panel]
            nmb = d.dqaly * wtp - restated_dcost(d)      # the source's costs are 2019 USD (E-102)
            ins = list(d.inputs) + _price_input(d.cost_year)
            if age is None:
                ins.append(_assumed("age not observed", 0.0, "the decision "
                                    "applies to adults 40-75 in primary "
                                    "prevention"))
            elif not 40.0 <= float(age) <= 75.0:
                ins.append(_assumed("age outside 40-75", float(age),
                                    "the source population is 40-75"))
            else:
                ins += _stated_age(age)
            if panel == "Coronary Artery Disease":
                # reached only when the risk band is not measured: the
                # expectation over bands rests on transferred US-biobank
                # shares, so it is research, never evidence (gate, 2026-09-26)
                ins.append(_assumed("10-year risk band not measured", 0.0,
                                    "the share of top-fifth adults in the five-to-under-twenty-percent "
                                    "band is transferred from three US biobanks (Aragam 2020); "
                                    "supply lipids and blood pressure to gate"))
            ib = basis_of(d.inputs, declared=d.basis)
            decisions.append({"decision": d.key, "label": d.label,
                              "decision_key": "statin_initiation",
                              "priority": 2,
                              "genes": [], "basis": basis_of(
                                  ins, declared=d.basis),
                              "exposure": 1.0,
                              "value_if_exposed": round(nmb, 2),
                              "if_exposed_basis": ib,
                              "if_exposed_status": status_of(ib, d.inputs, nmb),
                              "if_exposed_label": "for an adult 40-75 in "
                                                  "primary prevention",
                              "nmb": round(nmb, 2), "sources": list(d.sources),
                              "note": d.note,
                              "inputs": [i.as_dict() for i in ins]})
        else:
            prs_out.append({"label": label, "reason": EXCL_NO_DECISION_EVIDENCE})
    return prs_out


def _polygenic_decisions(decisions, carrier_excluded, prs_out, fwe_rows, included, excluded, *,
                         sex, age):
    """The decisions with the polygenic and biomarker rows added, and the disease rows they replace."""
    # AN FH CARRIER OWNS ITS STATIN DECISION even where its value is not
    # quantified at this age (closure pass, 2026-09-28): the polygenic
    # population-average statin row never stands in for a monogenic finding
    _fh_unq = [e for e in carrier_excluded
               if str(e.get("reason") or "").startswith("no published value at this age: Spencer 2022")]
    if _fh_unq:
        _drop = [d for d in decisions if d["decision"] == "prs_cad_statin"]
        decisions = [d for d in decisions if d["decision"] != "prs_cad_statin"]
        prs_out += [{"label": str(d.get("label") or ""),
                     "reason": "the statin decision belongs to the familial hypercholesterolemia "
                               "finding (its value is not quantified at this age); a polygenic "
                               "population-average row does not stand in for it"} for d in _drop]
    cad_priced = any(d["decision"] == "prs_cad_statin" for d in decisions) or bool(_fh_unq)
    _prs_age_skipped: list = []
    poly, poly_labels = polygenic_rows(fwe_rows, sex=sex, age=age,
                                       cad_priced=cad_priced, skipped=_prs_age_skipped)
    decisions += poly
    prs_out = [e for e in prs_out if e["label"] not in poly_labels]
    # R4 M2 (2026-10-24): a score left unpriced for its age leaves a record, as the comment on PRS_REFERENCE_AGES says ("the finding stays visible")
    excluded = excluded + prs_out + _prs_age_skipped
    # audit round 4 (R4-8): a finding priced as a polygenic / biomarker
    # decision is not also pooled as a disease row under the same label
    _poly = set(poly_labels)
    twins = [r for r in included if str(r.get("label") or "") in _poly]
    included = [r for r in included if r not in twins]
    excluded = excluded + [{"label": str(r.get("label") or ""),
                            "reason": f"{EXCL_SAME_DECISION}: its polygenic decision"}
                           for r in twins]
    return decisions, included, excluded


def _prepare_pool_rows(included, excluded, evidence_haircut, *, sex, age, horizon):
    """The pooled disease rows with their penetrance prepared and their inputs and basis attached."""
    # POOL INPUTS, PREPARED ONCE FOR EVERY ENGINE (audit rounds 5-6):
    # corrected quoted penetrance by sex, converted to the horizon from the
    # observed age, men never valued from breast/ovarian pools, nothing past
    # the quoted age (econ/pool_inputs.py). Reviewed-anchor rows keep theirs.
    from econ.methods.pool_inputs import prepare as _prepare_pool
    _anchored = [r for r in included if r.get("_anchor") is not None]
    _plain, _pool_excl, _unconv = _prepare_pool(
        [r for r in included if r.get("_anchor") is None],
        sex=sex, age=age, horizon=horizon)
    included = _anchored + _plain
    excluded = excluded + _pool_excl
    _unconverted = [r for r in included if str(r.get("label") or "") in set(_unconv)]
    for r in included:
        r["_inputs"] = disease_inputs(r, evidence_haircut)
        # a risk converted to the window from the person's age reads the age
        if r.get("penetrance_note"):
            r["_inputs"] = list(r["_inputs"]) + _stated_age(age)
        if r in _unconverted:
            r["_inputs"] = list(r["_inputs"]) + [_assumed(
                "penetrance converted to the horizon", 0.0,
                "a cumulative risk to an age priced over the horizon; not "
                "converted (no verified quote age, or no observed age), so it "
                "overstates the events reachable in the window")]
        r["_basis"] = basis_of(r["_inputs"])
    return included, excluded


def _no_change_and_wellness(_appl_no_change, no_change, wellness_no_change, wellness_found,
                            decisions, age):
    """The no-change-in-care rows; the measured-null wellness decisions are appended to `decisions`."""
    unchanged = list(_appl_no_change)
    for g in sorted(no_change):
        why, srcs = NO_CHANGE_IN_CARE[g]
        ins = _source_inputs("guideline: no change in care", srcs)
        unchanged.append({"gene": g, "basis": basis_of(ins, declared=BASIS_NO_CHANGE),
                          "nmb": 0.0, "reason": why, "sources": list(srcs),
                          "inputs": [i.as_dict() for i in ins]})
    for k in sorted(wellness_no_change):
        spec = WELLNESS_TRIAL[k]
        ins = (list(_source_inputs("guideline: no change in care", spec["sources"]))
               + list(_stated_age(age)))
        unchanged.append({
            "gene": ("vitamin D" if k == "vitamin d" else "B12")
                    + f" (at age {float(age):g})",
            "basis": basis_of(ins, declared=BASIS_NO_CHANGE), "nmb": 0.0,
            "reason": (f"outside the trial's population at this age: "
                       f"{spec['trial']}; {spec['guideline']}"),
            "sources": list(spec["sources"]),
            "inputs": [i.as_dict() for i in ins]})
    for k in wellness_found:
        if k in wellness_no_change:
            continue
        _prefix, why, srcs = WELLNESS_NULLS[k]
        ins = _source_inputs("effect in a randomized trial (measured null)", srcs)
        decisions.append({"decision": f"wellness_{k.replace(' ', '_')}",
                          "label": f"{k.upper() if k == 'b12' else k.title()} "
                                   "testing and supplementation",
                          "genes": [], "basis": basis_of(
                              ins, declared=BASIS_MEASURED_NULL),
                          "exposure": None, "nmb": 0.0,
                          "value_if_exposed": None, "if_exposed_basis": None,
                          "sources": list(srcs), "note": why,
                          "inputs": [i.as_dict() for i in ins]})
    return unchanged


def _engine_conditions(included, excluded, evidence_haircut, *, sex, wtp, horizon, test_cost):
    """The disease-pool rows the pooled engine values, after the female-pool rule for men."""
    # audit round 4: a man is never valued from a breast/ovarian risk pool
    # (baseline risk there is female); BRCA men are refused the same way
    if str(sex or "").strip().lower().startswith("m"):
        female_pool = [r for r in included
                       if str(r.get("coi_key") or "") == "BreastOvarian"]
        included = [r for r in included if r not in female_pool]
        excluded = excluded + [{"label": str(r.get("label") or ""),
                                "reason": (EXCL_MALE_BRCA
                                           if _genes(r) & {"BRCA1", "BRCA2"} else
                                           "a female breast/ovarian risk; no "
                                           "published value for men")}
                               for r in female_pool]
    findings = [_finding(r, evidence_haircut) for r in included]
    pools = _ee.pool_findings(findings)
    with _ep.overridden(ONE_ACTION_PER_DISEASE):
        ev = (_ee.evaluate_pools(pools, wtp=wtp, horizon_years=horizon,
                                 test_cost=test_cost) if pools else None)

    conditions = []
    for c in (ev or {}).get("conditions", ()):
        key = c.get("condition")
        members = [r for r in included
                   if (r.get("_anchor").coi_key if r.get("_anchor") else r["coi_key"])
                   == key]
        inputs = _dedup([i for r in members for i in r["_inputs"]])
        conditions.append({
            "condition": c.get("condition", ""),
            "nmb": float(c["inmb"]),
            "findings": [{"label": str(r.get("label") or ""),
                          "basis": r["_basis"],
                          "inputs": [i.as_dict() for i in r["_inputs"]]}
                         for r in members],
            "basis": basis_of(inputs) if members else BASIS_DEFAULT,
            "inputs": [i.as_dict() for i in inputs],
        })
    return included, excluded, conditions


def _status_and_selection(conditions, pgx, decisions, unchanged, fwe_rows, excluded, *, age, wtp):
    """Every row's status, then one row per decision with its alternatives and selection record."""
    for row in conditions + pgx + decisions + unchanged:
        row["status"] = (STATUS_NOT_CALCULATED if row.get("today_missing")
                         else status_of(row.get("basis", ""),
                                        row.get("inputs") or (), row.get("nmb")))
    # audit round 4: a decision read from a genotype called with low
    # confidence is modeled, never evidence-supported
    low_conf = {g for r in fwe_rows or () if str(r.get("confidence") or "")
                .strip().lower() in ("low", "very low", "uncertain")
                for g in _genes(r)}
    for d in decisions:
        # a measured null is $0 whatever the call's confidence
        if (low_conf & set(d.get("genes") or ())
                and d.get("status") != STATUS_NULL):
            d["inputs"] = list(d.get("inputs") or ()) + [_assumed(
                "genotype called with low confidence", 0.0,
                "the producer marks this call low-confidence").as_dict()]
            d["status"] = status_of(d.get("basis", ""), d["inputs"], d.get("nmb"))
    for d in decisions:
        if age is not None and d.get("age_at_identification") is not None:
            d["_age_gap"] = abs(float(d["age_at_identification"]) - float(age))
    _before_dedup = list(decisions)
    decisions, duplicates, selection = one_per_decision(decisions)
    _alternatives = [{k: r.get(k) for k in ("decision", "decision_key", "label", "nmb",
                                            "status", "note", "modelled_reason",
                                            # the qualification and the health
                                            # terms need them (2026-09-27)
                                            "strategy", "basis", "inputs", "health",
                                            "sources", "exposure", "horizon",
                                            "age_at_identification",
                                            "if_exposed_label",
                                            "conditional_context", "model_basis",
                                            # an alternative states where its penetrance comes from (second reading, 2026-10-23: every
                                            # alternative card read "Penetrance: not stated", Bennette's included, which is excluded for it)
                                            "penetrance_basis", "penetrance_ref")}
                     | {k: r[k] for k in PAYER_KEYS if k in r}
                     for r in _before_dedup if r not in decisions]
    for d in decisions:
        d.pop("_age_gap", None)
    excluded = excluded + duplicates
    for d in decisions:
        if (str(d.get("decision", "")).startswith("carrier_hboc")
                and d.get("nmb") is not None):
            v = brca_age_scenario(age, wtp)
            if v is not None:
                d["scenario"] = {
                    "value": v,
                    "label": ("age-specific published value, Guzauskas 2020 "
                              "eTable (includes relatives' cascade testing; "
                              "QALYs to 4 decimals); a scenario, in neither total"),
                    "source": "PMID 33119106"}
    return decisions, excluded, selection, _alternatives


class _Tiers(NamedTuple):
    """The rows by evidence tier and the additivity verdict on each sum."""
    rows_all: list
    nominal: list
    supported: list
    research: list
    verdict_ev: dict
    verdict_res: dict
    verdict_all: dict
    verdict_nominal: dict | None
    per_drug: list
    verdict_per_drug: dict | None
    unverifiable: dict


class _Totals(NamedTuple):
    """The published totals, the reasons any was not summed, and the coverage summary."""
    findings_value: float | None
    charged: float
    evidence_value: float | None
    research_value: float | None
    total: float | None
    not_summed: dict
    coverage: dict


def _additivity_tiers(conditions, pgx, decisions, unchanged, *, rate, sequencing_sunk):
    """The rows split into evidence-supported, research and nominal, with the guard's verdict on each."""
    # TWO FIGURES, NEVER SUMMED IN A HEADLINE (project evidence brief).
    # Evidence-supported: every material input sourced, nulls and negatives
    # included. Research: modeled, shown, excluded. The test is charged once
    # only when it is not sunk; the figure net of it is kept beside.
    rows_all = conditions + pgx + decisions + unchanged
    # A COST OF UNKNOWN PRICE YEAR IS IN NO CONSTANT-DOLLAR SUM (closure pass,
    # 2026-09-28): shown on its row as nominal, never added to a 2019-USD subtotal
    nominal = [r for r in rows_all if str(r.get("cost_price_year")) == "unknown" and r.get("nmb")]
    supported = [r for r in rows_all if r["status"] in EVIDENCE_SUPPORTED and r not in nominal]
    research = [r for r in rows_all if r["status"] in RESEARCH and r not in nominal]
    # THE GUARD ON EVERY SUM (2026-10-08, `econ.additivity`). A total is
    # published only for rows that may be added: no two claim one consequence,
    # every row is a QALY-based net monetary benefit for the person, and no
    # basis the rows declare differs. A refused set has NO total (None, with
    # the reason in `additivity` and `not_summed`), never $0. For an additive
    # set the sum is the same expression as before, to the cent.
    from econ.qualification import additivity as _add
    _families = {id(r): "engine" for r in conditions + pgx}
    _families.update({id(r): "decision" for r in decisions + unchanged})
    _carrier_keys = {cv.key: cv.decision_key for cv in CARRIER_VALUES}

    def _verdict(rows, label, **kw):
        held = {str(d.get("decision_base") or d.get("decision") or "")
                for d in rows if d.get("decision") and d.get("nmb")}
        owners = {dis: cv.key for cv in CARRIER_VALUES if cv.key in held
                  for dis in cv.diseases}
        return _add.assess(rows, families=_families,
                           lifetime_bases=frozenset(_LIFETIME),
                           carrier_keys=_carrier_keys, disease_owners=owners,
                           engine_rate=rate, sequencing_sunk=sequencing_sunk,
                           name=label, **kw)
    _ut = _add.UNVERIFIABLE_BY_TIER
    verdict_ev = _verdict(supported, "evidence-supported", unverifiable=_ut["evidence"])
    verdict_res = _verdict(research, "research", unverifiable=_ut["research"])
    # the internal reconciliation sum takes the research tier's policy for its
    # research rows; its evidence rows are held to the evidence tier's by
    # `verdict_ev`, and a refused evidence total refuses this one too
    verdict_all = _verdict(supported + research,
                           "evidence-supported and research together (internal reconciliation)",
                           unverifiable=_ut["research"])
    verdict_nominal = (_verdict(nominal, "unknown price year (nominal)", nominal=True,
                                unverifiable=_ut["research"])
                       if nominal else None)
    _per_drug = [d for d in decisions
                 if d.get("decision_base", d["decision"]) in DECISIONS]
    verdict_per_drug = (_verdict(_per_drug, "per-drug decision rows", nominal=True,
                                 unverifiable=_ut["research"])
                        if _per_drug else None)
    return _Tiers(rows_all, nominal, supported, research, verdict_ev, verdict_res, verdict_all,
                  verdict_nominal, _per_drug, verdict_per_drug, _ut)


def evidence_zero_kind(value, rows) -> str | None:
    """What an evidence-supported total of exactly zero is, as a `ZeroKind` value (external review, 2026-11-24); None when it is not zero.

    The sum of no row is not a measured zero. With no evidence-supported row at all nothing was valued, so the total is "not
    established" (INSUFFICIENT_EVIDENCE) and no page may print it as $0. With rows, every one of them is valued at zero by a trial's
    measured null or a guideline's no change in care: NO_CHANGE_IN_CARE when every row is the guideline's, else TRUE_MODELED_ZERO."""
    from econ.lifecourse.status import ZeroKind
    if value is None or abs(float(value)) > 1e-9:
        return None
    rows = list(rows or ())
    if not rows:
        return ZeroKind.INSUFFICIENT_EVIDENCE.value
    if all(r.get("status") == STATUS_NO_CHANGE for r in rows):
        return ZeroKind.NO_CHANGE_IN_CARE.value
    return ZeroKind.TRUE_MODELED_ZERO.value


def _totals_and_coverage(tiers, *, sequencing_sunk, test_cost):
    """The evidence-supported, research and combined totals, the refusals and the coverage."""
    from econ.qualification import additivity as _add
    (rows_all, _nominal, supported, research, verdict_ev, verdict_res, verdict_all,
     _verdict_nominal, _per_drug, _verdict_per_drug, _ut) = tiers
    findings_value = _add.total(supported, verdict_ev)
    charged = 0.0 if sequencing_sunk else float(test_cost)
    evidence_value = None if findings_value is None else findings_value - charged
    research_value = _add.total(research, verdict_res)
    total = (evidence_value + research_value
             if (verdict_all["additive"] and evidence_value is not None
                 and research_value is not None) else None)
    not_summed = {}
    if evidence_value is None:
        for k in ("evidence_supported_value", "nmb_on_sourced_parameters_only",
                  "value_net_of_test"):
            not_summed[k] = _add.refusal_text(verdict_ev)
    if research_value is None:
        for k in ("research_value", "nmb_resting_on_defaults"):
            not_summed[k] = _add.refusal_text(verdict_res)
    if total is None:
        not_summed["nmb"] = _add.refusal_text(
            verdict_ev if evidence_value is None else
            verdict_res if research_value is None else verdict_all)

    def _pos(rs):
        return sum(max(0.0, float(r.get("nmb") or 0.0)) for r in rs)
    pos_supported = _pos(supported) if verdict_ev["additive"] else None
    pos_research = _pos(research) if verdict_res["additive"] else None
    considered = (None if pos_supported is None or pos_research is None
                  else pos_supported + pos_research)
    coverage = {
        "positive_value_considered": _add.rounded(considered),
        "positive_value_fully_sourced": _add.rounded(pos_supported),
        "positive_value_research": _add.rounded(pos_research),
        "share_fully_sourced": (round(pos_supported / considered, 4)
                                if considered else None),
        "n_positive_fully_sourced": sum(1 for r in supported
                                        if float(r.get("nmb") or 0) > 0),
        # WHAT A TOTAL OF ZERO IS (external review, 2026-11-24): how many rows the evidence-supported value rests on, and, when it is
        # exactly zero, the kind of zero it is; a page prints "$0" only for a measured zero, never for the sum of no row
        "n_evidence_rows": len(supported),
        "evidence_zero_kind": evidence_zero_kind(evidence_value, supported),
        "n_research": len(research),
        "n_not_calculated": sum(1 for r in rows_all
                                if r["status"] == STATUS_NOT_CALCULATED),
        "n_null": sum(1 for r in rows_all
                      if r["status"] in (STATUS_NULL, STATUS_NO_CHANGE)),
        "n_negative": sum(1 for r in rows_all if r["status"] == STATUS_NEGATIVE),
        "n_material_unsourced_inputs": len({
            (i["name"], i["ref"]) for r in research if float(r.get("nmb") or 0)
            for i in r.get("inputs") or () if i["tier"] == TIER_ASSUMPTION}),
        "research_value_excluded": _add.rounded(research_value),
    }
    return _Totals(findings_value, charged, evidence_value, research_value, total, not_summed,
                   coverage)


def _uncertainty_and_sources(tiers, totals, *, wtp, age, horizon, rate, mcf, test_cost):
    """The uncertainty summary, the structure inputs, the uncited inputs, citations and per-drug sum."""
    rows_all, verdict_ev, verdict_res = tiers.rows_all, tiers.verdict_ev, tiers.verdict_res
    _per_drug, verdict_per_drug, charged = tiers.per_drug, tiers.verdict_per_drug, totals.charged
    from econ.methods import modeled_uncertainty as _mu
    uncertainty = _mu.summarize(
        rows_all, wtp=wtp, age=age, evidence=EVIDENCE_SUPPORTED, research=RESEARCH,
        charged=charged,
        # an interval on a sum that is not published would be an interval
        # on a figure that does not exist
        not_summed=frozenset(t for t, v in (("evidence", verdict_ev),
                                            ("research", verdict_res))
                             if not v["additive"]))
    structure = structure_inputs(horizon=horizon, rate=rate, wtp=wtp, mcf=mcf,
                                 test_cost=test_cost)
    rows_inputs = [i for r in rows_all for i in r.get("inputs") or ()]
    uncited = sorted({(i["name"], i["ref"]) for i in rows_inputs
                      if i["tier"] == TIER_ASSUMPTION})
    citations = sorted({s.strip() for i in rows_inputs if i["citation"]
                        for s in i["citation"].split(";") if s.strip()})
    pgx_decision_sum = (sum(float(d["nmb"] or 0.0) for d in _per_drug)
                        if verdict_per_drug is None or verdict_per_drug["additive"]
                        else None)
    return uncertainty, structure, uncited, citations, pgx_decision_sum


def _alt_wtp_values(decisions, *, disease_rows, fwe_rows, carrier_candidates, labs,
                    reproductive_carriers, pgx_table, evidence_haircut, wtp, alt_wtp, test_cost,
                    sex, age, sequencing_sunk, planned_drugs, current_drugs, pgx_called):
    """The two totals recomputed at the second value of a QALY, or None."""
    alt = None
    if alt_wtp and float(alt_wtp) != float(wtp):
        _a = build(disease_rows=disease_rows, fwe_rows=fwe_rows,
                   carrier_candidates=carrier_candidates, labs=labs,
                   reproductive_carriers=reproductive_carriers,
                   pgx_table=pgx_table, evidence_haircut=evidence_haircut,
                   wtp=float(alt_wtp), test_cost=test_cost, sex=sex, age=age,
                   sequencing_sunk=sequencing_sunk, planned_drugs=planned_drugs,
                   current_drugs=current_drugs, alt_wtp=None, pgx_called=pgx_called,
                   _sex_branch=True)
        # audit m1: polygenic expected values are stored as $ at $100,000
        # per QALY (their QALY and cost terms are not kept), so they are NOT
        # rescaled; said so rather than implied.
        held = sorted({d["decision"] for d in decisions
                       if str(d["decision"]).startswith("prs_")
                       and d["decision"] != "prs_cad_statin"})
        alt = {"wtp": float(alt_wtp),
               "evidence_supported_value": _a["evidence_supported_value"],
               "research_value": _a["research_value"],
               "held_at_base_wtp": held}
    return alt


def _assemble_output(tiers, totals, *, included, pgx, decisions, unchanged, alt, uncertainty,
                     test_cost, sequencing_sunk, horizon, wtp, rate, age, planned, current, sex,
                     conditions, conditional, disease_rows, fwe_rows, _cand_rows,
                     reproductive_carriers, routed_out, excluded, pgx_excluded, _pgx_unresolved,
                     other_beneficiaries, testing_strategy, pgx_decision_sum, structure, uncited,
                     citations):
    """The modeled-total result dict, from the rows, the totals and their verdicts."""
    from econ.qualification import additivity as _add
    (_rows_all, nominal, _supported, _research, verdict_ev, verdict_res, verdict_all,
     verdict_nominal, _per_drug, verdict_per_drug, _ut) = tiers
    (findings_value, charged, evidence_value, research_value, total, not_summed,
     coverage) = totals
    out = {
        "available": bool(included or pgx or decisions or unchanged),
        # INTERNAL RECONCILIATION ONLY (audit M10): evidence + research, the
        # sum the rows must reconcile to. Never rendered, never a headline.
        "nmb": _add.rounded(total),
        "at_alt_wtp": alt,
        "uncertainty": uncertainty,
        "test_cost": round(float(test_cost), 2),
        "sequencing_sunk": bool(sequencing_sunk),
        "test_cost_charged": round(charged, 2),
        "value_net_of_test": _add.rounded(
            None if findings_value is None else findings_value - float(test_cost)),
        "value_net_of_test_basis": NET_OF_TEST_BASIS,
        "horizon_years": horizon,
        "wtp": wtp,
        "discount_rate": rate,
        "price_year": PRICE_YEAR,
        "age_observed": age is not None,
        # Counts and the decisions they moved, never the names stated.
        "intake": {"planned_n": len(planned), "current_n": len(current),
                   "planned_rows": sorted(d["decision"] for d in decisions
                                          if d.get("intake") == "planned"),
                   "current_rows": sorted(d["decision"] for d in decisions
                                          if d.get("intake") == "current")},
        "sex_observed": str(sex or "").strip().lower()[:1] in ("m", "f"),
        "conditions": conditions,
        "drug_response": pgx,
        "decisions": decisions,
        "no_change_in_care": unchanged,
        # VALUES THAT HOLD ONLY ONCE A CONTEXT IS MET (2026-09-26): shown,
        # never in either total.
        "conditional": conditional,
        # REPRODUCTIVE DECISION INFORMATION (2026-09-26): partner-testing
        # probabilities, test counts and prices; no outcome is valued and
        # nothing here enters a personal total.
        "reproductive_information": reproductive_information(
            list(disease_rows or ()) + list(fwe_rows or ()) + _cand_rows,
            extra_genes=reproductive_carriers),
        "reproductive_unresolved": reproductive_unresolved(
            list(disease_rows or ()) + list(fwe_rows or ()) + _cand_rows,
            extra_genes=reproductive_carriers),
        # one entry per (finding, reason): two curated models sharing a
        # finding (BRCA in a man: HBOC and breast screening) state it once
        "excluded": list({(str(e.get("label") or ""), str(e.get("reason") or "")): e
                          for e in routed_out + excluded + pgx_excluded
                          + _pgx_unresolved}.values()),
        "evidence_supported_value": _add.rounded(evidence_value),
        "research_value": _add.rounded(research_value),
        "nmb_on_sourced_parameters_only": _add.rounded(evidence_value),
        "nmb_resting_on_defaults": _add.rounded(research_value),
        # EVERY FIGURE ABOVE THAT THE GUARD REFUSED, WITH WHY (None above, a
        # reason here): a consumer renders "not summed", never $0
        "not_summed": not_summed,
        "additivity": {
            "evidence_supported": verdict_ev, "research": verdict_res,
            "combined": verdict_all, "nominal": verdict_nominal,
            "per_drug_rows": verdict_per_drug,
            "unverifiable_identity": dict(_ut),
            "basis_refuses": sorted(_add.BASIS_REFUSES),
            "rule": verdict_all["rule"]},
        "coverage": coverage,
        "other_beneficiaries": other_beneficiaries,
        # THE TESTING-STRATEGY LEDGER (closure pass, 2026-09-28): the
        # source's per-patient-tested figures; never a total, never a headline
        "testing_strategy": testing_strategy + [x for x in (hereditary_panel_ex_ante(age, wtp),) if x],
        "nominal_rows": [str(r.get("decision") or r.get("label") or "") for r in nominal],
        "nominal_value_unknown_price_year": (
            _add.rounded(_add.total(nominal, verdict_nominal)) if nominal else None),
        "prepare_scenario": prepare_scenario(age=age, horizon=horizon, rate=rate,
                                             wtp=wtp,
                                             per_drug_sum=pgx_decision_sum),
        "structure": [i.as_dict() for i in structure],
        "uncited_inputs": [{"name": n, "ref": r} for n, r in uncited],
        "citations": citations,
        "qualification": "modeled, unresolved",
    }
    return out


def _annotate_reference_and_methods(out, decisions, disease_rows, fwe_rows, _cand_rows):
    """Adds reproductive methods, reference versions and method states to `out`; returns the inventory."""
    # a recessive carrier's exclusion ("another beneficiary") whose gene has
    # a partner-testing record is reproductive decision information
    _rg = {x["gene"] for x in out["reproductive_information"]}
    _lab_genes = {str(r.get("label") or ""): _genes(r) for r in
                  list(disease_rows or ()) + list(fwe_rows or ()) + _cand_rows}
    for e in out["excluded"]:
        if (e.get("reason") == EXCL_OTHER_BENEFICIARY
                and _lab_genes.get(e.get("label"), set()) & _rg):
            e["method"] = "REPRODUCTIVE_INFORMATION_VALUE"
    # THE REFERENCE DATA EVERY FIGURE RESTS ON (2026-09-26 release gate)
    from econ.parameters import reference_versions as _rv
    out["reference_versions"] = _rv.snapshot()
    _pgx_v = _rv.pgx_version()
    _pgx_genes = set(GENE_DECISIONS)
    for r in list(out["drug_response"]) + list(out["decisions"]):
        if (r in out["drug_response"]
                or set(r.get("genes") or ()) & _pgx_genes
                or _base(str(r.get("decision") or "")) in DECISIONS):
            r["clinpgx_snapshot"] = _pgx_v
    # WHY EACH NUMBER EXISTS OR DOES NOT (2026-09-26): one method state per
    # row and exclusion, beside the evidence tier and never instead of it.
    from econ.qualification import monetization_state as _ms
    for d in decisions:
        d.setdefault("method", _ms.classify_decision(d).value)
    for e in out["excluded"]:
        e.setdefault("method", _ms.classify_exclusion(e).value)
    inv = _ms.inventory(out)
    out["monetization"] = {k: v for k, v in inv.items() if k != "rows"}
    out["monetization"]["rows"] = inv.get("rows")
    return inv


def _attach_sex_context(out, *, sex_context, _sex_branch, disease_rows, fwe_rows,
                        carrier_candidates, labs, reproductive_carriers, pgx_table,
                        evidence_haircut, wtp, test_cost, sex, age, sequencing_sunk,
                        planned_drugs, current_drugs, pgx_called):
    """Adds the sex context to `out`, and both sex branches when sex is unresolved and matters."""
    # SEX CONTEXT (2026-09-26): the state and where it came from; when sex is
    # unresolved, every sex-dependent pathway priced on BOTH branches.
    _st = sex_state(sex)
    out["sex_context"] = {"state": _st,
                          "source": (sex_context or {}).get("source") or (
                              "caller" if _st != SEX_UNRESOLVED else None),
                          "detail": (sex_context or {}).get("detail"),
                          "conflict": (sex_context or {}).get("conflict")}
    out["sex_branches"] = None
    out["evidence_supported_range_if_sex_unresolved"] = None
    if _st == SEX_UNRESOLVED and not _sex_branch:
        br = {}
        for st, sx_ in ((SEX_KNOWN_FEMALE, "female"), (SEX_KNOWN_MALE, "male")):
            b = build(disease_rows=disease_rows, fwe_rows=fwe_rows,
                      carrier_candidates=carrier_candidates, labs=labs,
                      reproductive_carriers=reproductive_carriers,
                      pgx_table=pgx_table, evidence_haircut=evidence_haircut,
                      wtp=wtp, test_cost=test_cost, sex=sx_, age=age,
                      sequencing_sunk=sequencing_sunk,
                      planned_drugs=planned_drugs, current_drugs=current_drugs,
                      alt_wtp=None, pgx_called=pgx_called, _sex_branch=True)
            br[st] = {"evidence_supported_value": b["evidence_supported_value"],
                      "evidence_zero_kind": (b.get("coverage") or {}).get("evidence_zero_kind"),
                      "research_value": b["research_value"],
                      "decisions": [(d["decision"], d.get("nmb"), d.get("status"))
                                    for d in b.get("decisions") or ()
                                    if d.get("nmb")],
                      "actionable_without_anchor": [x.get("label") for x in
                                                    b.get("excluded") or ()
                                                    if x.get("reason") == EXCL_MALE_BRCA]}
        vals = [br[k]["evidence_supported_value"] for k in br]
        rvals = [br[k]["research_value"] for k in br]
        # a branch whose total was refused is None: compared as a value, never
        # ordered (`max` of a number and None is not a statement)
        depends = (len(set(vals)) > 1
                   or any(v != out["evidence_supported_value"] for v in vals)
                   or len(set(rvals)) > 1
                   or any(br[k]["actionable_without_anchor"] for k in br))
        # only a pathway that DEPENDS on sex leaves sex a missing context; a
        # genome with nothing sex-dependent is not incomplete for want of it
        if depends:
            out["sex_branches"] = br
            if (len(set(vals)) > 1
                    or any(v != out["evidence_supported_value"] for v in vals)):
                out["evidence_supported_range_if_sex_unresolved"] = (
                    [min(vals), max(vals)] if None not in vals else None)


def _merge_selection(out, decisions, selection, _alternatives, inv):
    """Adds the assessment, the alternatives and every candidate's selection record to `out`."""
    from econ.qualification import monetization_state as _ms
    # ASSESSMENT COMPLETENESS (2026-09-26): after the sex branches, which
    # themselves leave the assessment open when sex is unresolved
    out["assessment"] = _ms.assessment(out, inv)
    out["alternatives"] = _alternatives
    # EVERY CANDIDATE IN ONE PLACE (2026-09-26): a conditional value and an
    # alternative input set join the selection record of the decision they
    # are an alternative for, so what was considered, what was selected and
    # why the rest was not are read together, and none disappears.
    _dkey = {cv.key: cv.decision_key for cv in CARRIER_VALUES}
    _by_key = {rec["decision_key"]: rec for rec in selection}

    def _rec(k):
        if k not in _by_key:
            _by_key[k] = {"decision_key": k, "relationship": REL_SINGLE,
                          "selected": None, "considered": []}
            selection.append(_by_key[k])
        return _by_key[k]
    for c in out["conditional"]:
        d = _ALTERNATIVE_FOR.get(c["decision"], c["decision"])
        k = (_dkey.get(d) or next((x.get("decision_key") or x["decision"]
                                   for x in decisions if x["decision"] == d), None) or d)
        rec = _rec(k)
        rel = _CONDITIONAL_RELATION.get(c["decision"], REL_MODELS)
        rec["considered"].append({
            "decision": c["decision"], "label": c.get("label"),
            "role": ROLE_CONDITIONAL, "value": c.get("value_if_context"),
            "status": "CONDITIONAL", "context": c.get("context"),
            "relation": rel,
            "reason": (("another model of the same strategy, whose key input "
                        "holds only if " if rel == REL_MODELS else
                        "another strategy for the decision, valued only if ")
                       + str(c.get("context") or "its context holds")),
            "in_total": False})
        if rec["selected"] is not None:
            rec["relationship"] = (rel if rec["relationship"] in (REL_SINGLE, rel)
                                   else "models and strategies")
    for d in decisions:
        if d.get("scenario_value") is not None:
            _rec(d.get("decision_key") or d["decision"])["considered"].append({
                "decision": d["decision"], "label": d.get("label"),
                "role": ROLE_SCENARIO, "value": d["scenario_value"],
                "status": "SCENARIO", "reason": d.get("scenario_assumption"),
                **({"not_defensible": d["scenario_not_defensible"]} if d.get("scenario_not_defensible") else {}),
                "in_total": False})
    for rec in selection:
        if rec["selected"] is None and rec["considered"]:
            rec["relationship"] = ("conditional only" if all(
                c["role"] == ROLE_CONDITIONAL for c in rec["considered"])
                else rec["relationship"])
        # THE SELECTED ROW'S REASON DESCRIBES WHAT IS NOW BESIDE IT: it was
        # written before conditional values and alternative input sets
        # joined the record, so "the only candidate" could sit beside one
        sel = next((c for c in rec["considered"] if c["role"] == ROLE_SELECTED), None)
        others = {c["role"] for c in rec["considered"] if c["role"] != ROLE_SELECTED}
        if sel and sel["reason"] == "the only candidate for this decision" and others:
            if ROLE_CONDITIONAL in others:
                sel["reason"] = ("the only candidate that applies to this person as found; "
                                 "the one below holds only in its stated context")
            elif others == {ROLE_SCENARIO}:
                sel["reason"] = ("the only model for this decision; the same model under "
                                 "alternative published inputs is shown below as a scenario")
                rec["relationship"] = "single model, with a scenario"
    out["selection"] = selection


def _finish_output(out, research, verdict_all, *, disease_rows, carrier_candidates,
                   held_candidates, wtp, sex, age, current, labs, fwe_rows=(), pgx_genotypes=None):
    """Adds the payer view, the high scenario, held models, row identities and grade labels to `out`."""
    from econ.qualification import additivity as _add
    out["row_estimates"] = _row_estimates_for(out, list(disease_rows or ()) + list(fwe_rows or ()) + list(carrier_candidates or ()),
                                          wtp=wtp, sex=sex, labs=labs, pgx_genotypes=pgx_genotypes, age=age)
    # THE PAYER'S VIEW, APART (2026-10-05): the consumer's net benefit above counts
    # QALYs (and the household's own costs) under assumed full coverage; the cost to the
    # insurer is listed here and is never added to, or netted from, a consumer value.
    out["payer_view"] = [{"decision": r["decision"], "label": r["label"], "payer_cost": r["payer_cost"],
                          "nmb_full_cost": r.get("nmb_full_cost"),
                          "in_consumer_total": r in out.get("decisions", ()), "note": r.get("payer_cost_note")}
                         for r in list(out.get("decisions", ())) + list(out.get("conditional", ())) if "payer_cost" in r]
    # THE RESEARCH VALUE AND THE PERSON-PERSPECTIVE ROWS (review 2026-10-09, F1). Kept IN
    # the research value: the registry values a child from the consumer's side, and the
    # additivity guard adds such rows by the project's rule (pinned in
    # tests/unit/test_additivity_pediatric_perspective.py); taking them out would change a
    # published aggregate and is the project's decision (review F2). What is fixed here is
    # that the sum never hides it: the rows inside it are named, and the insurer's cost
    # each leaves out is printed beside that row, never netted from or added to the sum.
    _pp = [r for r in research if "payer_cost" in r and r.get("nmb")]
    if _pp and out.get("research_value") is not None:
        out["research_value_person_perspective"] = {
            "decisions": [r["decision"] for r in _pp], "labels": [r["label"] for r in _pp],
            "note": ("includes the value to the person of each row named, valued with full insurance "
                     "coverage assumed: QALYs only, the insurer's cost not netted; that cost and each "
                     "row's NMB at full cost are stated beside the row")}
    out["scenario_high"] = highest_defensible_scenario(
        out, additive=verdict_all["additive"],
        not_summed_reason="" if verdict_all["additive"] else _add.refusal_text(verdict_all))
    # A section with a conditional value, a sex branch or an open pathway IS
    # available: "no finding could be priced" was rendered for a male BRCA2
    # carrier and for an unresolved-sex one whose female branch was priced.
    out["available"] = bool(out["available"] or out["conditional"]
                            or out["sex_branches"] or out.get("selection")
                            or out["assessment"]["state"] == "INCOMPLETE_ASSESSMENT")
    # THE LEDGER IDENTITY AND SOURCE CONTEXT OF EVERY ROW (2026-09-27),
    # authored here, beside the producer, so the canonical ledger can check
    # each row for duplicate credit (econ.modeled_identity)
    # HELD MODELS (decision D-006): each held model's value beside its reason, after every total is made; the key is added only when a
    # held model fires, so a run without one is unchanged. A finding left with no anchor says it is held, not that no model exists.
    _held = held_rows(list(disease_rows or ()) + list(carrier_candidates or ()) + list(held_candidates or ()),
                      wtp=wtp, sex=sex, age=age, current=current, labs=labs)
    if _held:
        out["held_values"] = _held
        _held_genes = {g for h in _held for g in h["genes"]}
        for e in out.get("excluded") or ():
            if e.get("reason") == EXCL_NO_ANCHOR and set(e.get("genes") or ()) & _held_genes:
                e["reason"] = EXCL_HELD_MODEL
    from econ.qualification import modeled_identity as _mi
    _mi.annotate(out, lifetime_bases=frozenset(_LIFETIME),
                 carrier_keys={cv.key: cv.decision_key for cv in CARRIER_VALUES})
    # THE MODEL GRADE LABEL under every research value (project, 2026-11-02): one line of what the model rests on, from one reader
    from econ.qualification import grade_labels as _gl
    _gl.annotate(out, RESEARCH)
