# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The Tier 1 panel's budget impact for a health plan, built bottom-up from published figures that a plan can replace.

Layer: L2 economics, program level (A12, route 07; the payer scan and review L4-06). What it costs a plan's budget, year by year for
five years and undiscounted, to offer population genomic screening for Lynch syndrome, hereditary breast and ovarian cancer (HBOC)
and familial hypercholesterolemia (FH) to its members aged 20 to 43, and to manage the carriers found. It is a BUDGET analysis:
affordability, not cost-effectiveness. It never reads a discounted or lifetime figure (the source's ICER, QALYs or threshold), and
it is not `population.budget_impact` (one cohort, no entry or exit) or `markov.budget_impact` (generic, unsourced inputs; L4-04).
Nothing here is product pricing advice: a test price is an input and a result of the arithmetic, never a recommendation.

THE MODEL. A steady plan of N members whose age mix is the national under-65 mix (a plan supplies its own counts). By single year
of age, so that every average is a ratio of sums:
  1. members leave each year (churn) and are replaced by untested entrants of the same age; survivors age one year;
  2. each year the plan tests members up to a CUMULATIVE COVERAGE TARGET (default: ICER's convention for a potential budget
     impact, 20% of eligible members a year to 100% at five years, which is the maximum, not a forecast). Tests in a year are the
     target less the tested members who stayed, so churn forces re-testing of entrants, which is its real budget effect;
  3. the assay is paid for every test; the follow-up (confirmation testing and counseling, USD 250) is paid per NEWLY identified
     proband, one who did not already know (prior knowledge: HBOC women 17%, Lynch 13%, FH 5%; Table 3's 9% recomputes from them);
  4. each newly identified proband triggers cascade tests of relatives (relatives x 70% informed x 20% tested; half carry it);
  5. managed carriers cost the plan the INCREMENT over the average-risk schedule a member would get anyway: HBOC women, annual MRI
     and mammography (the biennial average-risk mammogram from 40 subtracted) and risk-reducing surgery at the published cumulative
     uptake by age; Lynch, colonoscopy surveillance (the average-risk screen from 45 subtracted); FH, statins. A carrier who
     already knew costs nothing extra;
  6. offsets are zero unless a plan sets them, and the page says why: cancer prevention saves nothing inside five years, and the
     article prints 15 fewer cardiovascular events per 100,000 over a lifetime and no cost per event.

EVERY INPUT is named, tiered (published, derived or assumption), sourced, and replaceable (`run(overrides)`); unknown keys and
out-of-range values are refused. The article's dollars are USD 2020, restated to the registry's price year by the medical-care
index alone (D-038); a value a plan supplies is taken as already in current dollars. Each source figure has ONE copy, in
`econ/program/tier1_panel.py`, which this module reads.

OUT OF SCOPE, and said on the page: pharmacogenomics (a pre-emptive panel against reactive testing is the review's later variant),
Medicare ages (65 and over), and any product price.
"""
from __future__ import annotations

import csv
import io
import itertools
import json
from collections.abc import Mapping
from dataclasses import dataclass
from functools import cache
from pathlib import Path
from typing import Any

from core import format as fmt
from econ.parameters import params as ep
from econ.partner import partner_summary as ps
from econ.program import tier1_panel as tp

ROOT = Path(__file__).resolve().parents[2]
POPULATION_FILE = ROOT / "data" / "econ" / "population" / "us_resident_population_by_age_2025.json"
LABEL = tp.LABEL                                     # the project's wording, one copy (2026-10-20)
NOT_PRICING_ADVICE = "NOT PRODUCT PRICING ADVICE"
YEARS = 5
PUBLISHED, DERIVED, ASSUMPTION = "published", "derived", "assumption"
USD, SHARE, YEARS_U, AGE, MEMBERS, MULT, COUNT, FLAG = "USD", "share", "years", "age", "members", "multiplier", "count", "flag"
MONEY = (USD,)

PLAN, TEST, CARRIERS, CASCADE, MANAGE, OFFSETS = (
    "The plan and its uptake", "The test", "Who carries a variant", "Cascade testing", "Managing the carriers found",
    "Offsets")
SECTIONS = (PLAN, TEST, CARRIERS, CASCADE, MANAGE, OFFSETS)

#: the unit costs of a published risk-reducing intervention, by the key the article's table keeps them under
_UNIT_COSTS = (("cost_mri", "in.cost_mri"), ("cost_mammography", "in.cost_mammography"), ("cost_rrm", "in.cost_mastectomy"),
               ("cost_rrso", "in.cost_rrso"), ("cost_colonoscopy", "in.cost_colonoscopy"), ("cost_statin", "in.cost_statin"))
_ASSUMED_SOURCE = "an assumption of this analysis: the article prints no figure"


@dataclass(frozen=True)
class Input:
    """One input of the budget analysis. `value` is what the model uses (price-year dollars for money); `usd2020` is the article's
    printed figure for a published dollar amount; `low` and `high` are the source's plausible range, where it prints one."""
    key: str
    section: str
    label: str
    value: Any
    unit: str
    tier: str
    source: str
    where: str = ""
    note: str = ""
    low: float | None = None
    high: float | None = None
    usd2020: float | None = None
    bounds: tuple[float, float | None] = (0.0, None)      # what a replacement may be; None is no upper bound


def _printed(key: str, section: str, label: str, *, bounds=(0.0, None), note: str = "", unit: str | None = None,
             tier: str = PUBLISHED) -> Input:
    """An input whose default is a figure of the article, read from `tier1_panel` and restated if it is money."""
    f, v = tp.printed(key), tp.printed_value(key)
    money = f.unit in tp.MONEY_UNITS
    k = tp.factor() if money else 1.0
    return Input(key=_short(key), section=section, label=label, value=v * k, unit=unit or (USD if money else SHARE),
                 tier=tier, source=tp.SOURCE_SHORT, where=f.where, note=note,
                 low=None if f.low is None else f.low * k, high=None if f.high is None else f.high * k,
                 usd2020=v if money else None, bounds=bounds)


def _short(key: str) -> str:
    return {"in.assay": "assay_price", "in.followup": "followup_cost", "in.prevalence_hboc": "prevalence_hboc",
            "in.prevalence_ls": "prevalence_ls", "in.prevalence_fh": "prevalence_fh", "in.prior_hboc": "prior_hboc_women",
            "in.prior_ls": "prior_ls", "in.prior_fh": "prior_fh", "in.inform": "p_inform",
            "in.relatives_tested": "p_relative_tested", "in.relatives_carriers": "p_relative_carrier",
            "in.uptake_colonoscopy": "ls_colonoscopy_uptake", "in.uptake_statin": "fh_statin_uptake_with_result",
            **{src: dst for dst, src in _UNIT_COSTS}}[key]


def _assumed(key, section, label, value, unit, note, *, bounds=(0.0, None), where="") -> Input:
    return Input(key, section, label, value, unit, ASSUMPTION, _ASSUMED_SOURCE, where, note, bounds=bounds)


def _plan_inputs() -> list[Input]:
    cov = tuple(round(0.2 * (i + 1), 10) for i in range(YEARS))
    return [
        Input("uptake_coverage_by_year", PLAN, "Members tested by the end of each year, as a share of the eligible members", cov,
              SHARE, PUBLISHED, "ICER Reference Case, potential budget impact analysis (as read by the 2026-11-18 review)",
              "a convention for the MAXIMUM impact: an equal 20% of patients a year, 100% at five years",
              "A planning convention, not a forecast: a plan sets its own. Lower uptake is in the scenario table.",
              bounds=(0.0, 1.0)),
        _assumed("churn_per_year", PLAN, "Members who leave the plan each year (replaced by untested entrants of the same age)",
                 0.15, SHARE, "No published figure was used; a plan knows its own turnover. Tested members who leave stop costing "
                 "the plan, and their replacements must be tested again to hold the coverage target.", bounds=(0.0, 0.95)),
        _assumed("plan_members", PLAN, "Plan members, all ages under 65", 1_000_000, MEMBERS,
                 "A scale: every per-member figure is the same at any size.", bounds=(1.0, None)),
        Input("age_from", PLAN, "Youngest member offered the test", 20, AGE, PUBLISHED, tp.SOURCE_SHORT,
              "Methods, 'Decision Model Structure' (cohorts from age 20 to 60)", bounds=(20.0, 60.0)),
        Input("age_to", PLAN, "Oldest member offered the test", 43, AGE, PUBLISHED, tp.SOURCE_SHORT,
              "Results, 'Age at Time of Screening': cost-effective at USD 100,000 per QALY up to about age 43",
              "Ages 65 and over are Medicare, out of a commercial plan's budget. Beyond 43 is beyond the source's cost-effective "
              "range; the plan decides.", bounds=(20.0, 60.0)),
    ]


def _test_inputs() -> list[Input]:
    zero = "The article assumed none (its variants of uncertain significance are not returned, and confirmatory testing removes "\
           "false positives); a plan that returns them sets a cost."
    return [
        _printed("in.assay", TEST, "Assay price, per person tested"),
        _printed("in.followup", TEST, "Follow-up per newly identified proband (confirmation testing and genetic counseling)",
                 note="Charged per newly identified proband, not per person tested (Methods, 'Cost and Quality-of-Life Parameters')."),
        _assumed("analytic_sensitivity", TEST, "Share of carriers the assay finds", 1.0, SHARE,
                 "The article includes test sensitivity and prints none in its text or tables.", bounds=(0.0, 1.0)),
        _assumed("vus_rate", TEST, "Tested members with a variant of uncertain significance", 0.0, SHARE, zero, bounds=(0.0, 1.0)),
        _assumed("vus_workup_cost", TEST, "Work-up of one such member", 0.0, USD, zero),
        _assumed("false_positive_rate", TEST, "Tested members with a false positive", 0.0, SHARE, zero, bounds=(0.0, 1.0)),
        _assumed("false_positive_workup_cost", TEST, "Work-up of one false positive", 0.0, USD, zero),
        _assumed("program_cost_first_year", TEST, "Program set-up cost in year 1 (outreach, systems), one-off", 0.0, USD,
                 "Not in the article's costs; a plan adds its own."),
        _assumed("program_cost_per_test", TEST, "Program cost per member tested (ordering, results, scheduling)", 0.0, USD,
                 "Not in the article's costs; a plan adds its own."),
    ]


def _carrier_inputs() -> list[Input]:
    return [
        _printed("in.prevalence_hboc", CARRIERS, "Variant prevalence: HBOC", bounds=(0.0, 1.0)),
        _printed("in.prevalence_ls", CARRIERS, "Variant prevalence: Lynch syndrome", bounds=(0.0, 1.0)),
        _printed("in.prevalence_fh", CARRIERS, "Variant prevalence: FH", bounds=(0.0, 1.0)),
        Input("prevalence_scale", CARRIERS, "Multiplier on all three prevalences", 1.0, MULT, DERIVED, tp.SOURCE_SHORT,
              "Table 3, columns 'Total Variant Proportion' (1.1%, 1.5%, 2.0%)",
              "The article's scenarios scale the three together: 1.1/1.5 and 2.0/1.5.", bounds=(0.0, 5.0)),
        _printed("in.prior_hboc", CARRIERS, "Prior knowledge of the variant: HBOC, among the women carriers",
                 bounds=(0.0, 1.0), note="Applies to women: every HBOC cost below falls on women."),
        _printed("in.prior_ls", CARRIERS, "Prior knowledge of the variant: Lynch syndrome", bounds=(0.0, 1.0)),
        _printed("in.prior_fh", CARRIERS, "Prior knowledge of the variant: FH (a prior diagnosis)", bounds=(0.0, 1.0)),
    ]


def _cascade_inputs() -> list[Input]:
    return [
        _assumed("relatives_per_proband", CASCADE, "Living first-degree relatives of a proband", 4.0, COUNT,
                 "The article draws the count from a household survey by the proband's age, described in its supplementary material, "
                 "which was not read here; four is a round figure, and cascade testing is small beside the assay.", bounds=(0.0, 20.0)),
        _printed("in.inform", CASCADE, "Probands who inform their relatives", bounds=(0.0, 1.0)),
        _printed("in.relatives_tested", CASCADE, "Informed relatives who are tested", bounds=(0.0, 1.0)),
        _printed("in.relatives_carriers", CASCADE, "Relatives tested who carry the variant", bounds=(0.0, 1.0),
                 note="An assumption in the source's own table.", tier=ASSUMPTION),
        _assumed("relatives_in_plan_share", CASCADE, "Tested relatives the plan covers", 1.0, SHARE,
                 "The article counts every cascade test. A plan pays only for its own members, and many parents of members aged "
                 "20 to 43 are 65 or older and on Medicare. Cascade testing is small either way.", bounds=(0.0, 1.0)),
    ]


def _manage_inputs() -> list[Input]:
    out = [_printed(src, MANAGE, label, note=note) for src, label, note in (
        ("in.cost_mri", "Breast MRI, cost", ""), ("in.cost_mammography", "Mammography, cost", ""),
        ("in.cost_mastectomy", "Risk-reducing mastectomy, cost", ""), ("in.cost_rrso", "Risk-reducing salpingo-oophorectomy, cost", ""),
        ("in.cost_colonoscopy", "Colonoscopy surveillance for Lynch syndrome, cost a year", ""),
        ("in.cost_statin", "Statin therapy, cost a year", ""))]
    out += [
        Input("adherence_multiplier", MANAGE, "Multiplier on the uptake of every recommended intervention", 1.0, MULT, PUBLISHED,
              tp.SOURCE_SHORT, "Table 3, column 'Follow-Up Multiplier' (1; its scenarios use 0.5 and 1.2)", bounds=(0.0, 3.0)),
        _printed("in.uptake_colonoscopy", MANAGE, "Lynch carriers who take up colonoscopy surveillance", bounds=(0.0, 1.0)),
        _assumed("hboc_surveillance_adherence", MANAGE, "HBOC women carriers who keep up annual MRI and mammography", 0.80, SHARE,
                 "The article prints no adherence for them; set equal to the Lynch colonoscopy figure above.", bounds=(0.0, 1.0)),
        _assumed("mri_start_age", MANAGE, "Age annual MRI starts for an HBOC woman", 25, AGE,
                 "The usual guideline practice, not verified here (the article prints no schedule).", bounds=(0.0, 100.0)),
        _assumed("mammography_start_age", MANAGE, "Age annual mammography starts for an HBOC woman", 30, AGE,
                 "The usual guideline practice, not verified here (the article prints no schedule).", bounds=(0.0, 100.0)),
        Input("fh_statin_increment", MANAGE, "FH carriers newly on a statin because of the result", 0.30, SHARE, DERIVED,
              tp.SOURCE_SHORT, "Methods, 'Efficacy and Uptake of Interventions' ('a 30% increase in uptake'); Table 1 prints 60% with a result",
              "A reading of the text: 60% with the result, 30 points over usual care.", bounds=(0.0, 1.0)),
        Input("avg_mammography_start_age", MANAGE, "Average-risk mammography starts at age", 40, AGE, PUBLISHED,
              "USPSTF breast cancer screening recommendation, JAMA 2024;331:1918 (PMID 38687503)",
              "biennial screening mammography for women aged 40 to 74", bounds=(0.0, 100.0)),
        Input("avg_mammography_interval_years", MANAGE, "Average-risk mammography interval, years", 2.0, YEARS_U, PUBLISHED,
              "USPSTF breast cancer screening recommendation, JAMA 2024;331:1918 (PMID 38687503)", "biennial", bounds=(1.0, 20.0)),
        Input("avg_colonoscopy_start_age", MANAGE, "Average-risk colorectal screening starts at age", 45, AGE, PUBLISHED,
              "USPSTF colorectal cancer screening recommendation, JAMA 2021;325:1965 (PMID 34003218)",
              "screening in adults aged 45 to 49 (B) and 50 to 75 (A)", bounds=(0.0, 100.0)),
        _assumed("avg_colonoscopy_interval_years", MANAGE, "Average-risk colonoscopy interval, years", 10.0, YEARS_U,
                 "The usual interval for colonoscopy-based screening; the abstract of the recommendation does not state it.",
                 bounds=(1.0, 30.0)),
    ]
    for kind, label in (("rrm", "mastectomy"), ("rrso", "salpingo-oophorectomy")):
        for age in (30, 40, 50, 60):
            f = tp.printed(f"in.uptake_{kind}.{age}")
            out.append(Input(f"{kind}_cumulative_{age}", MANAGE, f"Cumulative risk-reducing {label} by age {age}", tp.printed_value(f"in.uptake_{kind}.{age}"),
                             SHARE, PUBLISHED, tp.SOURCE_SHORT, f.where, low=f.low, high=f.high, bounds=(0.0, 1.0)))
    out += [
        _assumed("surgery_catch_up", MANAGE, "A woman found at an age already past the curve has the surgeries the curve would "
                 "have given her by then, at once (1 yes, 0 no)", 0.0, FLAG,
                 "Off: a woman found at 35 follows the published curve from 35. On, she is brought up to the curve in her first year.",
                 bounds=(0.0, 1.0)),
    ]
    return out


def _offset_inputs() -> list[Input]:
    return [_assumed("offset_per_carrier_year", OFFSETS, "Cost the plan avoids a year for each carrier managed", 0.0, USD,
                     "Zero inside five years. Cancer prevention saves nothing that soon, and the article prints 15 fewer "
                     "cardiovascular events per 100,000 over a lifetime and no cost per event. The break-even is printed beside it.")]


def defaults() -> tuple[Input, ...]:
    """Every input of the analysis with its default, tier and source, in the order the page prints them."""
    return tuple(_plan_inputs() + _test_inputs() + _carrier_inputs() + _cascade_inputs() + _manage_inputs() + _offset_inputs())


@cache
def _defaults_by_key() -> dict[str, Input]:
    d = {i.key: i for i in defaults()}
    if len(d) != len(defaults()):
        raise ValueError("duplicate input keys")
    return d


# ── the plan's own values ─────────────────────────────────────────────────────────────────────────────────────────────
class BudgetInputError(ValueError):
    """An input the analysis refuses: an unknown key, a value out of range, or a plan's counts that do not cover its band."""


def resolve(overrides: Mapping[str, Any] | None = None) -> dict[str, Any]:
    """The values to run with: the defaults, replaced by the plan's. Refuses an unknown key or a value out of range, and never
    guesses. Money a plan supplies is in current (price-year) dollars."""
    table, values = _defaults_by_key(), {k: i.value for k, i in _defaults_by_key().items()}
    extra = {"members_by_age"}
    for key, v in (overrides or {}).items():
        if key in extra:
            values[key] = _members_by_age(v)
            continue
        if key not in table:
            raise BudgetInputError(f"unknown input {key!r}; the inputs are {sorted(table)}")
        spec = table[key]
        if key == "uptake_coverage_by_year":
            v = tuple(float(x) for x in v)
            if len(v) != YEARS or any(not 0.0 <= x <= 1.0 for x in v) or any(b < a for a, b in itertools.pairwise(v)):
                raise BudgetInputError(f"{key} needs {YEARS} shares between 0 and 1 that do not fall, got {v!r}")
        else:
            try:
                v = float(v)
            except (TypeError, ValueError):
                raise BudgetInputError(f"{key} must be a number, got {v!r}") from None
            lo, hi = spec.bounds
            if not (v == v) or v < lo or (hi is not None and v > hi) or v in (float("inf"), float("-inf")):
                raise BudgetInputError(f"{key} must be between {lo} and {hi if hi is not None else 'no limit'}, got {v!r}")
        values[key] = v
    if values["age_from"] > values["age_to"]:
        raise BudgetInputError(f"age_from {values['age_from']} is above age_to {values['age_to']}")
    for kind in ("rrm", "rrso"):
        c = [values[f"{kind}_cumulative_{a}"] for a in (30, 40, 50, 60)]
        if any(y < x for x, y in itertools.pairwise(c)):
            raise BudgetInputError(f"{kind}_cumulative_30..60 is a cumulative uptake and cannot fall with age, got {c}")
    return values


def _members_by_age(v: Any) -> dict[int, float]:
    try:
        out = {int(a): float(n) for a, n in dict(v).items()}
    except (TypeError, ValueError):
        raise BudgetInputError("members_by_age must map an age to a number of members") from None
    if any(n < 0 for n in out.values()):
        raise BudgetInputError("members_by_age has a negative count")
    return out


@cache
def population() -> dict[str, Any]:
    """The pinned national resident population by single year of age, ages 0 to 64, with its provenance."""
    data = json.loads(POPULATION_FILE.read_text(encoding="utf-8"))
    prov = json.loads(POPULATION_FILE.with_suffix(".provenance.json").read_text(encoding="utf-8"))
    return {"by_age": {int(a): v for a, v in data["by_age"].items()}, "provenance": prov}


# ── the model ─────────────────────────────────────────────────────────────────────────────────────────────────────────
CONDITIONS = ("hboc", "ls", "fh")
COST_LINES = (("assay", "Assay, members tested"), ("followup", "Follow-up of newly identified probands"),
              ("cascade_assay", "Assay, relatives tested (cascade)"), ("cascade_followup", "Follow-up of relatives found"),
              ("workup", "Work-up of uncertain and false results"), ("program", "Program costs"),
              ("hboc_surveillance", "HBOC women: MRI and mammography, over the average-risk schedule"),
              ("hboc_surgery", "HBOC women: risk-reducing surgery"),
              ("ls_colonoscopy", "Lynch syndrome: colonoscopy surveillance, over the average-risk schedule"),
              ("fh_statin", "FH: statin therapy, over usual care"))


def _members(P: Mapping[str, Any]) -> tuple[dict[int, float], dict[int, float]]:
    """(eligible members by age, female share by age). The plan's own counts by single year of age, or the national under-65 mix
    scaled to its size; every average downstream is a ratio of these sums."""
    pop = population()["by_age"]
    ages = range(int(P["age_from"]), int(P["age_to"]) + 1)
    own = P.get("members_by_age")
    if own is not None:
        missing = [a for a in ages if a not in own]
        if missing:
            raise BudgetInputError(f"members_by_age has no count for ages {missing}")
        elig = {a: float(own[a]) for a in ages}
    else:
        total = sum(v["total"] for v in pop.values())
        elig = {a: float(P["plan_members"]) * pop[a]["total"] / total for a in ages}
    female = {a: pop[min(a, 64)]["female"] / pop[min(a, 64)]["total"] for a in range(0, 130)}
    return elig, female


def _cumulative(P: Mapping[str, Any], kind: str, age: float) -> float:
    """The published cumulative uptake of a risk-reducing surgery by age, straight lines between the printed ages 30, 40, 50 and 60
    and from nothing at 20; flat after 60."""
    xs = [20, 30, 40, 50, 60]
    ys = [0.0] + [float(P[f"{kind}_cumulative_{a}"]) for a in xs[1:]]
    if age <= xs[0]:
        return 0.0
    if age >= xs[-1]:
        return ys[-1]
    for (x0, y0), (x1, y1) in itertools.pairwise(zip(xs, ys, strict=True)):
        if x0 <= age <= x1:
            return y0 + (y1 - y0) * (age - x0) / (x1 - x0)
    return ys[-1]


def per_carrier(P: Mapping[str, Any], condition: str, age: int) -> dict[str, float]:
    """What one carrier being managed costs the plan in a year at `age`, by cost line: the INCREMENT over the average-risk schedule
    a member would get anyway (HBOC and Lynch), or over usual care (FH). HBOC is per WOMAN: every HBOC cost falls on women."""
    mult = float(P["adherence_multiplier"])
    if condition == "hboc":
        adh = min(1.0, float(P["hboc_surveillance_adherence"]) * mult)
        avg = 1.0 / float(P["avg_mammography_interval_years"]) if age >= P["avg_mammography_start_age"] else 0.0
        mam = max(0.0, (1.0 if age >= P["mammography_start_age"] else 0.0) - avg)
        mri = 1.0 if age >= P["mri_start_age"] else 0.0
        alive_breasts = 1.0 - _cumulative(P, "rrm", age)
        d_rrm = _cumulative(P, "rrm", age + 1) - _cumulative(P, "rrm", age)
        d_rrso = _cumulative(P, "rrso", age + 1) - _cumulative(P, "rrso", age)
        return {"hboc_surveillance": adh * alive_breasts * (mri * P["cost_mri"] + mam * P["cost_mammography"]),
                "hboc_surgery": mult * (d_rrm * P["cost_rrm"] + d_rrso * P["cost_rrso"])}
    if condition == "ls":
        adh = min(1.0, float(P["ls_colonoscopy_uptake"]) * mult)
        avg = 1.0 / float(P["avg_colonoscopy_interval_years"]) if age >= P["avg_colonoscopy_start_age"] else 0.0
        return {"ls_colonoscopy": max(0.0, adh - avg) * P["cost_colonoscopy"]}
    return {"fh_statin": min(1.0, float(P["fh_statin_increment"]) * mult) * P["cost_statin"]}


def _catch_up(P: Mapping[str, Any], age: int) -> float:
    """The one-off surgery cost for an HBOC woman identified at `age` when she is brought up to the published curve at once."""
    mult = float(P["adherence_multiplier"])
    return float(mult * (_cumulative(P, "rrm", age) * P["cost_rrm"] + _cumulative(P, "rrso", age) * P["cost_rrso"]))


def _identified(P: Mapping[str, Any], female: float) -> dict[str, float]:
    """Per member tested: the carriers newly identified by condition (those who did not already know, found at the assay's
    sensitivity), and the HBOC women among them, who are the ones managed."""
    sens = float(P["analytic_sensitivity"])
    h = float(P["prevalence_hboc"]) * float(P["prevalence_scale"]) * sens
    l_ = float(P["prevalence_ls"]) * float(P["prevalence_scale"]) * sens
    f_ = float(P["prevalence_fh"]) * float(P["prevalence_scale"]) * sens
    prior_h = float(P["prior_hboc_women"])
    return {"hboc": h * (1.0 - prior_h * female), "hboc_women": h * female * (1.0 - prior_h),
            "ls": l_ * (1.0 - float(P["prior_ls"])), "fh": f_ * (1.0 - float(P["prior_fh"])),
            "known": h * female * prior_h + l_ * float(P["prior_ls"]) + f_ * float(P["prior_fh"])}


def _age_stock(stock: Mapping[int, float], churn: float) -> dict[int, float]:
    """A year on: the members who stayed, one year older."""
    return {a + 1: n * (1.0 - churn) for a, n in stock.items()}


def _add(stock: dict[int, float], age: int, n: float) -> None:
    stock[age] = stock.get(age, 0.0) + n


def _manage(P: Mapping[str, Any], stocks: Mapping[str, Mapping[int, float]]) -> dict[str, float]:
    """The year's management cost by line, for the managed carriers (screened and cascade) of each condition."""
    out = dict.fromkeys(("hboc_surveillance", "hboc_surgery", "ls_colonoscopy", "fh_statin"), 0.0)
    for cond in CONDITIONS:
        both: dict[int, float] = {}
        for kind in ("screened", "cascade"):
            for a, n in stocks[f"{kind}_{cond}"].items():
                both[a] = both.get(a, 0.0) + n
        for a, n in both.items():
            for line, cost in per_carrier(P, cond, a).items():
                out[line] += n * cost
    return out


def _carrier_count(stocks: Mapping[str, Mapping[int, float]]) -> float:
    return sum(sum(v.values()) for k, v in stocks.items() if k != "tested")


def simulate(P: Mapping[str, Any]) -> list[dict[str, Any]]:
    """The five years, by single year of age. Returns one row per year with the counts and the cost lines, undiscounted."""
    elig, female = _members(P)
    churn, cov = float(P["churn_per_year"]), P["uptake_coverage_by_year"]
    rel = (float(P["relatives_per_proband"]) * float(P["p_inform"]) * float(P["p_relative_tested"])
           * float(P["relatives_in_plan_share"]))
    stocks: dict[str, dict[int, float]] = {k: {} for k in
                                           ["tested", *(f"{m}_{c}" for m in ("screened", "cascade") for c in CONDITIONS)]}
    rows: list[dict[str, Any]] = []
    for y in range(1, YEARS + 1):
        if y > 1:
            stocks = {k: _age_stock(v, churn) for k, v in stocks.items()}
        cost = dict.fromkeys((k for k, _ in COST_LINES), 0.0)
        n_tests = n_prob = n_known = n_ctests = n_cpos = 0.0
        for a, e in elig.items():
            new = max(0.0, float(cov[y - 1]) * e - stocks["tested"].get(a, 0.0))
            if new == 0.0:
                continue
            f, q = female[a], _identified(P, female[a])
            probands = {"hboc": new * q["hboc"], "ls": new * q["ls"], "fh": new * q["fh"]}
            cas_tests = {c: n_ * rel for c, n_ in probands.items()}
            cas_pos = {c: n_ * float(P["p_relative_carrier"]) for c, n_ in cas_tests.items()}
            _add(stocks["tested"], a, new)
            _add(stocks["screened_hboc"], a, new * q["hboc_women"])
            _add(stocks["screened_ls"], a, probands["ls"])
            _add(stocks["screened_fh"], a, probands["fh"])
            _add(stocks["cascade_hboc"], a, cas_pos["hboc"] * f)
            _add(stocks["cascade_ls"], a, cas_pos["ls"])
            _add(stocks["cascade_fh"], a, cas_pos["fh"])
            n_tests, n_prob, n_known = n_tests + new, n_prob + sum(probands.values()), n_known + new * q["known"]
            n_ctests, n_cpos = n_ctests + sum(cas_tests.values()), n_cpos + sum(cas_pos.values())
            cost["workup"] += new * (float(P["vus_rate"]) * P["vus_workup_cost"]
                                     + float(P["false_positive_rate"]) * P["false_positive_workup_cost"])
            if P["surgery_catch_up"]:
                cost["hboc_surgery"] += (new * q["hboc_women"] + cas_pos["hboc"] * f) * _catch_up(P, a)
        cost["assay"] = n_tests * P["assay_price"]
        cost["followup"] = n_prob * P["followup_cost"]
        cost["cascade_assay"] = n_ctests * P["assay_price"]
        cost["cascade_followup"] = n_cpos * P["followup_cost"]
        cost["program"] = (P["program_cost_first_year"] if y == 1 else 0.0) + n_tests * P["program_cost_per_test"]
        for line, v in _manage(P, stocks).items():
            cost[line] += v
        carriers = _carrier_count(stocks)
        offsets = float(P["offset_per_carrier_year"]) * carriers
        net = sum(cost.values()) - offsets
        tested = sum(stocks["tested"].values())
        rows.append({"year": y, "tests": n_tests, "newly_identified": n_prob, "already_known": n_known,
                     "cascade_tests": n_ctests, "cascade_carriers": n_cpos, "tested_members": tested, "managed_carriers": carriers,
                     "costs": cost, "offsets": offsets, "net": net,
                     "pmpm": net / (float(P["plan_members"]) * 12.0),
                     "per_tested_member_month": net / (tested * 12.0) if tested else None})
    cum = 0.0
    for r in rows:
        cum += r["net"]
        r["cumulative"] = cum
    return rows


# ── the results ───────────────────────────────────────────────────────────────────────────────────────────────────────
#: stamped on every result, in the vocabulary the partner records use (`econ/partner/partner_summary.py`)
SEMANTICS = {"metric_type": ps.MONEY_CONDITIONAL, "beneficiary_scope": ps.PAYER, "time_basis": ps.NOT_TIME_BASED,
             "realization_state": ps.MODELED_CONDITIONAL,
             "qualification": ("a plan's budget over five years if its program ran as the inputs say: annual, undiscounted cash "
                               "that depends on every input below, not an expected value for anyone and not a forecast")}
_NEUTRAL_LABEL = "MODEL-DERIVED BUDGET-NEUTRAL VALUE, " + NOT_PRICING_ADVICE


def neutral_text(neutral: float | None, other: float) -> str:
    """The budget-neutral test price in words. A negative price is said to be no price at all, with the figure beside it."""
    if neutral is None:
        return "Not defined: no member is tested in the five years."
    if neutral < 0:
        return (f"No non-negative test price is budget-neutral: the five-year net other than the assay is {fmt.money(other)}, "
                f"so even a free test adds net cost (the price that would offset it is {fmt.money(neutral)}).")
    return f"A test price of about {fmt.money(neutral)} makes the plan's five-year net zero, given every other input."


def run(overrides: Mapping[str, Any] | None = None) -> dict[str, Any]:
    """The plan's budget impact, five years, undiscounted: the inputs used, the year-by-year results, the totals, the
    budget-neutral test price (a different quantity from A6's cost-effectiveness threshold price) and the offset at which the five
    years break even. `overrides` replaces any default input by its key; it refuses an unknown key or an out-of-range value."""
    P = resolve(overrides)
    years = simulate(P)
    lines = {k: sum(r["costs"][k] for r in years) for k, _ in COST_LINES}
    offsets, net = sum(r["offsets"] for r in years), sum(r["net"] for r in years)
    assays = sum(r["tests"] + r["cascade_tests"] for r in years)
    carrier_years = sum(r["managed_carriers"] for r in years)
    other = net - assays * P["assay_price"]                  # the five-year net with the assay taken out
    neutral = -other / assays if assays else None
    break_even = (net + offsets) / carrier_years if carrier_years else None
    gross = sum(lines.values())
    changed = sorted(k for k, v in (overrides or {}).items() if k in _defaults_by_key() and v != _defaults_by_key()[k].value)
    return {
        "label": LABEL, "not_pricing_advice": NOT_PRICING_ADVICE, "semantics": dict(SEMANTICS), "discounted": False,
        "horizon_years": YEARS, "price_year": ep.price_year(), "values": P, "overridden": changed, "years": years,
        "lines": lines, "offsets": offsets, "net": net, "assays": assays, "carrier_years": carrier_years,
        "pmpm_average": net / (float(P["plan_members"]) * 12.0 * YEARS),
        "assay_share": (lines["assay"] + lines["cascade_assay"]) / gross if gross else None,
        "neutral_price": {"value": neutral, "text": neutral_text(neutral, other), "label": _NEUTRAL_LABEL,
                          "other_net": other, "kind": "Affordability: the price at which the plan's five-year net is zero, not "
                                                      "the price at which screening is cost-effective (that is the sheet's)"},
        "break_even_offset": {"value": break_even, "default": float(P["offset_per_carrier_year"]),
                              "text": (f"For the five-year net to be zero, the plan would have to avoid about {fmt.money(break_even)} "
                                       "a year for every carrier it manages, in every year. The default is zero." if break_even is not None
                                       else "Not defined: no carrier is managed.")},
        "population": {"source": population()["provenance"]["source_url"], "vintage": population()["provenance"]["data_year"]},
    }


def scenario_definitions() -> list[tuple[str, str, dict[str, Any]]]:
    """The scenarios beside the base case: the article's own (assay price range, prevalence 1.1% and 2.0%, the follow-up multiplier
    0.5 and 1.2, cascade uptake 0% and 35%) and the levers a plan most needs (uptake, churn, the surgery rule, relatives covered)."""
    low, high = tp.printed("in.assay").low, tp.printed("in.assay").high
    k = tp.factor()
    assert low is not None and high is not None
    return [
        ("uptake_5", "Uptake of 5% of eligible members a year", {"uptake_coverage_by_year": (0.05, 0.10, 0.15, 0.20, 0.25)}),
        ("uptake_10", "Uptake of 10% a year", {"uptake_coverage_by_year": (0.10, 0.20, 0.30, 0.40, 0.50)}),
        ("price_low", "Assay price at the article's low (USD 188 in 2020)", {"assay_price": low * k}),
        ("price_high", "Assay price at the article's high (USD 313 in 2020)", {"assay_price": high * k}),
        ("prevalence_low", "Variant prevalence 1.1% in all (the article's low)", {"prevalence_scale": 1.1 / 1.5}),
        ("prevalence_high", "Variant prevalence 2.0% in all (the article's high)", {"prevalence_scale": 2.0 / 1.5}),
        ("followup_low", "Follow-up multiplier 0.5 (the article's low)", {"adherence_multiplier": 0.5}),
        ("followup_high", "Follow-up multiplier 1.2 (the article's high)", {"adherence_multiplier": 1.2}),
        ("cascade_none", "No cascade testing (the article's scenario)", {"p_relative_tested": 0.0}),
        ("cascade_high", "Cascade uptake of 35% (the article's scenario)", {"p_relative_tested": 0.5}),
        ("relatives_half", "The plan covers half of the relatives tested", {"relatives_in_plan_share": 0.5}),
        ("churn_none", "No members leave", {"churn_per_year": 0.0}),
        ("churn_high", "30% of members leave each year", {"churn_per_year": 0.30}),
        ("surgery_catch_up", "A woman found past the curve is brought up to it at once", {"surgery_catch_up": 1.0}),
    ]


def scenarios(overrides: Mapping[str, Any] | None = None) -> list[dict[str, Any]]:
    """The base case and each scenario run on top of the plan's own inputs, with the change from the base."""
    base = run(overrides)
    out = [_scenario_row("base", "Base case: the inputs as set", base, base)]
    for key, label, change in scenario_definitions():
        merged = {**(overrides or {}), **change}
        out.append(_scenario_row(key, label, run(merged), base))
    return out


def _scenario_row(key: str, label: str, r: Mapping[str, Any], base: Mapping[str, Any]) -> dict[str, Any]:
    return {"key": key, "label": label, "net": r["net"], "change": r["net"] - base["net"],
            "pmpm_year_5": r["years"][-1]["pmpm"], "pmpm_average": r["pmpm_average"], "tests": sum(y["tests"] for y in r["years"]),
            "neutral_price": r["neutral_price"]["value"]}


# ── what the page and the CSV print: one table ───────────────────────────────────────────────────────────────────────────
def shown(value: Any, unit: str) -> str:
    """An input or a result as the page prints it."""
    if isinstance(value, tuple):
        return ", ".join(shown(v, unit) for v in value)
    if value is None:
        return "none"
    if unit == USD:
        return fmt.money(value)
    if unit == SHARE:
        return f"{float(value) * 100:.2f}".rstrip("0").rstrip(".") + "%"
    if unit == FLAG:
        return "yes" if value else "no"
    if unit == MEMBERS:
        return fmt.count(value)
    return f"{float(value):g}"


def input_rows(result: Mapping[str, Any]) -> list[dict[str, Any]]:
    """Every input, with the value this run used, its default, tier and source, in page order (the plan and its uptake first: at
    the maximum uptake, the assay times the number tested is nearly the whole budget)."""
    used, changed = result["values"], set(result["overridden"])
    rows = []
    for i in defaults():
        rows.append({"section": "inputs", "group": i.section, "key": i.key, "label": i.label, "value": used[i.key],
                     "shown": shown(used[i.key], i.unit), "default_shown": shown(i.value, i.unit), "unit": i.unit,
                     "tier": i.tier, "source": i.source, "where": i.where, "note": i.note,
                     "usd2020": "" if i.usd2020 is None else i.usd2020,
                     "range_shown": ("" if i.low is None or i.high is None else f"{shown(i.low, i.unit)} to {shown(i.high, i.unit)}"),
                     "changed": i.key in changed})
    return rows


def year_rows(result: Mapping[str, Any]) -> list[dict[str, Any]]:
    """The year-by-year table: counts, each cost line, offsets, net, PMPM and the cumulative, with a five-year total column."""
    ys = result["years"]
    spec = [("tests", "Members tested", COUNT), ("newly_identified", "Probands newly identified", COUNT),
            ("already_known", "Carriers found who already knew (no added cost)", COUNT),
            ("cascade_tests", "Relatives tested (cascade)", COUNT), ("tested_members", "Tested members in the plan", COUNT),
            ("managed_carriers", "Carriers being managed", COUNT)]
    rows = []
    for key, label, unit in spec:
        vals = [y[key] for y in ys]
        total = sum(vals) if key in ("tests", "newly_identified", "already_known", "cascade_tests") else None
        rows.append({"section": "counts", "key": key, "label": label, "unit": unit, "values": vals, "total": total})
    for key, label in COST_LINES:
        vals = [y["costs"][key] for y in ys]
        rows.append({"section": "costs", "key": key, "label": label, "unit": USD, "values": vals, "total": sum(vals)})
    rows.append({"section": "costs", "key": "offsets", "label": "Offsets: costs the plan avoids", "unit": USD,
                 "values": [-y["offsets"] for y in ys], "total": -result["offsets"]})
    rows.append({"section": "net", "key": "net", "label": "Net budget impact", "unit": USD, "values": [y["net"] for y in ys],
                 "total": result["net"]})
    rows.append({"section": "net", "key": "cumulative", "label": "Cumulative net", "unit": USD,
                 "values": [y["cumulative"] for y in ys], "total": None})
    rows.append({"section": "net", "key": "pmpm", "label": "Per member per month (PMPM)", "unit": "pmpm",
                 "values": [y["pmpm"] for y in ys], "total": result["pmpm_average"]})
    rows.append({"section": "net", "key": "per_tested_member_month", "label": "Per tested member per month", "unit": "pmpm",
                 "values": [y["per_tested_member_month"] for y in ys], "total": None})
    return rows


def shown_cell(value: float | None, unit: str) -> str:
    """A cell of the year table: counts whole, dollars whole, PMPM to the cent."""
    if value is None:
        return ""
    value = value + 0.0 if value != 0 else 0.0           # never "-0"
    if unit == "pmpm":
        return f"${value:,.2f}" if value >= 0 else f"-${abs(value):,.2f}"
    return fmt.count(value) if unit == COUNT else fmt.money(value)


def csv_text(overrides: Mapping[str, Any] | None = None) -> str:
    """Every input, every result cell and every scenario in one long-format CSV, from the same rows the page prints."""
    r = run(overrides)
    cols = ["section", "key", "label", "year", "value", "unit", "tier", "source", "where", "usd2020", "range", "note"]
    out = io.StringIO()
    w = csv.DictWriter(out, fieldnames=cols, lineterminator="\n")
    w.writeheader()
    for i in input_rows(r):
        v = i["value"]
        w.writerow({"section": "inputs", "key": i["key"], "label": i["label"], "year": "",
                    "value": "; ".join(f"{x:g}" for x in v) if isinstance(v, tuple) else v, "unit": i["unit"], "tier": i["tier"],
                    "source": i["source"], "where": i["where"], "usd2020": i["usd2020"], "range": i["range_shown"],
                    "note": i["note"]})
    for row in year_rows(r):
        for y, v in enumerate(row["values"], start=1):
            w.writerow({"section": row["section"], "key": row["key"], "label": row["label"], "year": y,
                        "value": "" if v is None else round(v, 4), "unit": row["unit"]})
        if row["total"] is not None:
            w.writerow({"section": row["section"], "key": row["key"], "label": row["label"], "year": "total",
                        "value": round(row["total"], 4), "unit": row["unit"]})
    for sc in scenarios(overrides):
        for col, unit in (("net", USD), ("change", USD), ("pmpm_year_5", "pmpm"), ("pmpm_average", "pmpm"), ("tests", COUNT)):
            w.writerow({"section": "scenarios", "key": sc["key"] + "." + col, "label": sc["label"], "year": "",
                        "value": round(sc[col], 4), "unit": unit})
    for key, v, label in (("neutral_price", r["neutral_price"]["value"], r["neutral_price"]["label"]),
                          ("break_even_offset", r["break_even_offset"]["value"], "offset per carrier-year at which the five years break even")):
        w.writerow({"section": "break_evens", "key": key, "label": label, "value": "" if v is None else round(v, 4), "unit": USD})
    return out.getvalue()


def page_text(result: Mapping[str, Any]) -> dict[str, Any]:
    """The page's prose. Every sentence that travels with the figures is written here, not in the renderer."""
    py = result["price_year"]
    return {
        "title": "What screening for Lynch syndrome, HBOC and FH adds to a health plan's budget, year by year",
        "label": LABEL, "not_pricing_advice": NOT_PRICING_ADVICE,
        "intro": ("A budget analysis for a health plan, built bottom-up: the members offered the test, how many take it, what the assay "
                  "and the follow-up cost, what managing the carriers found adds beyond the screening the plan already pays for, and "
                  "what that costs per member per month. It is the plan's affordability question, not cost-effectiveness, so every "
                  "figure is annual and undiscounted. Every input is listed with where it comes from and whether it is published, "
                  "derived or an assumption, and a plan can replace each one. Figures are in " + str(py) + " dollars; the article's "
                  "USD 2020 are restated by the medical-care price index alone, and the " + str(py) + " index is preliminary."),
        "notes": (
            ("Uptake", "The default is ICER's convention for a potential budget impact: an equal share of eligible members tested "
                       "each year to all of them at five years. That is the maximum impact, not a forecast, and at that maximum the "
                       "assay times the number tested is most of the budget. The scenario table shows lower uptake."),
            ("Offsets", "None is counted. Cancer prevention saves nothing inside five years, and the article prints 15 fewer "
                        "cardiovascular events per 100,000 screened over a lifetime and no cost per event. Counting no offset is not "
                        "counting no induced cost: every induced cost above is counted. The offset that would break the five years "
                        "even is printed."),
            ("The two test prices", "The budget-neutral test price here answers whether the plan's budget is unchanged. It is not "
                                    "the price at which screening is cost-effective, which the program sheet prints. They are "
                                    "different questions and they do not agree."),
            ("The follow-up cost", "The article charges its USD 250 follow-up per identified proband, so here it is paid per newly "
                                   "identified proband, not per member tested. A carrier who already knew costs nothing extra."),
            ("Relatives' ages", "A relative found with a variant is managed on the age schedule of the member who was tested. That is "
                                "a simplification: relatives are of every age, and the household survey behind the article's count is "
                                "not read here. The scenario table shows how much the whole cascade moves the total."),
            ("Ages", "Members aged 20 to 43 by default, the article's cost-effective range. Ages 65 and over are Medicare and out of a "
                     "commercial plan's budget. A plan that offers the test beyond 43 is beyond what the article found cost-effective."),
            ("What is not here", "Pharmacogenomic panels, Medicare members, the cost of products, and any recommendation of a price. "
                                 "The age mix is the national under-65 mix (Census Bureau, " + str(result["population"]["vintage"])
                                 + " estimates) unless the plan supplies its own member counts."),
        ),
        "source": tp.SOURCE,
    }
