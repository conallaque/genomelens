# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Newborn screening for phenylketonuria (PKU): no screening (clinical identification), today's MS/MS phenylalanine screen, and genome
sequencing as a third arm, per 100,000 US births, on Chen 2021's US inputs (P2.3, 2026-12-01).

Status: used by tools only; not on the production path (`validation/production_reachability.json`).

Layer: L2 economics, program level, beside the other newborn models, with their
rules: provenance labels, flags with the paper in small type, estimates instead of refusals.

THE STRUCTURE. Chen et al. (Children 2021, US, Markov, 3%) print their screening, cost and utility inputs (Tables 1-3) but keep the
natural-history transitions in a supplement not read, so each route here ends in a long-run state with ESTIMATED shares: no or few
deficits, mild impairment, moderate or severe impairment. Early diet after screening leaves most children unimpaired (Chen's diet effect
0.99, with adherence falling after childhood); a clinical diagnosis in the first year leaves 64% severely impaired (Geelhoed 2005's
assumption, via Grosse 2015; Grosse argues late-treated children often reach low-normal IQ, a scenario). PKU carries no excess mortality
(Chen). Per case:
    QALY = SUM_s share_s [u_s,child L(18) + u_s,adult (L - L(18))]       (u = 1 for no deficits)
    cost = diet and laboratory monitoring by age for a treated child (both arms; from diagnosis) + share_severe x the lifetime direct medical
           cost of severe intellectual disability (CDC 2004 via the engine's pediatric registry)
Timing (ESTIMATED conventions, E-348 item 3): a clinical diagnosis, and so the late diet, starts at 0.75 years; the lifetime direct medical
cost of severe intellectual disability is a lump sum discounted to age 2. Health-care sector: Chen's tutoring, special education and
caregiver time are left out (societal).
"""
from __future__ import annotations

from functools import cache
from typing import Any

from core import provenance_labels as pl
from econ.parameters import currency as _currency
from econ.parameters import params as _params
from econ.program import newborn_iem as _iem
from econ.program import newborn_mcad as _mcad

LABEL = _mcad.LABEL
N = 100_000
THRESHOLDS = _mcad.THRESHOLDS
ARMS = ("A0", "A1", "A2", "A3")
ARM_NAMES = {"A0": "A0: clinical identification", "A1": "A1: MS/MS phenylalanine screen (today's US screening)", "A2": "A2: genome sequencing in place of the screen",
             "A3": "A3: the MS/MS screen plus genome sequencing"}
STATES = ("none", "mild", "severe")
CHEN = "Chen HF et al. Children (Basel) 2021;8(5):381, {}, PMID 34065950 (PMC8151371)"
GROSSE = "Grosse SD 2015, as summarized in the GenomeLens PKU sources extract, {}, PMID 26702401"
CDC = "CDC. MMWR 2004;53(3):57-59 (economic costs of mental retardation), {}, PMID 14749614"
ROSE = "Rose AM et al. 2019, {}, PMID 31660292"
COPE = _mcad.COPE
PAPERS = ("Chen HF, Rose AM, Waisbren S, Ahmad A, Prosser LA. Newborn screening and treatment of phenylketonuria: projected health outcomes and cost-effectiveness. "
          "Children (Basel) 2021;8(5):381. doi:10.3390/children8050381. PMID 34065950.",
          "Centers for Disease Control and Prevention. Economic costs associated with mental retardation, cerebral palsy, hearing loss, and vision impairment: United "
          "States, 2003. MMWR 2004;53(3):57-59. PMID 14749614.", _mcad.PAPERS[3])
Input = _mcad.Input
CHEN_PRINTED = {"icer_societal": 6_408.0, "icer_health_sector": 15_339.0, "price_year": 2017}


def _u17(x: float) -> float:
    return _currency.usd(x, 2017)


@cache
def inputs() -> tuple[Input, ...]:
    P, D, C, E = pl.PUBLISHED, pl.DERIVED_FROM_PUBLISHED, pl.CALCULATED_FROM_PUBLISHED, pl.ESTIMATED
    from econ.research import pediatric_models as _pm
    restated = "restated from 2017 by CPI-U medical care (the paper used the GDP deflator)"
    return (
        Input("births", "Births every count is per", N, "births", E, "", "a convention: the model is linear in it", "Frame"),
        Input("wtp", "Willingness to pay per QALY", _params.value("wtp_per_qaly"), "USD per QALY, 2026", D, "registry `wtp_per_qaly`, decision D-038", "", "Frame"),
        Input("discount_rate", "Discount rate", _params.value("discount_rate"), "per year", D, "registry `discount_rate`; Chen discounts at 3%", "", "Frame"),
        Input("incidence", "PKU at birth, US", 0.0002064 * 0.4782609 * 0.5454545, "per birth", C, CHEN.format("Table 1 (positive screen x confirmation x PKU)"),
              "5.4 per 100,000; Chen's introduction gives 5.3 to 7.4", "Incidence"),
        Input("screen_positive", "MS/MS screen positives", 0.0002064, "per birth", P, CHEN.format("Table 1"),
              "the positives that are not PKU (mild hyperphenylalaninemia and false positives) are confirmed and monitored", "Tests"),
        Input("shares_screen", "Long-run state after screening and early diet: none, mild, moderate/severe", (0.90, 0.10, 0.0), "shares", E,
              CHEN.format("Table 1 (diet effect 0.99; adherence 0.88 at 0-3 falling to 0.375 in adults)"),
              "AN ESTIMATE: the transitions are in an unread supplement; a tenth with mild impairment stands for falling adherence", "Outcomes"),
        Input("shares_late", "Long-run state after a clinical diagnosis in the first year: none, mild, moderate/severe", (0.0, 0.36, 0.64), "shares", E,
              GROSSE.format("Table (Geelhoed 2005's assumption, 64% severe without screening)"),
              "AN ESTIMATE from a published modeling assumption; untreated PKU leaves about 95% with severe-to-profound disability, and late-treated children often reach "
              "low-normal IQ (Grosse)", "Outcomes", (((0.0, 0.70, 0.30), "Grosse's critique: late-treated children often reach mild impairment"),)),
        Input("shares_genome", "Long-run state after a genome result (diet from about day 45): none, mild, moderate/severe", (0.75, 0.25, 0.0), "shares", E,
              COPE.format("Table 2 (median 38 days to a positive result)"), "AN ESTIMATE: diet a month later than after MS/MS costs some children IQ points", "Outcomes"),
        Input("utility", "Utility by state, child (0-17) and adult: mild; moderate/severe", ((0.639, 0.808), (0.564, 0.679)), "QALY weight", P,
              CHEN.format("Table 3, citing Simon 2019 (US community time trade-off)"), "", "Outcomes"),
        Input("genome_sensitivity", "Genome sequencing sensitivity for PKU (PAH)", 0.95, "share", E, COPE.format("p. 8, citing Adhikari 2020"),
              "AN ESTIMATE: PAH is sequence-level; variant classification limits it", "Tests"),
        Input("genome_fp", "Genome sequencing false positives for PKU", 5 / 1_979 / 178, "per birth", C, COPE.format("Table 4"),
              "Early Check's allelic false-positive rate spread evenly over its 178 gene-condition pairs", "Tests"),
        Input("c_test", "MS/MS screen per newborn", _u17(4.87), "USD 2026 per birth", D, CHEN.format("Table 2"), restated, "Costs", ((_u17(1.31), "Chen's low end"),)),
        Input("c_confirm", "Confirmatory testing per screen positive", _u17(114.48), "USD 2026", D, CHEN.format("Table 2 (Michigan)"), restated, "Costs"),
        Input("c_diet_year", "Diet (low-protein food and medical formula) a year, child and adult", (_u17(2_696.0), _u17(5_100.0)), "USD 2026 a year", D,
              CHEN.format("Table 2, citing Rose 2019"), restated + "; the age bands are read as child and adult", "Costs"),
        Input("c_labs_year", "Laboratory monitoring a year: age 0-1, 2-17, 18+", (_u17(3_870.0), _u17(1_290.0), _u17(595.0)), "USD 2026 a year", D, CHEN.format("Table 2"),
              restated, "Costs"),
        Input("c_severe_life", "Lifetime direct medical cost of severe intellectual disability", round(139_700.0 * _pm.cost_factor(2003), 2), "USD 2026", C,
              CDC.format("table (direct medical share of $1,014,000 per person, 2003)"),
              "the direct medical part of the CDC per-person cost (the engine's registry uses direct medical and nonmedical, $243,600)", "Costs"),
    )


def val(key: str) -> Any:
    return next(i for i in inputs() if i.key == key).value


def case(route: str, p: dict | None = None, rate: float | None = None) -> dict[str, float]:
    """One PKU case by route: 'screen', 'late' (clinical diagnosis) or 'genome'."""
    p = p or {}
    g = lambda k: p.get(k, val(k))  # noqa: E731
    r = _params.value("discount_rate") if rate is None else rate
    sh = dict(zip(STATES, g({"screen": "shares_screen", "late": "shares_late", "genome": "shares_genome"}[route]), strict=True))
    L, L18, L2 = _iem.life_expectancy(r), _mcad.capped_years(r, 18.0), _mcad.capped_years(r, 2.0)
    (um_c, um_a), (us_c, us_a) = g("utility")
    q = sh["none"] * L + sh["mild"] * (um_c * L18 + um_a * (L - L18)) + sh["severe"] * (us_c * L18 + us_a * (L - L18))
    dc, da = g("c_diet_year")
    l01, l217, l18 = g("c_labs_year")
    start = _mcad.capped_years(r, 0.75) if route == "late" else 0.0     # a clinical diagnosis at about 9 months starts the diet then
    treat = dc * (L18 - start) + da * (L - L18) + l01 * max(L2 - start, 0.0) + l217 * (L18 - L2) + l18 * (L - L18)
    return {"qalys": q, "cost": treat + sh["severe"] * g("c_severe_life") * (1 + r) ** -2, "severe": sh["severe"]}


def arm(name: str, p: dict | None = None) -> dict[str, Any]:
    p = p or {}
    g = lambda k: p.get(k, val(k))  # noqa: E731
    n = N * g("incidence")
    s_g = g("genome_sensitivity")
    parts = {"A0": (), "A1": ((1.0, "screen"),), "A2": ((s_g, "genome"),), "A3": ((1.0, "screen"),)}[name]
    found = sum(f for f, _ in parts)
    out = {r: case(r, p) for r in ("screen", "late", "genome")}
    q = n * sum(f * out[r]["qalys"] for f, r in (*parts, (1 - found, "late")))
    c = n * sum(f * out[r]["cost"] for f, r in (*parts, (1 - found, "late")))
    severe = n * sum(f * out[r]["severe"] for f, r in (*parts, (1 - found, "late")))
    screen = name in ("A1", "A3")
    pos = N * g("screen_positive") if screen else 0.0
    fp_g = (N - n) * g("genome_fp") if name in ("A2", "A3") else 0.0
    c += (N * g("c_test") if screen else 0.0) + (pos + fp_g) * g("c_confirm") + (0.0 if screen else n * found * g("c_confirm"))
    return {"arm": name, "cases": n, "found_by_screening": n * found, "false_positives": max(pos - n, 0.0) + fp_g, "severe": severe, "qalys": q, "cost": c}


compare = _mcad.compare
thresholds = _mcad.thresholds


def chen_check() -> dict[str, Any]:
    """This model's screen-vs-clinical ICER (health-care sector, 2026 USD) beside Chen's printed $15,339 (health-care sector, 2017 USD) and $6,408
    (societal): a consistency check; the transitions behind Chen's figures are not printed in the main text."""
    c = compare(arm("A1"), arm("A0"))
    return {"icer_2026": c["icer"]["value"], "icer_2017": (c["icer"]["value"] / _currency.usd(1.0, 2017)) if c["icer"]["value"] else None, "printed": CHEN_PRINTED,
            "quadrant": c["icer"]["quadrant"], "note": "consistency only: Chen's transitions and age-specific diet costs are in an unread supplement"}


def scenario_rows() -> list[dict[str, Any]]:
    rows = []
    for i in inputs():
        for v, src in i.scenarios:
            p = {i.key: v}
            rows.append({"key": i.key, "label": i.label, "value": v, "source": src, "a1_vs_a0": compare(arm("A1", p), arm("A0", p)),
                         "a2_vs_a1": compare(arm("A2", p), arm("A1", p))})
    return rows


@cache
def run() -> dict[str, Any]:
    arms = {a: arm(a) for a in ARMS}
    return {"label": LABEL, "n": N, "wtp": val("wtp"), "discount_rate": val("discount_rate"), "thresholds": THRESHOLDS, "arms": arms,
            "cases": {r: case(r) for r in ("screen", "late", "genome")},
            "comparisons": {"A1_vs_A0": compare(arms["A1"], arms["A0"]), "A2_vs_A0": compare(arms["A2"], arms["A0"]), "A2_vs_A1": compare(arms["A2"], arms["A1"]),
                            "A3_vs_A1": compare(arms["A3"], arms["A1"])},
            "scenarios": scenario_rows(), "chen": chen_check(), "inputs": inputs(),
            "not_counted": "tutoring, special education and caregiver time (societal), sapropterin, and mild hyperphenylalaninemia's monitoring beyond confirmation"}


__all__ = [
    "ARMS",
    "ARM_NAMES",
    "CHEN_PRINTED",
    "LABEL",
    "PAPERS",
    "STATES",
    "THRESHOLDS",
    "N",
    "arm",
    "case",
    "chen_check",
    "compare",
    "inputs",
    "run",
    "scenario_rows",
    "thresholds",
    "val",
]
