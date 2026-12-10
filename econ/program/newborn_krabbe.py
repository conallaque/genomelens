# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Newborn screening for infantile Krabbe disease (IKD): no screening, today's two-tier screen (low GALC activity, then psychosine >= 10 nM
on the same spot), and genome sequencing as a third arm, per 100,000 US births, on Ream 2025's outcome projections (P2.2, 2026-11-30).

Status: used by tools only; not on the production path (`validation/production_reachability.json`).

Layer: L2 economics, program level, beside the other newborn models, with their
rules: provenance labels, flags with the paper in small type, estimates instead of refusals.

THE STRUCTURE. Ream et al. (Pediatrics 2025) project, per 3.65 million US births, 11.3 infants with IKD; screened, 9.9 receive a
transplant (HSCT) in the first weeks and 1.0 die of it within 100 days; unscreened, 1.1 receive one and 7.8 of the other 10.2 die by 2.5
years. No paper in hand prints a Krabbe cost or a lifetime outcome after early HSCT, so each case ends in one of three states with an
ESTIMATED life on the engine's survival basis (`newborn_mcad.capped_years`): transplanted survivor (Escolar's family-history series: 9 of 11
alive at a median 18 years, via Ream), HSCT death (100 days), untreated (Ream's median 1.5 years for onset in the first 6 months). Utilities
are Simon 2019's US time trade-off values (early stage for a transplanted survivor, advanced stage untreated). Per case:
    QALY = p_hsct (1 - m_hsct) u_s L_s + p_hsct m_hsct u_a L_100d + (1 - p_hsct) u_a L_u
    cost = p_hsct c_hsct + p_hsct (1 - m_hsct) c_s (L_s - L_100d) + (1 - p_hsct) c_u L_u + confirmation
A transplant only works if it is done by 4 to 6 weeks (Ream): a genome result at day 38 is too late for most, so a genome-found case is
transplanted in time with a flagged ESTIMATED share. Later-onset Krabbe (psychosine 2 to 10 nM) and its surveillance are not counted
(Ream prints no counts).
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
ARM_NAMES = {"A0": "A0: no screening", "A1": "A1: GALC activity then psychosine (today's two-tier screen)", "A2": "A2: genome sequencing in place of the screen",
             "A3": "A3: the two-tier screen plus genome sequencing"}
REAM = "Ream MA et al. Pediatrics 2025;155(4), {}, PMID 40074005 (PMC12010248)"
SIMON = "Simon NJ et al. J Patient Rep Outcomes 2019;3:4, {}, PMID 30671727"
PAGE = "Page KM et al. Blood Adv 2022;6(9):2947-2956, {}, PMID 35042231"
BRODER = "Broder MS et al. Am Health Drug Benefits 2017;10(7):366-374, {}, PMID 29263771"
RICH = "Richardson JS et al. Genet Med 2021;23(4):758-766, {}, PMID 33281187"
COPE = _mcad.COPE
PAPERS = ("Ream MA, Lam WKK, Grosse SD, et al. Evidence and recommendation for infantile Krabbe disease newborn screening. Pediatrics 2025;155(4). doi:10.1542/peds.2024-069152. PMID 40074005.",
          "Simon NJ, Richardson J, Ahmad A, et al. Health utilities and parental quality of life effects for three rare conditions tested in newborns. J Patient "
          "Rep Outcomes 2019;3:4. doi:10.1186/s41687-019-0093-6. PMID 30671727.",
          "Page KM, Ream MA, Rangarajan HG, et al. Benefits of newborn screening and hematopoietic cell transplant in infantile Krabbe disease. Blood Adv 2022;6(9):2947-2956. doi:10.1182/bloodadvances.2021006094. PMID 35042231.",
          "Broder MS, Quock TP, Chang E, et al. The cost of hematopoietic stem-cell transplantation in the United States. Am Health Drug Benefits 2017;10(7):366-374. PMID 29263771.",
          _mcad.PAPERS[3])
Input = _mcad.Input


@cache
def inputs() -> tuple[Input, ...]:
    D, C, E = pl.DERIVED_FROM_PUBLISHED, pl.CALCULATED_FROM_PUBLISHED, pl.ESTIMATED
    return (
        Input("births", "Births every count is per", N, "births", E, "", "a convention: the model is linear in it", "Frame"),
        Input("wtp", "Willingness to pay per QALY", _params.value("wtp_per_qaly"), "USD per QALY, 2026", D, "registry `wtp_per_qaly`, decision D-038", "", "Frame"),
        Input("discount_rate", "Discount rate", _params.value("discount_rate"), "per year", D, "registry `discount_rate`", "", "Frame"),
        Input("incidence", "Infantile Krabbe disease at birth, US", 11.3 / 3_650_000, "per birth", C, REAM.format("decision analysis (11.3 per 3.65 million)"),
              "range 5.6 to 20.2 cases per cohort", "Incidence", ((5.6 / 3_650_000, "Ream's low end"), (20.2 / 3_650_000, "Ream's high end"))),
        Input("p_hsct_screen", "Screen-found infants transplanted", 9.9 / 11.3, "share", C, REAM.format("decision analysis"),
              "3 of 10 families declined in US experience; one of 11 was lost to follow-up", "Treatment"),
        Input("p_hsct_none", "Unscreened infants transplanted", 1.1 / 11.3, "share", C, REAM.format("decision analysis"),
              "a late transplant is given the untreated outcome here (an estimate: it is after the 4 to 6 week window)", "Treatment"),
        Input("m_hsct", "Death from the transplant within 100 days", 1.0 / 9.9, "probability", C, REAM.format("decision analysis (1.0 of 9.9); abstract: about 10%"),
              "observed 1 of 7 (graft-vs-host disease, 7 months)", "Treatment"),
        Input("le", "Life expectancy: transplanted survivor, untreated, HSCT death", (30.0, 1.5, 0.27), "years", E,
              REAM.format("Overview (untreated median 1.5 years)") + "; " + PAGE.format("abstract (6 of 6 alive at 30 to 58 months) and text (citing Escolar's family-history "
                                                                                          "series: 9 of 11 alive at a median 18 years)"),
              "AN ESTIMATE: no lifetime figure after early HSCT exists; 30 years is above the 18-year median follow-up of the family-history series", "Outcomes",
              (((18.0, 1.5, 0.27), "the series' median follow-up"), ((60.0, 1.5, 0.27), "an assumed longer life"))),
        Input("utility", "Utility: transplanted survivor (early-stage illness at 8 years), untreated (advanced, 6 months)", (0.548, 0.374), "QALY weight", E,
              SIMON.format("Table 2 (US community time trade-off)"),
              "AN ESTIMATE using published vignette values: early-stage illness stands in for a transplanted child (all six of Page's had low or moderately low Vineland "
              "scores; four use wheelchairs)", "Outcomes", (((0.806, 0.374), "Simon's adult early-stage value"),)),
        Input("genome_sensitivity", "Genome sequencing sensitivity for IKD", 0.80, "share", E, REAM.format("KD genetics (the 30-kb deletion is 24% to 66% of IKD alleles)"),
              "AN ESTIMATE with a copy-number caller; a short-read pipeline without one misses every case carrying the common deletion", "Tests",
              ((0.45, "no dedicated deletion caller"),)),
        Input("genome_in_time", "Genome-found infants transplanted within the 4 to 6 week window", 0.10, "share", E,
              COPE.format("Table 2 (median 38 days to a positive result)") + "; " + REAM.format("treatment (HSCT by 4 to 6 weeks)"),
              "AN ESTIMATE: a day-38 result leaves almost no time; a rapid genome (5 days or fewer, at a higher cost, Cope) would", "Timing", ((0.9, "a rapid genome"),)),
        Input("screen_fp", "Two-tier screen false positives", 2 / 3_550_000, "per birth", C, REAM.format("screening outcomes (2 laboratory-error false positives of 13)"),
              "first-tier positives (42.4 per 100,000) are re-tested on the same spot and are not recalled", "Tests"),
        Input("genome_fp", "Genome sequencing false positives for Krabbe", 5 / 1_979 / 178, "per birth", C, COPE.format("Table 4"),
              "Early Check's allelic false-positive rate spread evenly over its 178 gene-condition pairs", "Tests"),
        Input("c_hsct", "A pediatric allogeneic transplant, first 100 days", _currency.usd(585_300.0, 2013), "USD 2026", E,
              BRODER.format("Table 3, pediatric myeloablative, mean, 2013, commercial claims (read through a summarizer)"),
              "AN ESTIMATE: not a Krabbe figure, and the cell was not seen verbatim; the median was $445,916 (the abstract's all-age myeloablative allogeneic median is $289,283)", "Costs",
              ((_currency.usd(445_916.0, 2013), "Broder's median"),)),
        Input("c_survivor_year", "Care a year for a transplanted survivor", _currency.usd(84_367.0, 2016), "USD 2026 a year", E,
              RICH.format("Table 1 (Pompe, severe symptoms, direct medical care, low end)"), "AN ESTIMATE: Pompe's severe-symptom care stands in", "Costs",
              ((_currency.usd(14_257.0, 2016), "Pompe's mild-symptom care, high end"),)),
        Input("c_untreated_year", "Care a year for an untreated infant", _currency.usd(84_367.0, 2016), "USD 2026 a year", E,
              RICH.format("Table 1 (Pompe, severe symptoms, direct medical care, low end)"), "AN ESTIMATE: Pompe's severe-symptom care stands in", "Costs"),
        Input("c_test", "Two-tier screen per newborn", _currency.usd(6.40, 2016), "USD 2026 per birth", E, RICH.format("Table 1 (the Pompe enzyme screen, $6.40, 2016)"),
              "AN ESTIMATE: no US Krabbe screening cost is printed; GALC is often run in the same multiplex as GAA", "Costs"),
        Input("c_confirm", "Confirmation of a psychosine-positive infant", _currency.usd(2_382.0, 2016), "USD 2026", E, RICH.format("Table 1 (Pompe confirmation, $2,382)"),
              "AN ESTIMATE: Pompe's confirmation stands in", "Costs"),
    )


def val(key: str) -> Any:
    return next(i for i in inputs() if i.key == key).value


def case(route: str, p: dict | None = None, rate: float | None = None) -> dict[str, float]:
    """One case by route: 'screen' (transplanted in time at Ream's share), 'none' (a late transplant: cost, untreated outcome), or a share in time."""
    p = p or {}
    g = lambda k: p.get(k, val(k))  # noqa: E731
    r = _params.value("discount_rate") if rate is None else rate
    le_s, le_u, le_d = g("le")
    u_s, u_a = g("utility")
    L_s, L_u = _mcad.life_years_for(r, le_s), _mcad.life_years_for(r, le_u)
    L_d = _mcad.capped_years(r, le_d)                       # 100 days: an age, not a life expectancy
    m = g("m_hsct")
    p_h = g("p_hsct_screen") if route == "screen" else g("p_hsct_none")
    works = route == "screen"
    if works:
        q = p_h * ((1 - m) * u_s * L_s + m * u_a * L_d) + (1 - p_h) * u_a * L_u
        c = p_h * (g("c_hsct") + (1 - m) * g("c_survivor_year") * (L_s - L_d)) + (1 - p_h) * g("c_untreated_year") * L_u
    else:
        q = u_a * L_u
        c = p_h * g("c_hsct") + g("c_untreated_year") * L_u
    # deaths by 2.5 years, Ream's projection: 7.8 of the 10.2 untransplanted die, and a transplant's 100-day deaths
    deaths = (1 - p_h) * (7.8 / 10.2) + (p_h * m if works else 0.0)
    return {"qalys": q, "cost": c, "transplanted": p_h, "deaths_by_2_5": deaths}


def arm(name: str, p: dict | None = None) -> dict[str, Any]:
    p = p or {}
    g = lambda k: p.get(k, val(k))  # noqa: E731
    n = N * g("incidence")
    scr, none = case("screen", p), case("none", p)
    s_g, t_g = g("genome_sensitivity"), g("genome_in_time")
    in_time = {"A0": 0.0, "A1": 1.0, "A2": s_g * t_g, "A3": 1.0}[name]
    found = {"A0": 0.0, "A1": 1.0, "A2": s_g, "A3": 1.0}[name]
    q = n * (in_time * scr["qalys"] + (1 - in_time) * none["qalys"])
    c = n * (in_time * scr["cost"] + (1 - in_time) * none["cost"])
    fp = (N - n) * {"A0": 0.0, "A1": g("screen_fp"), "A2": g("genome_fp"), "A3": g("screen_fp") + g("genome_fp")}[name]
    test = N * g("c_test") if name in ("A1", "A3") else 0.0
    confirm = (n * found + fp) * g("c_confirm")
    return {"arm": name, "cases": n, "found_by_screening": n * found, "transplanted_in_time": n * in_time, "false_positives": fp, "qalys": q,
            "cost_care": c, "cost_test": test, "cost_confirm": confirm, "cost": c + test + confirm}


compare = _mcad.compare
thresholds = _mcad.thresholds


def ream_check() -> dict[str, float]:
    """Ream's printed counts per 3.65 million beside the model's (the same inputs, so agreement is by construction)."""
    n = 11.3
    return {"transplanted_screen": n * val("p_hsct_screen"), "hsct_deaths": n * val("p_hsct_screen") * val("m_hsct"), "transplanted_none": n * val("p_hsct_none"),
            "printed": {"transplanted_screen": 9.9, "hsct_deaths": 1.0, "transplanted_none": 1.1, "untreated_deaths_by_2_5": 7.8}}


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
            "cases": {r: case(r) for r in ("screen", "none")},
            "comparisons": {"A1_vs_A0": compare(arms["A1"], arms["A0"]), "A2_vs_A0": compare(arms["A2"], arms["A0"]), "A2_vs_A1": compare(arms["A2"], arms["A1"]),
                            "A3_vs_A1": compare(arms["A3"], arms["A1"])},
            "scenarios": scenario_rows(), "ream": ream_check(), "inputs": inputs(), "life_expectancy_at_birth": _iem.life_expectancy(0.0),
            "not_counted": "later-onset Krabbe (psychosine 2 to 10 nM) and its surveillance: Ream prints no counts"}


__all__ = ["ARMS", "ARM_NAMES", "LABEL", "PAPERS", "THRESHOLDS", "N", "arm", "case", "compare", "inputs", "ream_check", "run", "scenario_rows", "thresholds", "val"]
