# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Newborn screening for severe combined immunodeficiency (SCID): no screening, today's TREC screen, and genome sequencing as a third arm,
per 100,000 US births, on Bessey 2019's decision tree (P2.3, 2026-12-01).

Status: used by tools only; not on the production path (`validation/production_reachability.json`).

Layer: L2 economics, program level, beside the other newborn models, with their
rules: provenance labels, flags with the paper in small type, estimates instead of refusals.

THE STRUCTURE (Bessey et al., Int J Neonatal Screen 2019, Table 1 and supplement S1-S2). A SCID case is diagnosed early (by screening, or
by a family history: 30% in both arms) or late (by symptoms). Early: death before HSCT 1.68%, HSCT death 8.48%, a survivor's utility 0.95;
late: 35.3% and 38.7%, utility 0.82 (Brown 2011 via Bessey; EQ-5D-3L, the 1979-2015 cohort). A survivor lives a normal life on the
engine's survival basis; a death before HSCT is at 0.5 years and an HSCT death at 1 year (ESTIMATED ages; the paper prints none).
    QALY = (1 - p_pre) (1 - p_hsct) u L(r) + (1 - p_pre) p_hsct L_cap(1) + p_pre L_cap(0.5)
    cost = c_dx + p_pre c_death_pre + (1 - p_pre) [c_hsct + (1 - p_hsct) c_follow]
The screen also finds non-SCID T-cell lymphopenia (syndromes, secondary conditions, idiopathic, preterm), each with its diagnosis and
follow-up cost and no QALY change (Bessey's assumption), and presumptive positives with a flow-cytometry work-up. ADA-SCID (17%) is folded
into the main tree (its own gene-therapy branch is not modeled), and untreated undiagnosed SCID (1 in 521,000) is left out: both named.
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
ARM_NAMES = {"A0": "A0: no screening", "A1": "A1: TREC screen (today's US screening)", "A2": "A2: genome sequencing in place of the TREC screen",
             "A3": "A3: the TREC screen plus genome sequencing"}
BESSEY = "Bessey A et al. Int J Neonatal Screen 2019;5(3):28, {}, PMID 33072987 (PMC7510246)"
COPE = _mcad.COPE
PAPERS = ("Bessey A, Chilcott J, Leaviss J, de la Cruz C, Wong R. A cost-effectiveness analysis of newborn screening for severe combined immunodeficiency in "
          "the UK. Int J Neonatal Screen 2019;5(3):28. doi:10.3390/ijns5030028. PMID 33072987.", _mcad.PAPERS[3])
Input = _mcad.Input
BESSEY_PRINTED = {"births": 780_835, "incremental_qalys": 183.17, "incremental_cost_gbp": 3_340_000.0, "icer_gbp": 18_222.0, "scid_deaths_screen": 1.7,
                  "scid_deaths_none": 8.1, "rate": 0.035}


def _gbp(x: float) -> float:
    return _currency.to_usd(x, "GBP", 2014).value


@cache
def inputs() -> tuple[Input, ...]:
    P, D, C, E = pl.PUBLISHED, pl.DERIVED_FROM_PUBLISHED, pl.CALCULATED_FROM_PUBLISHED, pl.ESTIMATED
    gb = _currency.to_usd(1.0, "GBP", 2014)
    transfer = f"a transfer from the NHS (GBP 2014/15 at {gb.rate:.4f} USD a pound, then CPI-U medical care to 2026)"
    return (
        Input("births", "Births every count is per", N, "births", E, "", "a convention: the model is linear in it", "Frame"),
        Input("wtp", "Willingness to pay per QALY", _params.value("wtp_per_qaly"), "USD per QALY, 2026", D, "registry `wtp_per_qaly`, decision D-038", "", "Frame"),
        Input("discount_rate", "Discount rate", _params.value("discount_rate"), "per year", D, "registry `discount_rate`; Bessey discounts at 3.5%", "", "Frame"),
        Input("incidence", "SCID at birth", 1 / 49_000, "per birth", P, BESSEY.format("Table 1, Beta (82; 4,012,522)"),
              "a UK incidence (the text says 1 in 43,600); no US figure was read here", "Incidence",
              ((1 / 98_000, BESSEY.format("scenario, halved")), (1 / 24_500, BESSEY.format("scenario, doubled")))),
        Input("tcl", "Non-SCID T-cell lymphopenia found: syndromes, secondary conditions, idiopathic, preterm", (1 / 45_000, 1 / 130_000, 1 / 99_000, 1 / 99_000),
              "per birth", P, BESSEY.format("Table 1, citing Amatuni 2019 (California)"), "", "Incidence"),
        Input("presumptive", "Presumptive positives (20 copies per uL)", 0.00041, "share of screened", P, BESSEY.format("Table 1, citing Adams 2014"), "", "Tests"),
        Input("sensitivity", "TREC sensitivity for SCID", 0.99, "share", P, BESSEY.format("Table 1, citing van der Spek 2015"), "", "Tests"),
        Input("family_history", "SCID cases with a family history (diagnosed early without screening)", 0.30, "share", P, BESSEY.format("Table 1"), "", "Natural history",
              ((0.10, BESSEY.format("scenario")), (0.50, BESSEY.format("scenario")))),
        Input("mortality", "Death before HSCT and HSCT death: early, late", ((0.0168, 0.0848), (0.353, 0.387)), "probability", P, BESSEY.format("Table 1, citing Brown 2011"),
              "", "Natural history"),
        Input("utility", "Survivor utility: early, late diagnosis", (0.95, 0.82), "QALY weight", P, BESSEY.format("Table 1 (EQ-5D-3L, 1979-2015 cohort)"),
              "the Beta distributions printed have means 0.97 and 0.88", "Outcomes", (((0.96, 0.87), BESSEY.format("Table 1, 2000-2015 cohort")),)),
        Input("age_death", "Age at a death before HSCT and at an HSCT death", (0.5, 1.0), "years", E, BESSEY.format("Methods (normal life expectancy after HSCT; no death ages printed)"),
              "AN ESTIMATE: no ages are printed", "Outcomes"),
        Input("genome_sensitivity", "Genome sequencing sensitivity for SCID", 0.85, "share", E, COPE.format("p. 8, citing Adhikari 2020 (exome 88% for inborn errors)"),
              "AN ESTIMATE: SCID has more than a dozen genes and some cases have no monogenic cause found; GUARDIAN found one SCID (IL2RG) the TREC screen missed "
              "(Ziegler 2025, read through a summarizer)", "Tests", ((0.70, "an assumed lower value"),)),
        Input("genome_in_time", "Genome-found SCID diagnosed before infection", 0.80, "share", E, COPE.format("Table 2 (median 38 days to a positive result)"),
              "AN ESTIMATE: SCID infections usually begin after the first two months; a day-38 result is mostly in time", "Timing"),
        Input("genome_fp", "Genome sequencing false positives for SCID", 5 / 1_979 / 178, "per birth", C, COPE.format("Table 4"),
              "Early Check's allelic false-positive rate spread evenly over its 178 gene-condition pairs", "Tests"),
        Input("c_test", "TREC screen per baby", _gbp(3.50), "USD 2026 per birth", D, BESSEY.format("supplement S1 (GBP 3.50)"), "NO US FIGURE: " + transfer, "Costs",
              ((_gbp(1.50), BESSEY.format("scenario")), (_gbp(4.50), BESSEY.format("scenario")))),
        Input("c_presumptive", "Work-up of a presumptive positive", _gbp(276.0), "USD 2026", D, BESSEY.format("Table 1"), transfer, "Costs"),
        Input("c_dx", "Diagnosis: SCID; non-SCID lymphopenia", (_gbp(711.0), _gbp(1_551.0)), "USD 2026", D, BESSEY.format("Table 1"), transfer, "Costs"),
        Input("c_tcl_follow", "Follow-up: syndromes (4 years), secondary, idiopathic (5 years), preterm", (_gbp(4_872.0), _gbp(553.0), _gbp(20_142.0), _gbp(553.0)),
              "USD 2026", D, BESSEY.format("Table 1 and supplement S1 (secondary and preterm GBP 553; Table 1 prints 533)"), transfer, "Costs"),
        Input("c_hsct", "HSCT and its stay: early, late diagnosis", (_gbp(128_363.0), _gbp(231_186.0)), "USD 2026", D, BESSEY.format("Table 1"), transfer, "Costs"),
        Input("c_death_pre", "Care before a death before HSCT", _gbp(43_368.0), "USD 2026", D, BESSEY.format("Table 1"), transfer, "Costs"),
        Input("c_follow_year", "Follow-up of a survivor a year: year 1, years 2-3, year 4 on", (_gbp(1_005.0), _gbp(503.0), _gbp(251.0)), "USD 2026 a year", D,
              BESSEY.format("supplement S1 (SCID well)"), transfer + "; the 'not well' schedule after a late diagnosis is longer and is not used", "Costs"),
    )


def val(key: str) -> Any:
    return next(i for i in inputs() if i.key == key).value


def case(route: str, p: dict | None = None, rate: float | None = None) -> dict[str, float]:
    """One SCID case diagnosed 'early' or 'late'."""
    p = p or {}
    g = lambda k: p.get(k, val(k))  # noqa: E731
    r = _params.value("discount_rate") if rate is None else rate
    (pe, he), (pl_, hl) = g("mortality")
    pre, hsct = (pe, he) if route == "early" else (pl_, hl)
    u = g("utility")[0 if route == "early" else 1]
    a_pre, a_hsct = g("age_death")
    full = _iem.life_expectancy(r)
    q = (1 - pre) * (1 - hsct) * u * full + (1 - pre) * hsct * _mcad.capped_years(r, a_hsct) + pre * _mcad.capped_years(r, a_pre)
    f1, f23, f4 = g("c_follow_year")
    follow = f1 * _mcad.capped_years(r, 1.0) + f23 * (_mcad.capped_years(r, 3.0) - _mcad.capped_years(r, 1.0)) + f4 * (full - _mcad.capped_years(r, 3.0))
    c_hsct = g("c_hsct")[0 if route == "early" else 1]
    cost = g("c_dx")[0] + pre * g("c_death_pre") + (1 - pre) * (c_hsct + (1 - hsct) * follow)
    return {"qalys": q, "cost": cost, "deaths": pre + (1 - pre) * hsct}


def arm(name: str, p: dict | None = None, rate: float | None = None) -> dict[str, Any]:
    p = p or {}
    g = lambda k: p.get(k, val(k))  # noqa: E731
    n = N * g("incidence")
    fh, s_t, s_g, t_g = g("family_history"), g("sensitivity"), g("genome_sensitivity"), g("genome_in_time")
    found = {"A0": 0.0, "A1": s_t, "A2": s_g * t_g, "A3": s_t + (1 - s_t) * s_g * t_g}[name]
    early = fh + (1 - fh) * found
    e, lt = case("early", p, rate), case("late", p, rate)
    q = n * (early * e["qalys"] + (1 - early) * lt["qalys"])
    c = n * (early * e["cost"] + (1 - early) * lt["cost"])
    deaths = n * (early * e["deaths"] + (1 - early) * lt["deaths"])
    screen = name in ("A1", "A3")
    tcl = g("tcl")
    tcl_cost = N * sum(t * (g("c_dx")[1] + f) for t, f in zip(tcl[:1] + tcl[2:3], (g("c_tcl_follow")[0], g("c_tcl_follow")[2]), strict=True))
    tcl_cost += N * sum(t * f for t, f in zip((tcl[1], tcl[3]), (g("c_tcl_follow")[1], g("c_tcl_follow")[3]), strict=True))
    screen_side = (N * g("c_test") + N * g("presumptive") * g("c_presumptive") + tcl_cost) if screen else 0.0
    fp = N * (g("presumptive") if screen else 0.0) + (N - n) * (g("genome_fp") if name in ("A2", "A3") else 0.0)
    c += screen_side + ((N - n) * g("genome_fp") * g("c_presumptive") if name in ("A2", "A3") else 0.0)
    return {"arm": name, "cases": n, "found_by_screening": n * (1 - fh) * found, "false_positives": fp, "deaths": deaths, "qalys": q, "cost_screen_side": screen_side,
            "cost": c}


compare = _mcad.compare
thresholds = _mcad.thresholds


def bessey_check() -> dict[str, Any]:
    """This tree in Bessey's frame (his births, 3.5%, GBP 2014/15 via the inverse conversion) beside his printed results: a consistency check
    (ADA-SCID's branch and his long-term costs differ), not a reproduction."""
    rate = BESSEY_PRINTED["rate"]
    a1, a0 = arm("A1", None, rate), arm("A0", None, rate)
    scale = BESSEY_PRINTED["births"] / N
    per_gbp = _currency.to_usd(1.0, "GBP", 2014).value
    dq, dc = (a1["qalys"] - a0["qalys"]) * scale, (a1["cost"] - a0["cost"]) * scale / per_gbp
    return {"incremental_qalys": dq, "incremental_cost_gbp": dc, "icer_gbp": dc / dq, "deaths": {"A1": a1["deaths"] * scale, "A0": a0["deaths"] * scale},
            "printed": BESSEY_PRINTED, "note": "consistency only: ADA-SCID's gene-therapy branch and the late survivors' longer follow-up are not modeled"}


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
            "cases": {r: case(r) for r in ("early", "late")},
            "comparisons": {"A1_vs_A0": compare(arms["A1"], arms["A0"]), "A2_vs_A0": compare(arms["A2"], arms["A0"]), "A2_vs_A1": compare(arms["A2"], arms["A1"]),
                            "A3_vs_A1": compare(arms["A3"], arms["A1"])},
            "scenarios": scenario_rows(), "bessey": bessey_check(), "inputs": inputs(),
            "not_counted": "ADA-SCID's own gene-therapy branch; SCID never diagnosed (1 in 521,000); the longer follow-up after a late diagnosis"}


__all__ = [
    "ARMS",
    "ARM_NAMES",
    "BESSEY_PRINTED",
    "LABEL",
    "PAPERS",
    "THRESHOLDS",
    "N",
    "arm",
    "bessey_check",
    "case",
    "compare",
    "inputs",
    "run",
    "scenario_rows",
    "thresholds",
    "val",
]
