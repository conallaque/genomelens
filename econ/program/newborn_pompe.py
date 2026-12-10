# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Newborn screening for infantile-onset Pompe disease (IOPD): clinical diagnosis, today's enzyme (GAA) screen, and genome sequencing as a
third arm, per 100,000 US births, built on Richardson 2021's published per-case results (P2.2, the project's route 2, 2026-11-30).

Status: used by tools only; not on the production path (`validation/production_reachability.json`).

Layer: L2 economics, program level, beside `newborn_mcad.py` and `newborn_sma.py`,
with their rules: every input carries a provenance label (`core.provenance_labels`), a flag where uncertain and its paper in small type;
estimates replace refusals.

THE STRUCTURE. Richardson et al. (Genet Med 2021) microsimulate 4 million US births; their transition probabilities (Table S1) are in a
supplement that could not be read, so the model here does not re-simulate: it carries the paper's PRINTED discounted per-case results by
arm (Table 2: QALYs, ERT, other medical, formal care costs; 34 cases with cardiomyopathy and 6 without per 4 million) and adds the
screening side per birth. Per arm a and case type k (with or without cardiomyopathy):
    QALY_a = n_k x q(k, route_a) - FP_a x d_FP            cost_a = n_k x c(k, route_a) + N x c_test + (TP_a + FP_a) x c_confirm
with route 'clinical' or 'screen'. The genome arm's route is an ESTIMATE between the two: its result at day 38 (plus a week to treatment)
against the enzyme screen's ERT at day 22 and clinical diagnosis at 4.5 months, interpolated linearly in the age at the first ERT
(flagged: the paper prints the two endpoints only). Late-onset Pompe (60 of the 100 cases per 4 million) is outside the model, as in the
paper; its surveillance is named as not counted. The reproduction is by construction (the printed per-case figures times the printed case
counts give the printed totals), so `richardson_check` is a transcription check, said as such.
"""
from __future__ import annotations

from functools import cache
from typing import Any

from core import provenance_labels as pl
from econ.parameters import currency as _currency
from econ.parameters import params as _params
from econ.program import newborn_mcad as _mcad

LABEL = _mcad.LABEL
N = 100_000
THRESHOLDS = _mcad.THRESHOLDS
ARMS = ("A0", "A1", "A2", "A3")
ARM_NAMES = {"A0": "A0: clinical diagnosis", "A1": "A1: enzyme (GAA) screen (today's US screening)", "A2": "A2: genome sequencing in place of the enzyme screen",
             "A3": "A3: enzyme screen plus genome sequencing"}
KINDS = ("cmp", "noncmp")
RICH = "Richardson JS et al. Genet Med 2021;23(4):758-766, {}, PMID 33281187 (PMC8035228)"
COPE = _mcad.COPE
PAPERS = ("Richardson JS, Kemper AR, Grosse SD, et al. Health and economic outcomes of newborn screening for infantile-onset Pompe disease. Genet Med "
          "2021;23(4):758-766. doi:10.1038/s41436-020-01038-0. PMID 33281187.", _mcad.PAPERS[3])
Input = _mcad.Input

#: Richardson Table 2, per person (discounted at 3%, 2016 USD): QALYs by case type and route; health-sector cost components by route
PRINTED = {"qaly": {("cmp", "clinical"): 13.76, ("cmp", "screen"): 26.65, ("noncmp", "clinical"): 22.11, ("noncmp", "screen"): 26.79},
           "cost": {"clinical": {"ert": 6_462_230.0, "pompe_medical": 385_039.0, "non_pompe_medical": 40_731.0, "formal_care": 283_564.0},
                    "screen": {"ert": 10_985_209.0, "pompe_medical": 178_834.0, "non_pompe_medical": 72_952.0, "formal_care": 26_534.0}},
           "societal_extra": {"clinical": 774_734.0 + 33_318.0, "screen": 428_162.0 + 44_607.0},
           "cases_per_4m": {"cmp": 34, "noncmp": 6}, "icer_health_sector": 408_000.0, "icer_societal": 379_000.0, "qalys_gained": 466,
           "incremental_cost_health_sector": 190_043_216.0, "incremental_cost_societal": 176_660_800.0, "screening_and_confirmation_per_case": 2_388.0}


def _u16(x: float) -> float:
    return _currency.usd(x, 2016)


@cache
def inputs() -> tuple[Input, ...]:
    P, D, C, E = pl.PUBLISHED, pl.DERIVED_FROM_PUBLISHED, pl.CALCULATED_FROM_PUBLISHED, pl.ESTIMATED
    restated = "restated from 2016 by CPI-U medical care (the paper used the GDP deflator)"
    return (
        Input("births", "Births every count is per", N, "births", E, "", "a convention: the model is linear in it", "Frame"),
        Input("wtp", "Willingness to pay per QALY", _params.value("wtp_per_qaly"), "USD per QALY, 2026", D, "registry `wtp_per_qaly`, decision D-038", "", "Frame"),
        Input("discount_rate", "Discount rate", _params.value("discount_rate"), "per year", D, "registry `discount_rate`; Richardson discounts at 3%", "", "Frame"),
        Input("incidence", "Infantile-onset Pompe at birth, with and without cardiomyopathy", (34 / 4_000_000, 6 / 4_000_000), "per birth", C, RICH.format("Table 2 and Results"),
              "40 IOPD cases among 100 Pompe cases per 4 million births (2.5 per 100,000, Table 1); the IOPD split is the paper's cohort, not a printed incidence", "Incidence"),
        Input("screen_sensitivity", "Enzyme screen sensitivity for IOPD", 1.0, "share", E, RICH.format("Methods (every false negative assumed late-onset)"),
              "the paper's overall 0.9322 (Taiwan pilot) is assumed to miss only late-onset cases, so IOPD is found every time", "Tests"),
        Input("screen_fp", "Enzyme screen positives that are not IOPD (carriers, pseudodeficiency)", 38 / 4_000_000, "per birth", P, RICH.format("Results"),
              "38 low-enzyme infants per 4 million; the confirmatory work-ups implied by the cohort cost are about 262 (Lane A's arithmetic), so this is a lower count", "Tests"),
        Input("genome_sensitivity", "Genome sequencing sensitivity for IOPD", 0.95, "share", E, COPE.format("p. 8, citing Adhikari 2020 (exome 88% for inborn errors)"),
              "AN ESTIMATE: GAA is a sequence-level gene (no paralog), so above the inborn-error average; Early Check reported a late-onset Pompe case as a carrier "
              "(a classification false negative)", "Tests", ((0.88, "the inborn-error average"),)),
        Input("genome_fp", "Genome sequencing false positives for Pompe", 5 / 1_979 / 178, "per birth", C, COPE.format("Table 4"),
              "Early Check's allelic false-positive rate spread evenly over its 178 gene-condition pairs", "Tests"),
        Input("ert_day", "Age at the first ERT: enzyme screen, genome, clinical (cardiomyopathy)", (22.0, 45.0, 137.0), "days", E,
              RICH.format("Table 1 footnote f (screen: day 22) and Methods (clinical: 4.5 months)") + "; " + COPE.format("Table 2 (day 38 to a positive result)"),
              "AN ESTIMATE for the genome: day 38 plus a week to the first infusion", "Timing", (((22.0, 60.0, 137.0), "a genome result two weeks later"),)),
        Input("qaly", "Discounted QALYs per case (cardiomyopathy and not; clinical and screened)", PRINTED["qaly"], "QALYs", P, RICH.format("Table 2"), "", "Outcomes"),
        Input("cost", "Discounted health-sector cost per case by route (ERT, other Pompe care, non-Pompe care, formal care)",
              {r: {k: _u16(v) for k, v in c.items()} for r, c in PRINTED["cost"].items()}, "USD 2026", D, RICH.format("Table 2"), restated, "Costs"),
        Input("c_test", "Enzyme screen per newborn", _u16(6.40), "USD 2026 per birth", D, RICH.format("Table 1 ($6.40, 2016)"), restated, "Costs",
              ((_u16(17.50), "Richardson's high end"), (_u16(1.0), "Richardson's panel scenario"))),
        Input("c_confirm", "Confirmation of a screen positive", _u16(2_382.0), "USD 2026", D, RICH.format("Table 1 ($2,382, 2016)"), restated, "Costs"),
        Input("fp_disutility", "QALY loss after a false-positive screen", 0.0005, "QALYs", P, RICH.format("Table 1"), "", "Outcomes"),
        Input("ert_price_cut", "ERT price cut (scenario)", 0.0, "share", P, RICH.format("Results (an 80% cut: about $102,000 per QALY)"), "", "Costs", ((0.80, "Richardson's scenario"),)),
    )


def val(key: str) -> Any:
    return next(i for i in inputs() if i.key == key).value


def _per_case(kind: str, route: str, p: dict) -> tuple[float, float]:
    q = p.get("qaly", val("qaly"))
    c = p.get("cost", val("cost"))
    cut = p.get("ert_price_cut", val("ert_price_cut"))
    cost = lambda r: sum(v * (1.0 - cut) if k == "ert" else v for k, v in c[r].items())  # noqa: E731
    if route in ("clinical", "screen"):
        return q[(kind, route)], cost(route)
    d_s, d_g, d_c = p.get("ert_day", val("ert_day"))
    w = min(max((d_g - d_s) / (d_c - d_s), 0.0), 1.0)          # 0 at the screen's day, 1 at clinical diagnosis
    return (1 - w) * q[(kind, "screen")] + w * q[(kind, "clinical")], (1 - w) * cost("screen") + w * cost("clinical")


def arm(name: str, p: dict | None = None) -> dict[str, Any]:
    """One arm per N births, health-sector costs (the genome's price left out: it is the break-even)."""
    p = p or {}
    g = lambda k: p.get(k, val(k))  # noqa: E731
    inc = dict(zip(KINDS, g("incidence"), strict=True))
    s_e, s_g = g("screen_sensitivity"), g("genome_sensitivity")
    # (share found, route): the enzyme screen's on time; a genome-only find at the genome's later day
    parts = {"A0": (), "A1": ((s_e, "screen"),), "A2": ((s_g, "genome"),), "A3": ((s_e, "screen"), ((1 - s_e) * s_g, "genome"))}[name]
    found = sum(f for f, _ in parts)
    q = c = 0.0
    for k in KINDS:
        n = N * inc[k]
        for f, route in ((*parts, (1.0 - found, "clinical"))):
            qq, cc = _per_case(k, route, p)
            q, c = q + n * f * qq, c + n * f * cc
    cases = N * sum(inc.values())
    fp = (N - cases) * {"A0": 0.0, "A1": g("screen_fp"), "A2": g("genome_fp"), "A3": g("screen_fp") + g("genome_fp")}[name]
    test = N * g("c_test") if name in ("A1", "A3") else 0.0
    confirm = (cases * found + fp) * g("c_confirm")
    return {"arm": name, "cases": cases, "found_by_screening": cases * found, "false_positives": fp, "qalys": q - fp * g("fp_disutility"),
            "cost_care": c, "cost_test": test, "cost_confirm": confirm, "cost": c + test + confirm}


compare = _mcad.compare
thresholds = _mcad.thresholds


def richardson_check() -> dict[str, Any]:
    """A transcription check, not a reproduction (the per-case figures are the paper's): the printed per-case QALYs and health-sector costs times
    the printed case counts, plus the cohort's screening and confirmation, against the printed incremental QALYs, cost and ICER (2016 USD)."""
    cases = PRINTED["cases_per_4m"]
    q = {r: sum(cases[k] * PRINTED["qaly"][(k, r)] for k in KINDS) for r in ("clinical", "screen")}
    c = {r: sum(cases.values()) * sum(PRINTED["cost"][r].values()) for r in ("clinical", "screen")}
    screen_cost = 4_000_000 * 6.40 + 262 * 2_382.0
    dq, dc = q["screen"] - q["clinical"], c["screen"] - c["clinical"] + screen_cost
    return {"delta_qalys": dq, "delta_cost": dc, "icer": dc / dq, "printed": {k: PRINTED[k] for k in ("qalys_gained", "incremental_cost_health_sector", "icer_health_sector")},
            "note": "a transcription check: the model carries the paper's per-case results, so agreement is by construction"}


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
            "comparisons": {"A1_vs_A0": compare(arms["A1"], arms["A0"]), "A2_vs_A0": compare(arms["A2"], arms["A0"]), "A2_vs_A1": compare(arms["A2"], arms["A1"]),
                            "A3_vs_A1": compare(arms["A3"], arms["A1"])},
            "scenarios": scenario_rows(), "richardson": richardson_check(), "inputs": inputs(),
            "not_counted": "late-onset Pompe found by the screen (60 of 100 cases per 4 million) and its surveillance ($437 a year of watchful waiting, Table 1), as in the paper"}


__all__ = [
    "ARMS",
    "ARM_NAMES",
    "KINDS",
    "LABEL",
    "PAPERS",
    "PRINTED",
    "THRESHOLDS",
    "N",
    "arm",
    "compare",
    "inputs",
    "richardson_check",
    "run",
    "scenario_rows",
    "thresholds",
    "val",
]
