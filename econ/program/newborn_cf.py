# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Newborn screening for cystic fibrosis (CF): no screening, today's IRT-then-DNA screen, and genome sequencing as a third arm, per 100,000 US
births, on van der Ploeg 2015's decision tree (P2.3, 2026-12-01).

Status: used by tools only; not on the production path (`validation/production_reachability.json`).

Layer: L2 economics, program level, beside the other newborn models, with their
rules: provenance labels, flags with the paper in small type, estimates instead of refusals.

THE STRUCTURE (van der Ploeg et al., J Cyst Fibros 2015, Table 1, the CHOPIN data; the most used strategy worldwide, IRT then a CFTR
mutation panel). A CF case with meconium ileus (17%) is diagnosed at birth either way. Of the others, screening finds IRT sensitivity x
DNA sensitivity; a screen-found child's childhood mortality (6% by age 5) falls by 25%. Each death averted gains the CF life (45 years) less
the death's age, on the engine's survival basis. The paper counts life-years, not QALYs ("insufficient quality-of-life data"): here a
life-year is counted at the utility `u_cf`, ESTIMATED at 1.0 as in the paper (a scenario at 0.8). Screening's costs: the IRT test, the DNA
test of IRT positives, sweat tests of screen positives, genetic counseling and carrier testing for the parents of carriers found, and the
program's organization; without screening, a clinical diagnosis per case and 100 sweat tests of non-CF children per case (50 with
screening). The lifetime treatment cost is the same in both arms (the paper: 0% saving) and the costs of added life-years are excluded,
as the paper does.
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
ARM_NAMES = {"A0": "A0: no screening", "A1": "A1: IRT then a CFTR mutation panel (today's US screening)", "A2": "A2: genome sequencing in place of the screen",
             "A3": "A3: the IRT-DNA screen plus genome sequencing"}
VDP = "van der Ploeg CPB et al. J Cyst Fibros 2015;14(2):194-202, {}, PMID 25213034 (owner-attested copy)"
COPE = _mcad.COPE
PAPERS = ("van der Ploeg CPB, van den Akker-van Marle ME, Vernooij-van Langen AMM, et al. Cost-effectiveness of newborn screening for cystic fibrosis determined "
          "with real-life data. J Cyst Fibros 2015;14(2):194-202. doi:10.1016/j.jcf.2014.08.007. PMID 25213034.", _mcad.PAPERS[3])
Input = _mcad.Input
VDP_PRINTED = {"births": 185_000, "life_years_gained_irt_dna": 9.3, "additional_cost_keur_irt_dna": 263.0, "eur_per_ly_irt_dna": 28_200.0}


def _eur(x: float) -> float:
    return _currency.to_usd(x, "EUR", 2009, country="NLD").value


@cache
def inputs() -> tuple[Input, ...]:
    P, D, C, E = pl.PUBLISHED, pl.DERIVED_FROM_PUBLISHED, pl.CALCULATED_FROM_PUBLISHED, pl.ESTIMATED
    eu = _currency.to_usd(1.0, "EUR", 2009, country="NLD")
    transfer = f"a transfer from the Netherlands (EUR 2009 at {eu.rate:.4f} USD a euro, then CPI-U medical care to 2026)"
    return (
        Input("births", "Births every count is per", N, "births", E, "", "a convention: the model is linear in it", "Frame"),
        Input("wtp", "Willingness to pay per QALY", _params.value("wtp_per_qaly"), "USD per QALY, 2026", D, "registry `wtp_per_qaly`, decision D-038", "", "Frame"),
        Input("discount_rate", "Discount rate", _params.value("discount_rate"), "per year", D, "registry `discount_rate`; van der Ploeg discounts at 3%", "", "Frame"),
        Input("incidence", "CF at birth", 0.00021, "per birth", P, VDP.format("Table 1 (1 in 4,750)"), "a Dutch incidence; no US figure was read here", "Incidence",
              ((1 / 5_500, VDP.format("Table 1, lower")), (1 / 3_700, "an assumed US value"))),
        Input("mi_share", "CF cases with meconium ileus (diagnosed at birth either way)", 0.17, "share", P, VDP.format("Table 1"), "", "Incidence"),
        Input("sens_irt", "IRT sensitivity (cutoff 60 ug/L)", 0.956, "share", P, VDP.format("Table 1, a French program of 2.7 million"), "", "Tests"),
        Input("sens_dna", "DNA panel sensitivity (at least one mutation)", 0.99, "share", P, VDP.format("Table 1"), "", "Tests"),
        Input("spec_irt", "IRT specificity", 0.9899, "share", P, VDP.format("Table 1 (CHOPIN)"), "", "Tests"),
        Input("screen_positive", "IRT-DNA screen positives (CF and not) per screened", 105 / 145_499, "per birth", C, VDP.format("Figure 1 (CHOPIN counts)"),
              "the mapping of counts to strategies was read from the figure's layout (the extract flags it)", "Tests"),
        Input("carriers", "Carriers found by IRT-DNA per screened", 88 / 185_000, "per birth", C, VDP.format("Table 2 (88 per 185,000)"), "", "Tests"),
        Input("mortality_5", "CF mortality by age 5 and its reduction by screening", (0.06, 0.25), "share", P, VDP.format("Table 1"), "", "Natural history",
              (((0.06, 0.50), VDP.format("Table 1, upper")),)),
        Input("le_cf", "CF life expectancy; age at a childhood death", (45.0, 2.5), "years", E, VDP.format("text p. 3 (45 years)"),
              "AN ESTIMATE for the death's age (deaths by age 5, mid-period); the paper's own gain is 40 life-years (20.5 discounted)", "Natural history"),
        Input("u_cf", "Utility of a life-year with CF", 1.0, "QALY weight", E, VDP.format("Methods (life-years, not QALYs)"),
              "AN ESTIMATE: no CF utility is in any paper in hand; 1.0 counts life-years as the paper does", "Outcomes", ((0.8, "an assumed CF utility"),)),
        Input("genome_sensitivity", "Genome sequencing sensitivity for CF", 0.95, "share", E, COPE.format("p. 8, citing Adhikari 2020"),
              "AN ESTIMATE: CFTR is sequence-level; variant classification and deep intronic variants limit it", "Tests"),
        Input("genome_fp", "Genome sequencing false positives for CF", 5 / 1_979 / 178, "per birth", C, COPE.format("Table 4"),
              "Early Check's allelic false-positive rate spread evenly; GUARDIAN's first 1,000 infants had 11 false positives from one CFTR variant pair "
              "(Ziegler 2025, read through a summarizer)", "Tests"),
        Input("c_irt", "IRT test per baby", _eur(2.28), "USD 2026", D, VDP.format("Table 1"), "NO US FIGURE: " + transfer, "Costs"),
        Input("c_dna", "DNA panel per IRT-positive", _eur(166.0), "USD 2026", D, VDP.format("Table 1"), transfer, "Costs"),
        Input("c_sweat", "Sweat test (1.17 per screen positive)", (_eur(274.0), 1.17), "USD 2026, count", D, VDP.format("Table 1"), transfer, "Costs"),
        Input("c_carrier", "Genetic counseling (50% of couples) and carrier testing (80% of those)", (_eur(515.0), _eur(1_479.0), 0.5, 0.8), "USD 2026, shares", D,
              VDP.format("Table 1 (the shares are assumptions)"), transfer, "Costs"),
        Input("c_clinical", "Clinical diagnosis of a CF case without screening", _eur(9_986.0), "USD 2026", D, VDP.format("Table 1"), transfer, "Costs"),
        Input("non_cf_sweat", "Sweat tests of non-CF children per clinically diagnosed case: without, with screening", (100.0, 50.0), "tests", P, VDP.format("Table 1"),
              "", "Costs"),
        Input("c_organization", "Program organization a year, per 185,000 births", _eur(153_716.0), "USD 2026", D, VDP.format("Table 1"), transfer, "Costs"),
    )


def val(key: str) -> Any:
    return next(i for i in inputs() if i.key == key).value


def arm(name: str, p: dict | None = None, rate: float | None = None) -> dict[str, Any]:
    """One arm per N births: QALYs (life-years at u_cf) and costs relative to a shared lifetime treatment cost (equal in every arm)."""
    p = p or {}
    g = lambda k: p.get(k, val(k))  # noqa: E731
    r = _params.value("discount_rate") if rate is None else rate
    n = N * g("incidence")
    non_mi = n * (1 - g("mi_share"))
    s_m = g("sens_irt") * g("sens_dna")
    s_g = g("genome_sensitivity")
    found_share = {"A0": 0.0, "A1": s_m, "A2": s_g, "A3": 1 - (1 - s_m) * (1 - s_g)}[name]
    found = non_mi * found_share
    m5, red = g("mortality_5")
    le, age_d = g("le_cf")
    gain_per_death = (_mcad.life_years_for(r, le) - _mcad.capped_years(r, age_d)) * g("u_cf")
    deaths = n * m5 - found * m5 * red
    q = found * m5 * red * gain_per_death
    clinical = n - n * g("mi_share") - found                      # diagnosed by symptoms
    sw, k_sw = g("c_sweat")
    gc, ct, s_gc, s_ct = g("c_carrier")
    nsw_none, nsw_screen = g("non_cf_sweat")
    c = clinical * g("c_clinical") + (n - n * g("mi_share")) * (nsw_screen if name != "A0" else nsw_none) * sw
    if name in ("A1", "A3"):
        irt_pos = N * (1 - g("spec_irt")) + n * g("sens_irt")
        c += N * g("c_irt") + irt_pos * g("c_dna") + N * g("screen_positive") * k_sw * sw + N * g("carriers") * (s_gc * gc + s_gc * s_ct * ct)
        c += g("c_organization") * N / 185_000
    fp = (N - n) * g("genome_fp") if name in ("A2", "A3") else 0.0
    # a case only the genome finds is confirmed by a sweat test too (E-348 item 2); a screen-found case's test is in the 1.17 per positive
    genome_only = found - (non_mi * s_m if name in ("A1", "A3") else 0.0)
    c += (fp + genome_only) * k_sw * sw
    # the screen's false positives are its positives less the cases IT found; the genome's are its own (E-348 item 1)
    screen_fp = N * g("screen_positive") - non_mi * s_m if name in ("A1", "A3") else 0.0
    return {"arm": name, "cases": n, "found_by_screening": found, "false_positives": fp + screen_fp,
            "deaths_by_5": deaths, "qalys": q, "life_years_gained_vs_none": q / g("u_cf") if g("u_cf") else 0.0, "cost": c}


compare = _mcad.compare
thresholds = _mcad.thresholds


def vdp_check() -> dict[str, Any]:
    """This tree in van der Ploeg's frame (185,000 births, 3%, EUR 2009 back-converted, life-years) beside his IRT-DNA result."""
    a1, a0 = arm("A1"), arm("A0")
    scale, per_eur = VDP_PRINTED["births"] / N, _currency.to_usd(1.0, "EUR", 2009, country="NLD").value
    ly = (a1["qalys"] - a0["qalys"]) * scale
    dc = (a1["cost"] - a0["cost"]) * scale / per_eur
    return {"life_years_gained": ly, "additional_cost_keur": dc / 1000, "eur_per_ly": dc / ly, "printed": VDP_PRINTED,
            "note": "a consistency check on the paper's tree; the life-years use the engine's survival basis, not the paper's 20.5 discounted"}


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
            "scenarios": scenario_rows(), "vdp": vdp_check(), "inputs": inputs(),
            "not_counted": "the lifetime treatment cost (equal in every arm, the paper's 0% saving), the cost of added life-years, and a CF utility (none in hand)"}


__all__ = ["ARMS", "ARM_NAMES", "LABEL", "PAPERS", "THRESHOLDS", "VDP_PRINTED", "N", "arm", "compare", "inputs", "run", "scenario_rows", "thresholds", "val", "vdp_check"]
