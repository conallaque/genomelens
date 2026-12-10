# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Newborn screening for X-linked adrenoleukodystrophy (X-ALD) in boys: no screening, today's C26:0-lysophosphatidylcholine screen, and
genome sequencing as a third arm, per 100,000 US births, on Bessey 2018's structure (P2.2, 2026-11-30).

Status: used by tools only; not on the production path (`validation/production_reachability.json`).

Layer: L2 economics, program level, beside the other newborn models, with their
rules: provenance labels, flags with the paper in small type, estimates instead of refusals.

THE STRUCTURE (Bessey et al., Orphanet J Rare Dis 2018, Table 1 and Additional files 3 and 4). A boy with X-ALD develops childhood cerebral
ALD (CCALD) with probability c, or the adult forms (AMN, Addison-only or none). The benefit of screening runs through CCALD: a screened
boy is watched (MRI, adrenal tests) and transplanted at the first lesion; an unscreened boy is transplanted early only when a relative is
already known (33%), otherwise his CCALD presents at 7 years, progresses within 1.6 years, and he dies at about 19 (Bessey's untreated mean;
taken from birth, an estimate). After an early transplant (mortality 8%), ALD-DRS 0, 1 and 2 keep a normal life at their utilities and
ALD-DRS 3-4 follows the untreated course (Bessey's rule). The adult forms have the same QALYs in both arms (Bessey models no adrenal-crisis
benefit); screening adds their diagnosis, monitoring and surveillance costs. Health-care sector only: education and social-care packages are
left out (the engine's payer frame); Bessey counts them (NHS and personal social services), so the check against his dominance is a
consistency check, said as such. Girls (heterozygous) are not modeled (Bessey's base case, and Martens removes them by a sex test); their
follow-up is named as not counted. Every life is on the engine's survival basis (`newborn_mcad.capped_years`, `newborn_iem.life_expectancy`).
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
ARM_NAMES = {"A0": "A0: no screening", "A1": "A1: C26:0-LPC screen (today's US screening)", "A2": "A2: genome sequencing in place of the screen",
             "A3": "A3: the screen plus genome sequencing"}
BESSEY = "Bessey A et al. Orphanet J Rare Dis 2018;13:179, {}, PMID 30309370"
MATTESON = "Matteson J et al. Int J Neonatal Screen 2021;7(2):22, abstract, PMID 33920672"
MARTENS = "Martens RC et al. Int J Neonatal Screen 2025;11(3):53, {}, PMID 40700045"
LEE = "Lee S et al. JAMA Netw Open 2020;3(1):e1920356, abstract, PMID 32003821"
COPE = _mcad.COPE
PAPERS = ("Bessey A, Chilcott JB, Leaviss J, et al. Economic impact of screening for X-linked adrenoleukodystrophy within a newborn blood spot screening "
          "program. Orphanet J Rare Dis 2018;13:179. doi:10.1186/s13023-018-0921-4. PMID 30309370.",
          "Matteson J, Sciortino S, Feuchtbaum L, et al. Adrenoleukodystrophy newborn screening in California since 2016: programmatic outcomes and follow-up. Int J Neonatal Screen 2021;7(2):22. doi:10.3390/ijns7020022. PMID 33920672.",
          "Martens RC, Broulikova HM, Engelen M, et al. Cost-effectiveness of newborn screening for X-linked adrenoleukodystrophy in the Netherlands: a health-economic modeling study. Int J Neonatal Screen 2025;11(3):53. "
          "doi:10.3390/ijns11030053. PMID 40700045.",
          _mcad.PAPERS[3])
Input = _mcad.Input
MALE_SHARE = 0.512        # US births that are boys (about 105 boys to 100 girls), an estimate used only to turn a per-male rate into a per-birth one


def _gbp14(x: float) -> float:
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
        Input("prevalence_male", "X-ALD among boys, US, found by screening", 1 / 14_397, "per male birth", P, MATTESON,
              "California, 95 boys in 1,854,631 screened; Bessey's UK synthesis is 1 in 22,361 and Minnesota's first year 1 in 3,878", "Incidence",
              ((1 / 22_361, BESSEY.format("Table 1")), (1 / 3_878, "Wiens 2019, PMID 31074578"))),
        Input("male_share", "Share of births that are boys", MALE_SHARE, "share", E, "the US sex ratio at birth, about 105 boys to 100 girls (no source in hand was read for it)",
              "AN ESTIMATE used only to turn a per-male rate into a per-birth one", "Incidence"),
        Input("p_ccald", "Boys with X-ALD who develop childhood cerebral ALD", 0.53, "share", P, BESSEY.format("Table 1, Dirichlet (18, 11, 5), citing Horn 2013"),
              "clinically ascertained, so likely above the screened rate: Minnesota's screened boys 2 of 32 with cerebral ALD in 5 years (short follow-up)", "Natural history",
              ((0.10, BESSEY.format("scenario 1 (10% CCALD)")), (0.20, BESSEY.format("scenario 1 (20%)")))),
        Input("age_onset", "Age at cerebral presentation; years to progression", (7.0, 1.6), "years", P, BESSEY.format("Table 1, citing Mahmood 2007"), "", "Natural history"),
        Input("le_untreated", "Life expectancy with untreated CCALD", 19.0, "years", E, BESSEY.format("Methods (mean survival 19 years, 16.8 to 21)"),
              "AN ESTIMATE of the reference point: the paper does not say whether the 19 years run from birth or from onset; from birth is used", "Natural history",
              ((26.0, "from onset (7 + 19)"),)),
        Input("p_family", "Unscreened CCALD transplanted early (a relative already known)", 0.33, "share", P, BESSEY.format("Table 1, citing Peters 2004"), "", "Treatment"),
        Input("p_hsct_screen", "Screened CCALD transplanted", 1.0, "share", P, BESSEY.format("Methods (base case; 60% and 80% in scenarios)"), "",
              "Treatment", ((0.8, BESSEY.format("scenario")),)),
        Input("m_hsct", "Transplant mortality", 0.08, "probability", P, BESSEY.format("Table 1, Beta (2, 23), citing Peters 2004"), "", "Treatment"),
        Input("drs", "ALD-DRS after an early transplant: 0, 1, 2, 3-4", (0.62, 0.23, 0.08, 0.08), "shares", P, BESSEY.format("Table 1, Dirichlet (8, 3, 1, 1)"),
              "the printed shares sum to 1.01", "Treatment"),
        Input("utility", "Utility: general population (under 25), ALD-DRS 1, 2, and 3-4 (mean of 3 and 4)", (0.94, 0.639, 0.561, (0.103 + 0.029) / 2), "QALY weight", C,
              BESSEY.format("Additional file 3 (EQ-5D-5L decrements on UK norms)"), "ALD-DRS 3-4 is the mean of the two printed values", "Outcomes"),
        Input("screen_fp", "Screen positives that are not X-ALD boys (single tier)", 5.7e-5, "per birth", P, LEE,
              "North Carolina, single tier; Pennsylvania's two tiers had 2 false positives in 4 years; California found 147 boys with an ABCD1 variant of uncertain "
              "significance (41% of positives), whose surveillance is the largest hidden cost", "Tests", ((0.0, "a two-tier program"),)),
        Input("screen_sensitivity", "Screen sensitivity", 0.995, "share", P, BESSEY.format("Table 1 (assumption; studies showed 100%)"), "", "Tests"),
        Input("genome_sensitivity", "Genome sequencing sensitivity for X-ALD (ABCD1)", 0.95, "share", E, COPE.format("p. 8, citing Adhikari 2020 (exome 88% for inborn errors)"),
              "AN ESTIMATE: ABCD1 is hemizygous in boys and sequence-level; its pseudogene fragments complicate short reads", "Tests", ((0.88, "the inborn-error average"),)),
        Input("genome_fp", "Genome sequencing false positives for X-ALD", 5 / 1_979 / 178, "per birth", C, COPE.format("Table 4"),
              "Early Check's allelic false-positive rate spread evenly over its 178 gene-condition pairs; variants of uncertain significance are not reported", "Tests"),
        Input("c_screen", "Screen per newborn (added to the existing MS/MS run)", _gbp14(0.50), "USD 2026 per birth", D, BESSEY.format("Additional file 4 (GBP 0.50)"),
              "NO US FIGURE: " + transfer + "; Martens's Dutch screen is EUR 2.21 a child", "Costs", ((_currency.to_usd(2.21, "EUR", 2022, country="NLD").value, MARTENS.format("Table 1")),)),
        Input("c_diag_screen", "Diagnosis of a screen-positive boy", _gbp14(4_735.0), "USD 2026", D, BESSEY.format("Additional file 4"), transfer, "Costs"),
        Input("c_diag_symptomatic", "Diagnosis of a boy found by symptoms", _gbp14(5_923.0), "USD 2026", D, BESSEY.format("Additional file 4"), transfer, "Costs"),
        Input("c_monitor", "Monitoring a year, child and adult (endocrinology, neurology, metabolic)", (_gbp14(1_895.0), _gbp14(1_175.0)), "USD 2026 a year", D,
              BESSEY.format("Additional file 4"), transfer, "Costs"),
        Input("c_surveillance", "Surveillance a year by age: 0.5-2.5, 3-10, 10-18 years (MRI and adrenal tests)", (_gbp14(186.0), _gbp14(451.0), _gbp14(194.0)),
              "USD 2026 a year", D, BESSEY.format("Additional file 4"), transfer, "Costs"),
        Input("c_hsct", "A pediatric transplant (with two post-transplant MRIs)", _gbp14(98_147.0), "USD 2026", D, BESSEY.format("Additional file 4"),
              transfer + "; its components weight to GBP 97,741, not the printed 98,147", "Costs"),
        Input("c_ccald_year", "CCALD health care a year: mild/moderate, moderate/severe (child)", (_gbp14(5_436.0), _gbp14(17_621.0)), "USD 2026 a year", D,
              BESSEY.format("Additional file 4"), transfer + "; social care and education (about GBP 11,000 to 113,000 a year) are left out", "Costs"),
    )


def val(key: str) -> Any:
    return next(i for i in inputs() if i.key == key).value


def _L(r: float, a: float) -> float:
    return _mcad.capped_years(r, a)


def _untreated(p: dict, r: float) -> tuple[float, float]:
    """QALYs and health-care cost of an untreated CCALD course from birth."""
    g = lambda k: p.get(k, val(k))  # noqa: E731
    onset, prog = g("age_onset")
    le = _mcad.cap_for_life_expectancy(g("le_untreated"))     # the age at which the untreated life ends, so its life expectancy is the stated one
    u0, _u1, u2, u34 = g("utility")
    q = u0 * _L(r, onset) + u2 * (_L(r, onset + prog) - _L(r, onset)) + u34 * (_L(r, le) - _L(r, onset + prog))
    mild, severe = g("c_ccald_year")
    c = mild * (_L(r, onset + prog) - _L(r, onset)) + severe * (_L(r, le) - _L(r, onset + prog)) + g("c_diag_symptomatic") * (1 + r) ** -onset
    return q, c


def _transplanted(p: dict, r: float) -> tuple[float, float]:
    """QALYs and cost of an early transplant at the first lesion (at the onset age), by ALD-DRS outcome."""
    g = lambda k: p.get(k, val(k))  # noqa: E731
    onset, _prog = g("age_onset")
    u0, u1, u2, _u34 = g("utility")
    d0, d1, d2, d34 = g("drs")
    tot = d0 + d1 + d2 + d34
    m = g("m_hsct")
    full, pre = _iem.life_expectancy(r), _L(r, onset)
    q_untr, c_untr = _untreated(p, r)
    ok = d0 + d1 + d2                     # the DRS 0-2 outcome is normalized over DRS 0-2 only: the 3-4 share enters once, below (E-345)
    # every outcome ALD-DRS 3-4 (an edge draw): the DRS 0-2 branch has no weight, so it takes no value (E-347)
    q_ok = pre * u0 + (full - pre) * (d0 * u0 + d1 * u1 + d2 * u2) / ok if ok > 0 else 0.0
    c_ok = (full - pre) * ((d1 + d2) / ok) * g("c_ccald_year")[0] if ok > 0 else 0.0
    w34 = d34 / tot                       # ALD-DRS 3-4 follows the untreated course (Bessey's rule); a transplant death is at the onset age
    q = (1 - m) * ((1 - w34) * q_ok + w34 * q_untr) + m * u0 * pre
    c = g("c_hsct") * (1 + r) ** -onset + (1 - m) * ((1 - w34) * c_ok + w34 * c_untr)
    return q, c


def _screened_watch(p: dict, r: float, ccald: bool) -> float:
    """Diagnosis at birth, monitoring for life, and surveillance to 18 (to the onset age for a CCALD boy), for a screen-found boy."""
    g = lambda k: p.get(k, val(k))  # noqa: E731
    child, adult = g("c_monitor")
    s1, s2, s3 = g("c_surveillance")
    end = g("age_onset")[0] if ccald else 18.0
    surv = s1 * (_L(r, min(2.5, end)) - _L(r, 0.5)) + s2 * max(_L(r, min(10.0, end)) - _L(r, 3.0), 0.0) + s3 * max(_L(r, min(18.0, end)) - _L(r, 10.0), 0.0)
    life = _iem.life_expectancy(r)
    mon = child * _L(r, 18.0) + adult * (life - _L(r, 18.0))
    return g("c_diag_screen") + surv + mon


def case(route: str, p: dict | None = None, rate: float | None = None) -> dict[str, float]:
    """One boy with X-ALD by route ('screen' or 'none'): discounted QALYs and health-care costs, the adult forms' QALYs equal in both."""
    p = p or {}
    g = lambda k: p.get(k, val(k))  # noqa: E731
    r = _params.value("discount_rate") if rate is None else rate
    c_cc = g("p_ccald")
    q_u, c_u = _untreated(p, r)
    q_t, c_t = _transplanted(p, r)
    adult_q = _iem.life_expectancy(r) * g("utility")[0]
    if route == "screen":
        h = g("p_hsct_screen")
        q_cc, cost_cc = h * q_t + (1 - h) * q_u, h * c_t + (1 - h) * c_u + _screened_watch(p, r, True)
        cost_adult = _screened_watch(p, r, False)
    else:
        f = g("p_family")
        q_cc, cost_cc = f * q_t + (1 - f) * q_u, f * c_t + (1 - f) * c_u
        cost_adult = 0.0
    return {"qalys": c_cc * q_cc + (1 - c_cc) * adult_q, "cost": c_cc * cost_cc + (1 - c_cc) * cost_adult, "qalys_ccald": q_cc}


def arm(name: str, p: dict | None = None) -> dict[str, Any]:
    p = p or {}
    g = lambda k: p.get(k, val(k))  # noqa: E731
    n = N * g("male_share") * g("prevalence_male")
    s_s, s_g = g("screen_sensitivity"), g("genome_sensitivity")
    found = {"A0": 0.0, "A1": s_s, "A2": s_g, "A3": 1 - (1 - s_s) * (1 - s_g)}[name]
    scr, none = case("screen", p), case("none", p)
    fp = (N - n) * {"A0": 0.0, "A1": g("screen_fp"), "A2": g("genome_fp"), "A3": g("screen_fp") + g("genome_fp")}[name]
    test = N * g("c_screen") if name in ("A1", "A3") else 0.0
    q = n * (found * scr["qalys"] + (1 - found) * none["qalys"])
    c = n * (found * scr["cost"] + (1 - found) * none["cost"]) + fp * g("c_diag_screen") + test
    return {"arm": name, "cases": n, "found_by_screening": n * found, "false_positives": fp, "qalys": q, "cost_test": test, "cost": c}


compare = _mcad.compare
thresholds = _mcad.thresholds

BESSEY_PRINTED = {"boys_found_per_year": 18.3, "ccald_per_year": 9.7, "incremental_cost_gbp": -3_040_000.0, "qalys_gained": 82, "births": 400_308,
                  "icer_10pct_ccald_gbp": 13_600.0, "disbenefit_threshold_qaly": 0.40}
MARTENS_PRINTED = {"icer_eur_per_qaly": 34_084.0, "qaly_per_case": 1.7, "horizon_years": 18}


def bessey_check() -> dict[str, Any]:
    """Bessey's printed per-year results beside this model at his 3.5%, his incidence and 400,308 births, QALYs only (his costs include social care
    and education, left out here, so his dominance is not expected): a consistency check, not a reproduction."""
    p = {"prevalence_male": 1 / 22_361, "male_share": 1.0}
    a1, a0 = arm("A1", p), arm("A0", p)
    scale = BESSEY_PRINTED["births"] / N
    return {"rate": val("discount_rate"), "boys": a1["cases"] * scale, "qalys_gained": (a1["qalys"] - a0["qalys"]) * scale, "printed": BESSEY_PRINTED,
            "note": "consistency only: at the engine's 3% (Bessey 3.5%), health-care sector only (Bessey adds social care and education)"}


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
            "scenarios": scenario_rows(), "bessey": bessey_check(), "martens": MARTENS_PRINTED, "inputs": inputs(),
            "not_counted": "heterozygous girls and their follow-up; boys with a variant of uncertain significance under surveillance; adrenal-crisis benefit; AMN after a transplant"}


__all__ = [
    "ARMS",
    "ARM_NAMES",
    "BESSEY_PRINTED",
    "LABEL",
    "MARTENS_PRINTED",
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
