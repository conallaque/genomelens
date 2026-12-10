# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Newborn screening for medium-chain acyl-CoA dehydrogenase (MCAD) deficiency: no screening, today's tandem mass spectrometry (MS/MS), and
genome sequencing as a third arm, per 100,000 US births; and Hamers 2012 reproduced (P2.1, the project's route 2, 2026-11-30).

Status: used by tools only; not on the production path (`validation/production_reachability.json`).

Layer: L2 economics, program level, beside `newborn_iem.py` (MSUD), whose structure
it follows: published figures, each with its provenance label (`core.provenance_labels`), a flag where it is uncertain and its paper in small
type, estimates in place of refusals (the project's rule of 2026-11-29). It reads no genome and no run, and `econ/` never imports it.

THE TREE (Hamers et al., BMC Pediatr 2012;12:60, Table 1 and Fig. 1, the structure every MCAD analysis shares). A case either dies in the
first days of life, before any screening result can act (p_ed), or survives them. A survivor has a metabolic crisis with probability c_d
by route d: c_none = 0.67 without screening, c_screen = 0.67 x (1 - 0.75) when found by screening (Hamers' "effectiveness of screening to
prevent metabolic crisis", from Wilcken's relative risk of 0.26). After a crisis: death (0.20), severe neurological sequelae (0.05), mild
sequelae (0.05), or full recovery (the rest). A survivor with no crisis lives a normal life.

    per case, route d:  P(death) = p_ed + (1 - p_ed) c_d d_c      P(severe) = (1 - p_ed) c_d s      P(mild) = (1 - p_ed) c_d m
    QALY_d = (1 - p_ed) [ c_d (d_c Lc + s u_s Ls + m u_m Lm + r u_t Ln) + (1 - c_d) u_d Ln ]
with Ln the discounted life expectancy at birth on the engine's survival basis (the SSA 2023 period table, both sexes, the trapezoid with
the e_x tail: `newborn_iem.life_expectancy`, the same L(r) as the MSUD model), Ls and Lm the same curve cut where its undiscounted life
expectancy equals Ln's less 25 and 11 years (HAMERS' METHOD: he took the Californian reductions for severe and mild mental retardation), Lc the
discounted years to the crisis at age 1.2, u the utilities, and u_d the utility of a child with no crisis on route d: a screened child is
diagnosed and treated (u_t), an unscreened child with no crisis is never diagnosed (1.0). u_t is 1.0 (Hamers) or 0.92 (Autti-Ramo's 16D
value for a screened, treated child), the project's sensitivity choice; it applies to EVERY diagnosed, treated child in both arms.

THE ARMS (per 100,000 births). A0 no screening; A1 MS/MS (sensitivity 1, Venditti's specificity); A2 genome sequencing in place of MS/MS for
MCAD (a flagged sensitivity; its result at day 35 to 38, after the neonatal deaths and, on Hamers' timing, before the crises); A3 MS/MS plus
genome sequencing, refer if either is positive. A genome's price per birth is not in any paper in hand: each genomic arm is given the price
at which it breaks even (a calculated value), at the registry's willingness to pay and the project's four thresholds; MS/MS is given its own
threshold test price the same way.

THE REPRODUCTION (`hamers_check`). Hamers' own frame (EUR 2010, 4%, his fixed life expectancies 81, 56, 70 and 1.2 years, end-of-year
discounting, 821,000 births). His printed outcomes (5.47 deaths averted, 1.37 and 1.37 sequelae prevented, 128 LYs and the 138.25 QALYs his
EUR 18,033 implies) are reproduced if the early deaths stay in the pool at risk of a crisis; his printed testing cost (EUR 3,187,660) only
if they leave it before testing (Lane E's check, E-344). That is
the paper's inconsistency, shown, not resolved; the US arms use the coherent reading (a neonatal death is never at risk of a later crisis).
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from functools import cache
from typing import Any

from core import provenance_labels as pl
from econ.lifetime import survival as _survival
from econ.parameters import currency as _currency
from econ.parameters import params as _params
from econ.program import newborn_iem as _iem

LABEL = "Research model: published figures, flagged where uncertain, each with its provenance label; not a finding about any person"
N = 100_000
THRESHOLDS = _iem.THRESHOLDS
ARMS = ("A0", "A1", "A2", "A3")
ARM_NAMES = {"A0": "A0: no screening", "A1": "A1: MS/MS (today's US screening)", "A2": "A2: genome sequencing in place of MS/MS for MCAD",
             "A3": "A3: MS/MS plus genome sequencing, refer if either is positive"}
GENOMIC_ARMS = ("A2", "A3")

HAMERS = "Hamers FF, Rumeau-Pichon C. BMC Pediatr 2012;12:60, {}, PMID 22681855"
VENDITTI = "Venditti LN et al. Pediatrics 2003;112(5):1005-1015, {}, PMID 14595039 (owner-attested copy)"
AUTTI = "Autti-Ramo I et al. Acta Paediatr 2005;94(8):1126-1136, {}, PMID 16188860 (owner-attested copy)"
COPE = "Cope HL et al. Nat Med 2025;31:3762-3771, {}, doi:10.1038/s41591-025-03945-8 (owner-attested copy)"
KENNEDY = "Kennedy S et al. BMC Pediatr 2010;10:82, abstract, PMID 21083904"
PAPERS = (
    "Hamers FF, Rumeau-Pichon C. Cost-effectiveness analysis of universal newborn screening for medium chain acyl-CoA dehydrogenase deficiency in France. "
    "BMC Pediatr 2012;12:60. doi:10.1186/1471-2431-12-60. PMID 22681855.",
    "Venditti LN, Venditti CP, Berry GT, et al. Newborn screening by tandem mass spectrometry for medium-chain acyl-CoA dehydrogenase deficiency: a "
    "cost-effectiveness analysis. Pediatrics 2003;112(5):1005-1015. doi:10.1542/peds.112.5.1005. PMID 14595039.",
    "Autti-Ramo I, Makela M, Sintonen H, et al. Expanding screening for rare metabolic disease in the newborn: an analysis of costs, effect and ethical "
    "consequences for decision-making in Finland. Acta Paediatr 2005;94(8):1126-1136. doi:10.1111/j.1651-2227.2005.tb02056.x.",
    "Cope HL, Jalazo ER, Berg JS, et al. Feasibility and clinical utility of expanded genomic newborn screening in the Early Check program. Nat Med "
    "2025;31:3762-3771. doi:10.1038/s41591-025-03945-8.",
    "Kennedy S, Potter BK, Wilson K, et al. The first three years of screening for medium chain acyl-CoA dehydrogenase deficiency (MCADD) by newborn "
    "screening Ontario. BMC Pediatr 2010;10:82. doi:10.1186/1471-2431-10-82. PMID 21083904.",
)


@dataclass(frozen=True)
class Input:
    """One input: its value, its provenance label (`core.provenance_labels`), the paper in small type, and the flag in words where it is
    uncertain. `scenarios` are the values the page shows beside the base (each with its source), never a hidden alternative."""
    key: str
    label: str
    value: Any
    unit: str
    provenance: str
    cite: str
    flag: str = ""
    section: str = ""
    scenarios: tuple = ()


def _usd2001(amount: float) -> float:
    """2001 US dollars in 2026 dollars by CPI-U medical care, the engine's one index (`data/econ/currency_conversion.json`, 1990 on since P2.0),
    through `pediatric_models.cost_factor`."""
    from econ.research import pediatric_models as _pm
    return round(amount * _pm.cost_factor(2001), 2)


def _eur2010(amount: float) -> _currency.Converted:
    return _currency.to_usd(amount, "EUR", 2010, country="FRA")


@cache
def inputs() -> tuple[Input, ...]:
    """Every input of the US model, in the order the page prints them."""
    P, D, C, E = pl.PUBLISHED, pl.DERIVED_FROM_PUBLISHED, pl.CALCULATED_FROM_PUBLISHED, pl.ESTIMATED
    crisis = _eur2010(2_770.0)
    severe, mild, consult, carnitine = _eur2010(21_000.0), _eur2010(6_000.0), _eur2010(888.0), _eur2010(6_065.0)
    restated = "restated from 2001 to 2026 US dollars by CPI-U medical care (BLS CUUR0000SAM, the engine's one index)"
    return (
        Input("births", "Births every count is per", N, "births", E, "", "a convention: the model is linear in it", "Frame"),
        Input("wtp", "Willingness to pay per QALY", _params.value("wtp_per_qaly"), "USD per QALY, 2026", D, "registry `wtp_per_qaly`, decision D-038", "", "Frame"),
        Input("discount_rate", "Discount rate for costs and QALYs", _params.value("discount_rate"), "per year", D, "registry `discount_rate`",
              "Hamers discounts at 4%, Venditti at 3%", "Frame"),
        # ── incidence and tests ──
        Input("incidence", "MCAD deficiency at birth, US", 1 / 15_000, "per birth", P, VENDITTI.format("Table 1, p. 1008"),
              "1 in 15,000 is Venditti's base and Grosse's US screening range (1 in 15,000 to 20,000); Venditti varies it from 1 in 10,000 to 1 in 50,000",
              "Incidence", ((1 / 10_000, "Venditti's low end"), (1 / 20_000, "Grosse 2006, abstract"))),
        Input("msms_sensitivity", "MS/MS sensitivity", 1.0, "share", P, HAMERS.format("Table 1") + "; " + VENDITTI.format("Table 1"),
              "every model assumes it; the neonatal deaths before a result are the effective misses", "Tests", ((0.95, "Venditti's low end"),)),
        Input("msms_specificity", "MS/MS specificity", 0.999996774, "share", P, VENDITTI.format("Table 1, p. 1008"),
              "0.32 false positives per 100,000 (Neo Gen, US); Ontario counted 8.2 per 100,000 and Hamers uses 20: a US program rate is not in hand",
              "Tests", ((1 - 8.2e-5, "Ontario, 36 unaffected of 439,000: " + KENNEDY), (0.9998, HAMERS.format("Table 1")))),
        Input("genome_sensitivity", "Genome sequencing sensitivity for MCAD", 0.88, "share", E, COPE.format("p. 8, citing Adhikari 2020 (exome, inborn errors, 88% against 99% for MS/MS)"),
              "AN ESTIMATE from a published whole-group figure: exome sequencing of inborn errors, not MCAD; Bick 2024 found 80.3% across 635 newborns with inborn errors, "
              "lower in Black participants (also cited by Cope); no screening cohort prints a per-condition genome sensitivity", "Tests",
              ((0.803, COPE.format("p. 8, citing Bick 2024")), (0.95, "an assumed upper value"))),
        Input("genome_fp", "Genome sequencing false positives for MCAD", 5 / 1_979 / 178, "per birth", C, COPE.format("Table 4, p. 7"),
              "Early Check's 5 allelic false positives in 1,979 newborns, spread evenly over its 178 gene-condition pairs (1.42 per 100,000): an even spread is an assumption",
              "Tests", ((0.0, "none: a pipeline that reports only two pathogenic variants in trans"),)),
        # ── the tree (Hamers Table 1) ──
        Input("p_early_death", "Death in the first days of life, before a result can act (both arms)", 0.02, "probability", P, HAMERS.format("Table 1"),
              "Hamers' footnote gives 2% with screening and 5% without (clinicians know the disease better); 2% is used in both arms here, the coherent reading of his tree",
              "Tree", ((0.05, HAMERS.format("Table 3, risk of death within 72 hours")),)),
        Input("p_crisis", "Metabolic crisis without screening", 0.67, "probability", P, HAMERS.format("Table 1, citing ref 37"),
              "Venditti's first-year coma risk is 0.64 and 25% stay asymptomatic", "Tree", ((0.75, HAMERS.format("Table 1 range")), (0.64, VENDITTI.format("Table 1")))),
        Input("screen_effect", "Screening's relative reduction in the risk of a crisis", 0.75, "share", P, HAMERS.format("Table 1, citing Wilcken 2007 (relative risk 0.26)"),
              "", "Tree", ((0.50, HAMERS.format("Table 1 range")),)),
        Input("p_death_crisis", "Death after a crisis", 0.20, "probability", P, HAMERS.format("Table 1 (pooled)"),
              "range 0.10 to 0.30 (Table 3 prints 0.01 to 0.03, an apparent typo)", "Tree", ((0.10, "Hamers' range"), (0.30, "Hamers' range"))),
        Input("p_severe", "Severe neurological sequelae after a crisis", 0.05, "probability", P, HAMERS.format("Table 1"), "", "Tree"),
        Input("p_mild", "Mild neurological sequelae after a crisis", 0.05, "probability", P, HAMERS.format("Table 1"), "", "Tree"),
        Input("age_crisis", "Age at the crisis (and at death after one)", 1.2, "years", P, HAMERS.format("Methods, citing ref 46"), "", "Tree"),
        Input("le_loss", "Life expectancy lost with severe and with mild sequelae", (25.0, 11.0), "years", P, HAMERS.format("Methods, from a Californian study (ref 47)"),
              "Hamers' method: the reductions for severe and for mild or moderate mental retardation (76 to 51 and to 65), applied here as a cap on the SSA survival curve", "Tree"),
        # ── utilities ──
        Input("u_severe", "Utility with severe sequelae", 0.76, "QALY weight", P, AUTTI.format("Table VI (16D, expert estimates)") + "; " + HAMERS.format("Table 1"),
              "expert-rated 16D weights, not patient-reported", "Utilities", ((0.50, "Hamers' range"),)),
        Input("u_mild", "Utility with mild sequelae", 0.89, "QALY weight", P, AUTTI.format("Table VI (16D)") + "; " + HAMERS.format("Table 1"), "", "Utilities",
              ((0.92, "Hamers' range"),)),
        Input("u_treated", "Utility of a diagnosed, treated child with no sequelae (both arms)", 1.0, "QALY weight", P, HAMERS.format("Table 1"),
              "THE OWNER'S SENSITIVITY CHOICE: Autti-Ramo's 16D gives a screened, treated child 0.92 (Venditti 0.99); applied to every diagnosed, treated child in both arms, "
              "so screening pays it for the children who would never have had a crisis", "Utilities", ((0.92, AUTTI.format("Table VI")), (0.99, VENDITTI.format("Table 1")))),
        Input("fp_disutility", "QALY loss after a false-positive result", 0.0, "QALYs per false positive", P, HAMERS.format("Methods") + "; " + VENDITTI.format("Table 1"),
              "both papers apply none in the base case; Venditti's sensitivity is -0.03 annualized for 3 months", "Utilities", ((0.0075, VENDITTI.format("Table 1, -0.03 x 3/12")),)),
        # ── costs, 2026 USD ──
        Input("c_test", "MS/MS screening and follow-up cost for MCAD per newborn", _usd2001(4.0), "USD 2026 per birth", D, VENDITTI.format("Table 1, $4 (2001)"),
              "US state programs (Pennsylvania, Wisconsin, Massachusetts and Maine), " + restated + "; MCAD rides on an existing MS/MS run, so the marginal cost may be lower "
              "(Insinga 2002: cost-effective while under $13.05 a test)", "Costs", ((_usd2001(1.0), "Venditti's low end"), (_usd2001(20.0), "Venditti's high end"))),
        Input("c_confirm", "Confirmatory evaluation of a screen positive (true or false), and the diagnosis of a clinically found case", _usd2001(2_120.0), "USD 2026", D,
              VENDITTI.format("Table 1, $2,120 (2001)"), restated + "; applying it to a clinical diagnosis is Hamers' assumption (same work-up)", "Costs"),
        Input("c_crisis", "One metabolic-crisis admission", crisis.value, "USD 2026", D, HAMERS.format("Table 1, EUR 2,770 (PMSI weighted DRG fee)"),
              "NO US FIGURE: Venditti prints no admission cost; " + crisis.label, "Costs"),
        Input("c_severe", "Care with severe sequelae, a year", severe.value, "USD 2026 a year", D, HAMERS.format("Table 1, EUR 21,000 (French claims median)"),
              "a transfer: " + severe.label + "; Venditti's US figure, $1,914 a year in 2001 dollars from CDC cerebral-palsy costs (" + f"${_usd2001(1_914.0):,.0f}" + " in 2026), "
              "is below the French mild-sequelae cost, so the two French figures are used together for coherence", "Costs",
              ((_usd2001(1_914.0), VENDITTI.format("Table 1")), (_eur2010(150_000.0).value, "Hamers' high end"))),
        Input("c_mild", "Care with mild sequelae, a year", mild.value, "USD 2026 a year", D, HAMERS.format("Table 1, EUR 6,000"), "a transfer, no US figure: " + mild.label, "Costs"),
        Input("c_manage", "Consultations of a diagnosed child, lifetime", consult.value, "USD 2026", D, HAMERS.format("Table 1, EUR 888 discounted over life"),
              "a transfer: " + consult.label + "; Hamers' lump sum is discounted at 4% and his schedule does not reproduce it", "Costs"),
        Input("c_carnitine", "L-carnitine for a diagnosed child to age 18", 0.0, "USD 2026", P, VENDITTI.format("Table 1 (US practice: no carnitine when well)"),
              "Hamers treats 50% (EUR 6,065 discounted to 18)", "Costs", ((carnitine.value, HAMERS.format("Table 1, EUR 6,065")),)),
        # ── timing ──
        Input("genome_turnaround", "Genome sequencing result, days after birth (median, positive results)", 38, "days", P, COPE.format("Table 2, p. 4 (range 24 to 82)"),
              "a research program's consent-to-result time", "Timing"),
        Input("crisis_before_genome", "Share of crises before a genome result arrives (after the first days)", 0.0, "share", E, HAMERS.format("Methods: every crisis at 1.2 years"),
              "Hamers' timing puts no crisis between the first days and day 38; a share before the result is shown as a scenario", "Timing", ((0.10, "an assumed share"),)),
    )


def val(key: str) -> Any:
    """The value of one input, by key."""
    return next(i for i in inputs() if i.key == key).value


# ── survival: the engine's basis, capped where Hamers shortens a life ─────────────────────────────────────────────────────────────────────

@cache
def life_expectancy_undiscounted() -> float:
    """The SSA 2023 life expectancy at birth, both sexes equally weighted (the engine's basis)."""
    return _iem.life_expectancy(0.0)


@cache
def capped_years(rate: float, cap: float) -> float:
    """Discounted person-years from birth to age `cap` on the SSA survival curve (the trapezoid of S(t)/(1+r)^t, both sexes equally weighted),
    with the last part-year taken in proportion; no tail beyond the cap."""
    total = 0.0
    for sex in ("Male", "Female"):
        v = _survival.survival_curve(0, sex).values
        g = [s / (1.0 + rate) ** t for t, s in enumerate(v)]
        whole = math.floor(cap)
        total += sum((g[t] + g[t + 1]) / 2.0 for t in range(min(whole, len(g) - 1)))
        if whole < len(g) - 1:
            total += (cap - whole) * (g[whole] + g[whole + 1]) / 2.0
    return total / 2.0


@cache
def cap_for_life_expectancy(le: float) -> float:
    """The age cap at which the SSA curve's undiscounted life expectancy at birth equals `le` (E-344 item 3: a state's life expectancy is a
    life expectancy, not an age it is cut at); bisection on `capped_years(0, cap)`."""
    lo, hi = 0.0, 120.0
    for _ in range(80):
        mid = (lo + hi) / 2.0
        lo, hi = (mid, hi) if capped_years(0.0, mid) < le else (lo, mid)
    return (lo + hi) / 2.0


def life_years_for(rate: float, le: float) -> float:
    """Discounted life years from birth of a state whose undiscounted life expectancy is `le`, on the SSA curve."""
    return capped_years(rate, cap_for_life_expectancy(le))


def years(state: str, rate: float | None = None, p: dict | None = None) -> float:
    """The discounted life years of a state from birth: 'normal' (L(r), the engine's), 'severe' and 'mild' (capped at the life expectancy less
    Hamers' 25 or 11 years), 'crisis_death' (to age 1.2)."""
    r = _params.value("discount_rate") if rate is None else rate
    if state == "normal":
        return _iem.life_expectancy(r)
    if state == "crisis_death":
        return capped_years(r, (p or {}).get("age_crisis", val("age_crisis")))
    loss_s, loss_m = (p or {}).get("le_loss", val("le_loss"))
    return life_years_for(r, life_expectancy_undiscounted() - (loss_s if state == "severe" else loss_m))


# ── one case, by route ────────────────────────────────────────────────────────────────────────────────────────────────────────────────────

def crisis_probability(route: str, p: dict | None = None) -> float:
    p = p or {}
    c = p.get("p_crisis", val("p_crisis"))
    return c if route in ("none", "late") else c * (1.0 - p.get("screen_effect", val("screen_effect")))


def case_outcome(route: str, p: dict | None = None, rate: float | None = None) -> dict[str, float]:
    """One case's probabilities, discounted QALYs and discounted costs by route: 'screen', 'none', or 'late' (found by a genome whose result
    came after a crisis: the unscreened crisis risk, but diagnosed, confirmed and managed like a screened child; E-344 item 2); `p` overrides
    inputs by key."""
    p = p or {}
    g = lambda k: p.get(k, val(k))  # noqa: E731
    r = _params.value("discount_rate") if rate is None else rate
    ped, c = g("p_early_death"), crisis_probability(route, p)
    dc, s, m = g("p_death_crisis"), g("p_severe"), g("p_mild")
    rec = 1.0 - dc - s - m
    ln, lc, ls, lm = (years(s_, r, p) for s_ in ("normal", "crisis_death", "severe", "mild"))
    ut = g("u_treated")
    found = route in ("screen", "late")
    u_nocrisis = ut if found else 1.0
    alive = 1.0 - ped
    qaly = alive * (c * (dc * lc + s * g("u_severe") * ls + m * g("u_mild") * lm + rec * ut * ln) + (1.0 - c) * u_nocrisis * ln)
    lys = alive * (c * (dc * lc + s * ls + m * lm + rec * ln) + (1.0 - c) * ln)
    # costs: diagnosis (every screened survivor is confirmed; an unscreened child is diagnosed at its crisis), management of a diagnosed child,
    # the crisis admission, and the sequelae's yearly care from the crisis to the end of the capped life
    diagnosed = alive if found else alive * c * (1.0 - dc)
    t0 = 1.0 / (1.0 + r) ** g("age_crisis")
    crisis_cost = alive * c * g("c_crisis") * t0
    seq_cost = alive * c * (s * g("c_severe") * (ls - lc) + m * g("c_mild") * (lm - lc))
    confirm = (alive if found else 0.0) * g("c_confirm") + (0.0 if found else alive * c * (1.0 - dc) * g("c_confirm") * t0)
    manage = diagnosed * (g("c_manage") + g("c_carnitine"))
    return {"p_death": ped + alive * c * dc, "p_severe": alive * c * s, "p_mild": alive * c * m, "p_crisis": alive * c, "qalys": qaly, "life_years": lys,
            "cost_confirm": confirm, "cost_manage": manage, "cost_crisis": crisis_cost, "cost_sequelae": seq_cost,
            "cost": confirm + manage + crisis_cost + seq_cost, "diagnosed": diagnosed}


# ── the arms, per N births ────────────────────────────────────────────────────────────────────────────────────────────────────────────────

def arm(name: str, p: dict | None = None, rate: float | None = None) -> dict[str, Any]:
    """One arm per N births: cases, outcomes, false positives, QALYs and costs (the screening test's own cost apart, and the genome's price
    left out: it is the break-even of `thresholds`)."""
    p = p or {}
    g = lambda k: p.get(k, val(k))  # noqa: E731
    n = N * g("incidence")
    unaffected = N - n
    s_m, s_g, late = g("msms_sensitivity"), g("genome_sensitivity"), g("crisis_before_genome")
    # (share, route): MS/MS finds on time; a genome-found child whose crisis came before the day-38 result takes the 'late' route
    parts = {"A0": (), "A1": ((s_m, "screen"),), "A2": ((s_g * (1 - late), "screen"), (s_g * late, "late")),
             "A3": ((s_m, "screen"), ((1 - s_m) * s_g * (1 - late), "screen"), ((1 - s_m) * s_g * late, "late"))}[name]
    found = sum(f for f, _ in parts)
    fp_rate = {"A0": 0.0, "A1": 1.0 - g("msms_specificity"), "A2": g("genome_fp"), "A3": (1.0 - g("msms_specificity")) + g("genome_fp")}[name]
    fp = unaffected * fp_rate
    out = {r: case_outcome(r, p, rate) for r in ("screen", "none", "late")}
    shares = [*parts, (1.0 - found, "none")]
    mix = {k: n * sum(f * out[r][k] for f, r in shares) for k in out["screen"]}
    test_cost = N * g("c_test") if name in ("A1", "A3") else 0.0
    fp_cost = fp * g("c_confirm")
    qalys = mix["qalys"] - fp * g("fp_disutility")
    return {"arm": name, "cases": n, "found_by_screening": n * found, "false_positives": fp, "deaths": mix["p_death"], "severe": mix["p_severe"],
            "mild": mix["p_mild"], "crises": mix["p_crisis"], "qalys": qalys, "life_years": mix["life_years"], "cost_care": mix["cost"], "cost_fp": fp_cost,
            "cost_test": test_cost, "cost": mix["cost"] + fp_cost + test_cost}


def thresholds(delta_q: float, delta_c: float) -> dict[str, dict[str, float]]:
    """At the registry's lambda and the project's four: NMB = lambda x DQ - DC and the price per birth at which it is zero (NMB / N)."""
    out = {}
    for name, lam in (("base", val("wtp")), *((f"{int(t):d}", t) for t in THRESHOLDS)):
        nmb = lam * delta_q - delta_c
        out[name] = {"lambda": lam, "nmb": nmb, "price_per_birth": nmb / N}
    return out


def compare(a: dict, b: dict) -> dict[str, Any]:
    """`a` against `b`: the differences, the ICER and its quadrant, and the break-even price per birth of what `a` adds."""
    dq, dc = a["qalys"] - b["qalys"], a["cost"] - b["cost"]
    return {"vs": b["arm"], "delta_qalys": dq, "delta_cost": dc, "delta_deaths": (a["deaths"] - b["deaths"]) if "deaths" in a and "deaths" in b else None, "delta_false_positives": a["false_positives"] - b["false_positives"],
            "icer": _iem.cost_effectiveness(dq, dc), "thresholds": thresholds(dq, dc)}


def msms_threshold_price(p: dict | None = None) -> dict[str, float]:
    """The most MS/MS screening for MCAD could cost per birth and still break even against no screening: (lambda x DQ - DC before the test) / N."""
    a1, a0 = arm("A1", p), arm("A0", p)
    dq, dc = a1["qalys"] - a0["qalys"], (a1["cost"] - a1["cost_test"]) - a0["cost"]
    return {name: t["price_per_birth"] for name, t in thresholds(dq, dc).items()}


# ── Hamers 2012, in his own frame ─────────────────────────────────────────────────────────────────────────────────────────────────────────

#: Hamers' frame (Table 1 and Methods): the constants `hamers_check` uses, in one place for the independent checker
HAMERS_FRAME = {"births": 821_000, "prevalence": 1 / 15_000, "early_death": 0.02, "crisis": 2.0 / 3.0, "effect": 0.75, "death_crisis": 0.20, "severe": 0.05,
                "mild": 0.05, "le": {"normal": 81.0, "severe": 56.0, "mild": 70.0, "crisis": 1.2}, "u_severe": 0.76, "u_mild": 0.89, "rate": 0.04,
                "test": 3.75, "confirm": 500.0, "specificity": 0.9998, "crisis_cost": 2_770.0, "severe_year": 21_000.0, "mild_year": 6_000.0,
                "consultations": 888.0, "carnitine": 6_065.0, "pku_fluorometry": 1.76}
#: calculated from the printed figures (E-344 item 4: not printed themselves)
HAMERS_CALCULATED = {"treatment_saving": 3_187_660.0 - 2_493_055.0, "qaly_implied": 2_493_055 / 18_033}
HAMERS_PRINTED = {"icer_qaly_pku_switch": 7_581.0, "net_cost_pku_switch": 1_048_097.0, "deaths_averted": 5.47, "sequelae_prevented_each": 1.37, "ly": 128, "qaly": 138, "qaly_implied": 2_493_055 / 18_033,
                  "testing_cost": 3_187_660.0, "net_cost": 2_493_055.0, "icer_ly": 19_478.0, "icer_qaly": 18_033.0}


def _annuity(years_: float, rate: float = 0.04) -> float:
    """End-of-year discounted years over a fixed life of `years_` (Hamers' basis: his 128 LY and 138 QALY fit end-of-year discounting at 4%)."""
    return (1.0 - (1.0 + rate) ** -years_) / rate


def hamers_check(early_deaths_at_risk: bool) -> dict[str, Any]:
    """Hamers' tree in his frame (`HAMERS_FRAME`: 821,000 births, 1 in 15,000, crisis 2/3, his 'two-thirds (67%)', effectiveness 0.75, his
    life expectancies and utilities, EUR 2010 at 4%). `early_deaths_at_risk` is the paper's unresolved choice: True keeps the 2% early deaths
    in the pool at risk of a crisis (it reproduces his outcome counts, LYs and, with the sequelae utility from the crisis, his implied 138.25 QALYs and EUR
    18,033), False removes them before testing (it reproduces his testing cost and, to 0.1%, his treatment saving). The ICERs are rebuilt from the rebuilt costs and QALYs, beside the printed ones."""
    F = HAMERS_FRAME
    births, n = F["births"], F["births"] * F["prevalence"]
    kept = n if early_deaths_at_risk else n * (1.0 - F["early_death"])
    tested = births - (0.0 if early_deaths_at_risk else F["early_death"] * n)
    averted = kept * F["crisis"] * F["effect"]
    deaths, severe, mild = averted * F["death_crisis"], averted * F["severe"], averted * F["mild"]
    a = {k: _annuity(v, F["rate"]) for k, v in F["le"].items()}
    ly = deaths * (a["normal"] - a["crisis"]) + severe * (a["normal"] - a["severe"]) + mild * (a["normal"] - a["mild"])
    # sequelae utility from the crisis at 1.2 (full health before it): the reading that gives Hamers' implied 138.25 (Lane E, E-344 item 1)
    qaly = (deaths * (a["normal"] - a["crisis"]) + severe * (a["normal"] - a["crisis"] - F["u_severe"] * (a["severe"] - a["crisis"]))
            + mild * (a["normal"] - a["crisis"] - F["u_mild"] * (a["mild"] - a["crisis"])))
    testing = tested * F["test"] + (kept + (births - n) * (1.0 - F["specificity"])) * F["confirm"]
    # one bounded try at his treatment saving: crisis admissions and sequelae care averted, less the management of the extra survivors and of the
    # screened children who would never have had a crisis (his EUR 888 + 6,065), plus the diagnoses the unscreened arm pays at a crisis
    t0 = (1.0 + F["rate"]) ** -F["le"]["crisis"]
    crisis_saved = averted * F["crisis_cost"] * t0
    seq_saved = severe * F["severe_year"] * (a["severe"] - a["crisis"]) + mild * F["mild_year"] * (a["mild"] - a["crisis"])
    survivors_screen = kept * (1.0 - F["crisis"] * (1.0 - F["effect"]) * F["death_crisis"])
    survivors_none_diag = kept * F["crisis"] * (1.0 - F["death_crisis"])
    manage_extra = (survivors_screen - survivors_none_diag) * (F["consultations"] + F["carnitine"])
    diag_saved = survivors_none_diag * F["confirm"] * t0
    saving = crisis_saved + seq_saved - manage_extra + diag_saved
    net = testing - saving
    net_pku = net - tested * F["pku_fluorometry"]
    pr = HAMERS_PRINTED
    return {"early_deaths_at_risk": early_deaths_at_risk, "deaths_averted": deaths, "severe_prevented": severe, "mild_prevented": mild, "ly": ly, "qaly": qaly,
            "testing_cost": testing, "treatment_saving_rebuilt": saving, "net_cost_rebuilt": net, "net_cost_pku_rebuilt": net_pku,
            "icer_qaly_rebuilt": net / qaly, "icer_ly_rebuilt": net / ly, "icer_qaly_pku_rebuilt": net_pku / qaly,
            "icer_qaly_on_printed_net": pr["net_cost"] / qaly, "icer_ly_on_printed_net": pr["net_cost"] / ly,
            "reproduces": {"deaths_averted": round(deaths, 2) == pr["deaths_averted"], "sequelae": round(severe, 2) == pr["sequelae_prevented_each"],
                           "testing_cost": abs(testing - pr["testing_cost"]) < 1.0, "ly": round(ly) == pr["ly"], "qaly": round(qaly) == pr["qaly"]},
            "treatment_saving_note": ("the saving is rebuilt from components whose cells are ambiguous: the consultation schedule behind EUR 888 does not "
                                      "reproduce, and L-carnitine is EUR 6,065 in Table 1 and 4,942 in the text")}


# ── the whole result ──────────────────────────────────────────────────────────────────────────────────────────────────────────────────────

def scenario_rows() -> list[dict[str, Any]]:
    """Each input's scenarios, one at a time: the MS/MS arm against no screening, and the genome arm against MS/MS."""
    rows = []
    for i in inputs():
        for v, src in i.scenarios:
            p = {i.key: v}
            a0, a1, a2 = arm("A0", p), arm("A1", p), arm("A2", p)
            rows.append({"key": i.key, "label": i.label, "value": v, "source": src, "a1_vs_a0": compare(a1, a0), "a2_vs_a1": compare(a2, a1)})
    return rows


@cache
def run() -> dict[str, Any]:
    arms = {a: arm(a) for a in ARMS}
    comps = {"A1_vs_A0": compare(arms["A1"], arms["A0"]), "A2_vs_A0": compare(arms["A2"], arms["A0"]), "A2_vs_A1": compare(arms["A2"], arms["A1"]),
             "A3_vs_A1": compare(arms["A3"], arms["A1"])}
    return {"label": LABEL, "n": N, "wtp": val("wtp"), "discount_rate": val("discount_rate"), "thresholds": THRESHOLDS,
            "life_years": {s: years(s) for s in ("normal", "severe", "mild", "crisis_death")}, "life_expectancy_undiscounted": life_expectancy_undiscounted(),
            "cases": {r: case_outcome(r) for r in ("screen", "none")}, "arms": arms, "comparisons": comps, "msms_threshold_price": msms_threshold_price(),
            "u_treated_092": {"A1_vs_A0": compare(arm("A1", {"u_treated": 0.92}), arm("A0", {"u_treated": 0.92}))},
            "scenarios": scenario_rows(), "hamers": {"printed": HAMERS_PRINTED, "at_risk": hamers_check(True), "removed": hamers_check(False)},
            "inputs": inputs()}


__all__ = [
    "ARMS",
    "ARM_NAMES",
    "GENOMIC_ARMS",
    "HAMERS_PRINTED",
    "LABEL",
    "PAPERS",
    "THRESHOLDS",
    "Input",
    "N",
    "arm",
    "capped_years",
    "case_outcome",
    "compare",
    "crisis_probability",
    "hamers_check",
    "inputs",
    "life_expectancy_undiscounted",
    "msms_threshold_price",
    "run",
    "scenario_rows",
    "thresholds",
    "val",
    "years",
]
