# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Newborn screening for 5q spinal muscular atrophy (SMA): no screening, today's qPCR screen for the SMN1 exon 7 deletion, and genome
sequencing as a third arm, per 100,000 US births in the gene-therapy era; and Jalali 2020 (US, nusinersen, type 1) rebuilt as a structural
check (P2.1, the project's route 2, 2026-11-30).

Status: used by tools only; not on the production path (`validation/production_reachability.json`).

Layer: L2 economics, program level, beside `newborn_iem.py` (MSUD) and
`newborn_mcad.py`. Every input carries a provenance label (`core.provenance_labels`), a flag where uncertain and its paper in small type;
estimates replace refusals (the project's rule of 2026-11-29). It reads no genome and no run.

THE STRUCTURE (Weidlich et al., Neurol Ther 2023, the gene-therapy-era template, shared with Velikanova 2022 and the NICE onasemnogene
appraisal). A case is detected by screening, or found by symptoms. Its group (presymptomatic with 2, 3 or 4 SMN2 copies; symptomatic type
1, 2 or 3; found by screening but symptomatic before treatment) sets its treatment mix (Weidlich Table 1) and its long-run motor state:
within a broad range of normal development (BRND), walking, sitting, not sitting, permanent assisted ventilation (PAV) or early death.
Weidlich does not print its state distributions or survival curves, so here the long-run state shares of each group are ESTIMATED from the
trial counts in hand (SPR1NT, ENDEAR as Jalali converts it), each flagged, and each state lives on the engine's survival basis (the SSA
table, `newborn_iem.life_expectancy`) capped at a state life expectancy (general population for BRND and walking; Jalali's proxies, asthma
for sitting and Duchenne on nocturnal ventilation for PAV and not sitting; flagged). Per case:
    QALY_g = SUM_s share(g, s) x u_s x L_s        cost_g = drugs(g) + SUM_s share(g, s) x c_s x L_s + confirmation
with L_s the discounted life years of state s from birth, u_s Weidlich's utilities (Table 4), c_s the state's yearly care cost, and drugs(g)
the treatment mix priced in US dollars (onasemnogene once; nusinersen's doses for the years alive; risdiplam estimated, no price in hand).

THE ARMS (per 100,000 births). A0 no screening (every case symptomatic, Weidlich's type split); A1 qPCR (96% of cases carry the homozygous
deletion it sees; 40% of 2-copy infants are symptomatic before treatment, Weidlich); A2 genome sequencing in place of qPCR (an SMN1
copy-number caller's sensitivity: a flagged estimate, the research file says no screening cohort prints one; it also sees the 4% with a
point mutation; its result at day 38 makes more 2-copy infants symptomatic before treatment, an estimate); A3 qPCR plus genome sequencing
(the deletion by qPCR on time, the point-mutation cases by the genome). A genome's price is the break-even (a calculated value).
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
THRESHOLDS = _iem.THRESHOLDS
ARMS = ("A0", "A1", "A2", "A3")
ARM_NAMES = {"A0": "A0: no screening (diagnosis by symptoms)", "A1": "A1: qPCR for the SMN1 deletion (today's US screening)",
             "A2": "A2: genome sequencing in place of qPCR", "A3": "A3: qPCR plus genome sequencing"}
STATES = ("brnd", "walking", "sitting", "not_sitting", "pav", "death")
GROUPS = ("pre2", "pre3", "pre4", "screen_symptomatic", "type1", "type2", "type3")

WEIDLICH = "Weidlich D et al. Neurol Ther 2023;12(4):1205-1220, {}, PMID 37222861"
JALALI = "Jalali A et al. J Pediatr 2020;227:274-280.e2, {}, PMID 32659229 (PMC7686158)"
STRAUSS2 = "Strauss KA et al. Nat Med 2022;28:1381-1389 (SPR1NT, 2 SMN2 copies), abstract, PMID 35715566"
STRAUSS3 = "Strauss KA et al. Nat Med 2022;28:1390-1397 (SPR1NT, 3 SMN2 copies), abstract, PMID 35715567"
POOLED = "Kay 2020 (PMID 32418989), Hale 2021 (PMID 34071063), Elkins 2022 (PMID 36164257), abstracts"
COPE = _mcad.COPE
PAPERS = (
    "Weidlich D, Servais L, Kausar I, Howells R, Bischof M. Cost-effectiveness of newborn screening for spinal muscular atrophy in England. Neurol Ther "
    "2023;12(4):1205-1220. doi:10.1007/s40120-023-00489-2. PMID 37222861.",
    "Jalali A, Rothwell E, Botkin JR, Anderson RA, Butterfield RJ, Nelson RE. Cost-effectiveness of nusinersen and universal newborn screening for spinal "
    "muscular atrophy. J Pediatr 2020;227:274-280.e2. doi:10.1016/j.jpeds.2020.07.033. PMID 32659229.",
    "Strauss KA, Farrar MA, Muntoni F, et al. Onasemnogene abeparvovec for presymptomatic infants with two copies of SMN2 at risk for spinal muscular "
    "atrophy type 1: the phase III SPR1NT trial. Nat Med 2022;28:1381-1389. doi:10.1038/s41591-022-01866-4. PMID 35715566.",
    "Strauss KA, Farrar MA, Muntoni F, et al. Onasemnogene abeparvovec for presymptomatic infants with three copies of SMN2 at risk for spinal muscular "
    "atrophy: the phase III SPR1NT trial. Nat Med 2022;28:1390-1397. doi:10.1038/s41591-022-01867-3. PMID 35715567.",
    "Kay DM et al., Genet Med 2020 (PMID 32418989); Hale K et al., Int J Neonatal Screen 2021 (PMID 34071063); Elkins K et al., Am J Med Genet C 2022 (PMID 36164257).",
    _mcad.PAPERS[3],
)

Input = _mcad.Input


def _gbp2021(amount: float) -> _currency.Converted:
    return _currency.to_usd(amount, "GBP", 2021)


def _shares(**kw: float) -> tuple[float, ...]:
    out = tuple(float(kw.get(s, 0.0)) for s in STATES)
    if abs(sum(out) - 1.0) > 1e-9:
        raise ValueError(f"state shares must sum to 1: {kw}")
    return out


# ENDEAR's 13-month cumulative risks as Jalali converts them (1 - (1 - monthly)^13): nusinersen death 16.3%, PAV 22.5%, motor response 50.7%;
# sham death 39.0%, PAV 31.7%, no motor response
_E_TREATED = _shares(death=1 - (1 - 0.0136) ** 13, pav=1 - (1 - 0.0194) ** 13, sitting=1 - (1 - 0.0529) ** 13,
                     not_sitting=1 - (1 - (1 - 0.0136) ** 13) - (1 - (1 - 0.0194) ** 13) - (1 - (1 - 0.0529) ** 13))
_E_UNTREATED = _shares(death=1 - (1 - 0.0373) ** 13, pav=1 - (1 - 0.0289) ** 13, not_sitting=(1 - 0.0373) ** 13 - (1 - (1 - 0.0289) ** 13))


@cache
def inputs() -> tuple[Input, ...]:
    P, D, C, E = pl.PUBLISHED, pl.DERIVED_FROM_PUBLISHED, pl.CALCULATED_FROM_PUBLISHED, pl.ESTIMATED
    g = {k: _gbp2021(v) for k, v in (("pav", 283_710.0), ("not_sitting", 112_500.0), ("sitting", 67_567.0), ("walking", 8_333.0), ("brnd", 414.0),
                                      ("confirm", 1_200.0))}
    return (
        Input("births", "Births every count is per", N, "births", E, "", "a convention: the model is linear in it", "Frame"),
        Input("wtp", "Willingness to pay per QALY", _params.value("wtp_per_qaly"), "USD per QALY, 2026", D, "registry `wtp_per_qaly`, decision D-038", "", "Frame"),
        Input("discount_rate", "Discount rate for costs and QALYs", _params.value("discount_rate"), "per year", D, "registry `discount_rate`",
              "Weidlich discounts at 3.5%, Jalali at 3%", "Frame"),
        # ── incidence and detection ──
        Input("incidence", "SMA at birth, US, observed by screening", 33 / 705_978, "per birth", C, POOLED,
              "New York's first year (8 of 225,093), Massachusetts (9 of 179,467) and Georgia (15 found + 1 missed of 301,418) pooled: 4.67 per 100,000, about half the "
              "carrier-based 9.09 (Sugarman 2012); Weidlich uses 1 in 10,000", "Incidence",
              ((1 / 11_000, "Sugarman 2012, carrier-based, PMID 21811307"), (1 / 10_000, WEIDLICH.format("Methods")))),
        Input("deletion_share", "Share of SMA with the homozygous SMN1 deletion qPCR detects", 0.96, "share", P, WEIDLICH.format("Methods, citing Alias 2009"),
              "Hale, Ojodu and Singh 2021 say about 95%; the rest carry a point mutation", "Detection"),
        Input("copies", "SMN2 copies among screen-detected infants: 2, 3, 4", (0.467, 0.25, 0.283), "share", P, WEIDLICH.format("Methods, pooled newborn-screening series"), "",
              "Detection"),
        Input("symptomatic_2copy_qpcr", "2-copy infants symptomatic before treatment after a qPCR screen", 0.40, "share", P, WEIDLICH.format("Methods (expert opinion)"),
              "expert opinion", "Detection"),
        Input("symptomatic_2copy_genome", "2-copy infants symptomatic before treatment after a genome result at day 38", 0.60, "share", E,
              COPE.format("Table 2 (median 38 days to a positive result)") + "; " + WEIDLICH.format("Methods (40% at qPCR timing)"),
              "AN ESTIMATE: a result weeks later than qPCR's leaves more 2-copy infants symptomatic; Kolb 2017's untreated 2-copy median to death or ventilation is "
              "8 months", "Detection", ((0.40, "as with qPCR"), (0.80, "an assumed upper value"))),
        Input("types", "Type split among symptomatically found cases: 1, 2, 3", (0.58, 0.29, 0.13), "share", P, WEIDLICH.format("Methods, citing Ogino 2004"),
              "Jalali uses 60% type 1", "Detection"),
        Input("qpcr_fp", "qPCR false positives", 0.0, "per birth", P, POOLED,
              "New York's first year and Massachusetts referred none; Georgia's pilot and first year 24 of 301,418 (7.96 per 100,000)", "Detection",
              ((24 / 301_418, "Elkins 2022, abstract"),)),
        Input("genome_sensitivity", "Genome sequencing sensitivity for SMA (an SMN1 copy-number caller)", 0.95, "share", E,
              "GenomeLens NBS inputs research 2026-11-30, genomic arm (no paper prints it)",
              "AN ESTIMATE: no screening cohort reports an SMN1 copy-number caller's sensitivity (GUARDIAN reports no SMA result); a short-read pipeline without a "
              "dedicated caller misses the deletion entirely", "Detection", ((0.0, "no dedicated caller"), (0.99, "an assumed upper value"))),
        Input("genome_fp", "Genome sequencing false positives for SMA", 5 / 1_979 / 178, "per birth", C, COPE.format("Table 4, p. 7"),
              "Early Check's allelic false-positive rate spread evenly over its 178 gene-condition pairs", "Detection"),
        # ── long-run motor state of each group (shares over BRND, walking, sitting, not sitting, PAV, death) ──
        Input("state_pre2", "Presymptomatic, 2 SMN2 copies, treated", _shares(brnd=11 / 14, sitting=3 / 14), "shares", E, STRAUSS2,
              "AN ESTIMATE read from published counts: SPR1NT: 14 of 14 sat by 18 months, 11 within the normal window, all alive without permanent ventilation; read as 11 BRND and 3 sitting (walking is not "
              "in the abstract); a single-arm trial with 2 to 5 years of follow-up, durability extrapolated", "States"),
        Input("state_pre3", "Presymptomatic, 3 SMN2 copies, treated", _shares(brnd=14 / 15, sitting=1 / 15), "shares", E, STRAUSS3,
              "AN ESTIMATE read from published counts: SPR1NT: 15 of 15 stood (14 within the normal window), 14 walked (11 within it); read as 14 BRND and 1 sitting", "States"),
        Input("state_pre4", "Presymptomatic, 4 SMN2 copies", _shares(brnd=14 / 15, sitting=1 / 15), "shares", E, WEIDLICH.format("Table 2 (3-copy data applied)"),
              "Weidlich's assumption: no 4-copy data, the 3-copy outcome applied", "States"),
        Input("state_screen_symptomatic", "Found by screening, symptomatic before treatment", _shares(walking=0.49, sitting=0.51), "shares", E,
              WEIDLICH.format("Table 2 (SMA type 3 data, CS2/CS12)"),
              "Weidlich gives these infants type 3 outcomes; the shares are an estimate (its trial table is not printed): half keep walking, as 51% of untreated type 3 "
              "walkers lose it (Wadman 2018 via Weidlich) and treatment keeps a milestone", "States"),
        Input("state_type1", "Symptomatic type 1, treated as Weidlich's mix (80% treated, 20% supportive care)", tuple(0.8 * a + 0.2 * b for a, b in zip(_E_TREATED, _E_UNTREATED, strict=True)),
              "shares", E, JALALI.format("Table 1 (ENDEAR monthly risks, 13-month cumulative)") + "; " + WEIDLICH.format("Table 1"),
              "AN ESTIMATE from published risks: ENDEAR's nusinersen and sham arms at 13 months stand in for every drug (the gene-therapy START/STR1VE counts are not in hand); a motor response is read as "
              "sitting", "States"),
        Input("state_type2", "Symptomatic type 2, treated", _shares(sitting=1.0), "shares", E, WEIDLICH.format("Methods (treated patients keep their milestones)"),
              "type 2 children sit and never walk; untreated, 24% lose sitting (Wadman 2018 via Weidlich)", "States"),
        Input("state_type3", "Symptomatic type 3, treated", _shares(walking=1.0), "shares", E, WEIDLICH.format("Methods (treated patients keep their milestones)"),
              "untreated, 51% of type 3 walkers lose walking (Wadman 2018 via Weidlich)", "States"),
        # ── state lives, utilities, costs ──
        Input("le_state", "Life expectancy of a state (sitting, not sitting, PAV, early death)", (75.0, 25.3, 25.3, 0.67), "years", E,
              JALALI.format("Table 2 (asthma for SMA without ventilation; Duchenne on nocturnal ventilation for PAV)") + "; Kolb 2017 (PMID 29149772), median 8 months",
              "AN ESTIMATE from published proxies, not SMA survival (Weidlich's curves are not printed); not sitting is given the PAV figure, an estimate; BRND and walking live the general "
              "population's life (Weidlich Table 3)", "States"),
        Input("utility", "Utility of a state (BRND, walking, sitting, not sitting, PAV)", (1.0, 1.0, 0.60, 0.19, 0.0), "QALY weight", E, WEIDLICH.format("Table 4"),
              "AN ESTIMATE for BRND and walking, published for the rest: BRND and walking take the general population's utility (Ara and Brazier; values not printed, 1.0 used); not sitting from Thompson, sitting from Tappenden, "
              "PAV by clinical experts: vignette or proxy based", "Utilities"),
        Input("c_state", "Care a year (BRND, walking, sitting, not sitting, PAV)",
              (g["brnd"].value, g["walking"].value, g["sitting"].value, g["not_sitting"].value, _currency.usd(13_564.0 * 12, 2018)), "USD 2026 a year", D,
              WEIDLICH.format("Table 4 (UK HCRU, GBP 2021/22)") + "; " + JALALI.format("Table 2 (US PAV direct cost $13,564 a month, 2018)"),
              "transfers from the NHS except PAV, the US figure; " + g["sitting"].label, "Costs"),
        Input("c_screen", "qPCR screen per newborn (marginal, US)", _currency.usd(2.91, 2018), "USD 2026 per birth", D, JALALI.format("Table 2 ($2.91, 2018, Utah kit price)"),
              "range $1.94 to $4.45 (2018)", "Costs", ((_currency.usd(4.45, 2018), "Jalali's high end"),)),
        Input("c_confirm", "Confirmatory SMN1/SMN2 test per screen positive or symptomatic diagnosis", g["confirm"].value, "USD 2026", D,
              WEIDLICH.format("Methods (GBP 1,200, sequencing and MLPA)"), "NO US FIGURE: a transfer; " + g["confirm"].label, "Costs"),
        Input("c_onasemnogene", "Onasemnogene abeparvovec, one dose", _currency.usd(2_100_000.0, 2019), "USD 2026", D, JALALI.format("Discussion (about $2.1 million, 2019 launch)"),
              "the commonly cited list price is $2.125 million, not in a source checked here", "Costs"),
        Input("c_nusinersen_dose", "Nusinersen, one dose (6 in the first year, 3 a year after)", _currency.usd(125_000.0, 2018), "USD 2026", D, JALALI.format("Table 2 ($125,000, 2018)"),
              "", "Costs"),
        Input("c_risdiplam_year", "Risdiplam, a year", _currency.usd(375_000.0, 2018), "USD 2026 a year", E, JALALI.format("Introduction (nusinersen's $375,000 a year after the first)"),
              "AN ESTIMATE: no risdiplam price is in any paper in hand; priced at nusinersen's maintenance year", "Costs",
              ((_currency.usd(187_500.0, 2018), "half the estimate"),)),
        Input("treat_age", "Age at the first treatment, years, by group", {"pre2": 0.0, "pre3": 0.0, "pre4": 0.0, "screen_symptomatic": 0.0, "type1": 0.5,
                                                                          "type2": 1.5, "type3": 4.0}, "years", P,
              WEIDLICH.format("Methods (clinically found types 1, 2 and 3 treated by 6 months, 18 months and 4 years; screen-found infants shortly after birth)"),
              "drug costs start at this age; care and QALYs run from birth", "Costs"),
        Input("mix", "Treatment mix (onasemnogene, nusinersen, risdiplam, supportive care) by group",
              {"pre2": (0.93, 0.06, 0.0, 0.01), "pre3": (0.93, 0.06, 0.0, 0.01), "pre4": (0.0, 0.06, 0.50, 0.44), "type1": (0.56, 0.02, 0.22, 0.20),
               "type2": (0.0, 0.10, 0.90, 0.0), "type3": (0.0, 0.10, 0.90, 0.0), "screen_symptomatic": (0.93, 0.06, 0.0, 0.01)}, "shares", P,
              WEIDLICH.format("Table 1 (expert opinion, England)"), "England's expert-opinion mix; New York's 3-year cohort gave 30 of 32 treated infants gene therapy (Lee 2022)", "Costs"),
    )


def val(key: str) -> Any:
    return next(i for i in inputs() if i.key == key).value


def state_years(rate: float | None = None, p: dict | None = None) -> dict[str, float]:
    """Discounted life years from birth of each state on the engine's survival basis, capped at the state's life expectancy."""
    r = _params.value("discount_rate") if rate is None else rate
    sit, nsit, pav, death = (p or {}).get("le_state", val("le_state"))
    full = _iem.life_expectancy(r)
    return {"brnd": full, "walking": full, "sitting": _mcad.life_years_for(r, sit), "not_sitting": _mcad.life_years_for(r, nsit), "pav": _mcad.life_years_for(r, pav),
            "death": _mcad.life_years_for(r, death)}


def group_outcome(group: str, p: dict | None = None, rate: float | None = None) -> dict[str, float]:
    """One case of a group: discounted QALYs and life years, drug, care and confirmation costs, and the share sitting or walking."""
    p = p or {}
    r = _params.value("discount_rate") if rate is None else rate
    sh = p.get(f"state_{group}", val(f"state_{group}"))
    L = state_years(r, p)
    u = dict(zip(STATES[:5], p.get("utility", val("utility")), strict=True))
    c = dict(zip(STATES[:5], p.get("c_state", val("c_state")), strict=True))
    shares = dict(zip(STATES, sh, strict=True))
    qaly = sum(shares[s] * u[s] * L[s] for s in STATES[:5]) + shares["death"] * L["death"] * u["not_sitting"]
    lys = sum(shares[s] * L[s] for s in STATES)
    t0 = p.get("treat_age", val("treat_age"))[group]
    lived = _mcad.capped_years(r, t0) if t0 > 0 else 0.0
    # drugs from the treatment age: the discounted years alive after it, and a one-time dose discounted to it
    alive_years = sum(shares[s] * max(L[s] - lived, 0.0) for s in STATES[:5])
    at_t0 = (1.0 + r) ** -t0
    oa, nu, ri, _bsc = p.get("mix", val("mix"))[group]
    dose = p.get("c_nusinersen_dose", val("c_nusinersen_dose"))
    drugs = (oa * p.get("c_onasemnogene", val("c_onasemnogene")) * at_t0 + nu * (3 * dose * at_t0 + 3 * dose * alive_years)
             + ri * p.get("c_risdiplam_year", val("c_risdiplam_year")) * alive_years)
    care = sum(shares[s] * c[s] * L[s] for s in STATES[:5])
    return {"qalys": qaly, "life_years": lys, "cost_drugs": drugs, "cost_care": care, "cost_confirm": p.get("c_confirm", val("c_confirm")),
            "cost": drugs + care + p.get("c_confirm", val("c_confirm")), "sit_or_walk": shares["brnd"] + shares["walking"] + shares["sitting"],
            "walk": shares["brnd"] + shares["walking"]}


def group_mix(name: str, p: dict | None = None) -> dict[str, float]:
    """Each group's share of all cases in an arm."""
    p = p or {}
    g = lambda k: p.get(k, val(k))  # noqa: E731
    dele = g("deletion_share")
    c2, c3, c4 = g("copies")
    t1, t2, t3 = g("types")
    s_g = g("genome_sensitivity")
    q_late, g_late = g("symptomatic_2copy_qpcr"), g("symptomatic_2copy_genome")
    # (share found by a test, the 2-copy share of them symptomatic before treatment): qPCR finds the deletion cases on time; a genome result
    # arrives at day 38, so the cases only a genome finds take the genome's later share
    if name == "A0":
        parts = ()
    elif name == "A1":
        parts = ((dele, q_late),)
    elif name == "A2":
        parts = ((s_g, g_late),)                                 # the genome sees the deletion and the point mutation alike
    elif name == "A3":
        parts = ((dele, q_late), ((1.0 - dele) * s_g, g_late))
    else:
        raise ValueError(f"unknown arm {name!r}")
    found = sum(f for f, _ in parts)
    missed = 1.0 - found
    return {"pre2": sum(f * c2 * (1.0 - late) for f, late in parts), "screen_symptomatic": sum(f * c2 * late for f, late in parts), "pre3": found * c3,
            "pre4": found * c4, "type1": missed * t1, "type2": missed * t2, "type3": missed * t3}


def arm(name: str, p: dict | None = None, rate: float | None = None) -> dict[str, Any]:
    """One arm per N births (a genome's price left out: it is the break-even)."""
    p = p or {}
    g = lambda k: p.get(k, val(k))  # noqa: E731
    n = N * g("incidence")
    mix = group_mix(name, p)
    per = {k: group_outcome(k, p, rate) for k in mix}
    tot = {k: n * sum(mix[gr] * per[gr][k] for gr in mix) for k in ("qalys", "life_years", "cost_drugs", "cost_care", "cost_confirm", "sit_or_walk", "walk")}
    fp_rate = {"A0": 0.0, "A1": g("qpcr_fp"), "A2": g("genome_fp"), "A3": g("qpcr_fp") + g("genome_fp")}[name]
    fp = (N - n) * fp_rate
    screen = N * g("c_screen") if name in ("A1", "A3") else 0.0
    cost = tot["cost_drugs"] + tot["cost_care"] + tot["cost_confirm"] + fp * g("c_confirm") + screen
    deaths = n * sum(mix[gr] * dict(zip(STATES, p.get(f"state_{gr}", val(f"state_{gr}")), strict=True))["death"] for gr in mix)
    return {"arm": name, "cases": n, "deaths": deaths, "groups": {k: n * v for k, v in mix.items()}, "presymptomatic": n * (mix["pre2"] + mix["pre3"] + mix["pre4"]),
            "false_positives": fp, "qalys": tot["qalys"], "life_years": tot["life_years"], "sit_or_walk": tot["sit_or_walk"], "walk": tot["walk"],
            "cost_drugs": tot["cost_drugs"], "cost_care": tot["cost_care"], "cost_confirm": tot["cost_confirm"] + fp * g("c_confirm"), "cost_screen": screen, "cost": cost}


compare = _mcad.compare
thresholds = _mcad.thresholds


def screening_threshold_price(p: dict | None = None) -> dict[str, float]:
    """The most the qPCR screen could cost per birth and still break even against no screening."""
    a1, a0 = arm("A1", p), arm("A0", p)
    return {k: t["price_per_birth"] for k, t in thresholds(a1["qalys"] - a0["qalys"], (a1["cost"] - a1["cost_screen"]) - a0["cost"]).items()}


def weidlich_check() -> dict[str, Any]:
    """Weidlich's printed per-patient results beside this model's, both at his 3.5% (a consistency check: his state distributions, survival
    curves and drug prices are not printed, so it is not a reproduction): QALYs per case 19.5 with screening and 10.4 without (Table 6 / 58.52),
    and about 80% against 20% sitting and walking from age 5 (Results, Figs. S1-S2)."""
    p = {"incidence": 1 / 10_000}
    a1, a0 = arm("A1", p, 0.035), arm("A0", p, 0.035)
    n = a1["cases"]
    return {"rate": 0.035, "qaly_per_case": {"A1": a1["qalys"] / n, "A0": a0["qalys"] / n}, "qaly_per_case_from_printed_totals": {"A1": 1140 / 58.52, "A0": 611 / 58.52},
            "walking_share": {"A1": a1["walk"] / n, "A0": a0["walk"] / n}, "sit_or_walk_share": {"A1": a1["sit_or_walk"] / n, "A0": a0["sit_or_walk"] / n},
            "printed_sit_and_walk": {"A1": 0.80, "A0": 0.20},
            "note": "consistency only: the per-case QALY gap and the share walking are compared with the paper's; its curves and prices are not printed"}


# ── Jalali 2020, rebuilt in its own frame (type 1, nusinersen, monthly to 30 months) ────────────────────────────────────────────────────

#: Jalali's frame (Tables 1-2): the constants `jalali_rebuild` uses, in one place for the independent checker
JALALI_FRAME = {"rate": 0.03, "months": 30, "untreated": (0.0373, 0.0289, 0.0), "treated": (0.0136, 0.0194, 0.0529), "death_on_pav": 0.0319,
                "dose": 125_000.0, "pav_month": 13_564.0 + 1_034.0, "ly_off_pav": 29.48, "ly_normal": 29.91, "ly_pav": 16.4, "screen": 2.91,
                "diagnosis_month_unscreened": 6, "loading_months": {0: 2, 1: 1, 2: 1}, "maintenance_from": 6, "maintenance_every": 4}
JALALI_PRINTED = {"icer_nusinersen_vs_none_ly": 508_481.0, "icer_screening_vs_nusinersen_ly": 193_867.0, "icer_frontier_ly": 330_558.0,
                  "delta_cost_nusinersen_vs_none": 272.8, "delta_cost_screening_vs_nusinersen": 135.4, "type1_per_birth": 9.4e-5 * 0.60}


def jalali_rebuild() -> dict[str, Any]:
    """Jalali's three type-1 strategies per type-1 infant in his frame (2018 USD, 3%, monthly to 30 months, then his discounted life years:
    29.48 for a survivor without ventilation, 16.4 on it; 'halfway' to the general population's 29.91 for a motor-milestone responder).
    Event-free life years exclude ventilation. Costs: doses at $125,000 (4 loading in months 1-2, then every 4 months while alive and off
    ventilation, also after 30 months at 3 a year), the ventilation months at $14,598, and the screen at $2.91 per birth. NOT a reproduction:
    the paper does not print the age-band costs it adds, the responder life expectancy, nor which rates its early/late factors scale; the
    rebuild's ratios are shown beside the printed ones."""
    F = JALALI_FRAME
    d_m = (1.0 + F["rate"]) ** (-1 / 12)
    rates = {"none": F["untreated"], "treated": F["treated"]}

    def doses_at(k: int) -> int:
        """Doses in treatment month k: the four loading doses (days 0, 14, 28, 63) in months 0-2, then one every 4 months from month 6
        (6 in the first year, 3 a year after)."""
        if k in F["loading_months"]:
            return F["loading_months"][k]
        return 1 if k >= F["maintenance_from"] and (k - F["maintenance_from"]) % F["maintenance_every"] == 0 else 0

    def strategy(start: int | None) -> tuple[float, float]:
        """Event-free discounted LYs and cost for one type-1 infant treated from month `start` (None: never)."""
        alive, pav, resp, ly, cost, disc = 1.0, 0.0, 0.0, 0.0, 0.0, 1.0
        for m in range(30):
            on = start is not None and m >= start
            dth, ven, mm = rates["treated" if on else "none"]
            if on:
                cost += disc * doses_at(m - start) * F["dose"] * (alive + resp)
            cost += disc * pav * F["pav_month"]
            ly += disc * (alive + resp) / 12.0
            new_d, new_v, new_r = alive * dth, alive * ven, alive * mm
            pav += new_v - pav * F["death_on_pav"]
            alive -= new_d + new_v + new_r
            resp += new_r
            disc *= d_m
        # after 30 months: Jalali's discounted life years from birth less the discounted 30 months already lived (no other factor)
        lived = sum(d_m ** k for k in range(30)) / 12.0
        off_pav, resp_ly, on_pav = F["ly_off_pav"] - lived, (F["ly_off_pav"] + F["ly_normal"]) / 2.0 - lived, F["ly_pav"] - lived
        ly += alive * off_pav + resp * resp_ly
        if start is not None:
            cost += (alive * off_pav + resp * resp_ly) * 3 * F["dose"]
        cost += pav * on_pav * F["pav_month"] * 12
        return ly, cost

    none, late, early = strategy(None), strategy(F["diagnosis_month_unscreened"]), strategy(0)
    t1 = JALALI_PRINTED["type1_per_birth"]
    r = {"ly": {"none": none[0], "nusinersen": late[0], "screening": early[0]}, "cost": {"none": none[1], "nusinersen": late[1], "screening": early[1] + F["screen"] / t1}}
    r["icer_nusinersen_vs_none"] = (r["cost"]["nusinersen"] - r["cost"]["none"]) / (r["ly"]["nusinersen"] - r["ly"]["none"])
    r["icer_screening_vs_nusinersen"] = (r["cost"]["screening"] - r["cost"]["nusinersen"]) / (r["ly"]["screening"] - r["ly"]["nusinersen"])
    r["icer_frontier"] = (r["cost"]["screening"] - r["cost"]["none"]) / (r["ly"]["screening"] - r["ly"]["none"])
    r["printed"] = JALALI_PRINTED
    r["note"] = ("not a reproduction: the age-band costs after 30 months, the responders' life expectancy (here halfway, discounted) and the targets of the "
                 "early and late factors are not printed")
    return r


def scenario_rows() -> list[dict[str, Any]]:
    rows = []
    for i in inputs():
        for v, src in i.scenarios:
            p = {i.key: v}
            a0, a1, a2, a3 = arm("A0", p), arm("A1", p), arm("A2", p), arm("A3", p)
            rows.append({"key": i.key, "label": i.label, "value": v, "source": src, "a1_vs_a0": compare(a1, a0), "a2_vs_a1": compare(a2, a1),
                         "a3_vs_a1": compare(a3, a1)})
    return rows


@cache
def run() -> dict[str, Any]:
    arms = {a: arm(a) for a in ARMS}
    comps = {"A1_vs_A0": compare(arms["A1"], arms["A0"]), "A2_vs_A0": compare(arms["A2"], arms["A0"]), "A2_vs_A1": compare(arms["A2"], arms["A1"]),
             "A3_vs_A1": compare(arms["A3"], arms["A1"])}
    return {"label": LABEL, "n": N, "wtp": val("wtp"), "discount_rate": val("discount_rate"), "thresholds": THRESHOLDS, "state_years": state_years(),
            "groups": {gr: group_outcome(gr) for gr in GROUPS}, "arms": arms, "comparisons": comps, "screening_threshold_price": screening_threshold_price(),
            "scenarios": scenario_rows(), "weidlich": weidlich_check(), "jalali": jalali_rebuild(), "inputs": inputs()}


__all__ = [
    "ARMS",
    "ARM_NAMES",
    "GROUPS",
    "JALALI_PRINTED",
    "LABEL",
    "PAPERS",
    "STATES",
    "THRESHOLDS",
    "N",
    "arm",
    "compare",
    "group_mix",
    "group_outcome",
    "inputs",
    "jalali_rebuild",
    "run",
    "scenario_rows",
    "screening_threshold_price",
    "state_years",
    "thresholds",
    "val",
    "weidlich_check",
]
