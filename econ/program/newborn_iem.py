# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The newborn-screening model for maple syrup urine disease (MSUD) and the wider group of inborn errors: five arms, a timing node, a false-positive branch, and the price a gene panel would have to meet (D1, the author, 2026-11-28).

Status: used by tools only; not on the production path (`validation/production_reachability.json`).

Layer: L2 economics, program level, beside `tier1_panel.py` (A6), `payer_budget.py` (A12) and `program_view.py` (A43). It holds published figures, labeled proxies and named gaps, reads no genome and no run, and `econ/` never
imports it (`tests/structure/test_program_boundary.py`). The page is `report/newborn_iem_page.py`, written by `tools/release/build_newborn_iem_model.py`; the project's formulas document is written by
`tools/dev/newborn_model_formulas.py` from the same result, so its numbers are this module's.

THE QUESTION, AND THE ANSWER THE PROJECT ASKED FOR (D1, option a: "build it as asked, honestly"). What would a gene panel add to US newborn screening for MSUD, and what does the wider group of inborn errors add beside it? US
tandem mass spectrometry (MS/MS) already screens MSUD. The model is built correctly and the answer it gives is what it computes: for MSUD the panel's value is about zero; a positive price can come only from the wider group, which
rests on two cases in one Chinese cohort and has no outcome figure in any supplied paper, so that part is shown with its gaps named. Every value that is uncertain is flagged where it is shown, with its paper (author, journal,
year, table or page, PMID or DOI) in small type; a value no paper gives is a NAMED GAP, never a number.

THE ARMS (per 100,000 births). A0, today's MS/MS. A0': MS/MS with the Dutch Xle/Phe ratio added to its algorithm (Martens 2024: no added cost, fewer false positives; the realistic comparator for false-positive reduction, with no
panel). A1: MS/MS plus the panel, refer if EITHER is positive. A2: the panel as a filter on MS/MS positives, with time-critical analytes (leucine) always referred; for MSUD it is A0 by construction, and for the wider group it is
bounded, not computed (the paper reports neither false positives by analyte nor the two tests' joint table). A3: the panel alone, for reference only.

THE MODEL. Cases of subtype k are n_k = N x inc x share_k. The per-case outcome by route d (early = found by screening, late = found by symptoms) is rebuilt at the registry's 3% from Bessey's Table 2 and its survival text:
    Q(k, d) = L(r) x (1 - m(k, d)) x SUM_j share(k, d, j) x u_j        G(k) = Q(k, early) - Q(k, late)
with L(r) the discounted life expectancy at birth from the vendored SSA 2023 period table (both sexes equally weighted), m the first-month mortality, share the morbidity distribution and u the utility of each disability
state. NOT Bessey's Table 1 totals: those are discounted at 1.5% and count UK personal social services. The rebuild is checked against Table 1's printed incremental QALYs at the paper's own 1.5% (`bessey_check`).
Early-detected cases by arm: E(A0) = E(A0') = E(A2) = n_k x s_M(k); E(A1) = n_k x [s_M + (1 - s_M) x s_G x P_t]; E(A3) = n_k x s_G x P_t, where s_M is MS/MS sensitivity, s_G the panel's, and P_t = 1 only if the panel's result
arrives before onset (the TIMING NODE: classic MSUD reaches encephalopathy by days 4 to 6). DQ(a) = SUM_k (E_a(k) - E_A0(k)) x G(k). Screening-side cost: DC(a) = DTP x c_confirm + DFP x c_FP (+ N x q_fail x c_redraw for a panel arm).
The panel's price is a NAMED GAP and is not charged: the model gives the price at which the arm breaks even,
    NMB(a, lambda) = lambda x DQ(a) - DC(a)        c_panel*(a, lambda) = NMB(a, lambda) / (N x (1 + q_fail))
at the registry's lambda and at the project's four thresholds. A0' has no panel and is reported as a change in cost at equal QALYs. The panel's own per-birth costs are charged in the threshold whenever the slice has to
carry the panel alone ("if MSUD alone had to pay for it"); the slice's ceiling before any panel cost is shown beside it.

WHAT IS NOT IN IT, each a named gap on the page (`gaps`): the panel's price and turnaround, parental phasing, the false-positive disutility, US crisis and lifetime costs (the UK figures count social care and a 1.5% rate and are
not used), per-case outcomes for the wider group (no supplied paper gives them), the overlap of the two tests' false positives, and a US false-positive rate for MSUD.
"""
from __future__ import annotations

import json
import math
from dataclasses import dataclass
from functools import cache
from pathlib import Path
from typing import Any

from core import format as fmt
from econ.lifetime import mortality as _mortality
from econ.lifetime import survival as _survival
from econ.parameters import currency as _currency
from econ.parameters import params as _params
from econ.pathways.reproductive import msud_lifetime_cost as _msud

ROOT = Path(__file__).resolve().parents[2]
REGISTRY = ROOT / "data" / "pediatric_registry" / "registry.json"
LABEL = "Research model: published figures, flagged proxies and named gaps; not a finding about any person"
N = 100_000                                          # births: every count is per this many
#: the project's four thresholds (USD per QALY), beside the registry's lambda
THRESHOLDS = (50_000.0, 100_000.0, 120_000.0, 150_000.0)
THRESHOLDS_CITE = "the owner's four thresholds (2026-11-28); Kellogg 2026 uses $50,000 and $120,000, Dong 2023 $150,000"
ARMS = ("A0", "A0p", "A1", "A2", "A3")
ARM_NAMES = {"A0": "A0: MS/MS alone (today's US screening)", "A0p": "A0': MS/MS with the Xle/Phe ratio added (no panel)",
             "A1": "A1: MS/MS plus the panel, refer if either is positive", "A2": "A2: the panel filters MS/MS positives; time-critical analytes always referred",
             "A3": "A3: the panel alone (reference only)"}
PANEL_ARMS = ("A1", "A2", "A3")

#: the five states of a long-term outcome, in the order Bessey's Table 2 prints them
STATES = ("normal", "mild", "moderate", "severe")

CHEN = "Chen T et al., JAMA Netw Open 2023;6(9):e2331162, {}, PMID 37656460"
BESSEY = "Bessey A et al., Int J Neonatal Screen 2020;6(4):93, {}, PMID 33233828"
MARTENS = "Martens RC et al., Int J Neonatal Screen 2024;10(4):70, {}, PMID 39449358"
MENGLER = "Mengler K et al., Pediatrics 2024;154(2), {}, PMID 38957900"
SONTAG = "Sontag MK et al., MMWR 2020;69(36):1265-1268, PMID 32915168"
GENEREVIEWS = "GeneReviews, Maple Syrup Urine Disease (NBK1319), PMID 20301495"
SSA = "US Social Security Administration, Period Life Table 2023 (2026 Trustees Report), vendored in data/econ/mortality"

#: the papers, in full, once (titles and DOIs as PubMed gives them)
PAPERS = (
    "Chen T, Fan C, Huang Y, et al. Genomic sequencing as a first-tier screening test and outcomes of newborn screening. JAMA Netw Open 2023;6(9):e2331162. doi:10.1001/jamanetworkopen.2023.31162. PMID 37656460.",
    "Bessey A, Chilcott J, Pandor A, Paisley S. The cost-effectiveness of expanding the UK newborn bloodspot screening programme to include five additional inborn errors of metabolism. "
    "Int J Neonatal Screen 2020;6(4):93. doi:10.3390/ijns6040093. PMID 33233828.",
    "Martens RC, Boelen A, van der Kemp MH, et al. The value of reducing inconclusive and false-positive newborn screening results for congenital hypothyroidism, congenital adrenal hyperplasia and maple syrup "
    "urine disease in the Netherlands. Int J Neonatal Screen 2024;10(4):70. doi:10.3390/ijns10040070. PMID 39449358.",
    "Mengler K, Garbade SF, Gleich F, et al. Treatment outcomes for maple syrup urine disease detected by newborn screening. Pediatrics 2024;154(2). doi:10.1542/peds.2023-064370. PMID 38957900.",
    "Sontag MK, Yusuf C, Grosse SD, et al. Infants with congenital disorders identified through newborn screening, United States, 2015-2017. MMWR 2020;69(36):1265-1268. doi:10.15585/mmwr.mm6936a6. PMID 32915168.",
    "GeneReviews, Maple Syrup Urine Disease (NBK1319), PMID 20301495. US Social Security Administration, Period Life Table 2023 (2026 Trustees Report).",
)

#: tiers, in the registry's vocabulary, plus the one for a value no paper gives
TIERS = ("published", "derived", "proxy_published", "assumption", "owner-attested", "needed")


@dataclass(frozen=True)
class Input:
    """One input: what it is, its value, its tier, the paper it comes from in small type, and what is uncertain about it in words."""
    key: str
    label: str
    value: Any
    unit: str
    tier: str
    cite: str
    flag: str = ""
    section: str = ""


def _registry_bundle() -> float:
    """The CY2026 US confirmation bundle, from the pediatric registry's MSUD row (one copy): the high bound of the confirmation-cost parameter, whose basis text names the figure."""
    row = next(r for r in json.loads(REGISTRY.read_text(encoding="utf-8"))["conditions"] if r["id"] == "ped107")
    p = next(p for p in row["calculation"]["parameters"] if p["name"].startswith("confirmation cost per detected child"))
    high = float(p["range"][1])
    if f"{high:.2f}" not in p["basis"]:
        raise ValueError("the registry's confirmation bundle no longer matches its own basis text")
    return high


@cache
def inputs() -> tuple[Input, ...]:
    """Every input of the model, in the order the page prints them."""
    fp = _currency.to_usd(2180.0, "EUR", 2024, country="NLD")
    redraw = _currency.to_usd(26.0 + 3.0 + 150.0, "EUR", 2024, country="NLD")
    gap = "NEEDED: no supplied paper gives it"
    return (
        # ── the frame ──
        Input("births", "Births every count is per", N, "births", "assumption", "", "a convention: the model is linear in it", "Frame"),
        Input("wtp", "Willingness to pay per QALY (lambda)", _params.value("wtp_per_qaly"), "USD per QALY, 2026", "derived", "registry `wtp_per_qaly`, decision D-038", "", "Frame"),
        Input("discount_rate", "Discount rate for QALYs", _params.value("discount_rate"), "per year", "derived", "registry `discount_rate`", "Bessey discounts at 1.5%; this model rebuilds at 3%", "Frame"),
        # ── incidence ──
        Input("msud_cases_counted", "US MSUD cases counted by state programs", 64, "cases", "published", SONTAG, "as read by the pediatric registry's row ped107; the report was not re-read here", "Incidence"),
        Input("msud_births_counted", "US births those programs screened", 11_750_876, "births", "published", SONTAG, "as read by the pediatric registry's row ped107", "Incidence"),
        Input("msud_classic_cases", "Classic MSUD among screen-detected cases", _msud.CASE_MIX["classic"], "cases", "published", MENGLER.format("abstract, as given by PubMed"), "German cohort; US split not in hand", "Incidence"),
        Input("msud_variant_cases", "Variant MSUD among screen-detected cases", _msud.CASE_MIX["variant"], "cases", "published", MENGLER.format("abstract, as given by PubMed"),
              "the variant cases are treated as Bessey's 'intermediate' MSUD; its 'other' category is assumed empty", "Incidence"),
        Input("group_cases", "Amino acid, organic acid and fatty acid oxidation disorders found by either test", 23, "cases", "proxy_published", CHEN.format("Table 3, p. 6"),
              "a Chinese cohort of 29,454 conclusive results, not a US rate; it includes one MSUD type II case", "Incidence"),
        Input("group_conclusive", "Newborns with conclusive results on both tests", 29_454, "newborns", "proxy_published", CHEN.format("Table 3, p. 6"), "21 + 2 + 376 + 29,055 on MS/MS; 17 + 6 + 7 + 29,424 on the panel; the denominator is the conclusive results (on all 29,601 recruited the extra cases would be 6.76 per 100,000, 0.5% fewer than 6.79)", "Incidence"),
        # ── tests ──
        Input("msms_missed_classic", "Classic MSUD cases MS/MS missed", 0, "of 22", "published", MENGLER.format("abstract, as given by PubMed"),
              "the abstract calls screening highly sensitive for classic MSUD; the registry reads 0 of 22", "Tests"),
        Input("msms_missed_variant", "Variant MSUD cases MS/MS missed", 2, "of 11", "published", MENGLER.format("abstract, as given by PubMed"),
              "the abstract says 2 variant cases were missed; whether they sit inside the 11 is not stated, and the larger miss share (2 of 11, not 2 of 13) is used, which favors the panel; the cases a panel could add "
              "are given Bessey's 'intermediate (detectable)' outcome (gain 6.07 QALYs) and a result in time, though these cases are by construction not detectable by MS/MS and the paper's 'other' category has no printed "
              "outcome: a panel-favoring transfer", "Tests"),
        Input("panel_sens_msud", "Panel sensitivity for MSUD", None, "share", "needed", CHEN.format("Table 2, p. 5, and Supplement 1, eTable 5"),
              "Chen's one MSUD case (type II) was missed by the panel (0 of 1), so no sensitivity can be estimated; the model shows 0, the group's 17 of 23, and 1 (best case). "
              "The miss was in interpretation, not sequencing (eTable 5): the first read reported one likely pathogenic DBT variant and a second of uncertain significance, and the case "
              "became diagnostic only when an indication-based reanalysis, prompted by the MS/MS result, upgraded the second variant with the infant's phenotype. 0 of 1 stays the input "
              "for the panel's own first read, because that reanalysis needed MS/MS to flag the infant first", "Tests"),
        Input("group_msms_tp_fn", "MS/MS: true positives, false negatives (the group)", (21, 2), "newborns", "proxy_published", CHEN.format("Table 3, p. 6"), "Chinese cutoffs", "Tests"),
        Input("group_panel_tp_fn", "Panel: true positives, false negatives (the group)", (17, 6), "newborns", "proxy_published", CHEN.format("Table 3, p. 6"),
              "indication-based reanalysis found candidate variants in 5 of the 6 misses; Supplement 1, eTable 5: 2 became diagnostic (short-chain acyl-CoA dehydrogenase deficiency and MSUD "
              "type II, a variant upgraded from uncertain significance), 3 indicative but not diagnostic (isobutyryl-CoA dehydrogenase, carnitine palmitoyltransferase II and primary carnitine "
              "deficiency), and 1 (multiple acyl-CoA dehydrogenase deficiency) carried ETFA variants, a gene outside the panel, found by exome sequencing", "Tests"),
        Input("group_msms_fp_tn", "MS/MS: false positives, true negatives (the group)", (376, 29_055), "newborns", "proxy_published", CHEN.format("Table 3, p. 6"), "Chinese cutoffs; 146 inconclusive results are left out of every arm alike", "Tests"),
        Input("group_panel_fp_tn", "Panel: false positives, true negatives (the group)", (7, 29_424), "newborns", "proxy_published", CHEN.format("Table 3, p. 6"),
              "a Chinese panel and cutoffs; no US panel has this experience", "Tests"),
        Input("group_joint", "Joint detection: both, MS/MS only, panel only", (15, 6, 2), "cases", "proxy_published", CHEN.format("Table 2, p. 5, and Supplement 1, eTables 4 and 5"),
              "cases both tests missed cannot be seen, so the sensitivities are against cases at least one test caught; the 2 the panel alone found (eTable 4) are cblC methylmalonic aciduria "
              "with homocystinuria (MMACHC) and citrin deficiency (SLC25A13), each below the MS/MS cutoffs on the first test; the 6 MS/MS alone found are eTable 5's", "Tests"),
        Input("group_fp_overlap", "Newborns false positive on both tests", None, "newborns", "needed", CHEN.format("Table 3, p. 6"), "not printed as a count. Chen's flowchart (p. 4) implies none: the 343 infants positive on both screens equal the 343 affected infants both tests detected (Table 2), so no unaffected infant was positive "
              "on both, and the 454 positive on the panel alone less the 59 affected leave 395, exactly the flowchart's unaffected count. Derived, with caveats: 16 infants were lost to follow-up, 1 panel and 146 MS/MS "
              "results were inconclusive, and the flowchart's biochemical screen is all three tests. The model's default is none; complete overlap (all seven) is carried as an OUTER bound the flowchart does not support", "Tests"),
        Input("qc_fail", "Panel results lost to a failed quality control (redrawn)", (388, 29_989), "newborns", "proxy_published", CHEN.format("p. 4"), "Chinese centers", "Tests"),
        Input("fp_msud_old", "MSUD false positives, old Dutch algorithm", (17, 2.5, 170_000), "cases, years, births a year", "proxy_published", MARTENS.format("section 3.4 and p. 2"),
              "Dutch cutoffs; a US rate is NEEDED", "Tests"),
        Input("fp_msud_new", "MSUD false positives, with the Xle/Phe ratio", (4, 2.5, 170_000), "cases, years, births a year", "proxy_published", MARTENS.format("section 3.4 and p. 2"),
              "no added false negatives is the paper's claim, from an evaluation (Stroek 2020) not in hand; the model keeps sensitivity unchanged and says so", "Tests"),
        # ── prices (2026 USD) ──
        Input("c_confirm", "Confirmation work-up of a screen-positive child (US)", _registry_bundle(), "USD, CY2026", "published", "registry row ped107, `web:cms-clfs-2026` and `web:cms-pfs-2026-rvu`", "a US bundle of tests; no visit; it is the MSUD bundle and is applied to every true positive in the wider group, whose confirmations differ by condition and are not priced in any paper in hand", "Prices"),
        Input("c_fp", "Work-up of a false-positive child", fp.value, "USD, 2026", "proxy_published", MARTENS.format("Table 5, p. 7") + "; EUR 150 + 29 + 2,001 = 2,180",
              "a transfer, not a US price, and a lower bound: " + fp.label + "; the paper states no price year, 2024 is assumed; it is the Dutch MSUD work-up and is applied to every false positive in the wider group (PKU, SCAD, "
              "cblC and the other analytes), whose work-ups are not priced in any paper in hand", "Prices"),
        Input("c_redraw", "Second heel puncture (redraw after a failed panel run), without the laboratory analysis", redraw.value, "USD, 2026", "proxy_published", MARTENS.format("Table 3, p. 6") + "; EUR 26 + 3 + 150 = 179",
              "a transfer, not a US price; the paper prints the table for CAH and totals EUR 272 with EUR 94 for laboratory analysis (its components sum to EUR 273, one euro above its printed total; the components are used), "
              "which is left out here because the panel's own re-run is already carried by the factor (1 + q_fail)", "Prices"),
        Input("c_ratio", "Added screening cost of the Xle/Phe ratio (arm A0')", 0.0, "USD per birth", "published", MARTENS.format("section 3.4, p. 6"),
              "the paper: the ratio did not increase the cost of the screening itself", "Prices"),
        Input("c_panel", "Price of the gene panel", None, "USD", "needed", "", gap + "; the model gives the price at which each arm breaks even instead", "Prices"),
        Input("c_phasing", "Parental phasing test", None, "USD", "needed", "", gap + " (7 of 55 families tested carried both variants on one chromosome, Chen p. 4); not charged, so every threshold is an upper bound", "Prices"),
        # ── outcomes: Bessey Table 2 and its survival text, rebuilt at 3% ──
        Input("utilities", "Utility of each long-term state (normal, mild, moderate, severe)", (1.0, 0.721, 0.503, 0.075), "QALY weight", "proxy_published", BESSEY.format("Table 2, p. 7"),
              "adult EQ-5D visual analogue scale values, applied to infants", "Outcomes"),
        Input("shares_classic_early", "Classic MSUD found by screening: shares of the four states", _msud.SHARES[("classic", "early")], "share", "proxy_published", BESSEY.format("Table 2, p. 7"), "expert opinion", "Outcomes"),
        Input("shares_classic_late", "Classic MSUD found by symptoms: shares of the four states", _msud.SHARES[("classic", "late")], "share", "proxy_published", BESSEY.format("Table 2, p. 7"), "expert opinion", "Outcomes"),
        Input("shares_variant_early", "Intermediate MSUD found by screening: shares of the four states", _msud.SHARES[("variant", "early")], "share", "proxy_published", BESSEY.format("Table 2, p. 7"), "expert opinion", "Outcomes"),
        Input("shares_variant_late", "Intermediate MSUD found by symptoms: shares of the four states", _msud.SHARES[("variant", "late")], "share", "proxy_published", BESSEY.format("Table 2, p. 7"), "expert opinion", "Outcomes"),
        Input("mortality_classic", "Classic MSUD first-month mortality: found by screening, found by symptoms", _msud.MORTALITY_CLASSIC, "share", "proxy_published", BESSEY.format("p. 6"),
              "expert elicitation; the paper prints ranges of 5% to 10% and 20% to 50%; normal survival after the first month, and for intermediate MSUD throughout", "Outcomes"),
        Input("bessey_printed", "Bessey's printed lifetime QALYs for MSUD at 1.5%: no screening, screening, incremental", (14.17, 24.73, 10.56), "QALYs", "proxy_published", BESSEY.format("Table 1, p. 4"),
              "compared with the rebuild at 1.5%: the increment is consistent, the levels are not reproduced", "Outcomes"),
        Input("case_costs", "US crisis cost and lifetime management and disability cost of an MSUD child", None, "USD", "needed", "",
              gap + "; Bessey's supplementary Tables S2f, S3a and S3b are now in hand and rebuilt at 3% in `econ/pathways/reproductive/msud_lifetime_cost.py` "
              "(a UK health-care-sector lower bound per screen-detected child, used by the carrier-couple rows); this model still charges no case cost, because the cost by route "
              "of detection needs the crisis frequency of each route, which the supplement does not print", "Outcomes"),
        Input("fp_disutility", "Parental QALY loss after a false-positive result", None, "QALYs", "needed", "", gap + " (Martens, p. 7, did not quantify it); not charged, so false positives cost less here than in life", "Outcomes"),
        Input("group_outcomes", "QALY gain of early detection for each case in the wider group (cblC methylmalonic acidemia, citrin deficiency)", None, "QALYs", "needed", "",
              gap + "; the model shows the price each possible gain would justify, and the one proxy it carries (classic MSUD's rebuilt gain) rests on a structure that does not reproduce the paper's levels", "Outcomes"),
        # ── timing ──
        Input("onset_classic", "Classic MSUD: day of life by which encephalopathy begins", 4, "days", "published", GENEREVIEWS, "encephalopathy by days 4 to 6, coma by days 7 to 10, as read by the pediatric registry's row ped107 (GeneReviews was not re-read here); the earliest day is used, which favors the panel", "Timing"),
        Input("onset_variant", "Intermediate MSUD and the wider group: onset limits the panel's turnaround", None, "days", "assumption", "",
              "treated as not binding (onset in later infancy or childhood with illness), the panel's best case; the onsets of cblC and citrin deficiency are not in hand", "Timing"),
        Input("panel_turnaround", "Panel result time", (3, 7, 14, 18), "days (scenarios)", "needed", "", "NEEDED: Chen reports none; 18 days is the registry's genome report time; the model shows a panel in time and one too late", "Timing"),
    )


def val(key: str) -> Any:
    """The value of one input, by key."""
    return next(i for i in inputs() if i.key == key).value


# ── the arithmetic, in the order of the docstring ───────────────────────────────────────────────────────────────

def wilson_interval(k: int, n: int, z: float = 1.959964) -> tuple[float, float]:
    """The Wilson score 95% interval for k of n, the method that reproduces the intervals Chen prints (17 of 23: 53.53% to 87.45%; 21 of 23: 73.20% to 97.58%).

    2 of 23 gives 2.4% to 26.8%; 0 of 22 gives an upper limit of 14.9%; 0 of 1 gives 79.3%: one case allows almost any sensitivity."""
    p = k / n
    denom = 1.0 + z * z / n
    centre = (p + z * z / (2.0 * n)) / denom
    half = z * math.sqrt(p * (1.0 - p) / n + z * z / (4.0 * n * n)) / denom
    return max(0.0, centre - half), min(1.0, centre + half)


def life_expectancy(rate: float) -> float:
    """The discounted life expectancy at birth in years, from the vendored SSA 2023 table, both sexes equally weighted (births are about 51% male; the effect is under 0.2%)."""
    total = 0.0
    for sex in ("Male", "Female"):
        curve = _survival.survival_curve(0, sex)
        total += _survival.life_years(curve, rate, terminal_ex=_mortality.published_ex(sex)[curve.terminal_age])
    return total / 2.0


def utility_of(shares: tuple[float, ...]) -> float:
    """The mean utility of a morbidity distribution: SUM_j share_j x u_j."""
    return sum(s * u for s, u in zip(shares, val("utilities"), strict=True))


def case_qalys(subtype: str, route: str, rate: float | None = None) -> float:
    """The discounted lifetime QALYs of one case: L(r) x (1 - first-month mortality) x the mean utility of its long-term states (subtype 'classic' or 'variant', route 'early' or 'late')."""
    r = _params.value("discount_rate") if rate is None else rate
    m = dict(zip(("early", "late"), val("mortality_classic"), strict=True))[route] if subtype == "classic" else 0.0
    return life_expectancy(r) * (1.0 - m) * utility_of(val(f"shares_{subtype}_{route}"))


def gain(subtype: str, rate: float | None = None) -> float:
    """G(k): the QALYs a case of subtype k gains by being found by screening instead of by symptoms."""
    return case_qalys(subtype, "early", rate) - case_qalys(subtype, "late", rate)


def msud_cases() -> tuple[float, float]:
    """The classic and the variant MSUD cases per N births: N x (counted / births counted) x each subtype's share of the screen-detected cases."""
    inc = val("msud_cases_counted") / val("msud_births_counted")
    c, v = val("msud_classic_cases"), val("msud_variant_cases")
    return N * inc * c / (c + v), N * inc * v / (c + v)


def bessey_check() -> dict[str, Any]:
    """The rebuild beside the paper's printed lifetime QALYs for MSUD, at the paper's own 1.5%, the screen-detected case mix applied to the rebuilt per-case outcomes.

    THE INCREMENT IS CONSISTENT (10.91 against 10.56, +3.3%) AND THE LEVELS ARE NOT REPRODUCED (36.9 and 26.0 against 24.73 and 14.17: 1.49 and 1.83 times the paper's, with different ratios). So the agreement on the
    increment is a consistency check on a structure that differs from the paper's (its life table is printed neither in the paper nor in its supplement, whose Figure S2 shows age-specific QALYs only as a chart), not a reproduction of it."""
    c, v = val("msud_classic_cases"), val("msud_variant_cases")
    mix = lambda f: (c * f("classic") + v * f("variant")) / (c + v)  # noqa: E731
    gain_mix = mix(lambda k: gain(k, 0.015))
    screened = mix(lambda k: case_qalys(k, "early", 0.015))
    unscreened = mix(lambda k: case_qalys(k, "late", 0.015))
    none_printed, screen_printed, inc_printed = val("bessey_printed")
    return {"rate": 0.015, "rebuilt_incremental": gain_mix, "printed_incremental": inc_printed, "relative_difference": gain_mix / inc_printed - 1.0,
            "rebuilt_screened": screened, "printed_screened": screen_printed, "rebuilt_unscreened": unscreened, "printed_unscreened": none_printed,
            "level_ratio_screened": screened / screen_printed, "level_ratio_unscreened": unscreened / none_printed,
            "note": "the increment is consistent with the paper's; its levels (14.17 and 24.73) are not reproduced, so the structure differs and the check is not a reproduction"}


def subtype_gains() -> dict[str, float]:
    return {"classic": gain("classic"), "variant": gain("variant")}


def _early(arm: str, n: float, s_m: float, s_g: float, p_t: float) -> float:
    """E(arm): the cases of one subtype found early (MS/MS timing is already inside the outcome probabilities of Table 2)."""
    if arm in ("A0", "A0p", "A2"):
        return n * s_m
    if arm == "A1":
        return n * (s_m + (1.0 - s_m) * s_g * p_t)
    if arm == "A3":
        return n * s_g * p_t
    raise ValueError(f"unknown arm {arm!r}")


def fp_per_n(kind: str) -> float:
    """MSUD false positives per N births from Martens's counts: cases / (years x births a year) x N."""
    cases, years, births = val(f"fp_msud_{kind}")
    return cases / (years * births) * N


def panel_cost_per_birth() -> float:
    """What every panel arm pays per birth apart from the price: q_fail x c_redraw."""
    lost, total = val("qc_fail")
    return lost / total * val("c_redraw")


def thresholds_for(delta_q: float, delta_c: float, *, panel_level_cost: float = 0.0) -> dict[str, Any]:
    """NMB(lambda) = lambda x DQ - DC and the price c* at which a panel arm breaks even, at the registry's lambda and each of the project's thresholds.

    `ceiling` is NMB / N before any panel-level cost: the most the slice could add to a price per birth tested. `price` charges `panel_level_cost` per birth (the redraws) and divides by (1 + q_fail): the price if the slice
    had to carry the panel alone."""
    lost, total = val("qc_fail")
    q = lost / total
    out: dict[str, Any] = {}
    for name, lam in (("base", val("wtp")), *((f"{int(t):d}", t) for t in THRESHOLDS)):
        nmb = lam * delta_q - delta_c
        out[name] = {"lambda": lam, "nmb": nmb, "ceiling": nmb / N, "price": (nmb - N * panel_level_cost) / (N * (1.0 + q))}
    return out


def cost_effectiveness(delta_q: float, delta_c: float) -> dict[str, Any]:
    """The incremental cost-effectiveness ratio of a change against A0, DC / DQ, and the quadrant it sits in. It is undefined where DQ is 0, and it is NOT a ratio to compare across quadrants: a change that costs less
    and loses QALYs (south-west) is good only if the saving per QALY lost exceeds lambda."""
    if delta_q > 0.0:
        if delta_c <= 0.0:
            return {"value": None, "quadrant": "dominant", "text": "more QALYs at no more cost: dominant"}
        return {"value": delta_c / delta_q, "quadrant": "north-east", "text": f"{fmt.money(delta_c / delta_q)} per QALY gained"}
    if delta_q < 0.0:
        if delta_c >= 0.0:
            return {"value": None, "quadrant": "dominated", "text": "fewer QALYs at no less cost: dominated"}
        return {"value": delta_c / delta_q, "quadrant": "south-west", "text": f"saves {fmt.money(delta_c / delta_q)} per QALY lost"}
    if delta_c < 0.0:
        return {"value": None, "quadrant": "dominant", "text": "cost-saving at equal QALYs: dominant"}
    if delta_c > 0.0:
        return {"value": None, "quadrant": "dominated", "text": "costs more for no QALY gain: dominated"}
    return {"value": None, "quadrant": "no change", "text": "no change from A0"}


def icer_at_price(arm: dict[str, Any], price: float) -> dict[str, Any]:
    """ICER(c) = [DC + N x q_fail x c_redraw + N x (1 + q_fail) x c] / DQ for a panel arm at a panel price c per birth tested (an arm result of `msud_arm` or `group_arm`; no panel price for A0 and A0').

    At the break-even price this equals lambda by construction (the net monetary benefit is zero there)."""
    lost, total = val("qc_fail")
    q = lost / total
    extra = N * (1.0 + q) * price if arm["arm"] in PANEL_ARMS else 0.0
    return cost_effectiveness(arm["delta_qalys"], arm["delta_cost"] + arm["panel_level_cost"] + extra)


def msud_arm(arm: str, s_g: float, panel_in_time: bool) -> dict[str, Any]:
    """One arm in the MSUD slice at a panel sensitivity and a panel result time: cases found early, false positives, DQ, DC and the thresholds, all per N births, against A0."""
    n_c, n_v = msud_cases()
    s_c = 1.0 - val("msms_missed_classic") / val("msud_classic_cases")
    s_v = 1.0 - val("msms_missed_variant") / val("msud_variant_cases")
    p_c, p_v = (1.0 if panel_in_time else 0.0), 1.0
    g = subtype_gains()

    def totals(a: str) -> tuple[float, float, float]:
        e_c, e_v = _early(a, n_c, s_c, s_g, p_c), _early(a, n_v, s_v, s_g, p_v)
        # the panel's false positives are group-level (Chen) and are charged in the wider group, not here; A3's MSUD false positives cannot be separated from them, so A3 is left at A0's count
        fp = {"A0": fp_per_n("old"), "A0p": fp_per_n("new"), "A1": fp_per_n("old"), "A2": fp_per_n("old"), "A3": fp_per_n("old")}[a]
        return e_c, e_v, fp

    e_c, e_v, fp = totals(arm)
    b_c, b_v, b_fp = totals("A0")
    delta_q = (e_c - b_c) * g["classic"] + (e_v - b_v) * g["variant"]
    slice_cost = ((e_c + e_v) - (b_c + b_v)) * val("c_confirm") + (fp - b_fp) * val("c_fp") + (N * val("c_ratio") if arm == "A0p" else 0.0)
    panel_level = panel_cost_per_birth() if arm in PANEL_ARMS else 0.0
    row = {"arm": arm, "early_classic": e_c, "early_variant": e_v, "false_positives": fp, "delta_early": (e_c + e_v) - (b_c + b_v), "delta_qalys": delta_q,
           "delta_cost": slice_cost, "panel_level_cost": N * panel_level, "panel_sensitivity": s_g, "panel_in_time": panel_in_time,
           "thresholds": thresholds_for(delta_q, slice_cost, panel_level_cost=panel_level)}
    row["icer"] = icer_at_price(row, 0.0)
    return row


def group_counts() -> dict[str, float]:
    """The wider group as Chen counted it, scaled to N births: cases, unaffected, and the rates of each test."""
    cases, conclusive = val("group_cases"), val("group_conclusive")
    tp_m, fn_m = val("group_msms_tp_fn")
    fp_m, tn_m = val("group_msms_fp_tn")
    tp_g, fn_g = val("group_panel_tp_fn")
    fp_g, tn_g = val("group_panel_fp_tn")
    both, m_only, g_only = val("group_joint")
    n_g = N * cases / conclusive
    n_u = N - n_g
    return {"cases": n_g, "unaffected": n_u, "sens_m": tp_m / (tp_m + fn_m), "sens_g": tp_g / (tp_g + fn_g), "f_m": fp_m / (fp_m + tn_m), "f_g": fp_g / (fp_g + tn_g),
            "s_both": both / cases, "s_m_only": m_only / cases, "s_g_only": g_only / cases}


def group_arm(arm: str, g: float, *, overlap: str = "none", panel_only: float | None = None, critical: bool = False) -> dict[str, Any]:
    """One arm in the wider group, per N births of Chen's cohort, with every early-detected case gaining `g` QALYs (the named gap).

    `overlap` is the unreported share of the panel's false positives that MS/MS also flags: 'none' (the union is largest) or 'all' (the union is MS/MS's alone). A2 is bounds, not a number: with `critical` False it is
    the both-positive rule (no case MS/MS alone finds is time-critical), whose false positives are the overlap; with `critical` True every one is, and A2 is A0. `panel_only` replaces the share of cases only the panel
    finds (2 of 23) for the A1 sensitivity rows; MS/MS then finds the rest, 1 - panel_only of them."""
    k = group_counts()
    n_g, n_u = k["cases"], k["unaffected"]
    f_mg = 0.0 if overlap == "none" else k["f_g"]
    sens_m = k["sens_m"] if panel_only is None else 1.0 - panel_only
    if arm == "A0":
        tp, fp = n_g * sens_m, n_u * k["f_m"]
    elif arm == "A1":
        tp, fp = n_g, n_u * (k["f_m"] + k["f_g"] - f_mg)          # every case either test finds
    elif arm == "A2":
        tp, fp = (n_g * sens_m, n_u * k["f_m"]) if critical else (n_g * k["s_both"], n_u * f_mg)
    elif arm == "A3":
        tp, fp = n_g * k["sens_g"], n_u * k["f_g"]
    else:
        raise ValueError(f"unknown arm {arm!r} for the wider group")
    b_tp, b_fp = n_g * sens_m, n_u * k["f_m"]
    delta_early = tp - b_tp
    delta_q = delta_early * g
    slice_cost = delta_early * val("c_confirm") + (fp - b_fp) * val("c_fp")
    panel_level = panel_cost_per_birth() if arm in PANEL_ARMS else 0.0
    row = {"arm": arm, "overlap": overlap, "critical": critical, "true_positives": tp, "false_positives": fp, "referrals": tp + fp, "delta_early": delta_early, "delta_false_positives": fp - b_fp,
           "g": g, "delta_qalys": delta_q, "delta_cost": slice_cost, "panel_level_cost": N * panel_level, "thresholds": thresholds_for(delta_q, slice_cost, panel_level_cost=panel_level)}
    row["icer"] = icer_at_price(row, 0.0)
    return row


def breakeven_gain(arm: str, lam: float, *, overlap: str = "none", panel_only: float | None = None) -> float | None:
    """The smallest QALY gain per extra early-detected case at which an arm's break-even price is above zero at lambda: g* = (slice cost + panel-level cost) / (lambda x extra cases). None when the arm finds no extra cases."""
    a = group_arm(arm, 0.0, overlap=overlap, panel_only=panel_only)
    if a["delta_early"] <= 0.0:
        return None
    return (a["delta_cost"] + a["panel_level_cost"]) / (lam * a["delta_early"])


def chen_recomputed() -> dict[str, float]:
    """Chen's printed performance figures recomputed from the counts typed here (a check on the transcription): MS/MS 91.30%, 98.72%, 5.29%; panel 73.91%, 99.98%, 70.83%."""
    tp_m, fn_m = val("group_msms_tp_fn")
    fp_m, tn_m = val("group_msms_fp_tn")
    tp_g, fn_g = val("group_panel_tp_fn")
    fp_g, tn_g = val("group_panel_fp_tn")
    return {"msms_sensitivity": tp_m / (tp_m + fn_m), "msms_specificity": tn_m / (tn_m + fp_m), "msms_ppv": tp_m / (tp_m + fp_m),
            "panel_sensitivity": tp_g / (tp_g + fn_g), "panel_specificity": tn_g / (tn_g + fp_g), "panel_ppv": tp_g / (tp_g + fp_g)}


def martens_recomputed() -> dict[str, float]:
    """Martens's printed figures recomputed: 13 false positives avoided in 2.5 years is 5.2 a year, and EUR 2,180 each is EUR 11,336 a year; the work-up is EUR 150 + 29 + 2,001."""
    cases_old, years, _ = val("fp_msud_old")
    cases_new, _, _ = val("fp_msud_new")
    per_year = (cases_old - cases_new) / years
    return {"avoided_per_year": per_year, "cost_reduction_eur": per_year * (150.0 + 29.0 + 2001.0), "workup_eur": 150.0 + 29.0 + 2001.0}


def gaps() -> tuple[dict[str, str], ...]:
    """The named gaps: what is not in hand, what it would change, and what each result assumes in its place."""
    return (
        {"key": "panel_sens_msud", "gap": "The panel's sensitivity for MSUD", "from": "a panel with MSUD cases (Chen's supplement, eTables 4 and 5, is in hand: its one case was a miss in interpretation, and one case cannot give a sensitivity)",
         "effect": "Decides how much of the cases MS/MS misses (variant MSUD) a panel could find. Shown at 0, 17 of 23 and 1."},
        {"key": "c_panel", "gap": "The panel's price", "from": "US laboratory list prices or CMS CLFS", "effect": "The model gives the break-even price instead; the price enters every cost as N x (1 + q_fail) x price."},
        {"key": "panel_turnaround", "gap": "The panel's result time", "from": "the laboratory's specification", "effect": "Classic MSUD reaches encephalopathy by days 4 to 6: a panel that reports later cannot change its outcome."},
        {"key": "c_phasing", "gap": "The parental phasing test's price", "from": "CMS CLFS", "effect": "Not charged, so every threshold price is an upper bound."},
        {"key": "case_costs", "gap": "US crisis cost and lifetime management and disability cost", "from": "HCUP by ICD-10 E71.0; the crisis frequency by route of detection; US cost-of-illness studies",
         "effect": "Early detection moves costs both ways (diet from birth, fewer crises and less disability). Not charged: every result is health value less screening-side costs. Where carrier-couple "
                   "rows print an MSUD child's cost, they carry Bessey's supplementary unit costs rebuilt at 3% (`msud_lifetime_cost`) as a flagged transfer under the owner's rule of 2026-10-15; this model "
                   "does not, because the difference between early and late detection needs each route's crisis frequency, which the supplement does not print."},
        {"key": "fp_disutility", "gap": "Parental QALY loss after a false-positive result", "from": "a published US false-positive disutility study", "effect": "Not charged, so a false positive costs less here than in life; it would favor arms with fewer."},
        {"key": "group_outcomes", "gap": "The QALY gain of early detection for the wider group", "from": "a US outcome study for cblC methylmalonic acidemia and for citrin deficiency",
         "effect": "Without it the wider group has no value, only counts: the price each possible gain would justify is shown."},
        {"key": "group_fp_overlap", "gap": "The overlap of the two tests' false positives: not printed as a count", "from": "Chen's authors, to confirm what the flowchart implies",
         "effect": "Chen's flowchart implies none (derived, with caveats: 16 lost to follow-up; 1 panel and 146 MS/MS results inconclusive; its biochemical screen is all three tests). The model's default is none and it carries "
                   "complete overlap as an outer bound the flowchart does not support; the two bound the false positives of A1 and A2."},
        {"key": "fp_us", "gap": "US false-positive rates (for MSUD, and for MS/MS across the wider group) and a work-up cost for the group's other analytes", "from": "state program data (NewSTEPs or CLIR) and US cost studies",
         "effect": "The Dutch MSUD rate stands in and sets the saving of A0'; Chen's 1,277 per 100,000 is a Chinese-cutoff rate and, priced at MSUD's work-up for every analyte, sets how much A2 and A3 save by dropping MS/MS false positives."},
        {"key": "c_msms", "gap": "MS/MS's own price", "from": "state program fee schedules", "effect": "Saved only when MS/MS is not run (A3), so A3's cost side is overstated; the other arms keep it."},
    )


@cache
def run() -> dict[str, Any]:
    """The whole result: the frame, the rebuilt outcomes and their check, the MSUD slice by panel sensitivity and timing, the wider group by gain, the inputs and the gaps."""
    panel_scenarios = (("Chen's one MSUD case (0 of 1)", 0.0), ("the group's panel sensitivity, 17 of 23 (a proxy)", val("group_panel_tp_fn")[0] / sum(val("group_panel_tp_fn"))), ("best case: every case MS/MS misses", 1.0))
    g_grid = (0.5, 1.0, 2.0, 5.0, subtype_gains()["classic"])
    cases_c, cases_v = msud_cases()
    msud = [{"label": label, "sensitivity": s, "in_time": t, "arms": [msud_arm(a, s, t) for a in ARMS]}
            for label, s in panel_scenarios for t in (True, False)]
    low, high = wilson_interval(val("group_joint")[2], val("group_cases"))
    lams = {"base": val("wtp"), **{f"{int(t):d}": t for t in THRESHOLDS}}
    def arms_at(g: float) -> dict[str, dict[str, Any]]:
        out = {a: {ov: group_arm(a, g, overlap=ov) for ov in ("none", "all")} for a in ("A0", "A1", "A3")}
        out["A2"] = {"none": group_arm("A2", g, overlap="none"), "all": group_arm("A2", g, overlap="all"), "critical": group_arm("A2", g, critical=True)}
        return out
    group = {"counts": group_counts(), "arms": arms_at(0.0), "by_gain": [{"g": g, "arms": arms_at(g)} for g in g_grid],
             "panel_only_interval": {"low": low, "high": high, "rows": [{"g": g, "low": group_arm("A1", g, overlap="all", panel_only=low), "high": group_arm("A1", g, overlap="none", panel_only=high)} for g in g_grid]},
             "breakeven_gain": {ov: {name: breakeven_gain("A1", lam, overlap=ov) for name, lam in lams.items()} for ov in ("none", "all")}}
    return {"label": LABEL, "n": N, "wtp": val("wtp"), "thresholds": THRESHOLDS, "discount_rate": val("discount_rate"),
            "life_expectancy": {"rate": val("discount_rate"), "years": life_expectancy(val("discount_rate")), "source": SSA},
            "cases": {"classic": cases_c, "variant": cases_v},
            "outcomes": {"gains": subtype_gains(), "qalys": {s: {r: case_qalys(s, r) for r in ("early", "late")} for s in ("classic", "variant")}, "check": bessey_check()},
            "fp_per_n": {"old": fp_per_n("old"), "new": fp_per_n("new")}, "panel_scenarios": panel_scenarios, "msud": msud, "group": group,
            "inputs": inputs(), "gaps": gaps(),
            "bounds": {"panel_msud": wilson_interval(0, 1), "msms_classic_miss": wilson_interval(0, val("msud_classic_cases")),
                       "panel_only_share": wilson_interval(val("group_joint")[2], val("group_cases"))}}


# ── the page's words and the CSV, written here so the renderer adds none ───────────────────────────────────────

def per_birth(value: float) -> str:
    """A price per birth in dollars and cents. `core.format.money` prints whole dollars from $1 up, which would show $3.71 as $4 and hide that these thresholds are a few dollars at most; this is the same
    exception `voi` takes for small per-person values (the money-formatter ratchet counts function names, and this one is not a copy of `money`)."""
    return f"-${-value:,.2f}" if value < 0 else f"${value:,.2f}"


def _arm(result: dict[str, Any], scenario: int, arm: str, in_time: bool = True) -> dict[str, Any]:
    sc = next(x for x in result["msud"][scenario * 2:scenario * 2 + 2] if x["in_time"] == in_time)
    return next(a for a in sc["arms"] if a["arm"] == arm)


def page_text(v: dict[str, Any]) -> dict[str, Any]:
    """The page's prose: what the model says, computed from the result, and the notes. Every sentence that travels with the figures is written here."""
    lam = v["wtp"]
    best = _arm(v, 2, "A1")
    a0p = _arm(v, 0, "A0p")
    g = v["group"]
    k = g["counts"]
    a1 = g["arms"]["A1"]["none"]
    a2 = g["arms"]["A2"]["none"]
    a3 = g["arms"]["A3"]["none"]
    base = g["arms"]["A0"]["none"]
    lo, hi = v["group"]["panel_only_interval"]["low"], v["group"]["panel_only_interval"]["high"]
    be = g["breakeven_gain"]
    chk = v["outcomes"]["check"]
    gains = v["outcomes"]["gains"]
    zero, one_msud = v["bounds"]["msms_classic_miss"][1], v["bounds"]["panel_msud"]
    c_fp = val("c_fp")
    headline = (
        ("MSUD: the panel adds about nothing",
         f"Classic MSUD ({v['cases']['classic']:.2f} cases per {N:,} births): MS/MS found 22 of 22 in the German cohort, so there is nothing for a panel to add (the upper limit on the miss share is {zero:.1%}). "
         f"Variant MSUD ({v['cases']['variant']:.2f} per {N:,}): MS/MS missed 2 of 11. If a panel found every one of the cases MS/MS misses, in time, it would add {best['delta_early']:.3f} early-detected cases and "
         f"{best['delta_qalys']:.2f} QALYs per {N:,} births, worth at most {per_birth(best['thresholds']['120000']['ceiling'])} per birth tested at $120,000 per QALY "
         f"({per_birth(best['thresholds']['base']['ceiling'])} at the registry's ${lam:,.0f}). At Chen's own result for MSUD (0 of 1) it adds nothing."),
        ("If MSUD alone had to pay for a panel",
         f"Even in that best case the break-even price is negative: {per_birth(best['thresholds']['120000']['price'])} per birth at $120,000 and {per_birth(best['thresholds']['150000']['price'])} at $150,000, "
         f"because a panel's redraws after failed runs cost {per_birth(panel_cost_per_birth())} per birth before any price is charged. A positive price has to come from other conditions."),
        ("Chen's MSUD case",
         f"Chen's one MSUD case (type II) was caught by MS/MS and missed by the panel, so the panel's sensitivity for MSUD cannot be estimated: 0 of 1 allows anything from 0% to {one_msud[1]:.0%} "
         "(Wilson 95% interval). The model shows 0, the group's 17 of 23, and 1."),
        ("What would help MSUD without a panel",
         f"The Dutch program added the Xle/Phe ratio to its MS/MS algorithm. MSUD false positives fell from {v['fp_per_n']['old']:.1f} to {v['fp_per_n']['new']:.2f} per {N:,} births. At {fmt.money(c_fp)} a work-up "
         f"that saves {fmt.money(-a0p['delta_cost'])} per {N:,} births ({per_birth(-a0p['delta_cost'] / N)} per birth) at the same sensitivity, if the paper's claim of no added false negatives holds. "
         "The rates are Dutch; a US rate is a named gap."),
        ("The wider group is where a positive price could come from",
         f"In Chen's Chinese cohort the panel found {val('group_joint')[2]} of {val('group_cases')} cases of amino acid, organic acid and fatty acid oxidation disorders that MS/MS missed "
         f"(cblC methylmalonic acidemia and citrin deficiency; {lo:.1%} to {hi:.1%} of the cases at 95%). At Chen's rates, which are not US rates, that is {a1['delta_early']:.2f} extra early-detected cases per "
         f"{N:,} births. No supplied paper says what an early diagnosis is worth for either condition, so the model shows the break-even price for each possible gain: the panel can have a price above zero at "
         f"$120,000 per QALY only if each extra case gains more than {be['none']['120000']:.2f} QALYs ({be['all']['120000']:.2f} at the outer bound where the two tests' false positives overlap completely, which Chen's flowchart "
         "does not support)."),
        ("Filtering or replacing MS/MS trades false positives for cases",
         f"Using the panel to filter MS/MS positives (A2) cuts false positives from {base['false_positives']:,.0f} to between {a2['false_positives']:,.0f} and {g['arms']['A2']['all']['false_positives']:,.0f} per "
         f"{N:,} births, but loses {-a2['delta_early']:.1f} of {k['cases']:.0f} cases if none of the cases MS/MS alone finds is time-critical (it is A0 if all are); the panel alone (A3) loses {-a3['delta_early']:.1f}. "
         f"Which is better depends on the QALY gain per case and on the US false-positive rate, both named gaps, and Chen's 1,277 per 100,000 is a Chinese-cutoff rate. The false-positive saving "
         f"({fmt.money(-a2['delta_false_positives'] * c_fp)} per {N:,} births, {per_birth(-a2['delta_false_positives'] * c_fp / N)} per birth, for A2 with no overlap) is priced at MSUD's Dutch work-up for every analyte, "
         "standing in for PKU, SCAD, cblC and the rest, so it is an illustration, not an estimate."),
        ("How the outcomes are rebuilt",
         f"At {v['discount_rate']:.0%}, finding classic MSUD early gains {gains['classic']:.2f} QALYs and intermediate MSUD {gains['variant']:.2f} (Bessey's Table 2 and survival text, with the SSA life table: "
         f"{v['life_expectancy']['years']:.2f} discounted years at birth). At the paper's own {chk['rate']:.1%} the same rebuild gives {chk['rebuilt_incremental']:.2f} incremental QALYs for the paper's case mix against "
         f"{chk['printed_incremental']:.2f} printed ({chk['relative_difference']:+.1%}), but its levels, {chk['rebuilt_screened']:.1f} screened and {chk['rebuilt_unscreened']:.1f} not, are {chk['level_ratio_screened']:.2f} and "
         f"{chk['level_ratio_unscreened']:.2f} times the paper's {chk['printed_screened']:.2f} and {chk['printed_unscreened']:.2f}: the structure differs (its life table is printed neither in the paper nor in its supplement, whose Figure S2 shows age-specific QALYs only as a chart), "
         "so the agreement on the increment is a consistency check, not a reproduction. It weakens the wider group's row that borrows classic MSUD's gain, and the size of A3's losses. The paper's UK costs "
         "(1.5%, personal social services) are not used."),
    )
    notes = (
        ("Per 100,000 births", f"Every count and dollar figure is per {N:,} births unless it says per birth. Prices are in {_params.price_year()} dollars. The model is linear in the number of births."),
        ("The thresholds", "A break-even price is the price at which an arm's net monetary benefit against A0 is zero: (willingness to pay x QALYs gained - screening-side cost) / (births x (1 + the share of panel runs that fail)). "
                           "It is shown at the registry's willingness to pay and at the owner's four thresholds. The panel's own price is a named gap, so no arm is charged one."),
        ("Upper bounds", "The phasing test, the false-positive disutility and the case costs are not charged, and the best case on timing and sensitivity is shown, so every break-even price is an upper bound."),
        ("Two slices of one panel", "The MSUD slice and the wider group are two views of the same panel, not additions: the group includes Chen's one MSUD case. The panel's false positives are charged in the group, not in MSUD."),
        ("A0'", "A0' is not a panel arm and has no price to break even on: it is a change in cost at equal QALYs, which holds only if the Xle/Phe ratio adds no false negatives (the paper's claim, from an evaluation not in hand)."),
    )
    return {"title": "MSUD and the wider inborn errors: what a gene panel would add to US newborn screening", "label": LABEL,
            "intro": ("A model of five newborn-screening arms for maple syrup urine disease and for the wider group of amino acid, organic acid and fatty acid oxidation disorders, built from published figures only. "
                      "Every value that is uncertain is flagged where it is shown, with its paper in small type; a value no paper gives is a named gap, never a number."),
            "headline": headline, "notes": notes, "source": " ".join(PAPERS)}


def csv_text(v: dict[str, Any]) -> str:
    """The model's arm results as CSV, one row per slice, scenario and arm, from the same result as the page."""
    def num(x: Any) -> str:
        return "" if x is None else repr(float(x))
    head = ["slice", "scenario", "panel_sensitivity", "panel_in_time", "arm", "cases_found_early", "false_positives", "delta_qalys", "delta_cost_before_panel_price_usd", "panel_level_cost_usd",
            "ceiling_per_birth_base_usd", "price_alone_base_usd", "price_alone_50000_usd", "price_alone_100000_usd", "price_alone_120000_usd", "price_alone_150000_usd",
            "icer_at_zero_price_usd_per_qaly", "icer_quadrant"]
    lines = [",".join(head)]
    for sc in v["msud"]:
        for a in sc["arms"]:
            t = a["thresholds"]
            # an arm with no panel has no price to break even on: its cells are blank, as on the page (its ceiling per birth, which carries A0''s saving, is kept)
            prices = [num(t[name]["price"]) if a["arm"] in PANEL_ARMS else "" for name in ("base", "50000", "100000", "120000", "150000")]
            lines.append(",".join(['"msud"', '"' + sc["label"].replace('"', "'") + '"', num(sc["sensitivity"]), str(sc["in_time"]).lower(), a["arm"], num(a["early_classic"] + a["early_variant"]),
                                   num(a["false_positives"]), num(a["delta_qalys"]), num(a["delta_cost"]), num(a["panel_level_cost"]), num(t["base"]["ceiling"]), prices[0],
                                   prices[1], prices[2], prices[3], prices[4], num(a["icer"]["value"]), a["icer"]["quadrant"]]))
    for row in v["group"]["by_gain"]:
        for arm in ("A1", "A2", "A3"):
            for ov in (("none", "all", "critical") if arm == "A2" else ("none", "all")):
                a = row["arms"][arm][ov]
                t = a["thresholds"]
                lines.append(",".join(['"group"', f'"gain {row["g"]:.4g} QALYs per extra case; false-positive overlap {ov}"', "", "", arm, num(a["true_positives"]), num(a["false_positives"]), num(a["delta_qalys"]),
                                       num(a["delta_cost"]), num(a["panel_level_cost"]), num(t["base"]["ceiling"]), num(t["base"]["price"]), num(t["50000"]["price"]), num(t["100000"]["price"]),
                                       num(t["120000"]["price"]), num(t["150000"]["price"]), num(a["icer"]["value"]), a["icer"]["quadrant"]]))
    return "\n".join(lines) + "\n"


__all__ = [
    "ARMS",
    "ARM_NAMES",
    "LABEL",
    "PANEL_ARMS",
    "THRESHOLDS",
    "Input",
    "N",
    "bessey_check",
    "case_qalys",
    "chen_recomputed",
    "cost_effectiveness",
    "csv_text",
    "gain",
    "gaps",
    "group_arm",
    "group_counts",
    "icer_at_price",
    "inputs",
    "life_expectancy",
    "martens_recomputed",
    "msud_arm",
    "msud_cases",
    "page_text",
    "per_birth",
    "run",
    "subtype_gains",
    "thresholds_for",
    "val",
    "wilson_interval",
]
