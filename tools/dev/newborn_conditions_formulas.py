# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Write the project's formulas document for the newborn SMA and MCAD models (P2.1, 2026-11-30): each condition's formulas with their named
parameters, worked on the model's own numbers, every input with its provenance label, flag and paper, the arms, the break-even prices, the
scenarios, and the check against the published model it follows.

Layer: outside the product (developer tooling). Written FROM `econ/program/newborn_mcad.py` and `econ/program/newborn_sma.py`, never typed
beside them, so a number in the document is the number the model gives (`tests/unit/test_newborn_mcad_sma_p21.py` recomputes the worked
lines). The default file is written to the Desktop, a read-only copy, in no repository.

    python -m tools.dev.newborn_conditions_formulas [--out PATH]
"""
from __future__ import annotations

import argparse
import sys
from datetime import date
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from core import format as fmt  # noqa: E402
from econ.program import newborn_cf as cf  # noqa: E402
from econ.program import newborn_iem as nm  # noqa: E402
from econ.program import newborn_krabbe as krabbe  # noqa: E402
from econ.program import newborn_mcad as mcad  # noqa: E402
from econ.program import newborn_pku as pku  # noqa: E402
from econ.program import newborn_pompe as pompe  # noqa: E402
from econ.program import newborn_scid as scid  # noqa: E402
from econ.program import newborn_sma as sma  # noqa: E402
from econ.program import newborn_xald as xald  # noqa: E402


def default_path(day: date | None = None) -> Path:
    day = day or date.today()
    return Path.home() / "Desktop" / f"GenomeLens newborn screening model formulas {day.isoformat()}.md"


def _v(x) -> str:
    if isinstance(x, dict):
        return "; ".join(f"{' '.join(k) if isinstance(k, tuple) else k}: {_v(v)}" for k, v in x.items())
    if isinstance(x, tuple):
        return ", ".join(f"{y:.4g}" if isinstance(y, float) else _v(y) for y in x)
    if isinstance(x, float):
        return f"{x:,.6g}"
    return f"{x:,}" if isinstance(x, int) else str(x)


def _inputs_table(mod) -> list[str]:
    out = ["| Input | Value | Unit | Label | Flag | Source | Scenarios shown |", "|---|---|---|---|---|---|---|"]
    for i in mod.inputs():
        sc = "; ".join(f"{_v(v)} ({s})" for v, s in i.scenarios)
        out.append(f"| {i.label} | {_v(i.value)} | {i.unit} | {i.provenance} | {i.flag} | <small>{i.cite}</small> | {sc} |")
    return out


def _arms_table(v, names, extra: tuple[str, ...]) -> list[str]:
    head = ["Arm", "Cases", "False positives", *[e.replace("_", " ") for e in extra], "QALYs", "Cost (USD 2026)"]
    out = ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)]
    for a, r in v["arms"].items():
        out.append(f"| {names[a]} | {r['cases']:.3f} | {r['false_positives']:.3f} | " + " | ".join(f"{r[e]:.3f}" for e in extra)
                   + f" | {r['qalys']:,.2f} | {fmt.money(r['cost'])} |")
    return out


def _comparisons(v) -> list[str]:
    out = ["A genomic arm is charged no genome price: its cost and ICER are at a price of $0, and its net monetary benefit per birth is the genome's "
           "break-even price. For the other arms, whose test is charged, it is the headroom left at that willingness to pay.", "",
           "| Comparison | QALYs | Cost (USD 2026) | ICER | Net monetary benefit per birth: registry lambda | $50,000 | $100,000 | $120,000 | $150,000 |",
           "|---|---|---|---|---|---|---|---|---|"]
    for k, c in v["comparisons"].items():
        t = c["thresholds"]
        out.append(f"| {k.replace('_vs_', ' vs ')} | {c['delta_qalys']:+.3f} | {fmt.money(c['delta_cost'])} | {c['icer']['text']} | "
                   + " | ".join(nm.per_birth(t[n]["price_per_birth"]) for n in ("base", "50000", "100000", "120000", "150000")) + " |")
    return out


def _scenarios(rows, keys) -> list[str]:
    out = ["| Input | Value | Source | " + " | ".join(f"{k.replace('_vs_', ' vs ')}: QALYs, cost, ICER" for k in keys) + " |", "|---|---|---|" + "---|" * len(keys)]
    for r in rows:
        cells = [f"{r[k]['delta_qalys']:+.2f}, {fmt.money(r[k]['delta_cost'])}, {r[k]['icer']['text']}" for k in keys]
        out.append(f"| {r['label']} | {_v(r['value'])} | <small>{r['source']}</small> | " + " | ".join(cells) + " |")
    return out


def _simple_section(title: str, mod, structure: str, check: list[str]) -> list[str]:
    """One P2.2 condition: its structure (the module's own docstring paragraph), arms, comparisons, scenarios, check and inputs."""
    v = mod.run()
    return [f"## {title}", "", structure, "", "### Arms, per 100,000 births", "", *_arms_table(v, mod.ARM_NAMES, ("found_by_screening",)), "",
            *_comparisons(v), "", "### Scenarios, one input at a time", "", *_scenarios(v["scenarios"], ("a1_vs_a0", "a2_vs_a1")), "",
            *check, "", f"Not counted: {v['not_counted']}.", "", f"### {title} inputs", "", *_inputs_table(mod), ""]


def _input_name(mod, col: str) -> str:
    """An EVPPI column ("key", "key[1]", "key[screen] (common multiplier)") with the input's label."""
    key = col.split("[")[0].split(" (")[0]
    label = next((i.label for i in mod.inputs() if i.key == key), key)
    rest = col[len(key):]
    return f"{label} (`{key}`{rest})" if rest else f"{label} (`{key}`)"


PSA_METHOD = [
    "## Uncertainty: probabilistic sensitivity analysis and the value of information (P2.4)", "",
    "Each iteration draws one value of every uncertain input and runs all four arms on it (common random numbers). The screening decision is A1 (today's screen) "
    "against A0 (no screening), two options:", "",
    "    INMB_i = (lambda x DQ_i - DC_i) / N                              per birth, lambda = the registry's $118,891.36 per QALY (D-038), N = 100,000",
    "    P(cost-effective) = share of draws with INMB_i > 0",
    "    EVPI = mean(max(0, INMB_i)) - max(0, mean(INMB_i))               per birth; x 3,628,934 US births (CDC NCHS, 2024) per annual cohort",
    "    EVPPI(phi) = mean(max(0, g(phi_i))) - max(0, mean(g(phi_i)))     g = E[INMB | phi], a penalized spline on phi's sorted draws (Strong and Oakley 2013/2014)", "",
    "The genome is never priced, so for A2 (genome in place of the screen) and A3 (screen plus genome) against A1 the draws give the distribution of the genome's break-even "
    "price per birth, B_i; its EVPI and EVPPI are read at a genome price equal to mean(B), where that decision is closest to even. A cohort EVPI is one year's births, "
    "undiscounted, an upper bound on what resolving every input could be worth for that year. Standard errors: a bootstrap of the draws (Monte Carlo and smoother noise). "
    "Inputs are drawn independently (inputs sharing a source are not correlated), so no group EVPPI is given.", "",
    "Distributions: a printed distribution is used as printed, re-centered on the model's value (**Published**); a printed range or 95% CI gives a Beta (probabilities, "
    "utilities) or Gamma (costs, years) with mean = the base and SD = range / 3.92 (**Derived from published**); printed counts give a Jeffreys Beta's spread, re-centered "
    "(**Calculated from published data**); a point value alone gets an **Estimated** distribution by one convention: Gamma with a coefficient of variation of 25% for a "
    "cost, a span of years or a rare rate (40% for a cost transferred from another country), Beta with an effective sample size of 100 (published point) or 30 "
    "(estimate), Dirichlet(base x 100 or x 30) for shares. Conventions, owner's choices, list prices and scenario switches are held, each with its reason.", "",
]


def _provenance_of(r: dict, col: str) -> str:
    key = col.split("[")[0].split(" (")[0]
    return next((x["provenance"] for x in r["sampled"] if x["key"] == key), "")


CONVENTION_NOTE = ("A driver labeled Estimated is drawn by the stated convention (no source prints its uncertainty), so its rank reflects that convention, "
                   "not evidence about the input.")


def _psa_section(mod, r: dict) -> list[str]:
    s, wtp = r["screen"], r["wtp"]
    b = s["inmb_per_birth"]
    ce = ", ".join(f"{fmt.money(float(t))}: {p:.1%}" for t, p in s["prob_ce_at"].items())
    se = f" (SE {nm.per_birth(s['evpi_se'])})" if s.get("evpi_se") is not None else ""
    out = [f"### {r['name']}: uncertainty", "", f"*{r['n_draws']:,} draws, seed {r['seed']}, {r['n_bootstrap']} bootstrap resamples.*", "",
           "| A1 vs A0 (the screen against no screening), per birth | Value |", "|---|---|",
           f"| Net monetary benefit, deterministic | {nm.per_birth(b['deterministic'])} |",
           f"| Net monetary benefit, probabilistic mean (95% interval) | {nm.per_birth(b['mean'])} ({nm.per_birth(b['p2_5'])} to {nm.per_birth(b['p97_5'])}) |",
           f"| QALYs gained, mean (95% interval) | {s['delta_qalys_per_birth']['mean']:.5f} ({s['delta_qalys_per_birth']['p2_5']:.5f} to {s['delta_qalys_per_birth']['p97_5']:.5f}) |",
           f"| Cost added, mean (95% interval) | {nm.per_birth(s['delta_cost_per_birth']['mean'])} ({nm.per_birth(s['delta_cost_per_birth']['p2_5'])} to {nm.per_birth(s['delta_cost_per_birth']['p97_5'])}) |",
           f"| Probability the screen is cost-effective at {fmt.money(wtp)} per QALY | {s['prob_positive']:.1%} |",
           f"| ... at the owner's thresholds | {ce} |",
           f"| EVPI per birth | {nm.per_birth(s['evpi_per_birth'])}{se} |",
           f"| EVPI per US annual cohort (3,628,934 births) | {fmt.money(s['evpi_us_cohort'])} |", ""]
    rows = [e for e in s["evppi"] if e["evppi_per_birth"] > 1e-6][:5]
    if s["evpi_per_birth"] < 0.005 or not rows:
        out += [f"The inputs that matter most: none to this decision. Every draw but {min(s['prob_positive'], 1 - s['prob_positive']):.1%} falls on one side, "
                "so resolving any input would not change it (EVPI under half a cent per birth).", ""]
    else:
        out += ["The inputs that matter most to the screening decision (single-parameter EVPPI):", "",
                "| Input | Label | EVPPI per birth (SE) | Per US cohort | Share of EVPI |", "|---|---|---|---|---|"]
        for e in rows:
            sh = f"{e['share_of_evpi']:.0%}" if e["share_of_evpi"] is not None else ""
            out.append(f"| {_input_name(mod, e['input'])} | {_provenance_of(r, e['input'])} | {nm.per_birth(e['evppi_per_birth'])} ({nm.per_birth(e['se'] or 0.0)}) | {fmt.money(e['evppi_us_cohort'])} | {sh} |")
        out += ["", CONVENTION_NOTE] if any(_provenance_of(r, e["input"]) == "Estimated" for e in rows) else []
        out.append("")
    out += ["| The genome's break-even price per birth, against A1 | Deterministic | Mean (95% interval) | Median | P(above $0) | EVPI per birth at the mean price | Inputs that matter most |",
            "|---|---|---|---|---|---|---|"]
    for name, g in r["genome"].items():
        gb = g["breakeven_per_birth"]
        top = "; ".join(f"{_input_name(mod, e['input'])} [{_provenance_of(r, e['input'])}]" for e in g["evppi"][:3] if e["evppi_per_birth"] > 1e-6) or "none"
        out.append(f"| {name.replace('_vs_A1', '')} | {nm.per_birth(gb['deterministic'])} | {nm.per_birth(gb['mean'])} ({nm.per_birth(gb['p2_5'])} to {nm.per_birth(gb['p97_5'])}) | "
                   f"{nm.per_birth(gb['median'])} | {g['prob_breakeven_positive']:.1%} | {nm.per_birth(g['evpi_per_birth'])} | {top} |")
    out += ["", "Labels in brackets are the drivers' distributions' labels; " + CONVENTION_NOTE[0].lower() + CONVENTION_NOTE[1:]]
    out += ["", f"#### {r['name']}: the distributions", "", "| Input | Distribution | Label | Basis |", "|---|---|---|---|"]
    out += [f"| {x['label']} (`{x['key']}`) | {x['kind']} | {x['provenance']} | <small>{x['basis']}</small> |" for x in r["sampled"]]
    out += [f"| {x['label']} (`{x['key']}`) | held | | <small>{x['reason']}</small> |" for x in r["fixed"]]
    return [*out, ""]


def psa_sections(psa: dict[str, dict]) -> list[str]:
    from econ.program import newborn_psa as ps
    out = list(PSA_METHOD)
    for m in ps.MODELS:
        if m in psa:
            out += _psa_section(ps.module(m), psa[m])
    return out


def _second_tier_papers() -> tuple[str, ...]:
    from econ.program import second_tier as st
    return st.PAPERS[:1]


def second_tier_section() -> list[str]:
    """P2.5: the second-tier optimizer, MSUD in the Dutch program, written from `econ/program/second_tier.py`."""
    from econ.program import second_tier as st
    r = st.run()
    b, mt = r["base"], r["martens"]
    ins = b["inputs"]
    out = ["## Second-tier test optimizer: MSUD, the Xle/Phe ratio (P2.5)", "", f"*{st.LABEL}.*", "",
           "Tier 1 refers when Xle and Val are both >= 400 umol/L (the Netherlands, 2007-2017: 4 cases and 118 false positives in 1,963,465 screened). A "
           "second condition on one marker m at a cutoff c costs nothing (same blood spot). Per 100,000 births, against tier 1 alone:", "",
           "    FP(c) = FP0 x r(c)                                  r(c): the share of the 118 false positives at or above c (Stroek 2020, Table 2)",
           "    misses(c) = SUM_k n_k x P_miss,k(c)                 n_k: tier-1-positive cases of phenotype k",
           "    dNMB(c) = (c_fp + lambda x v) x (FP0 - FP(c)) - lambda x SUM_k n_k x P_miss,k(c) x G(k)",
           "    P_miss,k(c) = Phi((ln c - mu_k) / sigma_k), (mu_k, sigma_k) drawn from the lognormal's noninformative posterior on the patients' values", "",
           f"Inputs: lambda {fmt.money(ins['wtp']['value'])} per QALY; c_fp {fmt.money(ins['c_fp']['value'])} ({ins['c_fp']['source']}); FP0 {ins['fp0']['value']:.2f} per "
           f"100,000; incidence 1 in {1 / ins['incidence']['value']:,.0f} ({ins['incidence']['label']}), {ins['incidence']['flag']}; classic and variant cases per 100,000 "
           f"{b['n_per_100k']['classic']:.4f} and {b['n_per_100k']['variant']:.4f} (Mengler's 22:11 mix); G(classic) {ins['gain_classic']['value']:.2f} and G(variant) "
           f"{ins['gain_variant']['value']:.2f} QALYs (the MSUD model). A missed case's added costs are a named gap and are left out, so a miss is undervalued and the "
           "optimum leans toward higher cutoffs than a full costing would choose.", "",
           f"Patients who would be tier-1 positive (Xle >= 400; Val is mostly unprinted, so the AND rule is checked on Xle only): classic {b['evidence']['classic']} "
           f"(the four Dutch patients' phenotype is not printed; classic is an assumption, varied below), variant {b['evidence']['variant']} (literature, sampled after 72 hours).", "",
           "The base shares one log-scale sigma across the phenotypes (their published log SDs are alike); separate sigmas are a scenario. With three variant "
           "patients the posterior mean of P(miss) is pulled up by sigma's long tail, so the median is shown beside it.", "",
           "| Xle/Phe cutoff | False positives left of 118 | FP per 100,000 | Variant P(miss): mean, median (empirical, n) | Classic P(miss): mean, median | Expected loss from misses per 100,000: variant, classic | Patients below / all (95% upper bound on the share missed) | dNMB per 100,000, mean (95% interval) | P(best) |",
           "|---|---|---|---|---|---|---|---|---|"]
    for x in b["rows"]:
        v, c = x["p_miss"]["variant"], x["p_miss"]["classic"]
        d = x["dnmb_per_100k"]
        out.append(f"| >= {x['cutoff']:g} | {x['fp_remaining_of_118']} | {x['fp_per_100k']:.2f} | {v['mean']:.1%}, {v['median']:.1%} ({v['empirical']:.0%}, {v['n']}) | "
                   f"{c['mean']:.1%}, {c['median']:.1%} | {fmt.money(v['loss_per_100k'])}, {fmt.money(c['loss_per_100k'])} | "
                   f"{x['patients_below']} / {x['patients']} ({x['upper95_share_missed']:.0%}) | {fmt.money(d['mean'])} ({fmt.money(d['p2_5'])} to {fmt.money(d['p97_5'])}) | {x['prob_best']:.1%} |")
    best = b["best_by_expected_value"]
    out += ["", f"Tier 1 alone is the best choice in {b['prob_tier1_alone_best']:.0%} of posterior draws; by expected value the best cutoff is "
            f"{'>= ' + format(best, 'g') if best else 'none (tier 1 alone)'}. A cutoff pays only if it misses fewer than {b['breakeven_variant_miss']:.0%} of tier-1-positive "
            "variant cases (removing every false positive is worth c_fp x FP0; one missed variant case costs lambda x G(variant)). Constraint form: no Xle/Phe cutoff in "
            "Table 2 keeps the expected share of tier-1 cases missed at or below 0.1%, 1% or 5%, and the published patients cannot show it either way: 0 of 9 below 4 still "
            "allows up to 28% (exact one-sided 95% bound). The decision turns on variant MSUD's ratio, which rests on three published patients.", "",
            "| Scenario | Best by expected value | P(tier 1 alone best) | At >= 5: variant P(miss) mean; classic P(miss) mean | At >= 5: expected loss, variant; classic | Break-even variant miss share | Groups under 3 patients |",
            "|---|---|---|---|---|---|---|"]
    for name, o in (("base", b), *r["scenarios"].items()):
        bb = o["best_by_expected_value"]
        r5 = next(x for x in o["rows"] if x["cutoff"] == 5.0)
        v5, c5 = r5["p_miss"]["variant"], r5["p_miss"]["classic"]
        out.append(f"| {name} | {'>= ' + format(bb, 'g') if bb else 'tier 1 alone'} | {o['prob_tier1_alone_best']:.0%} | {v5['mean']:.1%}; {c5['mean']:.1%} | "
                   f"{fmt.money(v5['loss_per_100k'])}; {fmt.money(c5['loss_per_100k'])} | {o['breakeven_variant_miss']:.0%} | {', '.join(o['small_groups']) or 'none'} |")
    out += ["", "The tier-1 cutoff scenario at 340 changes only which patients count (none of the published patients falls between 340 and 400); Table 2's false "
            "positives are counted at 400, so that scenario keeps them.", "",
            f"Out-of-sample check (Martens 2024): after the Dutch program adopted Xle/Phe >= 5 in 2021, false positives fell from {mt['observed_counts'][0]} to "
            f"{mt['observed_counts'][1]} over {mt['years']:g} years each, {mt['observed_remaining']:.1%} remaining, against Stroek's projection of {mt['projected_remaining']:.1%} "
            f"for >= 5 at the 400 cutoff; {mt['note']} (about {mt['expected_cases_in_window']:.1f} cases expected in the window).", "",
            "| Marker | Patients | Lowest patient value | False positives left of 118 by cutoff (patients below) | Evidence |", "|---|---|---|---|---|"]
    for m in r["markers"]:
        cuts = "; ".join(f">= {c:g}: {v['fp_remaining_of_118']} ({v['patients_below']})" for c, v in m["cutoffs"].items())
        out.append(f"| {m['marker']} | {m['patients']} | {m['lowest_patient_value']:g} | {cuts} | {m['evidence']} |")
    out += ["", "Only Xle/Phe has patient values beyond the four Dutch patients; the other markers are shown, not ranked against it.", ""]
    return out


def fp_section() -> list[str]:
    """P2.6: the parents' burden of a false-positive screen on one footing, written from `econ/program/newborn_fp.py`."""
    from econ.program import newborn_fp as fp
    out = ["## False-positive burden, one footing for the eight models (P2.6)", "", f"*{fp.LABEL}.*", "",
           "Each model counts a false positive its own way, and only Pompe (0.0005 QALY) and MCAD (zero) charged the parents anything. Added beside the models'"
           " own results, never inside them:", "",
           "    referrals per 100,000 = (cases the screen found + false positives) / N x 100,000        infants sent for confirmatory testing",
           "    extra QALY loss of an arm = false positives x max(0, parents x v - the loss the model already charged)", "",
           f"v = {fp.PER_PARENT} QALY per false positive for one parent ({fp.LABEL_VALUE}; {fp.CITE}). Flag: {fp.FLAG}. The PSA draws v from a Gamma with mean "
           f"{fp.PER_PARENT}, SD 0.0075/3.92 ({fp.LABEL_RANGE}); a two-parent family doubles it; the event reading of the trade-off (0.08 to 0.31 QALY) is not used. "
           "The confirmatory work-up is already paid by each model's confirmation cost and is not charged again.", "",
           "| Model | What it counts as a false positive | Visits per false positive | Referrals per 100,000 (A1) | Own count (A1) | Already charged | "
           "Extra QALYs per 100,000 (A1) | Break-even v for A1 vs A0 (per family) |", "|---|---|---|---|---|---|---|---|"]
    for m in fp.MODELS:
        r = fp.arms(m)["A1"]
        w = fp.WORKLOAD[m]["visits"]
        be = fp.breakeven_per_parent(m, "A1", "A0")
        visits = f"{w[0]:g}" if w[0] == w[1] else f"{w[0]:g}-{w[1]:g}"
        out.append(f"| {m.upper()} | {fp.NATIVE[m]} | {visits} ({w[2]}) | {r['fp_referrals_per_100k']:.2f} | {r['fp_native']:.2f} | {fp.charged_in_model(m):g} | "
                   f"{r['fp_extra_qalys']:.5f} | {'n/a (no extra false positives)' if be is None else ('screening does not beat no screening even with no burden' if be < 0 else f'{be:.4g} QALY')} |")
    out += ["", "A break-even above 0.0125 (the highest published scenario) means the false-positive burden cannot decide that model's screening decision. Only "
            "cystic fibrosis (about 0.05, four times that scenario and 100 times the base) is near enough for a larger burden to matter; SCID (about 0.37) and the "
            "others are far above it. For comparison, Bessey 2019 (UK SCID, 3.5%) needs at least 0.05 QALY per false positive to push its ICER past GBP 20,000.", ""]
    return out


def render(day: date | None = None, psa: dict[str, dict] | None = None) -> str:
    """The document; `psa` (from `newborn_psa.run_all`) adds the uncertainty sections, which take minutes to compute, so `main` passes them."""
    day = day or date.today()
    m, s = mcad.run(), sma.run()
    pr_p = pompe.richardson_check()
    r = m["discount_rate"]
    L = m["life_years"]
    scr, none = m["cases"]["screen"], m["cases"]["none"]
    h1, h0 = m["hamers"]["at_risk"], m["hamers"]["removed"]
    pr = m["hamers"]["printed"]
    a1 = m["comparisons"]["A1_vs_A0"]
    q92 = m["u_treated_092"]["A1_vs_A0"]
    lines = [
        f"# GenomeLens newborn screening models (MCAD, SMA, Pompe, Krabbe, X-ALD, PKU, CF, SCID): the formulas ({day.isoformat()})", "",
        f"*{mcad.LABEL}. Written from the models' own result; every number below is what they compute. Per {mcad.N:,} US births, 2026 dollars, "
        f"discounted at {r:.0%}, willingness to pay {fmt.money(m['wtp'])} per QALY (the registry's) and the owner's four thresholds.*", "",
        "Labels: **Published** (printed in the source), **Derived from published** (a published figure converted or restated: currency, price year), "
        "**Calculated from published data** (arithmetic on published counts), **Estimated** (no paper gives it; the basis is stated). A genome's price is "
        "in no paper in hand, so each genomic arm shows the price per birth at which it breaks even.", "",
        "## The survival basis (every condition)", "",
        f"L(r) = SUM_t [S(t)/(1+r)^t + S(t+1)/(1+r)^(t+1)] / 2 + S(T) e_T/(1+r)^T on the SSA 2023 period table, both sexes equally weighted "
        f"(`newborn_iem.life_expectancy`, the MSUD model's own): L({r:.0%}) = {L['normal']:.3f} years; undiscounted {m['life_expectancy_undiscounted']:.2f}. "
        f"A state with a shorter life uses the same curve capped at its life expectancy (no tail): L_cap(r, A).", "",
        "## MCAD deficiency", "",
        "### The tree (Hamers 2012, Table 1)", "",
        "P(death) = p_ed + (1 - p_ed) c_d d_c;  P(severe) = (1 - p_ed) c_d s;  P(mild) = (1 - p_ed) c_d m;  c_none = c;  c_screen = c (1 - e)", "",
        "QALY_d = (1 - p_ed) [ c_d (d_c Lc + s u_s Ls + m u_m Lm + (1 - d_c - s - m) u_t Ln) + (1 - c_d) u_d Ln ],  u_screen = u_t, u_none = 1", "",
        f"Worked: c_screen = {mcad.val('p_crisis'):g} x (1 - {mcad.val('screen_effect'):g}) = {mcad.crisis_probability('screen'):.4f}. "
        f"Ln = {L['normal']:.3f}, Ls = L_cap({r:.0%}, {m['life_expectancy_undiscounted']:.2f} - 25) = {L['severe']:.3f}, Lm = L_cap(.., - 11) = {L['mild']:.3f}, "
        f"Lc = L_cap(.., 1.2) = {L['crisis_death']:.3f}. One case: screened {scr['qalys']:.3f} QALYs and {fmt.money(scr['cost'])} of care; unscreened "
        f"{none['qalys']:.3f} QALYs and {fmt.money(none['cost'])}; death {scr['p_death']:.4f} against {none['p_death']:.4f}.", "",
        "Costs of a case: confirmation (every screened survivor; an unscreened child at its crisis, discounted to age 1.2), management of a diagnosed child, "
        "the crisis admission (discounted to 1.2), and the sequelae's yearly care x (L_seq - Lc). Each arm adds false positives x the confirmation cost, "
        "and MS/MS's test cost per birth.", "",
        "### Arms, per 100,000 births", "", *_arms_table(m, mcad.ARM_NAMES, ("deaths", "severe", "mild", "crises")), "",
        *_comparisons(m), "",
        f"MS/MS's own threshold: the most screening for MCAD can cost per birth and break even against no screening = (lambda x DQ - DC before the test) / N "
        f"= {nm.per_birth(m['msms_threshold_price']['base'])} at the registry's lambda ({nm.per_birth(m['msms_threshold_price']['50000'])} at $50,000; "
        f"{nm.per_birth(m['msms_threshold_price']['150000'])} at $150,000); Venditti's test is {nm.per_birth(mcad.val('c_test'))}.", "",
        f"The owner's utility choice: with a treated child at 0.92 (Autti-Ramo's 16D) in both arms, MS/MS gains {q92['delta_qalys']:.2f} QALYs, not "
        f"{a1['delta_qalys']:.2f}: {q92['icer']['text']}. Screening pays the 0.92 for every child it diagnoses, including the third who would never have had a crisis.", "",
        "### Scenarios, one input at a time", "", *_scenarios(m["scenarios"], ("a1_vs_a0", "a2_vs_a1")), "",
        "### Hamers 2012 in his own frame (EUR 2010, 4%, 821,000 births, his life expectancies)", "",
        "| Figure | Printed | Early deaths at risk of a crisis | Early deaths removed before testing |", "|---|---|---|---|",
        f"| Deaths averted | {pr['deaths_averted']} | {h1['deaths_averted']:.3f} | {h0['deaths_averted']:.3f} |",
        f"| Severe (and mild) sequelae prevented | {pr['sequelae_prevented_each']} | {h1['severe_prevented']:.3f} | {h0['severe_prevented']:.3f} |",
        f"| Life years gained | {pr['ly']} | {h1['ly']:.2f} | {h0['ly']:.2f} |",
        f"| QALYs gained (implied by EUR 18,033: {mcad.HAMERS_CALCULATED['qaly_implied']:.2f}) | {pr['qaly']} | {h1['qaly']:.2f} | {h0['qaly']:.2f} |",
        f"| Testing cost (EUR) | {pr['testing_cost']:,.0f} | {h1['testing_cost']:,.0f} | {h0['testing_cost']:,.0f} |",
        f"| Treatment saving (EUR) | {mcad.HAMERS_CALCULATED['treatment_saving']:,.0f} (calculated: testing less net) | {h1['treatment_saving_rebuilt']:,.0f} | {h0['treatment_saving_rebuilt']:,.0f} |",
        f"| Cost per QALY, MCAD screening (EUR) | {pr['icer_qaly']:,.0f} | {h1['icer_qaly_rebuilt']:,.0f} | {h0['icer_qaly_rebuilt']:,.0f} |",
        f"| Cost per life year (EUR) | {pr['icer_ly']:,.0f} | {h1['icer_ly_rebuilt']:,.0f} | {h0['icer_ly_rebuilt']:,.0f} |",
        f"| Cost per QALY with the PKU switch to MS/MS (EUR; EUR 1.76 a test less) | {pr['icer_qaly_pku_switch']:,.0f} | {h1['icer_qaly_pku_rebuilt']:,.0f} | {h0['icer_qaly_pku_rebuilt']:,.0f} |", "",
        "Each reading reproduces part of the paper: the outcome counts, life years, QALYs and the EUR 18,033 need the early deaths kept at risk (with the "
        "sequelae utility from the crisis at 1.2); the testing cost and the treatment saving need them removed. The paper's inconsistency is shown, not resolved; the US arms use the coherent reading (a neonatal death is never at risk of a crisis). "
        + h1["treatment_saving_note"] + ".", "",
        "### MCAD inputs", "", *_inputs_table(mcad), "",
        "## SMA", "",
        "### The structure (Weidlich 2023)", "",
        "QALY_g = SUM_s share(g, s) u_s L_s;  cost_g = drugs(g) + SUM_s share(g, s) c_s L_s + confirmation;  arm = N x incidence x SUM_g mix(arm, g) x (QALY_g, cost_g)", "",
        "drugs(g) = p_oa x price_oa + p_nus x dose x (3 + 3 x Y_alive) + p_ris x year_ris x Y_alive, with Y_alive the group's discounted years alive.", "",
        "| Group | QALYs | Drugs | Care | Sit or walk | Walk |", "|---|---|---|---|---|---|",
        *[f"| {gname} | {gr['qalys']:.2f} | {fmt.money(gr['cost_drugs'])} | {fmt.money(gr['cost_care'])} | {gr['sit_or_walk']:.2f} | {gr['walk']:.2f} |" for gname, gr in s["groups"].items()], "",
        "### Arms, per 100,000 births", "", *_arms_table(s, sma.ARM_NAMES, ("presymptomatic", "deaths")), "", *_comparisons(s), "",
        f"qPCR's own threshold: {nm.per_birth(s['screening_threshold_price']['base'])} per birth at the registry's lambda against a test of "
        f"{nm.per_birth(sma.val('c_screen'))}.", "",
        "### Scenarios, one input at a time", "", *_scenarios(s["scenarios"], ("a1_vs_a0", "a2_vs_a1", "a3_vs_a1")), "",
        "### Weidlich 2023 beside this model (consistency, at his 3.5% and 1 in 10,000; his curves and prices are not printed)", "",
        "| Figure | Printed | This model |", "|---|---|---|",
        f"| QALYs per case, screening (Table 6 / 58.52 cases) | {s['weidlich']['qaly_per_case_from_printed_totals']['A1']:.1f} | {s['weidlich']['qaly_per_case']['A1']:.1f} |",
        f"| QALYs per case, no screening | {s['weidlich']['qaly_per_case_from_printed_totals']['A0']:.1f} | {s['weidlich']['qaly_per_case']['A0']:.1f} |",
        f"| Walking (BRND or walking), screening / none | about 80% / 20% sit and walk from age 5 | {s['weidlich']['walking_share']['A1']:.0%} / {s['weidlich']['walking_share']['A0']:.0%} |", "",
        "### Jalali 2020 rebuilt in its frame (type 1, nusinersen, 2018 USD, 3%, per type-1 infant)", "",
        "| Figure | Printed | Rebuilt |", "|---|---|---|",
        f"| Nusinersen without screening vs nothing, per event-free LY | {fmt.money(s['jalali']['printed']['icer_nusinersen_vs_none_ly'])} | {fmt.money(s['jalali']['icer_nusinersen_vs_none'])} |",
        f"| Screening + nusinersen vs nusinersen alone | {fmt.money(s['jalali']['printed']['icer_screening_vs_nusinersen_ly'])} | {fmt.money(s['jalali']['icer_screening_vs_nusinersen'])} |",
        f"| Screening + nusinersen vs nothing (frontier) | {fmt.money(s['jalali']['printed']['icer_frontier_ly'])} | {fmt.money(s['jalali']['icer_frontier'])} |", "",
        s["jalali"]["note"].capitalize() + ".", "",
        "### SMA inputs", "", *_inputs_table(sma), "",
        *_simple_section("Pompe disease (infantile onset)", pompe,
                         "Richardson 2021's printed per-case results by arm (its transitions are in a supplement not read), with the screen priced per birth; a genome "
                         "case's QALYs and costs are interpolated by the age at the first ERT (an estimate).",
                         ["| Transcription check (2016 USD, 4 million births) | Printed | From the printed per-case figures |", "|---|---|---|",
                          f"| QALYs gained | {pompe.PRINTED['qalys_gained']} | {pr_p['delta_qalys']:.1f} |",
                          f"| Health-sector cost per QALY | {fmt.money(pompe.PRINTED['icer_health_sector'])} | {fmt.money(pr_p['icer'])} |", "", pr_p["note"].capitalize() + "."]),
        *_simple_section("Krabbe disease (infantile)", krabbe,
                         "QALY = p_hsct (1 - m) u_s L_s + p_hsct m u_a L_100d + (1 - p_hsct) u_a L_u; Ream 2025's counts per 3.65 million births, Simon 2019's utilities, "
                         "estimated lives and proxy costs (no US Krabbe cost exists); a transplant works only by 4 to 6 weeks.",
                         ["| Ream 2025, per 3.65 million | Printed | Model |", "|---|---|---|",
                          *[f"| {k.replace('_', ' ')} | {krabbe.ream_check()['printed'][k]} | {krabbe.ream_check()[k]:.2f} |" for k in ("transplanted_screen", "hsct_deaths", "transplanted_none")]]),
        *_simple_section("X-linked adrenoleukodystrophy (boys)", xald,
                         "Bessey 2018's structure: cerebral ALD found by surveillance and transplanted at the first lesion, or presenting at 7 untreated (33% transplanted "
                         "early from family history); adult forms equal in both arms; health-care sector only.",
                         ["| Bessey 2018 (UK, per year) | Printed | This model (3%, his incidence, health sector) |", "|---|---|---|",
                          f"| Boys found | {xald.BESSEY_PRINTED['boys_found_per_year']} | {xald.bessey_check()['boys']:.1f} |",
                          f"| QALYs gained | {xald.BESSEY_PRINTED['qalys_gained']} | {xald.bessey_check()['qalys_gained']:.1f} |", "",
                          f"Martens 2025 (Netherlands, 18 years): EUR {xald.MARTENS_PRINTED['icer_eur_per_qaly']:,.0f} per QALY. " + xald.bessey_check()["note"].capitalize() + "."]),
        *_simple_section("Phenylketonuria", pku,
                         "QALY = SUM_s share_s [u_s,child L(18) + u_s,adult (L - L(18))]; Chen 2021's US screening, cost and utility inputs, estimated long-run state shares "
                         "(its transitions are in an unread supplement), and the CDC's lifetime direct medical cost of severe intellectual disability; health-care sector. "
                         "Conventions: a clinical diagnosis (and the late diet) at 0.75 years; the severe-disability cost a lump sum discounted to age 2.",
                         [f"Chen 2021 printed {fmt.money(pku.CHEN_PRINTED['icer_health_sector'])} per QALY (health-care sector, 2017) and {fmt.money(pku.CHEN_PRINTED['icer_societal'])} "
                          f"(societal); this model: {pku.chen_check()['quadrant']} ({pku.chen_check()['note']})."]),
        *_simple_section("Cystic fibrosis", cf,
                         "Van der Ploeg 2015's tree: a screen-found child's mortality by age 5 (6%) falls by 25%; each death averted gains the CF life (45 years) less "
                         "the death's age, at an estimated utility; screening, DNA, sweat-test and carrier-counseling costs; the lifetime treatment cost is equal in every arm.",
                         ["| Van der Ploeg 2015 (IRT-DNA, 185,000 births, EUR 2009) | Printed | This tree |", "|---|---|---|",
                          f"| Life-years gained | {cf.VDP_PRINTED['life_years_gained_irt_dna']} | {cf.vdp_check()['life_years_gained']:.1f} |",
                          f"| Added cost (kEUR) | {cf.VDP_PRINTED['additional_cost_keur_irt_dna']:.0f} | {cf.vdp_check()['additional_cost_keur']:.1f} |",
                          f"| EUR per life-year | {cf.VDP_PRINTED['eur_per_ly_irt_dna']:,.0f} | {cf.vdp_check()['eur_per_ly']:,.0f} |", "", cf.vdp_check()["note"].capitalize() + "."]),
        *_simple_section("Severe combined immunodeficiency", scid,
                         "Bessey 2019's tree: early or late diagnosis sets the deaths before and at HSCT (1.68% and 8.48% early; 35.3% and 38.7% late) and the survivor's "
                         "utility; the screen also finds non-SCID T-cell lymphopenia, with its work-up and follow-up costs and no QALY change.",
                         ["| Bessey 2019 (UK, 780,835 births, 3.5%, GBP 2014/15) | Printed | This tree |", "|---|---|---|",
                          f"| QALYs gained | {scid.BESSEY_PRINTED['incremental_qalys']} | {scid.bessey_check()['incremental_qalys']:.1f} |",
                          f"| Cost per QALY (GBP) | {scid.BESSEY_PRINTED['icer_gbp']:,.0f} | {scid.bessey_check()['icer_gbp']:,.0f} |", "",
                          scid.bessey_check()["note"].capitalize() + "."]),
        *(psa_sections(psa) if psa else []),
        *second_tier_section(),
        *fp_section(),
        "## Papers", "", *[f"- {p}" for p in (*mcad.PAPERS, *sma.PAPERS[:5], *pompe.PAPERS[:1], *krabbe.PAPERS[:4], *xald.PAPERS[:3], *pku.PAPERS[:2], *cf.PAPERS[:1],
                                               *scid.PAPERS[:1], *_second_tier_papers())], "",
    ]
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--out", type=Path, default=None)
    ap.add_argument("--draws", type=int, default=None, help="PSA draws per condition (default: newborn_psa.N_DRAWS); 0 leaves the uncertainty sections out")
    args = ap.parse_args(argv)
    out = args.out or default_path()
    from econ.program import newborn_psa as ps
    n = ps.N_DRAWS if args.draws is None else args.draws
    out.write_text(render(psa=ps.run_all(n) if n else None), encoding="utf-8")
    print(f"wrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
