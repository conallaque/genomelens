# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Uncertainty outputs in the form HEMA asks for, computed from ONE set of PSA draws.

SOURCE. Health Economics Methods Advisory (HEMA), report 2: Steuten L, Thavorn K, Cipriano LE, Guertin JR, McQueen B, Schmidler G,
Sullivan S, Wailoo A, Sculpher M. *Methods to Analyze and Present Uncertainty in Economic Evaluation to Support HTA Decisions*.
Convened by ICER, NICE and CDA-AMC, October 2026. Section numbers below are the report's.

WHAT THIS ADDS TO THE ENGINE, AND WHAT IT DOES NOT. The engine already runs a PSA, a cost-effectiveness acceptability curve, EVPI,
EVPPI and EVSI. HEMA's point is that none of those outputs, alone, says whether uncertainty matters to the decision (section 2,
section 6.4). This module turns the PSA's draws into the quantities HEMA puts first:

  * expected incremental net health benefit (INHB, in QALYs), per person and per population, beside the ICER (7.4);
  * the probability that each option is best AND the expected loss from choosing each option, across thresholds (6.4, Fig 6.1):
    a probability of cost-effectiveness is not a decision rule (6.2: "informal cut-offs, such as 80%, have no clear
    decision-theoretic basis");
  * EVPI from the same draws, per person and per population, so it compares with population INHB on one convention (2.3.2);
  * the probabilistic mean beside the deterministic result, with any material difference explained (6.6 item 2);
  * evidence that the probabilistic results are stable (6.6 item 6);
  * the PSA rerun within each scenario, with EVPI (4.5);
  * the test price at which expected net benefit is zero (1.1, the "value-based price"), for a testing decision taken BEFORE a
    genome is sequenced. For a genome already sequenced the test cost is sunk and this figure does not apply.

It computes nothing new about the world. Every number is a function of the PSA draws the engine already made, the deterministic base
case it already computed, and the population convention `econ.decision.population_evpi` already uses.

IDENTITIES, pinned in tests/unit/test_hema.py: INHB x lambda = INMB; expected loss(no testing) - expected loss(testing) = mean INMB;
EVPI = the smaller expected loss; P(testing best) + P(no testing best) = 1.
"""
from __future__ import annotations

# Restructure Phase 5: `econ.hema` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402

if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.hema"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "hema", _sys.modules[__name__])

import math
from collections.abc import Sequence
from functools import partial

from econ.methods.display import money as _money
from econ.parameters.params import wtp_grid

HEMA_SOURCE = ("Health Economics Methods Advisory (HEMA) report 2, Methods to Analyze and Present Uncertainty in Economic "
               "Evaluation to Support HTA Decisions (ICER, NICE, CDA-AMC), October 2026")

#: The thresholds the engine's acceptability curve already uses (econ.engine.ceac), so the two curves share an axis.
THRESHOLDS: tuple[float, ...] = wtp_grid((0, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0))

#: A probabilistic mean differing from the deterministic result by more than this share of the deterministic value is "material"
#: and must be explained (6.6 item 2). A reporting convention, stated as one.
MATERIAL_DIFFERENCE = 0.05

#: Batches for the batch-means stability check (6.6 item 6).
N_BATCHES = 10

OPTIONS = ("testing", "no_testing")


# ── formatting: every layer prints these strings, so the three layers cannot round differently (6.3) ─────────────────────

fmt_money = partial(_money, missing="not computed")  # the engine's copy of the shared formatter: sign first, never a false zero


def fmt_qaly(x: float | None, digits: int = 4) -> str:
    if x is None:
        return "not computed"
    return f"{x:,.{digits}f} QALYs"


def fmt_frequency(p: float | None) -> str:
    """A probability in the form HEMA's patient workshop found easier: "about 7 in 10", not "70% probability" (6.7)."""
    if p is None:
        return "not computed"
    if p < 0.05:
        return "fewer than 1 in 20"
    if p > 0.95:
        return "more than 19 in 20"
    return f"about {round(p * 10)} in 10"


# ── the core computations, over one set of draws ──────────────────────────────────────────────────────────────────────────

def _mean(xs: Sequence[float]) -> float:
    return sum(xs) / (len(xs) or 1)


def _sd(xs: Sequence[float]) -> float:
    n = len(xs)
    if n < 2:
        return 0.0
    m = _mean(xs)
    return math.sqrt(sum((x - m) ** 2 for x in xs) / (n - 1))


def at_threshold(cost: Sequence[float], qaly: Sequence[float], wtp: float) -> dict:
    """Decision quantities at one threshold, two options: testing (and acting on the findings) versus no testing.

    No testing is the comparator, so its net benefit is zero in every draw. Expected loss of an option is what is expected to be
    lost by choosing it rather than whichever option turns out best (HEMA glossary, "cost of uncertainty"). The smaller of the two
    is the EVPI."""
    inmb = [q * wtp - c for c, q in zip(cost, qaly, strict=True)]
    k = len(inmb) or 1
    best = sum(max(0.0, x) for x in inmb) / k          # E[max(NB_testing, NB_none)]
    mean = sum(inmb) / k
    loss_testing = best - mean
    loss_none = best
    p_testing = sum(1 for x in inmb if x > 0) / k
    out = {
        "wtp": float(wtp), "mean_inmb": mean,
        "p_best": {"testing": p_testing, "no_testing": 1.0 - p_testing},
        "expected_loss_dollars": {"testing": loss_testing, "no_testing": loss_none},
        "evpi_dollars": min(loss_testing, loss_none),
        "option_with_highest_expected_net_benefit": "testing" if mean > 0 else "no_testing",
    }
    if wtp > 0:
        out["mean_inhb_qalys"] = mean / wtp
        out["expected_loss_qalys"] = {o: v / wtp for o, v in out["expected_loss_dollars"].items()}
        out["evpi_qalys"] = out["evpi_dollars"] / wtp
    out["option_most_likely_best"] = "testing" if p_testing > 0.5 else "no_testing"
    return out


def stability(cost: Sequence[float], qaly: Sequence[float], wtp: float, n_batches: int = N_BATCHES) -> dict:
    """Whether the probabilistic results are stable (6.6 item 6): Monte Carlo standard error of mean INMB, batch-means standard
    error of the EVPI, and whether every batch points to the same option."""
    inmb = [q * wtp - c for c, q in zip(cost, qaly, strict=True)]
    n = len(inmb)
    mcse = _sd(inmb) / math.sqrt(n) if n > 1 else None
    size = n // n_batches if n_batches else 0
    batches = []
    if size >= 20:
        for b in range(n_batches):
            sl = slice(b * size, (b + 1) * size)
            r = at_threshold(cost[sl], qaly[sl], wtp)
            batches.append({"mean_inmb": r["mean_inmb"], "evpi_dollars": r["evpi_dollars"], "p_testing_best": r["p_best"]["testing"]})
    same_option = len({b["mean_inmb"] > 0 for b in batches}) == 1 if batches else None
    mcse_evpi = (_sd([b["evpi_dollars"] for b in batches]) / math.sqrt(len(batches))) if len(batches) > 1 else None
    mean = _mean(inmb)
    rel = (mcse / abs(mean)) if (mcse is not None and mean) else None
    stable = bool(same_option) and rel is not None and rel < 0.05
    return {
        "n_draws": n, "mcse_mean_inmb_dollars": mcse, "relative_mcse_mean_inmb": rel,
        "n_batches": len(batches), "batch_size": size if batches else 0, "mcse_evpi_dollars": mcse_evpi,
        "every_batch_points_to_the_same_option": same_option,
        "p_testing_best_batch_range": ([min(b["p_testing_best"] for b in batches), max(b["p_testing_best"] for b in batches)]
                                       if batches else None),
        "stable": stable,
        "rule": ("Stable when the Monte Carlo standard error of mean INMB is under 5% of its magnitude and every one of the "
                 f"{n_batches} consecutive batches of draws points to the same option. A reporting convention, stated as one."),
    }


def deterministic_comparison(prob: dict, det: dict | None) -> dict:
    """The probabilistic means beside the deterministic base case, and why they may differ (6.6 item 2; Appendix A, Table A.2)."""
    if not det:
        return {"available": False, "reason": "no deterministic base case was supplied"}
    rows = []
    material = False
    for key, label in (("incremental_cost", "incremental cost"), ("incremental_qaly", "incremental QALYs"), ("inmb", "INMB")):
        d = det.get(key)
        p = prob.get(key)
        if d is None or p is None:
            continue
        diff = p - d
        rel = (diff / abs(d)) if d else None
        m = rel is not None and abs(rel) > MATERIAL_DIFFERENCE
        material = material or m
        rows.append({"quantity": label, "deterministic": d, "probabilistic_mean": p, "difference": diff,
                     "relative_difference": rel, "material": m})
    return {
        "available": True, "rows": rows, "any_material_difference": material,
        "threshold": MATERIAL_DIFFERENCE,
        "explanation": (
            "The model is not linear in its inputs (event probabilities, effect sizes and costs multiply), so the mean over draws "
            "need not equal the result at mean inputs (HEMA 4.3). Skewed distributions (gamma costs, beta probabilities) can "
            "also move the mean. Which of these drives a given difference is not separated here."
            if material else
            "No probabilistic mean differs from the deterministic result by more than "
            f"{MATERIAL_DIFFERENCE:.0%}, so no explanation is required by this convention."),
    }


def value_based_test_price(cost: Sequence[float], qaly: Sequence[float], test_cost: Sequence[float], wtp: float,
                           linear: bool) -> dict:
    """The test price at which expected net benefit is zero (HEMA 1.1: where the ICER equals the threshold and expected net health
    benefit is zero). Exact from the draws when the test cost enters incremental cost one-for-one (`linear`, probed by the
    caller): price* = E[lambda * dQALY - (dCost - test cost)]."""
    if not linear:
        return {"available": False, "reason": "the test cost does not enter incremental cost one-for-one in this model, so the "
                                              "zero-net-benefit price cannot be read off the draws"}
    other = [q * wtp - (c - t) for c, q, t in zip(cost, qaly, test_cost, strict=True)]
    return {
        "available": True, "wtp": float(wtp), "price": _mean(other), "mean_test_cost_in_draws": _mean(test_cost),
        "applies_to": ("a decision about whether to test, taken before a genome is sequenced. For a genome already sequenced the "
                       "test cost is sunk and this figure does not apply to it."),
    }


def population_scale(per_person: float) -> dict:
    """Scale a per-person quantity on the SAME convention as the engine's population EVPI (econ.decision.population_evpi), so
    population INHB and population EVPI compare like with like (HEMA 2.3.2)."""
    from econ.methods.decision import population_evpi
    r = population_evpi(per_person)
    return {"value": r["population_evpi"], "population": r["population"], "years": r["years"],
            "discount_rate": r["discount_rate"], "note": r["note"]}


def _icer(c: float, q: float) -> dict:
    """The ICER on the engine's own quadrant rules (econ.engine CEA `icer`): no ratio when testing dominates or is dominated."""
    if abs(q) < 1e-9:
        return {"icer": None, "icer_note": "not defined: no expected health difference"}
    if c < 0 < q:
        return {"icer": None, "icer_note": "not reported as a ratio: testing is expected to cost less and gain health (dominant)"}
    if q < 0 < c:
        return {"icer": None, "icer_note": "not reported as a ratio: testing is expected to cost more and lose health (dominated)"}
    note = ("both differences are negative: testing is expected to save money and lose health, so the ratio is a saving per QALY "
            "given up" if c < 0 and q < 0 else "")
    return {"icer": c / q, "icer_note": note}


def summarize(draws: dict, *, wtp: float, deterministic: dict | None = None, thresholds: Sequence[float] = THRESHOLDS,
              test_cost_linear: bool = False, reported_psa: dict | None = None) -> dict:
    """Every HEMA output from one set of draws: {"cost": [...], "qaly": [...], "test_cost": [...]} (econ.engine.run_psa)."""
    cost, qaly = list(draws["cost"]), list(draws["qaly"])
    tc = list(draws.get("test_cost") or [0.0] * len(cost))
    if not cost:
        return {"available": False, "reason": "no draws"}
    ref = at_threshold(cost, qaly, wtp)
    curve = [at_threshold(cost, qaly, w) for w in thresholds]
    for r in curve:
        r.pop("mean_inmb", None)
    prob = {"incremental_cost": _mean(cost), "incremental_qaly": _mean(qaly), "inmb": ref["mean_inmb"]}
    pop_inhb = population_scale(ref["mean_inhb_qalys"])
    pop_evpi_q = population_scale(ref["evpi_qalys"])
    pop_evpi_d = population_scale(ref["evpi_dollars"])
    return {
        "available": True, "wtp": float(wtp), "n_draws": len(cost),
        "per_person": {
            "mean_incremental_cost": prob["incremental_cost"], "mean_incremental_qaly": prob["incremental_qaly"],
            "mean_inmb": ref["mean_inmb"], "mean_inhb_qalys": ref["mean_inhb_qalys"],
            **_icer(prob["incremental_cost"], prob["incremental_qaly"]),
            "p_best": ref["p_best"], "expected_loss_dollars": ref["expected_loss_dollars"],
            "expected_loss_qalys": ref["expected_loss_qalys"], "evpi_dollars": ref["evpi_dollars"], "evpi_qalys": ref["evpi_qalys"],
            "option_with_highest_expected_net_benefit": ref["option_with_highest_expected_net_benefit"],
            "option_most_likely_best": ref["option_most_likely_best"],
            # THE FIGURE THE OTHER ECONOMICS PAGES PRINT. The PSA summary averages per-draw values rounded to the dollar, so its mean
            # can differ from the exact mean above by less than a dollar; every page prints this one so they cannot disagree.
            "mean_inmb_reported": (reported_psa or {}).get("mean_inmb"),
        },
        "population": {"inhb_qalys": pop_inhb, "evpi_qalys": pop_evpi_q, "evpi_dollars": pop_evpi_d,
                       "compare": ("Population INHB is the expected health effect of testing now; population EVPI is the most "
                                   "that resolving all the uncertainty captured in this PSA could be worth (HEMA 2.3.3).")},
        "curves": curve,
        "deterministic_comparison": deterministic_comparison(prob, deterministic),
        "stability": stability(cost, qaly, wtp),
        "value_based_test_price": value_based_test_price(cost, qaly, tc, wtp, test_cost_linear),
    }


def scenario_summary(draws: dict, *, wtp: float) -> dict:
    """The PSA rerun within one scenario, reduced to what HEMA asks for per scenario (4.5): expected net benefit, the probability
    each option is best, and EVPI."""
    cost, qaly = list(draws["cost"]), list(draws["qaly"])
    r = at_threshold(cost, qaly, wtp)
    return {"n_draws": len(cost), "mean_inmb": r["mean_inmb"], "mean_inhb_qalys": r["mean_inhb_qalys"],
            "p_best": r["p_best"], "evpi_dollars": r["evpi_dollars"], "evpi_qalys": r["evpi_qalys"],
            "population_evpi_qalys": population_scale(r["evpi_qalys"])["value"],
            "option_with_highest_expected_net_benefit": r["option_with_highest_expected_net_benefit"]}


def text_strings(h: dict) -> dict:
    """The formatted strings every layer prints (6.3: one set of numbers in three layers)."""
    pp = h["per_person"]
    pop = h["population"]
    return {
        "mean_inhb_per_person": fmt_qaly(pp["mean_inhb_qalys"]),
        "mean_inmb_per_person": fmt_money(pp["mean_inmb_reported"] if pp.get("mean_inmb_reported") is not None else pp["mean_inmb"]),
        "population_inhb": f"{pop['inhb_qalys']['value']:,} QALYs",
        "population_evpi": f"{pop['evpi_qalys']['value']:,} QALYs",
        "evpi_per_person": fmt_money(pp["evpi_dollars"]),
        "expected_loss_testing": fmt_money(pp["expected_loss_dollars"]["testing"]),
        "expected_loss_no_testing": fmt_money(pp["expected_loss_dollars"]["no_testing"]),
        "testing_best_frequency": fmt_frequency(pp["p_best"]["testing"]),
        "population_basis": (f"{pop['inhb_qalys']['population']:,} people reaching the decision over "
                             f"{pop['inhb_qalys']['years']} years, discounted at {pop['inhb_qalys']['discount_rate']:.0%}"),
    }


# ── plain language for the public layer (HEMA 6.7) ──────────────────────────────────────────────────────────────────────

def fmt_healthy_days(qalys: float | None) -> str:
    """QALYs per person in familiar terms: days of full health (a QALY is one year in full health)."""
    if qalys is None:
        return "not computed"
    d = qalys * 365.25
    if abs(d) < 1:
        return "less than one day of full health" if d >= 0 else "a loss of less than one day of full health"
    return f"about {abs(d):,.0f} days of full health" + ("" if d >= 0 else " lost")


def fmt_healthy_years(qalys: float | None) -> str:
    if qalys is None:
        return "not computed"
    return f"about {abs(qalys):,.0f} years of full health" + ("" if qalys >= 0 else " lost")


#: Terms HEMA says to explain or replace in public material (6.7), and forms a public summary must not use.
_JARGON_ACRONYMS = ("INHB", "INMB", "EVPI", "EVPPI", "EVSI", "PSA", "ICER", "QALY")
_JARGON_PHRASES = ("expected loss", "decision uncertainty", "opportunity cost", "probabilistic", "deterministic",
                   "net health benefit", "net monetary benefit", "probability", "cost of uncertainty")


def plain_language_problems(text: str) -> list[str]:
    """Why a public-layer text breaks HEMA's plain-language guidance (6.7), as a list (empty = fine)."""
    import re
    out = []
    for a in _JARGON_ACRONYMS:
        if re.search(rf"\b{a}s?\b", text):
            out.append(f"technical term {a!r}: explain it or replace it")
    low = text.lower()
    for ph in _JARGON_PHRASES:
        if ph in low:
            out.append(f"technical phrase {ph!r}: explain it or replace it")
    if "%" in text:
        out.append("a percentage: use a frequency such as 'about 7 in 10'")
    if re.search(r"uncertain[^.]{0,80}\b(does not work|doesn't work|ineffective|no benefit)\b", low):
        out.append("uncertain evidence described as evidence of no effect")
    return out


# ── reporting checklists ────────────────────────────────────────────────────────────────────────────────────────────────

def minimum_reporting(h: dict) -> list[dict]:
    """HEMA's seven minimum reporting expectations for evidence producers (6.6), each with its status here and where it is met."""
    rows = h.get("register") or []
    two_options = True     # the pooled reference case compares testing with no testing
    return [
        {"item": 1, "expectation": "an uncertainty assessment table (section 3.5)",
         "status": "met" if rows else "not met", "where": f"technical layer, {len(rows)} rows"},
        {"item": 2, "expectation": "expected incremental costs, health effects and net health benefit from the probabilistic analysis, "
                                   "and the deterministic result with an explanation of any material difference",
         "status": "met" if (h.get("deterministic_comparison") or {}).get("available") else "partly met",
         "where": "decision brief and technical layer"},
        {"item": 3, "expectation": "the probability that each option has the highest net benefit, and the expected loss, across the "
                                   "threshold range and, where relevant, across a range of prices; the CEAF where more than two "
                                   "options are compared",
         "status": "met" if (h.get("price_range") or {}).get("points") else "partly met",
         "where": ("across thresholds and across the test's registered price range. "
                   + ("CEAF: not required, two options." if two_options else "CEAF: required."))},
        {"item": 4, "expectation": "disaggregated cost components where cost uncertainty materially affects the result",
         "status": "met" if (h.get("cost_components") or {}).get("available") else "partly met",
         "where": "technical layer: intervention cost, test cost and cost averted, with each one's share of the variance"},
        {"item": 5, "expectation": "scenarios for structural or other non-parameterized uncertainty, with the rationale and an "
                                   "assessment of credibility",
         "status": "met" if h.get("scenarios") else "not met",
         "where": "each scenario answers a register row whose reason is stated; values are the registered bounds"},
        {"item": 6, "expectation": "the number of simulations and evidence that the results are stable",
         "status": "met" if (h.get("stability") or {}).get("n_draws") else "not met", "where": "stability section"},
        {"item": 7, "expectation": "a clear statement of important uncertainties omitted, with their likely direction where it can "
                                   "be judged", "status": "met" if h.get("outside_psa") else "not met",
         "where": "decision brief, uncertainties outside the probabilistic analysis"},
    ]


def cheers_voi(h: dict) -> list[dict]:
    """The elements HEMA (6.6) says CHEERS-VOI adds for value-of-information reporting, answered for this block. HEMA's summary of
    CHEERS-VOI is used, not the checklist's own item list: the checklist (Kunst N et al., Value Health 2023, PMID 37414276; Med Decis
    Making 2024, PMID 38097383) has no open full text and was not read."""
    pp = h.get("per_person") or {}
    return [
        {"element": "methods", "response": "EVPI by Monte Carlo from the PSA draws: the expected value of choosing with perfect "
                                           "information minus that of choosing on current evidence; two options."},
        {"element": "evidence base", "response": "the parameter registry's distributions (econ/params.py); what is outside it is "
                                                 "listed in the uncertainty assessment."},
        {"element": "parameters of interest", "response": "EVPPI is computed by the decision layer for every sampled registry "
                                                          "parameter, by regression on these PSA draws (econ.methods.evppi); not "
                                                          "repeated here."},
        {"element": "proposed study designs", "response": "none: no study is proposed, so EVSI and the expected net benefit of "
                                                          "sampling are not computed for this block."},
        {"element": "the checklist itself",
         "response": ("CHEERS-VOI: Kunst N et al., Value Health 2023 (PMID 37414276), explanation and elaboration; and Med Decis "
                      "Making 2024 (PMID 38097383). Neither has open full text, so its item list was not checked against this block; "
                      "the elements here are the ones HEMA 6.6 names.")},
        {"element": "costs and expected benefits of further research",
         "response": ("not computed: no research cost is established. Population EVPI is the upper bound on what any research "
                      "resolving the uncertainty captured here could be worth.") if pp else "not computed"},
    ]


# ── the decision menu (HEMA 5.2, Table 5.1), for a decision about whether to TEST ────────────────────────────────────────

#: HEMA Table 5.1, from the source of uncertainty to the indicated option, in the report's own terms (Tier 2: integration incomplete).
TABLE_5_1 = {
    "sampling": "Low cost of uncertainty: recommend at the price. High and worth resolving: access with evidence collection where routine "
                "use is compatible with the research; only in research where it is not.",
    "bias": "Resolvable by better-designed evidence: evidence collection or only in research. Not resolvable: a price adjustment so that "
            "expected net benefit is non-negative, or an outcome-based arrangement where the outcome can be observed.",
    "transferability": "Evidence generated in the decision setting, with a defined data plan; otherwise a price adjustment. Check first "
                       "whether relevant local data are already held.",
    "assumption": "Robust across assumptions: recommend. Decision swings: evidence collection or only in research to obtain the missing "
                  "evidence, or a price at which the swing no longer changes the decision.",
    "elicitation": "Recommend where the decision is stable across expert selection and pooling; otherwise treat the quantity as a "
                   "research priority.",
    "extrapolation": "Robust across extrapolations: recommend. Decision swings but follow-up will mature: a time-limited recommendation "
                     "with reassessment.",
    "omission": "A pivotal missing outcome: evidence collection or only in research to collect it; where that is not feasible, restriction "
                "to the population in which the omission does not bite, or a price adjustment.",
    "change_over_time": "A time-limited recommendation with pre-specified reassessment triggers.",
}

#: The irrecoverable consequences of a wrong decision about testing, on both sides (HEMA 5.1). Qualitative: none is quantified here.
IRRECOVERABLE = {
    "wrong_yes": ("Testing offered, and later shown not to be worth its cost: the test is paid for at once and the money cannot be "
                  "recovered; genetic information, once learned, cannot be withdrawn, with its privacy and insurance consequences and "
                  "what it implies for relatives; and the health the money would have bought elsewhere is lost while the decision stands."),
    "wrong_no": ("Testing withheld, and later shown to be worth it: actionable findings go unfound in the meantime. Where the harm a "
                 "result would have prevented happens once, such as a severe reaction on a first prescription, the loss is permanent "
                 "for those affected."),
}


def decision_menu(h: dict) -> dict:
    """The expanded decision menu (HEMA 5.2) for a decision about whether to offer the test, read from this block's own numbers and
    register. Framed prospectively: for a genome already sequenced the test cost is sunk and none of these options applies to it.

    What the menu cannot say: no research cost or study design is established, so whether further research is worth its cost (the
    expected net benefit of sampling, HEMA 5.4) is not computed; population EVPI is the upper bound on what research could be worth."""
    pp = h["per_person"]
    vbp = h.get("value_based_test_price") or {}
    mean = pp["mean_inmb"]
    swings = [s for s in h.get("scenarios") or [] if s["option_with_highest_expected_net_benefit"]
              != pp["option_with_highest_expected_net_benefit"]]
    by_cat: dict[str, list[str]] = {}
    for r in h.get("register") or []:
        if r["representation"] in ("not_represented", "scenario") and r["category"] in TABLE_5_1:
            by_cat.setdefault(r["category"], []).append(r["id"])
    options = [
        {"option": "Offer testing at the current price",
         "indicated": mean >= 0,
         "turns_on": ("expected net benefit is non-negative at the current price" if mean >= 0 else
                      "expected net benefit is negative at the current price, so this option is not indicated") +
                     "; whether the remaining uncertainty is small relative to the cost and delay of resolving it, which needs a research "
                     "cost this analysis does not have (population EVPI is the upper bound)."},
        {"option": "Offer testing at a lower price",
         "indicated": bool(mean < 0 and vbp.get("available") and vbp.get("price", 0) > 0),
         "turns_on": (f"expected net benefit is zero at a test price of {fmt_money(vbp.get('price'))}; any lower price makes it positive"
                      if vbp.get("available") else "the zero-net-benefit price could not be computed") +
                     ". A lower price reduces the consequences of uncertainty but does not reduce the uncertainty itself (HEMA 2.3.4). "
                     "The research-indifference price is not computed: no study is specified."},
        {"option": "Offer testing with an outcome-based arrangement",
         "indicated": None,
         "turns_on": "whether the action a result triggers (a drug avoided, a screening started) can be observed at reasonable cost and "
                     "tied to payment; not assessed here."},
        {"option": "Offer testing while evidence is collected (managed access, coverage with evidence development)",
         "indicated": None,
         "turns_on": "a non-negative expected net benefit, a resolvable uncertainty whose value exceeds the cost of resolving it, research "
                     "that is feasible while the test is offered, and adoption costs that are recoverable. The last is doubtful for a "
                     "genetic test: information once learned cannot be withdrawn."},
        {"option": "Offer testing only within research",
         "indicated": None,
         "turns_on": "a high value of resolving the uncertainty with irrecoverable costs of routine adoption too large to risk while "
                     "the evidence is gathered (HEMA 5.2)."},
        {"option": "Do not offer testing",
         "indicated": bool(mean < 0 and not (vbp.get("available") and vbp.get("price", 0) > 0)),
         "turns_on": "expected net benefit is negative and cannot be made non-negative at an acceptable price."},
    ]
    return {
        "framing": ("Options for a decision about whether to offer the test, taken before anyone is sequenced. For a genome already "
                    "sequenced the test cost is sunk and none of these options applies to it."),
        "options": options,
        "decision_swings_in_scenarios": [{"scenario": s["id"], "title": s["title"]} for s in swings],
        "by_source_of_uncertainty": [{"category": c, "rows": ids, "indicated": TABLE_5_1[c]} for c, ids in sorted(by_cat.items())],
        "irrecoverable": IRRECOVERABLE,
        "not_computed": ("The expected net benefit of further research (HEMA 5.4) is not computed: no research cost or study design is "
                         "established. Population EVPI is the most any research resolving the uncertainty captured here could be worth."),
    }


# ── comparison with published models of the same decision (HEMA 4.5, Table 6.1 layer 3) ─────────────────────────────────

#: Schackman BR et al., AIDS 2008;22(15):2025-33 (PMID 18784465, PMC2648845), Table 1 and Methods: HLA-B*5701 prevalence 0.057 and the
#: $68 primary-analysis test cost. Used only to rescale the GenomeLens per-carrier chain to the source's per-patient-tested basis.
SCHACKMAN_PREVALENCE = 0.057
SCHACKMAN_TEST_COST = 68.0


def model_comparisons() -> list[dict]:
    """GenomeLens against a published model of the same decision, where GenomeLens has a model (HEMA: running independent models on the
    same question shows whether structural uncertainty becomes decision uncertainty). States what each estimates; neither validates
    the other."""
    from econ.parameters.external_cea import EXTERNAL_CEAS
    from econ.pathways.pgx import pgx_pathways as _pp
    out = []
    ab = next((p for v in vars(_pp).values() if isinstance(v, tuple) and v and isinstance(v[0], _pp.DrugGenePathway)
               for p in v if p.drug == "abacavir"), None)
    rec = EXTERNAL_CEAS.get("abacavir_schackman")
    if ab is not None and rec is not None:
        dq_carrier = ab.qaly_intervention - ab.qaly_comparator
        dc_carrier = ab.cost_intervention - ab.cost_comparator
        dq_tested = dq_carrier * SCHACKMAN_PREVALENCE
        dc_tested = SCHACKMAN_TEST_COST + dc_carrier * SCHACKMAN_PREVALENCE
        out.append({
            "decision": "HLA-B*57:01 testing before abacavir",
            "genomelens": {"model": "econ/pgx_pathways.py abacavir chain (per carrier facing the prescribing decision)",
                           "delta_qaly_per_carrier": dq_carrier, "delta_cost_per_carrier": dc_carrier,
                           "delta_qaly_per_person_tested": dq_tested, "delta_cost_per_person_tested": dc_tested},
            "published": {"source": rec.source, "pmid": rec.pmid, "delta_qaly_per_person_tested": rec.delta_qaly,
                          "delta_cost_per_person_tested": rec.delta_cost, "icer": rec.icer, "caveat": rec.caveat},
            "rescaling": (f"GenomeLens values one carrier at the prescribing decision; Schackman values testing everyone starting "
                          f"treatment. The GenomeLens chain is rescaled with the source's own prevalence ({SCHACKMAN_PREVALENCE}) and "
                          f"test cost (${SCHACKMAN_TEST_COST:.0f})."),
            "reading": ("The health gains agree closely once rescaled; the costs do not, because the GenomeLens act cost ($150) is a "
                        "placeholder and Schackman's lifetime model includes regimen-switching costs over a lifetime. Agreement on one "
                        "quantity is a consistency check, not a validation."),
        })
    for key, drug in (("allopurinol_jutkowitz", "allopurinol"), ("carbamazepine_plumpton", "carbamazepine")):
        r = EXTERNAL_CEAS.get(key)
        if r is not None:
            out.append({"decision": f"HLA testing before {drug}", "genomelens": None,
                        "published": {"source": r.source, "pmid": r.pmid, "icer": r.icer},
                        "reading": "GenomeLens has no model of this decision, so there is nothing to compare; the published analysis is "
                                   "reported as it stands."})
    return out



# ── reporting items 3 and 4 of HEMA 6.6: across a range of prices, and the cost components ─────────────────────────────

def price_range(draws: dict, *, wtp: float, param_key: str, low: float, high: float, steps: int = 9) -> dict:
    """The probability each option is best and the expected loss of each, across the test price's registered range (HEMA 6.6 item 3:
    "across a range of prices"). Exact: the test cost enters incremental cost one-for-one, so each draw is shifted, not resampled."""
    cost, qaly, tc = list(draws["cost"]), list(draws["qaly"]), list(draws["test_cost"])
    pts = []
    for i in range(steps):
        price = low + (high - low) * i / (steps - 1) if steps > 1 else low
        shifted = [c - t + price for c, t in zip(cost, tc, strict=True)]
        r = at_threshold(shifted, qaly, wtp)
        pts.append({"price": price, "mean_inmb": r["mean_inmb"], "p_best": r["p_best"],
                    "expected_loss_dollars": r["expected_loss_dollars"], "evpi_dollars": r["evpi_dollars"],
                    "option_with_highest_expected_net_benefit": r["option_with_highest_expected_net_benefit"]})
    return {"param": param_key, "low": low, "high": high, "wtp": float(wtp), "points": pts,
            "basis": "the registered low to high of the test's list price; an axis for reading the result, not a new parameter value"}


def cost_components(draws: dict) -> dict:
    """Incremental cost broken into its components with each one's share of the variance (HEMA 6.6 item 4: "disaggregated cost
    components where uncertainty in costs materially affects the result, with the main contributors identified").

    incremental cost = intervention cost + test cost - cost averted. Each component's share is cov(component, total) / var(total),
    so the shares sum to one; a component that moves against the total has a negative share."""
    iv, tc, av = list(draws.get("intervention_cost") or []), list(draws.get("test_cost") or []), list(draws.get("cost_averted") or [])
    if not iv or not av:
        return {"available": False, "reason": "the draws do not carry cost components"}
    comps = {"intervention cost": iv, "test cost": tc, "cost averted (enters as a saving)": [-a for a in av]}
    total = [a + b + c for a, b, c in zip(iv, tc, (-x for x in av), strict=True)]
    mt = _mean(total)
    var = sum((x - mt) ** 2 for x in total) / max(1, len(total) - 1)
    rows = []
    for name, xs in comps.items():
        m = _mean(xs)
        cov = sum((x - m) * (y - mt) for x, y in zip(xs, total, strict=True)) / max(1, len(total) - 1)
        rows.append({"component": name, "mean": m, "sd": _sd(xs), "variance_share": (cov / var) if var > 0 else 0.0})
    err = max(abs(t - c) for t, c in zip(total, draws["cost"], strict=True))
    main = max(rows, key=lambda r: abs(r["variance_share"]))["component"] if var > 0 else None
    return {"available": True, "rows": rows, "mean_incremental_cost": mt, "identity_max_abs_error_dollars": err,
            "main_contributor": main,
            "note": ("Components are the engine's rounded per-draw values; their sum matches the exact incremental cost to within the "
                     "rounding shown.")}


# ── model averaging across scenarios (HEMA 4.5) ─────────────────────────────────────────────────────────────────────────

def model_average(scenario_draws: dict[str, dict], weights: dict[str, dict] | None, *, wtp: float) -> dict:
    """Bring scenario-only uncertainty into one distribution by weighting the scenarios (HEMA 4.5: "where the alternatives can be
    enumerated and weighted, model averaging is preferable").

    ONLY WITH JUSTIFIED WEIGHTS. A weight is an elicited quantity and needs its basis stated (structured elicitation, a published
    preference, an explicit judgment with its reason). With no recorded weights this returns not-available and says why, rather than
    defaulting to equal weights, which would be a judgment presented as a method.

    `scenario_draws`: {scenario_id: {"cost", "qaly"}}; `weights`: {scenario_id: {"weight": w, "basis": "..."}}, weights summing to 1."""
    if not weights:
        return {"available": False,
                "reason": ("no scenario weights are recorded with a stated basis, so the scenarios are reported side by side and not "
                           "averaged (HEMA 4.5); equal weights would be a judgment presented as a method")}
    missing = [k for k, w in weights.items() if not str(w.get("basis") or "").strip() or k not in scenario_draws]
    total = sum(float(w["weight"]) for w in weights.values())
    if missing or abs(total - 1.0) > 1e-6:
        return {"available": False, "reason": f"weights must each carry a basis, name a computed scenario and sum to 1 (problems: {missing}, sum {total:.3f})"}
    cost, qaly = [], []
    for k, w in sorted(weights.items()):
        d = scenario_draws[k]
        take = int(round(float(w["weight"]) * len(d["cost"])))
        cost += list(d["cost"][:take])
        qaly += list(d["qaly"][:take])
    r = scenario_summary({"cost": cost, "qaly": qaly}, wtp=wtp)
    return {"available": True, "weights": weights, **r,
            "basis": "a mixture of the scenario PSAs, each contributing draws in proportion to its weight"}
