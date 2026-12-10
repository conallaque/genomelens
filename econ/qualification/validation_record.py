# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""THE VALIDATION RECORD: what the engine's models have been checked against, stated at the strength the check has (pre-freeze item 4,
2026-10-23; the Lynch comparisons corrected in the final correction round, 2026-10-23).

Four different things are kept apart, in the vocabulary of the ISPOR-SMDM modeling good-practice task force:

  * REPRODUCTION (verification against the source's own outputs): a model rebuilt from a source's published parameters is run and its
    results set beside the outputs that source prints. The HFE C282Y model (de Graaff 2017) is one.
  * CROSS-CHECK (cross-validation): the model's results are set beside those of a model developed by OTHERS for a related question. The
    Lynch colorectal-surveillance model is set beside Kastrinos 2021, strategy by strategy.
  * RECOMPUTATION OF PRINTED ARITHMETIC: a source's printed totals are put through the arithmetic its conclusions rest on (dominance,
    the efficiency frontier, ICERs, net monetary benefit) and the results set beside what the source prints. This checks the source's
    arithmetic and this engine's reading of it; it does not rebuild the source's model. Kastrinos 2021, Table 2, is one.
  * EXTERNAL VALIDATION: results compared with observed outcomes in a population. No model here has had it, and the record says so.

WHAT KASTRINOS 2021 IS AND IS NOT HERE. It compares colonoscopy schedules among carriers who are already known; its table has no "not
identified" arm. So it does not answer the decision this engine values (returning a finding from a genome that is already sequenced:
acting on it against not having it), and it is carried beside that decision as the SECONDARY PUBLISHED-STRATEGY COMPARISON, never as the
decision's value and never in a total. The PRIMARY DECISION-RELEVANT COMPARISON is the model of identification against no identification
that the engine's evidence ranking selects (`econ.modeled_total.one_per_decision`): a published model where one applies at the person's
age (Guzauskas 2022 at the age it models), otherwise the model built here from published components, labeled hypothetical and
assumption-based (`econ.modeled_total.model_basis`).

A cross-check is reported as it comes out, including where this engine and the published model disagree. Nothing here is tuned to agree.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.validation_record` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.validation_record"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "validation_record", _sys.modules[__name__])

from econ.pathways.cancer import lynch_surveillance as _ls

SCHEMA = "validation_record/2"


def _ranks(v: list) -> list:
    order = sorted(range(len(v)), key=lambda i: v[i])
    r = [0.0] * len(v)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and v[order[j + 1]] == v[order[i]]:
            j += 1
        for k in range(i, j + 1):
            r[order[k]] = (i + j) / 2.0 + 1.0
        i = j + 1
    return r


def _spearman(a: list, b: list) -> float | None:
    ra, rb = _ranks(a), _ranks(b)
    n = len(a)
    ma, mb = sum(ra) / n, sum(rb) / n
    num = sum((x - ma) * (y - mb) for x, y in zip(ra, rb))
    den = (sum((x - ma) ** 2 for x in ra) * sum((y - mb) ** 2 for y in rb)) ** 0.5
    return None if den == 0 else num / den


def lynch_cross_check() -> dict:
    """The engine's Lynch lifetime model run at each strategy Kastrinos 2021 prints (carriers identified at 25, perfect adherence, both
    sexes weighted equally), set beside that source's lifetime CRC incidence, QALYs and cost. The engine runs to age 80 and counts
    deaths from the US life table; the source's horizon is its own, so incidence differences carry that."""
    from econ.pathways.cancer import lynch_surveillance as ls
    from econ.totals import modeled_total as mt
    rows, genes = [], {}
    for g in ("MLH1", "MSH2", "MSH6", "PMS2"):
        kw = mt._lynch_kwargs(g)
        kw["adherence"] = 1.0
        strategies = [r for r in ls.KASTRINOS_TABLE2 if r[0] == g]
        ref = strategies[0]
        eng = {}
        for _g, iv, sa, q, inc, cost in strategies:
            vals = [ls.lifetime_value(g, sx, 25.0, interval=iv, start_age=float(sa), **kw) for sx in ("male", "female")]
            eng[(iv, sa)] = tuple(sum(v[k] for v in vals) / 2 for k in ("cases_surveilled", "dqaly", "dcost"))
        e_ref = eng[(ref[1], ref[2])]
        for _g, iv, sa, q, inc, cost in strategies:
            e = eng[(iv, sa)]
            rows.append({"gene": g, "strategy": f"colonoscopy every {iv} years from {sa}", "published_incidence": inc,
                         "engine_incidence": round(e[0], 4), "difference_points": round((e[0] - inc) * 100, 1),
                         "published_dqaly_vs_least_intensive": round(q - ref[3], 3),
                         "engine_dqaly_vs_least_intensive": round(e[1] - e_ref[1], 3),
                         "published_dcost_vs_least_intensive": round(cost - ref[5]),
                         "engine_dcost_vs_least_intensive": round(e[2] - e_ref[2])})
        gr = [r for r in rows if r["gene"] == g]
        top = max(gr, key=lambda r: r["published_dqaly_vs_least_intensive"])         # the source's QALY-maximizing strategy
        genes[g] = {"strategies": len(gr),
                    "rank_correlation_of_incidence": round(_spearman([r["published_incidence"] for r in gr],
                                                                      [r["engine_incidence"] for r in gr]) or 0.0, 2),
                    "mean_abs_difference_points": round(sum(abs(r["difference_points"]) for r in gr) / len(gr), 1),
                    "engine_higher_in": sum(1 for r in gr if r["difference_points"] > 0),
                    "published_dqaly_gain_best_strategy": top["published_dqaly_vs_least_intensive"],
                    "engine_dqaly_gain_same_strategy": top["engine_dqaly_vs_least_intensive"],
                    "published_dcost_best_strategy": top["published_dcost_vs_least_intensive"],
                    "engine_dcost_same_strategy": top["engine_dcost_vs_least_intensive"],
                    "best_strategy": top["strategy"]}
    hi = sum(v["engine_higher_in"] for v in genes.values())
    rho = [v["rank_correlation_of_incidence"] for v in genes.values()]
    frac = [v["engine_dqaly_gain_same_strategy"] / v["published_dqaly_gain_best_strategy"] for v in genes.values()
            if v["published_dqaly_gain_best_strategy"]]
    saved = [g for g, v in genes.items() if v["published_dcost_best_strategy"] < 0 < v["engine_dcost_same_strategy"]]
    return {"comparator": "Kastrinos 2021, Gastroenterology (PMID 33839100), Table 2 (base case by gene)",
            "kind": "cross-check against a model developed by others", "rows": rows, "genes": genes,
            "n_comparisons": len(rows),
            "reading": (f"The ordering of strategies agrees (rank correlation of incidence {min(rho):.2f} to {max(rho):.2f} across the four "
                        f"genes): more intensive surveillance gives fewer cancers in both models. The engine's own model is the more "
                        f"conservative: its incidence is higher than the published model's in {hi} of {len(rows)} comparisons, and for each "
                        f"gene's QALY-maximizing strategy against the least intensive one it credits {min(frac):.0%} to {max(frac):.0%} of "
                        f"the published QALY gain (it counts deaths averted only; morbidity and stage-specific treatment cost are not "
                        f"credited), and for {', '.join(saved) if saved else 'no gene'} it shows added spending where the published model "
                        f"shows savings. Its no-surveillance risk comes from Kang 2022 and runs to age 80; the published model's risk is "
                        f"its own. The engine's inputs were not adjusted to match the published results. The gap is a limit of the "
                        f"engine's model, which values returning a finding (a different question from the source's) and is labeled "
                        f"hypothetical; it is not evidence that either model is right. " + _ls.KASTRINOS_DISCOUNT_NOTE)}


_SOURCE_NOTES = (
    "MSH2, colonoscopy every 2 years from age 25: the printed ICER (29,298.71 USD per QALY) implies an increment of 0.0310 QALYs, while the "
    "printed QALYs (29.696 against 29.668) give 0.028, and rounding to three decimals allows 0.027 to 0.029. The printed ICER cannot be "
    "reproduced from the printed totals. A reference-strategy QALY of 29.665 would reproduce it to the cent, but which printed figure is "
    "off cannot be settled without the source's supplement.",
    "The source's Results text gives the optimal MSH2 strategy's total cost as 32,261.21 USD; Table 2 prints that cost for the annual "
    "strategy and 26,231.66 USD for the biennial one.",
    "The source's Results text gives an ICER of 2,216.81 USD per QALY for the optimal PMS2 strategy; Table 2 prints '--' (the reference "
    "strategy) and no printed pair of totals reproduces that figure.")


def lynch_published_comparison() -> dict:
    """THE SECONDARY PUBLISHED-STRATEGY COMPARISON, recomputed from Kastrinos 2021's printed Table 2 for each gene: the frontier, the
    dominance classification, each ICER, and the optimal strategy's net monetary benefit at the registered threshold (the source's $100,000 per
    QALY in 2019 dollars, restated to the price year with the cost, decision D-038) against each of two
    comparators (the next efficient strategy and the least intensive strategy listed). Checked here against what the source prints. The
    source's model is NOT rebuilt: only the arithmetic of its printed totals is reproduced."""
    from econ.totals import modeled_total as mt
    genes = {g: mt.lynch_published_strategy_comparison(g) for g in ("MLH1", "MSH2", "MSH6", "PMS2")}
    rows = []
    for g, c in genes.items():
        nx, lt = c["comparisons"]
        rows.append({"gene": g, "optimal": c["optimal_strategy"], "frontier": c["frontier"],
                     "against_next_efficient": nx, "against_least_intensive": lt})
    rep = [c["reproduction"] for c in genes.values()]
    steps = [dict(x, gene=g) for g, c in genes.items() for x in c["icer_steps"]]
    bad = [x for x in steps if not x["printed_reproduced"]]
    n_strat = sum(len(c["strategies"]) for c in genes.values())
    ex = next(r for r in rows if r["gene"] == "MLH1")
    return {"label": mt.SECONDARY_COMPARISON_LABEL,
            "comparator": "Kastrinos 2021, Gastroenterology (PMID 33839100), Table 2",
            "kind": "recomputation of a source's printed arithmetic (the source's model is not rebuilt)",
            "setting": genes["MLH1"]["setting"], "rows": rows, "genes": genes, "n_strategies": n_strat,
            "classification_matches_printed": all(r["classification_matches_printed_column"] for r in rep),
            "optimal_matches_highest_nmb": all(r["optimal_matches_highest_nmb_at_wtp"] for r in rep),
            "icer_steps": steps, "printed_icers_reproduced": len(steps) - len(bad), "printed_icers_not_reproduced": len(bad),
            "source_notes": list(_SOURCE_NOTES),
            "reading": (f"Kastrinos 2021 compares colonoscopy schedules among carriers who are already known; it prints no 'not identified' "
                        f"arm, so it is not the value of identifying a carrier and is carried beside each Lynch decision, never as its value. "
                        f"The same optimal strategy has two net monetary benefits, because it is set against two comparators. For MLH1 they "
                        f"are {ex['against_next_efficient']['nmb_at_wtp']:,.0f} USD against the next efficient strategy (the source's own "
                        f"incremental comparison) and {ex['against_least_intensive']['nmb_at_wtp']:,.0f} USD against the least intensive "
                        f"strategy listed (current management for a family history of colorectal cancer, which the source rates dominated). "
                        f"Neither is the other's estimate. All {n_strat} printed strategies are classified as the source classifies them and "
                        f"each gene's optimal strategy is the highest net monetary benefit at the source's threshold; "
                        f"{len(steps) - len(bad)} of the {len(steps)} printed ICERs reproduce from the printed totals"
                        + (f", and {len(bad)} does not (see the source notes). " if bad else ". ") + _ls.KASTRINOS_DISCOUNT_NOTE),
            "not_reproducible": ("the source's Markov model itself (its parameters are in its supplement and code, not in the printed "
                                 "tables), its no-intervention outcomes (Supplemental Table S4) and its full strategy tables "
                                 "(Supplemental Table S5), which this release could not retrieve")}


def model_basis_audit() -> dict:
    """How every registered carrier value stands against the rule: a published model's printed result, or a hypothetical,
    assumption-based value built here (no published model of the decision is applied)."""
    from econ.totals import modeled_total as mt
    by: dict = {}
    for cv in mt.CARRIER_VALUES:
        by.setdefault(mt.model_basis(cv), []).append(cv.key)
    # ROWS ARE NOT STUDIES (final correction, 2026-10-23): the published rows rest on a few published analyses, one of which supplies
    # many rows (the strategies of a single analysis), and most hypothetical rows are first-pass pediatric models; the count says both
    pub_sources = {str(cv.source) for cv in mt.CARRIER_VALUES if mt.model_basis(cv) == mt.BASIS_PUBLISHED}
    ped_hyp = sum(1 for cv in mt.CARRIER_VALUES if mt.model_basis(cv) == mt.BASIS_HYPOTHETICAL and cv.key.startswith("carrier_ped_"))
    return {"counts": {k: len(v) for k, v in sorted(by.items())},
            "published_sources": len(pub_sources), "hypothetical_pediatric_rows": ped_hyp,
            "hypothetical_rows": sorted(by.get(mt.BASIS_HYPOTHETICAL, [])),
            "statement": (f"{len(by.get(mt.BASIS_PUBLISHED, []))} registered values (rows, not independent studies) rest on "
                          f"{len(pub_sources)} published analyses, and {len(by.get(mt.BASIS_HYPOTHETICAL, []))} are hypothetical and "
                          f"assumption-based ({ped_hyp} of them first-pass pediatric models): built here from published components, an "
                          "analyst scenario or a first-pass economist model, not a published model's result. None is externally "
                          "validated. The drug-response decisions are assembled from published inputs and carry no basis label.")}


def hfe_reproduction() -> dict:
    """The HFE C282Y model rebuilt from de Graaff 2017's published parameters, set beside the outputs that source prints (males)."""
    from econ.pathways.iron import hfe_degraaff2017 as h
    v = h.validation("male")
    pub = v["published"]
    rows = [("population life expectancy, years", pub["population_le"], v["population_le"]),
            ("life expectancy of an untreated homozygote, years", pub["homozygote_le"], v["homozygote_le_untreated"])]
    for name, p_, r_ in zip(("no biochemical expression", "biochemical expression", "clinical disease", "severe disease"),
                            pub["time_in_states"], v["time_in_states_untreated"]):
        rows.append((f"years in state: {name} (untreated)", p_, r_))
    rows.append(("QALYs per man screened (the screening analysis's implied figure)", v["screening_cea_qaly_per_man_screened"],
                 v["qaly_per_man_screened"]))
    worst = max(rows, key=lambda r: abs((r[2] - r[1]) / r[1]))
    return {"comparator": "de Graaff 2017 (PMID 29442300), Tables 3 and 4 and the screening analysis (PMID 28035629)",
            "kind": "reproduction of a source's own printed outputs (verification)",
            "rows": [{"quantity": q, "published": round(p_, 6), "reproduced": round(r_, 6),
                      "difference_percent": round((r_ - p_) / p_ * 100, 2)} for q, p_, r_ in rows],
            "reading": ("The rebuilt model reproduces the source's untreated-cohort outputs and the screening analysis's per-man figure "
                        "within the tolerances its tests state: 0.25 years for population life expectancy, 0.2 years for the rest, "
                        f"2% for the per-man figure. The largest relative gap is for \u201c{worst[0]}\u201d: {worst[2] - worst[1]:+.3f} "
                        f"against {worst[1]:g} printed ({(worst[2] - worst[1]) / worst[1] * 100:+.2f}%). This verifies the arithmetic "
                        "against the source; the treated arm is NOT validated by it (the source's published outputs do not test the "
                        "treated arm).")}


_NUMBER_WORDS = {1: "One", 2: "Two", 3: "Three", 4: "Four", 5: "Five", 6: "Six"}


def _reproduction_sentence(entries: list[dict]) -> str:
    """Which published models rebuilt here reproduce their source's printed outputs, from the ledger (A16, 2026-11-23): each entry
    that counts as a reproduction and passed is named, and each comparison that did not reproduce every printed number (a reading
    of a source's inputs, or a printed intermediate that disagrees with the source's own results) is said to be recorded as found,
    under its own name. A comparison that does not pass is never counted as a reproduction."""
    from econ.audit import outcome_targets as _ot
    repro = [e for e in entries if e.get("count_as") == "reproduced_against_source_outputs"]
    passed = [e.get("statement_name") or e["label"] for e in repro if e["result"] == _ot.PASS]
    missed = [e.get("miss_name") or e.get("statement_name") or e["label"] for e in repro if e["result"] == _ot.MISS]
    n = len(passed)
    if not n:
        out = "No model reproduces its source's printed outputs."
    else:
        out = (f"{_NUMBER_WORDS.get(n, str(n))} model{'' if n == 1 else 's'} reproduce{'s' if n == 1 else ''} "
               f"{'its' if n == 1 else 'their'} source{'' if n == 1 else 's'}' printed outputs ({'; '.join(passed)}).")
    if missed:
        k = len(missed)
        out += (f" {_NUMBER_WORDS.get(k, str(k))} comparison{'' if k == 1 else 's'} of a rebuilt model with its source did not "
                f"reproduce every printed number and {'is' if k == 1 else 'are'} recorded as found ({'; '.join(missed)}).")
    return out


def _clopidogrel_cross_check_sentence(entries: list[dict]) -> str:
    """The clopidogrel escalation model's cross-check against Dong 2023's 100%-clopidogrel scenario, from its ledger entry (every number is the entry's)."""
    e = next((x for x in entries if x["id"] == "clopidogrel_engine_vs_dong2023_100pct_clopidogrel"), None)
    if e is None:
        return ""
    o = e["observed"]
    sign = "the sign of the effect is established" if o["sign_established"] else "the sign of the effect is not established by either model"
    return (f"The clopidogrel escalation model is cross-checked against Dong 2023's scenario of the same comparison and {'agrees' if e['result'] == 'pass' else 'does not agree'}: "
            f"its net benefit per patient tested is {o['engine_net_benefit_per_patient_tested']:,.0f} USD against {o['dong_net_benefit_per_patient_tested']:,.0f} USD, "
            f"{o['ratio_of_the_two']:.0f} times apart, and {sign}. ")


def build() -> dict:
    # THE COUNTS ARE THE LEDGER'S (A5, 2026-11-23; review Q6): `data/validation/outcome_targets.json`, recomputed by a test. They
    # were typed literals, so a new check left them wrong, and a miss had nowhere to be recorded.
    from econ.audit import outcome_targets as _ot
    lyn, hfe, cmp_, mb = lynch_cross_check(), hfe_reproduction(), lynch_published_comparison(), model_basis_audit()
    entries = _ot.load()
    c = _ot.record_counts(entries)
    observed = _ot.observed_outcome_rows(entries)
    n_cons = sum(1 for r in observed if r["result"] == _ot.CONSISTENT)
    # the engine's two cohort models against each other (A7, 2026-11-23): a cross-check between models of this project
    internal = [e for e in entries if e.get("count_as") == "cross_checked_between_two_engine_models"]
    agree = sum(1 for e in internal if e["result"] in (_ot.PASS, _ot.CONSISTENT))
    repro_txt = _reproduction_sentence(entries)
    internal_txt = ("" if not internal else
                    "The legacy cohort model is cross-checked against the engine's own on one question, with the differences "
                    "inputs can remove removed: " + ("the two agree within the gap their different background mortality "
                                                     "allows. " if agree == len(internal) else
                                                     "the gap is larger than their different background mortality allows. "))
    return {"schema": SCHEMA, "reproductions": [hfe], "cross_checks": [lyn], "published_comparisons": [cmp_], "model_basis": mb,
            "counts": c, "observed_outcomes": observed,
            "statement": (f"{repro_txt} The Lynch colorectal-surveillance "
                          "model is cross-checked against Kastrinos 2021 and is the more conservative; Kastrinos's printed table is "
                          "recomputed (frontier, dominance, ICERs, net monetary benefit) and carried beside each Lynch decision as a "
                          "secondary comparison of surveillance schedules among known carriers, not as the value of identifying a "
                          f"carrier. {_clopidogrel_cross_check_sentence(entries)}{internal_txt}{c['restated_values_inverted_to_source_terms']} restated adult values are "
                          "inverted to their "
                          f"sources' printed terms, and {c['restated_value_misses']} "
                          f"{'does' if c['restated_value_misses'] == 1 else 'do'} not invert. Values with no published model are "
                          "labeled hypothetical and assumption-based. "
                          f"{c['checked_against_observed_outcomes']} model outputs are compared with observed outcomes, recorded as "
                          f"found and never tuned: {c['observed_outcome_misses']} miss and {n_cons} "
                          f"{'is' if n_cons == 1 else 'are'} consistent. No model has been externally validated against observed "
                          "outcomes.")}
