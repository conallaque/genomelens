# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Pharmacogenomic audits for the main report's appendix: attribution, monetization, decision evidence, the value gateway.

Layer: L2 economics. Phase 9 batch B4. Four audits, one adapter each. Three describe the models; the gateway audit (A17) is scored
on this run's actionable genes and shows the gateway's state only, never a dollar.

DOLLARS. Two entries show model-level dollars, each in the price year (decision D-038) with the "MODEL AUDIT:" badge, and only
where the source's own price year is known:

- the attribution model (A2) states every figure in the price year already (`econ/parameters/currency.py::usd` and the
  pathway chains restate each input from its source year); the adapter checks that the currency module's target year is the
  price year and shows no dollar if it is not;
- the monetization audit (A13) books `willingness to pay * delta QALY - delta cost` from each source's own cost, which the module
  leaves in the source's price year. The adapter restates that cost from the source's stated year and shows the figure only for
  a single US-dollar source with a stated year; every other pathway is listed without a dollar and with the reason.
"""
from __future__ import annotations

from collections import Counter
from collections.abc import Mapping
from typing import Any

from econ.adapters import audit_models
from econ.adapters.audit_models import (
    NO_DOLLAR,
    RUN_SCOPE,
    adapter,
    by,
    count,
    entry,
    models,
    table,
    words,
    yn,
)
from econ.adapters.facts import RunFacts
from econ.adapters.rows import (
    AUDIT_USD_MODEL,
    AUDIT_USD_POPULATION,
    Applicability,
    AuditEntry,
    AuditFigure,
    Budget,
    price_year,
)

# ── A2 attribution_model ─────────────────────────────────────────────────────────────────────────────────────────────────

def _attribution_model(_f: RunFacts, _b: Budget) -> list[AuditEntry]:
    from econ.audit import attribution_model as am
    from econ.parameters.currency import TARGET_YEAR
    year_ok = int(TARGET_YEAR) == price_year() and audit_models.SHOW_MODEL_DOLLARS
    rows, figs = [], [count("pathways", len(am.ATTRIBUTIONS))]
    for a in am.ATTRIBUTIONS.values():
        rng = a.attributable_range
        rows.append((words(a.pathway), a.gene, a.drug, f"{a.uptake.low:g} to {a.uptake.high:g}",
                     "no value booked" if rng is None else "the lower end of the range",
                     yn(a.substitution_valid), yn(a.genotyping_available)))
        if year_ok and a.payoff_if_triggered is not None:
            figs.append(AuditFigure(AUDIT_USD_MODEL, f"{words(a.pathway)}: payoff if triggered, per patient",
                                    round(float(a.payoff_if_triggered), 2), price_year()))
        if year_ok and rng is not None:
            figs.append(AuditFigure(AUDIT_USD_MODEL, f"{words(a.pathway)}: genome-attributable value booked, per patient",
                                    round(float(rng[0]), 2), price_year()))
    booked = sum(1 for a in am.ATTRIBUTIONS.values() if a.attributable_range is not None)
    summary = ("One testing-uptake parameter moves the health increment and the avoided test in opposite directions, so each "
               f"pathway is shown at both ends and the lower is booked: {booked} of {len(am.ATTRIBUTIONS)} pathways book a "
               "value." + ("" if year_ok else NO_DOLLAR))
    return [entry("audit.attribution_model", am.__name__, "Pharmacogenomic attribution from one uptake parameter", summary,
                  figs, table(("Pathway", "Gene", "Drug", "Testing uptake", "Booked", "Test replaceable", "Gene genotyped"),
                              rows, "One row per pathway."))]


# ── A13 monetization ─────────────────────────────────────────────────────────────────────────────────────────────────────

def _single_source_dollar(pathway: str, verdict: Any, wtp: float) -> tuple[float | None, str]:
    """(the net benefit in price-year dollars, a note): the producer's own booked figure, which it restates from each source's
    price year (review 2026-11-18, L2-06: this adapter restated on its own, so the producer's total and the appendix gave two
    dollars for one pathway). Where the producer booked the lower of two readings, its reason travels as a caveat."""
    if verdict.conditional_nmb is None:
        return None, verdict.reason or "no conditional value is booked"
    return round(float(verdict.conditional_nmb), 2), verdict.reason


def _monetization(_f: RunFacts, _b: Budget) -> list[AuditEntry]:
    from econ.audit import monetization as mo
    ev = mo.evaluate()
    mon = mo.monetized()
    a = mo.audit()
    wtp = float(mo.DEFAULT_WTP)
    rows, figs = [], [count("pathways evaluated", len(ev)), count("pathways monetized", len(mon)),
                      count("pathways blocked by a gate", len(a["blocked"])),
                      count("pathways with a threshold verdict only", len(mo.threshold_verdicts()))]
    for k, v in sorted(ev.items()):
        if v.is_monetized:
            dollar, note = _single_source_dollar(k, v, wtp)
            if dollar is not None and audit_models.SHOW_MODEL_DOLLARS:
                figs.append(AuditFigure(AUDIT_USD_POPULATION, f"{words(k)}: conditional net benefit, per patient tested",
                                        dollar, price_year()))
            shown = dollar is not None and audit_models.SHOW_MODEL_DOLLARS
            rows.append((words(k), "monetized", "none", words(v.denominator),
                         ("shown above" + (f"; {note}" if note else "")) if shown else
                         f"no dollar shown: {note}" if dollar is None else "no dollar in this appendix; the figure is on the ledger row, valued once"))
        else:
            rows.append((words(k), "blocked", ", ".join(words(g) for g in v.failed) or "none", "none", "no value"))
    for k, t in sorted(mo.threshold_verdicts().items()):
        rows.append((words(k), "threshold verdict", "none", "none",
                     f"no dollar shown: the source is in {t.currency} at {'a stated' if t.price_year else 'an unstated'} "
                     "price year"))
    summary = (f"{len(mon)} of {len(ev)} pathways pass every gate and may be booked, only as a conditional value per patient "
               "tested, never an expected value: no lifetime exposure probability exists to weight them."
               + ("" if audit_models.SHOW_MODEL_DOLLARS else NO_DOLLAR))
    return [entry("audit.monetization", mo.__name__, "What may be booked as a defensible dollar", summary, figs,
                  table(("Pathway", "Result", "Gates failed", "Per", "Dollar"), rows,
                        "One row per pathway. This table answers one question, whether a conditional value may be booked; the state of the "
                        "decision itself is the ledger's, which values it once."))]


# ── A16 pgx_evidence ─────────────────────────────────────────────────────────────────────────────────────────────────────

def _pgx_evidence(_f: RunFacts, _b: Budget) -> list[AuditEntry]:
    from econ.audit import pgx_evidence as pe
    rows = pe.rows()
    problems = pe.validate()
    verdicts = Counter(str(r["verdict"]) for r in rows)
    priced = sum(verdicts[v] for v in pe.PRICED)
    body = [(r["drug"], r["gene"], r["phenotype"], r["grade"].lower(), words(r["verdict"]),
             words((r.get("exposure") or {}).get("measure") or "none")) for r in rows]
    summary = (f"{len(rows)} gene-drug decision rows each carry their sources, a grade and a verdict: {priced} could be "
               f"priced, {verdicts[pe.ZERO]} are zero by evidence, {verdicts[pe.NOT_PRICEABLE]} are not priceable and "
               f"{verdicts[pe.NEEDS_CALLER]} need a caller. The rule check finds {len(problems)} violations.")
    figs = (count("decision rows", len(rows)), count("rule violations", len(problems)), count("could be priced", priced),
            *by(verdicts, "rows"))
    return [entry("audit.pgx_evidence", pe.__name__, "Pharmacogenomic decision evidence table", summary, figs,
                  table(("Drug", "Gene", "Phenotype", "Evidence grade", "Verdict", "Exposure measure"), body,
                        "One row per decision."))]


# ── A17 pgx_value ────────────────────────────────────────────────────────────────────────────────────────────────────────

def _has_actionable(f: RunFacts) -> Applicability:
    if any(isinstance(r, Mapping) and r.get("gene") for r in f.pgx_actionable):
        return Applicability(True)
    return Applicability(False, "no actionable pharmacogenomic gene in this run")


def _drug_in_play(drug: str, f: RunFacts) -> tuple[bool, bool]:
    """(currently taken, planned) from the drugs the run was told, matching the pathway's first drug name."""
    key = str(drug).split("(")[0].split("/")[0].strip().lower()
    cur = any(key and (key in d.lower() or d.lower() in key) for d in f.current_drugs)
    plan = any(key and (key in d.lower() or d.lower() in key) for d in f.planned_drugs)
    return cur, plan


def _pgx_value(f: RunFacts, _b: Budget) -> list[AuditEntry]:
    from econ.audit import pgx_value as pv
    from pgx.state import MedicationContext
    seen: dict[tuple[str, str], dict[str, Any]] = {}
    for r in f.pgx_actionable:
        if not isinstance(r, Mapping) or not r.get("gene"):
            continue
        gene, pheno = str(r["gene"]), str(r.get("phenotype") or "")
        if (gene, pheno) in seen:
            continue
        res = pv.resolve_pgx_value(gene, pheno)
        cur, plan = _drug_in_play(str(res.get("drug") or r.get("drug") or ""), f)
        if cur or plan:
            res = pv.resolve_pgx_value(gene, pheno, MedicationContext(drug=str(res.get("drug") or ""),
                                                                      currently_prescribed=cur,
                                                                      prescription_anticipated=plan))
        seen[(gene, pheno)] = res
    rows = [(g, p, words(r.get("status")), yn(r.get("eligible")), yn(r.get("conditional")),
             words(r.get("realization") or "none"), words(r.get("capability"))) for (g, p), r in seen.items()]
    states = Counter(words(r.get("status")) for r in seen.values())
    summary = (f"{len(seen)} actionable pharmacogenomic results in this run were passed through the economic gateway, which "
               f"alone decides eligibility: {sum(1 for r in seen.values() if r.get('eligible'))} carry a present value, "
               f"{sum(1 for r in seen.values() if r.get('conditional'))} a conditional one. Only the gateway's state is shown.")
    figs = (count("actionable results", len(seen)), *by(states, "results"))
    return [entry("audit.pgx_value", pv.__name__, "Pharmacogenomic value through the gateway", summary, figs,
                  table(("Gene", "Phenotype", "Gateway state", "Present value", "Conditional", "Realization", "Detection"),
                        rows, "One row per actionable result."), scope=RUN_SCOPE)]


ADAPTERS = (
    adapter("audit.attribution_model", "econ.audit.attribution_model", "Pharmacogenomic attribution", _attribution_model,
            applies=models),
    adapter("audit.monetization", "econ.audit.monetization", "Monetization", _monetization, applies=models),
    adapter("audit.pgx_evidence", "econ.audit.pgx_evidence", "Pharmacogenomic decision evidence", _pgx_evidence,
            applies=models),
    adapter("audit.pgx_value", "econ.audit.pgx_value", "Pharmacogenomic value gateway", _pgx_value, applies=_has_actionable),
)

#: every econ module this family calls (`tests/structure/test_econ_reach_coverage.py` reads it)
MODULES = tuple(m for a in ADAPTERS for m in a.modules)
