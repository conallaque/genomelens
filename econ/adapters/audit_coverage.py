# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Coverage audits for the main report's appendix, scored on this run with each module's own definitions.

Layer: L2 economics. Phase 9 batch B4. Eight audits: the coverage ledger, the finding disposition, the frontier ledger, model
coverage, no-value reasons, numeric coverage, portfolio closure and value transition. Four of them (coverage ledger, finding
disposition, model coverage, no-value reasons) count this run's findings; the frontier ledger is gated to the genes this run
read; value transition is computed only where bloodwork gates a decision; numeric coverage and portfolio closure describe the
models. No dollar figure is shown.

THE RUN 03 RULE. `coverage_ledger.run03_measured()` and `model_coverage.run03_measured()` score a historical run (Run 03: 9.5
percent "coverage" that was a routing rate). They are never called here: this run is scored with the same definitions, from
this run's own funnel. `model_coverage.phrase_headline` is never called either: an audit entry is not a headline.

THE RUN'S FUNNEL. The run's facts carry the production funnel (`economics_result["qualified_coverage_funnel"]`), not the
pipeline's count of all findings, so the coverage ledger starts at the findings that reached the economics module and leaves its
`findings_considered` stage unset (absent is not zero): its share is fully valued over routed, not over every finding.
"""
from __future__ import annotations

from collections import Counter
from collections.abc import Mapping
from typing import Any

from econ.adapters.audit_models import (
    RUN_SCOPE,
    adapter,
    by,
    count,
    entry,
    few,
    models,
    pl,
    table,
    words,
    yn,
)
from econ.adapters.facts import RunFacts
from econ.adapters.rows import Applicability, AuditEntry, Budget


def _econ_rows(f: RunFacts) -> list[Mapping[str, Any]]:
    return [r for r in ((f.economics_result or {}).get("findings_with_economics") or ()) if isinstance(r, Mapping)]


def _has_economics(f: RunFacts) -> Applicability:
    if not (f.economics_result or {}).get("qualified_coverage_funnel"):
        return Applicability(False, "no economics result in this run")
    return Applicability(True)


# ── A7 coverage_ledger ───────────────────────────────────────────────────────────────────────────────────────────────────

#: the ledger's stages this run measures, each with the production dimension that stage needs; a finding counts at a stage only
#: when it cleared EVERY dimension up to that stage (the production funnel counts each dimension on its own, so its raw counts are
#: not nested and would show false violations; the ledger's own definition is a funnel). The ledger's QALY, life-year and cost
#: stages have no production dimension of their own and stay unset.
_CHAIN = (("pathways_identified", "identity"), ("with_clinical_state", "clinical_state"), ("with_explicit_decision", "decision"),
          ("with_comparator", "comparator"), ("with_attribution", "attribution"), ("with_complete_provenance", "provenance"))


def _cleared(row: Mapping[str, Any]) -> list[str]:
    """The ledger stages this finding cleared, in order, stopping at the first dimension it did not establish."""
    est = {d.get("dimension"): bool(d.get("established"))
           for d in (row.get("result_qualification_detail") or {}).get("dimensions") or () if isinstance(d, Mapping)}
    out: list[str] = []
    for stage, dim in _CHAIN:
        if not est.get(dim):
            return out
        out.append(stage)
    if row.get("result_qualification") == "evidence_qualified":
        out.append("fully_valued")
    return out


def _coverage_ledger(f: RunFacts, _b: Budget) -> list[AuditEntry]:
    from econ.audit import coverage_ledger as cl
    rows = _econ_rows(f)
    routed = int((f.economics_result or {}).get("n_economic_rows") or len(rows))
    led = cl.EconomicCoverageLedger()
    led.set("routed_to_economics", routed, "findings that reached the economics module in this run")
    tally = Counter(stage for r in rows for stage in _cleared(r))
    for stage, _dim in (*_CHAIN, ("fully_valued", "")):
        led.set(stage, tally[stage])
    desc = led.describe()
    bad = desc["violations"]
    table_rows = [(s["stage"].replace("_", " "), s["description"],
                   "not measured in this run" if s["count"] is None else s["count"]) for s in desc["stages"]]
    full = led.counts["fully_valued"]
    summary = (f"{full} of the {pl(routed, 'finding')} that reached economics in this run {'is' if full == 1 else 'are'} fully "
               "valued (a defensible genomic net benefit); reaching economics is a routing count, not coverage."
               if routed else "No finding reached the economics module in this run, so there is no funnel to score.")
    figs = [count("findings that reached economics", routed),
            *(count(f"{s.replace('_', ' ')}", n) for s, n in led.counts.items() if s != "routed_to_economics"),
            count("funnel violations (a stage larger than the one before)", len(bad))]
    if routed:
        figs.append(count("percent of those fully valued", round(100 * full / routed)))
    return [entry("audit.coverage_ledger", cl.__name__, "What economic coverage means, stage by stage", summary, figs,
                  table(("Stage", "What it means", "Findings"), table_rows, "This run's funnel."), scope=RUN_SCOPE)]


# ── A10 finding_disposition ──────────────────────────────────────────────────────────────────────────────────────────────

class _Blocker:
    def __init__(self, value: str) -> None:
        self.value = value


def _typed_from_row(row: Mapping[str, Any]):
    """The disposition a finding row's own `not_valued_reason` and `kind` give it, or None (see `_Result.typed_by_row`)."""
    from econ.audit import finding_disposition as fd
    why = " ".join(str(row.get("not_valued_reason") or row.get("econ_exclusion_reason") or "").lower().split())
    kind = str(row.get("kind") or "")
    D = fd.FindingDisposition
    if why.startswith("recessive carrier") or "not the patient" in why:
        return D.REPRODUCTIVE_ONLY
    if why.startswith("valued at zero") or "does not change care" in why:
        return D.NO_ACTION_INDICATED
    if why.startswith("modifier allele") or kind == "wellness_trait":
        return D.DELIBERATELY_NOT_MONETIZED
    if not why and kind in ("neurochem", "addiction", "nutrient") and (row.get("outcome_value") or row.get("prevalence")):
        return D.MODEL_GAP                        # a curated scenario exists; no defensible model connects it to a value
    return None


class _Result:
    """A finding's row, shaped as `finding_disposition.disposition_for` reads an economic result."""

    payoff_if_triggered = None
    value = None

    def __init__(self, row: Mapping[str, Any]) -> None:
        blocked = (row.get("result_qualification_detail") or {}).get("blocked_by") or ()
        self.bookable = bool(row.get("result_bookable"))
        self.mechanism = "pharmacogenomic" if row.get("kind") == "pgx" else ""
        self.benefit_id = str(row.get("canonical_benefit_id") or "")
        self.blocker = _Blocker(str(blocked[0])) if blocked else None
        #: a row that is not bookable, not pharmacogenomic and names no blocker cannot be typed from the finding row: the module
        #: would file it as "refused or error", which the row does not say, so it is counted apart instead
        #: the disposition the row's OWN words and kind give it when the module cannot read it (Q-10, 2026-12-02: 13 of 20 findings were counted
        #: "cannot be typed from the finding row"): a recessive carrier is the child's, a "valued at zero" row asks for no action, a modifier or a
        #: wellness trait is a policy not to price, a curated scenario with no model is a model gap. None when the row says none of these.
        self.typed_by_row = None if (self.bookable or self.mechanism or self.blocker is not None) else _typed_from_row(row)
        self.readable = (self.bookable or self.mechanism == "pharmacogenomic" or self.blocker is not None or self.typed_by_row is not None)


def _any_economics_rows(f: RunFacts) -> Applicability:
    return Applicability(True) if _econ_rows(f) else Applicability(False, "no finding reached the economics module in this run")


def _disposition(f: RunFacts, _b: Budget) -> list[AuditEntry]:
    from econ.audit import finding_disposition as fd
    every = [_Result(r) for r in _econ_rows(f)]
    results = [r for r in every if r.readable]
    unread = len(every) - len(results)
    forced = [r for r in results if r.typed_by_row is not None]
    a = fd.accounting([r for r in results if r.typed_by_row is None])
    for r in forced:                                                     # the row's own words type it (Q-10); the table still sums to the typed count
        k = r.typed_by_row.value
        a["by_disposition"][k] = a["by_disposition"].get(k, 0) + 1
        a["total_findings"] += 1
        a["economically_classified"] += 1
        if r.typed_by_row.is_closable:
            a["closable"] += 1
        else:
            a["terminal"] += 1
    pathways = fd.unique_pathways([r for r in results if r.typed_by_row is None])
    rows = [(words(k), "yes" if fd.FindingDisposition(k).is_closable else "no", n)
            for k, n in a["by_disposition"].items() if n]
    summary = (f"{pl(len(every), 'finding')} reached economics in this run; {a['total_findings']} can be typed from its row, each "
               f"with exactly one disposition: {a['defensibly_monetized']} valued, {a['closable']} that more evidence or "
               f"modeling could still move, {a['terminal']} terminal by nature. {unread} cannot be typed from the finding row.")
    figs = (count("findings that reached economics", len(every)), count("typed with one disposition", a["total_findings"]),
            count("not typed from the finding row", unread), count("unclassified", a["unclassified"]),
            count("defensibly valued", a["defensibly_monetized"]), count("closable by evidence or modeling", a["closable"]),
            count("terminal by nature", a["terminal"]), count("distinct pathways behind them", pathways["unique_pathways"]))
    return [entry("audit.finding_disposition", fd.__name__, "Exact economic disposition per finding", summary, figs,
                  table(("Disposition", "Closable", "Findings"), rows, "Dispositions that occur in this run."),
                  scope=RUN_SCOPE)]


# ── A11 frontier_ledger ──────────────────────────────────────────────────────────────────────────────────────────────────

def _ledger_genes(f: RunFacts) -> set[str]:
    """The genes this run is ACTIONABLE on, for gating the value ledger. The ledger's own gate asks only whether a gene was
    called, so a person called normal at CYP2C19 would still get a clopidogrel row (found by B1); this set is smaller: the genes of
    the run's actionable pharmacogenomic findings (a compound pathway label such as TPMT/NUDT15 counts when either gene is
    actionable, and an HLA-B finding for abacavir names HLA-B*57:01) plus the genes of pathogenic or likely pathogenic findings,
    which the ledger's non-pharmacogenomic rows (HFE, the cascade pathways, CFTR) need."""
    genes: set[str] = set()
    for r in f.pgx_actionable:
        if not isinstance(r, Mapping) or not r.get("gene"):
            continue
        g = str(r["gene"])
        genes.add(g)
        if g in ("TPMT", "NUDT15"):
            genes |= {"TPMT", "NUDT15"}
        if g.startswith("HLA-B") and ("57" in g or "abacavir" in str(r.get("drug") or "").lower()):
            # the loop gate wants the pathway's label; the row gate reads the finding id `pgx:HLA-B*57:01` as `HLA-B*57`
            # (`frontier_ledger._row_genes` splits on every colon), so both spellings are passed
            genes |= {"HLA-B*57:01", "HLA-B*57"}
    genes |= {str(r["gene"]) for r in f.clinical_findings if isinstance(r, Mapping) and r.get("gene")}
    return genes


def _frontier(f: RunFacts, _b: Budget) -> list[AuditEntry]:
    from econ.audit import frontier_ledger as fl
    everything = fl.build_ledger(None)
    run = fl.build_ledger(_ledger_genes(f))
    rec = run.reconcile(run.total_bookable())
    blocked = [r for r in run.rows if r.blocked_reason]
    skipped = len(everything.rows) - len(run.rows)
    rows = [(words(r.economic_benefit_id), r.beneficiary, words(r.mechanism), "yes" if r.blocked_reason else "no")
            for r in run.rows]
    summary = (f"The value ledger holds {len(everything.rows)} pathway-and-mechanism rows; {len(run.rows)} apply to the genes "
               f"this run is actionable on ({skipped} skipped because their gene is not actionable in this run), and "
               f"{'the rows reconcile to their own total' if rec['reconciles'] else 'the rows do NOT reconcile'}. "
               "No dollar is shown here.")
    figs = (count("rows in the full ledger", len(everything.rows)), count("rows for genes this run is actionable on", len(run.rows)),
            count("rows skipped (gene not actionable in this run)", skipped), count("rows with a bookable value", rec["n_bookable_rows"]),
            count("rows blocked", len(blocked)),
            count("finding collisions between rows", len(run.monetised_finding_collisions())))
    return [entry("audit.frontier_ledger", fl.__name__, "Frontier ledger, gated to the genes this run is actionable on", summary, figs,
                  table(("Pathway", "Who benefits", "Mechanism", "Blocked"), rows, "Rows that apply to this run."),
                  scope=RUN_SCOPE)]


# ── A12 model_coverage ───────────────────────────────────────────────────────────────────────────────────────────────────

def _genes_of(x: Any) -> set[str]:
    if not isinstance(x, Mapping):
        return set()
    out = {str(g) for g in (x.get("genes") or ()) if g}
    if x.get("gene"):
        out.add(str(x["gene"]))
    return out


def _modeled_values(f: RunFacts) -> dict[str, float | None]:
    """gene -> the summed net benefit of the priced decisions that name it, or None where the gene is modeled but no value is
    booked (a conditional, held or excluded row). Read from the modeled total and the economics rows; never written."""
    mt = f.modeled_total or {}
    out: dict[str, float | None] = {}
    for key in ("conditional", "no_change_in_care", "excluded", "reproductive_information", "reproductive_unresolved"):
        for r in mt.get(key) or ():
            for g in _genes_of(r):
                out.setdefault(g, None)
    for r in _econ_rows(f):
        for g in _genes_of(r):
            out.setdefault(g, None)
    for r in mt.get("decisions") or ():
        nmb = r.get("nmb") if isinstance(r, Mapping) else None
        for g in _genes_of(r):
            if isinstance(nmb, int | float) and not isinstance(nmb, bool):
                out[g] = (out.get(g) or 0.0) + float(nmb)
            else:
                out.setdefault(g, None)
    return out


def _interpreted_genes(f: RunFacts) -> set[str]:
    genes = {str(r.get("gene")) for r in f.clinical_findings if isinstance(r, Mapping) and r.get("gene")}
    genes |= {str(r.get("gene")) for r in f.pgx_actionable if isinstance(r, Mapping) and r.get("gene")}
    return genes


def _has_findings(f: RunFacts) -> Applicability:
    if _interpreted_genes(f):
        return Applicability(True)
    return Applicability(False, "no pathogenic finding or actionable pharmacogenomic result in this run")


def _model_coverage(f: RunFacts, _b: Budget) -> list[AuditEntry]:
    from econ.audit import model_coverage as mc
    modeled = _modeled_values(f)
    states = Counter(mc.classify_finding(risk_elevated=True, has_economic_model=g in modeled,
                                         inputs_complete=modeled.get(g) is not None, modelled_value=modeled.get(g))
                     for g in sorted(_interpreted_genes(f)))
    n = sum(states.values())
    cov = mc.ModelCoverage(findings_interpreted=n,
                           pathways_fully_valued=int((f.economics_result or {}).get("n_fully_qualified") or 0),
                           pathways_unresolved=states[mc.PATHWAY_UNRESOLVED])
    cov.finding_states = dict(states)
    summary = (f"{pl(n, 'gene')} with a pathogenic or actionable result {'is' if n == 1 else 'are'} sorted into states kept apart "
               f"from value: "
               f"{states[mc.RISK_NOT_MODELLED]} not modeled, {states[mc.PATHWAY_UNRESOLVED]} unresolved, "
               f"{states[mc.MODELLED_LOW_VALUE]} modeled at low value and {states[mc.MODELLED_MATERIAL_VALUE]} at material "
               f"value. Model coverage is {cov.status.lower()}; a low modeled value is not a low-risk genome.")
    figs = (count("genes scored", n), *(count(words(s), states[s]) for s in mc.FINDING_STATES),
            count("pathways fully valued", cov.pathways_fully_valued))
    return [entry("audit.model_coverage", mc.__name__, "Low modeled value is not low risk", summary, figs, scope=RUN_SCOPE)]


# ── A14 no_value_reasons ─────────────────────────────────────────────────────────────────────────────────────────────────

def _stem(reason: Any) -> str:
    """The engine's own constant: the text before its first colon. What follows a colon can carry a measured value (the iron gate
    prints the transferrin saturation and the ferritin), so it is never kept."""
    return " ".join(str(reason).split(":")[0].split())


def _reasons(f: RunFacts) -> Counter[str]:
    from econ.audit import frontier_ledger as fl
    out: Counter[str] = Counter()
    for r in (f.modeled_total or {}).get("excluded") or ():
        if isinstance(r, Mapping) and r.get("reason"):
            out[_stem(r["reason"])] += 1
    for r in _econ_rows(f):
        if r.get("not_valued_reason"):
            out[_stem(r["not_valued_reason"])] += 1
    for r in fl.build_ledger(_ledger_genes(f)).rows:
        for why in (r.blocked_reason, r.attribution_blocked_reason):
            if why:
                out[_stem(why)] += 1
    return out


def _no_value(f: RunFacts, _b: Budget) -> list[AuditEntry]:
    from econ.audit import no_value_reasons as nv
    seen = _reasons(f)
    typed = {why: nv.classify(why) for why in seen}
    by_type: Counter[str] = Counter()
    for why, n in seen.items():
        by_type[words(typed[why]) if typed[why] else "unclassified"] += n
    loose = sorted((why, n) for why, n in seen.items() if not typed[why])
    summary = (f"{pl(sum(seen.values()), 'no-value reason')} in this run, {by_type['unclassified']} of them unclassified "
               "(listed rather than guessed into a type). Types are not severity ranks.")
    if not seen:
        summary = "No finding in this run carries a no-value reason."
    figs = (count("reasons seen", sum(seen.values())), count("distinct reasons", len(seen)),
            count("unclassified", by_type["unclassified"]),
            *by({k: v for k, v in by_type.items() if k != "unclassified"}, "reasons typed as"))
    return [entry("audit.no_value_reasons", nv.__name__, "Why there is no bookable value, as a type", summary, figs,
                  table(("Unclassified reason (the engine's wording up to any colon)", "Times"), loose,
                        "Reasons no rule types.") if loose else None, scope=RUN_SCOPE)]


# ── A15 numeric_coverage ─────────────────────────────────────────────────────────────────────────────────────────────────

def _numeric(_f: RunFacts, _b: Budget) -> list[AuditEntry]:
    from econ.audit import numeric_coverage as nc
    a = nc.audit()
    leaks = a["refusal_numeric_leakage"]
    rows = [("frame", words(k), n) for k, n in sorted(a["by_frame"].items())]
    rows += [("lane", words(k), n) for k, n in sorted(a["by_lane"].items())]
    summary = (f"Of {a['total']} pathway rows, {a['numeric_in_validated_frame']} carry a number in a validated frame and "
               f"{a['by_frame'].get('NONE', 0)} carry none; {few(a['headline_eligible'], 'is', 'are')} eligible for a headline, and "
               f"{'no refusal leaks' if not leaks else pl(len(leaks), 'refusal') + (' leaks' if len(leaks) == 1 else ' leak')} a number.")
    figs = (count("pathway rows", a["total"]), count("rows at a terminal endpoint", a["terminal"]),
            count("distinct pathways with a number", a["distinct_numeric_pathways"]),
            count("numbers in a validated frame", a["numeric_in_validated_frame"]),
            count("rows one gap from a number", a["one_gap_away"]),
            count("rows eligible for a headline", a["headline_eligible"]),
            count("refusals that leak a number", len(leaks)))
    return [entry("audit.numeric_coverage", nc.__name__, "Defensible numbers, by frame", summary, figs,
                  table(("Kind", "Value", "Rows"), rows, "Rows by numeric frame and by readiness lane."))]


# ── A18 portfolio_closure ────────────────────────────────────────────────────────────────────────────────────────────────

def _portfolio(_f: RunFacts, _b: Budget) -> list[AuditEntry]:
    from econ.audit import portfolio_closure as pc
    a = pc.audit()
    traced = [x for x in pc._architectural_blockers() if x not in pc.NON_D15_RELEASE_BLOCKERS]
    broken = sum(1 for v in a["portfolio_invariants"].values() if v)
    rows = [("terminal class", words(k), n) for k, n in sorted(a["by_terminal_class"].items())]
    rows += [("model family", words(k), n) for k, n in sorted(a["by_model_family"].items())]
    recorded = len(a["architectural_blockers"])
    # THE HAND-KEPT BLOCKERS ARE LISTED BY NAME (Q-08, 2026-12-02: they were counted and hidden): each blocker's own heading, the words before its
    # first colon, with the caution that the list is hand-kept and has not been re-checked against the current code. The traced ones are separate.
    hand = [x for x in a["architectural_blockers"] if x in pc.NON_D15_RELEASE_BLOCKERS]
    rows += [("hand-kept release blocker (not re-checked)", str(x).split(":", 1)[0].strip().capitalize(), 1) for x in hand]
    summary = (f"{a['terminal']} of {a['total']} pathway rows reach a defensible terminal endpoint, {a['unresolved']} remain "
               f"unresolved, and {broken} portfolio invariants are broken. Release ready: {yn(a['release_ready'])}; the module "
               f"records {pl(recorded, 'release blocker')}, listed by name in the table below. The hand-kept ones have not been "
               "re-checked against the current code. These rows are the model registry's pathways, not this genome's findings: the ledger's "
               "counts of unresolved and refused results are about this genome's results, so the two do not contradict each other (Q-07).")
    figs = (count("pathway rows", a["total"]), count("rows at a terminal endpoint", a["terminal"]),
            count("unresolved rows", a["unresolved"]),
            count("rows with defects", len(a["rows_with_defects"])), count("portfolio invariants broken", broken),
            count("rows on the lifetime engine", a["lifetime_engine_applicable"]),
            count("release blockers recorded by hand", recorded - len(traced)),
            count("production-reachability checks failed (traced from the source)", len(traced)))
    return [entry("audit.portfolio_closure", pc.__name__, "Do all pathways reach a defensible endpoint", summary, figs,
                  table(("Group", "Name", "Rows"), rows, "Rows by terminal class and by model family."))]


# ── A28 value_transition ─────────────────────────────────────────────────────────────────────────────────────────────────

def _lab_gated(f: RunFacts) -> tuple[list[Mapping[str, Any]], list[Mapping[str, Any]]]:
    """(decisions the measured labs zero, decisions the measured labs leave priced as genome x lab), read from the modeled total:
    the iron gate's exclusion, an exclusion coded `EXCL_DECIDED_BY_LAB`, the statin gate's exclusion when a lab or a diagnosis
    from labs decides it, and every decision priced `PRICED_GENOME_X_LAB`."""
    from econ.totals.modeled_total import EXCL_CAD_DECIDED, EXCL_LABS_DECIDE
    mt = f.modeled_total or {}

    def zeroed_by_labs(r: Mapping[str, Any]) -> bool:
        why = str(r.get("reason") or "")
        return (r.get("code") == "EXCL_DECIDED_BY_LAB" or EXCL_LABS_DECIDE in why
                or (EXCL_CAD_DECIDED in why and ("LDL" in why or "diabetes" in why)))

    zeroed = [r for r in mt.get("excluded") or () if isinstance(r, Mapping) and zeroed_by_labs(r)]
    kept = [r for r in mt.get("decisions") or () if isinstance(r, Mapping) and r.get("method") == "PRICED_GENOME_X_LAB"]
    return zeroed, kept


def _lab_applies(f: RunFacts) -> Applicability:
    zeroed, kept = _lab_gated(f)
    return Applicability(True) if zeroed or kept else Applicability(False, "no lab-gated decision in this run")


def _value_transition(f: RunFacts, budget: Budget) -> list[AuditEntry]:
    """Bounded: it reads the modeled total's lab-gated decisions and classifies one transition per decision; it does not re-run
    the engine. The genome-only value is the one the modeled total records beside the exclusion (the iron gate records it); a
    decision with none recorded is counted as not classified, never given an invented input."""
    from econ.audit import value_transition as vt
    zeroed, kept = _lab_gated(f)
    mt = f.modeled_total or {}
    genome_only = {str(c.get("label")): float(c["value_if_context"]) for c in mt.get("conditional") or ()
                   if isinstance(c, Mapping) and isinstance(c.get("value_if_context"), int | float)}
    fell = "the labs already decide the care, so the genome-only value falls to zero"
    stood = "the value stands, labeled genome by lab: the genome triggers the monitoring"
    out, unclassified = [], 0
    for r in zeroed:
        before = genome_only.get(str(r.get("label")))
        if before is None:
            unclassified += 1
            continue
        out.append(vt.classify_value_transition(state_before="labs not measured", state_after="labs measured",
                                                value_before=before, value_after=0.0, triggering_modalities=("labs",),
                                                reason=fell))
    for r in kept:
        nmb = float(r.get("nmb") or 0.0)
        out.append(vt.classify_value_transition(state_before="labs not measured", state_after="labs measured",
                                                value_before=nmb, value_after=nmb, triggering_modalities=("labs",),
                                                reason=stood))
    m = vt.monotonicity_audit(out)
    # the table states the rule for both outcomes, never which one this run met: the counts above say how many of each
    rows = (("measured values already decide the care", "decreased", "yes", fell),
            ("measured values leave the decision open", "pathway resolved", "no", stood))
    gated = len(out) + unclassified
    summary = (f"{pl(gated, 'decision')} in this run {'is' if gated == 1 else 'are'} gated by measured bloodwork, and more "
               f"data does not only add: {m['n_decreases']} fell and {m['n_neutral']} kept the value after the state moved"
               + (f"; {unclassified} could not be classified because no genome-only value is recorded" if unclassified else "")
               + ". No dollar is shown; the audit reads the modeled total and does not re-run the engine.")
    figs = (count("lab-gated decisions", gated), count("values that fell", m["n_decreases"]),
            count("values that rose", m["n_increases"]), count("values unchanged, state moved", m["n_neutral"]),
            count("not classified (no genome-only value recorded)", unclassified))
    return [entry("audit.value_transition", vt.__name__, "More data must be able to make the number smaller", summary, figs,
                  table(("Lab result", "Transition", "Reduces the number", "Why"), rows, "The rule, for both outcomes."),
                  scope=RUN_SCOPE)]


ADAPTERS = (
    adapter("audit.coverage_ledger", "econ.audit.coverage_ledger", "What economic coverage means", _coverage_ledger,
            applies=_has_economics),
    adapter("audit.finding_disposition", "econ.audit.finding_disposition", "Finding disposition", _disposition,
            applies=_any_economics_rows),
    adapter("audit.frontier_ledger", "econ.audit.frontier_ledger", "Frontier ledger", _frontier, applies=models),
    adapter("audit.model_coverage", "econ.audit.model_coverage", "Model coverage", _model_coverage, applies=_has_findings),
    adapter("audit.no_value_reasons", "econ.audit.no_value_reasons", "No-value reasons", _no_value, applies=models),
    adapter("audit.numeric_coverage", "econ.audit.numeric_coverage", "Numeric coverage", _numeric, applies=models),
    adapter("audit.portfolio_closure", "econ.audit.portfolio_closure", "Portfolio closure", _portfolio, applies=models,
            heavy=True),
    adapter("audit.value_transition", "econ.audit.value_transition", "Value transition", _value_transition,
            applies=_lab_applies, heavy=True),
)

#: every econ module this family calls (`tests/structure/test_econ_reach_coverage.py` reads it)
MODULES = tuple(m for a in ADAPTERS for m in a.modules)
