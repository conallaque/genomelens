# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""ONE VERDICT PER FINDING, ON EVERY SURFACE (2026-09-27 audit).

The per-finding table and its curated figures are written by
`econ.health_economics` BEFORE the modeled total exists, so they could not
say what actually ran: a G6PD row printed $20,000 beside the modeled total's
"no economic anchor"; warfarin rows were priced in samples the modeled total
calls technically unresolved; 61 rows said "priced in the modeled total by
..." naming a decision this genome never priced.

`reconcile(economics_result, modeled_total)` runs after the modeled total and
before the per-finding economics, the canonical ledger and the reports. For
every curated row whose gene the modeled total decides, it replaces the
curated figure with the modeled total's own verdict, written into the row's
`not_valued_reason`, which every downstream surface already honors (the
personal economics refuse it, the ledger withholds it, the table prints the
reason). A claim that another row values the finding is kept only if a
priced or zeroed row of THIS genome's modeled total exists; otherwise the
row states the real reason. Rows for genes the modeled total does not decide
are left as they are.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.per_finding_reconcile` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.per_finding_reconcile"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "per_finding_reconcile", _sys.modules[__name__])

from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from econ.contracts import EconomicsResult

MARK = "One verdict per finding: "


def _genes(s) -> set[str]:
    return {g.strip().upper() for g in str(s or "").replace(",", "/").split("/")
            if g.strip()}


def _row_genes(row: dict) -> set[str]:
    """The row's genes, plus a gene named only in its label when that gene
    has a guideline no-change ("Stress Resilience (BDNF)" beside "BDNF
    Val66Met": one gene, one verdict; the modeled total's own rule)."""
    from econ.totals.modeled_total import NO_CHANGE_IN_CARE, _LABEL_GENE
    lab = str(row.get("finding") or row.get("label") or "")
    return _genes(row.get("gene")) | {m for m in _LABEL_GENE.findall(lab)
                                      if m in NO_CHANGE_IN_CARE}


def verdicts(mt: dict) -> tuple[dict, dict, dict, set]:
    """(decisions by gene, exclusions by label, conditionals by gene,
    no-change genes) from one modeled total."""
    by_gene: dict[str, list[dict]] = {}
    for d in mt.get("decisions") or ():
        for g in d.get("genes") or ():
            by_gene.setdefault(str(g).upper(), []).append(d)
    cond: dict[str, list[dict]] = {}
    for c in mt.get("conditional") or ():
        for g in c.get("genes") or ():
            cond.setdefault(str(g).upper(), []).append(c)
        if c.get("decision") == "cyp2c19_p2y12_deescalation":
            cond.setdefault("CYP2C19", []).append(c)
    excl = {str(e.get("label") or ""): e for e in mt.get("excluded") or ()}
    # an unquantified or unresolved verdict also reaches the gene's other
    # rows (the curated G6PD row is labeled differently from the carrier
    # row the modeled total routed)
    for e in mt.get("excluded") or ():
        if str(e.get("method") or "") in ("NOT_ASSESSABLE",
                                          "ACTIONABLE_FINDING_NO_ECONOMIC_ANCHOR",
                                          "EVIDENCE_INSUFFICIENT"):
            for g in e.get("genes") or ():
                excl.setdefault("gene:" + str(g).upper(), e)
    nochange = {str(z.get("gene") or "").upper() for z in mt.get("no_change_in_care") or ()}
    return by_gene, excl, cond, nochange


def _decision_text(ds: list[dict]) -> str:
    """The decisions by name and state; their figures stay on their own
    anchored rows (a figure in prose would be an unanchored second copy)."""
    seen, parts = set(), []
    for d in ds:
        lab = str(d.get("label") or "")
        if lab in seen:
            continue
        seen.add(lab)
        extra = (", its expected value not calculated because the chance it "
                 "arises is not sourced" if d.get("today_missing") else "")
        from econ.totals.modeled_total import _PLAIN_STATUS         # the display vocabulary, never the raw status constant
        parts.append(f"'{lab}' ({_PLAIN_STATUS.get(d.get('status'), str(d.get('status') or '').lower())}{extra})")
    return "; ".join(parts)


#: the drug a conditional value concerns, where it is one drug's
_COND_DRUG = {"cyp2c19_p2y12_deescalation": "clopidogrel"}

#: THE VERDICT IN PLAIN WORDS (2026-09-27): the reports printed the state
#: names ("zero decision delta", "actionable finding no economic anchor")
PLAIN_VERDICT = {
    "NOT_ASSESSABLE": "not assessable from this input",
    "ACTIONABLE_FINDING_NO_ECONOMIC_ANCHOR": "actionable, with no economic estimate yet",
    "EVIDENCE_INSUFFICIENT": "no value: the evidence does not support one",
    "ZERO_DECISION_DELTA": "valued at zero",
    "MODIFIER_ONLY": "no value of its own: it modifies another finding",
    "PRICED_CONTEXT_CONDITIONAL": "valued only in a stated clinical context",
}


def _prices(entry: dict, keys: set) -> bool:
    """Whether an exclusion states a verdict on one of the decisions that price a finding; one that names no decision (an older
    entry) is taken as stating the gene's."""
    named = set(entry.get("decisions") or ())
    return not named or not keys or bool(named & keys)


def _other_decisions(keys: set, ds: list, mt: dict) -> str:
    """The finding's other decisions, those its drug names that no row of the modeled total carries, each under its own label and
    verdict (the no-change table, or the exclusion that names it): the verdict of a decision the finding stands for is never
    dropped, and never written onto a decision it does not stand for. "" when there are none."""
    from econ.totals.modeled_total import DECISIONS
    carried = {str(d.get("decision_base") or d.get("decision") or "") for d in ds}
    parts: list[str] = []
    for k in sorted(set(keys) - carried):
        label = DECISIONS[k].label if k in DECISIONS else k
        if any(z.get("decision") == k for z in mt.get("no_change_in_care") or ()):
            parts.append(f"'{label}' (valued at zero: no change in care under its guideline)")
            continue
        x = next((x for x in mt.get("excluded") or ()
                  if k in (x.get("decisions") or ()) and str(x.get("method") or "") in PLAIN_VERDICT), None)
        if x is not None:
            parts.append(f"'{label}' ({PLAIN_VERDICT[str(x.get('method'))]})")
    return ("; its other decision(s) are stated separately and are not valued here: " + "; ".join(parts)) if parts else ""


def verdict_for(row: dict, mt: dict, tables=None) -> str | None:
    """The modeled total's verdict on one curated row, or None when the
    modeled total does not decide its gene."""
    by_gene, excl, cond, nochange = tables or verdicts(mt)
    label = str(row.get("finding") or row.get("label") or "")
    genes = _row_genes(row)
    import re
    drug = (str(row.get("drug") or "").strip().lower() or next(
        iter(re.findall(r"\(([a-z][a-z -]+)\)\s*$", label.lower())), ""))
    # THE DECISIONS THAT PRICE THIS FINDING, keyed (gene, drug, decision) (external review, 2026-11-24): a gene's exclusion
    # states a verdict on this finding only when it is about a decision of the finding's own drug
    from econ.totals.modeled_total import decisions_of
    keys = set(decisions_of(drug, genes))
    e = excl.get(label) or next((excl["gene:" + g] for g in sorted(genes)
                                 if "gene:" + g in excl and not by_gene.get(g)
                                 and _prices(excl["gene:" + g], keys)), None)
    if e is not None and str(e.get("method") or "") in (
            "NOT_ASSESSABLE", "ACTIONABLE_FINDING_NO_ECONOMIC_ANCHOR",
            "EVIDENCE_INSUFFICIENT", "ZERO_DECISION_DELTA", "MODIFIER_ONLY",
            "PRICED_CONTEXT_CONDITIONAL"):
        m = str(e.get("method"))
        why = str(e.get("reason") or "")
        plain = PLAIN_VERDICT[m]
        # the reason already opens with the verdict ("Valued at zero: ...")
        tail = (why[:1].lower() + why[1:] if why.lower().startswith(plain.lower())
                else plain + (": " + why if why else ""))
        return MARK + "no earlier figure; the decision models' verdict: " + tail
    ds = [d for g in genes for d in by_gene.get(g, ())]
    if drug and ds and keys:
        ds = [d for d in ds if str(d.get("decision_base") or d.get("decision") or "") in keys]
    if ds:
        return (MARK + "valued once, by the decision model(s) of this report: "
                + _decision_text(ds) + "; the value is on that row. No second "
                "figure is published" + _other_decisions(keys, ds, mt))
    if genes & nochange:
        return (MARK + "valued at zero: the genotype does not change care "
                "(guideline, in the no-change table)")
    cs = [c for g in genes for c in cond.get(g, ())]
    if drug:
        # a drug row is never matched to another drug's context value
        # (review 2026-09-28: amitriptyline was given clopidogrel's)
        cs = [c for c in cs if _COND_DRUG.get(str(c.get("decision")), drug) == drug]
    if cs:
        return (MARK + "valued only in a stated clinical context: "
                + "; ".join(f"'{c.get('label')}' if {c.get('context')}" for c in cs)
                + " (its value is on its own row). In no total")
    if e is not None and (str(e.get("reason") or "").startswith("value belongs to another beneficiary")
                          or str(e.get("method") or "").startswith("REPRODUCTIVE")):
        return (MARK + "reproductive decision information (partner testing), kept "
                "in the reproductive ledger; not a value to this person")
    if e is not None and str(e.get("reason") or "").startswith("valued at no change in care"):
        z = next((z for z in mt.get("no_change_in_care") or ()
                  if any(w in label.lower() for w in str(z.get("gene") or "")
                         .lower().split(" (")[0].split())), None)
        return (MARK + "valued at zero: care does not change under a guideline"
                + (f" ({z.get('reason')})" if z else " (the no-change table gives the reason)"))
    if e is not None:
        # a claim with no row to honor it: the real state, stated
        return (MARK + "not valued in this report: no decision model for this "
                "finding ran for this genome (" + str(e.get("reason") or "") + ")")
    return None


#: the verdict's method state, read from its own words (one table)
_V = "no earlier figure; the decision models' verdict: "
_STATE_OF = tuple((_V + p.lower(), st) for st, p in (
    ("NOT_ASSESSABLE", "not assessable from this input"),
    ("ACTIONABLE_FINDING_NO_ECONOMIC_ANCHOR", "actionable, with no economic estimate"),
    ("EVIDENCE_INSUFFICIENT", "no value: the evidence does not support one"),
    ("ZERO_DECISION_DELTA", "valued at zero"),
    ("MODIFIER_ONLY", "no value of its own"),
    ("PRICED_CONTEXT_CONDITIONAL", "valued only in a stated clinical context"))) + (
             ("valued once", "COUNTED_ELSEWHERE"),
             ("valued at zero", "ZERO_DECISION_DELTA"),
             ("valued only in a stated clinical context", "PRICED_CONTEXT_CONDITIONAL"),
             ("reproductive decision information", "REPRODUCTIVE_INFORMATION_VALUE"),
             ("not valued in this report", "EVIDENCE_INSUFFICIENT"))


def state_of(verdict: str) -> str:
    v = str(verdict or "")[len(MARK):] if str(verdict or "").startswith(MARK) else str(verdict or "")
    return next((s for k, s in _STATE_OF if v.lower().startswith(k)), "EVIDENCE_INSUFFICIENT")


def reconcile(economics_result: EconomicsResult | None, mt: dict | None) -> dict:
    """Rewrite curated rows in place from the modeled total; returns counts."""
    er, mt = economics_result or {}, mt or {}
    if not mt.get("available", True) or not er:
        return {"reconciled": 0}
    from econ.totals.modeled_total import resolve_gene_route
    tables = verdicts(mt)
    n, rows = 0, er.get("findings_with_economics") or []
    for f in rows:
        g = _row_genes(f)
        decided = any(x in tables[0] or x in tables[3] or x in tables[2]
                      or "gene:" + x in tables[1] for x in g) \
            or str(f.get("finding") or "") in tables[1] \
            or any(resolve_gene_route(x, f.get("drug")) for x in g)
        if not decided:
            continue
        v = verdict_for(f, mt, tables)
        if v is None:
            # A SOURCED GUIDELINE ZERO STAYS ONE (2026-09-27): CHRNA5 and
            # CRHR1 have a static no-change route (USPSTF; ISPG 2019) and no
            # row in this genome's modeled total; their reason is that route's
            rt = next((r for r in (resolve_gene_route(x, f.get("drug")) for x in sorted(g))
                       if r and r[0] == "ZERO_DECISION_DELTA"), None)
            if rt:
                v = MARK + rt[1][:1].lower() + rt[1][1:]
        if v is None:
            v = (MARK + "not valued in this report: the modeled total decides "
                 "this gene, and no decision model for this finding ran for "
                 "this genome")
        f["not_valued_reason"] = v
        f["per_finding_verdict"] = v
        f["per_finding_state"] = state_of(v)
        n += 1
    er["per_finding_reconciled"] = n
    # the count the report prints as "still valued from the curated tables"
    # counts only rows that still carry a curated figure (review 2026-09-28:
    # "2 are still valued" sat above a table where every row was not valued)
    if "n_curated_valued" in er:
        er["n_curated_valued"] = sum(
            1 for f in rows if f.get("registry_basis") == "curated"
            and not str(f.get("per_finding_verdict") or "").startswith(MARK))
    return {"reconciled": n}
