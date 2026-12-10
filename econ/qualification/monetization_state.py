# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Why a number exists, or does not: one method state per economic row.

The evidence TIER (VERIFIED / DERIVED / MODELED / ...) says how well a value
is sourced and decides which total it may enter. The METHOD STATE here says
what kind of economic object the row is, so "not priced" stops being one
undifferentiated bucket: a genotype that changes no decision, a trial that
measured no effect, a model that needs a clinical context the person has not
reached, and a finding nobody has built a chain for are four different
statements, and only the last is a gap.

The two are separate fields on purpose. Totals filter on the tier and never
on the state, so adding a state cannot reopen a gate the tier closed.

Every state is read from structured fields or from the exact reason strings
the producers emit; `classify_*` return UNCLASSIFIED rather than guessing,
and `tests/unit/test_monetization_pathways_2026_09_26.py` fails on any
UNCLASSIFIED row of a modeled total.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.monetization_state` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.monetization_state"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "monetization_state", _sys.modules[__name__])

import enum
import re


class State(str, enum.Enum):
    # priced: the row carries a value (in the evidence or research total)
    DIRECT_CEA = "PRICED_DIRECT_CEA"
    RECONSTRUCTED = "PRICED_RECONSTRUCTED"
    NATURAL_HISTORY = "PRICED_NATURAL_HISTORY"
    OPTION_VALUE = "PRICED_OPTION_VALUE"
    GENOME_X_LAB = "PRICED_GENOME_X_LAB"
    MODIFIER_CONTRIBUTION = "PRICED_MODIFIER_CONTRIBUTION"
    # valued, but outside the personal total
    CONTEXT_CONDITIONAL = "PRICED_CONTEXT_CONDITIONAL"
    REPRODUCTIVE_INFORMATION = "REPRODUCTIVE_INFORMATION_VALUE"
    FAMILY_CASCADE = "FAMILY_CASCADE_VALUE"
    ESTIMATED_OUTSIDE_TOTAL = "ESTIMATED_OUTSIDE_TOTAL"      # E-894: no counted value, but a labeled estimate is shown beside the row
    # legitimately zero
    ZERO_DECISION_DELTA = "ZERO_DECISION_DELTA"
    DEMONSTRATED_NULL = "DEMONSTRATED_NULL"
    # not priced
    EVIDENCE_INSUFFICIENT = "EVIDENCE_INSUFFICIENT"
    ACTIONABLE_NO_ANCHOR = "ACTIONABLE_FINDING_NO_ECONOMIC_ANCHOR"
    HYPOTHETICAL_NO_MODEL = "HYPOTHETICAL_NO_MODEL"
    MODIFIER_ONLY = "MODIFIER_ONLY"
    NOT_ASSESSABLE = "NOT_ASSESSABLE"
    REPRODUCTIVE_COST_ONLY = "REPRODUCTIVE_COST_ONLY"
    # bookkeeping: the finding's value (if any) is carried by another row
    COUNTED_ELSEWHERE = "COUNTED_ELSEWHERE"
    UNCLASSIFIED = "UNCLASSIFIED"


PRICED = frozenset({State.DIRECT_CEA, State.RECONSTRUCTED, State.NATURAL_HISTORY,
                    State.OPTION_VALUE, State.GENOME_X_LAB,
                    State.MODIFIER_CONTRIBUTION})
VALUED_OUTSIDE_TOTAL = frozenset({State.CONTEXT_CONDITIONAL,
                                  State.REPRODUCTIVE_INFORMATION,
                                  State.FAMILY_CASCADE, State.ESTIMATED_OUTSIDE_TOTAL})
LEGITIMATE_ZERO = frozenset({State.ZERO_DECISION_DELTA, State.DEMONSTRATED_NULL})
UNPRICED = frozenset({State.EVIDENCE_INSUFFICIENT, State.ACTIONABLE_NO_ANCHOR,
                      State.HYPOTHETICAL_NO_MODEL,
                      State.MODIFIER_ONLY, State.NOT_ASSESSABLE,
                      State.REPRODUCTIVE_COST_ONLY})

PLAIN = {
    State.DIRECT_CEA: "priced from a published cost-effectiveness analysis",
    State.RECONSTRUCTED: "priced by combining separately sourced effect, cost "
                         "and QALY inputs",
    State.NATURAL_HISTORY: "priced from an age-specific disease model",
    State.OPTION_VALUE: "priced as the expected value of having the result "
                        "before a future decision",
    State.GENOME_X_LAB: "priced only for the change the genome makes given the "
                        "labs already measured",
    State.MODIFIER_CONTRIBUTION: "changes the value of another pathway rather "
                                 "than carrying its own",
    State.CONTEXT_CONDITIONAL: "a value exists once a clinical condition is met; "
                               "shown, never summed",
    State.REPRODUCTIVE_INFORMATION: "reproductive decision information; outside "
                                    "the personal total",
    State.FAMILY_CASCADE: "value to relatives through targeted testing; outside "
                          "the personal total",
    State.ESTIMATED_OUTSIDE_TOTAL: "estimated: a labeled value calculated from published figures is shown beside the "
                                   "row; in no total",
    State.ZERO_DECISION_DELTA: "Valued at zero: the genotype does not change care",
    State.DEMONSTRATED_NULL: "valued at zero: a trial measured the effect and found none",
    State.EVIDENCE_INSUFFICIENT: "not priced: no sourced chain from the finding "
                                 "to an outcome",
    State.ACTIONABLE_NO_ANCHOR: "not priced yet: an actionable finding with no "
                                "economic model; in the discovery queue",
    State.HYPOTHETICAL_NO_MODEL: "not priced: an illustrative panel row with no "
                                 "evidence-backed rule",
    State.MODIFIER_ONLY: "not priced: modifies another finding",
    State.NOT_ASSESSABLE: "not priced: the call or its identity is not "
                          "established",
    State.REPRODUCTIVE_COST_ONLY: "reproductive: cost of testing shown, no "
                                  "benefit figure",
    State.COUNTED_ELSEWHERE: "valued (or zeroed) by another row of this report",
    State.UNCLASSIFIED: "unclassified",
}

# ── modeled-total rows ──────────────────────────────────────────────────────

#: Decision keys and the method their value comes from. Keys ending in
#: "_after_10y" inherit their base; lifetime starts are option value unless a
#: start is stated at intake.
DECISION_METHOD: dict[str, State] = {
    "antidepressant_selection": State.DIRECT_CEA,
    "antidepressant_long_horizon": State.DIRECT_CEA,
    "clopidogrel": State.RECONSTRUCTED,
    "clopidogrel_stroke": State.RECONSTRUCTED,
    "warfarin": State.DIRECT_CEA,
    "allopurinol": State.DIRECT_CEA,
    "abacavir": State.DIRECT_CEA,
    "irinotecan": State.RECONSTRUCTED,
    "isoniazid": State.RECONSTRUCTED,
    "dpyd": State.DIRECT_CEA,
    "dpyd_breast": State.DIRECT_CEA,
    "carbamazepine_b1502": State.DIRECT_CEA,
    "ryr1_anesthesia": State.RECONSTRUCTED,
    # TOPIC's trial-based CEA over its carrier share (2026-09-27)
    "thiopurine": State.RECONSTRUCTED,
}

#: Decisions whose value arrives at a future drug start or procedure.
OPTION_DECISIONS = frozenset({
    "clopidogrel", "clopidogrel_stroke", "warfarin", "allopurinol", "abacavir",
    "irinotecan", "isoniazid", "dpyd", "dpyd_breast", "carbamazepine_b1502",
    "ryr1_anesthesia", "antidepressant_selection", "antidepressant_long_horizon",
    "thiopurine"})


def _base(key: str) -> str:
    return key[:-len("_after_10y")] if key.endswith("_after_10y") else key


def classify_decision(row: dict) -> State:
    """A row of modeled_total["decisions"]."""
    if row.get("method"):
        try:
            return State(row["method"])
        except ValueError:
            return State.UNCLASSIFIED
    key = _base(str(row.get("decision_base") or row.get("decision") or ""))
    basis = str(row.get("basis") or "")
    status = str(row.get("status") or "")
    if basis == "measured null" or status == "MEASURED NULL" or key.startswith("wellness_"):
        return State.DEMONSTRATED_NULL
    if key.startswith(("carrier_hh", "carrier_palb2", "carrier_xl_")):
        return State.NATURAL_HISTORY
    if key.startswith("carrier_") or key.startswith("bennette_"):
        return State.DIRECT_CEA
    if key.startswith("prs_"):
        return State.DIRECT_CEA
    if key in OPTION_DECISIONS and row.get("intake") != "planned":
        return State.OPTION_VALUE
    if key in DECISION_METHOD:
        return DECISION_METHOD[key]
    return State.UNCLASSIFIED


#: Exclusion reasons emitted by `econ.modeled_total`, matched on their start.
EXCLUSION_STATE: tuple[tuple[str, State], ...] = (
    ("brca1/2 in a man", State.ACTIONABLE_NO_ANCHOR),
    ("cyp2d6 copy number not assessed", State.NOT_ASSESSABLE),
    ("ugt1a1 phenotype not resolved by this input", State.NOT_ASSESSABLE),   # EXCL_UGT1A1_TAG_ONLY (E-274, D1)
    ("warfarin dosing needs both cyp2c9 and vkorc1", State.NOT_ASSESSABLE),
    ("duplicate of a finding already counted", State.COUNTED_ELSEWHERE),
    ("priced by the clinical decision it changes", State.COUNTED_ELSEWHERE),
    ("valued at no change in care", State.COUNTED_ELSEWHERE),
    ("same clinical decision as a row already counted", State.COUNTED_ELSEWHERE),
    ("hypothetical-panel duplicate", State.COUNTED_ELSEWHERE),
    ("valued once the decision arises, on the", State.COUNTED_ELSEWHERE),
    ("value belongs to another beneficiary", State.REPRODUCTIVE_COST_ONLY),
    ("modifies another finding rather than carrying its own", State.MODIFIER_ONLY),
    ("modifier contribution incorporated into", State.MODIFIER_CONTRIBUTION),
    ("actionable finding with no economic anchor", State.ACTIONABLE_NO_ANCHOR),
    ("evidence insufficient after a search", State.EVIDENCE_INSUFFICIENT),
    ("no disease model of its own yet", State.HYPOTHETICAL_NO_MODEL),       # D-A-114: a missing model, not insufficient evidence
    ("priced by its own natural-history pathway", State.COUNTED_ELSEWHERE),
    ("priced per carrier identified", State.COUNTED_ELSEWHERE),      # a confirmed Lynch carrier (econ/pool_inputs NATURAL_HISTORY_OWNED)
    ("no breast screening change is recommended for a male", State.ZERO_DECISION_DELTA),
    ("the measured labs already lead to the same care", State.ZERO_DECISION_DELTA),
    ("conventional risk already decides the statin question",
     State.ZERO_DECISION_DELTA),
    ("no published evidence of a decision-relevant", State.EVIDENCE_INSUFFICIENT),
    ("valued only in a stated clinical context", State.CONTEXT_CONDITIONAL),
    ("the published value is for women and this input does not resolve sex",
     State.CONTEXT_CONDITIONAL),
    ("no published value at this age or sex", State.EVIDENCE_INSUFFICIENT),
    ("a female breast/ovarian risk; no published value for men",
     State.ZERO_DECISION_DELTA),
    ("predicted", State.NOT_ASSESSABLE),
    ("low allele fraction", State.NOT_ASSESSABLE),
    ("refused", State.NOT_ASSESSABLE),
)


def classify_exclusion(entry: dict) -> State:
    if entry.get("method"):
        try:
            return State(entry["method"])
        except ValueError:
            return State.UNCLASSIFIED
    why = str(entry.get("reason") or "").strip().lower()
    for prefix, st in EXCLUSION_STATE:
        if why.startswith(prefix.lower()):
            return st
    return State.UNCLASSIFIED


# ── legacy per-finding rows ("Reported without a dollar figure") ────────────

LEGACY_STATE: tuple[tuple[str, State], ...] = (
    ("no second, curated dollar figure", State.COUNTED_ELSEWHERE),
    # audit 2026-09-27: two producer reasons no rule read ("unclassified"
    # on 88 per-finding rows): a composite of variants each valued on its own
    # row, and a wellness trait whose producer emits no valuation
    ("reported as a signal, not monetized: the composite aggregates",
     State.HYPOTHETICAL_NO_MODEL),
    ("no economic pathway owns this finding", State.HYPOTHETICAL_NO_MODEL),
    ("no change in care (guideline)", State.ZERO_DECISION_DELTA),
    ("Valued at zero: the genotype does not change care", State.ZERO_DECISION_DELTA),
    ("a guideline recommends against intervening", State.ZERO_DECISION_DELTA),
    ("the effect size at this genotype does not reach the threshold",
     State.ZERO_DECISION_DELTA),
    ("a demonstrated evidence defect", State.DEMONSTRATED_NULL),
    ("superseded by the gene-level compound state", State.COUNTED_ELSEWHERE),
    ("pathway is owned by the", State.COUNTED_ELSEWHERE),
    ("priced in the modeled total", State.COUNTED_ELSEWHERE),
    ("modifier contribution incorporated into", State.MODIFIER_CONTRIBUTION),
    ("susceptibility allele", State.EVIDENCE_INSUFFICIENT),
    ("the cited source does not estimate the quantity being spent",
     State.EVIDENCE_INSUFFICIENT),
    ("not priced for this person: the source quotes a lifetime risk",
     State.EVIDENCE_INSUFFICIENT),
    ("management changes only under a specific trigger", State.EVIDENCE_INSUFFICIENT),
    ("identity is identity_", State.NOT_ASSESSABLE),
    ("low allele fraction", State.NOT_ASSESSABLE),
    ("clinical state uncertain", State.NOT_ASSESSABLE),
    ("recessive carrier", State.REPRODUCTIVE_COST_ONLY),
    ("reproductive outcomes are deliberately not monetized",
     State.REPRODUCTIVE_COST_ONLY),
    ("reproductive decision information", State.REPRODUCTIVE_INFORMATION),
    ("reproductive decision information: what partner testing would resolve",
     State.REPRODUCTIVE_INFORMATION),
    ("hypothetical source panel", State.HYPOTHETICAL_NO_MODEL),
    ("a value exists once", State.CONTEXT_CONDITIONAL),
    ("the source record reached the valuation step without",
     State.EVIDENCE_INSUFFICIENT),
    ("priced by its own natural-history pathway", State.COUNTED_ELSEWHERE),
    ("priced per carrier identified", State.COUNTED_ELSEWHERE),
    ("not priced for this person: the guideline protocol does not run",
     State.ZERO_DECISION_DELTA),
    ("not priced for this person: a female breast/ovarian risk and no sex",
     State.NOT_ASSESSABLE),
    ("not priced for this person: the risk is quoted to an age and no age",
     State.NOT_ASSESSABLE),
    ("not priced for this person: past the age the penetrance is quoted",
     State.ZERO_DECISION_DELTA),
    ("not priced for this person: a female breast/ovarian risk; no published "
     "value for men", State.ZERO_DECISION_DELTA),
    ("reported without a dollar figure. the one polygenic score",
     State.EVIDENCE_INSUFFICIENT),
    # producer refusals installed 2026-10-21 (flat per-carrier constants)
    ("reported without a dollar figure. the curated per-carrier figure",
     State.ACTIONABLE_NO_ANCHOR),
    ("reported without a dollar figure. a phewas-style score",
     State.EVIDENCE_INSUFFICIENT),
)

_MODIFIER_MARKERS = ("modifier_allele", "a modifying allele")


def classify_legacy(row: dict) -> State:
    if row.get("state"):
        try:
            return State(row["state"])
        except ValueError:
            return State.UNCLASSIFIED
    why = str(row.get("reason") or "").strip().lower()
    text = (str(row.get("finding") or "") + " " + str(row.get("decision") or "")).lower()
    for prefix, st in LEGACY_STATE:
        if why.startswith(prefix.lower()):
            if st is State.COUNTED_ELSEWHERE and any(m in text for m in _MODIFIER_MARKERS):
                return State.MODIFIER_ONLY
            return st
    return State.UNCLASSIFIED


# ── the inventory ───────────────────────────────────────────────────────────

def _declared_state(value, default: State) -> State:
    """A row's declared method state: the default when none is declared, UNCLASSIFIED when the declaration names no
    state, the rule `classify_decision` applies to a declared method."""
    if not value:
        return default
    try:
        return State(value)
    except ValueError:
        return State.UNCLASSIFIED


def _names_symbol(text: str, symbol: str) -> bool:
    """Whether `text` names `symbol` as a whole symbol rather than as letters inside a longer word: "cftr f508del"
    does not name "f5", nor "no treatment changes" "atm". Both are lowercase."""
    return re.search(r"(?<![a-z0-9])" + re.escape(symbol) + r"(?![a-z0-9])", text) is not None


def has_estimate(row: dict, mt: dict) -> bool:
    """Whether a labeled row estimate (`econ.totals.row_estimates`) belongs to this row, by the row's own text (E-894): such a row is estimated, not unpriced."""
    estimates = mt.get("row_estimates")
    if not estimates:
        return False
    from econ.totals.row_estimates import shown_for
    return any(v.get("estimate") for v in shown_for({"finding": row.get("finding") or row.get("label") or "", "label": row.get("label") or "",
                                                     "gene": row.get("gene") or ""}, estimates))


def inventory(modeled_total: dict, legacy_rows=()) -> dict:
    """Every economic row of one run, with its state, and counts."""
    mt = modeled_total or {}
    rows = []
    for c in mt.get("conditions") or ():
        rows.append(("condition", c.get("condition"), State.RECONSTRUCTED, c.get("nmb")))
    for r in mt.get("drug_response") or ():
        rows.append(("drug_response", r.get("label") or r.get("gene"),
                     _declared_state(r.get("method"), State.RECONSTRUCTED),
                     r.get("nmb")))
    for d in mt.get("decisions") or ():
        rows.append(("decision", d.get("decision"), classify_decision(d), d.get("nmb")))
    for u in mt.get("no_change_in_care") or ():
        rows.append(("no_change", u.get("gene"), State.ZERO_DECISION_DELTA, 0.0))
    for c in mt.get("conditional") or ():
        rows.append(("conditional", c.get("decision"), State.CONTEXT_CONDITIONAL,
                     c.get("value_if_context")))
    for c in mt.get("reproductive_information") or ():
        rows.append(("reproductive", c.get("gene"), State.REPRODUCTIVE_INFORMATION,
                     None))
    for c in mt.get("reproductive_unresolved") or ():
        rows.append(("reproductive", c.get("gene"), State.NOT_ASSESSABLE, None))
    for c in list(mt.get("family_cascade") or ()) + list(mt.get("other_beneficiaries") or ()):
        rows.append(("cascade", c.get("decision") or c.get("key"),
                     State.FAMILY_CASCADE,
                     c.get("value_to_relatives", c.get("value"))))
    for e in mt.get("excluded") or ():
        st = classify_exclusion(e)
        rows.append(("excluded", e.get("label"), State.ESTIMATED_OUTSIDE_TOTAL if st in UNPRICED and has_estimate(e, mt) else st, None))
    # A legacy row whose finding the modeled total prices is counted there,
    # not again as unpriced here (matched on gene or panel name). A gene
    # symbol must appear as a whole symbol: matched as letters, a priced F5
    # decision took a CFTR F508del row and a priced ATM decision any finding
    # containing "treatment", and those unpriced rows left the count.
    genes: set[str] = set()
    tokens = set()
    for d in mt.get("decisions") or ():
        if classify_decision(d) in PRICED:
            genes |= {str(g).strip().lower() for g in d.get("genes") or () if str(g).strip()}
            tokens |= {t for t in str(d.get("decision") or "").lower().split("_")
                       if len(t) >= 5 and t not in ("carrier", "after", "surveillance")}
    repro_genes = {str(x.get("gene") or "").upper()
                   for x in mt.get("reproductive_information") or ()}
    for r in legacy_rows or ():
        st = classify_legacy(r)
        if st in UNPRICED and has_estimate(r, mt):
            st = State.ESTIMATED_OUTSIDE_TOTAL
        text = str(r.get("finding") or "").lower()
        if st is State.REPRODUCTIVE_COST_ONLY and str(
                r.get("gene") or "").upper() in repro_genes:
            st = State.REPRODUCTIVE_INFORMATION
        if st not in PRICED and st is not State.COUNTED_ELSEWHERE and (
                any(t in text for t in tokens) or any(_names_symbol(text, g) for g in genes)):
            st = State.COUNTED_ELSEWHERE
        rows.append(("legacy", r.get("finding"), st, None))
    counts: dict[str, int] = {}
    for _k, _l, st, _v in rows:
        counts[st.value] = counts.get(st.value, 0) + 1
    priced = [r for r in rows if r[2] in PRICED and r[0] != "legacy"]
    return {
        "rows": [{"where": k, "label": str(l or ""), "state": st.value,
                  "value": v} for k, l, st, v in rows],
        "counts": counts,
        "n_priced": len(priced),
        "n_priced_nonzero": sum(1 for r in priced if abs(float(r[3] or 0)) >= 0.5),
        "n_valued_outside_total": sum(1 for r in rows if r[2] in VALUED_OUTSIDE_TOTAL),
        "n_legitimate_zero": sum(1 for r in rows if r[2] in LEGITIMATE_ZERO),
        "n_unpriced": sum(1 for r in rows if r[2] in UNPRICED),
        "n_estimated": counts.get(State.ESTIMATED_OUTSIDE_TOTAL.value, 0),
        "n_counted_elsewhere": counts.get(State.COUNTED_ELSEWHERE.value, 0),
        "n_unclassified": counts.get(State.UNCLASSIFIED.value, 0),
    }


def merge_inventories(invs) -> dict:
    invs = list(invs)
    out = {"counts": {}, "n_runs": len(invs)}
    for k in ("n_priced", "n_priced_nonzero", "n_valued_outside_total",
              "n_legitimate_zero", "n_unpriced", "n_estimated", "n_counted_elsewhere",
              "n_unclassified"):
        out[k] = sum(i.get(k, 0) for i in invs)
    for i in invs:
        for s, n in i["counts"].items():
            out["counts"][s] = out["counts"].get(s, 0) + n
    # distinct pathways across the panel (a decision priced in several runs
    # counts once)
    distinct = {}
    for i in invs:
        for r in i["rows"]:
            distinct.setdefault(r["state"], set()).add(r["label"])
    out["distinct"] = {s: len(v) for s, v in distinct.items()}
    out["distinct_priced"] = sorted({r["label"] for i in invs for r in i["rows"]
                                     if State(r["state"]) in PRICED
                                     and r["where"] != "legacy"})
    out["unclassified_rows"] = [r for i in invs for r in i["rows"]
                                if r["state"] == State.UNCLASSIFIED.value]
    return out


def render_counts(panel: dict) -> str:
    lines = [f"runs: {panel['n_runs']}",
             f"priced rows: {panel['n_priced']} (non-zero {panel['n_priced_nonzero']})",
             f"valued outside the total (conditional / reproductive / cascade): "
             f"{panel['n_valued_outside_total']}",
             f"legitimately zero: {panel['n_legitimate_zero']}",
             f"estimated, in no total: {panel.get('n_estimated', 0)}",
             f"unpriced: {panel['n_unpriced']}",
             f"counted elsewhere: {panel['n_counted_elsewhere']}",
             f"UNCLASSIFIED: {panel['n_unclassified']}", "", "by state (rows / distinct):"]
    for s in sorted(panel["counts"]):
        lines.append(f"  {s:34} {panel['counts'][s]:4} / {panel['distinct'].get(s, 0)}")
    lines.append("")
    lines.append("distinct priced pathways: " + ", ".join(panel["distinct_priced"]))
    for r in panel["unclassified_rows"][:40]:
        lines.append(f"  UNCLASSIFIED [{r['where']}] {r['label'][:90]}")
    return "\n".join(lines)



# ── ASSESSMENT COMPLETENESS (2026-09-26) ────────────────────────────────────
# "Unexplained $0 results are a blocking defect." Every row that is not a
# quantified contribution names WHY, in the project's eight categories; a
# quantified subtotal beside any unquantified pathway is an INCOMPLETE
# assessment, never a conclusion that the genome has no economic value.
ZERO_REASON = {
    State.ZERO_DECISION_DELTA: "SUPPORTED_ZERO_OR_NEGATIVE",
    State.DEMONSTRATED_NULL: "SUPPORTED_ZERO_OR_NEGATIVE",
    State.CONTEXT_CONDITIONAL: "CONTEXT_UNRESOLVED",
    State.NOT_ASSESSABLE: "TECHNICALLY_UNRESOLVED",
    State.ACTIONABLE_NO_ANCHOR: "ACTIONABLE_ECONOMICALLY_UNQUANTIFIED",
    State.EVIDENCE_INSUFFICIENT: "EVIDENCE_INSUFFICIENT",
    State.HYPOTHETICAL_NO_MODEL: "MODEL_NOT_IMPLEMENTED",
    State.UNCLASSIFIED: "ROUTING_CALCULATION_OR_RENDERING_DEFECT",
}
INCOMPLETE_REASONS = frozenset({
    "CONTEXT_UNRESOLVED", "TECHNICALLY_UNRESOLVED",
    "ACTIONABLE_ECONOMICALLY_UNQUANTIFIED", "EVIDENCE_INSUFFICIENT",
    "MODEL_NOT_IMPLEMENTED", "ROUTING_CALCULATION_OR_RENDERING_DEFECT"})
REASON_PLAIN = {
    "SUPPORTED_ZERO_OR_NEGATIVE": "a supported zero or negative incremental value",
    "CONTEXT_UNRESOLVED": "context unresolved",
    "TECHNICALLY_UNRESOLVED": "technically unresolved by this input",
    "ACTIONABLE_ECONOMICALLY_UNQUANTIFIED": "clinically actionable, economically unquantified",
    "EVIDENCE_INSUFFICIENT": "evidence insufficient",
    "MODEL_NOT_IMPLEMENTED": "model not implemented",
    "ROUTING_CALCULATION_OR_RENDERING_DEFECT": "a defect (unclassified)",
}


_SOURCE_TAIL = re.compile(r"\s*\((?:[^()]*\b(?:19|20)\d\d\b[^()]*|[^()]*\b(?:estimate|model)\b[^()]*)\)(?=\)*\s*$)", re.I)


def decision_name(label: str) -> str:
    """The decision a row's label names, without the published model that priced it: a trailing "(Ghanbarian 2023, 20-year model)" or
    "(PREPARE psychiatry estimate)" names a source or an alternative model of the same decision, not another decision (E-15, D-A-113)."""
    return " ".join(_SOURCE_TAIL.sub("", str(label or "")).split())


_DRUG_TAIL = re.compile(r"\(([^()]*[a-z][^()]*)\)\s*$")


def _drug_of(label: str) -> str:
    """The trailing parenthetical of a label that names a drug ("... (codeine / tramadol)"), lowercased; "" when it names none or a metabolizer
    code or age, which are not a drug."""
    m = _DRUG_TAIL.search(label)
    t = m.group(1).strip().lower() if m else ""
    return "" if t in ("im", "pm", "um", "nm", "rm") or t.startswith(("at age", "rr ")) else t


def _one_per_decision(labels: list[str], twin: dict) -> list[str]:
    """The labels of one reason, each decision once: a model's source tail is dropped (`decision_name`), and two labels of the same genes and reason
    are one decision unless both name a drug and the drugs differ (CYP2D6 for codeine and for a tricyclic are two decisions)."""
    kept: dict[tuple, str] = {}
    for x in sorted(labels, reverse=True):
        base = twin.get(x) or ("name", decision_name(x))
        drug = _drug_of(x)
        same = next((k for k in kept if k[0] == base and (not drug or not k[1] or drug == k[1])), None)
        if same is None:
            kept[(base, drug)] = x
        elif drug and not same[1]:
            kept[(base, drug)] = kept.pop(same)
    return sorted(kept.values())


def assessment(mt: dict, inv: dict) -> dict:
    """The completeness state of one genome's economics, with every
    unquantified row's reason. Pure; reads the inventory rows."""
    rows = inv.get("rows") or ()
    why: dict[str, list[str]] = {}
    # the excluded list holds a finding twice under two labels (the decision's own row and the top-drug row the pharmacogenomic table raises for
    # the same gene, `modeled_total._share_shown_values`): the same genes and the same reason are one decision, counted once (D-A-113)
    twin = {str(e.get("label")): (frozenset(str(g).upper() for g in e["genes"]), str(e.get("reason") or ""))
            for e in mt.get("excluded") or () if e.get("genes")}
    # a conditional value is listed in the inventory under its row label and
    # under its ledger key; it is one pathway, counted once (2026-09-26)
    alias = {c.get("decision"): c.get("label") for c in mt.get("conditional") or ()
             if c.get("decision") and c.get("label")}
    for r in rows:
        if r["where"] == "legacy":
            continue
        reason = ZERO_REASON.get(State(r["state"]))
        if reason:
            why.setdefault(reason, []).append(alias.get(r["label"], r["label"]))
    sex_unres = bool(mt.get("sex_branches"))
    if sex_unres:
        why.setdefault("CONTEXT_UNRESOLVED", []).append("sex (both branches shown)")
    # a decision priced by two published models is one decision: counted once, under the first model's label (E-15)
    why = {k: _one_per_decision(v, twin) for k, v in why.items()}
    open_ = {k: v for k, v in why.items() if k in INCOMPLETE_REASONS}
    n_open = sum(len(v) for v in open_.values())
    priced = [r for r in rows if State(r["state"]) in PRICED and r["where"] != "legacy"]
    if n_open:
        state = "INCOMPLETE_ASSESSMENT"
    elif not priced and not why:
        state = "NO_QUALIFYING_ACTIONABLE_FINDING"
    else:
        state = "COMPLETE"
    parts = [f"{len(v)} {REASON_PLAIN[k]}" for k, v in sorted(open_.items())]
    return {"state": state, "n_unquantified": n_open,
            "reasons": why,
            "sentence": ("INCOMPLETE ASSESSMENT: " + "; ".join(parts) + ". The "
                         "quantified subtotal is not a conclusion that the "
                         "genome has no further economic value.")
                        if n_open else (
                            "No qualifying actionable finding was identified."
                            if state == "NO_QUALIFYING_ACTIONABLE_FINDING" else
                            "Every identified pathway is quantified or carries a "
                            "supported zero.")}
