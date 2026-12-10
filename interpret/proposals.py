# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""THE AI PROPOSAL CHANNEL AND ITS CONTRIBUTION LEDGER (closure pass, 2026-09-28).

Status: used by tools only; not on the production path (`validation/production_reachability.json`).

LOCAL AI DISCOVERS AND INTERPRETS; DETERMINISTIC EVIDENCE GATES DECIDE WHAT
BECOMES AN AUTHORITATIVE RESULT (project, 2026-09-28).

The local model is shown every finding of one genome's deterministic
economic record, each under an opaque work id (no sample id, no economic
figure, no deterministic verdict), and asked for one structured proposal per
finding: the candidate condition, decision, pharmacogenomic and reproductive
implications, evidence leads, what is missing, and whether an economic
pathway might exist. Every proposal is then classed against the
deterministic record by fixed rules:

  A  surfaced by both (the deterministic route prices a pathway for it)
  B  surfaced only by the deterministic route (the AI proposed none)
  C  surfaced by AI and accepted into an authoritative result
  D  surfaced by AI and rejected by a deterministic gate (reason recorded)
  E  surfaced by AI; remains unquantified (evidence-gap record kept)
  F  surfaced by AI and creating a new defensible quantified pathway
  G  AI adds explanation or context only

NOTHING HERE FEEDS THE ECONOMICS. The proposals are written to the ledger
only; the economic payload is computed before and without them, so C and F
are zero by construction in this version. A proposal naming a pathway that a
registered engine model covers but the deterministic route did not price is
flagged `f_candidate` for deterministic review, and stays E: an AI proposal
is never promoted into a value by this module.

FAIL SAFE. A batch the model fails, times out on, or answers with malformed
JSON is recorded INCOMPLETE; no proposal is fabricated for it and no finding
is marked zero because of it. Any proposal carrying a currency figure or a
percentage (the AI may not supply penetrance, probabilities or values) is
rejected at validation and recorded as such.
"""
from __future__ import annotations

import hashlib
import json
import re
import time

SCHEMA_VERSION = "proposals-1"

#: the deterministic states a finding can be in, read from the payload
PRICED, IF_ARISES, ALTERNATIVE, CONDITIONAL, FAMILY, TESTING, NO_CHANGE, UNQUANTIFIED, \
    UNRESOLVED, COUNTED_ELSEWHERE, NOT_MODELED, NOT_SURFACED = (
        "PRICED_PERSON_LEVEL", "VALUED_ONCE_DECISION_ARISES", "ALTERNATIVE_SCENARIO",
        "CONDITIONAL", "FAMILY_VALUE", "TESTING_STRATEGY", "NO_CHANGE_IN_CARE",
        "UNQUANTIFIED", "TECHNICALLY_UNRESOLVED", "COUNTED_ELSEWHERE", "NOT_MODELED",
        "NOT_SURFACED_BY_ECONOMIC_ROUTE")
_PATHWAY_STATES = {PRICED, IF_ARISES, ALTERNATIVE, CONDITIONAL, FAMILY, TESTING}

REJECTION = {
    TESTING: "population-average evidence only",
    NO_CHANGE: "no care change",
    UNRESOLVED: "technical uncertainty",
    COUNTED_ELSEWHERE: "duplicated pathway / already counted elsewhere",
    ALTERNATIVE: "alternative scenario (never additive)",
    CONDITIONAL: "valued only in a stated clinical context",
    FAMILY: "different beneficiary (relatives)",
}
GAP_TYPES = ("penetrance", "treatment effect", "event rate", "cost", "utility/QALY",
             "genotype-specific applicability", "exposure probability", "comparator",
             "time horizon", "technical confirmation", "other")
FIELDS = ("id", "candidate_condition", "inheritance", "clinical_relevance", "candidate_decision",
          "pgx_implication", "reproductive_implication", "evidence_leads", "conflicting_evidence",
          "missing_evidence", "missing_context", "confidence", "rationale",
          "proposed_economic_pathway", "economic_model_exists", "gap_types")
_ENUM = {"clinical_relevance": ("high", "moderate", "low", "none", "uncertain"),
         "confidence": ("high", "medium", "low"),
         "economic_model_exists": ("yes", "no", "unknown")}
#: the AI supplies no value, price or probability (project, 2026-09-28)
_FORBIDDEN = re.compile(r"(\$\s*\d|\bUSD\b|\bEUR\b|€|£|\d+(?:\.\d+)?\s*%|\bper cent\b|\bpercent\b)",
                        re.I)

INSTRUCTIONS = """\
You are a clinical genomics and health-economics research assistant. Below are \
findings from one person's genome, each with an id. For EACH finding return one \
JSON object with exactly these keys:
  id, candidate_condition, inheritance, clinical_relevance (high|moderate|low|none|uncertain),
  candidate_decision (the clinical decision or intervention the finding could change, or ""),
  pgx_implication (or ""), reproductive_implication (or ""),
  evidence_leads (list of guideline or study names/PMIDs you know of; may be empty),
  conflicting_evidence (string), missing_evidence (list), missing_context (list),
  confidence (high|medium|low), rationale (one or two sentences),
  proposed_economic_pathway (finding -> decision -> health effect -> cost, in words, or ""),
  economic_model_exists (yes|no|unknown),
  gap_types (list, from: penetrance, treatment effect, event rate, cost, utility/QALY,
             genotype-specific applicability, exposure probability, comparator,
             time horizon, technical confirmation, other).
RULES: do not state any dollar amount, price, cost figure, percentage, probability or \
penetrance number; do not assign a pathogenicity class; do not recommend treatment for \
this person. If a finding changes no decision, say so with candidate_decision "". \
Return ONLY a JSON array of these objects, one per finding, nothing else.

FINDINGS:
"""


def _norm_genes(x) -> list[str]:
    return sorted({str(g).upper() for g in (x or ()) if g})


def finding_units(payload: dict) -> list[dict]:
    """Every finding of the deterministic economic record, with its state."""
    mt = payload.get("modeled_total") or payload
    units: dict[str, dict] = {}

    def add(label, genes, state, reason=""):
        label = re.sub(r"\s+", " ", str(label or "")).strip()
        if not label:
            return
        key = label.lower()
        rank = [PRICED, IF_ARISES, ALTERNATIVE, CONDITIONAL, FAMILY, TESTING, NO_CHANGE,
                UNRESOLVED, COUNTED_ELSEWHERE, UNQUANTIFIED, NOT_MODELED]
        u = units.get(key)
        if u is None or rank.index(state) < rank.index(u["state"]):
            units[key] = {"label": label, "genes": _norm_genes(genes), "state": state,
                          "reason": str(reason or "")[:400]}

    for d in mt.get("decisions") or ():
        v, vx = d.get("nmb"), d.get("value_if_exposed")
        lab = re.sub(r" \(after the first 10 years\)$", "", str(d.get("label") or ""))
        if v not in (None, 0, 0.0):
            add(lab, d.get("genes"), PRICED)
        elif vx not in (None, 0, 0.0):
            add(lab, d.get("genes"), IF_ARISES)
        else:
            add(lab, d.get("genes"), NO_CHANGE, d.get("note"))
    for a in mt.get("alternatives") or ():
        add(a.get("label"), a.get("genes"), ALTERNATIVE)
    for c in mt.get("conditional") or ():
        add(c.get("label"), c.get("genes"), CONDITIONAL, c.get("context"))
    for o in mt.get("other_beneficiaries") or ():
        add(o.get("label"), o.get("genes"), FAMILY)
    for t in mt.get("testing_strategy") or ():
        add(t.get("label"), t.get("genes"), TESTING, t.get("estimand"))
    for u in mt.get("no_change_in_care") or ():
        add(u.get("gene"), [str(u.get("gene") or "").split(" ")[0]], NO_CHANGE, u.get("reason"))
    for e in mt.get("excluded") or ():
        m, r = str(e.get("method") or ""), str(e.get("reason") or "")
        st = (UNQUANTIFIED if m == "ACTIONABLE_FINDING_NO_ECONOMIC_ANCHOR" else
              NO_CHANGE if m == "ZERO_DECISION_DELTA" or r.startswith("Valued at zero") else
              COUNTED_ELSEWHERE if m in ("COUNTED_ELSEWHERE",) or "duplicate" in r
              or r.startswith("priced by the clinical decision") else
              UNRESOLVED if m in ("TECHNICALLY_UNRESOLVED", "NOT_ASSESSABLE") else
              CONDITIONAL if m == "PRICED_CONTEXT_CONDITIONAL" else NOT_MODELED)
        add(e.get("label"), e.get("genes"), st, r)
    out = sorted(units.values(), key=lambda u: u["label"].lower())
    for i, u in enumerate(out, 1):
        u["wid"] = f"F{i:04d}"
    return out


def registered_model_genes() -> set[str]:
    """Genes a registered engine model can value (deterministic registry)."""
    from econ.totals import modeled_total as MT
    gs = set(MT.GENE_DECISIONS)
    for cv in MT.CARRIER_VALUES:
        gs |= set(cv.genes)
    return {g.upper() for g in gs}


def prompt_for(batch: list[dict]) -> str:
    lines = [f'{u["wid"]}: {u["label"]}' + (f' (genes: {", ".join(u["genes"])})' if u["genes"] else "")
             for u in batch]
    return INSTRUCTIONS + "\n".join(lines) + "\n"


def prompt_hash() -> str:
    return hashlib.sha256((SCHEMA_VERSION + INSTRUCTIONS).encode()).hexdigest()[:16]


def parse(text: str, batch: list[dict]) -> tuple[list[dict], list[str]]:
    """(valid proposals, problems). Malformed JSON gives no proposal."""
    t = str(text or "")
    i, j = t.find("["), t.rfind("]")
    if i < 0 or j <= i:
        return [], ["malformed: no JSON array"]
    try:
        arr = json.loads(t[i:j + 1])
    except json.JSONDecodeError as e:
        return [], [f"malformed JSON: {e}"]
    return validate(arr, {u["wid"] for u in batch})


def validate(arr, ids: set) -> tuple[list[dict], list[str]]:
    """The deterministic schema gate for a list of proposal objects, whatever
    produced it (a local model, a cloud model, or a reviewer): known ids only,
    every field present, enumerations respected, and no value, price or
    probability stated."""
    good, probs, seen = [], [], set()
    for o in arr if isinstance(arr, list) else ():
        if not isinstance(o, dict):
            probs.append("non-object entry")
            continue
        wid = str(o.get("id") or "")
        if wid not in ids:
            probs.append(f"unknown id {wid!r} (not a finding of this genome)")
            continue
        if wid in seen:
            probs.append(f"duplicate id {wid}")
            continue
        miss = [k for k in FIELDS if k not in o]
        if miss:
            probs.append(f"{wid}: missing fields {miss}")
            continue
        bad = [k for k, allowed in _ENUM.items() if str(o.get(k)).lower() not in allowed]
        if bad:
            probs.append(f"{wid}: out-of-schema values in {bad}")
            continue
        blob = json.dumps(o, ensure_ascii=False)
        if _FORBIDDEN.search(blob):
            probs.append(f"{wid}: rejected, states a value, price or probability "
                         f"({_FORBIDDEN.search(blob).group(0)!r})")
            seen.add(wid)
            good.append(dict(o, _rejected_numeric=True))
            continue
        seen.add(wid)
        good.append(o)
    return good, probs


def classify(unit: dict, prop: dict | None, reg: set[str]) -> dict:
    """The ledger row for one finding: its class, and why."""
    st = unit["state"]
    row = {"wid": unit["wid"], "finding": unit["label"], "genes": ", ".join(unit["genes"]),
           "deterministic_state": st, "ai_proposal": None, "class": None, "reason": "",
           "f_candidate": False, "evidence_gap": None}
    if prop is None:
        row.update({"class": "B" if st in _PATHWAY_STATES else "G",
                    "reason": ("deterministic pathway; the AI returned no valid proposal"
                               if st in _PATHWAY_STATES else
                               "no pathway either way; no valid AI proposal")})
        return row
    row["ai_proposal"] = {k: prop.get(k) for k in FIELDS if k != "id"}
    if prop.get("_rejected_numeric"):
        row.update({"class": "D", "reason": "rejected at validation: the proposal stated a "
                                            "value, price or probability the AI may not supply"})
        return row
    proposes = bool(str(prop.get("proposed_economic_pathway") or "").strip()
                    and str(prop.get("candidate_decision") or "").strip()
                    and str(prop.get("clinical_relevance")).lower() != "none")
    if not proposes:
        row.update({"class": "B" if st in _PATHWAY_STATES else "G",
                    "reason": ("deterministic pathway; the AI proposed none" if st in _PATHWAY_STATES
                               else "the AI adds explanation or context only; no model change")})
        return row
    if st in (PRICED, IF_ARISES):
        row.update({"class": "A", "reason": "surfaced by both; the deterministic value stands"})
    elif st in REJECTION:
        row.update({"class": "D", "reason": "rejected: " + REJECTION[st]})
    else:   # UNQUANTIFIED or NOT_MODELED
        cand = bool(set(unit["genes"]) & reg)
        row.update({"class": "E", "f_candidate": cand and st in (NOT_MODELED, NOT_SURFACED),
                    "reason": ("remains unquantified: " + (
                        "a registered engine model covers this gene but the deterministic route "
                        "did not price this finding; flagged for deterministic review, not accepted"
                        if cand and st in (NOT_MODELED, NOT_SURFACED) else unit["reason"][:160]
                        or "no registered economic model for this pathway")),
                    "evidence_gap": {"finding": unit["label"],
                                     "potential_decision": prop.get("candidate_decision"),
                                     "evidence_leads": prop.get("evidence_leads"),
                                     "missing": prop.get("missing_evidence"),
                                     "gap_types": [g for g in prop.get("gap_types") or ()
                                                   if g in GAP_TYPES] or ["other"],
                                     "why_no_nmb": unit["reason"][:300] or
                                     "no registered economic model for this pathway"}})
    return row


def run(payload: dict, *, model: str, call=None, batch_size: int = 8, seed: int | None = 7,
        temperature: float = 0.0, log=print) -> dict:
    """Propose, validate, classify. `call(prompt) -> text` defaults to the
    gated local transport (analyze.call_ollama, local-only gate)."""
    from core.local_model_gate import enforce_local
    prov = enforce_local(model)            # raises before anything is sent
    if call is None:
        from core.ollama import call_ollama

        from interpret.transport import reasoning_setting

        def call(p):
            return call_ollama(p, model=model, num_predict=8192, think=reasoning_setting(model),
                               timeout=900, temperature=temperature, seed=seed)
    units = finding_units(payload)
    reg = registered_model_genes()
    props, problems, incomplete = {}, [], []
    t0 = time.time()
    for k in range(0, len(units), batch_size):
        b = units[k:k + batch_size]
        try:
            text = call(prompt_for(b))
        except Exception as e:                       # fail safe: record, never fabricate
            incomplete += [u["wid"] for u in b]
            problems.append(f"batch {k // batch_size}: model call failed: {type(e).__name__}: {e}"[:300])
            continue
        good, probs = parse(text, b)
        problems += [f"batch {k // batch_size}: {p}" for p in probs]
        if not good and probs:
            incomplete += [u["wid"] for u in b]
        for o in good:
            props[str(o["id"])] = o
    rows = [classify(u, props.get(u["wid"]), reg) for u in units]
    for r in rows:
        if r["wid"] in incomplete and r["ai_proposal"] is None:
            r["reason"] += " (AI interpretation incomplete for this finding)"
    counts = {c: sum(1 for r in rows if r["class"] == c) for c in "ABCDEFG"}
    return {"schema_version": SCHEMA_VERSION, "prompt_hash": prompt_hash(),
            "provenance": dict(prov, temperature=temperature, seed=seed, batch_size=batch_size,
                               think="low" if str(model).startswith("gpt-oss") else False,
                               num_predict=8192, seconds=round(time.time() - t0, 1)),
            "complete": not incomplete, "incomplete_findings": incomplete,
            "problems": problems, "n_findings": len(units), "counts": counts,
            "f_candidates": sum(1 for r in rows if r["f_candidate"]),
            "rows": rows}
