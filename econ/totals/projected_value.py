# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Beside every finding that has no sound economic value, the value GenomeLens projects on its own assumptions. 2026-10-21.

PROJECT, 2026-10-21: "we should have a box that says if it's not able to be computed, it should say not able to be computed. And then
... next to it, we should put the assumption-based or projected health economic value. And so it should be transparent that it's not
based on published data ... we should still show them what GenomeLens computes."

ONE ENTRY PER FINDING THE REPORT DOES NOT COUNT (a curated row whose booked value is zero or absent), with:
  * `state`, structural and test-enforced, one of STATES;
  * the SOUND side: the value the evidence supports ($0 for a measured null or a guideline no-change) or why none can be computed;
  * the PROJECTED side: what GenomeLens computes on its assumptions, the inputs, the source, or a pointer where a second figure
    would be wrong rather than uncertain.

WHERE A SECOND FIGURE WOULD BE WRONG (his 2026-09-24 non-negotiables), the projected side is a pointer, never a number:
  * COUNTED_ELSEWHERE: the same outcome is valued under another row; repeating it would count it twice;
  * VALUED_BY_DECISION: a decision model of this report values the finding; its row carries the one figure;
  * REPRODUCTIVE: the value belongs to a prospective child and is costed in the reproductive rows.

THE PROJECTED PERSONAL TOTAL: evidence-supported value + the decision models' research rows + each projected finding once. Measured
nulls stay $0 (his 2026-09-24 rule: where a trial measured no effect, use the measured result); pointers add nothing; the
reproductive and payer values are excluded. Labeled throughout; never the evidence headline.
"""
from __future__ import annotations

# Restructure Phase 5: `econ.projected_value` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys

if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.projected_value"] = _sys.modules[__name__]
    _sys.modules["econ"].projected_value = _sys.modules[__name__]

import logging
import re

PROJECTED_LABEL = "Projected, based on assumptions (not from published data for this genome)"
NOT_COMPUTED = "Not able to be computed soundly"

COMPUTED_ZERO = "computed_zero"              # sound $0; the curated projection is contradicted by the evidence
VALUED_BY_DECISION = "valued_by_decision"    # pointer to the decision row
COUNTED_ELSEWHERE = "counted_elsewhere"      # pointer: a second figure would double count
CALL_NOT_ESTABLISHED = "call_not_established"  # projected, if the genotype call is right
POPULATION_AVERAGE = "population_average"    # a population figure applied to this genotype
#: a published population average ALLOCATED to this person's genotype by stated, cited stratified evidence (E-885: warfarin); labeled Estimated, never summed
PERSON_ESTIMATE = "person_estimate"
ASSUMPTION_BASED = "assumption_based"        # projected on the curated assumptions
REPRODUCTIVE = "reproductive"                # pointer to the reproductive rows
NO_MODEL_YET = "no_model_yet"                # nothing to compute from; research pending, no number invented
CONDITIONAL = "conditional"                  # a value that exists only if a clinical context arises (value_if_context)
#: a GenomeLens model held as not clinically supported (project, 2026-10-31: "the results show both the estimated/calculated results
#: and the not clinically supported message appear side by side"): its value beside the reason, never summed
HELD = "held_not_supported"
STATES = (COMPUTED_ZERO, VALUED_BY_DECISION, COUNTED_ELSEWHERE, CALL_NOT_ESTABLISHED, POPULATION_AVERAGE, PERSON_ESTIMATE, ASSUMPTION_BASED,
          REPRODUCTIVE, NO_MODEL_YET, CONDITIONAL, HELD)
POINTER_STATES = (VALUED_BY_DECISION, COUNTED_ELSEWHERE, REPRODUCTIVE)

#: a decision model's polygenic row and the words that name its trait in a curated finding
_PRS_TRAIT = {"t2d": ("diabet",), "cad": ("coronary", "cad "), "af": ("atrial",), "bc": ("breast",), "pc": ("prostate",),
              "crc": ("colorectal",), "obesity": ("obes", "bmi")}
#: the one-verdict state of a finding valued at zero (econ/qualification/per_finding_reconcile.state_of)
_ZERO_STATE = "ZERO_DECISION_DELTA"
_TWICE = ("twice", "double-count", "double count", "duplicate", "already counted", "superseded")
_CALL = ("not assessable", "identity", "technically unresolved", "copy number not assessed", "not established from this input")
_POPULATION = ("testing-strategy value", "no result by genotype")
_REPRO = ("reproductive decision information", "partner testing would")


def _plain(status) -> str:
    """A decision model's status in the report's plain words (the display vocabulary), never the raw constant."""
    from econ.totals.modeled_total import _PLAIN_STATUS
    return _PLAIN_STATUS.get(status, str(status or "").lower())


def _has(text: str, words) -> bool:
    t = text.lower()
    return any(w in t for w in words)


def _verdict_state(row: dict) -> str:
    """The row's one-verdict state (E-210): the reconcile layer's own field (`per_finding_state`); on a row it did not reconcile, the curated
    table's own mark of a guideline zero (`registry_basis` "guideline-no-change", set with `modeled_total.guideline_no_change`'s reason: the
    cohort view's declined DRD2, celiac and APOE rows), else the state its reason opens with, read by the reconcile layer's one table
    (`state_of`: CCR5's "Valued at zero: ..."). Never a phrase found anywhere in the text: a verdict that says "it is not a measured null"
    is not a zero."""
    st = str(row.get("per_finding_state") or "")
    if st:
        return st
    if row.get("registry_basis") == "guideline-no-change":
        return _ZERO_STATE
    why = str(row.get("not_valued_reason") or row.get("econ_exclusion_reason") or "").strip()
    if not why:
        return ""
    from econ.qualification.per_finding_reconcile import state_of
    return state_of(why)


def _f(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def _base_genes(gs) -> set[str]:
    """Genes and their allele-free names ("HLA-B*58:01" also as "HLA-B")."""
    out = set()
    for g in gs or ():
        g = str(g).strip().upper()
        if g:
            out |= {g, g.split("*")[0]}
    return out


def _genes(row) -> set[str]:
    from econ.qualification.per_finding_reconcile import _row_genes
    return _base_genes(_row_genes(row))


def _prs_decision(row: dict, decisions: list) -> dict | None:
    if "polygenic" not in f"{row.get('category')} {row.get('finding')}".lower():
        return None
    for d in decisions:
        m = re.fullmatch(r"prs_(\w+?)_prs", str(d.get("decision") or ""))
        if m and _has(str(row.get("finding") or ""), _PRS_TRAIT.get(m.group(1), (m.group(1),))):
            return d
    return None


_NULL_STATUSES = ("MEASURED NULL", "NO CHANGE")


def _wellness_key(row: dict) -> str | None:
    """A gene-less wellness finding's key in econ.modeled_total.WELLNESS_NULLS ("Vitamin D Synthesis ..." -> "vitamin d")."""
    from econ.totals.modeled_total import WELLNESS_NULLS
    lab = str(row.get("finding") or "").lower()
    return next((k for k in WELLNESS_NULLS if k in lab), None)


def _row_drug(row: dict) -> str:
    """The drug a finding row is about, read as econ.qualification.per_finding_reconcile.verdict_for reads it: the row's own drug, else the
    drug its label's last parenthesis names ("CYP2C19 Poor Metabolizer (clopidogrel)"); a parenthesis that names no drug of the registry
    ("(mild variant)") is not taken for one. "" when the row names none."""
    from econ.totals.modeled_total import named_decisions
    drug = str(row.get("drug") or "").strip().lower()
    if drug:
        return drug
    tail = re.findall(r"\(([a-z][a-z -]+)\)\s*$", str(row.get("finding") or "").lower())
    return tail[0] if tail and named_decisions(tail[0]) else ""


def _drug_keys(row: dict) -> set[str] | None:
    """THE DECISIONS THAT MAY VALUE THIS ROW, keyed by its drug, never by its gene alone (E-129): a row that names a drug takes that drug's
    own decisions only, possibly none (the rule econ.modeled_total.resolve_gene_route and its router keep: a named drug no registered
    decision values has none), so a CYP2D6 tricyclic row never borrows the codeine/tramadol trial's measured null. None for a row that
    names no drug, whose gene is then its only key."""
    from econ.totals.modeled_total import named_decisions
    drug = _row_drug(row)
    return named_decisions(drug) if drug else None


def _keyed(keys: set[str] | None, decision) -> bool:
    """Whether a gene-matched row of the modeled total (a decision, a no-change row, a testing strategy) is about this row's drug. A split
    row ("clopidogrel_after_10y") is its base decision's."""
    d = str(decision or "").removesuffix("_after_10y")
    return keys is None or d in keys


def _decisions_for(row: dict, decisions: list) -> list:
    """The decision rows that value this finding, keyed as econ.modeled_total keys them: gene and drug (`_drug_keys`), the polygenic
    trait, or the wellness trait. Only a decision with a number, or a measured null, governs: a NOT CALCULATED row leaves the finding to
    its projection."""
    g = _genes(row)
    keys = _drug_keys(row)
    ds = [d for d in decisions if g & _base_genes(d.get("genes")) and _keyed(keys, d.get("decision_base") or d.get("decision"))]
    prs = _prs_decision(row, decisions)
    wk = _wellness_key(row) if not g else None
    ds += [d for d in decisions if (d is prs or (wk and d.get("decision") == f"wellness_{wk.replace(' ', '_')}")) and d not in ds]
    return [d for d in ds if _f(d.get("nmb")) is not None or str(d.get("status")) in _NULL_STATUSES]


def _no_change_for(row: dict, mt: dict) -> dict | None:
    """The modeled total's no-change-in-care row for this finding (a wellness trait outside its trial's age, a guideline gene)."""
    wk = _wellness_key(row)
    g = _genes(row)
    keys = _drug_keys(row)
    for z in mt.get("no_change_in_care") or ():
        zg = str(z.get("gene") or "")
        if z.get("decision") and not _keyed(keys, z["decision"]):
            continue          # another drug's guideline (the SSRI no-change row is not a CYP2C19 clopidogrel row's, E-129)
        if (wk and zg.lower().startswith(wk)) or (g and g & _base_genes([zg.split(" (")[0]])):
            return z
    return None


def _conditionals_for(row: dict, mt: dict) -> list:
    """The conditional values of this row's genes; a drug row never takes another drug's (per_finding_reconcile.verdict_for's rule: an
    amitriptyline row is not given the clopidogrel de-escalation value)."""
    from econ.qualification.per_finding_reconcile import _COND_DRUG, verdicts
    cond = verdicts(mt)[2]
    drug = _row_drug(row)
    return [c for gene in _genes(row) for c in cond.get(gene, ()) if _f(c.get("value_if_context")) is not None
            and (not drug or _COND_DRUG.get(str(c.get("decision")), drug) == drug)]


def _population_projection(row: dict, testing_strategy: list) -> dict | None:
    """The per-patient-tested value of a testing strategy for this row's genes, times the sourced ten-year chance of the drug."""
    from econ.methods.exposure_semantics import PROPOSED_TEN_YEAR_P_RX
    g = _genes(row)
    keys = _drug_keys(row)
    for t in testing_strategy or ():
        if not g & _base_genes(t.get("genes")) or _f(t.get("nmb_per_patient_tested")) is None or not _keyed(keys, t.get("decision")):
            continue
        key = next((k for k in PROPOSED_TEN_YEAR_P_RX if str(t.get("decision") or "") and k.startswith(str(t.get("decision")))), None)
        if key is None:
            continue
        p = PROPOSED_TEN_YEAR_P_RX[key]
        per = _f(t["nmb_per_patient_tested"])
        return {"value": round(per * p, 2), "inputs": {"net monetary benefit per patient tested (USD)": per,
                                                        "ten-year chance of a prescription": p},
                "source": f"{t.get('label')}: {t.get('printed') or ''}".strip(" :"),
                "assumptions": ["the strategy's average per patient tested, which reports no result by genotype, applied to this "
                                "genotype", f"the ten-year chance of a prescription ({p:g}), derived on labeled treatment-share "
                                "assumptions"]}
    return None


#: the row estimates that are the row's own person-level figure, not a figure shown beside another one (warfarin, E-885; codeine and tramadol for an intermediate metabolizer, E-888)
_PERSON_KINDS = ("warfarin_person", "codeine_tramadol_im", "prs_nearest_age")


def _person_estimate_for(row: dict, mt: dict) -> dict | None:
    """The person-level warfarin estimate (`row_estimates`, kind warfarin_person) when it belongs to this row, else None."""
    from econ.totals import row_estimates as _re
    return next((e for e in mt.get("row_estimates") or () if e.get("kind") in _PERSON_KINDS and _re._applies(e, _re._row_text(row))), None)


#: the Diabetes Prevention Program's lifestyle arm (Knowler 2002, PMID 11832527; 3,234 adults with impaired glucose tolerance, mean age 51, BMI 34, follow-up 2.8 years): diabetes incidence reduced
#: 58% (95% CI 48 to 66) against placebo
_DPP_RRR = (0.58, 0.48, 0.66)


def _mr_lifestyle_entry(row: dict, proj: dict | None, base: dict) -> dict | None:
    """A Mendelian-randomization row about SHBG and type 2 diabetes: the curated scenario assumed that acting removes the WHOLE excess risk (the burden of a lifelong exposure); the one measured effect of
    acting on the outcome is the lifestyle program's 58% reduction (Knowler 2002), so the figure is the scenario's avoided cost and QALY value times that reduction, less the cost of acting (E-890).
    The row keeps its state (assumption_based: a term of the labeled projected total, as before); only its figure and the assumptions behind it change. Carries the MR causal-effect caveat.
    None for any other row."""
    if not proj or str(row.get("kind") or "") != "mr" or "attributable burden over 10 years (USD)" not in (proj.get("inputs") or {}):
        return None
    text = " ".join(str(row.get(k) or "") for k in ("finding", "condition", "label")).lower()
    if "type 2 diabetes" not in text or "shbg" not in text:      # only the SHBG exposure (E-890); every other exposure keeps the scenario's own figure
        return None
    gross = float(proj.get("avoided") or 0) + float(proj.get("qaly_value") or 0)
    cost = float(proj.get("intervention") or 0)
    v, lo, hi = (gross * r - cost for r in _DPP_RRR)
    return {**base, "state": ASSUMPTION_BASED, "projected_value": round(v, 2), "interval_usd": [round(lo, 2), round(hi, 2)],
            "projected_terms": {**proj, "avoided": round(float(proj.get("avoided") or 0) * _DPP_RRR[0], 2), "qaly_value": round(float(proj.get("qaly_value") or 0) * _DPP_RRR[0], 2),
                                "net": round(v, 2),
                                "inputs": {**(proj.get("inputs") or {}), "scenario's avoided cost plus QALY value, if all the excess risk were removed (USD)": round(gross, 2),
                                           "lifestyle program's reduction of diabetes incidence": _DPP_RRR[0], "cost of acting (USD)": round(cost, 2)}},
            "assumptions": ["Estimated: the scenario's figure scaled by the one measured effect of acting, the Diabetes Prevention Program's lifestyle reduction of diabetes incidence "
                            f"({_DPP_RRR[0]:.0%}, 95% CI {_DPP_RRR[1]:.0%} to {_DPP_RRR[2]:.0%}; Knowler 2002, PMID 11832527; interval ${lo:,.0f} to ${hi:,.0f})",
                            "a Mendelian-randomization estimate is the effect of a lifelong difference in the exposure, not of changing it later or of a lifestyle program; applying the program's "
                            "reduction to the excess risk assumes that excess responds as the risk of adults with impaired glucose tolerance did (mean age 51, BMI 34, 2.8 years of follow-up)",
                            "the cost-of-illness row's cost and QALY loss, which carry no derivation for this genotype"],
            "source": "Knowler 2002, PMID 11832527 (the lifestyle program's effect); the MR relative risk and the cost-of-illness row it scales"}


def _names_held_gene(row: dict, h: dict) -> bool:
    """Whether a finding row is the held model's genotype: by its genes, or by a held gene named in its words (a ClinVar finding row
    such as "ALDOB pathogenic (ClinVar, uncertain inheritance)" carries no gene field)."""
    text = str(row.get("finding") or "")
    return bool(_genes(row) & _base_genes(h.get("genes"))) or any(re.search(rf"\b{re.escape(str(g))}\b", text) for g in h.get("genes") or ())


def _held_for(row: dict, mt: dict) -> dict | None:
    """The modeled total's held model (econ.modeled_total.held_rows) for this finding row, or None."""
    return next((h for h in mt.get("held_values") or () if _names_held_gene(row, h)), None)


def held_entry(h: dict, base: dict) -> dict:
    """A held model beside its reason: the base case says it is not clinically supported and why; the scenario is the model's own value
    for a result at birth, in the report's price year, never summed."""
    why = str(h.get("held_reason") or "")
    note = str(h.get("age_note") or "")
    return {**base, "state": HELD, "why": why + (f"; {note}" if note else ""), "sound_text": "Not clinically supported: " + why,
            "projected_value": round(float(h["value_to_person"]), 2), "held_decision": str(h.get("decision") or ""),
            "projected_terms": {"inputs": {"value to the person, a result at birth (USD)": round(float(h["value_to_person"]), 2),
                                           **({"net benefit at full cost (USD)": round(float(h["nmb_full_cost"]), 2)}
                                              if h.get("nmb_full_cost") is not None else {}),
                                           **({"payer cost (USD)": round(float(h["payer_cost"]), 2)} if h.get("payer_cost") is not None else {})}},
            "assumptions": [f"a GenomeLens model the research standard holds out of the engine: {why}"],
            "source": "; ".join(str(s) for s in h.get("sources") or ()), "pointer": ""}


#: What the scenario assumes for a Mendelian-randomization row (E-128): its burden already holds the excess risk, so the assumption is that
#: acting removes all of it, which no study measured
_MR_SCENARIO_ASSUMPTIONS = (
    "the attributable burden ((relative risk - 1) x the 10-year baseline risk x the cost of illness) treated as if acting on the exposure "
    "removed the whole excess risk: the Mendelian-randomization estimate is a lifelong exposure's effect, with no measured effect of changing it",
    "the cost-of-illness row's cost and QALY loss, which carry no derivation for this genotype",
    "the model's marginal-cost share, ten-year midpoint discount and category adherence")


#: The drug each gene's printed source result is about (econ.pathways.pgx.pgx_value_qualification.PRINTED_RESULTS, HV-13): it is shown on a
#: row of THAT drug only, as that drug's own evidence (E-129: the CYP2D6 tricyclic trial is not the codeine row's, the codeine trial not
#: the tricyclic row's)
PRINTED_RESULT_DRUG = {"CYP2D6": "tricyclic", "CYP3A5": "tacrolimus"}


def _own_printed_result(row: dict) -> list[dict]:
    """The source's printed result for this row's own drug, `Published` with its citation, for a row no decision model values (E-129): the
    drug's own evidence in place of another drug's null. Where the gene's printed result (HV-13) is about another drug, the trial of the
    row's own drug's decision is (E-210: the SLCO1B1 simvastatin rows show I-PICC, the trial their verdict cites, which this genome's
    decision models did not run as a measured null for a carrier). [] when the program holds none for this gene and drug."""
    from core import provenance_labels as pl
    from econ.pathways.pgx.pgx_value_qualification import printed_result
    from econ.totals.modeled_total import GENE_DECISIONS, named_decisions, printed_null_shown_values
    drug = _row_drug(row)
    if not drug:
        return []
    for g in sorted(_genes(row)):
        pr = printed_result(g)
        if pr is not None and PRINTED_RESULT_DRUG.get(g, "\0") in drug:
            return [{"label": pl.PUBLISHED, "text": pr.statement, "basis": pr.citation}]
    own = named_decisions(drug) & {k for g in _genes(row) for k in GENE_DECISIONS.get(g, ())}
    return [v for k in sorted(own) for v in printed_null_shown_values(k)]


#: the one-verdict state of an actionable finding no economic model values (econ/qualification/per_finding_reconcile.state_of)
_NO_ANCHOR_STATE = "ACTIONABLE_FINDING_NO_ECONOMIC_ANCHOR"


def _own_tree_value(row: dict) -> list[dict]:
    """The row's own calculated expectation, `Calculated from published data` with what it multiplies, for a PGx row the one verdict calls
    actionable with no economic estimate (the project's rule of 2026-11-29: every calculated value is shown with its provenance label). The
    curated PGx table prices the row as p_rx × p_adr × rrr × the event cost (`health_economics._pgx_findings`) and the reconcile layer
    keeps it out of every total, so no page printed it (the SLCO1B1 simvastatin rows: about $4.22 against a $150 test). The terms are read
    from the table row of the row's own gene and drug, never from its text, and only where that product is the figure the row carries (a
    row whose effect or event cost is not established carries none). The figure is shown beside the verdict, never a projected value, so
    no total, count or headline moves (ruling c); a zero, a not-assessable call and a held model never reach here. [] otherwise."""
    from core import provenance_labels as pl
    from econ.totals.health_economics import _pgx_decision_rows
    if row.get("kind") != "pgx" or _verdict_state(row) != _NO_ANCHOR_STATE:
        return []
    have = _f(row.get("outcome_value"))
    gene, drug = str(row.get("gene") or ""), str(row.get("drug") or "").strip().lower()
    if not have or have <= 0 or not drug:
        return []
    for _g, _info, t in _pgx_decision_rows({gene: {}}):
        if str(t.get("drug") or "").strip().lower() != drug:
            continue
        terms = [_f(t.get(k)) for k in ("p_rx", "p_adr", "rrr", "adr_cost")]
        if any(v is None for v in terms):
            return []
        p_rx, p_adr, rrr, cost = terms
        v = p_rx * p_adr * rrr * cost
        if round(v) != round(have):
            return []          # the row's own figure is not this product (an effect or a cost the row does not claim)
        act = _f(row.get("intervention_cost") or row.get("cost"))
        q = _f(row.get("qaly_gain"))
        cond = str(row.get("condition") or "adverse drug event").replace("_", " ")
        default = row.get("cost_offset_state") == "LABELLED_DEFAULT"
        assumed = "; ".join(x for x in (
            _EFFECT_ASSUMED.get(str(row.get("cea_effect_status") or ""), ""),
            (str(row.get("cost_offset_reason") or "the event cost is a labeled default") if default
             else _COST_ASSUMED.get(str(row.get("cea_parameter_status") or ""), "")),
            _UTILITY_ASSUMED.get(str(row.get("cea_parameter_status") or ""), "")) if x)
        # what was assumed comes from the row's structured statuses; the table's source line is cited only where it does not contradict
        # them (a labeled-default cost: the line still reads "event cost not established"), and the effect's own source always
        src = str(row.get("cea_effect_source") or "") if default else str(t.get("src") or row.get("cea_effect_source") or "")
        return [{"label": pl.CALCULATED_FROM_PUBLISHED,
                 "text": (f"Expected {cond} cost averted: about ${v:,.2f} (p_rx {p_rx:g} × p_adr {p_adr:g} × rrr {rrr:g} × ${cost:,.2f} "
                          f"per event)" + (f", {q:g} QALY" if q else "") + (f", against ${act:,.0f} to act" if act else "")),
                 "basis": ("the program's own decision tree on this row (chance of a prescription × chance of the event × the risk "
                           "reduction from acting × the event cost)" + (f"; assumed: {assumed}" if assumed else "")
                           + (f"; sources: {src.rstrip('.')}" if src else "")
                           + ". No economic model values this finding, so the figure is shown and kept out of every total")}]
    return []


#: what a PGx row's tree assumes, by its qualification's structured statuses (econ.pathways.pgx.pgx_value_qualification), in plain words
_EFFECT_ASSUMED = {
    "NO_ESTIMATE": "no study measured the effect of acting on this result, so the risk reduction is the program's assumption",
    "SURROGATE_OR_PROCESS_ENDPOINT": "the effect was measured only on a laboratory or prescribing endpoint, not on the event",
}
_COST_ASSUMED = {
    "UTILITY_SOURCED_COST_ABSENT": "the event cost has no source on the record",
    "NEITHER_SOURCED": "the event cost has no source on the record",
}
_UTILITY_ASSUMED = {
    "COST_SOURCED_UTILITY_ABSENT": "the QALY gain rests on no sourced utility",
    "NEITHER_SOURCED": "the QALY gain rests on no sourced utility",
}


def _printed_nulls(ds: list) -> list[dict]:
    """Each measured null's printed result (HV-28) for the decisions that value this row; `_decisions_for` keys them by the row's drug, so
    another drug's trial is never among them (E-129)."""
    from econ.totals.modeled_total import printed_null_shown_values
    return [v for d in ds for v in printed_null_shown_values(d.get("decision"))]


def entry_for(row: dict, mt: dict, model: dict | None = None) -> dict:
    """The sound side and the projected side of one uncounted finding. `model` is the engine's own calculation on a refused
    value-of-information row (econ.value_of_information.hypothetical_terms), used when the row carries no curated figure."""
    from econ.totals.health_economics import curated_projection
    why = str(row.get("not_valued_reason") or row.get("econ_exclusion_reason") or "")
    decisions = list(mt.get("decisions") or ())
    ds = _decisions_for(row, decisions)
    proj = curated_projection(row)
    if proj is None and model and _f(model.get("nmb")) is not None:
        proj = {"net": round(float(model["nmb"]), 2), "inputs": {str(x.get("name")): x.get("value") for x in model.get("inputs") or ()},
                "model": True, "defaults_used": list(model.get("defaults_used") or ())}
    base = {"finding": str(row.get("finding") or ""), "gene": str(row.get("gene") or ""), "category": str(row.get("category") or ""),
            "why": why, "label": PROJECTED_LABEL, "projected_value": None, "projected_terms": None, "assumptions": [],
            "source": str(row.get("src") or ""), "pointer": "", "sound_value": None, "sound_text": NOT_COMPUTED}

    def _curated(state, extra_assumptions=()):
        if proj is None:
            held = None if state == COMPUTED_ZERO else _held_for(row, mt)
            if held is not None:          # not "no model yet": GenomeLens has a model of it, held as not clinically supported
                return held_entry(held, base)
            # the drug's own trial, Published (E-129), and the row's own calculated expectation, labeled (never a projected value)
            own = [] if state == COMPUTED_ZERO else _own_printed_result(row) + _own_tree_value(row)
            return {**base, "state": NO_MODEL_YET if state != COMPUTED_ZERO else COMPUTED_ZERO,
                    "pointer": "" if state == COMPUTED_ZERO else "no GenomeLens model of this finding yet; research pending, no number invented",
                    **({"shown_values": own} if own else {})}
        if proj.get("model"):
            return {**base, "state": state, "projected_value": float(proj["net"]), "projected_terms": proj,
                    "assumptions": list(extra_assumptions) + [
                        "the engine's value-of-information calculation on this refused row, with the inputs listed"]
                    + ([f"generic defaults used: {', '.join(proj['defaults_used'])}"] if proj.get("defaults_used") else [])}
        if "attributable burden over 10 years (USD)" in (proj.get("inputs") or {}):
            # a Mendelian-randomization burden carries its chance inside it (E-128); what the scenario assumes is that acting removes it
            return {**base, "state": state, "projected_value": float(proj["net"]), "projected_terms": proj,
                    "assumptions": [*extra_assumptions, *_MR_SCENARIO_ASSUMPTIONS]}
        flagged = re.match(r"\s*(MISATTRIBUTED\b|SOURCE-GENRE MISMATCH)", str(base.get("source") or ""), re.I)
        return {**base, "state": state, "projected_value": float(proj["net"]), "projected_terms": proj,
                "assumptions": list(extra_assumptions) + [
                    "the curated population prevalence used as the chance the outcome arises for this person (the 2026-09-26 audit "
                    "found prevalence a payer quantity, not this person's chance)",
                    "the curated outcome value and QALY gain, which carry no derivation for this genotype",
                    "the model's marginal-cost share, ten-year midpoint discount and category adherence"]
                + (["the curated inputs cite a source the audit flagged as the wrong kind of evidence for them (misattributed, or a different genre "
                    "of study); they stand as UNSOURCED placeholders until the cited paper's own printed figure replaces them"] if flagged else [])}

    if proj is not None and str(row.get("registry_basis") or "") == "hypothetical" and not ds:
        # A HYPOTHETICAL PANEL'S CURATED MODEL IS A HELD MODEL (HV-44): the whole source panel is awareness, not evidence, so its value is
        # shown beside that reason and is never a term of the projected total (the same state as a model held as not clinically supported).
        # NOT WHERE A DECISION MODEL GOVERNS THE GENE (E-130): one verdict per finding, so an OPRM1 panel row keeps the naltrexone trial's
        # measured null (ruling b: the figure it contradicts is not shown) instead of a held $2,446
        _why = ("a hypothetical panel: an awareness finding with no genotype-contingent action, so the panel is not evidence for a value")
        return {**_curated(HELD), "why": _why, "sound_text": "Not clinically supported: " + _why, "held_decision": "",
                "source": str(row.get("curated_source") or row.get("src") or "")}
    if _has(why, _TWICE):
        return {**base, "state": COUNTED_ELSEWHERE, "pointer": "valued under another row of this report; a second figure would count "
                                                                "the same outcome twice"}
    if _has(why, _REPRO) or str(row.get("clinical_state") or "") in ("recessive_carrier", "x_linked_heterozygous_female"):
        return {**base, "state": REPRODUCTIVE, "pointer": "costed per risk in the reproductive rows (a prospective child's value, kept "
                                                           "out of the personal total)"}
    nc = None if ds else _no_change_for(row, mt)
    if nc is not None:
        out = _curated(COMPUTED_ZERO, ["contradicted by the published evidence: the guideline says the genotype does not change care"])
        return {**out, "sound_value": 0.0, "sound_text": "Computed: zero from the published evidence (no change in care)",
                "pointer": str(nc.get("reason") or "")}
    if ds:        # a decision model of this report decides the gene: its row carries the one verdict (econ/per_finding_reconcile)
        if all(str(d.get("status")) in _NULL_STATUSES for d in ds):
            out = _curated(COMPUTED_ZERO, ["contradicted by the published evidence: the decision model measured no effect"])
            shown = _printed_nulls(ds)        # what the zero follows from, Published (HV-28)
            return {**out, "sound_value": 0.0, "sound_text": "Computed: zero from the published evidence (measured null)",
                    "pointer": "; ".join(f"'{d.get('label')}' ({_plain(d.get('status'))})" for d in ds),
                    **({"shown_values": shown} if shown else {})}
        d = next(d for d in ds if str(d.get("status")) not in _NULL_STATUSES)
        return {**base, "state": VALUED_BY_DECISION, "decision": str(d.get("decision") or ""), "decision_status": str(d.get("status")),
                "decision_value": _f(d.get("nmb")),
                "pointer": f"valued by the decision model '{d.get('label')}' ({_plain(d.get('status'))}); that row carries the one figure"}
    cs = _conditionals_for(row, mt)
    if cs:
        from econ.methods.exposure_semantics import PROPOSED_TEN_YEAR_P_RX
        from econ.qualification.per_finding_reconcile import _COND_DRUG
        c = cs[0]
        v = float(c["value_if_context"])
        p = PROPOSED_TEN_YEAR_P_RX.get(_COND_DRUG.get(str(c.get("decision") or ""), ""))
        ctx = str(c.get("context") or "a stated clinical context")
        return {**base, "state": CONDITIONAL, "sound_text": f"Conditional: a value exists only if {ctx}",
                "conditional_value": round(v, 2), "context": ctx,
                "projected_value": (None if p is None else round(v * p, 2)),
                "projected_terms": {"inputs": {"value if the context arises (USD)": v,
                                               **({"ten-year chance of the context": p} if p is not None else {})}},
                "assumptions": ([f"the ten-year chance of a prescription ({p:g}) used as the chance the context arises, derived on "
                                 "labeled treatment-share assumptions"]
                                if p is not None else ["no sourced chance that the context arises, so no expected value"]),
                "source": "; ".join(str(x) for x in c.get("sources") or ()),
                "pointer": f"'{c.get('label')}': {v:,.2f} USD if {ctx}"}
    if _verdict_state(row) == _ZERO_STATE:
        out = _curated(COMPUTED_ZERO, ["contradicted by the published evidence: the guideline says the genotype does not change care"])
        return {**out, "sound_value": 0.0, "sound_text": "Computed: zero from the published evidence (no change in care)"}
    pe = _person_estimate_for(row, mt)
    if pe is not None:
        # ONE VERDICT PER FINDING (E-885): the person-level estimate is the row's figure; the testing-strategy average is context in its basis, never the figure
        if pe["kind"] != "warfarin_person":
            return {**base, "state": PERSON_ESTIMATE, "projected_value": float(pe["value_usd"]), "projected_terms": {"inputs": {"estimate (USD)": float(pe["value_usd"])}},
                    "assumptions": [str(pe["flag"])], "source": str(pe["basis"]).split(" FLAG:")[0], "pointer": ""}
        return {**base, "state": PERSON_ESTIMATE, "projected_value": float(pe["value_usd"]), "projected_terms": {"inputs": {
            "published average per patient starting warfarin, test sunk (USD)": pe["start_value_usd"], "this genotype's share of it (x)": pe["relative_weight"],
            "ten-year chance of a prescription": pe["p_prescription_10y"]}},
                "assumptions": [str(pe["flag"]), "the genotype's gap stratum, measured with a published algorithm for a reference adult"], "source": str(pe["basis"]).split(". Sources: ")[-1].split(". FLAG:")[0]}
    if _has(why, _POPULATION):
        pp = _population_projection(row, mt.get("testing_strategy") or ())
        if pp is not None:
            return {**base, "state": POPULATION_AVERAGE, "projected_value": pp["value"], "projected_terms": {"inputs": pp["inputs"]},
                    "assumptions": pp["assumptions"], "source": pp["source"]}
    if _has(why, _CALL):
        return _curated(CALL_NOT_ESTABLISHED, ["projected only if the genotype call is right; this input cannot establish it"])
    mr = _mr_lifestyle_entry(row, proj, base)
    if mr is not None:
        return mr
    return _curated(ASSUMPTION_BASED)


def _get(o, k, d=None):
    return o.get(k, d) if isinstance(o, dict) else getattr(o, k, d)


def _excluded_shown(row: dict, mt: dict) -> list[dict]:
    """RC2c: the labeled item the evidence total's excluded row of the same finding already carries (a UGT1A1 call on the *80 tag), so the
    projected-value row shows its own figure rather than only the exclusion row; the same item, never a second one."""
    if row.get("shown_values"):                  # a sourced zero registered on the finding's own row (a UGT1A1 intermediate metabolizer's irinotecan row)
        return list(row["shown_values"])
    name = str(row.get("finding") or "").strip().lower()
    for x in mt.get("excluded") or ():
        if x.get("shown_values") and str(x.get("label") or "").strip().lower() == name:
            return list(x["shown_values"])
    return []


#: the key `health_economics.curated_projection` gives the curated population prevalence it multiplies by (D-A-109)
PREVALENCE_INPUT = "chance it arises (curated prevalence)"


def _verdict_says_no_value(why: str) -> bool:
    """Whether a row's own decision verdict says no value is supported: no disease model of its own, evidence insufficient, a guideline that does
    not change care (the reasons `monetization_state.EXCLUSION_STATE` classes as insufficient evidence, no model or no change in care)."""
    from econ.qualification.monetization_state import EXCLUSION_STATE, State
    w = " ".join(str(why or "").lower().split())
    none = {State.EVIDENCE_INSUFFICIENT, State.HYPOTHETICAL_NO_MODEL, State.ZERO_DECISION_DELTA}
    return any(prefix in w for prefix, st in EXCLUSION_STATE if st in none) or "does not change" in w


def sum_split(projected: list[dict]) -> dict[str, dict]:
    """What the projected total rests on, row by row (D-A-103, D-A-109; the coordinator's ruling 2026-12-02: these rows STAY in the calculated total,
    which is labeled calculated and is never the evidence-qualified figure, and the total shows the split). Disjoint, in this order:

    * `no_value_verdict`: rows whose own decision verdict says no value is supported (no disease model, insufficient evidence, no change in care);
    * `population_prevalence`: scenarios whose chance is the curated POPULATION prevalence (a payer quantity, not this person's chance: the 2026-09-26
      audit) because no genotype-specific chance is registered for the row;
    * `person_specific`: everything else, including a scenario that uses the genotype's own chance (`curated_projection`'s `personal_chance`)."""
    out = {k: {"value": 0.0, "n": 0} for k in ("no_value_verdict", "population_prevalence", "person_specific")}
    for e in projected:
        inputs = (e.get("projected_terms") or {}).get("inputs") or {}
        k = ("no_value_verdict" if _verdict_says_no_value(e.get("why")) else
             "population_prevalence" if e.get("state") == ASSUMPTION_BASED and PREVALENCE_INPUT in inputs else "person_specific")
        out[k]["value"] = round(out[k]["value"] + float(e["projected_value"]), 2)
        out[k]["n"] += 1
    return out


def _carried_figure(e: dict) -> dict:
    """The labeled shown value of a duplicate row's own figure, in the words its state gives it (never summed: it is a second name for a decision)."""
    from core import provenance_labels as pl
    from core.format import money
    v = float(e["projected_value"])
    how = {COMPUTED_ZERO: "contradicted by a measured null; never summed", HELD: "a GenomeLens model held as not clinically supported; never summed"}.get(
        e.get("state"), "the same decision's scenario under this name; not summed")
    return {"label": pl.CALCULATED_FROM_PUBLISHED, "basis": "the same decision, listed under a second name with its own scenario inputs",
            "text": f"Also listed as {e.get('finding')}: {money(v)} {how}"}


def one_per_decision(entries: list[dict]) -> list[dict]:
    """Each decision once (E-01 / D-A-113, "each finding once"): entries of one gene in one state that name the same decision (the same
    `pointer`) are two names for it (OPRM1 from the neurochemistry table and from the addiction panel, with two different scenario input sets),
    so the side-by-side table keeps one, the one that cites a source, and lists the other names on it (`also_listed_as`). Entries with no
    decision pointer, or for different drugs of one gene (CYP2D6: codeine against a tricyclic), are different decisions and stay apart."""
    groups: dict[tuple, list[int]] = {}
    for i, e in enumerate(entries):
        gene, ptr = str(e.get("gene") or "").strip().upper(), str(e.get("pointer") or "").strip()
        if gene and ptr:
            groups.setdefault((gene, ptr, e.get("state")), []).append(i)
    drop: set[int] = set()
    out = list(entries)
    for idx in groups.values():
        if len(idx) < 2:
            continue
        keep = next((i for i in idx if str(entries[i].get("source") or "").strip()), idx[0])
        names = [str(entries[i].get("finding") or "") for i in idx if i != keep]
        # THE OTHER NAMES' FIGURES TRAVEL WITH THE ROW (the OPRM1 regression of batch 36: the second name's "$2,446 contradicted by a measured null"
        # vanished from four pages). A figure is never dropped with its duplicate row: it is shown on the kept row, labeled, under its own name.
        carried = [_carried_figure(entries[i]) for i in idx if i != keep and entries[i].get("projected_value") is not None]
        sv = list(entries[keep].get("shown_values") or ()) + carried
        out[keep] = {**entries[keep], "also_listed_as": names, **({"shown_values": sv} if sv else {})}
        drop |= {i for i in idx if i != keep}
    return [e for i, e in enumerate(out) if i not in drop]


def _with_phenotype_estimates(e: dict, r: dict, mt: dict) -> dict:
    """A row that already carries a published figure (a trial's measured difference) still gets its person-level phenotype value beside it, first (E-893)."""
    from econ.totals.row_estimates import PHENOTYPE_KINDS, shown_for
    extra = [x for x in shown_for(r, mt.get("row_estimates"), None) if x.get("estimate") in PHENOTYPE_KINDS]
    if extra and e.get("state") in (NO_MODEL_YET, COMPUTED_ZERO, HELD):
        return {**e, "shown_values": extra + [x for x in e.get("shown_values") or () if x not in extra]}
    return e


def _roh_family_planning_keys(projected: list[dict]) -> dict:
    """THE ROH-ADJUSTED FAMILY-PLANNING VALUE (owner, 2026-12-13): a hypothetical, conditional row that is a term of the calculated total and of no other. Named in the total when it is present, so the
    basis is true; {} when it is not, so a total without it is the total it was."""
    fp = [e for e in projected if e.get("model_key") == "roh_family_planning"]
    if not fp:
        return {}
    return {"roh_family_planning": round(sum(e["projected_value"] for e in fp), 2),
            "basis_roh_family_planning": ("includes the ROH-adjusted family-planning value, a hypothetical figure conditional on a couple's own kinship equaling this genome's long-run F_ROH; "
                                          "it is added to this calculated total only, never to the engine total")}


def _with_drug_action_values(entries: list[dict], mt: dict, economics_result: dict | None) -> list[dict]:
    """A drug-response finding the evidence rules withhold, priced as acting against not acting (`econ.research.drug_action_econ`); it enters this
    calculated total only. A failure is logged and leaves the entries as they were."""
    try:
        from econ.research.drug_action_econ import drug_action_entries
        return drug_action_entries(entries, mt, economics_result)
    except Exception as exc:  # a research model must not stop the total from building
        logging.getLogger(__name__).warning("drug-action values failed (%s: %s); the findings stay as they were", type(exc).__name__, exc)
        return entries


def _civic_drug_action_keys(projected: list[dict]) -> dict:
    """THE CIVIC DRUG-RESPONSE EXPECTED VALUES: each is a conditional genome value times a cited chance of the cancer, a term of the calculated total and of no engine total. Named in the total when
    one is present, so the basis is true; {} when none is, so a total without them is the total it was."""
    cv = [e for e in projected if e.get("model_key") == "civic_drug_action"]
    if not cv:
        return {}
    return {"civic_drug_action": round(sum(e["projected_value"] for e in cv), 2),
            "basis_civic_drug_action": ("includes the expected value of acting on a drug-response finding in CIViC, a conditional value times a cited chance of the cancer; "
                                        "it is added to this calculated total only, never to the engine total")}


def projected_values(economics_result: dict | None, modeled_total: dict | None, findings=None, extra_entries=None) -> dict:
    """Every uncounted finding with its two sides, and the projected personal total.

    `findings` is the payload's finding list (report.payload.FindingEconomics, every source: the curated table, the parametric
    rows, the personal sheet's refusals, the unvalued findings); each one not monetized gets an entry, with the curated row's
    figures where the finding has one. Without it, the curated table's uncounted rows are used. `extra_entries` are entries built
    elsewhere in this vocabulary (the read-level scans, econ/pathways/read_scan_value.py, decision D-041), shown and summed by the
    same rule as every other entry."""
    mt = modeled_total or {}
    curated = {}
    for r in (economics_result or {}).get("findings_with_economics") or ():
        curated.setdefault(str(r.get("finding") or "").strip().lower(), r)
    if findings is None:
        # a curated row with a placeholder figure that the evidence total excluded (an actionable PGx phenotype with no economic anchor) is uncounted too: it
        # gets its entry, as it does on the report's path, so its labeled estimate shows beside it (E-893)
        _excl = {str(x.get("label") or "").strip().lower() for x in (mt.get("excluded") or ())}
        todo = [(r, None) for k, r in curated.items() if not _f(r.get("outcome_value")) or k in _excl]
    else:
        todo = []
        for f in findings:
            if _get(f, "is_monetized"):
                continue
            name = str(_get(f, "display_name") or _get(f, "finding_id") or "")
            cr = curated.get(name.strip().lower())
            row = dict(cr or {})
            row.setdefault("finding", name)
            if not row.get("gene"):
                row["gene"] = _get(f, "gene") or ""
            if not row.get("zygosity") and _get(f, "zygosity"):
                row["zygosity"] = _get(f, "zygosity")          # the call's copy number, so a rare-disease row reads it (E-23)
            if not (row.get("not_valued_reason") or row.get("econ_exclusion_reason")):
                row["not_valued_reason"] = _get(f, "reason_not_monetized") or ""
            row.setdefault("category", _get(f, "category") or "")
            todo.append((row, _get(f, "hypothetical")))
    seen, entries = set(), []
    for r, model in todo:
        k = str(r.get("finding") or "").strip().lower()
        if k in seen:
            continue
        seen.add(k)
        e = entry_for(r, mt, model)
        if not e.get("shown_values") and e.get("state") in (NO_MODEL_YET, COMPUTED_ZERO, HELD) and (
                e.get("projected_value") is None or e.get("state") in (COMPUTED_ZERO, HELD)):
            # RC2: a labeled estimate where the row would otherwise carry no figure, beside its verdict, never summed
            from econ.totals.row_estimates import shown_for
            # the gene's own published estimate first, the exclusion row's generic default beside it as context (D-A-102: the generic default
            # won the `or`, so the PRSS1 and GP9 estimates were computed and never shown)
            own_est = shown_for(r, mt.get("row_estimates"), _f(mt.get("wtp")))
            generic = _excluded_shown(r, mt)
            est = own_est + [g for g in generic if g not in own_est] if own_est else generic
            if est:
                e = {**e, "shown_values": est}
        else:
            e = _with_phenotype_estimates(e, r, mt)
        entries.append(e)
    # A HELD MODEL WITH NO FINDING ROW OF ITS OWN gets one, so it is shown once: the genotype reached no other row of the report
    shown = {e.get("held_decision") for e in entries if e.get("state") == HELD}
    for h in mt.get("held_values") or ():
        if h.get("decision") in shown or any(_names_held_gene(e, h) for e in entries):
            continue
        cond = str(h.get("label") or "").split(":")[0]
        entries.append(held_entry(h, {"finding": f"{cond} ({', '.join(h.get('genes') or ())})", "gene": "/".join(h.get("genes") or ()),
                                      "category": "Pediatric condition", "why": "", "label": PROJECTED_LABEL, "projected_value": None,
                                      "projected_terms": None, "assumptions": [], "source": "", "pointer": "", "sound_value": None,
                                      "sound_text": NOT_COMPUTED}))
    for e in extra_entries or ():
        if e.get("state") not in STATES:
            raise ValueError(f"projected-value entry {e.get('finding')!r} has state {e.get('state')!r}, not one of STATES")
        entries.append(dict(e))
    entries = _with_drug_action_values(entries, mt, economics_result)
    entries = one_per_decision(entries)
    ev = _f(mt.get("evidence_supported_value")) or 0.0
    research = _f(mt.get("research_value")) or 0.0
    # SUMMED: findings projected on their own curated assumptions, and conditional values weighted by a sourced chance. NOT summed
    # (final audit, finding M2): a population average (the artifacts say such averages are never added to any total) and a value
    # whose genotype call is not established (one placeholder was 99% of a total on three cohort genomes). Both stay on their rows.
    projected = [e for e in entries if e["projected_value"] is not None and e["state"] in (ASSUMPTION_BASED, CONDITIONAL)]
    a = round(sum(e["projected_value"] for e in projected), 2)
    total = round(ev + research + a, 2)
    asm = mt.get("assessment") or {}
    # THE VALUE OF INFORMATION USING ESTIMATED VALUES (L11, 2026-12-02; the project's "estimate, don't refuse"): the evidence rule says the model's value
    # of information is not established when no finding carries a priced value, and it stays so. Beside it, the same quantity computed with the
    # calculated total in place of the missing priced values, less the test price this analysis charges (0 where the sequencing is sunk). Labeled
    # estimated and not established, and in no total.
    charged = _f(mt.get("test_cost_charged")) or 0.0
    voi_est = {"value": round(total - charged, 2), "calculated_total": total, "test_price_charged": round(charged, 2), "established": False}
    return {"label": PROJECTED_LABEL, "entries": entries, "n_entries": len(entries),
            "assessment_state": str(asm.get("state") or ""), "assessment_sentence": str(asm.get("sentence") or ""),
            "total": {"value": total, "evidence_supported": round(ev, 2), "research_rows": round(research, 2),
                      "projected_findings": a, "n_projected_findings": len(projected), "of_which": sum_split(projected),
                      "share_on_assumptions": (None if not total else round((research + a) / total, 4)),
                      "basis": ("evidence-supported value + the decision models' research rows + each projected finding once "
                                "(a conditional value times the sourced chance its context arises); population averages and values whose "
                                "genotype call is not established are shown per finding and not summed; measured nulls and "
                                "guideline no-change findings stay zero; findings "
                                "valued by a decision model or under another row add nothing; reproductive and payer values are "
                                "excluded"),
                      "not_the_headline": True, "voi_using_estimates": voi_est,
                      **_roh_family_planning_keys(projected), **_civic_drug_action_keys(projected)}}


# ── how a professional appraisal reports it (project, 2026-10-21: "is there a way that professionals have this formatted") ──
# An HTA results table: the base case from the published evidence beside a scenario on stated assumptions, each figure graded by the
# quality of its inputs, each assumption numbered in a log with its likely effect on the value (the "impact on the result" column of
# an assessment group's critique). The grades and effects below are this engine's own, stated per state and per assumption.

#: the quality of the inputs behind each side, by state
INPUT_QUALITY = {
    COMPUTED_ZERO: ("Published evidence", "The evidence supports no incremental benefit, so none is projected"),
    VALUED_BY_DECISION: ("Decision model", "Decision model"),
    ASSUMPTION_BASED: ("Not estimable", "Placeholder estimate (assumption)"),
    CALL_NOT_ESTABLISHED: ("Not estimable", "Placeholder estimate, conditional on an unconfirmed call"),
    POPULATION_AVERAGE: ("Not estimable", "Published population average, applied to this genotype"),
    PERSON_ESTIMATE: ("Estimated from stratified trials", "Published average allocated to this genotype by stratified trial results"),
    COUNTED_ELSEWHERE: ("Counted under another row", "Not repeated"),
    CONDITIONAL: ("Conditional on a clinical context", "Conditional value times the chance its context arises"),
    REPRODUCTIVE: ("Separate arm", "Reproductive table"),
    NO_MODEL_YET: ("Not estimable", "No model yet"),
    HELD: ("Held: not clinically supported", "GenomeLens model, held"),
}

#: the ROH-adjusted family-planning row's own state label (owner, 2026-12-13): it is hypothetical, not a placeholder; no other row's label changes
ROH_FAMILY_PLANNING_KEY = "roh_family_planning"
HYPOTHETICAL_BASED_ON_ASSUMPTIONS = "Hypothetical, based on assumptions"


def input_quality(e: dict) -> tuple[str, str]:
    """`INPUT_QUALITY` for an entry's state, except that the ROH-adjusted family-planning row reads "Hypothetical, based on assumptions" in place of the generic assumption-based label."""
    state = str(e.get("state") or "")
    if state == ASSUMPTION_BASED and e.get("model_key") == ROH_FAMILY_PLANNING_KEY:
        return (INPUT_QUALITY[state][0], HYPOTHETICAL_BASED_ON_ASSUMPTIONS)
    return INPUT_QUALITY.get(state, ("", ""))


#: (words in the assumption, its likely effect on the value); first match wins
_EFFECTS = (
    (("contradicted by the published evidence",), "Overstates: the evidence measured no effect or no change in care"),
    (("removed the whole excess risk",), "Overstates: no measured effect of changing a lifelong exposure, so removing all of it is an upper bound"),
    (("genotype call is right",), "Overstates if the call is wrong"),
    (("list price", "upper bound"), "Overstates: list price is an upper bound on what a payer pays"),
    (("full penetrance assumed",), "Overstates where penetrance is incomplete"),
    (("marginal-cost share",), "Lowers the figure: marginal cost only, discounted and adherence-adjusted"),
    (("early identification", "identifying an affected", "full lifetime cost"), "Understates the condition's full lifetime cost"),
    (("curated population prevalence",), "Direction unknown: a population share stands in for this person's chance"),
    (("no derivation", "placeholder"), "Direction unknown: an order-of-magnitude constant"),
    (("applied to this genotype",), "Direction unknown: an average over all genotypes"),
    (("ten-year chance of a prescription",), "Direction unknown: derived from 4- and 5-year anchors"),
    (("ancestry",), "Direction unknown: partner carrier frequency varies more than tenfold by ancestry"),
    (("converted",), "Direction unknown: a foreign price at an assumed exchange rate"),
    (("found no us lifetime",), "Direction unknown: another country's care and prices stand in for a US cost"),
    (("personal social services",), "Overstates for a US payer: it counts social care a payer does not bear, and discounts less"),
    (("screened cohort's figure is used",), "Understates against the unscreened cohort, which costs more in total"),
    (("95% credibility intervals",), "Spread, not bias: the paper's own intervals, not combined"),
    (("no qaly loss is stated",), "Understates the value: the health loss is left out and only the cost is counted"),
    (("81403",), "Direction unknown: a tier code priced as a known-variant test"),
    (("penetrance midpoint",), "Direction unknown: the midpoint of the registered range"),
    (("generic 1 in 100", "fallback", "used because none is registered"), "Direction unknown: a fallback frequency"),
    (("assumption-tier",), "Direction unknown: an uncited health term"),
    (("inheritance is not declared",), "Direction unknown: transmission only, no condition model"),
    (("holds out of the engine",), "Direction unknown: the reason it is held names the inputs that decide it"),
    # the read-level scans (decision D-041, econ/pathways/read_scan_value.py)
    (("coronary risk enhancer",), "Direction unknown: a clone's hazard ratio stands in for a top-fifth polygenic score's"),
    (("no guideline names",), "Overstates if no clinician acts on the finding"),
    (("prospective child's value",), "Not in the personal total: a different beneficiary"),
    (("no sourced chance that the context arises",), "Not summed: no sourced chance that the context arises"),
    (("only unbiased exposed cohort",), "Direction unknown: ten preterm infants stand in for an adult; family series put it near 1.0"),
    (("one cochlear implant",), "Understates: processor upgrades, a second implant and the time before implantation are left out"),
    (("credited with its full effect",), "Overstates where the drug is still needed (resistant infections)"),
    (("chance of an aminoglycoside",), "Direction unknown: 2012 discharges carried forward by a later decline"),
    (("registry penetrance",), "Overstates: registry carriers come from affected families"),
    (("effect of not smoking",), "Direction unknown: an association, and the effect of quitting is unmeasured"),
    (("vision loss assumed lifelong",), "Direction unknown: onset assumed now, and the health-care cost is left out"),
    (("share of the lifetime risk that begins after",), "Lowers the figure: only the risk left at this age is counted"),
    (("cohorts are adults already diagnosed",), "Overstates for a carrier found by sequencing"),
    (("pacing strategy from one propensity-adjusted",), "Direction unknown: one observational registry"),
    (("qalys lost per sudden death",), "Direction unknown: the QALYs are a lower bound, and follow-up tests are not priced"),
    (("icer's model of diagnosed patients",), "Direction unknown: a draft model of diagnosed patients"),
    (("midpoints of genereviews",), "Direction unknown: midpoints of published ranges and one population norm"),
    (("use testing from belgian", "use of testing transferred"), "Direction unknown: European carriers' choices transferred to the US"),
    (("priced at ivf with pgt-m",), "Direction unknown: the costlier procedure for everyone who acts, but a procedure assumed never to fail"),
    (("price year is not printed", "price year not printed"), "Direction unknown: an assumed price year"),
    (("transferred from huntington disease",), "Direction unknown: another condition's course and costs"),
    (("agg count is unknown",), "Direction unknown: the middle AGG column"),
    (("a median yearly cost",), "Understates the cost (medians), with a normal life expectancy assumed"),
    (("assumption stated for this run",), "Direction unknown: an age stated for the run, not observed"),
    (("age not observed",), "Direction unknown: an assumed age"),
    (("sex not observed",), "Direction unknown: the male and female figures averaged"),
)


def assumption_effect(text: str) -> str:
    t = str(text or "").lower()
    return next((eff for words, eff in _EFFECTS if any(w in t for w in words)), "Not stated")


# ── THE COHORT VIEW'S DECLINED ROWS TAKE THEIR FIGURE FROM THIS TABLE (E-133, 2026-11-30) ──────────────────────────────────────────
# The cohort view lists each finding it declines with what the curated model gives ONE person (HV-65), "the same figure as the personal
# projected table". It decided that figure with `entry_for(row, {})`, an EMPTY modeled total, because the cohort view is built before the
# decision models run: with no decision rows a finding the report values by its decision model, or whose decision model measured a null,
# never reached VALUED_BY_DECISION or COMPUTED_ZERO there, and the cohort list printed the curated figure the personal table withholds
# (133 rows in 49 of the 50 audit genomes: Lynch, BRCA2 and polygenic rows valued by decision; vitamin D, MTHFR, COMT, CYP3A5, OPRM1 and
# others at a measured or guideline zero). The figure is now attached where the report's own projected entries exist, from the entry of
# the same finding, by one rule.

def declined_figure(entry: dict | None) -> dict:
    """The per-person figure a declined cohort row shows, from the report's projected entry of the same finding, or {} where that entry
    prints none: no entry, no projected value, a computed zero (a measured null or a guideline no-change row: the evidence contradicts the
    curated figure, ruling b) or a pointer (valued by a decision model, under another row, or as a reproductive risk: a second figure would
    be wrong). A CONDITIONAL entry gets none either: its figure is a value-if-context times the context's chance, which "on the curated
    model" does not describe, and the rows that reach it (CYP2C19 rapid and ultrarapid clopidogrel) carry a verdict that disagrees with it
    (E-132, open). Labeled, never scaled across the membership, in no cohort figure (ruling c)."""
    from core import provenance_labels as _pl
    if not entry or entry.get("projected_value") is None or entry.get("state") in (COMPUTED_ZERO, CONDITIONAL, *POINTER_STATES):
        return {}
    net = float(entry["projected_value"])
    _held = {HELD: "held as not clinically supported; ", CALL_NOT_ESTABLISHED: "only if the genotype call is right; "}.get(entry.get("state"), "")
    return {"per_person_value": net, "shown_values": [{
        "label": _pl.CALCULATED_FROM_PUBLISHED,
        "basis": (f"the curated per-finding model for one person, as the personal projected table computes it; {_held}not clinically "
                  "supported, not scaled to the cohort, in no cohort figure"),
        "text": f"Per person, on the curated model: about {'-' if net < 0 else ''}${abs(net):,.0f} net"}]}


def with_declined_figures(cohort: dict | None, entries) -> dict:
    """A copy of a cohort view (`payer_impact`) whose declined rows carry the figure `declined_figure` gives the projected entry of the same
    finding (matched by name, case and outer spaces ignored), and nothing else; the input is not changed and no cohort figure moves."""
    cohort = dict(cohort or {})
    corr = cohort.get("correction")
    if not isinstance(corr, dict) or not corr.get("excluded_not_valued"):
        return cohort
    by_name = {str(e.get("finding") or "").strip().lower(): e for e in entries or ()}
    rows = []
    for r in corr["excluded_not_valued"]:
        row = {k: v for k, v in r.items() if k not in ("per_person_value", "shown_values")}
        rows.append({**row, **declined_figure(by_name.get(str(r.get("finding") or "").strip().lower()))})
    cohort["correction"] = {**corr, "excluded_not_valued": rows}
    return cohort
