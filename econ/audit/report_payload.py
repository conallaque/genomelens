# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""An economic payload builder used by tests and tools only; the report's payload is `report/payload.py::build_report_payload`.

ONE RULE, AND IT IS THE POINT OF THIS MODULE. Every quantity a reader of
`report/econ_report.py` sees is computed HERE, by the engine, and the renderer only formats it. A figure on
the page and the same figure in this dict cannot disagree, because there is
only one of them. `tests/unit/test_econ_report.py` enforces it by scanning
the rendered HTML for dollar amounts and requiring each to appear as a value
in this payload.

That rule exists because the old report did compute: it summed, ranked and
rounded inside the renderer, so a total on page one and the pathway rows on
page four could drift apart without anything failing. The economics engine is
now strict enough that a second, looser arithmetic layer in the presentation
would be the weakest link in the chain.

WHAT THE FIVE QUANTITIES ARE. They are different questions, not one number at
different precisions, and the report's whole information architecture rests on
keeping them apart:

    conditional payoff        what supported findings could be worth IF the
                              relevant circumstance occurs. Not present value.
    genome-attributable       value with the genome minus value under
                              observed standard care without it. THE headline
                              for "what is this genome worth".
    replacement testing       future assays a reusable result may displace.
                              Accrues to the payer, not the patient.
    total management value    what correct treatment is worth however it was
                              reached. Context. Never a genome figure.
    current realized          value already banked. Zero until a trigger fires.
"""

from __future__ import annotations

# Restructure Phase 5: `econ.report_payload` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402

if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.report_payload"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "report_payload", _sys.modules[__name__])

from dataclasses import dataclass, field
from typing import Any

from econ.parameters.params import wtp_text as _wtp_text


@dataclass(frozen=True)
class EconReportPayload:
    """Everything the renderer may display, and nothing it may recompute."""

    headline: dict
    quantities: list[dict]
    mechanism_map: list[dict]
    top_findings: list[dict]
    reconciliation: dict
    pgx: list[dict]
    reproductive: dict
    individual_health: list[dict]
    genome_bloodwork: dict
    replacement: list[dict]
    cascade: list[dict]
    diagnostic: dict
    expected_future: list[dict]
    frontier: list[dict]
    methods: dict
    ledger_rows: list[dict]
    decision_analysis: dict = field(default_factory=dict)
    """Decision-level economics: action value, information value, and what
    obtaining further information would be worth. Separate from the mechanism
    map because it answers a different question -- not "where does value come
    from" but "what was decided, and what did knowing change"."""
    money_index: set = field(default_factory=set)
    """Every monetary value in the payload, for the renderer-purity test."""


def _collect_money(obj: Any, out: set) -> None:
    """Walk the payload and record every numeric value.

    Used by the purity test: any dollar figure in the HTML must be here.
    """
    if isinstance(obj, dict):
        for v in obj.values():
            _collect_money(v, out)
    elif isinstance(obj, (list, tuple, set)):
        for v in obj:
            _collect_money(v, out)
    elif isinstance(obj, (int, float)) and not isinstance(obj, bool):
        out.add(round(float(obj), 2))


def _decision_analysis(pgx_phenotypes=None, *, sex=None,
                       baseline_ferritin=None) -> dict:
    """Assemble the decision layer, and let it refuse where it must."""
    from econ.decisions.decision_registry import all_decisions
    from econ.qualification.value_kind import by_kind

    decisions = all_decisions(pgx_phenotypes=pgx_phenotypes, sex=sex,
                              baseline_ferritin=baseline_ferritin)
    claims = [c for d in decisions for c in d.claims()]
    kinds = by_kind(claims)

    candidates = [{**c.as_dict(), "decision": d.decision_name}
                  for d in decisions for c in d.candidate_information]
    priced = [d for d in decisions if d.action_value is not None]
    informative = [d for d in decisions
                   if d.valuation.joint_information_value not in (None, 0.0)]
    return {
        "decisions": [d.as_dict() for d in decisions],
        "by_kind": kinds,
        "n_decisions": len(decisions),
        "n_priced": len(priced),
        "n_information_value_positive": len(informative),
        "candidate_information": candidates,
        "n_candidates": len(candidates),
        "n_evsi_estimable": sum(1 for c in candidates if c["evsi"] is not None),
        "additivity_note": (
            "Action value and information value for the same decision describe "
            "the same dollars -- the benefit of acting, and the benefit of "
            "having known to act. They are shown side by side and are never "
            "added. Quantities are subtotalled by kind for the same reason."),
        "why_no_evsi": (
            "No pathway currently supports an expected value of sample "
            "information. Two inputs are missing and neither is a computation "
            "problem: no distribution exists for any measurement not yet taken, "
            "and the action models that would carry it book an action's benefit "
            "without its cost. Each candidate below names which applies."),
    }


_CONSEQUENCE = {
    "cyp2c19_clopidogrel":
        ("Reduced CYP2C19 activity lowers how much clopidogrel is "
         "converted to its active form, leaving platelets less "
         "inhibited after a stent or heart attack.",
         "Use an alternative antiplatelet -- ticagrelor or prasugrel -- "
         "rather than clopidogrel."),
    "dpyd_fluoropyrimidine":
        ("Reduced DPD activity can substantially increase "
         "fluoropyrimidine toxicity risk.",
         "Genotype-guided dose reduction or alternative therapy."),
    "tpmt_nudt15_thiopurine":
        ("Reduced thiopurine methylation raises the risk of severe "
         "myelosuppression at standard doses.",
         "Reduce the starting dose, or choose another immunosuppressant."),
    "hla_b_5701_abacavir":
        ("Carrying HLA-B*57:01 makes a serious abacavir "
         "hypersensitivity reaction likely.",
         "Avoid abacavir entirely; the label directs screening first."),
}


def _consequence(a):
    """The card's two sentences. A NEGATIVE PAYOFF SAYS WHY: the guideline
    action is still the one named, and its net monetary benefit falls
    below zero when the switch costs more than it averts at the
    threshold -- which a reader would otherwise take for an error."""
    cons, act = _CONSEQUENCE.get(a.pathway, ("", ""))
    if a.payoff_if_triggered is not None and a.payoff_if_triggered < 0:
        act = (f"{act} At its sourced inputs this costs more than it saves "
               f"at {_wtp_text()} per QALY -- the alternative drug's price "
               f"exceeds the events it averts -- so its value is "
               f"negative.").strip()
    return cons, act


def _headline(rec: dict, da: dict) -> dict:
    """The headline figures, with the action and information totals kept apart (never added)."""
    _kinds = da["by_kind"]
    headline = {
        "conditional_payoff": rec["headline_conditional_payoff"],
        # ── named quantities, because one number cannot carry them ─────────
        # "Your genome is worth $X" requires adding an action's benefit to the
        # value of having known to take it, and those are the same dollars.
        # What follows is several figures that are each additive internally and
        # never across, with the two separate-beneficiary arms named rather
        # than folded in.
        "modelled_actionable_health_economic_value":
            _kinds["action_value"]["total"],
        "incremental_value_of_genomic_information":
            _kinds["information_value"]["total"],
        "incremental_value_of_laboratory_information": None,
        "laboratory_information_status": (
            "no laboratory value enters a priced decision in this run"),
        "additional_information_opportunities_with_positive_net_value":
            sum(1 for c in da["candidate_information"]
                if (c["net_information_value"] or 0) > 0),
        "n_candidate_measurements_examined": da["n_candidates"],
        "family_and_reproductive_value": "reported separately",
        "future_option_value": "reported separately",
        "decision_value_additivity": (
            "The action figure and the genomic-information figure describe the "
            "same dollars for any decision the genome changed, so they are "
            "shown separately and are never added."),
        "reconciles": rec["reconciles"],
        "n_contributing": rec["n_included"],
        "n_excluded": rec["n_excluded"],
        "n_arms": len([a for a in rec["arms"].values() if a["subtotal"]]),
        "qualifier": (
            "Modeled potential economic benefit across supported findings if "
            "the relevant medication, reproductive, or clinical "
            "circumstances occur. Not all identified value is expected to be "
            "realized, and it does not all accrue to the same person."),
    }
    return headline


def _quantities(rec: dict, gav, headline: dict) -> list[dict]:
    """The six labeled quantity rows, from the conditional payoff to the unresolved count."""
    from econ.audit.attribution_model import ATTRIBUTIONS

    attributable_ranges = {
        a.pathway: a.attributable_range for a in ATTRIBUTIONS.values()
        if a.attributable_range}
    quantities = [
        {"label": "Potential economic value identified",
         "technical": "conditional payoff if triggered",
         "value": rec["headline_conditional_payoff"],
         "kind": "money", "emphasis": "hero",
         "note": f"across {rec['n_included']} supported findings in "
                 f"{headline['n_arms']} beneficiary arms"},
        {"label": "Expected future genomic health value",
         "technical": "genome-attributable expected present value, "
                      "individual arm",
         "value": gav.total_genome_attributable, "kind": "money",
         "emphasis": "primary",
         "note": "lower-bound scenario; see the range below"},
        {"label": "Future testing potentially avoided",
         "technical": "replacement-testing expected value, payer arm",
         "value": gav.replacement_testing, "kind": "money",
         "emphasis": "primary",
         "modeled": gav.replacement_testing_modelled,
         "note": ("a modeled zero: at the booked uptake standard care orders "
                  "no reactive test, so none is avoided"
                  if gav.replacement_testing == 0
                  and gav.replacement_testing_modelled
                  else "accrues to the payer, not to you")},
        {"label": "Total management value modeled",
         "technical": "value of correct treatment however reached",
         "value": gav.total_management_value, "kind": "money",
         "emphasis": "secondary",
         "note": "context only \u2014 NOT included in the genomic figure"},
        {"label": "Current realized value",
         "technical": "value already banked",
         "value": 0.0, "kind": "money", "emphasis": "secondary",
         "note": "nothing has been triggered yet"},
        {"label": "Unresolved economic opportunities",
         "technical": "pathways blocked on a named parameter",
         "value": len(gav.unresolved), "kind": "count",
         "emphasis": "secondary",
         "note": "each names the evidence that would unlock it"},
    ]
    return quantities


def _mechanism_map(led) -> list[dict]:
    """One row per mechanism: its beneficiary, figure and status (conditional, expected or none)."""
    from econ.qualification.value_mechanism import ValueMechanism

    mechanism_map = []
    for m in ValueMechanism:
        arm_rows = [r for r in led.rows if r.mechanism is m]
        if not arm_rows:
            mechanism_map.append({
                "mechanism": m.value, "beneficiary": m.beneficiary,
                "value": None, "status": "Not currently modeled",
                "n": 0})
            continue
        payoff = round(sum(r.payoff_if_triggered or 0.0 for r in arm_rows
                           if r.expected_present_value is None), 2)
        expected = round(sum(r.expected_present_value or 0.0
                             for r in arm_rows), 2)
        if payoff:
            status, val = "Conditional", payoff
        elif expected:
            status, val = "Expected value", expected
        elif any(r.blocked_reason for r in arm_rows):
            status, val = "Attribution unresolved", None
        else:
            status, val = "No qualifying pathway", None
        mechanism_map.append({
            "mechanism": m.value, "beneficiary": m.beneficiary,
            "value": val, "status": status, "n": len(arm_rows)})
    return mechanism_map


def _top_findings() -> list[dict]:
    """One card per PGx attribution, on the individual arm, the highest value if triggered first."""
    from econ.audit.attribution_model import ATTRIBUTIONS
    from econ.research.pgx_triggers import COUNTERFACTUALS

    top_findings = []
    for a in ATTRIBUTIONS.values():
        cf = COUNTERFACTUALS[a.pathway]
        # the INDIVIDUAL arm's figure: these cards sit under a headline
        # labeled "individual arm", and the payer's avoided assay is
        # reported separately in its own arm
        rng = a.health_range
        cons, act = _consequence(a)
        top_findings.append({
            "gene": a.gene, "drug": a.drug,
            "headline_value": a.payoff_if_triggered,
            "value_label": "value if triggered",
            "consequence": cons, "action": act,
            "applies_when": f"{a.drug} treatment is considered",
            "expected_value": a.bookable_health_increment,
            "attributable_low": rng[0] if rng else None,
            "attributable_high": rng[1] if rng else None,
            "realization": ("Expected value modeled" if rng
                            else "Conditional -- trigger unresolved"),
            "evidence": cf.guideline_source.split(",")[0],
            # NO PATHWAY MAY DECLARE ITSELF VERIFIED. This read
            # `substitution_valid or a.pathway == "dpyd_fluoropyrimidine"`,
            # which hardcoded the single gene the genotyping layer never
            # evaluates -- DPYD is absent from `pgx.core.GENES`, so
            # `analyze_pgx` never calls it -- to render as identity-verified,
            # overriding its own `substitution_valid=False`. A per-pathway
            # exemption from an identity check is the check failing.
            "identity": "verified" if a.substitution_valid else "tag proxy",
            "trigger_probability": a.trigger.trigger_probability,
            "included_in_headline": rng is None,
        })
    top_findings.sort(key=lambda f: -(f["headline_value"] or 0))
    return top_findings


def _pgx_detail() -> list[dict]:
    """Per PGx attribution: trigger, uptake, counterfactual, substitution and replacement detail."""
    from econ.audit.attribution_model import ATTRIBUTIONS
    from econ.research.pgx_triggers import COUNTERFACTUALS

    pgx = []
    for a in ATTRIBUTIONS.values():
        cf = COUNTERFACTUALS[a.pathway]
        u = a.uptake
        rng = a.health_range
        cons, act = _consequence(a)
        pgx.append({
            "gene": a.gene, "drug": a.drug, "cpt": a.avoided_test_cpt,
            "consequence": cons, "management": act,
            "payoff": a.payoff_if_triggered,
            "total_management": a.total_management_value,
            "attributable_low": rng[0] if rng else None,
            "attributable_high": rng[1] if rng else None,
            "attributable_floor": a.bookable_health_increment,
            "trigger": f"{a.trigger.clinical_event} -> "
                       f"{a.trigger.drug_or_action}",
            "trigger_probability": a.trigger.trigger_probability,
            "trigger_unresolved": list(a.trigger.unresolved_links),
            "uptake_low": u.low, "uptake_high": u.high,
            "uptake_point": u.point,
            "acted_on": a.action_given_tested,
            "counterfactual": cf.incremental_health_reason,
            "jurisdiction": cf.guideline_jurisdiction,
            "jurisdiction_ok": cf.jurisdiction_matches,
            "guideline_quote": cf.guideline_quote,
            "uptake_source": cf.real_world_uptake.source,
            "substitutable": a.substitution_valid,
            "substitution_note": a.substitution_note,
            "replacement_value": a.replacement_value(u.high),
            "replacement_disposition": a.replacement_disposition,
            "test_cost": a.avoided_test_cost,
            "caveat": a.booked_uptake_caveat,
            "delay_note": a.delay_note,
        })
    return pgx


def _reproductive() -> dict:
    """The CFTR carrier finding's reproductive value, or why there is no total and its breakeven."""
    from econ.pathways.reproductive.reproductive_value import value_carrier_findings

    rv = value_carrier_findings(["CFTR"])
    reproductive = {
        # None when the averting cost is unsourced. The payload carries the
        # None rather than substituting a figure, and carries the reason and
        # the breakeven beside it so the page has something true to print.
        "total": (None if rv["total_nmb"] is None
                  else round(rv["total_nmb"], 2)),
        "why_no_total": rv.get("why_no_total", ""),
        "gross_benefit": rv.get("gross_benefit"),
        "avert_cost": rv.get("avert_cost"),
        "avert_cost_blocker": rv.get("avert_cost_blocker", ""),
        "avert_cost_basis": rv.get("avert_cost_basis"),
        "avert_cost_detail": rv.get("avert_cost_detail"),
        "breakeven_avert_cost": rv.get("breakeven_avert_cost", {}),
        "beneficiary": rv["beneficiary"],
        "conditional_on": rv["conditional_on"],
        "why_separate": rv["why_separate"],
        "additive": rv["additive_to_individual_nmb"],
        "findings": rv.get("findings", []),
        "n_valued": rv.get("n_valued"),
        "wtp": rv.get("wtp"),
    }
    return reproductive


def _individual_health() -> list[dict]:
    """The unresolved HFE C282Y homozygous card, with its legacy, scenario and observed ranges."""
    from econ.pathways.iron.hfe_iron_pathways import decomposition as hfe_decomposition

    hfe = hfe_decomposition()
    individual_health = [{
        "title": "HFE C282Y homozygous",
        "state": "Hereditary hemochromatosis risk",
        "estimate": hfe["state_specific_point_estimate"],
        "status": "UNRESOLVED",
        "legacy": hfe["legacy_point_estimate"],
        "provisional": hfe["provisional_genotype_only"],
        "scenario_low": hfe["state_specific_scenario_range"][0],
        "scenario_high": hfe["state_specific_scenario_range"][1],
        "observed_low": hfe["observed_expression_range"][0],
        "observed_high": hfe["observed_expression_range"][1],
        "unresolved": list(hfe["unresolved_parameters"]),
        "discount_factor": hfe["discount_factor"],
        "why": "Biochemical and clinical penetrance remain insufficiently "
               "parameterized; the model declines a point estimate rather "
               "than supplying one it cannot defend.",
    }]
    return individual_health


def _replacement_and_clfs() -> tuple[list[dict], list[dict]]:
    """The replacement-testing rows, and the CLFS fee table in CPT order."""
    from econ.audit.attribution_model import CLFS_2025
    from econ.research.replacement_testing import REPLACEMENT_PATHWAYS

    replacement = []
    for p in REPLACEMENT_PATHWAYS.values():
        replacement.append({
            "avoided_test": p.avoided_test, "gene": p.gene,
            "adequacy": p.adequacy.value,
            "adequacy_reason": p.adequacy_reason,
            "expected": p.expected_avoided_cost,
            "blocked": p.blocked_reason,
            "may_claim": p.adequacy.may_claim_replacement,
        })
    clfs = [{"cpt": k, "amount": v[0], "desc": v[1]}
            for k, v in sorted(CLFS_2025.items())]
    return replacement, clfs


def _cascade() -> list[dict]:
    """One row per cascade-testing pathway: kinship probability, expected value and open links."""
    from econ.pathways.reproductive.cascade_value import CASCADE_PATHWAYS

    cascade = [{
        "gene": c.gene, "condition": c.condition,
        "beneficiary": c.beneficiary,
        "kinship": c.kinship_probability.value,
        "kinship_source": c.kinship_probability.source,
        "expected": c.expected_value,
        "unresolved": list(c.unresolved_links),
        "notes": c.notes,
    } for c in CASCADE_PATHWAYS.values()]
    return cascade


def _diagnostic() -> dict:
    """Whether any diagnostic-odyssey pathway applies to the carrier panel, and the reason."""
    from econ.pathways.reproductive.cascade_value import evaluate_odyssey_for_carrier_panel

    ev = evaluate_odyssey_for_carrier_panel()
    diagnostic = {
        "applies": any(e.applies for e in ev),
        "reason": ev[0].reason,
        "evaluated": [e.finding_id for e in ev],
        "message": "No qualifying diagnostic-odyssey pathway in this "
                   "analysis.",
    }
    return diagnostic


def _expected_future() -> list[dict]:
    """Per PGx attribution: trigger probability, discount and horizon behind its expected value."""
    from econ.audit.attribution_model import ATTRIBUTIONS

    expected_future = [{
        "gene": a.gene, "drug": a.drug,
        "payoff": a.payoff_if_triggered,
        "probability": a.trigger.trigger_probability,
        "discount_factor": round(a.trigger.discount_factor, 4),
        "horizon": a.trigger.time_horizon_years,
        "time_to_trigger": a.trigger.time_to_trigger,
        "expected": a.total_management_value,
        # the INDIVIDUAL arm again: this column sits beside total management
        # value, which is an individual-arm figure, so the payer's avoided
        # assay must not be folded in here either
        "attributable_floor": a.bookable_health_increment,
        "unresolved": list(a.trigger.unresolved_links),
    } for a in ATTRIBUTIONS.values()]
    return expected_future


def _frontier(led, gav) -> list[dict]:
    """One row per unresolved pathway: its typed blockers, any booked present value and a status."""
    from econ.audit.no_value_reasons import classify as _classify_no_value

    frontier = []
    _booked_epv = {r.economic_benefit_id: r.expected_present_value
                   for r in led.rows if r.expected_present_value is not None}
    for u in gav.unresolved:
        frontier.append({
            "benefit_id": u["economic_benefit_id"],
            "mechanism": u["mechanism"],
            "total_management": u["total_management_value"],
            "payoff": u["payoff_if_triggered"],
            # A row can carry a payoff, be BOOKED as an expected present
            # value, and still be unresolved on a different question --
            # the reproductive arm books an EPV while its genomic
            # attribution stays undeclared. Without this the copy cannot
            # tell "booked" from "withheld" and says the wrong one.
            "expected_present_value": _booked_epv.get(
                u["economic_benefit_id"]),
            "blocked": u["blocked"],
            # TYPED, so a consumer can group blockers without pattern-matching
            # English. None when no rule matches -- an unclassified blocker is
            # a visible gap; a misclassified one is invisible.
            "no_value_reason": (
                _nv.value if (_nv := _classify_no_value(u["blocked"]))
                else None),
            "closable_by_research": (
                _nv.closable_by_research if _nv else None),
            # THE SECOND BLOCKER, TYPED SEPARATELY. `blocked` carries one
            # string and `classify` types one string, so a row blocked on
            # two independent questions was silently typed by whichever
            # sorted first. That is not a formatting detail: when the
            # reproductive arm gained a pricing blocker, ATTRIBUTION_
            # UNDECLARED stopped appearing in this taxonomy at all, and the
            # grouping this module exists to support lost a whole category
            # without anything reporting a gap. Typed here so both survive.
            "attribution_no_value_reason": (
                _av.value
                if u.get("attribution_blocked")
                and (_av := _classify_no_value(u["attribution_blocked"]))
                else None),
            "status": ("Parameter blocked" if "price" in u["blocked"]
                       or "unsourced" in u["blocked"]
                       or "penetrance" in u["blocked"]
                       else "Identity blocked"
                       if "substitute" in u["blocked"]
                       or "TAG PROXY" in u["blocked"]
                       else "Actionable but unmodeled"
                       if "asymptomatic" in u["blocked"]
                       else "Attribution unresolved"),
        })
    return frontier


def _methods(available_genes, gav, clfs: list[dict]) -> dict:
    """The methods: PSA, CYP2C19 sensitivity, CLFS table, gates, reconciliation and ledger scope."""
    from econ.audit.attribution_model import CLFS_SOURCE
    from econ.research.psa import cyp2c19_sensitivity, hfe_psa

    psa = hfe_psa(10_000)
    methods = {
        "psa": psa.as_dict(),
        "cyp2c19_sensitivity": cyp2c19_sensitivity(),
        "clfs": clfs, "clfs_source": CLFS_SOURCE,
        "gates": ["capability", "identity", "genomic evidence",
                  "clinical state", "phenotype / laboratory expression",
                  "actionability", "route ownership", "clinical context",
                  "parameter applicability", "duplicate benefit",
                  "compute"],
        "reconciliation": gav.reconcile(),
        # WHICH LEDGER THIS IS. Without this the gated and reference payloads
        # are indistinguishable once built, and a person-conditioned total
        # could be read as a statement about the model, or a model total as a
        # statement about a person.
        "ledger_scope": (
            "reference case -- person-independent; describes what the "
            "pathways are worth in principle, not what anyone carries"
            if available_genes is None else
            "genotype-gated -- restricted to the "
            f"{len(set(available_genes))} gene(s) the genotyping layer "
            "reported for this person"),
        "ledger_gated_genes": (None if available_genes is None
                               else sorted(set(available_genes))),
    }
    return methods


def _index_money(payload: EconReportPayload, clfs: list[dict]) -> None:
    """Record every numeric value in the payload and the CLFS table as its money index."""
    money: set = set()
    for f in (payload.headline, payload.quantities, payload.mechanism_map,
              payload.top_findings, payload.reconciliation, payload.pgx,
              payload.reproductive, payload.individual_health,
              payload.genome_bloodwork, payload.replacement,
              payload.cascade, payload.diagnostic, payload.expected_future,
              payload.frontier, payload.methods, payload.ledger_rows,
              payload.decision_analysis, clfs):
        _collect_money(f, money)
    object.__setattr__(payload, "money_index", money)


def build_payload(available_genes=None, *, pgx_phenotypes=None,
                  sex=None, baseline_ferritin=None) -> EconReportPayload:
    """Assemble the payload from the canonical engine. No literals.

    It builds the value ledger (`build_ledger` in
    `econ/audit/frontier_ledger.py`), its genome-attributable view and
    conditional-payoff reconciliation, and the decision layer, then each
    section the renderer shows, by one helper above, in this order: headline,
    quantities, mechanism map, top findings, PGx detail, reproductive,
    individual health, genome x bloodwork, replacement (with the CLFS fee
    table), cascade, diagnostic, expected future value, frontier, methods and
    the ledger rows.

    Inputs: `available_genes` (below), and for the decision layer
    `pgx_phenotypes` (gene -> CPIC phenotype; a gene absent from it has no
    call), `sex` and `baseline_ferritin` (for the HFE decision; None when
    unknown). Output: a frozen `EconReportPayload` whose `money_index` holds
    every numeric value in it, so the renderer-purity test can require each
    dollar figure on the page to be one of them.

    `available_genes` GATES THE LEDGER TO WHAT WAS ACTUALLY GENOTYPED and is
    threaded straight to `build_ledger`. It was the missing wire: the gate
    existed there and nothing could reach it, because this function took no
    genome at all.

    Default None is the REFERENCE CASE and is deliberately person-
    independent -- it describes what the pathways are worth in principle, so
    the headline reconciliation is a statement about the model and not about
    anyone. Passing a set makes the payload a statement about a person, and
    the two must not be confused downstream: `methods["ledger_scope"]`
    records which one this is, so a gated payload cannot be read as the
    reference case or the reverse.

    The gate belongs here rather than in the parameter table. Gating
    `ATTRIBUTIONS` was attempted and reverted: it makes the model's
    parameters depend on current pipeline wiring and zeroes a pathway that
    is valid for an unrelated reason. See the ECON-DPYD-PERSON-LAYER entry
    in docs/milestone/LEDGER.json.
    """
    from econ.audit.frontier_ledger import build_ledger
    from econ.research.genome_bloodwork_view import bloodwork_state_ladder
    from econ.research.value_ledger import GenomeAttributableValue, ValueLedger

    led: ValueLedger = build_ledger(available_genes=available_genes)
    gav = GenomeAttributableValue(led)
    rec = led.conditional_payoff_reconciliation()

    da = _decision_analysis(pgx_phenotypes, sex=sex,
                            baseline_ferritin=baseline_ferritin)
    headline = _headline(rec, da)
    quantities = _quantities(rec, gav, headline)
    mechanism_map = _mechanism_map(led)
    top_findings = _top_findings()
    pgx = _pgx_detail()
    reproductive = _reproductive()
    individual_health = _individual_health()
    genome_bloodwork = bloodwork_state_ladder()
    replacement, clfs = _replacement_and_clfs()
    cascade = _cascade()
    diagnostic = _diagnostic()
    expected_future = _expected_future()
    frontier = _frontier(led, gav)
    methods = _methods(available_genes, gav, clfs)
    ledger_rows = [r.as_dict() for r in led.rows]

    payload = EconReportPayload(
        headline=headline, quantities=quantities,
        mechanism_map=mechanism_map, top_findings=top_findings,
        reconciliation=rec, pgx=pgx, reproductive=reproductive,
        individual_health=individual_health,
        genome_bloodwork=genome_bloodwork, replacement=replacement,
        cascade=cascade, diagnostic=diagnostic,
        expected_future=expected_future, frontier=frontier,
        methods=methods, ledger_rows=ledger_rows, decision_analysis=da)

    _index_money(payload, clfs)
    return payload
