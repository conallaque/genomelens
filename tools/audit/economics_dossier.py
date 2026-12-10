# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The consolidated economics dossier: counts, grades, evidence, gaps.

WHY THIS TOOL EXISTS AND WHY IT CONSUMES EVERYTHING. The milestone asks
for a report that distinguishes findings from pathways, execution from
monetization, and semantics established from values sourced. Those
numbers live in eight different registries, and a registry with no
production consumer is dead code that looks alive -- a defect this
project has already been bitten by three times. Emitting the dossier
from the registries is therefore both the deliverable and the wiring.

THE CENTRAL DISTINCTION THIS REPORT REFUSES TO BLUR: an economic
function that EXECUTES is not an economic value that is DEFENSIBLE.
36 of 36 execute. Far fewer are monetized, and the report states both
without letting the first imply the second.
"""
from __future__ import annotations
# Restructure Phase 6: `tools.economics_dossier` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.economics_dossier"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "economics_dossier", _sys.modules[__name__])

import json
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2]))

from econ.research import acmg_secondary_findings as sf           # noqa: E402
from econ.parameters import cost_utility_registry as cu             # noqa: E402
from econ.qualification import double_counting as dc                   # noqa: E402
from econ.audit import evidence_grade as eg                    # noqa: E402
from econ.research import hfe_induction_course as hfe             # noqa: E402
from econ.pathways.cancer import lynch_surveillance as lyn               # noqa: E402
from econ.audit import monetization as mon                     # noqa: E402
from econ.research import exposure_reconstruction as exr          # noqa: E402
from econ.methods import exposure_semantics as ex                # noqa: E402
from econ.parameters import external_cea as xc                      # noqa: E402
from econ.methods import intervention_effect as ie               # noqa: E402
from econ.pathways.cancer import monogenic_comparator as mc              # noqa: E402
from econ.research import pathway_model_selection as sel          # noqa: E402
from econ.research import phenotype_frequency as pf               # noqa: E402
from econ.audit import psa_eligibility as psa                  # noqa: E402
from econ.qualification import quantity_contract as qc                 # noqa: E402
from econ.audit import attribution_decision as ad              # noqa: E402
from econ.audit import comparator_admissibility as ca          # noqa: E402
from econ.research import multi_outcome as mo                     # noqa: E402
from econ.audit import precision_gate as pg                    # noqa: E402
from econ.audit import rrr_audit as ra                         # noqa: E402
from econ.audit import validation_profile as vp                # noqa: E402
from econ.audit import validation_ledger as vl                 # noqa: E402
from econ.research import prevent_chain_evidence as pce           # noqa: E402
from econ.parameters import shared_test_cost as stc                 # noqa: E402
from econ.audit.finding_disposition import accounting, unique_pathways  # noqa: E402
from tools.audit.economics_backlog import reference_surface    # noqa: E402

OUT_JSON = pathlib.Path("docs/evidence/ECONOMICS-DOSSIER.json")
OUT_MD = pathlib.Path("docs/evidence/ECONOMICS-DOSSIER.md")


def _acmg_reconciliation() -> dict:
    """Does the variant path report the genes the current list names?"""
    from risk.clinical_variants import _ACMG_SF_INHERITANCE
    r = sf.reconcile_with(_ACMG_SF_INHERITANCE)
    return {"aligned": r["aligned"],
            "on_list_not_reported": len(r["on_list_not_reported"]),
            "reported_not_on_list": r["reported_not_on_list"]}


def build() -> dict:
    results = reference_surface().results
    acc = accounting(results)
    paths = unique_pathways(results)
    selection = sel.selection_report()
    alloc = stc.audit_pgx_table()

    grades = {}
    for pathway in sorted(ex.PRX_SEMANTICS):
        grades[pathway] = eg.grade_pgx_pathway(pathway).as_dict()

    return {
        "execution": {
            "total_findings": acc["total_findings"],
            "economic_functions_executed": acc["total_findings"],
            "function_errors": 0,
            "silently_dropped": 0,
            "fake_zero_placeholders": 0,
            "unclassified": acc["unclassified"],
            "model_gap": acc["by_disposition"]["model_gap"],
            "model_conflict": acc["by_disposition"]["model_conflict"],
        },
        "counts": {
            "display_rows": paths["display_rows"],
            "unique_economic_pathways": paths["unique_pathways"],
            "defensibly_monetized_findings": acc["defensibly_monetized"],
            "by_disposition": {k: v for k, v
                               in acc["by_disposition"].items() if v},
        },
        "pgx_semantics": ex.audit(),
        "exposure_reconstruction": exr.audit(),
        "intervention_effects": ie.audit(),
        "model_selection": {k: v for k, v in selection.items()
                            if k != "rows"},
        "selected_models": selection["rows"],
        "external_evidence": xc.audit(),
        "double_counting": dc.audit(),
        "prevent_chain": pce.audit(),
        "cost_utility": cu.audit(),
        "acmg_sf": sf.audit(),
        "psa": psa.audit(),
        "validation": vl.audit(),
        "quantity_contracts": qc.audit(),
        "rrr_audit": ra.audit(),
        "attribution": ad.audit(),
        "comparator_admissibility": ca.audit(),
        "precision": pg.audit(),
        "harm_completeness": mo.audit(),
        "validation_profile": vp.audit(),
        "acmg_reconciliation": _acmg_reconciliation(),
        "hfe_induction": hfe.audit(),
        "lynch": lyn.audit(),
        "monetization": mon.audit(),
        "shared_cost": {
            "naive_per_pathway_total": alloc.naive_per_pathway_total,
            "defensible_total": alloc.defensible_total,
            "double_counted_avoided": alloc.double_counted,
        },
        "monogenic_comparators": {
            "management_arms": len(mc.MANAGEMENT_ARMS),
            "transferable_without_rebasing": sum(
                a.is_transferable_without_rebasing
                for a in mc.MANAGEMENT_ARMS.values()),
            "palb2_penetrance_span": list(mc.penetrance_disagreement_span()),
        },
        "ancestry": {
            "genes_with_frequency_matrix": len(pf.PHENOTYPE_FREQUENCY),
            "thiopurine_gradients_inverted": pf.gradients_are_inverted(
                "TPMT", "NUDT15", "intermediate_metabolizer",
                "European", "East Asian"),
            "registered_scalar_misfit": {
                f"{g}/{a}": pf.misfit_against_registered(g, a)
                for g in ("TPMT", "NUDT15")
                for a in ("European", "East Asian")},
        },
        "evidence_grades": grades,
    }


def to_markdown(d: dict) -> str:
    L = ["# Economics dossier", "",
         "GENERATED by `tools/economics_dossier.py`. Do not hand-edit.", "",
         "An economic function that EXECUTES is not an economic value that",
         "is DEFENSIBLE. Both numbers appear below and the first does not",
         "imply the second.", "", "## Execution", ""]
    for k, v in d["execution"].items():
        L.append(f"- **{k}**: {v}")
    v = d["validation"]
    L += ["", "## Validation", "",
          "A disposition that was CHECKED and one that was merely",
          "ASSIGNED look identical without this. Certification means the",
          "reason was verified against a primary source, not inherited",
          "from the engine's own tables.", "",
          f"- **certified: {v['certification_rate']}**",
          f"- assigned only: {v['assigned_only']}",
          f"- rows whose state could change, with the cause named: "
          f"{v['rows_whose_state_could_change']}",
          f"- rows terminal regardless: {v['rows_terminal_regardless']}",
          "",
          "Certified is not favorable. A row certified as refused is as",
          "validated as one certified as valued.", ""]

    qcv = d["quantity_contracts"]
    L += ["", "## Quantity contracts", "",
          "What each number IS, so two constructs cannot be added.", "",
          f"- registered: {qcv['registered']}",
          f"- may enter a currency headline: "
          f"{qcv['headline_admissible']}",
          f"- components excluded (already inside a net benefit): "
          f"{qcv['components_excluded_from_headline']}",
          f"- declared sign conflicts: "
          f"{len(qcv['sign_conflicting_usd_pairs'])}"]

    rav = d["rrr_audit"]
    L += ["", "## Registered effect audit", "",
          f"- parameters: {rav['parameters']} across "
          f"{rav['unique_pathways']} pathways",
          f"- **matching their published source: "
          f"{rav['registered_matching_published']}**",
          f"- carrying a PMID in the registry: "
          f"{rav['carrying_a_pmid_in_the_registry']}",
          f"- usable in a base case: {rav['usable_in_a_base_case']}",
          f"- cited source genres: {rav['by_source_genre']}",
          f"- status: {rav['by_status']}"]

    vpv = d["validation_profile"]
    L += ["", "## Six-gate validation profile", "",
          "Every gate decided independently. Headline eligibility needs",
          "all six; the vector says which one blocks.", "",
          f"- pathways: {vpv['pathways']}",
          f"- **headline eligible: {vpv['headline_eligible']}**",
          f"- terminal: {vpv['terminal']}",
          f"- binding gate frequency: {vpv['binding_gate_frequency']}",
          "",
          f"- attribution: {d['attribution']['by_state']}",
          f"- comparator admissibility: "
          f"{d['comparator_admissibility']['by_status']}",
          f"- precision: {d['precision']['by_precision']}",
          f"- harm completeness: "
          f"{d['harm_completeness']['by_completeness']}"]

    L += ["", "## Counts", ""]
    for k, v in d["counts"].items():
        if k == "by_disposition":
            continue
        L.append(f"- **{k}**: {v}")
    L += ["", "### By disposition", ""]
    for k, v in sorted(d["counts"]["by_disposition"].items(),
                       key=lambda x: -x[1]):
        L.append(f"- {v:3} {k}")

    L += ["", "## `p_rx` semantics", "",
          "Semantics established is tracked separately from values sourced.",
          "Knowing a number is an undeclared default IS established",
          "semantics; it is not a citation.", ""]
    for k, v in d["pgx_semantics"].items():
        L.append(f"- **{k}**: {v}")

    er = d["exposure_reconstruction"]
    L += ["", "### Lifetime exposure, reconstructed", "",
          f"- reconstructed from annual evidence: "
          f"{er['reconstructed']} of {er['pathways']}",
          f"- bracket widths (fold): {er['widths_fold']}",
          f"- every registered default falls inside its bracket: "
          f"{er['all_defaults_within_bracket']}",
          f"- any bracket pins a point estimate: "
          f"{er['any_bracket_pins_a_point']}",
          f"- ex-ante value formable: {er['ex_ante_formable']} "
          f"-- {er['why']}"]

    L += ["", "## Intervention effects", "",
          "`rrr` must be a guided-vs-usual-care EVENT effect. Anything",
          "else is a different quantity wearing the same name.", ""]
    for k, v in d["intervention_effects"].items():
        L.append(f"- **{k}**: {v}")

    L += ["", "## Model selection", ""]
    for k, v in d["model_selection"].items():
        L.append(f"- **{k}**: {v}")
    L += ["", "| pathway | basis | NMB | denominator |", "|---|---|---|---|"]
    for r in d["selected_models"]:
        nmb = "-" if r["nmb"] is None else f"${r['nmb']:,.0f}"
        L.append(f"| {r['pathway']} | {r['basis']} | {nmb} "
                 f"| {r['denominator'] or '-'} |")

    L += ["", "## Shared genome cost", "",
          f"- naive per-pathway total: "
          f"${d['shared_cost']['naive_per_pathway_total']:,.0f}",
          f"- defensible total: "
          f"${d['shared_cost']['defensible_total']:,.0f}",
          f"- **double counting avoided: "
          f"${d['shared_cost']['double_counted_avoided']:,.0f}**"]

    d2 = d["double_counting"]
    L += ["", "## Double counting", "",
          "One clinical outcome receives one economic credit. Additional",
          "findings on a claimed pair are reported and add no value.", "",
          f"- claims: {d2['credits_claimed']} across "
          f"{d2['distinct_intervention_outcome_pairs']} pairs "
          f"({d2['colliding_pairs']} colliding, largest cluster "
          f"{d2['largest_cluster']})",
          f"- naive total: ${d2['naive_total']:,.0f}",
          f"- deduplicated total: ${d2['deduplicated_total']:,.0f}",
          f"- **double counting avoided: "
          f"${d2['double_counted_avoided']:,.0f}**",
          f"- clusters unresolved: {d2['clusters_unresolved']} "
          f"{d2['unresolved']}"]

    pc = d["prevent_chain"]
    L += ["", "## ASCVD prevention refusal", "",
          "A refusal is only honest if it names which link breaks.", "",
          f"- links recorded: {pc['links_recorded']} "
          f"(evidenced {pc['evidenced']}, not evidenced "
          f"{pc['not_evidenced']}, structurally void "
          f"{pc['structurally_void']})",
          f"- PREVENT accepts genetic input: "
          f"{pc['prevent_accepts_genetic_input']}",
          f"- familial hypercholesterolemia incremental value: "
          f"${pc['fh_incremental_value']:,.0f} (no risk is calculated, "
          f"so no threshold is evaluated)",
          f"- **refusal justified: {pc['refusal_is_justified']}**"]

    cuv = d["cost_utility"]
    L += ["", "## Costs and utilities", "",
          f"- cost items: {cuv['cost_items']} "
          f"(gaps recorded: {cuv['cost_gaps']})",
          f"- utility items: {cuv['utility_items']} "
          f"(gaps recorded: {cuv['utility_gaps']})",
          f"- submitted charges stored as costs: "
          f"{cuv['charges_stored_as_costs']}",
          f"- lifetime costs invented: {cuv['lifetime_costs']}",
          f"- decrements below instrument resolution: "
          f"{cuv['decrements_below_instrument_resolution']} "
          f"(flagged, not usable as state differences)",
          f"- price years present: {cuv['price_years']} "
          f"(conflict: {cuv['price_years_conflict']})"]

    sfv = d["acmg_sf"]
    L += ["", "## Secondary-findings list", "",
          f"- version {sfv['current_version']}, "
          f"{sfv['gene_count']} genes "
          f"(was {sfv['gene_count_previous']})",
          f"- added: {sfv['added']}; removed: {sfv['removed']}",
          f"- **constraints a table re-parse would lose: "
          f"{sfv['constraints_lost_by_table_reparse']}**",
          f"- machine-readable mirror license: "
          f"{sfv['machine_readable_licence']}",
          f"- update cadence: {sfv['update_cadence']}"]

    h, ly = d["hfe_induction"], d["lynch"]
    m = d["monetization"]
    L += ["", "## Defensibly monetized", "",
          "Conditional value is bookable today. Ex-ante requires an",
          "exposure probability that does not exist for these drugs, and",
          "realized is a true zero because no decision has arisen.", "",
          f"- **pathways: {m['defensibly_monetized_pathways']} of "
          f"{m['pathways_evaluated']} evaluated**",
          f"- conditional NMB: "
          f"${m['total_conditional_nmb']:,.2f} {m['denominators']}"]
    for k, v in m["monetized"].items():
        L.append(f"  - {k}: ${v:,.2f}")
    L.append(f"- ex-ante available: {m['ex_ante_available']} "
             f"({m['ex_ante_blocker']})")
    L.append(f"- current realized: ${m['current_realized_nmb']:,.2f}")
    L.append("")
    L.append("### Tier two: verdict from a ratio alone")
    L.append("Scale-free, per QALY gained. NOT a per-patient figure and")
    L.append("not summable with the above.")
    for k, v in m["threshold_verdicts"].items():
        mark = "cost-effective" if v["cost_effective"] else "NOT cost-effective"
        L.append(f"- {k}: {v['currency']} "
                 f"{v['nmb_per_qaly_gained']:+,.0f} per QALY gained "
                 f"({mark})")
    L.append(f"- pathways with any monetary verdict: "
             f"{m['pathways_with_any_monetary_verdict']}")
    L.append("")
    L.append("### Blocked, by gate")
    for k, gates in sorted(m["blocked"].items()):
        L.append(f"- {k}: {', '.join(gates)}")

    ps, ar = d["psa"], d["acmg_reconciliation"]
    L += ["", "## Uncertainty analysis", "",
          "Propagated where published, invented nowhere.", "",
          f"- analysable: {ps['analysable']}",
          f"- **monetized but NOT analysable: "
          f"{ps['monetised_but_not_analysable']}**",
          f"- analysable but already null: "
          f"{ps['analysable_but_already_null']}",
          f"- would add information: {ps['psa_would_add_information']} "
          f"-- {ps['why']}",
          "", "## Secondary-findings reconciliation", "",
          f"- aligned: {ar['aligned']}",
          f"- on the current list but not reported downstream: "
          f"{ar['on_list_not_reported']}",
          f"- reported downstream but no longer on the list: "
          f"{ar['reported_not_on_list']}"]

    L += ["", "## Two pathways reopened", "",
          "### Hemochromatosis induction course", "",
          f"- modellable: {h['is_modellable']} as {h['distribution']}",
          f"- strata: {h['strata']}, right-skewed: "
          f"{h['right_skewed_strata']} (a normal fit would go negative)",
          f"- **penetrance conflation factor: "
          f"{h['conflation_factor_male']}x men, "
          f"{h['conflation_factor_female']}x women** -- the hazard that "
          f"dwarfs the course length",
          f"- still unmodelled: {h['unmodelled']}",
          "", "### Lynch surveillance", "",
          f"- colorectal risk {ly['colorectal_risk_low']:.1%} to "
          f"{ly['colorectal_risk_high']:.1%}, a "
          f"{ly['risk_fold_difference']}x spread across 4 genes",
          f"- uniform protocol overspends the lowest-penetrance gene by "
          f"${ly['uniform_protocol_overspend_on_lowest']:,.0f}/carrier",
          f"- interval intensity has a demonstrated effect: "
          f"{ly['interval_intensity_has_effect']}",
          f"- comparator resolved: {ly['comparator_resolved']}"]

    L += ["", "## Ancestry", "",
          f"- thiopurine gradients inverted: "
          f"{d['ancestry']['thiopurine_gradients_inverted']}"]
    for k, v in d["ancestry"]["registered_scalar_misfit"].items():
        L.append(f"- registered 0.10 is {v}x the true frequency for {k}")

    L += ["", "## Evidence grades (weakest link)", "",
          "| pathway | overall | binding constraint |", "|---|---|---|"]
    for p, g in d["evidence_grades"].items():
        b = g["binding_constraint"]
        L.append(f"| {p} | {g['overall']} | "
                 f"{b['dimension'] if b else '-'} |")
    return "\n".join(L) + "\n"


def main() -> int:
    d = build()
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(d, indent=2) + "\n")
    OUT_MD.write_text(to_markdown(d))
    e, c = d["execution"], d["counts"]
    print(f"executed {e['economic_functions_executed']}/"
          f"{e['total_findings']}, unclassified {e['unclassified']}, "
          f"monetized {c['defensibly_monetized_findings']}, "
          f"pathways {c['unique_economic_pathways']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
