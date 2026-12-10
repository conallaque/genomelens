#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Economic Frontier V4: four quantities, never confused.

V3 separated genomic-only from phenotype-confirmed pathways. V4 separates the
four things a genome is worth, which the earlier versions collapsed into
"present value" and "conditional payoff":

    CURRENTLY BOOKABLE    live now, expected, discounted
    EXPECTED FUTURE       a modeled probability and timing, discounted to today
    CONDITIONAL PAYOFF    real value, no sourced probability -- reported, never summed
    UNMODELED OPPORTUNITY a named missing parameter away from one of the above

Every figure comes from the attribution ledger, and the ledger reconciles, so
no total here exists that is not the sum of printed rows.

    python3 tools/coverage_frontier_v4.py
"""
from __future__ import annotations
# Restructure Phase 6: `tools.coverage_frontier_v4` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.coverage_frontier_v4"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "coverage_frontier_v4", _sys.modules[__name__])

import sys

sys.path.insert(0, __file__.rsplit("/tools/", 1)[0])

from econ.pathways.reproductive.cascade_value import (CASCADE_PATHWAYS,  # noqa: E402
                                evaluate_odyssey_for_carrier_panel)
from econ.pathways.iron.hfe_iron_pathways import decomposition as hfe_decomposition  # noqa: E402
from econ.research.pgx_triggers import COUNTERFACTUALS, TRIGGERS  # noqa: E402
from econ.research.psa import cyp2c19_sensitivity, hfe_psa  # noqa: E402
from econ.pathways.reproductive.reproductive_value import value_carrier_findings  # noqa: E402
from econ.research.replacement_testing import REPLACEMENT_PATHWAYS  # noqa: E402
from econ.research.value_ledger import (LedgerRow, LongitudinalGenomeValue,  # noqa: E402
                               ValueLedger)
from econ.qualification.value_mechanism import (ValueMechanism,  # noqa: E402
                                  ValueRealizationState)

W = 100

# Triggered payoffs, from econ/pgx_pathways.py -- reported, not booked. Read
# from the attribution model, which computes each from its pathway's chain,
# rather than retyped: the typed copies kept the old figures when the pathway
# inputs were corrected against their sources on 2026-10-14.
from econ.audit.attribution_model import ATTRIBUTIONS as _ATTR  # noqa: E402

PAYOFFS = {
    "trigger:cyp2c19:antiplatelet_decision": (
        "CYP2C19 / clopidogrel",
        _ATTR["cyp2c19_clopidogrel"].payoff_if_triggered, "cyp2c19_clopidogrel"),
    "trigger:dpyd:fluoropyrimidine_exposure": (
        "DPYD / fluoropyrimidines",
        _ATTR["dpyd_fluoropyrimidine"].payoff_if_triggered,
        "dpyd_fluoropyrimidine"),
    "trigger:tpmt_nudt15:thiopurine_exposure": (
        "TPMT+NUDT15 / thiopurines",
        _ATTR["tpmt_nudt15_thiopurine"].payoff_if_triggered,
        "tpmt_nudt15_thiopurine"),
    "trigger:hla_b_5701:abacavir_exposure": (
        "HLA-B*57:01 / abacavir",
        _ATTR["hla_b_5701_abacavir"].payoff_if_triggered, "hla_b_5701_abacavir"),
}


def build_ledger() -> ValueLedger:
    led = ValueLedger()

    # ── PGx health mechanism ──────────────────────────────────────────────
    for tid, (label, payoff, cf_key) in PAYOFFS.items():
        t = TRIGGERS[tid]
        cf = COUNTERFACTUALS[cf_key]
        ev = t.expected_present_value(payoff)
        # THE COUNTERFACTUAL BITES HERE. Where standard care genotypes before
        # dosing, the avoided event is not attributable to the genome, so the
        # expected health value is withdrawn even when the trigger resolves.
        # THE ATTRIBUTION, kept separate from the total. Where standard care
        # genotypes first, the expected health value is withdrawn entirely.
        # Where it does not, the expected value is a TOTAL MANAGEMENT figure
        # and the genome-attributable share is still unresolved -- because
        # `counterfactual_detection_probability` is None, not 0. Treating an
        # unresolved counterfactual as a zero one would hand the genome the
        # whole benefit on the strength of a guideline's silence.
        incremental = None
        blocked = ""
        attribution_blocked = ""
        if cf.health_value_already_averted:
            blocked = cf.incremental_health_reason
            ev_booked = None
        else:
            ev_booked = ev
            incremental = None
            attribution_blocked = (f"total management value is modeled; the "
                       f"GENOME-ATTRIBUTABLE share is unresolved because the "
                       f"rate of opportunistic {cf.gene} testing outside a "
                       f"guideline recommendation is unsourced")
        led.add(LedgerRow(
            economic_benefit_id=f"benefit:pgx:{cf_key}",
            findings=(f"pgx:{cf.gene}",),
            clinical_pathway=label,
            mechanism=ValueMechanism.PHARMACOGENOMIC,
            beneficiary="individual",
            realization=(ValueRealizationState.CURRENTLY_ACTIONABLE
                         if ev_booked is not None
                         else ValueRealizationState.CONDITIONAL_ON_MEDICATION),
            trigger=f"{t.clinical_event} -> {t.drug_or_action}",
            trigger_probability=t.trigger_probability,
            trigger_probability_source=t.event_probability.source[:120],
            payoff_if_triggered=payoff,
            expected_present_value=ev_booked,
            discount_factor=round(t.discount_factor, 4),
            counterfactual=cf.incremental_health_reason,
            counterfactual_probability=cf.counterfactual_detection_probability,
            total_management_value=ev,
            genomic_incremental_value=incremental,
            evidence_quality=t.event_probability.basis.value,
            sources=(t.event_probability.source[:90],
                     cf.guideline_source),
            overlap_exclusions=(f"component:avoided_{cf.gene.lower()}_assay "
                                "is REPLACEMENT_TESTING, not this row",),
            component_ids=(f"component:{cf_key}_health",),
            blocked_reason=blocked,
            attribution_blocked_reason=attribution_blocked))

    # ── replacement testing ───────────────────────────────────────────────
    for p in REPLACEMENT_PATHWAYS.values():
        led.add(LedgerRow(
            economic_benefit_id=f"benefit:{p.pathway_id}",
            findings=(f"pgx:{p.gene}",),
            clinical_pathway=f"avoid {p.avoided_test}",
            mechanism=ValueMechanism.REPLACEMENT_TESTING,
            beneficiary="payer",
            realization=(ValueRealizationState.CONDITIONAL_ON_MEDICATION
                         if p.expected_avoided_cost is None
                         else ValueRealizationState.CURRENTLY_ACTIONABLE),
            trigger=(p.trigger.clinical_event if p.trigger else ""),
            trigger_probability=(p.trigger.trigger_probability
                                 if p.trigger else None),
            payoff_if_triggered=p.test_cost,
            expected_present_value=p.expected_avoided_cost,
            counterfactual=p.adequacy_reason[:200],
            evidence_quality=p.adequacy.value,
            sources=(p.test_cost_source[:90],),
            component_ids=(p.component_id,),
            blocked_reason=p.blocked_reason))

    # ── family cascade ────────────────────────────────────────────────────
    for c in CASCADE_PATHWAYS.values():
        led.add(LedgerRow(
            economic_benefit_id=c.economic_benefit_id,
            findings=(f"small:{c.gene}",),
            clinical_pathway=f"cascade testing for {c.condition}",
            mechanism=c.mechanism, beneficiary=c.beneficiary,
            realization=ValueRealizationState.SCENARIO_ONLY,
            trigger="a relative agrees to be tested",
            trigger_probability=None,
            expected_present_value=c.expected_value,
            counterfactual="relatives may be identified by clinical "
                           "phenotype without the proband's genome",
            evidence_quality="kinship 0.5 is Mendelian; every other link "
                             "unsourced",
            component_ids=("component:cascade_fh_relative",),
            blocked_reason="; ".join(c.unresolved_links)))

    # ── HFE individual health ─────────────────────────────────────────────
    d = hfe_decomposition()
    led.add(LedgerRow(
        economic_benefit_id="benefit:hfe_hh1_management",
        findings=("small:HFE:p.C282Y",),
        clinical_pathway="iron surveillance and phlebotomy when indicated",
        mechanism=ValueMechanism.INDIVIDUAL_HEALTH, beneficiary="individual",
        realization=ValueRealizationState.CONDITIONAL_ON_PHENOTYPE,
        trigger="biochemically confirmed iron overload",
        trigger_probability=None,
        payoff_if_triggered=None,
        expected_present_value=d["state_specific_point_estimate"],
        counterfactual="a markedly raised ferritin prompts an iron workup, "
                       "including HFE genotyping, without a prior genome",
        evidence_quality="RRR, complication cost and QALY loss are sourced "
                         "with intervals; both penetrances are unsourced",
        sources=("PMID:8613000", "PMID:15858186", "PMID:16855125"),
        component_ids=("component:hfe_iron_management",),
        blocked_reason="; ".join(d["unresolved_parameters"])))

    # ── reproductive, in its own arm with its own beneficiary ─────────────
    # A REAL value with a REAL payoff, and it is not the sequenced person's.
    # It enters the ledger so it is visible and reconciles, and it is not
    # booked because P(planning a pregnancy) is not sourced here.
    rv = value_carrier_findings(["CFTR"])
    led.add(LedgerRow(
        economic_benefit_id="benefit:reproductive:cftr_partner_screening",
        findings=("small:CFTR",),
        clinical_pathway="partner carrier screening and reproductive options",
        mechanism=ValueMechanism.REPRODUCTIVE,
        beneficiary=rv["beneficiary"],
        realization=ValueRealizationState.CONDITIONAL_ON_FAMILY_PLANNING,
        trigger=rv["conditional_on"],
        trigger_probability=None,
        payoff_if_triggered=(None if rv["total_nmb"] is None
                             else round(rv["total_nmb"], 2)),
        expected_present_value=None,
        counterfactual="ACOG-style expanded carrier screening is offered in "
                       "routine preconception care, so much of this would "
                       "occur without a prior genome",
        evidence_quality="P(avert | screened) sourced to Schofield et al. "
                         "2023 Genet Med; P(affected | both carriers) is "
                         "Mendelian",
        sources=("Schofield et al. (2023) Genet Med",),
        overlap_exclusions=("not additive to the individual arm: "
                            + rv["why_separate"][:80],),
        component_ids=("component:reproductive_cftr",),
        blocked_reason=(rv["why_no_total"]
                        or "P(planning a pregnancy) is not sourced, so the "
                           "payoff is reported and not booked")))

    # ── diagnostic odyssey ────────────────────────────────────────────────
    evals = evaluate_odyssey_for_carrier_panel()
    led.add(LedgerRow(
        economic_benefit_id="benefit:odyssey:carrier_panel",
        findings=tuple(e.finding_id for e in evals),
        clinical_pathway="avoided diagnostic workup",
        mechanism=ValueMechanism.DIAGNOSTIC_ODYSSEY, beneficiary="individual",
        realization=ValueRealizationState.UNMODELED,
        expected_present_value=None,
        counterfactual="no workup was going to be ordered",
        evidence_quality="not applicable",
        component_ids=("component:odyssey_carrier",),
        blocked_reason=evals[0].reason))

    return led


def main() -> None:
    led = build_ledger()
    lgv = LongitudinalGenomeValue(led)
    d = lgv.as_dict()

    print("=" * W)
    print("ECONOMIC FRONTIER V4 -- four quantities, never confused")
    print("=" * W)

    print("\n1. CURRENTLY BOOKABLE VALUE (live now, expected, discounted)")
    print("-" * W)
    print(f"   individual arm (TOTAL MANAGEMENT)   "
          f"${d['individual_expected_present_value']:,.2f}")
    inc = [r for r in led.rows if r.genomic_incremental_value is not None]
    print(f"   of which GENOME-ATTRIBUTABLE        "
          f"{'UNRESOLVED' if not inc else f'${sum(r.genomic_incremental_value for r in inc):,.2f}'}"
          f"   <- the counterfactual, not the model, is what blocks this")
    for k, v in sorted(d["other_beneficiary_arms"].items()):
        print(f"   {k:35} ${v:,.2f}")

    print("\n2. EXPECTED FUTURE VALUE (sourced probability and timing)")
    print("-" * W)
    any_ev = False
    for r in led.rows:
        if r.expected_present_value is not None and r.trigger_probability:
            any_ev = True
            print(f"   {r.clinical_pathway:32} P={r.trigger_probability:.5f} "
                  f"payoff ${r.payoff_if_triggered:,.0f} -> "
                  f"E[PV] ${r.expected_present_value:,.2f} "
                  f"(df {r.discount_factor})")
    if not any_ev:
        print("   (none)")

    print("\n3. CONDITIONAL PAYOFF -- reported, never summed")
    print("-" * W)
    for r in led.rows:
        if r.expected_present_value is None and r.payoff_if_triggered:
            p = r.trigger_probability
            print(f"   {r.clinical_pathway:32} payoff "
                  f"${r.payoff_if_triggered:,.0f}  "
                  f"P={'None' if p is None else f'{p:.5f}'}")
    print(f"   {'TOTAL not booked':32} "
          f"${d['conditional_payoff_not_booked']:,.0f}")

    print("\n4. UNMODELED OPPORTUNITY -- one named parameter away")
    print("-" * W)
    for r in led.blocked():
        print(f"   {r.economic_benefit_id}")
        print(f"      blocked: {r.blocked_reason[:88]}")

    print("\nBY MECHANISM (bookable only)")
    print("-" * W)
    for m in ValueMechanism:
        v = led.by_mechanism().get(m.value)
        mark = f"${v:,.2f}" if v is not None else "not represented"
        print(f"   {m.value:22} beneficiary={m.beneficiary:32} {mark}")

    print("\nRECONCILIATION")
    print("-" * W)
    for k, v in d["reconciliation"].items():
        print(f"   {k:24} {v}")

    print("\nUNCERTAINTY")
    print("-" * W)
    s = cyp2c19_sensitivity()
    print(f"   CYP2C19 deterministic E[PV]  ${s['deterministic']:,.2f}")
    print(f"   one-way on P(action|event)   {s['one_way']}")
    print(f"   {s['note']}")
    p = hfe_psa(10_000)
    print(f"\n   HFE PSA, observed-expression arm ONLY "
          f"(penetrances held fixed, not sampled):")
    print(f"     mean ${p.mean:,.0f}  median ${p.median:,.0f}  "
          f"95% [${p.p2_5:,.0f}, ${p.p97_5:,.0f}]  "
          f"P(NMB>0)={p.p_positive}")
    print(f"     deterministic point estimate: {p.deterministic} "
          f"(UNRESOLVED -- so this interval is NOT a bookable value)")
    for r in p.refused:
        print(f"     refused: {r}")

    print("\n" + "=" * W)
    print("A payoff is not present value. Equally, a defensibly probable and")
    print("dated future use is not zero. The four sections above are the four")
    print("different answers, and no total spans them.")
    print("=" * W)


if __name__ == "__main__":
    main()
