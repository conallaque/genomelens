# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The value ledger behind Economic Frontier V5: one row per pathway and mechanism, gated to the genes a caller reports.

`build_ledger(available_genes=None)` returns a `ValueLedger` (`econ/research/value_ledger.py`). For each pharmacogenomic
attribution (`econ/audit/attribution_model.py`) it adds a health-increment row (individual arm) and an avoided-assay row
(payer arm), then the HFE row, one row per cascade pathway, the CFTR reproductive row and the diagnostic-odyssey row. The
health increment and the avoided assay are SEPARATE rows with separate mechanisms and separate component ids: both derive
from one result and one uptake parameter, and neither may absorb the other's dollar. `econ/audit/report_payload.py`
builds its payload on this ledger; `tools/audit/coverage_frontier_v5.py` prints it.

Layer: L2 economics, not on the production path (tools only). Moved from `tools/audit/coverage_frontier_v5.py` on
2026-11-16 so that `report_payload` no longer imports `tools/`. Each row's construction became its own helper below,
called in the original order; `build_ledger` keeps the genotype gate. That tool imports `build_ledger` from here, so
`tools.coverage_frontier_v5.build_ledger` is this function.
"""
from __future__ import annotations

from econ.audit.attribution_model import ATTRIBUTIONS, CLFS_2025, CLFS_SOURCE
from econ.pathways.iron.hfe_iron_pathways import decomposition as hfe_decomposition
from econ.pathways.reproductive.cascade_value import (
    CASCADE_PATHWAYS,
    evaluate_odyssey_for_carrier_panel,
)
from econ.pathways.reproductive.reproductive_value import value_carrier_findings
from econ.qualification.value_mechanism import ValueMechanism, ValueRealizationState
from econ.research.pgx_triggers import COUNTERFACTUALS
from econ.research.value_ledger import LedgerRow, ValueLedger


def _row_genes(findings) -> set[str]:
    """Gene symbols named by a row's finding ids.

    Finding ids are `pgx:<gene>` or `small:<gene>[:<protein change>]`, and a
    pharmacogenomic gene may be a compound label such as `TPMT/NUDT15`. The
    protein change is deliberately dropped: the gate asks whether the gene
    was genotyped, not which variant was found in it.
    """
    out: set[str] = set()
    for f in findings or ():
        parts = str(f).split(":")
        if len(parts) < 2:
            continue
        out |= {g.strip() for g in parts[1].split("/") if g.strip()}
    return out


def build_ledger(available_genes=None) -> ValueLedger:
    """Assemble the value ledger from the curated pathway table.

    `available_genes` GATES THE LEDGER TO WHAT WAS ACTUALLY GENOTYPED. Pass
    the gene set the genotyping layer produced for a person and a pathway
    whose gene was never called is skipped, so no value becomes bookable
    merely because the parameter table contains a pathway. DPYD is the live
    case: it is absent from `pgx.core.GENES`, so `analyze_pgx` never evaluates
    it, yet the ledger booked an avoided fluoropyrimidine toxicity.

    Default None preserves the reference case, which is deliberately
    person-independent: the frontier and its reconciliation describe what the
    pathways are worth in principle, not what any individual carries. Gating
    the table itself would make the model's parameters depend on current
    pipeline wiring.

    A compound label such as "TPMT/NUDT15" requires every gene it names, since
    a phenotype resting on two genes is not established by calling one.

    THE GATE COVERS EVERY ROW, not only the pharmacogenomic loop. It once
    guarded that loop alone, which left the HFE, cascade, reproductive and
    diagnostic-odyssey rows booking value for genes the caller had not
    reported. The odyssey row made the incoherence visible: it names
    `pgx:CYP2C19` among its findings and survived a gate that had just
    removed the CYP2C19 pharmacogenomic row.
    """
    led = ValueLedger()

    _want = None if available_genes is None else set(available_genes)

    def _add(row) -> None:
        """Add `row` unless it names a gene the caller did not report.

        A row is dropped, NOT zeroed. A pathway that was never genotyped is
        not worth nothing; there is no measurement at all, and a zero would
        be one. `ValueLedger` distinguishes the two and the reconciliation
        counts them separately.

        An aggregate row naming several genes needs every one of them. That
        is the conservative direction: partial evidence for a bundled
        benefit does not book a fraction of it.
        """
        if _want is not None and not _row_genes(row.findings) <= _want:
            return
        led.add(row)

    for a in ATTRIBUTIONS.values():
        if available_genes is not None:
            # THE CALLER'S SET DECIDES. An earlier version also consulted
            # `a.genotyping_available`, which reads the global gene list --
            # redundant when the caller has supplied its own set, and it
            # second-guessed that set. Mutation testing showed it was dead:
            # removing it changed no behavior.
            required = [g.strip() for g in str(a.gene).split("/") if g.strip()]
            if not all(g in set(available_genes) for g in required):
                continue
        cf = COUNTERFACTUALS[a.pathway]
        rng = a.attributable_range
        u_booked = a.uptake.high if rng and a.attributable_at(
            a.uptake.high) == rng[0] else a.uptake.low

        # ── health increment: individual arm ──────────────────────────────
        _add(_pgx_health_row(a, cf, rng, u_booked))

        # ── avoided assay: payer arm, separate component ──────────────────
        _add(_pgx_assay_row(a, rng, u_booked))

    # ── HFE ───────────────────────────────────────────────────────────────
    _add(_hfe_row())

    # ── cascade, reproductive, odyssey ────────────────────────────────────
    for c in CASCADE_PATHWAYS.values():
        _add(_cascade_row(c))
    _add(_reproductive_row())
    _add(_odyssey_row())
    return led


def _pgx_health_row(a, cf, rng, u_booked) -> LedgerRow:
    """One attribution's health-increment row (individual arm), at the booked uptake `u_booked`."""
    health = a.health_increment(u_booked) if rng else None
    return LedgerRow(
        economic_benefit_id=f"benefit:pgx:{a.pathway}",
        findings=(f"pgx:{a.gene}",),
        clinical_pathway=f"{a.gene} / {a.drug} therapy selection",
        mechanism=ValueMechanism.PHARMACOGENOMIC,
        beneficiary="individual",
        realization=(ValueRealizationState.CURRENTLY_ACTIONABLE
                     if health is not None
                     else ValueRealizationState.CONDITIONAL_ON_MEDICATION),
        trigger=f"{a.trigger.clinical_event} -> "
                f"{a.trigger.drug_or_action}",
        trigger_probability=a.trigger.trigger_probability,
        trigger_probability_source=a.trigger.event_probability.source,
        payoff_if_triggered=a.payoff_if_triggered,
        expected_present_value=health,
        discount_factor=round(a.trigger.discount_factor, 4),
        counterfactual=f"uptake U in [{a.uptake.low}, {a.uptake.high}]; "
                       f"health increment scales with (1-U). "
                       f"{cf.incremental_health_reason}",
        counterfactual_probability=u_booked,
        total_management_value=a.total_management_value,
        genomic_incremental_value=health,
        evidence_quality=a.trigger.event_probability.basis.value,
        sources=(a.trigger.event_probability.source,
                 cf.guideline_source),
        overlap_exclusions=(
            f"the avoided {a.avoided_test_cpt} assay is a SEPARATE "
            f"replacement-testing row in the payer arm",),
        component_ids=(f"component:{a.pathway}:health_increment",),
        blocked_reason=("" if health is not None else
                        "; ".join(a.trigger.unresolved_links)),
        attribution_blocked_reason="")


def _pgx_assay_row(a, rng, u_booked) -> LedgerRow:
    """One attribution's avoided-assay row (payer arm), a separate component from its health increment."""
    repl = a.replacement_value(u_booked) if rng else None
    # A MODELED ZERO IS NOT A BLOCK. Where the booked end is U = 0 --
    # the end least favorable to the genome when its health increment
    # is NEGATIVE, as clopidogrel's is since 2026-10-14 -- standard care
    # orders no reactive test there, so none is avoided: 0.0, computed.
    # Tested on truthiness, that 0.0 read as "blocked" while carrying a
    # 0.0 expected value, the None/0.0 conflation the ledger forbids.
    _modelled_zero = repl is not None and repl == 0.0 and u_booked == 0.0
    return LedgerRow(
        economic_benefit_id=f"benefit:replace:{a.pathway}",
        findings=(f"pgx:{a.gene}",),
        clinical_pathway=f"avoid CPT {a.avoided_test_cpt} "
                         f"({CLFS_2025.get(a.avoided_test_cpt, ('', '?'))[1]})",
        mechanism=ValueMechanism.REPLACEMENT_TESTING,
        beneficiary="payer",
        realization=(ValueRealizationState.CURRENTLY_ACTIONABLE
                     if repl or _modelled_zero else
                     ValueRealizationState.CONDITIONAL_ON_MEDICATION),
        trigger=a.trigger.clinical_event,
        trigger_probability=a.trigger.trigger_probability,
        payoff_if_triggered=a.avoided_test_cost,
        expected_present_value=repl,
        discount_factor=round(a.trigger.discount_factor, 4),
        counterfactual=(f"scales with U (a test not ordered cannot be "
                        f"avoided); U={u_booked}"
                        + ("; a modeled zero: at the booked end "
                           "standard care orders no reactive test"
                           if _modelled_zero else "")),
        counterfactual_probability=u_booked,
        genomic_incremental_value=repl,
        evidence_quality=("full analytical substitute"
                          if a.substitution_valid
                          else "NOT a valid substitute"),
        # The FULL citation. This was CLFS_SOURCE[:90] -- a
        # terminal-width cut stored in the ledger itself, which
        # the report then reproduced as a citation ending
        # "amounts read from the West". Truncating for display is
        # the renderer's job; the ledger keeps the whole source.
        sources=(CLFS_SOURCE,),
        overlap_exclusions=("the health increment is a SEPARATE "
                            "PHARMACOGENOMIC row in the individual arm",),
        component_ids=(f"component:{a.pathway}:avoided_assay",),
        blocked_reason=("" if repl or _modelled_zero else
                        (a.substitution_note
                         if not a.substitution_valid
                         else "; ".join(a.trigger.unresolved_links)
                         or "uptake at the booked end is zero")))


def _hfe_row() -> LedgerRow:
    """The HFE C282Y management row (individual arm), conditional on a confirmed iron overload."""
    d = hfe_decomposition()
    return LedgerRow(
        "benefit:hfe_hh1_management", ("small:HFE:p.C282Y",),
        "iron surveillance and phlebotomy when indicated",
        ValueMechanism.INDIVIDUAL_HEALTH, "individual",
        ValueRealizationState.CONDITIONAL_ON_PHENOTYPE,
        trigger="biochemically confirmed iron overload",
        expected_present_value=d["state_specific_point_estimate"],
        genomic_incremental_value=None,
        counterfactual="a markedly raised ferritin prompts an iron workup, "
                       "including HFE genotyping, without a prior genome",
        evidence_quality="RRR, complication cost and QALY loss sourced with "
                         "intervals; both penetrances unsourced",
        sources=("PMID:8613000", "PMID:15858186", "PMID:16855125"),
        component_ids=("component:hfe_iron_management",),
        blocked_reason="; ".join(d["unresolved_parameters"]))


def _cascade_row(c) -> LedgerRow:
    """One cascade-testing row: a relative's benefit, scenario only."""
    return LedgerRow(
        c.economic_benefit_id, (f"small:{c.gene}",),
        f"cascade testing for {c.condition}",
        c.mechanism, c.beneficiary, ValueRealizationState.SCENARIO_ONLY,
        expected_present_value=c.expected_value,
        genomic_incremental_value=None,
        evidence_quality="kinship 0.5 Mendelian; all other links "
                         "unsourced",
        component_ids=("component:cascade_fh_relative",),
        blocked_reason="; ".join(c.unresolved_links))


def _reproductive_row() -> LedgerRow:
    """The CFTR partner-screening row (reproductive arm)."""
    rv = value_carrier_findings(["CFTR"])
    # NO LONGER BOOKABLE, and P(planning a pregnancy) is not the reason. That
    # parameter is still sourced and the row still has a trigger probability.
    # What is missing is the cost of ACTING on the result: the benefit terms
    # are scaled by the share of affected births averted, and no cost for the
    # pathway that averts them exists anywhere in this repo. A row whose
    # benefit is charged against the wrong cost has no net payoff and no
    # expected value -- both go None, and the blocker says which is missing.
    _repro_nmb = rv["total_nmb"]
    return LedgerRow(
        "benefit:reproductive:cftr_partner_screening", ("small:CFTR",),
        "partner carrier screening and reproductive options",
        ValueMechanism.REPRODUCTIVE, rv["beneficiary"],
        ValueRealizationState.CONDITIONAL_ON_FAMILY_PLANNING,
        trigger=rv["conditional_on"],
        payoff_if_triggered=(None if _repro_nmb is None
                             else round(_repro_nmb, 2)),
        expected_present_value=rv["expected_value"],
        genomic_incremental_value=None,
        trigger_probability=rv["p_conditioning_event"],
        trigger_probability_source=rv["p_conditioning_event_source"],
        # STATED, not fallen through to "no attribution declared". The row
        # is blocked on its FIGURE and open on its ATTRIBUTION, and those are
        # two questions needing different evidence -- a cost per averted
        # birth for the first, a US routine-care screening rate for the
        # second. Collapsing them into one status loses whichever it drops.
        attribution_blocked_reason=rv["attribution_blocked_reason"],
        counterfactual="expanded carrier screening is offered in routine "
                       "preconception care, so much of this occurs without "
                       "a prior genome",
        evidence_quality="P(avert | screened) sourced (Schofield 2023); "
                         "P(planning a pregnancy) sourced (NSFG 2013-2015 "
                         "via NCHS Data Brief 260) -- 2013-2015 vintage, and "
                         "the later NSFG suggests it errs HIGH, which "
                         "propagates to the expected value",
        # STATED where the missing figure is, so the row is not read as an
        # oversight. The breakeven is carried in the same breath because it
        # is the reportable form of this blocker -- see
        # `econ/hfe_joint_decision.py`, which does the same for phlebotomy.
        blocked_reason=(rv["why_no_total"] + (
            f" BREAKEVEN: the averting pathway would have to cost more than "
            f"${rv['breakeven_avert_cost']['CFTR']:,.2f} per use before this "
            f"stopped paying, against a gross benefit of "
            f"${rv['gross_benefit']:,.2f}."
            if rv["why_no_total"]
            and rv["breakeven_avert_cost"].get("CFTR") else "")),
        component_ids=("component:reproductive_cftr",))


def _odyssey_row() -> LedgerRow:
    """The diagnostic-odyssey row for the carrier panel (not modeled)."""
    ev = evaluate_odyssey_for_carrier_panel()
    return LedgerRow(
        "benefit:odyssey:carrier_panel",
        tuple(e.finding_id for e in ev), "avoided diagnostic workup",
        ValueMechanism.DIAGNOSTIC_ODYSSEY, "individual",
        ValueRealizationState.UNMODELED,
        expected_present_value=None, genomic_incremental_value=None,
        counterfactual="no workup was going to be ordered",
        evidence_quality="not applicable",
        component_ids=("component:odyssey_carrier",),
        blocked_reason=ev[0].reason)
