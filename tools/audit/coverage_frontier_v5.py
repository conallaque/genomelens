#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Economic Frontier V5, organized around ATTRIBUTION.

V4 asked "what is bookable". V5 asks the question that actually matters for a
genomics business case:

    what is having this genomic result worth, over and above the care that
    would have happened without it?

Seven sections, and A+B are the answer to that question. C is context and is
never added to A+B.

    A. GENOME-ATTRIBUTABLE BOOKABLE VALUE
    B. EXPECTED FUTURE GENOME-ATTRIBUTABLE VALUE
    C. TOTAL MANAGEMENT VALUE            (context only, NOT included)
    D. CONDITIONAL PAYOFF                (payoff, not present value)
    E. REPLACEMENT-TESTING VALUE         (payer arm)
    F. OTHER-BENEFICIARY VALUE           (relative, prospective child)
    G. UNRESOLVED OPPORTUNITY

The health increment and the avoided assay are SEPARATE ledger rows with
separate mechanisms and separate component ids, which is the first real
exercise of the component-collision guard: both derive from one CYP2C19
result and one uptake parameter, and neither may absorb the other's dollar.

The ledger is built by `build_ledger`, which moved to `econ/audit/frontier_ledger.py` on 2026-11-16 so that
`econ/audit/report_payload.py` does not import `tools/`. It is imported here, so `tools.coverage_frontier_v5.build_ledger`
is the same function, and every name this module imported before can still be imported from it.

    python3 tools/coverage_frontier_v5.py
"""
from __future__ import annotations
# Restructure Phase 6: `tools.coverage_frontier_v5` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.coverage_frontier_v5"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "coverage_frontier_v5", _sys.modules[__name__])

import sys

sys.path.insert(0, __file__.rsplit("/tools/", 1)[0])

from econ.audit.attribution_model import (ATTRIBUTIONS, CLFS_2025,  # noqa: E402
                                    CLFS_SOURCE)
from econ.pathways.reproductive.cascade_value import (CASCADE_PATHWAYS,  # noqa: E402,F401  (re-exported names)
                                evaluate_odyssey_for_carrier_panel)
from econ.pathways.iron.hfe_iron_pathways import decomposition as hfe_decomposition  # noqa: E402,F401
from econ.research.pgx_triggers import COUNTERFACTUALS  # noqa: E402,F401
from econ.research.psa import hfe_psa  # noqa: E402
from econ.pathways.reproductive.reproductive_value import value_carrier_findings  # noqa: E402,F401
from econ.research.value_ledger import (GenomeAttributableValue,  # noqa: E402,F401
                               LedgerRow, LongitudinalGenomeValue, ValueLedger)
from econ.qualification.value_mechanism import (ValueMechanism,  # noqa: E402,F401
                                  ValueRealizationState)
from econ.audit.frontier_ledger import _row_genes, build_ledger  # noqa: F401  (re-exported name)

W = 100


def main() -> None:
    led = build_ledger()
    gav = GenomeAttributableValue(led)
    g = gav.as_dict()

    print("=" * W)
    print("ECONOMIC FRONTIER V5 -- organized around ATTRIBUTION")
    print("=" * W)

    head = g["TOTAL_GENOME_ATTRIBUTABLE_VALUE"]
    print("\nA. GENOME-ATTRIBUTABLE BOOKABLE VALUE  (individual arm)")
    print("-" * W)
    print(f"   TOTAL_GENOME_ATTRIBUTABLE_VALUE   "
          f"{'UNRESOLVED' if head is None else f'${head:,.2f}'}")
    print(f"     individual arm only; the payer and other-beneficiary arms")
    print(f"     are reported in E and F and are NOT part of this figure")
    print("\n   attributable by mechanism, ACROSS ALL ARMS:")
    for m, v in sorted(g["by_mechanism"].items()):
        arm = ("individual" if m == "pharmacogenomic"
               else "payer" if m == "replacement_testing" else "other")
        print(f"     {m:24} ${v:>9,.2f}   arm={arm}")
    both = sum(g["by_mechanism"].values())
    print(f"     {'sum across arms':24} ${both:>9,.2f}   "
          f"<- spans beneficiaries; presented as arm-separated, not as one "
          f"number")

    print("\nB. EXPECTED FUTURE GENOME-ATTRIBUTABLE VALUE")
    print("-" * W)
    for a in ATTRIBUTIONS.values():
        rng = a.attributable_range
        if rng is None:
            continue
        print(f"   {a.gene:14} P={a.trigger.trigger_probability:.5f}  "
              f"payoff ${a.payoff_if_triggered:,.0f}  "
              f"attributable ${rng[0]:,.2f}-${rng[1]:,.2f}  "
              f"BOOKED ${a.bookable_genome_attributable:,.2f}")
        print(f"     uptake U in [{a.uptake.low}, {a.uptake.high}]: "
              f"health scales with (1-U), avoided assay with U -- "
              f"one U, both mechanisms")
        print(f"     {a.booked_uptake_caveat}")
        print(f"     replacement term: {a.replacement_disposition}")

    print("\nC. TOTAL MANAGEMENT VALUE  (context -- NOT in A or B)")
    print("-" * W)
    for a in ATTRIBUTIONS.values():
        t = a.total_management_value
        if t is not None:
            print(f"   {a.gene:14} ${t:,.2f}   value of the correct "
                  f"decision however reached")
    print(f"   {'LEDGER TOTAL':14} "
          f"${g['TOTAL_MANAGEMENT_VALUE_not_included']:,.2f}  "
          f"<- deliberately excluded from the headline")

    print("\nD. CONDITIONAL PAYOFF  (payoff if triggered, not present value)")
    print("-" * W)
    for r in led.rows:
        if r.expected_present_value is None and r.payoff_if_triggered:
            print(f"   {r.clinical_pathway[:52]:52} "
                  f"${r.payoff_if_triggered:,.0f}")
    print(f"   {'TOTAL':52} "
          f"${g['CONDITIONAL_PAYOFF_not_included']:,.0f}")

    print("\nE. REPLACEMENT-TESTING VALUE  (payer arm)")
    print("-" * W)
    print(f"   total ${gav.replacement_testing:,.2f}")
    for cpt, (amt, desc) in sorted(CLFS_2025.items()):
        print(f"     CPT {cpt}  ${amt:>7,.2f}  {desc}")
    print(f"   {CLFS_SOURCE[:96]}")

    print("\nF. OTHER-BENEFICIARY VALUE")
    print("-" * W)
    other = g["other_beneficiary_arms"]
    if not other:
        print("   no other-beneficiary row carries an attributable figure")
    for k, v in sorted(other.items()):
        print(f"   {k:46} ${v:,.2f}")
    lgv = LongitudinalGenomeValue(led)
    for k, v in sorted(lgv.other_arms.items()):
        print(f"   {k:46} ${v:,.2f}  (bookable, longitudinal view)")

    print("\nG. UNRESOLVED OPPORTUNITY")
    print("-" * W)
    for u in g["unresolved"]:
        tm = u["total_management_value"]
        print(f"   {u['economic_benefit_id']}")
        print(f"      mechanism={u['mechanism']}  total_mgmt="
              f"{'-' if tm is None else f'${tm:,.2f}'}")
        print(f"      blocked: {u['blocked'][:84]}")

    print("\nRECONCILIATION")
    print("-" * W)
    for k, v in g["reconciliation"].items():
        print(f"   {k:38} {v}")

    print("\nSENSITIVITY")
    print("-" * W)
    a = ATTRIBUTIONS["cyp2c19_clopidogrel"]
    for u in (0.0, 0.25, 0.50, 0.78):
        print(f"   U={u:.2f}  health ${a.health_increment(u):>7,.2f}  "
              f"+ assay ${a.replacement_value(u):>5,.2f}  "
              f"= attributable ${a.attributable_at(u):>7,.2f}")
    p = hfe_psa(10_000)
    print(f"\n   HFE PSA (penetrances held FIXED, not sampled): "
          f"mean ${p.mean:,.0f}, 95% [${p.p2_5:,.0f}, ${p.p97_5:,.0f}]")
    print(f"   deterministic {p.deterministic} -- NOT a genome-attributable "
          f"figure and not a confidence interval for the full model")

    print("\n" + "=" * W)
    print(g["note"])
    print("=" * W)


if __name__ == "__main__":
    main()
