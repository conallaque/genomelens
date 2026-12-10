#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Economic coverage frontier, broken down by modality x mechanism x realization.

V1 counted where the chain breaks. It could not distinguish two situations
that look identical in a total and are completely different in meaning:

    a pathway with no applicable parameter          -> nothing to build on
    a pathway whose trigger has not occurred yet    -> built, waiting

Both contribute $0 to present value. Only the first is a gap. Conflating them
either understates the genome (by discarding real option value) or overstates
it (by booking a drug nobody is taking). So realization is a reported axis.

Every figure here is produced by driving the real gateway over synthetic
findings. No personal genome is read.

    python3 tools/coverage_frontier_v2.py [--context]
"""
from __future__ import annotations
# Restructure Phase 6: `tools.coverage_frontier_v2` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.coverage_frontier_v2"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "coverage_frontier_v2", _sys.modules[__name__])

import collections
import sys

sys.path.insert(0, __file__.rsplit("/tools/", 1)[0])

import pandas as pd  # noqa: E402

from core.capability_matrix import MODALITY_CAPABILITY  # noqa: E402
from core.capabilities import CapabilityState  # noqa: E402
from core.clinical_state import PathwayOwner  # noqa: E402
from core.finding_adapters import from_carrier_result  # noqa: E402
from core.genomic_finding import Modality  # noqa: E402
from core.hla_state import HLA_CAPABILITY, HlaTypingMethod  # noqa: E402
from core.hla_state import resolve_hla_state  # noqa: E402
from core.use_context import (EMPTY_CONTEXT, ClinicalUseContext,  # noqa: E402
                              MedicationExposure, Tristate)
from econ.qualification.gateway import resolve_all  # noqa: E402
from econ.pathways.mendelian_pathways import MENDELIAN_PATHWAYS  # noqa: E402
from econ.pathways.mendelian_pathways import spec_for as mendelian_spec  # noqa: E402
from econ.pathways.pathway import EconStatus  # noqa: E402
from econ.pathways.pgx.pgx_pathways import DRUG_GENE_PATHWAYS  # noqa: E402
from econ.pathways.pgx.pgx_pathways import spec_for as pgx_spec  # noqa: E402
from pgx.state import resolve_pgx_state  # noqa: E402
from risk.carrier import CARRIER_VARIANTS, analyze_carriers  # noqa: E402
from risk.carrier_clinical import CLINICAL_CONTEXTS  # noqa: E402


def _synthetic_carrier_result() -> dict:
    """Every single-base carrier row, homozygous. Synthetic genotypes only."""
    gts, index = [], []
    for row in CARRIER_VARIANTS:
        alt = str(row["pathogenic_allele"])
        if len(alt) != 1 or row["rsid"] in index:
            continue
        gts.append(alt * 2)
        index.append(row["rsid"])
    return analyze_carriers(pd.DataFrame({"genotype": gts}, index=index))


def build_pairs(*, with_context: bool):
    """Every declared pathway paired with a synthetic finding."""
    pairs = []

    # PGx and HLA
    for p in DRUG_GENE_PATHWAYS:
        if p.gene.startswith("HLA-"):
            f = resolve_hla_state(p.gene, present=True,
                                  typing_method=HlaTypingMethod.TAG_PROXY
                                  )["finding"]
        else:
            f = resolve_pgx_state(p.gene, diplotype="*2/*2",
                                  phenotype="Poor Metabolizer (PM)",
                                  callset="synthetic").finding
        pairs.append((f, pgx_spec(p)))

    # HLA alleles with no drug pathway -- reported, not valued
    for allele, cap in HLA_CAPABILITY.items():
        if any(p.gene == allele for p in DRUG_GENE_PATHWAYS):
            continue
        res = resolve_hla_state(allele, present=True)
        if res["finding"] is None:
            continue

    # Mendelian
    cr = _synthetic_carrier_result()
    findings = {f.gene: f for f in from_carrier_result(cr)}
    for m in MENDELIAN_PATHWAYS:
        f = findings.get(m.gene)
        if f is not None:
            pairs.append((f, mendelian_spec(m)))

    return pairs


def context_for(pairs, *, enabled: bool) -> ClinicalUseContext:
    if not enabled:
        return EMPTY_CONTEXT
    drugs = tuple(
        MedicationExposure(p.drug, contemplated=Tristate.YES)
        for p in DRUG_GENE_PATHWAYS)
    return ClinicalUseContext(
        medications=drugs, is_scenario=True,
        context_source="SCENARIO: every declared drug contemplated at once. "
                       "No real person is on clopidogrel, abacavir, "
                       "thiopurines and 5-fluorouracil simultaneously, so "
                       "this exercises the code path and is NOT a coverage "
                       "figure")


def main(with_context: bool = False) -> None:
    pairs = build_pairs(with_context=with_context)
    ctx = context_for(pairs, enabled=with_context)
    # ONE call, each pathway evaluated by its own owning route -- so nothing
    # is resolved twice and all routes share one duplicate-benefit set.
    resolutions = resolve_all(pairs, context=ctx)
    label = ("SCENARIO: all declared drugs contemplated at once "
             "(exercises the path; not a coverage figure)" if with_context
             else "NO clinical context (the consumer-genomics default)")
    print("=" * 100)
    print(f"ECONOMIC COVERAGE FRONTIER V2 -- {label}")
    print("=" * 100)

    print(f"\n{'pathway':46s} {'modality':20s} {'realization':26s} status")
    print("-" * 100)
    for r in sorted(resolutions, key=lambda x: x.clinical_pathway_id):
        pv = (f"${r.present_value_nmb:,.0f}" if r.present_value_nmb
              else ("$%s if triggered" % f"{r.conditional.value_if_triggered:,.0f}"
                    if r.conditional and r.conditional.value_if_triggered
                    else "--"))
        print(f"{r.clinical_pathway_id[:46]:46s} "
              f"{(r.modality.value if r.modality else ''):20s} "
              f"{r.realization.value:26s} {r.eligibility_status.value}")
        print(f"{'':46s} {'':20s} {pv}")

    print("\n" + "=" * 100)
    print("BY MODALITY x MECHANISM x REALIZATION")
    print("=" * 100)
    agg: collections.Counter = collections.Counter()
    for r in resolutions:
        agg[(r.modality.value if r.modality else "?",
             r.value_mechanism.value, r.realization.value)] += 1
    for (mod, mech, real), n in sorted(agg.items()):
        print(f"  {n:>3d}  {mod:20s} {mech:20s} {real}")

    print("\n" + "=" * 100)
    print("COVERAGE COUNTS")
    print("=" * 100)
    n_ctx = sum(1 for c in CLINICAL_CONTEXTS.values())
    rows = [
        ("declared clinical contexts (carrier panel)", n_ctx),
        ("declared economic pathways", len(pairs)),
        ("clinically actionable", sum(1 for r in resolutions
                                      if r.clinically_actionable)),
        ("currently actionable (present value booked)",
         sum(1 for r in resolutions if r.carries_present_value)),
        ("conditionally actionable (payoff, no trigger)",
         sum(1 for r in resolutions
             if r.eligibility_status is EconStatus.ECON_CONDITIONAL)),
        ("identity blocked", sum(
            1 for r in resolutions
            if r.eligibility_status is EconStatus.ECON_IDENTITY_NOT_VERIFIED)),
        ("parameter blocked", sum(
            1 for r in resolutions
            if r.eligibility_status in (
                EconStatus.ECON_MISSING_PARAMETER,
                EconStatus.ECON_NEEDS_STATE_SPECIFIC_PATHWAY))),
        ("duplicate benefits suppressed", sum(
            1 for r in resolutions
            if r.eligibility_status is EconStatus.ECON_DUPLICATE_PATHWAY)),
        ("modality unsupported for economics", sum(
            1 for r in resolutions
            if r.eligibility_status is EconStatus.ECON_UNSUPPORTED_SV_TYPE)),
    ]
    for lbl, n in rows:
        print(f"  {n:>4d}  {lbl}")

    from econ.qualification.gateway import total_present_value
    t = total_present_value(resolutions)
    print("\n" + "=" * 100)
    print("VALUE")
    print("=" * 100)
    print(f"  present value (bookable)          ${t['present_value_nmb']:,.0f}")
    if t.get("n_scenario_only"):
        print(f"  SCENARIO-ONLY (not bookable)      "
              f"${t['scenario_only_nmb']:,.0f}  "
              f"({t['n_scenario_only']} pathways under a hypothetical "
              f"context)")
    print(f"  by arm                            {t['present_value_by_arm']}")
    print(f"  conditional payoff if triggered   "
          f"${t['conditional_value_if_triggered']:,.0f}  "
          f"({t['n_conditional']} pathways)")
    print(f"  conditional EXPECTED value        "
          f"${t['conditional_expected_value']:,.0f}  "
          f"({t['n_conditional_without_trigger_probability']} lack a sourced "
          f"trigger probability)")
    print(f"\n  {t['note']}")

    print("\n" + "=" * 100)
    print("MODALITIES WITH NO PATHWAY AT ALL")
    print("=" * 100)
    covered = {r.modality for r in resolutions if r.modality}
    for mod, cap in MODALITY_CAPABILITY.items():
        if mod in covered:
            continue
        gap = ("detection unsupported"
               if cap.detection is CapabilityState.UNSUPPORTED
               else "economic modeling unsupported"
               if cap.economic_modeling is CapabilityState.UNSUPPORTED
               else "no declared pathway")
        print(f"  {mod.value:22s} {gap}")


if __name__ == "__main__":
    main("--context" in sys.argv)
