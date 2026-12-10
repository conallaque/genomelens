#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Economic coverage frontier V3: genome x phenotype.

V2 reported modality x mechanism x realization. It could not distinguish the
three situations this version exists to separate:

    genotype alone, no labs drawn        -> expression unresolved
    genotype + current normal labs       -> not expressing today
    genotype + confirmatory labs         -> expressing now

All three have the same genotype. Only the third supports a treatment
pathway, and the first is NOT the second -- an unmeasured ferritin is not a
normal ferritin.

V3 also reports the two economic quantities separately, and never adds them:

    total management value      what appropriate care is worth, however found
    incremental genomic value   what sequencing added over the realistic
                                non-genomic route

Those are different numbers and the second is usually much smaller. A raised
ferritin with a raised transferrin saturation prompts an iron-overload workup
on its own; an LDL of 230 indicates a statin on its own. Where the labs
already decide management, the incremental genomic value is not a share of the
treatment benefit -- it is None.

Every figure is produced by driving the real gateway over synthetic findings
and synthetic laboratory values. No personal genome and no personal bloodwork
is read.

    python3 tools/coverage_frontier_v3.py [--labs normal|abnormal]
"""
from __future__ import annotations
# Restructure Phase 6: `tools.coverage_frontier_v3` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.coverage_frontier_v3"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "coverage_frontier_v3", _sys.modules[__name__])

import collections
import sys

sys.path.insert(0, __file__.rsplit("/tools/", 1)[0])

import pandas as pd  # noqa: E402

from core.clinical_measurement import (MeasurementSet,  # noqa: E402
                                       measurement_set_from_labs)
from core.clinical_state import PathwayOwner  # noqa: E402
from core.finding_adapters import from_carrier_result  # noqa: E402
from core.genome_phenotype import PHENOTYPE_SPECS  # noqa: E402
from core.genomic_finding import (EvidenceStatus, Modality,  # noqa: E402
                                  Provenance, ResolvedGenomicFinding,
                                  SmallVariantPayload)
from core.hla_state import HlaTypingMethod, resolve_hla_state  # noqa: E402
from core.use_context import ClinicalUseContext  # noqa: E402
from econ.qualification.gateway import resolve_all, total_present_value  # noqa: E402
from econ.pathways.iron.hfe_iron_pathways import (HFE_MODEL, decomposition,  # noqa: E402
                                    surveillance_spec, treatment_spec)
from econ.methods.incremental_information import (  # noqa: E402
    IncrementalInformationRole)
from econ.research.lipid_pathways import apob_lipid_spec  # noqa: E402
from econ.pathways.pathway import EconStatus  # noqa: E402
from econ.pathways.pgx.pgx_pathways import DRUG_GENE_PATHWAYS  # noqa: E402
from econ.pathways.pgx.pgx_pathways import spec_for as pgx_spec  # noqa: E402
from econ.qualification.value_mechanism import ValueRealizationState  # noqa: E402
from pgx.state import resolve_pgx_state  # noqa: E402
from risk.carrier import CARRIER_VARIANTS, analyze_carriers  # noqa: E402

W = 100

# Synthetic laboratory panels. Values chosen to sit clearly on each side of
# the catalog's own reference ranges, not near a boundary.
LAB_PANELS = {
    "none": {},
    "normal": {"ferritin": 120, "iron": 90, "tibc": 330, "alt": 22,
               "ldl": 92, "apob": 78},
    "abnormal": {"ferritin": 640, "iron": 165, "tibc": 300, "alt": 88,
                 "ldl": 230, "apob": 150},
}


def _synthetic_carrier_result() -> dict:
    gts, index = [], []
    for row in CARRIER_VARIANTS:
        alt = str(row["pathogenic_allele"])
        if len(alt) != 1 or row["rsid"] in index:
            continue
        gts.append(alt * 2)
        index.append(row["rsid"])
    return analyze_carriers(pd.DataFrame({"genotype": gts}, index=index))


def _apob_finding() -> ResolvedGenomicFinding:
    return ResolvedGenomicFinding(
        "small:APOB:p.R3527Q", Modality.SMALL_VARIANT, gene="APOB",
        identity_status="identity_verified",
        evidence_status=EvidenceStatus.POSITIVE,
        provenance=Provenance(curated_source="synthetic:frontier_v3"),
        payload=SmallVariantPayload(rsid="rs5742904", allele_count=1))


def build_pairs():
    """Every declared pathway paired with a synthetic finding.

    The legacy `HFE_C282Y_HOMOZYGOUS` mendelian pathway is DELIBERATELY not
    offered here. It is superseded by the two iron arms, shares their benefit
    id, and its $6,625 came from a single blended penetrance. Including it
    would let the superseded construction win the benefit and hide the fact
    that the state-specific model declines to produce a point estimate.
    """
    pairs = []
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

    findings = {f.gene: f for f in from_carrier_result(
        _synthetic_carrier_result())}
    hfe = findings.get("HFE")
    if hfe is not None:
        pairs.append((hfe, surveillance_spec()))
        pairs.append((hfe, treatment_spec()))
    pairs.append((_apob_finding(), apob_lipid_spec()))
    return pairs


def context_for(panel: str) -> ClinicalUseContext:
    labs = LAB_PANELS[panel]
    ms = (measurement_set_from_labs(labs, sex="M", timestamp="2026-06-01",
                                    source="synthetic frontier panel")
          if labs else MeasurementSet(sex="M"))
    return ClinicalUseContext(
        sex="M", measurements=ms,
        context_source=f"synthetic laboratory panel: {panel}")


def _evidence_composition(r) -> str:
    """Which evidence sources this resolution actually rests on."""
    if r.phenotype_state == "not_required":
        return "genomic only (no phenotype needed)"
    if r.expression_state == "unresolved":
        return "genomic only (phenotype unresolved)"
    if r.expression_state == "not_expressing":
        return "genome + phenotype (not expressing)"
    if r.expression_state in ("expressing", "organ_involvement_suspected"):
        return "phenotype-confirmed"
    return "genome + phenotype (inconclusive)"


def main(panel: str = "none") -> None:
    pairs = build_pairs()
    ctx = context_for(panel)
    resolutions = resolve_all(pairs, context=ctx)
    t = total_present_value(resolutions)

    print("=" * W)
    print(f"ECONOMIC COVERAGE FRONTIER V3 -- laboratory panel: {panel}")
    print(f"  {ctx.context_source}")
    print("=" * W)

    print("\nEVIDENCE COMPOSITION")
    print("-" * W)
    comp = collections.Counter(_evidence_composition(r) for r in resolutions)
    for k, n in sorted(comp.items(), key=lambda kv: -kv[1]):
        print(f"  {n:4}  {k}")

    print("\nREALIZATION")
    print("-" * W)
    real = collections.Counter(r.realization.value for r in resolutions)
    for k, n in sorted(real.items(), key=lambda kv: -kv[1]):
        print(f"  {n:4}  {k}")

    print("\nINCREMENTAL INFORMATION ROLE")
    print("-" * W)
    roles = collections.Counter(
        r.attribution.role.value for r in resolutions
        if r.attribution is not None)
    if not roles:
        print("  (no pathway declares one)")
    for k, n in sorted(roles.items(), key=lambda kv: -kv[1]):
        credits = IncrementalInformationRole(k).carries_incremental_genomic_value
        print(f"  {n:4}  {k:26} attributable to genome: "
              f"{'yes' if credits else 'NO'}")
    undeclared = sum(1 for r in resolutions if r.attribution is None)
    if undeclared:
        print(f"  {undeclared:4}  (role not declared -- no attribution "
              f"computed)")

    print("\nWHY PATHWAYS ARE NOT BOOKED")
    print("-" * W)
    blocked = collections.Counter(
        r.eligibility_status.value for r in resolutions
        if not r.carries_present_value)
    for k, n in sorted(blocked.items(), key=lambda kv: -kv[1]):
        print(f"  {n:4}  {k}")

    print("\nVALUE -- TWO QUANTITIES, NEVER SUMMED")
    print("-" * W)
    print(f"  total management value (bookable)   "
          f"${t['total_management_nmb']:,.0f}")
    gi = t["genomic_incremental_nmb"]
    print(f"  incremental genomic value           "
          f"{'UNRESOLVED' if gi is None else f'${gi:,.0f}'}")
    print(f"    resolved / unresolved             "
          f"{t['n_incremental_resolved']} / "
          f"{t['n_incremental_unresolved']}")
    print(f"  present value (bookable)            "
          f"${t['present_value_nmb']:,.0f}")
    print(f"  conditional payoff if triggered     "
          f"${t['conditional_value_if_triggered']:,.0f}  "
          f"({t['n_conditional']} pathways)")
    print(f"  conditional on PHENOTYPE            "
          f"{t['n_phenotype_conditional']} pathways")
    if t.get("n_scenario_only"):
        print(f"  scenario-only (not bookable)        "
              f"${t['scenario_only_nmb']:,.0f}")
    print(f"  duplicate benefits suppressed       "
          f"{t['n_duplicate_suppressed']}")

    print("\nHFE -- THE RECONCILIATION")
    print("-" * W)
    d = decomposition()
    lo, hi = d["state_specific_scenario_range"]
    olo, ohi = d["observed_expression_range"]
    print(f"  legacy point estimate               ${d['legacy_point_estimate']:,.0f}")
    print(f"    {d['legacy_chain']}")
    print(f"  provisional genotype-only           "
          f"${d['provisional_genotype_only']:,.0f}")
    print(f"    {d['provisional_chain']}")
    print(f"  state-specific point estimate        "
          f"{'UNRESOLVED' if d['state_specific_point_estimate'] is None else d['state_specific_point_estimate']}")
    print(f"  state-specific scenario range       ${lo:,.0f} - ${hi:,.0f}")
    print(f"  once expression is CONFIRMED        ${olo:,.0f} - ${ohi:,.0f}")
    print(f"  discount factor (30y, 3%, mid)      {d['discount_factor']}")
    print("  unresolved parameters:")
    for u in d["unresolved_parameters"]:
        print(f"    - {u}")

    print("\nPHENOTYPE SUPPORT BY PATHWAY")
    print("-" * W)
    for pid, spec in sorted(PHENOTYPE_SPECS.items()):
        req = spec.requirement
        mark = "supported" if spec.supported else "UNSUPPORTED"
        print(f"  {pid:38} {mark:12} "
              f"confirmatory={list(req.confirmatory) or '-'}")

    print("\n" + "=" * W)
    print("total management value and incremental genomic value are reported "
          "separately and are\nnever added: the first is the worth of "
          "appropriate care however it was reached, the\nsecond is only what "
          "the genome contributed over the route that would have happened\n"
          "anyway. Where a laboratory result decides management on its own, "
          "the second is None.")
    print("=" * W)


if __name__ == "__main__":
    panel = "none"
    if "--labs" in sys.argv:
        panel = sys.argv[sys.argv.index("--labs") + 1]
    main(panel)
