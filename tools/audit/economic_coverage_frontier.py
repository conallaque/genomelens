#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""What fraction of the genome can produce a defensible economic pathway.

This is the number that matters, and it is not a dollar figure. A single
headline total answers "how many variants did we attach money to?", which is
the question GenomeLens is explicitly NOT optimizing. The frontier answers
"across everything this assay can reliably resolve, which findings change care,
and where does the chain break?"

The chain, and where each break is counted:

    genomic signal
      -> verified identity            (break: identity not verified)
      -> resolved sample-level state  (break: state uncertain)
      -> clinical consequence         (break: not interpretable)
      -> management-changing action   (break: not actionable)
      -> applicable economic model    (break: ACTIONABLE_BUT_UNMODELED)
      -> one non-duplicated benefit   (break: duplicate suppressed)

Reads only tracked declarations. Runs no genome.

    python3 tools/economic_coverage_frontier.py [--rank]
"""
from __future__ import annotations
# Restructure Phase 6: `tools.economic_coverage_frontier` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.economic_coverage_frontier"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "economic_coverage_frontier", _sys.modules[__name__])

import collections
import sys

sys.path.insert(0, __file__.rsplit("/tools/", 1)[0])

from core.capabilities import CapabilityState  # noqa: E402
from core.capability_matrix import matrix  # noqa: E402

S_UNSUPPORTED = CapabilityState.UNSUPPORTED
from core.clinical_state import (Actionability, GenotypeObservation,  # noqa
                                 ParameterFit, PathwayOwner)
from core.genomic_finding import Modality  # noqa: E402
from econ.pathways.pathway import EconEligibility  # noqa: E402
from econ.qualification.value_mechanism import ValueMechanism  # noqa: E402
from risk.carrier_clinical import CLINICAL_CONTEXTS, resolve  # noqa: E402


# ── the ranking, declared with its reasoning ───────────────────────────────
#
# Scores are 1-5 judgments, stated so they can be argued with rather than
# hidden inside a sort. The divisor is risk: a pathway that is likely to
# double-count or rests on shaky parameters is worth less than its headline
# disease cost suggests.
#
# NOT ranked by disease cost. Cystic fibrosis carries the largest curated
# figure in the repository ($300,000) and ranks mid-table, because the
# ascertaining test is newborn screening and sweat chloride -- the genomic
# result is rarely what changes management.

# THE FIVE AXES THE BRIEF NAMES, and only those:
#
#   magnitude x actionability x evidence quality x parameter availability
#     x feasibility  /  double-count-and-uncertainty risk
#
# An earlier version of this table multiplied `identity` and
# `intervention_effect` instead of `parameter_availability`, and produced a
# table that argued with its own prose: DPYD was annotated "highest expected
# value once identity is repaired" and ranked 9th, below cystic fibrosis,
# which was annotated "deliberately NOT ranked first". Dropping parameter
# availability removed the axis that actually separates these candidates --
# DPYD has p_rx/p_adr/rrr/adr_cost declared with a source in
# `econ/value_of_information.py`, while FMF and Wilson disease have no
# parameter at all.
#
# IDENTITY IS NOT A MULTIPLIER. It is a fixable blocker, not a property of how
# much a pathway is worth, so multiplying by it permanently discounts a
# pathway for a defect with a known repair. It is reported separately as
# blocker distance, which is the more useful reading: how valuable, and how
# far away.
RANK_FIELDS = ("econ_magnitude", "actionability", "evidence_availability",
               "parameter_availability", "feasibility")

# Reported, not multiplied.
CONTEXT_FIELDS = ("identity", "intervention_effect")


def _score(**kw) -> dict:
    return kw


CANDIDATES: list[dict] = [
    dict(name="HLA-B*57:01 -> abacavir avoidance", modality="hla",
         owner="pgx",
         scores=_score(identity=3, actionability=5, intervention_effect=5,
                       econ_magnitude=3, evidence_availability=5,
                       feasibility=5,
                       parameter_availability=5),
         risk=1.5,
         note="The cleanest chain in the whole system: one genotype, one "
              "prescribing rule, a near-complete effect, and published "
              "cost-effectiveness. Held back only by identity -- every call "
              "here is a tag proxy, and two routes use different tags. Fix "
              "the identity and this is the first pathway to build.",
         blocker="tag-proxy identity; rs763035 vs rs2395029 discrepancy"),
    dict(name="DPYD -> fluoropyrimidine dose reduction", modality="pgx",
         owner="pgx",
         scores=_score(identity=1, actionability=5, intervention_effect=5,
                       econ_magnitude=5, evidence_availability=5,
                       feasibility=3,
                       parameter_availability=5),
         risk=2.0,
         note="The highest-consequence PGx pathway available: full-dose 5-FU "
              "in a DPYD-deficient patient can be fatal, and upfront testing "
              "has published cost-effectiveness. Scored 1 on identity "
              "because the repository records two DPYD variants with their "
              "rsIDs EXCHANGED and there is no state model at all -- "
              "economics parameters exist with nothing behind them. Ranks 4th "
              "on score and FIRST on consequence-if-wrong, so it is the "
              "clearest case where readiness rather than value is the "
              "constraint: repair the identity and it moves to the top of "
              "the list.",
         blocker="exchanged rsIDs; no entry in pgx.core.GENES"),
    dict(name="CYP2C19 -> clopidogrel alternative", modality="pgx",
         owner="pgx",
         scores=_score(identity=4, actionability=5, intervention_effect=4,
                       econ_magnitude=4, evidence_availability=5,
                       feasibility=4,
                       parameter_availability=5),
         risk=1.5,
         note="A large randomized and pharmacoeconomic literature, a clear "
              "alternative agent, and a stent population where the decision "
              "is already being made. *3 is untested, which matters in East "
              "Asian ancestry.",
         blocker="*3 untested; phase inferred; needs medication context"),
    dict(name="TPMT / NUDT15 -> thiopurine dosing", modality="pgx",
         owner="pgx",
         scores=_score(identity=3, actionability=5, intervention_effect=5,
                       econ_magnitude=4, evidence_availability=4,
                       feasibility=4,
                       parameter_availability=5),
         risk=1.5,
         note="Pre-emptive dosing avoids severe myelosuppression, and CPIC "
              "gives explicit dose fractions. *3A is defined by two variants "
              "in cis, so the haplotype is assumed rather than observed.",
         blocker="*2 untested; *3A haplotype assumed from a tag"),
    dict(name="Wilson disease -> chelation / zinc", modality="small_variant",
         owner="none",
         scores=_score(identity=2, actionability=5, intervention_effect=5,
                       econ_magnitude=5, evidence_availability=3,
                       feasibility=3,
                       parameter_availability=1),
         risk=1.5,
         note="The strongest non-PGx candidate. Untreated Wilson disease is "
              "fatal and treatment is decisive, so pre-symptomatic "
              "identification has unusually high value. The identity defect "
              "is a known strand-complement sibling-allele error with a "
              "stated repair.",
         blocker="H1069Q stored allele is a strand-complement sibling"),
    dict(name="FMF -> colchicine", modality="small_variant", owner="none",
         scores=_score(identity=5, actionability=5, intervention_effect=5,
                       econ_magnitude=4, evidence_availability=3,
                       feasibility=4,
                       parameter_availability=1),
         risk=1.5,
         note="Identity is VERIFIED for both MEFV alleles, the drug is cheap "
              "and oral, and the prevented endpoint is AA amyloidosis and "
              "renal failure. The best identity-to-actionability ratio in the "
              "carrier panel -- and the compound M694V/V726A genotype is "
              "already resolvable.",
         blocker="no FMF cost-of-illness parameter exists"),
    dict(name="HFE C282Y homozygous -> phlebotomy", modality="small_variant",
         owner="carrier",
         scores=_score(identity=5, actionability=4, intervention_effect=4,
                       econ_magnitude=3, evidence_availability=4,
                       feasibility=5,
                       parameter_availability=2),
         risk=2.5,
         note="Identity verified, a curated $40,000 anchor already exists, "
              "and this is the ONLY pathway that currently reaches the "
              "arithmetic -- so it is the cheapest to complete. The risk "
              "divisor is high for two reasons: it has a live duplicate "
              "detection route, and its penetrance is genuinely partial "
              "(25-60% in `pgx/interactions.py`'s own prose) against the "
              "generic 0.20 currently used. Needs a C282Y-specific "
              "penetrance term, not a new anchor.",
         blocker="generic p_event standing in for C282Y penetrance"),
    dict(name="SERPINA1 ZZ -> augmentation + exposure counseling",
         modality="small_variant", owner="none",
         scores=_score(identity=2, actionability=4, intervention_effect=3,
                       econ_magnitude=4, evidence_availability=3,
                       feasibility=3,
                       parameter_availability=1),
         risk=2.0,
         note="The codominant intermediate is already modeled, and the "
              "actionable content for MZ is exposure avoidance rather than "
              "therapy -- which is conditional value, not present value. ZZ "
              "augmentation therapy is expensive and its "
              "cost-effectiveness is contested, so a defensible model here "
              "will produce a smaller number than the disease cost suggests.",
         blocker="Z allele identity is a strand-complement sibling; "
                 "augmentation cost-effectiveness contested"),
    dict(name="Sickle cell disease affected states", modality="compound_gene_state",
         owner="none",
         scores=_score(identity=5, actionability=5, intervention_effect=4,
                       econ_magnitude=4, evidence_availability=4,
                       feasibility=3,
                       parameter_availability=1),
         risk=2.0,
         note="Identity verified for HbS, management is unambiguous, and the "
              "compound resolver already produces HbSC and HbS/beta-thal as "
              "single conditions. The double-count risk is real: the same "
              "person can present as two carrier findings, which is exactly "
              "what the supersession marking exists to prevent. In a "
              "high-income setting newborn screening is the ascertaining "
              "test, so the incremental value of the genomic result is "
              "smaller than the disease cost.",
         blocker="no sickle cost-of-illness key; NBS is the ascertaining test"),
    dict(name="Gaucher type 1 -> ERT / SRT", modality="small_variant",
         owner="none",
         scores=_score(identity=5, actionability=5, intervention_effect=4,
                       econ_magnitude=3, evidence_availability=2,
                       feasibility=2,
                       parameter_availability=1),
         risk=2.0,
         note="Identity verified for N370S and therapy exists, but ERT is "
              "among the most expensive drug classes in medicine, so the "
              "incremental cost-effectiveness of earlier identification is "
              "not obviously favorable and needs real modeling rather than a "
              "cost-of-illness anchor. The dual GBA/Parkinson's role also "
              "needs the two contexts kept apart.",
         blocker="ERT cost may dominate; thin CEA literature"),
    dict(name="Cystic fibrosis affected -> modulator therapy",
         modality="compound_gene_state", owner="none",
         scores=_score(identity=4, actionability=5, intervention_effect=5,
                       econ_magnitude=5, evidence_availability=3,
                       feasibility=2,
                       parameter_availability=2),
         risk=3.0,
         note="Largest curated figure in the repository ($300,000) and "
              "deliberately NOT ranked first. The ascertaining test is "
              "newborn screening plus sweat chloride, so a genomic result "
              "rarely changes management; the curated figure is disease "
              "BURDEN, not information value. Modulator pricing also makes "
              "the incremental analysis hostile. This is the clearest case "
              "for why ranking by disease cost is wrong.",
         blocker="NBS ascertains; curated figure is disease burden not "
                 "information value; modulator cost dominates"),
    dict(name="Actionable SV/CNV (whole-gene and exon deletions)",
         modality="structural_variant", owner="clinical_variants",
         scores=_score(identity=3, actionability=5, intervention_effect=4,
                       econ_magnitude=4, evidence_availability=4,
                       feasibility=1,
                       parameter_availability=4),
         risk=2.0,
         note="Reuses an existing clinical pathway rather than needing a new "
              "one -- a BRCA1 whole-gene deletion is a loss-of-function BRCA1 "
              "allele and goes to the same surveillance benefit, so the "
              "economics are already built. Feasibility scores 1 because no "
              "SV caller is wired in: this is a DETECTION project, not an "
              "economics one.",
         blocker="no SV caller in the pipeline; detection UNSUPPORTED"),
    dict(name="Hereditary fructose intolerance -> dietary exclusion",
         modality="small_variant", owner="none",
         scores=_score(identity=1, actionability=4, intervention_effect=5,
                       econ_magnitude=2, evidence_availability=2,
                       feasibility=3,
                       parameter_availability=1),
         risk=1.5,
         note="Unusual among the metabolic conditions here in NOT being on "
              "newborn-screening panels, so a genomic finding genuinely can "
              "be the ascertaining test, and the intervention is free. Held "
              "back by an unresolved allele sentinel and a thin economic "
              "literature.",
         blocker="A149P allele stored as a non-base sentinel"),
]


def rank_score(c: dict) -> float:
    prod = 1.0
    for f in RANK_FIELDS:
        prod *= c["scores"][f]
    return prod / max(c["risk"], 0.1)


_IDENTITY_READINESS = {5: "ready", 4: "minor gap", 3: "proxy identity",
                       2: "known repair", 1: "blocked"}


def blocker_distance(c: dict) -> str:
    """How far this pathway is from buildable, reported beside the score."""
    return _IDENTITY_READINESS.get(c["scores"]["identity"], "unknown")


def frontier() -> dict:
    """Count where the chain breaks, per modality and per mechanism."""
    breaks: collections.Counter = collections.Counter()
    per_modality: dict[str, collections.Counter] = {}

    # Small variants and compound states: measured from the live declarations.
    for ctx in CLINICAL_CONTEXTS.values():
        for zl, obs in (("het", GenotypeObservation(allele_count=1, ploidy=2)),
                        ("hom", GenotypeObservation(allele_count=2, ploidy=2))):
            f = resolve(ctx, obs)
            e = EconEligibility(**{**f.eligibility_kwargs(),
                                   "evaluating_route": PathwayOwner.CARRIER})
            _, status, _ = e.resolve()
            if f.identity_status != "identity_verified":
                b = "identity_not_verified"
            elif f.clinical_state.value in ("uncertain", "not_observed"):
                b = "state_unresolved"
            elif not f.assessment.actionability.is_clinically_actionable:
                b = "not_actionable"
            elif f.owner not in (PathwayOwner.NONE, PathwayOwner.CARRIER):
                b = "duplicate_suppressed_owned_elsewhere"
            elif f.parameter_fit in (ParameterFit.MISSING,
                                     ParameterFit.NOT_APPLICABLE,
                                     ParameterFit.DISEASE_POPULATION_PROXY,
                                     ParameterFit.GENERIC_PROXY):
                b = "actionable_but_unmodeled"
            elif status.carries_value:
                b = "economically_modeled"
            else:
                b = "other_refusal"
            breaks[b] += 1
            m = ("compound_gene_state"
                 if f.clinical_state.value == "compound_het_candidate"
                 else "small_variant")
            per_modality.setdefault(m, collections.Counter())[b] += 1

    # EVERY modality appears, sourced from the capability matrix. Iterating
    # only the carrier contexts reported one modality out of ten and read as
    # though the other nine had been assessed and found empty.
    from core.capability_matrix import MODALITY_CAPABILITY
    for mod, cap in MODALITY_CAPABILITY.items():
        key = mod.value
        if key in per_modality:
            continue
        if cap.detection is S_UNSUPPORTED:
            gap = "detection_unsupported"
        elif cap.economic_modeling is S_UNSUPPORTED:
            gap = "economic_modeling_unsupported"
        elif cap.clinical_interpretation is S_UNSUPPORTED:
            gap = "clinical_interpretation_unsupported"
        else:
            gap = "actionable_but_unmodeled"
        per_modality[key] = collections.Counter({gap: 0})
        breaks[gap] += 0

    # COMPUTED, not asserted. Printing "no mechanism has a modeled pathway"
    # as a literal would go stale the moment one lands.
    from econ.qualification.value_mechanism import total_by_mechanism
    mech = total_by_mechanism([])
    modeled_mechanisms = [k for k, v in mech["by_mechanism"].items()
                          if v.get("n_modeled")]

    return {"breaks": dict(breaks),
            "per_modality": {k: dict(v) for k, v in per_modality.items()},
            "modeled_mechanisms": modeled_mechanisms}


def main(rank_only: bool = False) -> None:
    if not rank_only:
        print("=" * 100)
        print("CAPABILITY MATRIX")
        print("=" * 100)
        print(f"{'modality':22s} {'detect':11s} {'ident':11s} {'clinical':11s} "
              f"{'econ':11s} {'absence?':9s} econ?")
        for r in matrix():
            print(f"{r['modality']:22s} {r['detection']:11s} "
                  f"{r['identity_verification']:11s} "
                  f"{r['clinical_interpretation']:11s} "
                  f"{r['economic_modeling']:11s} "
                  f"{str(r['may_report_absence']):9s} "
                  f"{r['may_produce_economics']}")

        fr = frontier()
        print()
        print("=" * 100)
        print("ECONOMIC COVERAGE FRONTIER  (small-variant / compound states, "
              "100 genotype-states)")
        print("=" * 100)
        order = ["economically_modeled", "actionable_but_unmodeled",
                 "duplicate_suppressed_owned_elsewhere", "not_actionable",
                 "state_unresolved", "identity_not_verified", "other_refusal"]
        for k in order:
            n = fr["breaks"].get(k, 0)
            if n:
                print(f"  {n:>4d}  {k}")
        print()
        print("  per modality (all ten; a zero count means the chain breaks "
              "before any finding is produced):")
        for mod, counts in sorted(fr["per_modality"].items()):
            inner = ", ".join(f"{k}={v}" for k, v in sorted(counts.items()))
            print(f"    {mod:22s} {inner}")
        print()
        print("  mechanisms represented:",
              ", ".join(m.value for m in ValueMechanism))
        print("  mechanisms with a modeled pathway today:",
              ", ".join(fr["modeled_mechanisms"]) or "none (computed)")

    print()
    print("=" * 100)
    print("RANKED NEXT HEOR BUILD TARGETS")
    print("=" * 100)
    print("  score = magnitude x actionability x evidence x parameter "
          "availability x feasibility / risk")
    print("  identity is reported as readiness, not multiplied: a fixable "
          "defect is not a permanent discount")
    print()
    for i, c in enumerate(sorted(CANDIDATES, key=rank_score, reverse=True), 1):
        s = c["scores"]
        print(f"{i:>2d}. {c['name']}   [score {rank_score(c):.0f}]")
        print(f"    modality={c['modality']:20s} owner={c['owner']:18s} "
              f"risk divisor={c['risk']}")
        print("    " + "  ".join(f"{k}={s[k]}" for k in RANK_FIELDS))
        print("    reported not multiplied: "
              + "  ".join(f"{k}={s[k]}" for k in CONTEXT_FIELDS)
              + f"  -> readiness: {blocker_distance(c)}")
        print(f"    blocker: {c['blocker']}")
        print()


if __name__ == "__main__":
    main("--rank" in sys.argv)
