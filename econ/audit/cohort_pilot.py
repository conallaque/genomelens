# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Run a synthetic cohort through the canonical per-genome path and aggregate.

TWO RESPONSIBILITIES, KEPT APART.

`analyze_genome` runs ONE genome through the existing chain and returns the
canonical per-genome economic resolutions. It computes no economics of its
own: `pgx.core.analyze_pgx` reads the genotypes, `pgx.state.resolve_pgx_state`
turns a phenotype into a typed finding, and `econ.gateway.resolve_all` decides
what that finding is worth. This module only wires them together and records
what happened.

`aggregate` turns many of those per-genome results into a `CohortPilotSummary`.
It counts, groups, and takes medians. The one place it adds money is guarded
by `CohortAggregate`, which refuses to be constructed for a sum across states
that are not commensurable.

FAILURE IS A RESULT, NOT AN ABSENCE. A genome that cannot be processed gets a
`CohortGenomeSummary` with status FAILED and a stated reason. It is never
dropped, because a cohort that silently omits its failures reports a success
rate of 100% by construction.
"""

from __future__ import annotations
# Restructure Phase 5: `econ.cohort_pilot` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.cohort_pilot"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "cohort_pilot", _sys.modules[__name__])

import statistics
from dataclasses import dataclass, field
from typing import Any

from econ.audit.cohort_contract import (COUNT_OF_GENOMES, COUNT_OF_PATHWAYS, FAILED,
                                  MEDIAN_ACROSS_GENOMES, PARTIAL,
                                  SHARE_OF_GENOMES, SHARE_OF_PATHWAYS, SUCCESS,
                                  SUM_OF_EXPECTED, CohortAggregate,
                                  CohortBeneficiarySummary,
                                  CohortCallabilitySummary,
                                  CohortEvidenceGapSummary,
                                  CohortGenomeSummary, CohortPathwaySummary,
                                  CohortPilotSummary,
                                  CohortValueCategorySummary)
from econ.partner.partner_summary import (COUNT, EXPECTED_PRESENT_VALUE, INDIVIDUAL,
                                  MODELED_EXPECTED, MONEY_EXPECTED,
                                  NO_BENEFICIARY, NOT_APPLICABLE,
                                  NOT_TIME_BASED)

SUPPORTED_BUILD = "GRCh38"

#: Panel callability below this is reported as a low-coverage genome rather
#: than averaged away.
CALLABILITY_THRESHOLD = 0.90

# ── canonical economic categories, in report order ─────────────────────────
CAT_EVIDENCE_QUALIFIED = "Evidence-qualified current value"
CAT_EXPECTED_FUTURE = "Expected future value"
CAT_CONDITIONAL = "Conditional on a trigger"
CAT_SCENARIO = "Illustrative / scenario only"
CAT_UNPRICED = "Surfaced but not priced"

CATEGORY_ORDER = (CAT_EVIDENCE_QUALIFIED, CAT_EXPECTED_FUTURE, CAT_CONDITIONAL,
                  CAT_SCENARIO, CAT_UNPRICED)

#: Raw eligibility status -> the partner-readable blocker class, and what
#: evidence would unlock it. Written out so a new engine status shows up as an
#: unmapped gap rather than being folded into a catch-all.
GAP_CLASSES = {
    "econ_identity_not_verified": (
        "Genomic identity not established",
        "direct typing, or a validated assay for the allele the guideline names"),
    "econ_conditional": (
        "No sourced trigger probability",
        "an incidence or prescribing rate for the clinical event that puts "
        "the decision in play"),
    "econ_not_actionable": (
        "No intervention changes the outcome",
        "a guideline or trial establishing an action that alters outcome"),
    "econ_not_actionable_at_this_genotype": (
        "Genotype below the actionability threshold",
        "genotype-specific effect estimates at this risk level"),
    "econ_no_actionable_pathway": (
        "No declared decision pathway",
        "a named clinical decision the finding would change"),
    "econ_parameter_unavailable": (
        "Economic parameter unavailable",
        "a sourced cost, utility, or effect estimate for the pathway"),
    "econ_attribution_unresolved": (
        "Usual-care comparator unresolved",
        "the rate at which usual care would find this without sequencing"),
}


@dataclass(frozen=True)
class GenomeRun:
    """What happened to one genome. Carries no genotype."""

    study_id: str
    status: str
    source_type: str
    genome_build: str
    reason: str = ""
    resolutions: tuple = ()
    per_gene: dict = field(default_factory=dict)
    intent: str = ""


def _pgx_callability(per_gene: dict) -> dict[str, float]:
    """Fraction of each gene's declared loci that produced a call."""
    out: dict[str, float] = {}
    for gene, g in (per_gene or {}).items():
        total = g.get("total_variants") or 0
        if total:
            out[gene] = round((g.get("callable_variants") or 0) / total, 4)
    return out


def analyze_genome(spec, snps_df, *, per_gene: dict | None = None,
                   caller: str = "synthetic") -> GenomeRun:
    """Run one genome through the canonical chain.

    Inclusion is checked FIRST and refuses rather than coerces: an unsupported
    build is not quietly reinterpreted on GRCh38 coordinates, because the
    coordinates would be wrong and every downstream call silently so.

    `per_gene` is a run's OWN pharmacogenomic result (`pgx_result["per_gene"]`
    from the production PGx stage, which read the genome on the build its
    intake detected). Given, it is used as it is: `analyze_pgx` is not run
    again, so no coordinate is read a second time and a GRCh37 genome is
    never re-called on GRCh38 positions, and the build gate does not apply,
    because the result already speaks the genome's own build. An empty one
    is a failure with its reason, never a genome with nothing to report.
    Left None (the synthetic cohort tools), the build gate refuses anything
    but GRCh38 and `analyze_pgx` reads `snps_df`, exactly as before.

    `caller` is recorded on each finding's provenance: the run's variant
    caller or source type. The cohort tools keep their "synthetic".
    """
    from econ.qualification.gateway import resolve_all
    from econ.pathways.pgx.pgx_pathways import PATHWAYS_BY_GENE, is_actionable_phenotype, spec_for
    from pgx.core import analyze_pgx
    from pgx.state import resolve_pgx_state

    build = getattr(spec, "genome_build", SUPPORTED_BUILD)
    if per_gene is not None:
        if not per_gene:
            return GenomeRun(spec.study_id, FAILED, spec.source_type, build,
                             reason="the run produced no pharmacogenomic "
                                    "result, so no decision could be read",
                             intent=getattr(spec, "intent", ""))
    elif build != SUPPORTED_BUILD:
        return GenomeRun(spec.study_id, FAILED, spec.source_type, build,
                         reason=getattr(spec, "unsupported_reason", "")
                         or f"unsupported genome build {build}",
                         intent=getattr(spec, "intent", ""))
    elif snps_df is None or len(snps_df) == 0:
        return GenomeRun(spec.study_id, FAILED, spec.source_type, build,
                         reason="no interpretable loci in the submitted file",
                         intent=getattr(spec, "intent", ""))
    else:
        per_gene = analyze_pgx(snps_df)["per_gene"]

    pairs = []
    for gene, pathways in PATHWAYS_BY_GENE.items():
        g = per_gene.get(gene)
        if not g:
            continue
        phenotype = g.get("phenotype_code") or ""
        state = resolve_pgx_state(gene, phenotype=phenotype,
                                  callset=spec.source_type, caller=caller)
        if state.finding is None:
            continue
        for pathway in pathways:
            # Only pathways this phenotype actually puts in play. Evaluating
            # every pathway for every genome would report a decision that
            # does not arise for this person.
            if is_actionable_phenotype(pathway, phenotype):
                pairs.append((state.finding, spec_for(pathway)))

    resolutions = tuple(resolve_all(pairs)) if pairs else ()

    # PARTIAL is a real state, not a soft failure: the genome was analyzed and
    # part of the panel could not be read, so its counts are usable and its
    # coverage is not.
    callability = _pgx_callability(per_gene)
    low = [g for g, f in callability.items() if f < CALLABILITY_THRESHOLD]
    status, reason = SUCCESS, ""
    if low:
        status = PARTIAL
        reason = (f"panel callability below {CALLABILITY_THRESHOLD:.0%} for "
                  f"{len(low)} gene(s): {', '.join(sorted(low)[:4])}")
    return GenomeRun(spec.study_id, status, spec.source_type, build,
                     reason=reason, resolutions=resolutions,
                     per_gene=per_gene, intent=getattr(spec, "intent", ""))


def _category_of(r) -> str:
    from econ.pathways.pathway import EconStatus
    from econ.qualification.value_mechanism import ValueRealizationState

    if r.realization is ValueRealizationState.SCENARIO_ONLY:
        return CAT_SCENARIO
    if r.carries_present_value:
        return CAT_EVIDENCE_QUALIFIED
    if r.eligibility_status is EconStatus.ECON_CONDITIONAL:
        if r.conditional is not None and r.conditional.probability_supported:
            return CAT_EXPECTED_FUTURE
        return CAT_CONDITIONAL
    return CAT_UNPRICED


def summarize_genome(run: GenomeRun) -> CohortGenomeSummary:
    """Collapse one run to its deidentified cohort record."""
    if run.status == FAILED:
        return CohortGenomeSummary(
            study_id=run.study_id, analysis_status=FAILED,
            source_type=run.source_type, genome_build=run.genome_build,
            status_reason=run.reason)

    cats = [_category_of(r) for r in run.resolutions]
    # Distinct benefit ids, because a decision reached by two genomic routes
    # is one decision. Ordered for determinism.
    benefit_ids = tuple(sorted({r.economic_benefit_id
                                for r in run.resolutions
                                if r.economic_benefit_id}))
    gaps = tuple(sorted({GAP_CLASSES.get(r.eligibility_status.value,
                                         (r.eligibility_status.value, ""))[0]
                         for r in run.resolutions
                         if _category_of(r) in (CAT_UNPRICED, CAT_CONDITIONAL)}))
    pv = [r.nmb for r in run.resolutions if r.carries_present_value
          and r.nmb is not None]
    from econ.qualification.gateway import total_present_value
    totals = total_present_value(list(run.resolutions))

    return CohortGenomeSummary(
        study_id=run.study_id,
        analysis_status=run.status,
        source_type=run.source_type,
        genome_build=run.genome_build,
        status_reason=run.reason,
        n_findings=len({r.finding_id for r in run.resolutions}),
        n_pathways=len(benefit_ids),
        n_present_value=cats.count(CAT_EVIDENCE_QUALIFIED),
        n_conditional=cats.count(CAT_CONDITIONAL),
        n_scenario=cats.count(CAT_SCENARIO),
        n_unpriced=cats.count(CAT_UNPRICED),
        present_value_nmb=(sum(pv) if pv else None),
        conditional_value_if_triggered=(
            totals["conditional_value_if_triggered"] or None),
        benefit_ids=benefit_ids,
        module_callability=_pgx_callability(run.per_gene),
        evidence_gaps=gaps)


__all__ = ["GenomeRun", "analyze_genome", "summarize_genome",
           "CALLABILITY_THRESHOLD", "SUPPORTED_BUILD", "GAP_CLASSES",
           "CATEGORY_ORDER", "CAT_EVIDENCE_QUALIFIED", "CAT_EXPECTED_FUTURE",
           "CAT_CONDITIONAL", "CAT_SCENARIO", "CAT_UNPRICED"]


# ── aggregation ────────────────────────────────────────────────────────────

def _median(values):
    return round(statistics.median(values), 4) if values else None


def _pathway_prevalence(runs) -> tuple[CohortPathwaySummary, ...]:
    """One row per clinical decision, counted once per genome.

    Keyed on `economic_benefit_id`, so two genomic routes to one decision
    (TPMT and NUDT15 both reaching thiopurine dosing) produce one row and one
    genome count, not two.
    """
    acc: dict[str, dict[str, Any]] = {}
    for run in runs:
        if run.status == FAILED:
            continue
        seen_here: dict[str, Any] = {}
        for r in run.resolutions:
            bid = r.economic_benefit_id
            if not bid:
                continue
            # Strongest identity wins the row's description.
            prev = seen_here.get(bid)
            if prev is None or (r.identity_status == "identity_verified"
                                and prev.identity_status != "identity_verified"):
                seen_here[bid] = r
        for bid, r in seen_here.items():
            e = acc.setdefault(bid, {
                "label": r.clinical_pathway_id or bid,
                "mechanism": r.value_mechanism.value,
                "beneficiary": r.beneficiary,
                "identity": r.identity_status,
                "category": _category_of(r),
                "genomes": 0, "expected": [], "conditional": [],
                "attribution": ("resolved"
                                if r.genomic_incremental_nmb is not None
                                else "unresolved"),
            })
            e["genomes"] += 1
            if r.carries_present_value and r.nmb is not None:
                e["expected"].append(float(r.nmb))
            if r.conditional and r.conditional.value_if_triggered is not None:
                e["conditional"].append(float(r.conditional.value_if_triggered))

    rows = [CohortPathwaySummary(
        pathway_label=v["label"], benefit_id=bid, mechanism=v["mechanism"],
        beneficiary=v["beneficiary"], n_genomes=v["genomes"],
        value_state=v["category"], identity_status=v["identity"],
        genomic_attribution=v["attribution"],
        expected_values=tuple(v["expected"]),
        conditional_values=tuple(v["conditional"]))
        for bid, v in acc.items()]
    return tuple(sorted(rows, key=lambda r: (-r.n_genomes, r.pathway_label)))


def _categories(runs, total_pathways: int) -> tuple[CohortValueCategorySummary, ...]:
    counts: dict[str, int] = {c: 0 for c in CATEGORY_ORDER}
    genomes: dict[str, set] = {c: set() for c in CATEGORY_ORDER}
    values: dict[str, list] = {c: [] for c in CATEGORY_ORDER}
    for run in runs:
        if run.status == FAILED:
            continue
        for bid in {r.economic_benefit_id for r in run.resolutions if
                    r.economic_benefit_id}:
            rows = [r for r in run.resolutions if r.economic_benefit_id == bid]
            cat = _category_of(rows[0])
            counts[cat] += 1
            genomes[cat].add(run.study_id)
            if cat == CAT_EVIDENCE_QUALIFIED and rows[0].nmb is not None:
                values[cat].append(float(rows[0].nmb))
    return tuple(CohortValueCategorySummary(
        category=c, n_pathways=counts[c], n_genomes=len(genomes[c]),
        share_of_pathways=(round(counts[c] / total_pathways, 4)
                           if total_pathways else 0.0),
        values=tuple(values[c])) for c in CATEGORY_ORDER)


def _callability(runs) -> tuple[CohortCallabilitySummary, ...]:
    """Per-gene SNP callability, with structural completeness kept separate."""
    from pgx.state import PGX_CAPABILITY

    per_gene: dict[str, list] = {}
    for run in runs:
        if run.status == FAILED:
            continue
        for gene, frac in _pgx_callability(run.per_gene).items():
            per_gene.setdefault(gene, []).append(frac)

    out = []
    for gene, fracs in sorted(per_gene.items()):
        cap = PGX_CAPABILITY.get(gene)
        # A gene needing copy number that cannot measure it is NEVER
        # structurally complete, however well its SNPs are called.
        structural = None
        note = ""
        if cap is not None and cap.requires_copy_number:
            structural = 0 if not cap.copy_number_available else len(fracs)
            note = ("copy number is not measured, so a duplication- or "
                    "deletion-driven phenotype cannot be identified from "
                    "these loci at any depth")
        out.append(CohortCallabilitySummary(
            module=gene, n_genomes=len(fracs),
            median_callable_fraction=_median(fracs),
            min_callable_fraction=round(min(fracs), 4),
            max_callable_fraction=round(max(fracs), 4),
            n_below_threshold=sum(1 for f in fracs
                                  if f < CALLABILITY_THRESHOLD),
            threshold=CALLABILITY_THRESHOLD,
            structurally_complete=structural, structural_note=note))
    return tuple(out)


def _evidence_gaps(runs) -> tuple[CohortEvidenceGapSummary, ...]:
    acc: dict[str, dict] = {}
    for run in runs:
        if run.status == FAILED:
            continue
        for r in run.resolutions:
            if _category_of(r) in (CAT_EVIDENCE_QUALIFIED, CAT_EXPECTED_FUTURE):
                continue
            label, unlocks = GAP_CLASSES.get(
                r.eligibility_status.value, (r.eligibility_status.value, ""))
            e = acc.setdefault(label, {"pathways": set(), "genomes": set(),
                                       "unlocks": unlocks})
            e["pathways"].add((run.study_id, r.economic_benefit_id))
            e["genomes"].add(run.study_id)
    rows = [CohortEvidenceGapSummary(
        gap_class=k, n_pathways=len(v["pathways"]),
        n_genomes=len(v["genomes"]), unlocks=v["unlocks"])
        for k, v in acc.items()]
    return tuple(sorted(rows, key=lambda r: (-r.n_pathways, r.gap_class)))


def _beneficiaries(runs) -> tuple[CohortBeneficiarySummary, ...]:
    acc: dict[str, dict] = {}
    for run in runs:
        if run.status == FAILED:
            continue
        for bid in {r.economic_benefit_id for r in run.resolutions
                    if r.economic_benefit_id}:
            r = next(x for x in run.resolutions if x.economic_benefit_id == bid)
            e = acc.setdefault(r.beneficiary, {"p": 0, "g": set(), "v": []})
            e["p"] += 1
            e["g"].add(run.study_id)
            if r.carries_present_value and r.nmb is not None:
                e["v"].append(float(r.nmb))
    return tuple(sorted(
        (CohortBeneficiarySummary(
            beneficiary=k, n_pathways=v["p"], n_genomes=len(v["g"]),
            expected_value_total=(round(sum(v["v"]), 2) if v["v"] else None))
         for k, v in acc.items()),
        key=lambda b: -b.n_pathways))


def aggregate(runs, *, pilot_id: str = "SYNTHETIC-PILOT-001") -> CohortPilotSummary:
    """Build the cohort summary. Counts and medians; one guarded sum."""
    # SUBMITTED IS COUNTED FROM THE INPUT, NOT FROM THE SUMMARIES.
    # Deriving it from `summaries` made the reconciliation self-consistent and
    # therefore vacuous: dropping a failed genome reduced the denominator and
    # the numerator together, so submitted still equalled success + partial +
    # failed and the check passed while a genome had vanished.
    all_runs = tuple(runs)
    n_submitted = len(all_runs)
    summaries = tuple(summarize_genome(r) for r in all_runs)
    if len(summaries) != n_submitted:
        raise ValueError(
            f"{n_submitted} genomes submitted but {len(summaries)} summarized; "
            f"a cohort may not drop a genome")
    n = n_submitted
    analyzed = [s for s in summaries if s.analyzed]
    pathways = _pathway_prevalence(all_runs)
    total_pathway_instances = sum(p.n_genomes for p in pathways)

    aggregates: dict[str, CohortAggregate] = {}

    def count(key, label, value, basis, qualification=""):
        aggregates[key] = CohortAggregate(
            key=key, label=label, value=value, metric_type=COUNT,
            beneficiary_scope=NO_BENEFICIARY, time_basis=NOT_TIME_BASED,
            realization_state=NOT_APPLICABLE, aggregation_basis=basis,
            cohort_size=n, qualification=qualification)

    count("genomes_submitted", "Genomes submitted", n, COUNT_OF_GENOMES)
    count("genomes_analyzed", "Genomes analyzed", len(analyzed), COUNT_OF_GENOMES)
    count("genomes_failed", "Genomes that could not be processed",
          sum(1 for s in summaries if s.analysis_status == FAILED),
          COUNT_OF_GENOMES)
    count("genomes_partial", "Genomes analyzed with reduced coverage",
          sum(1 for s in summaries if s.analysis_status == PARTIAL),
          COUNT_OF_GENOMES)
    count("genomes_with_pathway", "Genomes with at least one decision pathway",
          sum(1 for s in analyzed if s.n_pathways > 0), COUNT_OF_GENOMES)
    count("distinct_pathways", "Distinct clinical decisions surfaced",
          len(pathways), COUNT_OF_PATHWAYS)
    count("pathway_instances", "Decision pathways across all genomes",
          total_pathway_instances, COUNT_OF_PATHWAYS)

    # The expected-value sum is attempted ONLY over genomes carrying present
    # value. Where none do, no money aggregate is constructed at all -- an
    # empty sum would render as $0, which is a claim that acting is worth
    # nothing rather than a statement that nothing is yet bookable.
    pv = [s.present_value_nmb for s in analyzed
          if s.present_value_nmb is not None]
    if pv:
        aggregates["expected_value_sum"] = CohortAggregate(
            key="expected_value_sum",
            label="Sum of individual expected present values",
            value=round(sum(pv), 2), metric_type=MONEY_EXPECTED,
            beneficiary_scope=INDIVIDUAL, time_basis=EXPECTED_PRESENT_VALUE,
            realization_state=MODELED_EXPECTED,
            aggregation_basis=SUM_OF_EXPECTED, cohort_size=len(pv),
            qualification=("Added only across expected present values, each "
                           "already probability-weighted and discounted, and "
                           "each scoped to the sequenced individual."),
            limitations=(
                "population-average parameters, not individual predictions",
                "a synthetic cohort is not a sample of any population",
                "not a population return on investment",
            ))
        aggregates["expected_value_median"] = CohortAggregate(
            key="expected_value_median",
            label="Median expected present value per genome",
            value=_median(pv), metric_type=MONEY_EXPECTED,
            beneficiary_scope=INDIVIDUAL, time_basis=EXPECTED_PRESENT_VALUE,
            realization_state=MODELED_EXPECTED,
            aggregation_basis=MEDIAN_ACROSS_GENOMES, cohort_size=len(pv),
            qualification=("Median across genomes that carry a bookable "
                           "present value; genomes carrying none are not "
                           "counted as zero."))

    reconciliation = {
        "submitted": n_submitted,
        "success": sum(1 for s in summaries if s.analysis_status == SUCCESS),
        "partial": sum(1 for s in summaries if s.analysis_status == PARTIAL),
        "failed": sum(1 for s in summaries if s.analysis_status == FAILED),
        "pathway_instances": total_pathway_instances,
        "category_instances": 0,
        "n_genomes_carrying_present_value": len(pv),
    }
    categories = _categories(all_runs, total_pathway_instances)
    reconciliation["category_instances"] = sum(c.n_pathways for c in categories)
    reconciliation["status_reconciles"] = (
        reconciliation["success"] + reconciliation["partial"]
        + reconciliation["failed"] == n)
    reconciliation["pathways_reconcile"] = (
        reconciliation["category_instances"] == total_pathway_instances)

    return CohortPilotSummary(
        pilot_id=pilot_id, cohort_size=n, genomes=summaries,
        aggregates=aggregates, pathways=pathways, categories=categories,
        callability=_callability(all_runs), evidence_gaps=_evidence_gaps(all_runs),
        beneficiaries=_beneficiaries(all_runs), reconciliation=reconciliation)


__all__ += ["aggregate"]
