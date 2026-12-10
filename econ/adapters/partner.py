# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The partner records of one run: the `genomelens_partner_v1` export and the partner summary, written beside the reports.

Layer: L2 economics. Phase 9 batch B5. `build(facts)` returns a `PartnerArtifacts` (`econ/adapters/rows.py`) that stage 21 carries
apart from the research result (`econ/adapters/registry.py::run_partner`) and stage 26 writes as two files of their own,
`partner_export.json` and `partner_summary.html`, never inside `report.html`, the economics payload or any personal report (project,
Phase 9). The two records are built in their own handlers, so one that fails takes nothing with it; the reason travels on the
artifacts and stage 26 logs it.

THE EXPORT (`econ/partner/partner_export.py`, through `econ/audit/cohort_pilot.py`). The run's OWN pharmacogenomic result goes in
through `per_gene=`, so `analyze_pgx` never runs a second time: a GRCh37 genome (the committed synthetic chip, and most consumer
arrays) is never re-called on GRCh38 positions, which would give wrong calls with no error (project, Phase 9: widen the pilot rather
than mark GRCh37 runs failed). The study id is a generic constant (`STUDY_ID`) and the caller is the run's own: its variant caller,
else its source type. The record holds no genotype, rsID or file name, and no per-gene call: the contract carries decisions,
beneficiaries, values and callability, not the person's pharmacogenomic profile, so the run's phenotypes go in through `per_gene=`
and never into the file (tests check the equality in memory). Per decision it gives the state, the beneficiary, the expected value
and the conditional payoff, kept apart; per gene, the callability; and `price_basis`, the price year of every dollar figure in
it, which the contract itself writes and has required since `genomelens_partner_v1.1` (project, 2026-11-22: "Keep price_basis";
this adapter added it as an unpromised block before). The dollars are 2026 US dollars (decision D-038): the gateway prices each
pathway from inputs restated from their sources' own price years (`econ/pathways/pgx/pgx_pathways.py`) at the registry's
willingness to pay.

THE SUMMARY (`econ/partner/partner_summary.py` over `econ/audit/report_payload.py`). A SECOND SOURCE OF TRUTH, rendered as a separate
model surface: the partner model's ledger gated to the genes this run read, where a pharmacogenomic gene counts only when this
run's own call puts one of its decisions in play. That is the export's rule, so the two never disagree on a pharmacogenomic pathway;
the ledger alone gates on whether a gene was typed, which would book the clopidogrel value for a normal metabolizer. Its figures are
the partner model's, not this run's economics. Ferritin is not passed, for the reason stage 18 gives (the induction-course data
presume a loaded patient), and the sex only when it is "male" or "female". `provenance` carries what the page needs to say what it
is: the surface, the price year, the gating, the run's record (`econ/audit/cohort_contract.py`, counts and states only) and, for
each dollar figure that is zero, what kind of zero it is.
"""
from __future__ import annotations

import dataclasses
from collections import Counter
from dataclasses import dataclass
from typing import Any

from econ.adapters.facts import RunFacts
from econ.adapters.rows import COMPUTED, NOT_COMPUTED, PartnerArtifacts, price_year, safe_reason

#: every econ module the partner records will call (`tests/structure/test_econ_reach_coverage.py` reads it)
MODULES = (
    "econ.audit.cohort_contract",
    "econ.audit.cohort_pilot",
    "econ.audit.report_payload",
    "econ.partner.decisions",
    "econ.partner.partner_export",
    "econ.partner.partner_summary",
)

#: The study id of every run's export: a generic constant, never a person, a file or an organization.
STUDY_ID = "local-run"
#: `PartnerSummary.provenance["surface"]` of a person's run. `report/partner_report.py` selects the run's wording by it and refuses
#: the synthetic-demonstration mode for it.
PERSON_RUN = "person_run"
#: The two kinds of zero a dollar figure on the partner page can be (`econ.lifecourse.status`: a dollar zero is never shown bare).
NONE, MODELED_ZERO = "none", "modeled zero"

_BUILDS = {"grch37": "GRCh37", "hg19": "GRCh37", "grch38": "GRCh38", "hg38": "GRCh38"}
_INDETERMINATE = frozenset({"", "IND"})


@dataclass(frozen=True)
class RunSpec:
    """What `cohort_pilot.analyze_genome` reads about this run's genome: no genotype and no file name."""

    study_id: str
    source_type: str
    genome_build: str
    intent: str = "the partner record of one run"


def genome_build(build: str | None) -> str:
    """The run's detected build as the contract spells it ("GRCh37" or "GRCh38"), else "unknown"."""
    return _BUILDS.get(str(build or "").strip().lower(), "unknown")


def source_type(facts: RunFacts) -> str:
    """"array", "wgs" or "unknown" (`core.assay`), from the input type the run recorded."""
    from core.assay import normalize
    return normalize(facts.input_type)


def caller(facts: RunFacts) -> str:
    """The run's variant caller (a VCF header names it), else its source type. Never "synthetic"."""
    attrs = getattr(facts.snps_df, "attrs", None) or {}
    name = str(attrs.get("caller_name") or "").strip()
    return name if name and name.lower() != "unknown" else source_type(facts)


def build(facts: RunFacts) -> PartnerArtifacts:
    """The partner records of this run: the validated export text and the summary record, or why each is missing."""
    used = ["econ.audit.cohort_contract", "econ.audit.cohort_pilot"]
    try:
        run, cohort_record = _run(facts)
    except Exception as e:      # never BaseException: EmissionDenied and KeyboardInterrupt still propagate
        return PartnerArtifacts(status=NOT_COMPUTED, reason=f"the run's partner record was not read ({safe_reason(e)})",
                                modules=MODULES, modules_used=tuple(used))
    problems: list[str] = []
    export_json = export_v2_json = summary = None
    try:
        export_json = _export_json(run)
        used.append("econ.partner.partner_export")
    except Exception as e:      # never BaseException
        problems.append(f"partner export not built ({safe_reason(e)})")
    try:
        export_v2_json = _export_v2_json(run, facts)
        used += ["econ.partner.decisions", "econ.partner.partner_export"]
    except Exception as e:      # never BaseException
        problems.append(f"partner export v2 not built ({safe_reason(e)})")
    try:
        summary = _summary(facts, run, cohort_record)
        used += ["econ.audit.report_payload", "econ.partner.partner_export", "econ.partner.partner_summary"]
    except Exception as e:      # never BaseException
        problems.append(f"partner summary not built ({safe_reason(e)})")
    return PartnerArtifacts(status=NOT_COMPUTED if problems else COMPUTED, reason="; ".join(problems), export_json=export_json,
                            export_v2_json=export_v2_json, summary=summary, modules=MODULES, modules_used=tuple(sorted(set(used))))


def _run(facts: RunFacts) -> tuple[Any, Any]:
    """(the `GenomeRun` of this run's own PGx result, its `CohortGenomeSummary`: the deidentified record, checked)."""
    from econ.audit.cohort_pilot import analyze_genome, summarize_genome
    spec = RunSpec(study_id=STUDY_ID, source_type=source_type(facts), genome_build=genome_build(facts.build))
    run = analyze_genome(spec, None, per_gene=dict(facts.pgx_per_gene or {}), caller=caller(facts))
    return run, summarize_genome(run)


def _export_json(run: Any) -> str:
    """The `genomelens_partner_v1` record of this run as validated JSON, its price basis included (the contract writes it).

    No per-gene call is added: the record's decisions are what this run's own calls put in play, and the calls themselves stay
    in memory. Validated first (`partner_export.validate` fails closed) and formatted as the contract's own `to_json` formats it
    (keys sorted, indent 2, strict JSON), without calling it: the emission audit (`core.artifact_emission.discover_write_sites`)
    reads any call named `to_json` as a file write, as pandas' is, and this one only builds the text stage 26 writes through
    the boundary."""
    import json

    from econ.partner import partner_export as px
    return json.dumps(px.validate(px.genome_export(run)), indent=2, sort_keys=True, allow_nan=False)


def _export_v2_json(run: Any, facts: RunFacts) -> str:
    """The `genomelens_partner_v2.0` record of this run as validated JSON: the 1.1 record under its own version, and the clinical
    decisions (the non-pharmacogenomic ones of the run's modeled total), the carrier decisions (one per gene with a pathogenic
    copy) and the carrier screen (`econ/partner/decisions.py`). Written beside the 1.1 record, which is not changed."""
    import json

    from econ.partner import decisions
    from econ.partner import partner_export as px
    record = px.genome_export_v2(run, decisions.clinical_decisions(facts.modeled_total), decisions.carrier_decisions(facts.carrier),
                                 decisions.carrier_screen(facts.carrier))
    return json.dumps(px.validate(record), indent=2, sort_keys=True, allow_nan=False)


def _in_play(run: Any) -> set[str]:
    """The PGx genes this run's own call puts in play: each gene of a decision the export lists, where the gene was typed (so the
    second gene of a two-gene decision, such as NUDT15 beside TPMT, is kept, as the ledger requires both)."""
    from econ.pathways.pgx.pgx_pathways import PATHWAYS_BY_GENE
    ids = {r.economic_benefit_id for r in run.resolutions if r.economic_benefit_id}
    typed = {g for g, r in (run.per_gene or {}).items() if (r or {}).get("callable_variants")}
    return {g for g, ps in PATHWAYS_BY_GENE.items() if any(p.economic_benefit_id in ids for p in ps)} & typed


def gated_genes(facts: RunFacts, run: Any) -> tuple[set[str], set[str]]:
    """(the genes the partner model's ledger is gated to, the PGx genes among them): the genes this run read, every PGx gene
    replaced by the ones this run's own call puts in play."""
    from econ.pathways.pgx.pgx_pathways import PATHWAYS_BY_GENE
    pgx_genes = set(run.per_gene or {}) | set(PATHWAYS_BY_GENE)
    in_play = _in_play(run)
    return (set(facts.available_genes) - pgx_genes) | in_play, in_play


def _summary(facts: RunFacts, run: Any, cohort_record: Any) -> Any:
    """The partner summary over the partner model's ledger gated to this run, with the provenance its page prints."""
    from econ.audit.report_payload import build_payload
    from econ.partner.partner_summary import build_partner_summary
    genes, in_play = gated_genes(facts, run)
    calls = {str(g): str(r.get("phenotype")) for g, r in (run.per_gene or {}).items()
             if str(r.get("phenotype_code") or "") not in _INDETERMINATE and r.get("phenotype")}
    sex = facts.sex if facts.sex in ("male", "female") else None
    payload = build_payload(sorted(genes), pgx_phenotypes=calls, sex=sex)
    summary = build_partner_summary(payload)
    return dataclasses.replace(summary, provenance={
        "surface": PERSON_RUN, "price_year": price_year(), "scope": scope_sentence(genes),
        "genes_gated": sorted(genes), "pgx_in_play": sorted(in_play),
        "run": run_record(run, cohort_record), "zero_words": zero_words(summary, payload)})


def scope_sentence(genes: set[str]) -> str:
    """What the partner model's figures cover on this run, in words the page prints (the genes named when there are few)."""
    rule = ("the genes this run read, whether or not this genome carries a variant in them, with a pharmacogenomic gene "
            "counted only where this run's own call puts one of its decisions in play (the partner export's rule)")
    if not genes:
        return f"the partner model's ledger, which evaluates no pathway for this run: it is restricted to {rule}, and none qualifies"
    named = f" ({', '.join(sorted(genes))})" if len(genes) <= 8 else ""
    return f"the partner model's ledger, restricted to {len(genes)} gene{'' if len(genes) == 1 else 's'}{named}: {rule}"


def run_record(run: Any, cohort_record: Any) -> dict[str, Any]:
    """This run's partner export in counts and states only: the `CohortGenomeSummary`, and the export's decisions by state."""
    from econ.partner.partner_export import genome_export
    states = Counter(str(p["economic_state"]) for p in genome_export(run)["pathways"])
    return {"status": cohort_record.analysis_status, "status_reason": cohort_record.status_reason,
            "genome_build": cohort_record.genome_build, "source_type": cohort_record.source_type,
            "n_findings": cohort_record.n_findings, "n_decisions": cohort_record.n_pathways,
            "by_state": dict(sorted(states.items()))}


def _quantity(payload: Any, phrase: str) -> dict[str, Any]:
    """The payload's quantity row whose label carries `phrase` (the matching `partner_summary` itself uses), else {}."""
    return next((q for q in payload.quantities or () if phrase in str(q.get("label", ""))), {})


def zero_words(summary: Any, payload: Any) -> dict[str, dict[str, str]]:
    """For each money metric of `summary` that is zero, what kind of zero it is and why: `NONE` when nothing contributes to it,
    `MODELED_ZERO` when a computed figure is zero. The summary reads a missing figure as 0.0; the payload still tells the two
    apart (its quantity is None, its contributing count 0, or no ledger row carries the figure)."""
    head = payload.headline or {}
    health = _quantity(payload, "Expected future genomic health value").get("value")
    repl = _quantity(payload, "Future testing potentially avoided")
    managed = [r for r in payload.ledger_rows or () if r.get("total_management_value") is not None]
    note = str(repl.get("note") or "").split(": ", 1)[-1].strip().rstrip(".")
    words = {
        "conditional_payoff": ((NONE, "No pathway evaluated for this run is left conditional on a trigger.")
                               if not head.get("n_contributing")
                               else (MODELED_ZERO, "The conditional payoffs evaluated for this run sum to zero.")),
        "expected_individual": ((NONE, "No pathway evaluated for this run books an expected value for the sequenced "
                                       "individual.") if health is None
                                else (MODELED_ZERO, "The expected values booked for the sequenced individual sum to zero.")),
        "expected_payer": ((MODELED_ZERO, f"{note[:1].upper()}{note[1:]}." if note else "A computed zero.")
                           if repl.get("modeled")
                           else (NONE, "No avoided test is booked for the genes this run read.")),
        "management_total": ((NONE, "No pathway evaluated for this run carries a management value.") if not managed
                             else (MODELED_ZERO, "The management values evaluated for this run sum to zero.")),
        "realized_to_date": (MODELED_ZERO, "Nothing has triggered yet."),
    }
    return {k: {"kind": kind, "why": why} for k, (kind, why) in words.items()
            if k in summary.metrics and summary.metrics[k].value == 0}
