# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Exact economic disposition for every emitted finding.

THE TARGET IS CLASSIFICATION, NOT MONETIZATION. 36 of 36 classified and
zero unclassified is the bar; "36 of 36 valued" would be a worse outcome
reached by inventing numbers. `DEFENSIBLY_MONETIZED` is reported
separately and is deliberately small.

WHY A SEPARATE TAXONOMY FROM `QualificationBlocker`. That enum answers
"why is this quantity not a number?" per RESULT -- a technical question
about one computation. This answers "what IS this finding, economically?"
per FINDING, which is what a reader asks. One finding can produce several
results; a finding excluded because it belongs to another beneficiary is
not the same kind of thing as a result blocked on a missing comparator,
and flattening them loses the distinction that matters to a reader.

EVERY CATEGORY HERE IS TERMINAL. None is a staging area. Where a
disposition can change, `is_closable` says how.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.finding_disposition` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.finding_disposition"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "finding_disposition", _sys.modules[__name__])

from enum import Enum


class FindingDisposition(Enum):
    """What a finding is, economically. Exhaustive and mutually exclusive."""

    VALUED = "valued"
    """A defensible expected present value is booked."""

    CONDITIONAL = "conditional"
    """Real value contingent on a circumstance that has not occurred -- a
    medication not taken, a pregnancy not planned. A conditional payoff is
    reported; the expected value awaits the trigger, not more evidence."""

    REPRODUCTIVE_ONLY = "reproductive_only"
    """Value accrues to a prospective child and is reported in its own
    arm. Nothing is missing."""

    DELIBERATELY_NOT_MONETIZED = "deliberately_not_monetized"
    """A policy decision about what this engine will price."""

    NO_ACTION_INDICATED = "no_action_indicated"
    """The finding is real and creates no action for this person, so there
    is nothing to value -- an asymptomatic incidental with no workup."""

    EVIDENCE_GAP = "evidence_gap"
    """A named parameter is unsourced. Research could close it."""

    MODEL_GAP = "model_gap"
    """Parameters exist; no defensible model connects them to a value.
    A comparator arm is the usual case -- no measurement closes it."""

    SCENARIO_MODEL = "scenario_model"
    """Two credible comparators exist and answer DIFFERENT questions, so
    both are modeled and neither is averaged into the other.

    Distinct from MODEL_CONFLICT, which asserts the two disagree. For
    CYP2C19 they do not: TAILOR-PCI prices MACE aversion against
    conventional clopidogrel and POPular Genetics prices de-escalation
    against universal potent P2Y12. Those are different clinical
    questions with different comparators, and US practice is split
    roughly in half between them, so one scenario cannot stand for the
    population and averaging them would combine incomparable strategies."""

    MODEL_CONFLICT = "model_conflict"
    """Two models disagree materially and neither has been shown
    authoritative. Reporting either alone would pick a winner by
    omission."""

    NOT_ECONOMICALLY_APPLICABLE = "not_economically_applicable"
    """The finding is genuine and economics is the wrong frame -- a trait,
    an ancestry result, a wellness observation."""

    INSUFFICIENT_GENOMIC_CONFIDENCE = "insufficient_genomic_confidence"
    """The genomic call itself is not strong enough to price: a tag proxy
    where typing is required, a copy number not assayed."""

    DUPLICATE_PATHWAY = "duplicate_pathway"
    """The same clinical decision is credited elsewhere. Counting it here
    would monetize one prevented event twice."""

    SUPERSEDED = "superseded"
    """A later pathway replaces this one; kept for provenance."""

    REFUSED_OR_ERROR = "refused_or_error"
    """Deliberately withheld under an evidence gate, or a genuine failure."""

    @property
    def is_monetized(self) -> bool:
        return self is FindingDisposition.VALUED

    @property
    def is_closable(self) -> bool:
        """Whether evidence or modeling could move this disposition.

        The six that cannot are terminal by nature rather than by our
        current state of knowledge, and keeping them apart is what stops a
        principled refusal being carried as a backlog item forever.
        """
        return self in (FindingDisposition.EVIDENCE_GAP,
                        FindingDisposition.MODEL_GAP,
                        FindingDisposition.MODEL_CONFLICT,
                        FindingDisposition.SCENARIO_MODEL,
                        FindingDisposition.INSUFFICIENT_GENOMIC_CONFIDENCE)


#: How a QualificationBlocker on a result maps to a finding's disposition.
#: Ordered decisions live here rather than in a chain of ifs so the mapping
#: is inspectable and testable as data.
_FROM_BLOCKER = {
    "separate_beneficiary_arm": FindingDisposition.REPRODUCTIVE_ONLY,
    "price_substitution_only": FindingDisposition.NOT_ECONOMICALLY_APPLICABLE,
    "analysis_basis_not_qualification":
        FindingDisposition.NOT_ECONOMICALLY_APPLICABLE,
    "quantity_not_produced": FindingDisposition.MODEL_GAP,
    "no_usual_care_comparator": FindingDisposition.MODEL_GAP,
    # NOT A CONFLICT. The two published arms answer different questions
    # against different comparators; both are modeled as scenarios.
    "comparator_identified_not_transferable": FindingDisposition.SCENARIO_MODEL,
    # A DERIVED QUANTITY FOLLOWS ITS INPUTS. This NMB is unresolved only
    # because its ΔQALY and ΔCost are, so counting it as an independent
    # MODEL_GAP reported one problem three times.
    "inherited_from_component": FindingDisposition.SCENARIO_MODEL,
    "no_survival_evidence": FindingDisposition.EVIDENCE_GAP,
    "identity_not_verified": FindingDisposition.REFUSED_OR_ERROR,
    "policy_withheld": FindingDisposition.DELIBERATELY_NOT_MONETIZED,
    "not_person_specifiable": FindingDisposition.EVIDENCE_GAP,
    "parameter_unsourced": FindingDisposition.EVIDENCE_GAP,
    "load_bearing_assumption": FindingDisposition.EVIDENCE_GAP,
}


def _is_conditional_pgx(result) -> bool:
    """A pharmacogenomic result whose value is contingent on exposure.

    These were 26 of 27 MODEL_GAPs. The label was accurate about the OLD
    engine -- no two-arm model existed -- and wrong about the pathway,
    which is conditional rather than unmodellable. Now that
    `econ/conditional_pgx_model.py` runs, the disposition follows the
    model rather than the engine's former shape.
    """
    return _pgx_disposition(result) is FindingDisposition.CONDITIONAL


def _pgx_disposition(result):
    """Disposition for a pharmacogenomic row, or None if it is not one.

    CONDITIONAL MEANS REAL VALUE AWAITING A TRIGGER, and that is a claim
    about the evidence, not just about the drug not being taken. Where
    the intervention effect was looked for and NOT found -- SLCO1B1
    myopathy events, CYP3A5 rejection -- the pathway is not waiting on a
    prescription, it is waiting on evidence that may never arrive.
    Filing those as CONDITIONAL would promise a payoff trials refuted.
    """
    if getattr(result, "mechanism", "") != "pharmacogenomic":
        return None
    from econ.research.conditional_pgx_model import build
    from econ.totals.health_economics import PGX_ECONOMICS
    bid = str(getattr(result, "benefit_id", "") or "")
    for gene, spec in PGX_ECONOMICS.items():
        drug = str(spec.get("drug", "")).split("/")[0].strip().lower()
        if gene.lower() in bid.lower() or (drug and drug in bid.lower()):
            m = build(gene=gene, drug=spec.get("drug", ""), spec=spec,
                      exposure_probability=spec.get("p_rx"))
            if not m.executed:
                return FindingDisposition.REFUSED_OR_ERROR
            return (FindingDisposition.CONDITIONAL if m.effect_supported
                    else FindingDisposition.EVIDENCE_GAP)
    # A pharmacogenomic row this table does not name still has the shape
    # of a conditional pathway; what it lacks is a pair-specific model.
    return FindingDisposition.CONDITIONAL


def unique_pathways(results) -> dict:
    """Distinct economic pathways behind the display rows.

    26 PGx rows are 13 gene-drug pathways seen twice, once as NMB and once
    as ΔCost. Counting display rows as independent models would make the
    economics look twice its real size, and the aggregation layer must
    know the difference even if the report shows both.
    """
    seen: dict[str, list] = {}
    for r in results:
        key = (str(getattr(r, "benefit_id", "") or "")
               or f"{getattr(r, 'mechanism', '')}:{getattr(r, 'arm', '')}")
        seen.setdefault(key, []).append(r)
    return {
        "display_rows": len(list(results)),
        "unique_pathways": len(seen),
        "rows_per_pathway": {k: len(v) for k, v in seen.items()},
        "duplicated": {k: len(v) for k, v in seen.items() if len(v) > 1},
    }


def disposition_for(result) -> FindingDisposition:
    """Classify one EconomicResult. Never returns None.

    Exhaustiveness is the contract: an unmapped blocker falls to
    REFUSED_OR_ERROR rather than to an UNCLASSIFIED bucket, because a
    result nobody can classify IS an error in this engine, and calling it
    one is more useful than leaving a hole in the accounting.
    """
    if getattr(result, "bookable", False):
        return FindingDisposition.VALUED
    if (getattr(result, "payoff_if_triggered", None) is not None
            and getattr(result, "value", None) is None):
        return FindingDisposition.CONDITIONAL
    pgx = _pgx_disposition(result)
    if pgx is not None:
        return pgx
    blocker = getattr(result, "blocker", None)
    if blocker is None:
        return FindingDisposition.REFUSED_OR_ERROR
    return _FROM_BLOCKER.get(blocker.value, FindingDisposition.REFUSED_OR_ERROR)


def accounting(results) -> dict:
    """Full disposition table. Sums to the number of results, always."""
    counts = {d: 0 for d in FindingDisposition}
    for r in results:
        counts[disposition_for(r)] += 1
    total = sum(counts.values())
    return {
        "total_findings": total,
        "economically_classified": total,   # exhaustive by construction
        "unclassified": 0,
        "defensibly_monetized": counts[FindingDisposition.VALUED],
        "by_disposition": {d.value: n for d, n in counts.items()},
        "closable": sum(n for d, n in counts.items() if d.is_closable),
        "terminal": sum(n for d, n in counts.items()
                        if not d.is_closable and n),
    }
