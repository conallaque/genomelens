# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Legacy and qualified economics, side by side, with the difference explained.

WHY NOT JUST MIGRATE. `EconomicResultGateway.build()` raises when a required
dimension is not declared. That is correct for new code and unusable as a
drop-in: most live producers cannot yet say what their comparator or their
attribution status is, so wiring them directly converts a silent wrong answer
into a loud broken build across the whole suite.

So the qualified result is emitted ALONGSIDE the legacy one and the legacy
headline value is left alone by default. Producers migrate one at a time under
`dual`, each gaining a real dimension statement instead of an exception.

    legacy    -- what the repository shipped. Unchanged.
    qualified -- the same question, answered through the qualification gate.
    dual      -- both, plus reconciliation metadata naming the difference.

THE CATEGORIES. A legacy/qualified gap is not automatically a bug, and calling
every gap a bug is how a correctness pass loses credibility. Seven of the eight
categories below describe differences that are CORRECT:

    SAME_QUESTION_SAME_RESULT   agreement. The common case, and the one worth
                                counting so the others stay in proportion.
    SAME_QUESTION_NUMERIC_DIFF  same question, different arithmetic.
    DIFFERENT_QUESTION          the legacy number answers something else --
                                usually total pathway value where the
                                qualified one answers genomic-attributable
                                value. Not a discrepancy at all.
    LEGACY_OVER_ATTRIBUTION     legacy credited the genome with a change
                                ordinary care would have reached anyway.
    UNRESOLVED_EVIDENCE         the qualified path declines because an input
                                is missing. The legacy number is not thereby
                                wrong; it is unsupported.
    SYNTHETIC                   the qualified path marks fabricated inputs.
    DUPLICATE_ELIMINATED        the qualified path collapsed two rows that
                                were one decision.
    BUG                         reserved, and deliberately hard to reach. A
                                difference only lands here when no other
                                category explains it.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.dual_run` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.dual_run"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "dual_run", _sys.modules[__name__])

import enum
from dataclasses import dataclass, field

from econ.qualification.result_qualification import ResultQualification


class Mode(enum.Enum):
    LEGACY = "legacy"
    QUALIFIED = "qualified"
    DUAL = "dual"

    @classmethod
    def parse(cls, value) -> "Mode":
        if isinstance(value, cls):
            return value
        try:
            return cls(str(value or "dual").strip().lower())
        except ValueError:
            raise ValueError(
                f"unknown economics mode {value!r}; "
                f"expected one of {[m.value for m in cls]}") from None

    @property
    def emits_legacy(self) -> bool:
        return self in (Mode.LEGACY, Mode.DUAL)

    @property
    def emits_qualified(self) -> bool:
        return self in (Mode.QUALIFIED, Mode.DUAL)


class Difference(enum.Enum):
    SAME_QUESTION_SAME_RESULT = "same_question_same_result"
    SAME_QUESTION_NUMERIC_DIFF = "same_question_numeric_difference"
    DIFFERENT_QUESTION = "different_question"
    LEGACY_OVER_ATTRIBUTION = "legacy_over_attribution"
    UNRESOLVED_EVIDENCE = "unresolved_evidence"
    SYNTHETIC = "synthetic"
    DUPLICATE_ELIMINATED = "duplicate_eliminated"
    BUG = "bug"

    @property
    def is_a_defect(self) -> bool:
        """Only one of the eight is. Treating every gap as a bug would make
        the reconciliation useless as a triage tool."""
        return self in (Difference.LEGACY_OVER_ATTRIBUTION, Difference.BUG)


#: The payload schema version. Legacy consumers keep reading the legacy keys;
#: a consumer that understands qualification looks for this.
PAYLOAD_VERSION = "economics_v2"


@dataclass(frozen=True)
class Reconciliation:
    """One pathway, both answers, and why they differ."""

    pathway: str
    legacy_value: float | None
    qualified_value: float | None
    legacy_semantics: str
    qualification: str
    genomic_attributable: bool | None
    management_only: bool | None
    comparator_established: bool
    evidence_complete: bool
    category: Difference
    difference_reason: str
    unresolved_dimensions: tuple[str, ...] = field(default_factory=tuple)

    @property
    def delta(self) -> float | None:
        if self.legacy_value is None or self.qualified_value is None:
            return None
        return round(self.qualified_value - self.legacy_value, 4)

    def as_dict(self) -> dict:
        return {"pathway": self.pathway,
                "legacy_value": self.legacy_value,
                "qualified_value": self.qualified_value,
                "delta": self.delta,
                "legacy_semantics": self.legacy_semantics,
                "qualification": self.qualification,
                "genomic_attributable": self.genomic_attributable,
                "management_only": self.management_only,
                "comparator_established": self.comparator_established,
                "evidence_complete": self.evidence_complete,
                "category": self.category.value,
                "is_a_defect": self.category.is_a_defect,
                "difference_reason": self.difference_reason,
                "unresolved_dimensions": list(self.unresolved_dimensions)}


def classify(*, legacy_value, qualified_value, qualification: str,
             comparator_established: bool, attribution_established: bool,
             unresolved: tuple[str, ...] = (),
             duplicate_collapsed: bool = False) -> Difference:
    """Pick the category. Ordered so BUG is only reached last.

    The ordering is the policy. `DUPLICATE_ELIMINATED` outranks everything
    because a collapsed row explains the whole gap; `UNRESOLVED_EVIDENCE`
    comes before the numeric comparison because there is no qualified number
    to compare; and `BUG` is unreachable while any other category applies.
    """
    if duplicate_collapsed:
        return Difference.DUPLICATE_ELIMINATED
    if qualification == ResultQualification.SYNTHETIC.value:
        return Difference.SYNTHETIC
    if qualified_value is None:
        return Difference.UNRESOLVED_EVIDENCE
    if not attribution_established and legacy_value is not None \
            and qualified_value < legacy_value:
        # Legacy claimed more than the genome can be credited with.
        return Difference.LEGACY_OVER_ATTRIBUTION
    if not comparator_established:
        # Without a modeled counterfactual the two numbers are not even
        # answering the same question, whatever their values.
        return Difference.DIFFERENT_QUESTION
    if legacy_value is None:
        return Difference.DIFFERENT_QUESTION
    if abs(qualified_value - legacy_value) < 1e-9:
        return Difference.SAME_QUESTION_SAME_RESULT
    return Difference.SAME_QUESTION_NUMERIC_DIFF


def reconcile_rows(rows: list[dict], *,
                   legacy_key: str = "outcome_value") -> list[Reconciliation]:
    """Build the §15 table from live economic rows.

    The qualified value is the legacy one WHEN the gate passes and `None`
    when it does not — deliberately. Publishing a different number under the
    same name would be a second unexplained figure, which is the defect this
    repository already records costing $1,560.
    """
    out: list[Reconciliation] = []
    for f in rows:
        detail = f.get("result_qualification_detail") or {}
        dims = {d["dimension"]: d for d in detail.get("dimensions", ())}
        comp = bool(dims.get("comparator", {}).get("established"))
        attr = bool(dims.get("attribution", {}).get("established"))
        qual = f.get("result_qualification") or "unstated"
        bookable = bool(f.get("result_bookable"))
        legacy = f.get(legacy_key)
        legacy = float(legacy) if isinstance(legacy, (int, float)) else None
        qualified = legacy if bookable else None
        dup = bool(f.get("duplicate_routes_collapsed"))
        cat = classify(legacy_value=legacy, qualified_value=qualified,
                       qualification=qual, comparator_established=comp,
                       attribution_established=attr,
                       duplicate_collapsed=dup)
        unresolved = tuple(f.get("result_unresolved_dimensions") or ())
        reason = (f.get("result_qualification_reason")
                  or detail.get("rule", ""))
        out.append(Reconciliation(
            pathway=(f.get("canonical_benefit_id")
                     or f.get("economic_pathway_id")
                     or f.get("finding", ""))[:80],
            legacy_value=legacy, qualified_value=qualified,
            legacy_semantics=(
                "curated averted-event value for this drug-gene pair; "
                "no usual-care counterfactual"),
            qualification=qual, genomic_attributable=attr or None,
            management_only=(not attr) or None,
            comparator_established=comp,
            evidence_complete=(qual ==
                               ResultQualification.EVIDENCE_QUALIFIED.value),
            category=cat, difference_reason=reason,
            unresolved_dimensions=unresolved))
    return out


def dual_payload(rows: list[dict], *, mode="dual") -> dict:
    """Legacy keys, qualified keys and reconciliation, per `mode`.

    Legacy keys are never removed and the legacy headline is never replaced:
    §14 says not to change the reference-case value by default yet, and a
    migration that silently moves the headline is how a correctness pass
    becomes a regression.
    """
    m = Mode.parse(mode)
    recs = reconcile_rows(rows)
    payload: dict = {"payload_version": PAYLOAD_VERSION,
                     "economics_mode": m.value}
    if m.emits_legacy:
        payload["legacy"] = {
            "n_rows": len(rows),
            "total_outcome_value": round(sum(
                float(f["outcome_value"]) for f in rows
                if isinstance(f.get("outcome_value"), (int, float))), 2),
            "note": ("unchanged. This is what the repository shipped and "
                     "what the headline still uses."),
        }
    if m.emits_qualified:
        payload["qualified"] = {
            "n_rows": len(rows),
            "n_bookable": sum(1 for f in rows if f.get("result_bookable")),
            "total_bookable_value": round(sum(
                float(f["outcome_value"]) for f in rows
                if f.get("result_bookable")
                and isinstance(f.get("outcome_value"), (int, float))), 2),
            "note": ("only rows passing the qualification gate contribute. "
                     "A zero total means no pathway is modeled end to "
                     "end — NOT that the genome carries no risk."),
        }
    if m is Mode.DUAL:
        by_cat: dict[str, int] = {}
        for r in recs:
            by_cat[r.category.value] = by_cat.get(r.category.value, 0) + 1
        payload["reconciliation"] = {
            "rows": [r.as_dict() for r in recs],
            "by_category": by_cat,
            "n_defects": sum(1 for r in recs if r.category.is_a_defect),
            "headline_changed": False,
            "note": ("the qualified total is not a correction of the legacy "
                     "total. Where they differ, `category` says why, and "
                     "only `legacy_over_attribution` and `bug` are "
                     "defects."),
        }
    return payload
