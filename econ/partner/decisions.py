# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The clinical and carrier decisions of one run, for the version 2.0 partner record (milestone C15, 2026-11-23).

Layer: L2 economics, called by `econ/adapters/partner.py`. It reads values the run already holds (`RunFacts`: the modeled total and
the carrier result) and returns plain lists that `econ/partner/partner_export.py::genome_export_v2` puts in the record and
`validate` checks. It computes no economics of its own: a decision's state and figure are the engine's, read through the same two
functions the report's headline uses (`econ/qualification/qualified_surface.py::from_modeled_total`, which qualifies each row of
the modeled total, and `econ/audit/finding_disposition.py::disposition_for`, which classifies a result exhaustively), and what
keeps a decision from being priced is a fixed phrase per disposition, never the free text of a row.

CLINICAL DECISIONS are the decisions of the modeled total (its `decisions`, `conditional` and `other_beneficiaries` lists; the
`alternatives` are other strategies of the same decision and are never listed) that are not pharmacogenomic: those are the record's
`pathways`, priced by the gateway, and a decision is in one list only. A figure is given only for a decision the engine books
(`FindingDisposition.VALUED`); a conditional payoff is not exported here.

CARRIER DECISIONS are one per gene in which the carrier screen found a pathogenic copy (`carriers`: one copy; `affected`: two or a
compound state): the reproductive decision it puts in play. They accrue to a prospective child and are never priced.

THE CARRIER SCREEN says how much of the panel could be read, because an empty list can mean "nothing found" or "nothing read".

No genotype, variant, rsID, file name or path is read here, and a gene name must look like one.
"""
from __future__ import annotations

import math
import re
from collections.abc import Mapping
from typing import Any

from econ.partner import partner_export as px

#: The mechanism of a modeled-total row by its arm (`qualified_surface.MODELED_LISTS`): the value of a decision that holds only in
#: a stated context is still the person's, and the cascade's accrues to relatives.
_MECHANISM_BY_ARM = {"individual_health": "individual_health", "context_conditional": "individual_health",
                     "family_cascade": "family_cascade"}
_BENEFICIARY = {"individual": "individual", "relatives": "relative", "relative": "relative"}
#: The lists of the modeled total that are decisions (not alternative strategies of one).
_DECISION_LISTS = frozenset({"decisions", "conditional", "other_beneficiaries"})

#: What keeps a decision from being priced, and what would change that, as one fixed phrase each, by the engine's disposition of the
#: result (`FindingDisposition.value`). Written out so a partner reads the same words every time and no row's free text, which may
#: name the program's internals, reaches the record; a test holds this table to the enumeration.
PHRASES: dict[str, tuple[str | None, str | None]] = {
    "valued": (None, None),
    "conditional": ("the value arises only if its trigger occurs", None),
    "reproductive_only": ("the value accrues to a prospective child and is reported in its own arm, never added to a person's value", None),
    "deliberately_not_monetized": ("the program does not price this by decision", None),
    "no_action_indicated": ("the finding creates no action for this person, so there is nothing to value", None),
    "evidence_gap": ("a sourced parameter is missing", "a sourced value for the missing parameter"),
    "model_gap": ("no defensible model connects the parameters to a value", "a comparator arm, or a model that connects them"),
    "scenario_model": ("two credible comparators answer different questions, so each is shown on its own and neither is averaged", None),
    "model_conflict": ("two models disagree and neither has been shown authoritative", "evidence that settles which model holds"),
    "not_economically_applicable": ("economics is not the right frame for this finding", None),
    "insufficient_genomic_confidence": ("the genomic call is not strong enough to price", "a stronger call, typed or measured"),
    "duplicate_pathway": ("the same decision is credited elsewhere", None),
    "superseded": ("a later pathway replaces this one", None),
    "refused_or_error": ("withheld under an evidence gate, or not computed", None),
}
#: The partner-facing state of a disposition (`partner_export.ECONOMIC_STATES`); every other disposition is unpriced.
_STATE = {"valued": px.STATE_EVIDENCE_QUALIFIED, "conditional": px.STATE_CONDITIONAL, "scenario_model": px.STATE_SCENARIO}

_CARRIER_ACTION = {"carrier": "partner carrier testing", "affected": "confirmatory testing and clinical follow-up"}
_GENE = re.compile(r"[A-Za-z0-9][A-Za-z0-9_-]{0,19}")
_MAX_LABEL = 200


def _label(text: Any) -> str:
    """A readable one-line label, or "" when there is none; one too long is cut at a word and ends in "..." ."""
    one = " ".join(str(text or "").split())
    if len(one) <= _MAX_LABEL:
        return one
    return one[:_MAX_LABEL - 3].rsplit(" ", 1)[0].rstrip(",;:( ") + "..."


def clinical_decisions(modeled_total: Mapping[str, Any] | None) -> list[dict[str, Any]]:
    """The non-pharmacogenomic decisions of the run's modeled total, in the engine's order, each once."""
    from econ.audit.finding_disposition import disposition_for
    from econ.pathways.pgx.pgx_pathways import PATHWAYS_BY_GENE
    from econ.qualification.qualified_surface import from_modeled_total

    out: list[dict[str, Any]] = []
    seen: set[tuple[str, str, str]] = set()
    for r in from_modeled_total(dict(modeled_total or {})):
        ctx = r.context or {}
        if ctx.get("list") not in _DECISION_LISTS or r.arm not in _MECHANISM_BY_ARM:
            continue
        genes = [str(g) for g in ctx.get("genes") or ()]
        if genes and all(g in PATHWAYS_BY_GENE for g in genes):
            continue                                              # a pharmacogenomic decision: it is in `pathways`
        label = _label(ctx.get("label") or ctx.get("decision") or r.source_finding)
        beneficiary = _BENEFICIARY.get(str(r.beneficiary or "individual"))
        if not label or beneficiary is None:
            continue
        mechanism = _MECHANISM_BY_ARM[r.arm]
        key = (label, mechanism, beneficiary)
        if key in seen:
            continue
        seen.add(key)
        disposition = disposition_for(r).value
        state = _STATE.get(disposition, px.STATE_UNPRICED)
        blocked, unlocked = PHRASES[disposition]
        value = float(r.value) if state == px.STATE_EVIDENCE_QUALIFIED and r.value is not None else None
        if state == px.STATE_EVIDENCE_QUALIFIED and (value is None or not math.isfinite(value)):
            state, (blocked, unlocked) = px.STATE_UNPRICED, PHRASES["refused_or_error"]     # booked without a figure: never exported as priced
            value = None
        out.append({"decision": label, "mechanism": mechanism, "economic_state": state, "beneficiary": beneficiary,
                    "expected_present_value": value, "blocked_by": blocked, "unlocked_by": unlocked})
    return out


def carrier_decisions(carrier: Mapping[str, Any] | None) -> list[dict[str, Any]]:
    """One reproductive decision per gene in which the carrier screen found a pathogenic copy, sorted by label."""
    found: dict[tuple[str, str], None] = {}
    for state, key in (("carrier", "carriers"), ("affected", "affected")):
        for row in (carrier or {}).get(key) or ():
            gene = str((row or {}).get("gene") or "").strip() if isinstance(row, Mapping) else ""
            if _GENE.fullmatch(gene):
                found[(gene, state)] = None
    blocked = PHRASES["reproductive_only"][0]
    return [{"decision": f"{gene} / {_CARRIER_ACTION[state]}", "carrier_state": state, "mechanism": "reproductive",
             "economic_state": px.STATE_UNPRICED, "beneficiary": "prospective_child", "blocked_by": blocked, "unlocked_by": None}
            for gene, state in sorted(found)]


def carrier_screen(carrier: Mapping[str, Any] | None) -> dict[str, Any]:
    """How much of the carrier panel the run could read: the share of the panel's loci that were tested, or None when none ran."""
    c = carrier or {}
    panel, tested = c.get("n_panel"), c.get("n_tested")
    fraction = None
    if isinstance(panel, int) and not isinstance(panel, bool) and panel > 0 and isinstance(tested, int) and not isinstance(tested, bool):
        fraction = round(min(max(tested / panel, 0.0), 1.0), 4)
    return {"basis": "the share of the carrier panel's loci that the analysis could read", "panel_fraction_read": fraction,
            "a_negative_is_not_an_all_clear": True}


__all__ = ["PHRASES", "carrier_decisions", "carrier_screen", "clinical_decisions"]
