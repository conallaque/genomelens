# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The genome's share of each modeled value, published beside the value (A18, 2026-11-24; review B4).

`genomic_incremental_nmb` is what the contract in `econ/methods/incremental_information.py` calls "the only figure attributable to
sequencing": the decision's total value times the chance that usual care would NOT have reached the same management anyway. Nothing
in production built one, so every modeled row stood for the whole value of the decision however it had been found. This module builds
one per row, from `econ/parameters/usual_care_detection.py` (a declared role and, if sourced, one probability per decision), and puts
it beside `nmb` on the row: BESIDE, never instead of it, never added to it, and with no combined total (the contract's own rule).

WHAT THE PUBLISHED FIGURE CAN BE.
  * `None`, with the reason, whenever the probability is unsourced (every decision today) or the role says the laboratory decides.
    Never zero and never the whole value: "the genome added nothing" and "we have not worked out what it added" are different
    statements and must not print the same.
  * `0.0`, resolved, when the person says at intake that they ALREADY KNOW the finding (`--already-known`): the probability that
    usual care finds it is then 1.0 and its source is the person's own statement, so nothing remains to attribute to the genome.
    The decision's own `nmb` is untouched: it is still what acting on the finding is worth.
  * a figure, once a decision's probability is sourced in the registry.

What the person states is matched against a row's genes and its decision key; a token that matches no row is reported as unmatched,
never silently dropped.
"""
from __future__ import annotations

import re
from dataclasses import dataclass

from econ.methods.incremental_information import IncrementalAttribution, IncrementalInformationRole
from econ.parameters import usual_care_detection as uc
from econ.qualification import modeled_identity as mi

SCHEMA = "usual_care_attribution/1"

#: the lists of a modeled total that hold priced rows, as `modeled_identity.annotate` reads them
ROW_LISTS = ("decisions", "alternatives", "conditional", "other_beneficiaries")

#: words a person may use for a group of genes (a person knows "Lynch syndrome", not that it is four genes)
ALIASES = {
    "lynch": ("MLH1", "MSH2", "MSH6", "PMS2", "EPCAM"), "lynch syndrome": ("MLH1", "MSH2", "MSH6", "PMS2", "EPCAM"),
    "hboc": ("BRCA1", "BRCA2"), "brca": ("BRCA1", "BRCA2"), "fh": ("LDLR", "APOB", "PCSK9"),
    "familial hypercholesterolemia": ("LDLR", "APOB", "PCSK9"), "hemochromatosis": ("HFE",),
}
_GENE = re.compile(r"^[A-Z][A-Z0-9-]{1,11}$")

STATED_SOURCE = "stated at intake: the person already knows this finding"


@dataclass(frozen=True)
class AlreadyKnown:
    """What the person says they already know, as genes and decision keys."""

    stated: tuple[str, ...] = ()
    genes: frozenset = frozenset()
    decisions: frozenset = frozenset()

    @classmethod
    def parse(cls, value) -> AlreadyKnown:
        """From the intake list (a list of strings, or one comma-separated string); empty entries dropped."""
        items = value.split(",") if isinstance(value, str) else list(value or ())
        stated: list[str] = []
        genes: set[str] = set()
        decisions: set[str] = set()
        for raw in items:
            t = str(raw or "").strip()
            if not t:
                continue
            stated.append(t)
            low = t.lower()
            if low in ALIASES:
                genes.update(ALIASES[low])
            elif low in uc.BY_DECISION:
                decisions.add(low)
            elif _GENE.match(t.upper()):
                genes.add(t.upper())
            else:
                decisions.add(low)
        return cls(tuple(stated), frozenset(genes), frozenset(decisions))

    def matches(self, row: dict, decision_key: str) -> bool:
        if decision_key and decision_key.lower() in self.decisions:
            return True
        return bool(self.genes & _genes_of(row))

    def __bool__(self) -> bool:
        return bool(self.stated)


def _genes_of(row: dict) -> set:
    raw = row.get("genes")
    items = list(raw) if isinstance(raw, list | tuple | set | frozenset) else [raw]
    items.append(row.get("gene"))
    return {str(x).strip().split()[0].upper() for x in items if x and str(x).strip()}


def _float(x) -> float | None:
    if isinstance(x, bool) or not isinstance(x, int | float):
        return None
    return float(x)


def _comparator(decision_key: str) -> str:
    ctx = mi.MODEL_CONTEXT.get(decision_key) or {}
    return str(ctx.get("comparator") or "the model's own comparator")


def _gap(entry: uc.UsualCare | None, decision_key: str) -> str:
    return (entry.gap if entry is not None else "").replace("{comparator}", _comparator(decision_key))


def block_for(row: dict, known: AlreadyKnown = AlreadyKnown()) -> dict:
    """The attribution block for one modeled-total row: the typed contract's own record, plus what this layer adds."""
    key = mi.decision_key_of(row)
    entry = uc.entry_for(key)
    total = _float(row.get("nmb"))
    is_known = bool(known) and known.matches(row, key)
    base = {"schema": SCHEMA, "decision": key, "already_known": is_known,
            "note": "beside nmb: never instead of it and never added to it; there is no combined figure"}
    if entry is None or entry.role is None:
        # no role declared: the contract needs one, so there is no typed record; an already-known finding still has nothing left
        # to attribute whatever the role would have been
        if is_known:
            return {**base, "role": None, "total_pathway_nmb": total, "genomic_incremental_nmb": 0.0, "incremental_resolved": True,
                    "unresolved_reason": "", "counterfactual_detection_probability": 1.0, "counterfactual_source": STATED_SOURCE,
                    "gap": ""}
        why = ("no usual-care entry exists for this decision" if entry is None
               else "no role is declared for this decision, so no share can be attributed to the genome")
        return {**base, "role": None, "total_pathway_nmb": total, "genomic_incremental_nmb": None, "incremental_resolved": False,
                "unresolved_reason": why, "counterfactual_detection_probability": None, "counterfactual_source": "",
                "gap": _gap(entry, key)}
    role = IncrementalInformationRole(entry.role)
    if is_known and role.carries_incremental_genomic_value:
        att = IncrementalAttribution(role=role, total_pathway_nmb=total, counterfactual_detection_probability=1.0,
                                     counterfactual_source=STATED_SOURCE, counterfactual_is_sourced=True)
    else:
        att = IncrementalAttribution(role=role, total_pathway_nmb=total, counterfactual_detection_probability=entry.probability,
                                     counterfactual_source=(entry.source if entry.sourced else ""),
                                     counterfactual_is_sourced=entry.sourced)
    out = {**base, **att.as_dict(), "gap": "" if att.is_resolved else _gap(entry, key)}
    if out["genomic_incremental_nmb"] is not None:
        out["genomic_incremental_nmb"] += 0.0          # no negative zero in a payload
    return out


def annotate(mt: dict, already_known=None) -> dict:
    """Attach `genomic_incremental_nmb` and `usual_care` to every priced row of a modeled total, in place, and a summary under
    `usual_care` on the total itself. Returns the summary."""
    known = already_known if isinstance(already_known, AlreadyKnown) else AlreadyKnown.parse(already_known)
    n = resolved = 0
    reasons: dict[str, int] = {}
    used_genes: set = set()
    used_decisions: set = set()
    matched_rows = 0
    for lst in ROW_LISTS:
        for r in mt.get(lst) or ():
            blk = block_for(r, known)
            r["genomic_incremental_nmb"] = blk["genomic_incremental_nmb"]
            r["usual_care"] = blk
            n += 1
            if blk["incremental_resolved"]:
                resolved += 1
            else:
                reasons[blk["unresolved_reason"]] = reasons.get(blk["unresolved_reason"], 0) + 1
            if blk["already_known"]:
                matched_rows += 1
                used_genes |= known.genes & _genes_of(r)
                if blk["decision"].lower() in known.decisions:
                    used_decisions.add(blk["decision"].lower())
    unmatched = []
    for t in known.stated:
        low = t.lower()
        hit = ((low in ALIASES and set(ALIASES[low]) & used_genes) or t.upper() in used_genes or low in used_decisions)
        if not hit:
            unmatched.append(t)
    summary = {"schema": SCHEMA, "n_rows": n, "n_incremental_resolved": resolved, "n_incremental_unresolved": n - resolved,
               "unresolved_by_reason": dict(sorted(reasons.items())),
               "already_known": {"stated": list(known.stated), "rows_matched": matched_rows, "unmatched": unmatched},
               "decisions_with_a_sourced_probability": sorted(e.decision for e in uc.ENTRIES if e.sourced),
               "note": ("Each row's genomic_incremental_nmb sits beside its nmb. There is deliberately no total: figures that are "
                        "resolved for some rows and unresolved for others cannot be added into one number.")}
    mt["usual_care"] = summary
    return summary
