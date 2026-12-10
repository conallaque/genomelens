# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Optional risk-copy dosage: the three questions a consumer may ask.

`risk_copies` has exactly two legal shapes, and the producer
(`core.tier1.tier1_lookup`) chooses between them deliberately:

    int >= 0   the locus was read and the risk allele counted
    None       the locus is an insertion or deletion, which cannot be
               counted from a two-character allele string at all

The curated database holds twelve INS/DEL rows, five of them
high-significance -- CFTR F508del, BRCA2 6174delT, HEXA 1278insTATC,
SMPD1 R608del and SMN1 -- so `None` is a routine state on any genome,
not an edge case.

A ROW TIER 1 REFUSED IS NOT ASSESSED EITHER (E-181, 2026-11-29). The
producer returns a row it cannot settle (its strand cannot be confirmed,
its risk letter is the reference, its rsID was merged, ...) with
`risk_copies = 0`, so no downstream sum can turn it into an affected
call, and with `unresolved = True` and its reason. The 0 is a guard, not
a measurement: read as a count, it printed "None" in the Risk Alleles
column and left the row out of the "not assessable" counts. So these
helpers treat `unresolved` as the second way of being not assessed
(`is_unresolved`), and the JSON keeps the producer's 0.

A ROW WHOSE STRAND IS NOT CONFIRMED IS ESTIMATED (the project's ruling,
2026-11-29: "show the estimated value ... we calculate this"). Tier 1
gives it `strand_estimate`: the expected risk-copy count
P(plus) x copies_if_plus + P(other) x copies_if_other, P(plus) and its
basis and source. Such a row is neither a confirmed call nor
unassessed: `strand_estimate_of` returns the estimate, the row is not
counted by `carries_risk_copies` or `unresolved_dosage_count`, and
`estimated_dosage_count` counts it on its own. `risk_copies` keeps the
producer's 0 guard, so no sum picks up a fractional count.

`x["risk_copies"] or 0` reads as a null-guard and behaves as an
assertion of non-carriage. It is the defect the producer's own comment
describes: a missing answer is recoverable, a confident wrong one is
what sends a reader away from a confirmatory test.

WHY THIS IS ITS OWN MODULE AND NOT PART OF THE RENDERER. These helpers
started inside `report/renderers.py`, and importing them from
`report/counseling.py` closed a cycle -- `analyze` imports
`report.counseling`, which imported `report.renderers`, which imports
`analyze` at line 36. The symptom was seven unrelated test failures
reporting that a name could not be imported from a half-initialized
`analyze`. This module imports nothing, so nothing it is imported from
can be made circular by it.
"""
from __future__ import annotations

from collections.abc import Mapping
from typing import Any

# the shared words (imports nothing, so this module still imports nothing of the report)
from core import provenance_labels as _pl


def value_provenance(est: Mapping[str, Any]) -> str:
    """An estimate's provenance label, one of `core.provenance_labels.LABELS`: tier 1 states it (`provenance`); an estimate without one is
    `ESTIMATED`. A text that is not one of the four raises (`slug`), so a value is never shown under a label nobody defined."""
    label = str(est.get("provenance") or _pl.ESTIMATED).strip()
    _pl.slug(label)
    return label


def strand_estimate_of(row: Mapping[str, Any]) -> Mapping[str, Any] | None:
    """The row's strand estimate (expected copies, P(plus), the two readings, basis, source), or None. A malformed one raises:
    an estimate the report cannot print in full must not be shown as a number."""
    est = row.get("strand_estimate")
    if not est:
        return None
    if not isinstance(est, Mapping):
        raise TypeError(f"strand_estimate must be a mapping, got {type(est).__name__} for {row.get('rsid', '?')}")
    for k in ("expected_copies", "p_plus", "copies_if_plus", "copies_if_other"):
        v = est.get(k)
        if isinstance(v, bool) or not isinstance(v, int | float) or v != v:
            raise TypeError(f"strand_estimate.{k} must be a number, got {v!r} for {row.get('rsid', '?')}")
    if not 0 <= est["p_plus"] <= 1 or not 0 <= est["expected_copies"] <= 2:
        raise ValueError(f"strand_estimate out of range for {row.get('rsid', '?')}: {dict(est)!r}")
    value_provenance(est)
    return est


def is_unresolved(row: Mapping[str, Any]) -> bool:
    """True where the locus was not assessed: an insertion or deletion (`risk_copies` None) or a row tier 1 refused (`unresolved`).
    A row with a strand estimate is estimated, not unassessed."""
    if strand_estimate_of(row) is not None:
        return False
    return row.get("risk_copies") is None or bool(row.get("unresolved"))


def _dosage(row: Mapping[str, Any], *, site: str) -> int | None:
    """The row's risk-copy count, or None, refusing anything else.

    A string, a NaN or a bool here is a producer contract violation, not
    a missing measurement, and it must not pass silently -- a NaN sorts
    unpredictably and a bool compares as 0/1, so `True` would quietly
    mean one copy. Raising is correct for a violation; it is exactly
    wrong for `None`, which is why the two are separated.
    """
    v = row.get("risk_copies")
    if v is None or row.get("unresolved") or strand_estimate_of(row) is not None:
        return None
    if isinstance(v, bool) or not isinstance(v, (int, float)) or v != v:
        raise TypeError(
            f"{site}: risk_copies must be an int or None, got {v!r} "
            f"({type(v).__name__}) for {row.get('rsid', '?')}. A dosage "
            f"that is neither counted nor declined is a producer defect.")
    return int(v)


def dosage_sort_key(row: dict, secondary: str = "gene"):
    """Highest dosage first, then alphabetical; estimated rows next (highest expected count first); unresolved rows last.

    Unresolved rows sort last rather than as zero because zero is a
    position on the scale and unresolved is not on it. Their relative
    order is alphabetical, so the ordering is total and stable whatever
    order the rows arrive in.
    """
    v = _dosage(row, site="dosage_sort_key")
    name = str(row.get(secondary) or "")
    if v is not None:
        return (0, -float(v), name)
    est = strand_estimate_of(row)
    return (1, -float(est["expected_copies"]), name) if est is not None else (2, 0.0, name)


def carries_risk_copies(row: Mapping[str, Any]) -> bool:
    """True only where the locus was ASSESSED and found to carry.

    False for an unresolved locus -- a statement about what may be
    claimed, not about what is there. A caller that counts rows must
    also surface `unresolved_dosage_count`, or the count presents
    unassessed loci as clear.
    """
    v = _dosage(row, site="carries_risk_copies")
    return v is not None and v > 0


def unsettled_reading(row: Mapping[str, Any]) -> str | None:
    """How a row the file did not settle reads, in plain words, or None for a row whose count is a measurement (HV-03, 2026-11-29).

    A reader that asks "does this row carry?" gets False for every unsettled row, which a counseling trigger then states by silence. This
    is the other half of that answer (the AI prompt and candidate units use `copy_status_text`, Lane D's): the estimate with its label and basis, "not
    interpreted" with its reason, or "no genotype at this position". A reader that prints a negative must print this beside it instead."""
    est = strand_estimate_of(row)
    if est is not None:
        basis = str(est.get("basis") or est.get("reason") or "").strip()
        return (f"{value_provenance(est)}: about {float(est['expected_copies']):.2g} risk copies, not a call"
                + (f" ({basis})" if basis else ""))
    reason = str(row.get("unresolved_reason") or "").strip()
    if row.get("call_state") == "no_call":
        return "no genotype at this position: not read either way"
    if row.get("not_interpreted"):
        return "not interpreted" + (f": {reason}" if reason else "")
    if row.get("risk_copies") is None or row.get("unresolved"):
        return "could not be assessed" + (f": {reason}" if reason else "")
    return None


def effective_risk_copies(row: Mapping[str, Any]) -> float | int | None:
    """The count a calculation may use: the expected count of a strand-estimated row, else the exact `risk_copies` (None when not assessed).
    A value computed from an expected count is an estimate and must be shown as one, with its caveat beside it (the project's rule)."""
    est = strand_estimate_of(row)
    return float(est["expected_copies"]) if est is not None else row.get("risk_copies")


def carrier_probability(est: Mapping[str, Any]) -> float:
    """P(at least one risk copy) under the two strand readings."""
    p = float(est["p_plus"])
    return p * (est["copies_if_plus"] > 0) + (1 - p) * (est["copies_if_other"] > 0)


def copy_status_text(row: Mapping[str, Any]) -> str:
    """The row's risk-copy state as one plain phrase for a categorical reader (the AI prompt, a candidate unit): a counted call, an estimate read through
    `effective_risk_copies` with its carrier probability, or "not assessed". Never "normal" for a row that was estimated or not read (HV-03): only an
    assessed zero is a non-carrier."""
    est = strand_estimate_of(row)
    if est is not None:
        pc = carrier_probability(est)
        who = f"probable carrier (p={pc:.2f})" if pc > 0 else "probably not a carrier (p of carrying 0.00)"
        return (f"{value_provenance(est).lower()}: about {float(effective_risk_copies(row)):.2f} copies of the risk allele, {who}; "
                "the strand of this row is not confirmed, so this is not a call")
    if is_unresolved(row):
        why = str(row.get("unresolved_reason") or "").strip().rstrip(".")
        return "not assessed: the file did not answer this question" + (f" ({why})" if why else "") + "; this is not a normal result"
    v = _dosage(row, site="copy_status_text")
    if v == 0:
        return "no risk allele (normal genotype)"
    if v == 1:
        return "1 copy of risk allele (heterozygous)"
    return "2 copies of risk allele (homozygous)"


def is_no_call(row: Mapping[str, Any]) -> bool:
    """The file has no genotype at this curated position (tier 1's `call_state` "no_call"): the only row the report calls "not assessable"."""
    return row.get("call_state") == "no_call"


def is_not_interpreted(row: Mapping[str, Any]) -> bool:
    """A row that was read and shown but not interpreted: any unassessed row that is not a no-call (tier 1 marks it `not_interpreted`)."""
    return is_unresolved(row) and not is_no_call(row)


def no_call_count(rows) -> int:
    return sum(1 for r in rows if is_no_call(r))


def not_interpreted_count(rows) -> int:
    return sum(1 for r in rows if is_not_interpreted(r))


def estimated_dosage_count(rows) -> int:
    """How many rows carry a strand estimate rather than a confirmed count (`strand_estimate_of`)."""
    return sum(1 for r in rows if strand_estimate_of(r) is not None)


def unresolved_dosage_count(rows) -> int:
    """How many rows could not be assessed at all (`is_unresolved`)."""
    return sum(1 for r in rows if is_unresolved(r))
