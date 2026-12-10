# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Finding-level provenance tier, derived from evidence actually present.

WHY THIS EXISTS. WGS benchmark run 03 emitted 34 economics findings with
`provenance_tier` empty on all 34. The field is declared in
`report/payload.py` with a `""` default and **nothing in the codebase ever
set it** -- it was never wired, not dropped in transit.

That matters beyond tidiness: the public README states "Each parameter carries
a provenance tier". Parameter-level provenance is real and rigorous --
`econ/params.py` defines `TIERS = ("published", "derived", "assumption")` and
refuses a parameter that claims a tier it cannot show. FINDING-level
provenance was the gap.

This module closes it WITHOUT inventing anything. A tier is assigned only from
signals the pricing path already records, and where those signals do not
establish one, the finding says `unresolved` rather than borrowing
credibility it has not earned.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.finding_provenance` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.finding_provenance"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "finding_provenance", _sys.modules[__name__])

PUBLISHED = "published"
DERIVED = "derived"
ASSUMPTION = "assumption"
UNRESOLVED = "unresolved"

#: Mirrors econ.params.TIERS, plus the explicit refusal.
FINDING_TIERS = (PUBLISHED, DERIVED, ASSUMPTION, UNRESOLVED)

#: Markers that a value came from a registered fallback rather than a
#: gene- or pair-specific estimate.
_FALLBACK_MARKERS = ("generic_fallback", "registered_default", "fallback",
                     "default")

#: A citation looks like a citation: an author-year or a named guideline.
#: A module name ("Metal/Oxidative") is not provenance, and the `source`
#: field carries both, so shape is what separates them.
_CITATION_HINTS = ("et al", "(19", "(20", "guideline", "CPIC", "DPWG",
                   "NICE", "WHO", "CMS", "CLFS", "doi", "PMID")


def _looks_like_citation(text: str) -> bool:
    t = str(text or "")
    return any(h.lower() in t.lower() for h in _CITATION_HINTS)


def resolve_tier(*, source: str = "", pricing_path: str = "",
                 pgx_basis: str = "", intervention_cost_basis: str = "",
                 not_valued_reason: str = "", other_bases=()) -> tuple[str, str]:
    """Return (tier, basis). Never guesses; defaults to UNRESOLVED.

    `basis` is the human-readable reason, so a reader can audit the tier
    rather than trust it. `other_bases` are further basis strings a pricing
    path records (a parametric row's penetrance, effect and QALY bases): a
    fallback or default among them makes the row an assumption, as the two
    named bases do (A3, 2026-11-22). Empty by default, so existing callers
    are unchanged.
    """
    # A finding that was deliberately not valued has no pricing provenance to
    # report, and saying "assumption" would imply a number that does not exist.
    if str(not_valued_reason or "").strip():
        return UNRESOLVED, "not valued; no pricing parameters were applied"

    path = str(pricing_path or "").lower()
    fallback_signals = [
        s for s in (pgx_basis, intervention_cost_basis, *tuple(other_bases or ()))
        if any(m in str(s or "").lower() for m in _FALLBACK_MARKERS)]

    if _looks_like_citation(source):
        if fallback_signals:
            return DERIVED, (
                f"cited source ({str(source)[:60]}) combined with a "
                f"registered fallback ({', '.join(fallback_signals)})")
        return PUBLISHED, f"cited source: {str(source)[:80]}"

    if fallback_signals:
        return ASSUMPTION, (
            f"priced from a registered fallback: {', '.join(fallback_signals)}")

    if "voi" in path or "parametric" in path:
        return DERIVED, f"computed from registered parameters ({path})"

    if "curated" in path:
        # A curated table row with no citation on the record. The table may
        # hold one, but this finding cannot show it, so it does not claim it.
        return UNRESOLVED, (
            "priced from a curated table row that carries no citation on "
            "this record")

    return UNRESOLVED, "no provenance signal available on this finding"


def _field(f, name: str):
    """One field of a finding given as a dict or as a record (`report.payload.FindingEconomics`)."""
    if isinstance(f, dict):
        return f.get(name)
    return getattr(f, name, None)


def audit(findings) -> dict:
    """Provenance completeness across a set of findings.

    Used by the report gate: a page may not claim provenance completeness
    while findings carry none. A finding may be a dict or a payload record.
    """
    rows = list(findings or [])
    counts = {t: 0 for t in FINDING_TIERS}
    missing = []
    for f in rows:
        t = str(_field(f, "provenance_tier") or "").strip().lower()
        if t not in FINDING_TIERS:
            missing.append(_field(f, "display_name") or "?")
            continue
        counts[t] += 1
    resolved = sum(v for k, v in counts.items() if k != UNRESOLVED)
    return {
        "total": len(rows),
        "counts": counts,
        "unset": len(missing),
        "unset_examples": missing[:5],
        "resolved": resolved,
        "complete": len(rows) > 0 and not missing,
        "fully_sourced": len(rows) > 0 and counts[UNRESOLVED] == 0
                         and not missing,
    }


class ProvenanceClaimError(Exception):
    """Raised when output would claim provenance it cannot show."""


def enforce_no_overclaim(findings, *, claims_complete: bool) -> None:
    """A report asserting parameter provenance must be able to show it."""
    a = audit(findings)
    if claims_complete and not a["complete"]:
        raise ProvenanceClaimError(
            f"{a['unset']} of {a['total']} economics findings carry no "
            f"provenance tier, but the output claims provenance "
            f"completeness. Examples: {a['unset_examples']}")


def gated_claim(records, claim: str, *, noun: str = "findings", require_sources: bool = False) -> str:
    """`claim` when the records it speaks for can show it; otherwise the shortfall, stated.

    THE GATE ON THE REPORT PATH (A3, 2026-11-22). `enforce_no_overclaim` was built and tested with no
    production caller, while the six-page report and the summary pages said every input carried its
    source. Now each of those sentences prints only when the gate passes on the records it is about, and
    otherwise the page says how many fall short. `enforce_no_overclaim` checks that every record states a
    tier (`unresolved` included). A claim that names sources (`require_sources`) also needs no record left
    `unresolved` and a source on every record that is not an assumption: an assumption may not cite one.
    A page with nothing to speak for makes no claim; the gate never calls an empty set complete.
    """
    rows = list(records or [])
    if not rows:
        return ""
    try:
        enforce_no_overclaim(rows, claims_complete=True)
    except ProvenanceClaimError as e:
        import logging
        logging.getLogger(__name__).warning("provenance claim withheld: %s", e)
        a = audit(rows)
        return (f"{a['unset']} of {a['total']} {noun} in this report carry no evidence tier, so it does not "
                f"claim that every input shows its source.")
    if require_sources:
        a = audit(rows)
        unsourced = [r for r in rows
                     if str(_field(r, "provenance_tier") or "").strip().lower() not in (ASSUMPTION, UNRESOLVED)
                     and not str(_field(r, "source") or "").strip()]
        short = a["counts"][UNRESOLVED] + len(unsourced)
        if short:
            return (f"{short} of {a['total']} {noun} in this report are unresolved or cite no source, so it does "
                    f"not claim that every input shows its source.")
    return claim
