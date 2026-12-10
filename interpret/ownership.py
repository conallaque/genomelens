# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Which interpretation route owns a clinical DECISION.

THE DEFECT THIS CLOSES. HLA-B*57:01 can be observed by two routes. The
carrier panel carries it as a small-variant row and produces
`small:HLA-B*57:01 (proxy):rs2395029:B*57:01 tag`; the HLA route produces
`hla:HLA-B*57:01`. Two different finding ids for ONE clinical decision --
do not prescribe abacavir -- so an ownership check comparing finding ids
could never fire, and the decision was interpreted twice.

Comparing display strings is not the fix either; `econ/cross_modal.py`
records what that costs (one HFE homozygote booked $1,560 twice because two
tables spelled the genotype differently). And deduplicating by rsID alone
is unsafe: `rs80357906` stands for BOTH BRCA1 185delAG and 5382insC, so
collapsing on it would delete a founder mutation.

So ownership is resolved on the repository's own canonical
clinical-decision identity. `core/hla_state.py:205` names
`canonical_hla_benefit_id(allele, drug)` "THE CROSS-MODAL DEDUPLICATION
POINT" for exactly this reason: a tag-SNP result and a direct type both
mean the same thing, so they share one benefit id. Each capability also
declares `owner_route`, and for every drug-associated HLA allele that route
is `pgx`, not `hla`.

THE DISTINCTION THAT MUST SURVIVE. One biological event may legitimately
carry several clinical meanings -- GBA N370S is a Gaucher carrier allele
AND a Parkinson's susceptibility allele -- and those are DIFFERENT
decisions with different decision ids. Only two routes claiming the SAME
decision id are a duplicate. A finding with no canonical decision identity
is never touched here.
"""
from __future__ import annotations

from .sections import Section

#: `owner_route` values (from `core.clinical_state.PathwayOwner` and
#: `core/hla_state.py`) mapped onto the section that may interpret them.
#: A route with no section here keeps whichever route observed it, because
#: silently reassigning a decision to a section that does not exist would
#: drop it.
ROUTE_TO_SECTION = {
    "pgx": Section.PHARMACOGENOMICS.value,
    "hla": Section.HLA.value,
    "carrier": Section.CARRIER_REPRODUCTIVE.value,
    "clinical_variants": Section.CLINICAL_VARIANTS.value,
    "reproductive": Section.CARRIER_REPRODUCTIVE.value,
    "prs": Section.POLYGENIC.value,
    "immunogenetics": Section.RISK_SUSCEPTIBILITY.value,
}


def _hla_capability():
    try:
        from core.hla_state import HLA_CAPABILITY
        return HLA_CAPABILITY
    except ImportError:
        return {}


def hla_decision_for(text: str) -> tuple[str, str] | None:
    """(decision_id, owner_route) if `text` names a declared HLA allele.

    The allele name IS the canonical key in `HLA_CAPABILITY`, so this is a
    canonical lookup rather than display-text matching: a carrier row whose
    gene field reads "HLA-B*57:01 (proxy)" contains the canonical allele,
    and the longest match wins so `HLA-B*57:01` is preferred over a
    hypothetical `HLA-B*57` prefix.
    """
    caps = _hla_capability()
    if not caps or not text:
        return None
    hits = [a for a in caps if a in str(text)]
    if not hits:
        return None
    allele = max(hits, key=len)
    cap = caps[allele]
    try:
        from core.hla_state import canonical_hla_benefit_id
        decision = canonical_hla_benefit_id(allele, getattr(cap, "drug", ""))
    except (ImportError, AttributeError, TypeError):
        return None
    return decision, getattr(cap, "owner_route", "hla") or "hla"


def decision_for_row(row: dict, gene: str = "") -> tuple[str, str] | None:
    """The canonical decision identity for one extracted row, if any.

    Returns None for the ordinary case. Most findings have no cross-route
    decision identity in this repository, and inventing one would be worse
    than having none -- it would start merging decisions that are genuinely
    distinct.
    """
    for field in ("allele", "name", "gene"):
        val = row.get(field) if isinstance(row, dict) else None
        if val:
            found = hla_decision_for(str(val))
            if found:
                return found
    if gene:
        return hla_decision_for(gene)
    return None


#: When the OWNING route produced no unit, the decision still needs exactly
#: one interpreter, so precedence falls to the most modality-specific
#: observer. A generic small-variant route must not compete with the route
#: built for the modality: the carrier panel reaches HLA-B*57:01 by tag
#: proxy through a small-variant table, while the HLA route knows the
#: typing method, the LD quality and the ancestry caveat.
OBSERVER_PRECEDENCE = (
    Section.PHARMACOGENOMICS.value,
    Section.HLA.value,
    Section.CARRIER_REPRODUCTIVE.value,
    Section.CLINICAL_VARIANTS.value,
    Section.RISK_SUSCEPTIBILITY.value,
)


def _preferred_observer(section_ids) -> str | None:
    for sid in OBSERVER_PRECEDENCE:
        if sid in section_ids:
            return sid
    return None


def owning_section(owner_route: str) -> str | None:
    return ROUTE_TO_SECTION.get((owner_route or "").strip().lower())


def resolve_cross_route_duplicates(units_by_section: dict) -> list[tuple]:
    """Decide which section interprets each contested decision.

    Returns a list of (section_id, unit_id, finding_id, reason) describing
    the finding ids that must be EXCLUDED -- accounted for with a stated
    reason, never dropped, because the evidence really was observed by that
    route and the report should be able to say so.

    A decision claimed by only one section is untouched. A decision whose
    owning route has no unit is also untouched: the observing route is the
    only one that saw it, and suppressing it would lose the finding
    entirely.
    """
    by_decision: dict[str, dict] = {}
    for sid, units in units_by_section.items():
        for u in units:
            did = getattr(u, "decision_id", "") or ""
            if not did:
                continue
            by_decision.setdefault(did, {}).setdefault(sid, []).append(u)

    exclusions = []
    inherit: list[tuple] = []
    for did, per_section in by_decision.items():
        if len(per_section) < 2:
            continue
        owner_route = ""
        for units in per_section.values():
            for u in units:
                owner_route = owner_route or getattr(u, "owner_route", "")
        owner = owning_section(owner_route)
        if owner not in per_section:
            # The owning route produced no unit for this decision -- e.g.
            # HLA-B*57:01 is owned by `pgx`, but a run with no PGx result
            # still has the carrier and HLA routes both observing it. The
            # decision still needs ONE interpreter, so precedence picks the
            # most modality-specific observer rather than leaving two.
            owner = _preferred_observer(per_section)
        if owner is None:
            continue
        # THE WINNER INHERITS THE LOSER'S CONSTRAINTS.
        #
        # Reassignment moved a decision to a route that knew less about it.
        # `HLA-B*57:01` is a PGx panel gene, so `pgx` owns the abacavir
        # decision and the HLA unit -- the only one carrying
        # `may_report_absence=False`, the tag-proxy coverage note and the
        # drug name -- lost its finding ids and was never batched. What
        # shipped instead was a unit permitting an absence claim over
        # `phenotype=Negative for HLA-B*57:01 tag`, `confidence: high`,
        # with abacavir unnamed.
        #
        # A constraint is a property of the EVIDENCE, not of the route that
        # happened to win, so the strictest constraint among the observers
        # travels with the decision.
        for u in per_section.get(owner, []):
            for sid, units in per_section.items():
                if sid == owner:
                    continue
                for loser in units:
                    inherit.append((u, loser))

        for sid, units in per_section.items():
            if sid == owner:
                continue
            for u in units:
                for fid in u.finding_ids:
                    owned_note = (
                        f"owned by the {owner_route} route"
                        if owning_section(owner_route) == owner
                        else f"the {owner_route} route owns it but produced "
                             f"no finding, so the most modality-specific "
                             f"observer interprets it")
                    exclusions.append((sid, u.unit_id, fid, (
                        f"one clinical decision, one interpreter: {did} is "
                        f"{owned_note}, and is interpreted in the {owner} "
                        f"section. This route observed the same evidence, "
                        f"so it is recorded here rather than interpreted "
                        f"again -- two interpretations of one decision "
                        f"would present it as two")))

    for winner, loser in inherit:
        winner.may_report_presence = (winner.may_report_presence
                                      and loser.may_report_presence)
        winner.may_report_absence = (winner.may_report_absence
                                     and loser.may_report_absence)
        if loser.coverage_note and loser.coverage_note not in (
                winner.coverage_note or ""):
            winner.coverage_note = "\n      ".join(
                x for x in (winner.coverage_note, loser.coverage_note) if x)
    return exclusions
