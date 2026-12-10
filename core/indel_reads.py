# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""How many copies of one named insertion or deletion the reads carry (G3 A-01 / H-31, 2026-12-03).

Layer: core. One rule for every module that asks the alignment about an indel: the reads must carry THIS event (`ReadSource.indel_support` with the record's own length and bases), the site must clear
`core.reads.assess_site`'s gates at twice the depth floor, no read may carry a near-miss deletion the reads cannot tell from the event, and the alternate fraction must fall in the house bands
(`core.abo_reads.copies_from_fraction`: <= 0.10 none, 0.25 to 0.75 one copy, >= 0.85 two, between is no call) with at least `MIN_ALT_READS` alternate reads for any copy. Below that: None, and the
caller says why it could not read the site (`why`).
"""
from __future__ import annotations

from types import SimpleNamespace

from core.reads import assess_site


def indel_copies_from_reads(source, chrom: str, pos: int, ref: str, alt: str, *, assess=assess_site, min_depth: int = 10) -> tuple[dict | None, str]:
    """({"copies", "depth", "alt_reads"}, "") when the reads settle the site, else (None, the reason they do not)."""
    from core.read_build import source_refusal
    wrong_build = source_refusal(source, ("grch37", "grch38"), "the indel loci have no coordinates for that build (ledger E-790)")
    if wrong_build:
        return None, wrong_build
    from core.abo_reads import copies_from_fraction
    from core.reads import MIN_ALT_READS
    ref, alt = str(ref).upper(), str(alt).upper()
    try:
        d = assess(source, chrom, pos, SimpleNamespace(ref=ref, alt=alt, vclass="indel"), is_indel=True, min_depth=min_depth, match_indel=True)
        if d["state"] not in ("screened_negative", "alternate_observed"):
            return None, f"the reads cannot settle it ({d['state'].replace('_', ' ')}: {d.get('reason', '')})"
        delta = len(alt) - len(ref)
        ev = source.indel_support(chrom, pos, len(ref), expect_delta=delta, expect_insert=(alt[len(ref):] if delta > 0 else ""), **({"del_start0": pos - 1 + len(alt)} if delta < 0 else {}))
        n_alt, total, unverified = int(ev["indel_reads"]), int(ev["depth"]), int(ev.get("unverified_reads") or 0)
    except Exception as exc:                                        # a check that cannot run settles nothing
        return None, f"the read check could not run ({type(exc).__name__})"
    if total < 2 * min_depth:
        return None, f"{total} usable reads, below the {2 * min_depth} an indel needs"
    if unverified:
        return None, f"{unverified} reads carry a nearby deletion the reads cannot tell from this one"
    copies = copies_from_fraction(n_alt / total)
    if copies is None or (copies > 0 and n_alt < MIN_ALT_READS):
        return None, f"{n_alt} of {total} reads carry the event: between the bands that call none, one or two copies"
    return {"copies": copies, "depth": total, "alt_reads": n_alt}, ""
