# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""What the outcome ledger found about the CAD score's instrument, read for the in-band statin row's caveat and its scenario (A25, 2026-11-25; E-061).

The row's value (Mujwara 2022, Aragam 2020) was measured on the top fifth of a GENOME-WIDE polygenic score (odds 1.9). The engine flags the top fifth of its own short
panel. `data/validation/outcome_targets.json` holds what the panel's own published effects imply for that flagged fifth on the 2,504 public 1000 Genomes samples, taking the
9p21 variants (one signal in these samples, r2 0.85 to 0.97) as ONE signal: entry `cad14_implied_top_fifth_odds_locus_once` (A24). This module reads that entry, so a number in
a caveat is the ledger's and not a copy.

THE ENTRY IS READ FOR THE PANEL THE ENGINE HAS. The entry carries the 14 published effects it was computed on, and two figures per group: the odds carried by the group a
panel that counts 9p21 THREE times flags (the engine before A25), and the odds carried by the top fifth of a panel that counts it ONCE (the engine since). Which figure
describes the engine is decided from the engine's own CAD variants, and when they match neither (a variant added or dropped since) nothing is quoted: a number measured on a
different panel is not a measurement of this one. Reverting the panel change therefore leaves a caveat that is still true.

NO outcome is observed (1000 Genomes carries none): the odds are the favorable case, the panel's effects taken as true.

THE ENGINE'S PANEL IS HANDED IN, NOT IMPORTED (A33, 2026-11-26, after the integrator's run of the A13 boundary test). This module is engine-side (`econ/parameters/`), and nothing there may
import `risk` or `core`, not even inside a function. It does not know which CAD variants the engine has: the caller passes their rsIDs (`engine_rsids`), and `econ/totals/modeled_total.py`,
which is product-side, reads `risk.prs.PRS_PANELS` for it. Every function that needs the panel takes the argument and has no default, so a caller cannot forget it.
"""
from __future__ import annotations

import json
import re
from collections.abc import Collection
from functools import lru_cache
from pathlib import Path

ENTRY = "cad14_implied_top_fifth_odds_locus_once"
PANEL = "Coronary Artery Disease"
REFERENCE_GROUP = "EUR"
#: the entry's two figures per group, and which engine panel each one describes
FIELD_COUNTED_THREE_TIMES = "odds_flagged_by_engine_score"      # the group a panel that counts 9p21 three times flags
FIELD_COUNTED_ONCE = "odds_flagged_by_locus_once_score"         # the top fifth of a panel that counts 9p21 once
#: the ledger entry that records the engine's percentile for each panel `measured()` can name: counted three times (the panel as first recorded, on the normal curve the engine read
#: before E-103: a record of what was found, which `percentile_fill()` therefore does not quote), counted once (follows the engine)
SHARE_ENTRIES = {"three": "cad_prs_percentile_at_or_above_80", "once": "cad_prs_percentile_at_or_above_80_locus_once"}
#: the order the caveat names the groups in, and how it names them
GROUPS = (("EUR", "European-ancestry"), ("AFR", "African"), ("EAS", "East Asian"), ("SAS", "South Asian"), ("AMR", "admixed American"))
_LEDGER = Path(__file__).resolve().parents[2] / "data" / "validation" / "outcome_targets.json"


@lru_cache(maxsize=1)
def _entries() -> dict[str, dict]:
    try:
        return {e["id"]: e for e in json.loads(_LEDGER.read_text(encoding="utf-8"))["entries"]}
    except (OSError, ValueError, KeyError, TypeError):
        return {}


def _entry(entry_id: str) -> dict | None:
    """The ledger's entry, or None when the ledger or the entry is missing (the caller then says so and prints no number)."""
    return _entries().get(entry_id)


def panel_size(engine_rsids: Collection[str]) -> int:
    """How many variants the engine's CAD score has now (the caveat's name for the score says so, and a panel change moves it). `engine_rsids` is the rsIDs of the engine's CAD panel."""
    return len(frozenset(engine_rsids))


def measured(engine_rsids: Collection[str]) -> tuple[dict[str, float], float, str] | None:
    """({group: odds of the flagged top fifth}, the target odds, "three" or "once": how many times the engine counts 9p21), for the panel the engine has now (`engine_rsids`, handed in by
    the caller); None when the ledger has no entry or the engine's CAD variants are neither the entry's 14 nor the 14 with the 9p21 variants counted once."""
    e = _entry(ENTRY)
    if e is None:
        return None
    try:
        args = e["quantity"]["args"]
        full = frozenset(v["rsid"] for v in args["variants"])
        once = full - (set(args["locus_snps"]) - {args["locus_kept"]})
        engine = frozenset(engine_rsids)
        field, how = ((FIELD_COUNTED_THREE_TIMES, "three") if engine == full else (FIELD_COUNTED_ONCE, "once") if engine == once else (None, None))
        if field is None or how is None:
            return None
        return {g: float(o[field]) for g, o in e["observed"].items()}, float(e["target"]["value"]), how
    except (KeyError, TypeError, ValueError):
        return None


def _follows_the_engine(entry: dict) -> bool:
    """False for an entry that is a record of the engine as it stood (it names the former curve): its shares describe a percentile the engine no longer reads, so quoting them beside
    the engine's percentile would be a stale number. An entry without a `curve` follows the engine (A30, 2026-11-26, after E-103)."""
    try:
        return bool(entry["quantity"]["args"].get("curve", "engine") == "engine")
    except (KeyError, TypeError, AttributeError):
        return False


def percentile_fill(engine_rsids: Collection[str]) -> str | None:
    """What the engine's percentile (centered on European allele frequencies) does to the groups, as a clause for the percentile-reference caveat: the shares of European-ancestry and
    African-ancestry genomes it places at or above its 80th percentile (20% each by the meaning of a percentile), from the ledger entry recorded for the panel the engine has now. None
    when the ledger holds no such entry for this panel, and None when the only entry is a record of the former normal curve (a panel that counts 9p21 three times, reachable only by
    reverting A25: the engine reads the exact rank now, so those shares would be a stale number)."""
    got = measured(engine_rsids)
    if got is None:
        return None
    how = got[2]
    entry_id = SHARE_ENTRIES[how]
    e = _entry(entry_id)
    if e is not None and not _follows_the_engine(e):
        return None
    try:
        obs = e["observed"] if e else None
        return (f"places {obs['EUR']['share']:.1%} of European-ancestry genomes and {obs['AFR']['share']:.1%} of African-ancestry genomes at or above its 80th percentile "
                f"(20% in each by the meaning of a percentile; 1000 Genomes phase 3; ledger entry {entry_id})") if obs else None
    except (KeyError, TypeError):
        return None


def group_of(percentile_basis: object) -> str | None:
    """The superpopulation a CAD finding's percentile was read against ('within-ancestry: EUR among 503 ...'), or None when it was the European-centered percentile (the engine's own)."""
    m = re.match(r"within-ancestry: ([A-Z]{3}) among", str(percentile_basis or ""))
    return m.group(1) if m else None


def caveat(engine_rsids: Collection[str]) -> str | None:
    """The measured shortfall as one sentence for the instrument-transfer caveat, or None."""
    got = measured(engine_rsids)
    if got is None:
        return None
    odds, target, how = got
    below = sum(1 for g, _ in GROUPS if g in odds and odds[g] < target)
    named = [f"{odds[g]:.2f} in {label} samples" if g == REFERENCE_GROUP else f"{odds[g]:.2f} {label}" for g, label in GROUPS if g in odds]
    basis = ("with the 9p21 locus counted once, as the panel counts it" if how == "once" else
             "with the 9p21 locus counted once (one signal: r2 0.85 to 0.97 between its three variants) although this panel counts it three times")
    return (f"Taking the panel's own published effects as true (the favorable case), {basis}, the flagged fifth carries odds of {named[0]} "
            f"({', '.join(named[1:])}) against {target:g}: below it in {below} of {len(named)} groups (ledger entry {ENTRY}; no outcome is observed, 1000 Genomes has none)")


def scenario(percentile_basis: object, engine_rsids: Collection[str]) -> dict | None:
    """The labeled scenario that scales the row's value by the measured shortfall: factor = (odds - 1) / (target - 1) for the person's group (the European group when the
    percentile was the European-centered one), never above 1. None when the ledger has no entry for the engine's panel or the group shows no shortfall (nothing to show
    beside the base)."""
    got = measured(engine_rsids)
    if got is None:
        return None
    odds, target, _how = got
    group = group_of(percentile_basis)
    used = group if group in odds else REFERENCE_GROUP
    if used not in odds:
        return None
    factor = min(1.0, (odds[used] - 1.0) / (target - 1.0))
    if factor >= 1.0:
        return None
    why = (f"scaled by the measured shortfall of the engine's instrument: the flagged fifth carries odds of {odds[used]:.3f} in {dict(GROUPS)[used]} samples against {target:g} for the "
           f"genome-wide score, so the value is multiplied by ({odds[used]:.3f} - 1) / ({target:g} - 1) = {factor:.3f}"
           + ("" if group in odds else " (no ancestry call: the European group, the reference the percentile is centered on)")
           + "; a labeled assumption, since the benefit is not exactly linear in the odds, and the base case stands beside it")
    return {"factor": factor, "group": used, "odds": odds[used], "target": target, "assumption": why,
            "not_defensible": "it lowers the value (the engine's instrument is weaker than the source's), so it is a scenario beside the base and never an uplift"}
