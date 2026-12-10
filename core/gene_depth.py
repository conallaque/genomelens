# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A whole-gene deletion screened from read depth (G3 W-02 / H-08 / H-15 / L7, 2026-12-03).

Layer: core (reads an attached alignment through `core.reads`). The small-variant callers cannot see a deletion of a whole gene, and the recurrent region deletions that matter clinically remove a gene the report
names: 17q12 (HNF1B), 11p13 WAGR (WT1), and whole-gene losses of DBT, LRIG2 and GREB1L. A heterozygous deletion halves the confidently mapped reads over the gene. `gene_copy_state` counts them over the gene's own
span and against unique-sequence CONTROL windows on the same chromosome 2 to 8 megabases away, beyond the longest recurrent deletion (about 1.5 Mb), so the controls are not deleted when the gene is.

WHAT IT SAYS. The ratio of the gene's read density to the control median, and one of: two copies consistent (0.85 to 1.15), one copy consistent (at most 0.65), three or more consistent (at least 1.35), inconclusive
(between), not assessable (the controls hold too few usable windows, or the expected reads over the gene at two copies are under 2,000). WHAT IT DOES NOT SAY. It is a screen from read depth, not a clinical test: it
sees the loss or gain of the whole gene and not an exon, it cannot tell a deletion from a mapping or GC artifact on its own, and a ratio between the bands is never read as normal. Control windows whose density
is under half or over one and a half times their median are dropped (centromeres, gaps, low-mappability stretches).
"""
from __future__ import annotations

import json
import statistics
from functools import lru_cache
from pathlib import Path
from typing import Any

_TRANSCRIPTS = Path(__file__).resolve().parents[1] / "data" / "gene_detection" / "transcripts.json"
NAMED = ("HNF1B", "WT1", "DBT", "LRIG2", "GREB1L")
WINDOW = 10_000
CONTROL_NEAR, CONTROL_STEP, CONTROLS_PER_SIDE = 2_000_000, 250_000, 24      # offsets 2.0 to 7.75 megabases each side
MIN_USABLE_CONTROLS = 20
MIN_EXPECTED_READS = 2_000
TWO_LOW, TWO_HIGH, ONE_MAX, THREE_MIN = 0.85, 1.15, 0.65, 1.35


@lru_cache(maxsize=1)
def _genes() -> dict[str, dict[str, Any]]:
    try:
        t = json.loads(_TRANSCRIPTS.read_text())["genes"]
    except (OSError, ValueError, KeyError):
        return {}
    out = {}
    for g in NAMED:
        x = t.get(g)
        if x and x.get("exons"):
            out[g] = {"chrom": str(x["chrom"]), "span": (min(int(a) for a, _ in x["exons"]), max(int(b) for _, b in x["exons"]))}
    return out


class _Genes(dict):
    def __getitem__(self, k):
        return _genes()[k]

    def __contains__(self, k):
        return k in _genes()


GENES: Any = _Genes()


def _gene_for(gene: str, build: str = "grch38") -> dict[str, Any] | None:
    """The gene's chromosome and span for an alignment of `build` (the GRCh37 span comes from core/grch37_positions.py), or None when there is none."""
    g = _genes().get(gene)
    if g is None or build != "grch37":
        return g
    from core import grch37_positions as G37
    lifted = G37.gene_span(gene)
    return {"chrom": lifted[0], "span": lifted[1]} if lifted else None


def controls_around(chrom: str, mid: int) -> list[tuple[str, int, int]]:
    """Control windows (chrom, start, end): fixed positions 2.0 to 7.75 Mb on each side of `mid`, 10 kb wide."""
    out = []
    for i in range(CONTROLS_PER_SIDE):
        off = CONTROL_NEAR + i * CONTROL_STEP
        for sign in (-1, 1):
            c = mid + sign * off
            if c - WINDOW // 2 > 0:
                out.append((chrom, c - WINDOW // 2, c + WINDOW // 2))
    return out


def controls_for(gene: str, build: str = "grch38") -> list[tuple[str, int, int]]:
    """The control windows (chrom, start, end) for a gene on an alignment of `build`: fixed positions 2.0 to 7.75 Mb on each side of its midpoint, 10 kb wide."""
    g = _gene_for(gene, build)
    return controls_around(g["chrom"], (g["span"][0] + g["span"][1]) // 2)


def control_density(source, chrom: str, mid: int, min_mq: int = 30) -> tuple[float | None, int]:
    """(median read density of the usable control windows, how many were usable); None when fewer than `MIN_USABLE_CONTROLS` are usable."""
    dens = [source.read_count(c, s, e, min_mq) / (e - s) for c, s, e in controls_around(chrom, mid)]
    med0 = statistics.median(dens) if dens else 0.0
    usable = [d for d in dens if med0 > 0 and 0.5 * med0 <= d <= 1.5 * med0]
    return (statistics.median(usable) if len(usable) >= MIN_USABLE_CONTROLS else None), len(usable)


def gene_copy_state(source, gene: str, *, min_mq: int = 30) -> dict:
    """What the read depth over `gene` is consistent with; see the module docstring."""
    if gene not in _genes():
        return {"gene": gene, "state": "not_assessable", "reason": "the screen has no coordinates for this gene"}
    from core.read_build import source_refusal
    wrong_build = source_refusal(source, ("grch37", "grch38"), "the screen has no gene spans for that build (ledger E-790)")
    if wrong_build:                      # read counts over spans of another build are counts over other loci, and "two copies consistent" there is about no gene
        return {"gene": gene, "state": "not_assessable", "reason": wrong_build}
    build = getattr(source, "build", "grch38")
    g = _gene_for(gene, build)
    if g is None:
        return {"gene": gene, "state": "not_assessable", "reason": f"the gene's span could not be placed on {build.upper().replace('GRCH', 'GRCh')} (it does not map between the assemblies in one piece)"}
    lo, hi = g["span"]
    try:
        n_gene = source.read_count(g["chrom"], lo - 1, hi, min_mq)
        dens = [source.read_count(c, s, e, min_mq) / (e - s) for c, s, e in controls_for(gene, build)]
    except (OSError, ValueError, KeyError, RuntimeError, AttributeError) as exc:
        return {"gene": gene, "state": "not_assessable", "reason": f"the read counts could not be made ({type(exc).__name__})"}
    med0 = statistics.median(dens) if dens else 0.0
    usable = [d for d in dens if med0 > 0 and 0.5 * med0 <= d <= 1.5 * med0]
    if len(usable) < MIN_USABLE_CONTROLS:
        return {"gene": gene, "state": "not_assessable", "reason": f"only {len(usable)} usable control windows (at least {MIN_USABLE_CONTROLS} are needed): the read depth around the gene is too thin or too uneven"}
    ctl = statistics.median(usable)
    span = hi - lo + 1
    if ctl * span < MIN_EXPECTED_READS:
        return {"gene": gene, "state": "not_assessable", "reason": f"read depth too thin: about {ctl * span:.0f} reads expected over the gene at two copies (at least {MIN_EXPECTED_READS} are needed)"}
    ratio = (n_gene / span) / ctl
    state = ("two_copies_consistent" if TWO_LOW <= ratio <= TWO_HIGH else "one_copy_consistent" if ratio <= ONE_MAX else
             "three_copies_consistent" if ratio >= THREE_MIN else "inconclusive")
    return {"gene": gene, "state": state, "ratio": round(ratio, 3), "gene_reads": int(n_gene), "gene_span": span, "control_windows": len(usable), "control_density": round(ctl, 5)}
