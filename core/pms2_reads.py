# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""PMS2 and its pseudogene PMS2CL from the reads: how many copies of each there are and where the two exchange sequence (B21, 2026-11-28).

PMS2 (Lynch syndrome) shares its last 20 kb with PMS2CL, about 0.75 Mb away on the other strand, at 98.8% identity, and gene conversion between the two is common. Short reads cannot tell the two loci apart over
exons 12 to 15: of the 236 single-base sites that differ in the shared block only 24 lie in exon 11, one each in exons 13 and 14, none in exon 12 and seven in the 3' UTR part of exon 15, and published long-read work
finds that exon 15 has no differentiating variant at all and that exons 13 to 14 convert often (Paraphase paper, Nat Commun 2025, doi:10.1038/s41467-025-57505-2). So a variant seen in exons 12 to 15 by short reads CANNOT be
assigned to PMS2 or to PMS2CL, and this module says so every time. What it can read: the copies of PMS2 (depth over its unique first half, exons 1 to 10), the copies of PMS2CL (what the shared block holds beyond
PMS2's), and runs of sites through the intronic block where one locus carries the other's sequence.

`core/paralog_pooled.py` does the counting; this module slices the person's alignment, runs it and says what the counts show in plain words.

WHAT IT DOES NOT SAY. It does not look for pathogenic variants and is not a Lynch syndrome result; a run of shifted sites is common and is not a finding by itself (49 of 52 public genomes show at least one);
it is a screen from short reads, to confirm by long-range PCR, MLPA or long reads. A no-call or an unreadable alignment is never a normal result. Validation: validation/paralog_panel_pms2_pms2cl_2026-11-28.json and
docs/HARD_GENE_CALLERS.md.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any

from core import paralog_pooled as P

PAIR_KEY = "PMS2_PMS2CL"
CALLER = "in-house pooled paralog reader (core/paralog_pooled.py)"
SCREEN_NOTE = "A screen from short reads, not a clinical result: confirm a finding by MLPA, long-range PCR or long-read sequencing."
AMBIGUOUS_NOTE = ("PMS2 exons 12 to 15 cannot be read by short reads: PMS2CL carries almost the same sequence there (exon 15 has no differentiating site, exons 13 and 14 one each, exon 12 none), so a variant seen "
                  "in those exons cannot be assigned to PMS2 or to its pseudogene. A negative short-read result for those exons is not a negative result.")


@dataclass(frozen=True)
class Pms2Call:
    status: str                         # "called", "no_call" or "not_assessed"
    reason: str
    pooled: P.PooledCall | None
    statements: tuple[str, ...]

    def engine_reading(self) -> dict[str, Any]:
        """What the engine reads: the counts and their basis, the standing limit and the words, never a diagnosis."""
        return {"PMS2": {"status": self.status, "reason": self.reason, "caller": CALLER, "pooled": None if self.pooled is None else self.pooled.engine_reading(),
                         "statements": list(self.statements), "paralog_ambiguous_exons": "12-15", "screen_note": SCREEN_NOTE}}


def interpret(p: P.PooledCall) -> Pms2Call:
    """Plain words for a pooled call (pure; the slicing is `call_pms2`). The standing limit is always the last statement."""
    if p.status != "called":
        why = "could not be read" if p.status == "not_assessed" else "could not be called"
        return Pms2Call(p.status, p.reason, p, (f"PMS2 {why} from this alignment: {p.reason}. This is not a negative result.", AMBIGUOUS_NOTE))
    out: list[str] = []
    g, q = p.gene_cn, p.paralog_cn
    assert g is not None and q is not None
    if (g, q) == (2, 2):
        out.append("PMS2 and its pseudogene PMS2CL each have two copies (the usual arrangement).")
    else:
        if g != 2:
            out.append(f"PMS2 has {g} {'copy' if g == 1 else 'copies'} (two are usual): a deletion or duplication that includes the first half of the gene (exons 1 to 10, which short reads can count). "
                       "Loss of a PMS2 copy is a recognized cause of Lynch syndrome; confirm by MLPA.")
        if q != 2:
            out.append(f"PMS2CL has {q} {'copy' if q == 1 else 'copies'} (two are usual). A change in the pseudogene's copies does not by itself affect PMS2.")
    for t in p.tracts:
        span = f"chr7:{t.first_gene_pos:,}-{t.last_gene_pos:,}"
        if t.direction == "more_paralog_like":
            out.append(f"A run of {t.sites} consecutive sites ({span}) reads {t.mean_fraction:.2f} PMS2-like against a usual {p.baseline_fraction:.2f}: one PMS2 copy carries PMS2CL-like sequence there "
                       "(a gene conversion). Such runs are common in the population and are not a finding by themselves; they mark where reads of the two loci cannot be told apart.")
        else:
            out.append(f"A run of {t.sites} consecutive sites ({span}) reads {t.mean_fraction:.2f} PMS2-like against a usual {p.baseline_fraction:.2f}: one PMS2CL copy carries PMS2-like sequence there "
                       "(a gene conversion). Such runs are common in the population and are not a finding by themselves.")
    out.append("This reading counts copies and sequence exchange. It does not look for pathogenic variants of PMS2 and is not a Lynch syndrome result.")
    out.append(AMBIGUOUS_NOTE)
    return Pms2Call("called", p.reason, p, tuple(out))


def call_pms2(source: str, work_dir: str | Path, *, reference: str | None = None, workers: int = 1, build: str = "grch38") -> Pms2Call:
    """PMS2 and PMS2CL from an alignment: slice the windows into a private temporary folder (deleted when the call returns), count and interpret."""
    return interpret(P.slice_and_read(source, work_dir, P.load_pair(PAIR_KEY, build=build), reference=reference, workers=workers))
