# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The alpha-globin gene pair (HBA2 and HBA1) from the reads: how many copies of the duplicated unit a genome has (B21, 2026-11-28).

HBA2 and HBA1 lie 3.8 kb apart and share a block of 1.7 kb at 98.5% identity. The common alpha-thalassemia deletions (the 3.7 kb and 4.2 kb single-gene deletions, and others) remove one copy of the unit, so
a genome usually has four copies, and a genome with one gene deleted on one chromosome has three. A small-variant caller cannot see this, and a copy-number caller misreads it: reads of the two genes fit either.
`core/paralog_pooled.py` counts the reads of BOTH genes together at the 22 sites where they differ and the depth over the shared block against a control of unique sequence on the same chromosome arm; this module
slices the person's alignment, runs it and says what the counts show in plain words.

WHAT IT SAYS. The number of copies of the unit and how they divide into "HBA2-like" and "HBA1-like" at the sites read (two and two is the usual arrangement; one and two is what the loss of one gene on one chromosome
leaves, because the remaining hybrid gene reads HBA1-like at those sites), and, where the first site read stays HBA2-like in that pattern, a hybrid gene with HBA2 sequence at its 5' end, which is what the 3.7 kb
deletion leaves.

WHAT IT DOES NOT SAY. It is a screen from short reads, not a clinical result. It does not look for point variants of either gene (hemoglobin Constant Spring and others) or name the deletions (--SEA and others);
two copies cannot be told apart as one gene missing on each chromosome or both missing on one. A depth halfway between two whole numbers gives no call: on 52 public genomes about a quarter did, because the depth over a
1.7 kb block, against a control, has a spread of 0.2 copies. A no-call or an unreadable alignment is never a normal result. Validation: validation/paralog_panel_hba2_hba1_2026-11-28.json and docs/HARD_GENE_CALLERS.md.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any

from core import paralog_pooled as P

PAIR_KEY = "HBA2_HBA1"
CALLER = "in-house pooled paralog reader (core/paralog_pooled.py)"
SCREEN_NOTE = "A screen from short reads, not a clinical result: confirm a finding with a clinical alpha-globin gene test (gap-PCR or MLPA)."
FIRST_SITE_ID = "HBA2_171997"


@dataclass(frozen=True)
class HbaCall:
    status: str                         # "called", "no_call" or "not_assessed"
    reason: str
    pooled: P.PooledCall | None
    statements: tuple[str, ...]

    def engine_reading(self) -> dict[str, Any]:
        """What the engine reads: the counts and their basis and the words, never a diagnosis."""
        return {"HBA": {"status": self.status, "reason": self.reason, "caller": CALLER, "pooled": None if self.pooled is None else self.pooled.engine_reading(),
                        "statements": list(self.statements), "screen_note": SCREEN_NOTE}}


def interpret(p: P.PooledCall) -> HbaCall:
    """Plain words for a pooled call (pure; the slicing is `call_hba`)."""
    if p.status != "called":
        why = "could not be read" if p.status == "not_assessed" else "could not be called"
        return HbaCall(p.status, p.reason, p, (f"The alpha-globin genes {why} from this alignment: {p.reason}. This is not a negative result.",))
    g, q, t = p.gene_cn, p.paralog_cn, p.total_cn
    out: list[str] = []
    assert g is not None and q is not None and t is not None
    split = f"{g} reading HBA2-like and {q} reading HBA1-like at the sites read"
    if (g, q) == (2, 2):
        out.append(f"Four copies of the alpha-globin gene unit, {split}: the usual arrangement.")
    elif t == 3:
        out.append(f"Three copies of the alpha-globin gene unit, {split}. That is what the loss of one gene copy on one chromosome gives (the common 3.7 kb and 4.2 kb single-gene deletions); "
                   "such a deletion usually causes no symptoms in the carrier.")
        if (g, q) == (1, 2) and FIRST_SITE_ID in p.shifted_sites:
            out.append("The first site read (chr16:171,997) stays HBA2-like while the later sites read HBA1-like: a hybrid gene with HBA2 sequence at its 5' end, which is what the 3.7 kb deletion leaves.")
    elif t == 2:
        out.append(f"Two copies of the alpha-globin gene unit, {split}: two fewer than usual. That is either one gene copy missing on each chromosome or both genes missing on one chromosome (the form that "
                   "causes hemoglobin Bart's hydrops fetalis in a child whose parents both carry it); this reading cannot tell them apart.")
    elif t < 2:
        out.append(f"{t} {'copy' if t == 1 else 'copies'} of the alpha-globin gene unit, {split}: far fewer than usual (four).")
    elif t >= 5:
        out.append(f"{t} copies of the alpha-globin gene unit, {split}: an extra copy (a duplication or triplication, such as the anti-3.7 kb arrangement).")
    else:
        out.append(f"{t} copies of the alpha-globin gene unit, {split}.")
    for tr in p.tracts:
        out.append(f"A run of {tr.sites} consecutive sites (chr16:{tr.first_gene_pos:,}-{tr.last_gene_pos:,}) reads {tr.mean_fraction:.2f} HBA2-like against a usual {p.baseline_fraction:.2f}: "
                   f"{'an HBA2 copy carries HBA1-like sequence' if tr.direction == 'more_paralog_like' else 'an HBA1 copy carries HBA2-like sequence'} there.")
    out.append("This reading counts copies. It does not look for point variants of HBA1 or HBA2 (hemoglobin Constant Spring and others) or name deletions such as --SEA.")
    return HbaCall("called", p.reason, p, tuple(out))


def call_hba(source: str, work_dir: str | Path, *, reference: str | None = None, workers: int = 1, build: str = "grch38") -> HbaCall:
    """The alpha-globin genes from an alignment: slice the windows into a private temporary folder (deleted when the call returns), count and interpret."""
    return interpret(P.slice_and_read(source, work_dir, P.load_pair(PAIR_KEY, build=build), reference=reference, workers=workers))
