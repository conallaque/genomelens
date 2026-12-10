# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""GBA from the reads: how many copies of GBA1 and of its pseudogene GBAP1 a genome has, and which sequence each carries (B21, 2026-11-27).

GBA1 (Gaucher disease; the commonest genetic risk factor for Parkinson's disease) shares its last 3 kb with GBAP1, 16 kb upstream, and short reads from the two cannot be told apart by their mapping: on a real 35x genome
about half of the reads over exons 8 to 11 have mapping quality 0. A small-variant caller reading GBA1 alone therefore sees a mixture, and the recombinant alleles that carry the pseudogene's sequence into the gene
(L444P, A456P, V460V and others) are exactly what it misses. `core/paralog_pooled.py` counts the reads of both loci together at the 59 sites where the two differ; this module slices the person's alignment, runs it
and says what the counts show in plain words.

WHAT IT SAYS. (1) The copy numbers of GBA1 and GBAP1, read from depth in each locus's own half: two and two is normal; a third GBAP1 copy is common and harmless in itself. (2) A TRACT: a run of consecutive sites where
the pooled fraction departs from the genome's own baseline: "more_paralog_like" is a GBA1 copy carrying pseudogene-like sequence (a gene conversion or recombinant allele, which can carry Gaucher and Parkinson's
disease variants), "more_gene_like" is a pseudogene copy carrying gene-like sequence (no risk in itself). (3) c.1448T>C (L444P, GRCh38 chr1:155,235,252 on the plus strand), read at its own site: the one variant of
these that a single base can show.

WHAT IT DOES NOT SAY. It is a screen from short reads, not a clinical result: a tract or a shifted L444P site is a reason to confirm by long-range PCR or long reads, and "nothing found" means nothing was seen at
these 59 sites, not that GBA is normal (it does not read the 55 bp deletion that tells the loci apart, any variant the two share, or the unique half of GBA1, which an ordinary caller handles). A no-call or an unread
alignment is never a normal result. Validation: validation/paralog_panel_gba1_gbap1_2026-11-28.json (52 public 1000 Genomes genomes and HG002) and docs/HARD_GENE_CALLERS.md.
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from core import paralog_pooled as P

PAIR_KEY = "GBA1_GBAP1"
CALLER = "in-house pooled paralog reader (core/paralog_pooled.py)"
#: GBA1 c.1448T>C (p.Leu483Pro, legacy p.Leu444Pro): the plus-strand base at this GRCh38 position is A in GBA1 and G in GBAP1
L444P_SITE_ID = "GBA1_155235252"
SCREEN_NOTE = "A screen from short reads, not a clinical result: confirm a finding by long-range PCR or long-read sequencing."


@dataclass(frozen=True)
class GbaCall:
    status: str                         # "called", "no_call" or "not_assessed"
    reason: str
    pooled: P.PooledCall | None
    statements: tuple[str, ...]         # what the counts show, in plain words
    l444p: dict[str, Any]               # the reading at the c.1448 site

    def engine_reading(self) -> dict[str, Any]:
        """What the engine reads: the counts and their basis, the L444P reading and the words, never a diagnosis."""
        return {"GBA": {"status": self.status, "reason": self.reason, "caller": CALLER, "pooled": None if self.pooled is None else self.pooled.engine_reading(),
                        "l444p": self.l444p, "statements": list(self.statements), "screen_note": SCREEN_NOTE}}


def _l444p(p: P.PooledCall) -> dict[str, Any]:
    """The reading at the c.1448 site: is the pooled fraction pulled toward the pseudogene's base the way one GBA1 copy carrying it would pull it?"""
    row = next(((n, f) for sid, n, f in p.site_fractions if sid == L444P_SITE_ID), None)
    if p.status != "called" or row is None or p.expected_fraction is None or p.gene_cn is None or p.paralog_cn is None:
        return {"status": "not_assessable", "reason": "the pooled counts at this site could not be used", "reads": None, "fraction": None}
    n, f = row
    expected = p.expected_fraction
    se = math.sqrt(max(expected * (1 - expected), 1e-9) / n) * P.OVERDISPERSION
    z_normal = (f - expected) / se
    one_copy = (p.gene_cn - 1) / (p.gene_cn + p.paralog_cn) if p.gene_cn >= 1 else None
    z_one = None if one_copy is None else (f - one_copy) / se
    base: dict[str, Any] = {"reads": n, "fraction": f, "expected_fraction": round(expected, 3), "expected_if_one_gba1_copy_carries_it": None if one_copy is None else round(one_copy, 3),
                            "z_against_normal": round(z_normal, 2), "z_against_one_copy": None if z_one is None else round(z_one, 2)}
    gap = f - expected
    if gap <= -P.MIN_SHIFT and z_normal <= -P.Z_SHIFT:
        state = "supported_one_copy" if z_one is not None and abs(z_one) <= 2.5 else "shifted_not_one_copy"
    elif gap <= -0.10 and z_normal <= -2.5:
        state = "possible"
    elif gap >= P.MIN_SHIFT and z_normal >= P.Z_SHIFT:
        state = "shifted_gene_like"
    else:
        state = "not_supported"
    return {"status": state, **base}


def interpret(p: P.PooledCall) -> GbaCall:
    """Plain words for a pooled call (pure; the slicing is `call_gba`)."""
    l444p = _l444p(p)
    if p.status != "called":
        why = "could not be read" if p.status == "not_assessed" else "could not be called"
        return GbaCall(p.status, p.reason, p, (f"GBA {why} from this alignment: {p.reason}. This is not a negative result.",), l444p)
    out: list[str] = []
    cn_g, cn_p = p.gene_cn, p.paralog_cn
    if (cn_g, cn_p) == (2, 2):
        out.append("GBA1 and its pseudogene GBAP1 each have two copies (the usual arrangement).")
    else:
        if cn_g != 2:
            out.append(f"GBA1 has {cn_g} {'copy' if cn_g == 1 else 'copies'} (two are usual): a deletion, duplication or rearrangement that includes GBA1.")
        if cn_p != 2:
            out.append(f"GBAP1 has {cn_p} {'copy' if cn_p == 1 else 'copies'} (two are usual). Copy-number changes that span GBAP1 are common in people of African ancestry and are not a risk in themselves.")
    for t in p.tracts:
        span = f"chr1:{t.first_gene_pos:,}-{t.last_gene_pos:,}"
        if t.direction == "more_paralog_like":
            out.append(f"{t.sites} consecutive sites ({span}) read {t.mean_fraction:.2f} gene-like where about {p.baseline_fraction:.2f} is usual: one GBA1 copy carries pseudogene-like sequence there, the pattern of a "
                       "gene conversion or a recombinant allele. Such alleles can carry Gaucher and Parkinson's disease variants (c.1448T>C, p.L444P, among others); a short-read screen cannot say which.")
        else:
            out.append(f"{t.sites} consecutive sites ({span}) read {t.mean_fraction:.2f} gene-like where about {p.baseline_fraction:.2f} is usual: a pseudogene copy carries gene-like sequence there. "
                       "That is not a risk allele in itself.")
    st = l444p["status"]
    if st == "supported_one_copy":
        out.append(f"At c.1448 (L444P) the pooled fraction is {l444p['fraction']:.2f} from {l444p['reads']} reads where {l444p['expected_fraction']:.2f} is usual and "
                   f"{l444p['expected_if_one_gba1_copy_carries_it']:.2f} is what one GBA1 copy carrying the pseudogene's base gives: the counts support one copy of c.1448T>C (L444P).")
    elif st == "possible":
        out.append(f"At c.1448 (L444P) the pooled fraction is {l444p['fraction']:.2f} from {l444p['reads']} reads (usual {l444p['expected_fraction']:.2f}): a weak shift toward the pseudogene's base, not enough to say.")
    elif st == "shifted_not_one_copy":
        out.append(f"At c.1448 (L444P) the pooled fraction is {l444p['fraction']:.2f} from {l444p['reads']} reads (usual {l444p['expected_fraction']:.2f}): shifted toward the pseudogene's base by more or less than one copy explains.")
    elif st == "shifted_gene_like":
        out.append(f"At c.1448 the pooled fraction is {l444p['fraction']:.2f} from {l444p['reads']} reads (usual {l444p['expected_fraction']:.2f}): shifted AWAY from the pseudogene's base, which is not L444P.")
    if not p.tracts and st in ("not_supported", "not_assessable") and not p.shifted_sites:
        out.append("No run of shifted sites and no shift at c.1448 was seen at the sites read. That is not a clinical negative: the 55 bp deletion that tells the loci apart, variants the two share and "
                   "the unique half of GBA1 are not read here.")
    if p.shifted_sites:
        out.append(f"{len(p.shifted_sites)} single site(s) are shifted outside any run ({', '.join(p.shifted_sites)}): sample-specific variation at a site where the loci differ, not a finding.")
    return GbaCall("called", p.reason, p, tuple(out), l444p)


def call_gba(source: str, work_dir: str | Path, *, reference: str | None = None, workers: int = 1, build: str = "grch38") -> GbaCall:
    """GBA from an alignment: slice the six windows into a private temporary folder (deleted when the call returns), count, and interpret. `source` is a BAM or CRAM, local or a public CRAM over HTTPS,
    with the reference it was written against for a CRAM. An alignment that cannot be read is "not_assessed", never normal."""
    return interpret(P.slice_and_read(source, work_dir, P.load_pair(PAIR_KEY, build=build), reference=reference, workers=workers))
