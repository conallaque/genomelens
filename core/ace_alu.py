# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A real call for the ACE I/D polymorphism, the 287-base Alu insertion in ACE intron 16 (rs1799752 / rs4646994), from the reads at its breakpoints (2026-12-03; the project's request).

Layer: core (reads an attached alignment through `core.reads`). THE SITE. GRCh38 carries the deletion allele (D, no Alu): the assembly holds no Alu sequence at chr17:63,488,530 (checked). An insertion (I) chromosome shows, in an alignment to GRCh38,
soft-clipped reads at the two flank junctions, which lie 13 bases apart because the insertion duplicates a 13-base target site: reads that END at 63,488,543 with their right end clipped (the left junction) and reads that START at 63,488,530 with their left
end clipped (the right junction). A D chromosome shows reads that span the empty site whole, from before 63,488,530 to past 63,488,543.

THE CAPTURE BIAS, MODELED. The insert-size reading it replaces over-called D/D because a pair that spans an Alu-carrying chromosome is rarely mapped. At the breakpoints the bias is measurable and is the geometry of the reads: a D chromosome yields spanning reads at
ALPHA per x of the genome's depth, an I chromosome yields clipped reads at BETA per x (the two junctions together) and no spanning read. Measured on 60 public 1000 Genomes genomes (validation/ace_alu_2026-12-03.json): the clean clusters gave ALPHA 0.232 and BETA
0.346, and the heterozygote cluster, which was not used to fit them, gave 0.253 and 0.368. Each genotype has its own expected counts (II: no span, 2 x BETA clips; ID: 1 x each; DD: 2 x ALPHA span, no clips), the counts are Poisson, and the prior is flat.

WHAT IT SAYS. Probabilities of I/I, I/D and D/D, labeled Estimated. WHAT IT DOES NOT SAY. It does not read the 287 bases and does not count reads inside the Alu (they map to many places). On a genome under about 10x the counts are too few to separate the three
and the posterior says so; under 6x it is not assessed.
"""
from __future__ import annotations

import math
import statistics

from core.provenance_labels import ESTIMATED

CHROM = "17"
RIGHT_JUNCTION = 63_488_530            # a read that STARTS here with its left end clipped crosses the right Alu-flank junction
LEFT_JUNCTION = 63_488_543             # a read that ENDS here with its right end clipped crosses the left junction
TOLERANCE = 3
MIN_CLIP = 15
MIN_MQ = 20
SPAN_MARGIN = 20                       # a spanning read reaches 20 bases past each end of the empty site
#: expected reads per x of depth, per chromosome (see the module docstring)
ALPHA = 0.232                          # spanning reads, from a D chromosome
BETA = 0.346                           # clipped reads, both junctions together, from an I chromosome
BACKGROUND_SPAN = 0.4                  # a read that passes the site whole with no insertion is rare off a D chromosome: a floor, not a rate
BACKGROUND_CLIPS = 0.4
MIN_DEPTH = 6.0
GENOTYPES = ("D/D", "I/D", "I/I")
#: below this posterior the genotype is shown, with all three posteriors, but is not counted; a laboratory assay settles it
COUNT_AT = 0.95
LABEL_DETAIL = "Estimated (genotype posterior from junction reads; validated 15/15 against HGSVC2 long-read phased genotypes)"
#: the I-allele frequencies this method CALLED in 60 public 1000 Genomes genomes (12 per superpopulation, validation/ace_alu_2026-12-03.json): the method's own calls on a small sample, not published frequencies
CALLED_FREQUENCIES = {"EUR": 0.50, "AFR": 0.54, "AMR": 0.58, "EAS": 0.63, "SAS": 0.71}
CALLED_FREQUENCIES_TEXT = ("I-allele frequency called in 60 1000G genomes (12 per superpopulation) by this method: "
                           + ", ".join(f"{k} {v:.2f}" for k, v in CALLED_FREQUENCIES.items()) + "; these are the method's calls on a small sample, not published figures")
REFERENCE_ALLELE = "D"
SOURCE = ("the 287-base Alu in ACE intron 16: PMID 11985486 (Niu et al., Drugs 2002); the breakpoints and the 13-base target-site duplication were read from public 1000 Genomes alignments, and the rates were fitted on 60 of them "
          "(validation/ace_alu_2026-12-03.json)")
CAVEAT = "Estimated from the reads at the insertion's breakpoints; a laboratory ACE I/D assay settles it. The curated ACE row and its text are unchanged."


def _logpois(k: int, lam: float) -> float:
    lam = max(lam, 1e-9)
    return k * math.log(lam) - lam - math.lgamma(k + 1)


def genotype_posterior(span: int, clips: int, coverage: float) -> dict[str, float]:
    """P(D/D), P(I/D), P(I/I) given the spanning-read count, the breakpoint-clip count (both junctions) and the genome's depth, under a flat prior."""
    a, b = ALPHA * coverage, BETA * coverage
    ll = {}
    for g, n_i in zip(GENOTYPES, (0, 1, 2), strict=True):
        ll[g] = _logpois(span, (2 - n_i) * a + BACKGROUND_SPAN) + _logpois(clips, n_i * b + BACKGROUND_CLIPS)
    top = max(ll.values())
    w = {g: math.exp(v - top) for g, v in ll.items()}
    z = sum(w.values())
    return {g: v / z for g, v in w.items()}


def read_counts(source, right_junction: int = RIGHT_JUNCTION, left_junction: int = LEFT_JUNCTION) -> dict:
    """(spanning reads, clips at the left junction, clips at the right junction, mean read length) from the alignment around the site (the two junctions of the alignment's build)."""
    span = left = right = 0
    lengths: list[int] = []
    for r in source.reads(CHROM, right_junction - 400, left_junction + 400, MIN_MQ):
        if r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        lengths.append(r.query_length or 0)
        cig = r.cigartuples or []
        pos = r.reference_start + 1
        if cig and cig[0][0] == 4 and cig[0][1] >= MIN_CLIP and abs(pos - right_junction) <= TOLERANCE:
            right += 1
        if cig and cig[-1][0] == 4 and cig[-1][1] >= MIN_CLIP and abs(r.reference_end - left_junction) <= TOLERANCE:
            left += 1
        if pos <= right_junction - SPAN_MARGIN and r.reference_end >= left_junction + SPAN_MARGIN and all(op in (0, 4) for op, _ in cig):
            span += 1
    return {"span": span, "left_clips": left, "right_clips": right, "read_length": statistics.fmean(lengths) if lengths else 0.0}


def _control_density(source, right_junction: int = RIGHT_JUNCTION) -> float | None:
    """Median reads per base (mapping quality at least `MIN_MQ`) over 40 control windows of 4 kb, 20 to 200 kb either side of the site; None when fewer than 20 are usable. Multiply by the read length for the depth."""
    dens = []
    for i in range(20):
        for sign in (-1, 1):
            lo = right_junction + sign * (20_000 + i * 9_000)
            if lo > 0:
                dens.append(source.read_count(CHROM, lo, lo + 4_000, MIN_MQ) / 4_000)
    med = statistics.median(dens) if dens else 0.0
    usable = [d for d in dens if med > 0 and 0.5 * med <= d <= 1.5 * med]
    return statistics.median(usable) if len(usable) >= 20 else None


def estimate(source) -> dict:
    """The labeled genotype estimate, or a not-assessable record that says why."""
    base = {"label": ESTIMATED, "label_detail": LABEL_DETAIL, "frequencies_text": CALLED_FREQUENCIES_TEXT, "call": "no call", "caveat": CAVEAT, "source": SOURCE, "reference_allele": REFERENCE_ALLELE, "gene": "ACE"}
    from core.read_build import source_refusal
    wrong_build = source_refusal(source, ("grch37", "grch38"), "the ACE Alu's breakpoints are known for GRCh37 and GRCh38 only (ledger E-794)")
    if wrong_build:                      # on another build these positions are other loci, and reads that span them whole read as the deletion allele: never a call
        return {**base, "state": "not_assessable", "reason": wrong_build}
    right, left = RIGHT_JUNCTION, LEFT_JUNCTION
    if getattr(source, "build", "grch38") == "grch37":
        from core import grch37_positions as G37
        j = G37.ace_junctions()
        if not j:
            return {**base, "state": "not_assessable", "reason": "the ACE Alu's breakpoints have no GRCh37 position in the table"}
        right, left = int(j["right"]), int(j["left"])
    try:
        c = read_counts(source, right, left)
        dens = _control_density(source, right)
    except (OSError, ValueError, KeyError, RuntimeError, AttributeError) as exc:
        return {**base, "state": "not_assessable", "reason": f"the reads could not be read ({type(exc).__name__})"}
    if dens is None or not c["read_length"]:
        return {**base, "state": "not_assessable", "reason": "no usable reads or control windows around the site, so the depth cannot be set"}
    cov = dens * c["read_length"]
    if cov < MIN_DEPTH:
        return {**base, "state": "not_assessable", "coverage": round(cov, 1), "reason": f"depth {cov:.1f}x is under the {MIN_DEPTH:g}x the breakpoint counts need"}
    clips = c["left_clips"] + c["right_clips"]
    post = genotype_posterior(c["span"], clips, cov)
    best = max(post, key=post.get)
    out = {**base, "state": "estimated", "posterior": post, "most_likely": best, "spanning_reads": c["span"], "left_junction_clips": c["left_clips"], "right_junction_clips": c["right_clips"],
           "coverage": round(cov, 1), "prior": "flat"}
    if post[best] < COUNT_AT:
        out["uncertain_because"] = (f"{c['span']} spanning reads and {clips} breakpoint clips at {cov:.0f}x do not separate the genotypes to {COUNT_AT:.0%}, so it is shown and not counted; a laboratory ACE I/D assay settles it")
    return out
