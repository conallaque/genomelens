# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""MAOA-uVNTR and 5-HTTLPR estimated from the insert sizes of read pairs that span the repeat (G3 D-A-516, 2026-12-03; the coordinator's ruling: a labeled estimate beside the curated rows, which are unchanged).

Layer: core (reads an attached alignment through `core.reads`). Both repeats are about 360 bases (5-HTTLPR) or 120 bases (MAOA-uVNTR) wide inside GC-rich sequence. A 43-base deletion (5-HTTLPR, the 14-repeat short allele against the
16-repeat long one; PMID 19521089, PMID 10089018) or a 30-base repeat unit (MAOA-uVNTR: 3, 3.5, 4 or 5 copies; Sabol et al., PMID 9799080) leaves no read to count: a 150-base read cannot span it, and a read that partly spans it is
soft-clipped or mapped uncertainly. A READ PAIR can: the fragment length the alignment gives it is shorter than the reference's by the deletion when the person carries it. So the estimate takes the fragment lengths of pairs that
span the repeat and compares them with those of pairs spanning an equally wide window elsewhere on the same chromosome (the same selection of long fragments, so the same bias), and gives each genotype a probability by the
Gaussian likelihood of the lengths, each fragment drawn from one of the person's chromosomes with equal chance, under a flat prior.

WHAT IT SAYS. Probabilities of genotypes and, for MAOA, of the activity class (3.5 and 4 repeats high, 3 and 5 low, as the cited paper measured in transfected cells; 2 repeats are not classified there). It is an ESTIMATE: the call
stays a no-call, no public length truth has validated it, and 3.5 against 4 repeats differ by 15 bases, which tens of pairs cannot always separate. WHAT IT DOES NOT SAY. It does not read the repeat, does not see the rs25531 base
inside 5-HTTLPR, and does not change the curated proxy rows (rs25531, rs6323) or what is printed for them.
"""
from __future__ import annotations

import itertools
import math
import statistics
from typing import Any

from core.provenance_labels import ESTIMATED

MIN_PAIRS = 3
MIN_CONTROL = 300
#: GRCh38. 5-HTTLPR: the two unique flanks of the repeat array begin at chr17:30,237,103 and 30,237,462 (rs25531 lies inside); the reference carries the long allele, so S = -43. MAOA-uVNTR: four 30-base units at
#: chrX:43,654,457-43,654,577 (the reference carries four), so 3R = -30, 3.5R = -15, 5R = +30 and 2R = -60. Found by scanning the assembly for the tandem array, then checked against the cited paper's unit length.
LOCI: dict[str, dict[str, Any]] = {
    "5-HTTLPR": {"gene": "SLC6A4", "chrom": "17", "left": 30_237_103, "right": 30_237_477, "shifts": {"L": 0.0, "S": -43.0}, "ploidy": 2,
                 "source": "the 43-base long/short difference: PMID 19521089 (Albani et al., Eur Neurol 2009), PMID 10089018 (Michaelovsky et al., Mol Psychiatry 1999)", "classes": {}},
    "MAOA-uVNTR": {"gene": "MAOA", "chrom": "X", "left": 43_654_440, "right": 43_654_600, "shifts": {"2R": -60.0, "3R": -30.0, "3.5R": -15.0, "4R": 0.0, "5R": 30.0}, "ploidy": None,
                   "source": "PMID 9799080 (Sabol, Hu, Hamer, Hum Genet 1998): 3.5 and 4 copies transcribe 2 to 10 times more efficiently than 3 or 5",
                   "classes": {"high": ("3.5R", "4R"), "low": ("3R", "5R")}},
}
CAVEAT = ("Estimated from the insert sizes of read pairs spanning the repeat; no public length truth validated. The call itself stays a no-call and the curated rows beside it are unchanged.")


def _normal_logpdf(x: float, mu: float, sd: float) -> float:
    return -0.5 * ((x - mu) / sd) ** 2 - math.log(sd * math.sqrt(2 * math.pi))


def _ploidy(source, loc: dict, sex: str | None = None) -> int | None:
    if loc["ploidy"]:
        return int(loc["ploidy"])
    if loc["chrom"] == "X" and str(sex or "").upper()[:1] in ("M", "F"):
        return 1 if str(sex).upper()[:1] == "M" else 2
    try:
        sp = source.sex_ploidy
        p = (sp() if callable(sp) else sp).get(loc["chrom"])
    except (AttributeError, OSError, ValueError, RuntimeError):
        p = None
    return int(p) if p in (1, 1.0, 2, 2.0) else None


def estimate(source, name: str, sex: str | None = None) -> dict:
    """The labeled genotype estimate for one named locus (see the module docstring), or a not-assessable record that says why."""
    return estimate_locus(source, name, LOCI[name], sex)


def estimate_locus(source, name: str, loc: dict, sex: str | None = None) -> dict:
    """The same estimate for a locus given as a dict (chrom, left, right, shifts, ploidy, gene, source, classes): the five indel no-calls of `core.indel_no_call_estimates` reuse it."""
    base = {"locus": name, "gene": loc["gene"], "label": ESTIMATED, "call": "no call", "caveat": CAVEAT, "source": loc["source"]}
    from core.read_build import source_refusal
    wrong_build = source_refusal(source, ("grch37", "grch38"), "the repeat loci have no coordinates for that build (ledger E-790)")
    if wrong_build:                      # fragments spanning a position of another build are fragments over another locus: no genotype is estimated from them
        return {**base, "state": "not_assessable", "reason": wrong_build}
    if getattr(source, "build", "grch38") == "grch37":
        from core import grch37_positions as G37
        lifted = G37.insert_locus(name)
        if not lifted:
            return {**base, "state": "not_assessable", "reason": "the locus's flanks do not map to GRCh37 in one piece, so the read pairs are not asked"}
        loc = {**loc, "chrom": lifted["chrom"], "left": lifted["left"], "right": lifted["right"]}
    try:
        # A shift of hundreds of bases (an Alu insertion) pushes a pair past the aligner's "proper pair" insert-size limit, so for such a locus (`relaxed`) the proper-pair rule is dropped, on the spanning pairs and the controls
        # alike, and fragments over 1,500 bases (chimeras and mate-mapping errors) are left out of both.
        kw = {"proper": False, "max_tlen": 1500} if loc.get("relaxed") else {}
        span = [float(x) for x in source.fragment_sizes(loc["chrom"], loc["left"], loc["right"], **kw)]
        ctl = [float(x) for x in source.control_fragment_sizes(loc["chrom"], loc["right"] - loc["left"], near=(loc["left"] + loc["right"]) // 2, **kw)]
    except (OSError, ValueError, KeyError, RuntimeError, AttributeError) as exc:
        return {**base, "state": "not_assessable", "reason": f"the read pairs could not be read ({type(exc).__name__})"}
    if len(span) < MIN_PAIRS:
        return {**base, "state": "not_assessable", "n_pairs": len(span), "reason": f"only {len(span)} read pairs span the repeat (at least {MIN_PAIRS} are needed)"}
    if len(ctl) < MIN_CONTROL:
        return {**base, "state": "not_assessable", "n_pairs": len(span), "reason": f"only {len(ctl)} control fragments (at least {MIN_CONTROL} are needed)"}
    mu, sd = statistics.fmean(ctl), max(statistics.pstdev(ctl), 1.0)
    ploidy = _ploidy(source, loc, sex)
    alleles = list(loc["shifts"])
    ploidy_used = ploidy or 2
    genos = [(a,) for a in alleles] if ploidy_used == 1 else list(itertools.combinations_with_replacement(alleles, 2))
    logl = {}
    for g in genos:
        tot = 0.0
        for x in span:
            comps = [math.exp(_normal_logpdf(x, mu + loc["shifts"][a], sd)) for a in g]
            tot += math.log(max(sum(comps) / len(comps), 1e-300))
        logl[g] = tot
    top = max(logl.values())
    w = {g: math.exp(v - top) for g, v in logl.items()}
    z = sum(w.values())
    post = {"/".join(g): w[g] / z for g in genos}
    best = max(post, key=post.get)
    out = {**base, "state": "estimated", "n_pairs": len(span), "span_mean": round(statistics.fmean(span), 1), "control_mean": round(mu, 1), "control_sd": round(sd, 1),
           "ploidy": ploidy_used, "ploidy_known": ploidy is not None, "posterior": post, "most_likely": best, "prior": "flat",
           "reason": ("3.5 and 4 repeats differ by 15 bases and 3 against 3.5 by 15: tens of pairs cannot always separate them" if name == "MAOA-uVNTR" else
                      "a fragment drawn from a heterozygote comes from either chromosome, so the lengths overlap; more pairs sharpen it")}
    out["informative"] = max(post.values()) >= 0.8
    if not out["informative"]:
        out["informativeness_note"] = (f"{len(span)} read pairs span the repeat at this depth and their lengths do not separate the genotypes well (no genotype reaches 80%): treat the probabilities as weak. More depth, or a laboratory repeat assay, would settle it")
    if not ploidy:
        out["ploidy_note"] = "the sex was not given, so two copies of the X are assumed; a male has one"
    if loc["classes"]:
        act = {"high": 0.0, "low": 0.0, "not_classified": 0.0}
        for g, p in post.items():
            parts = g.split("/")
            hi = sum(1 for a in parts if a in loc["classes"]["high"]) / len(parts)
            lo = sum(1 for a in parts if a in loc["classes"]["low"]) / len(parts)
            act["high"] += p * hi
            act["low"] += p * lo
            act["not_classified"] += p * (1 - hi - lo)
        out["activity"] = act
    return out


def attach_to_read_findings(read_findings_result, source, sex: str | None = None) -> bool:
    """Put both estimates on an available read-findings result as `repeat_pair_estimates`; True when it did. Nothing else on the result changes."""
    if not isinstance(read_findings_result, dict) or not read_findings_result.get("available"):
        return False
    read_findings_result["repeat_pair_estimates"] = {name: estimate(source, name, sex) for name in LOCI}
    return True
