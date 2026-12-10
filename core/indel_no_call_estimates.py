# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The read evidence that exists for the five curated indel rows that stay no-calls, shown as a labeled Estimated reading (the coordinator's follow-up of 2026-12-03, "estimate, don't refuse").

Layer: core. `core/tier1_reads.py` counts a curated indel from the reads only where a read can place it (a canonical coordinate, a base the reads cannot mistake). Five stay no-calls on purpose and this module adds what the reads CAN say about them, never changing the call:

  * GJB2 35delG (a run of six C), NOD2 1007fs (a run of three C), MMP1 1G/2G (a run of two C): ONE-BASE changes in runs. The evidence is the fraction of reads carrying the event (`ReadSource.indel_support`, the event's own length and bases);
    the genotype probabilities are binomial with an ASSUMED 10% slippage floor and ceiling (a read of a run is mis-sized and mis-placed more often than a read of unique sequence), flat prior. The assumed 10% is the weakest link and is stated.
  * ACE I/D (a 287-base Alu insertion, PMID 11985486) and CCR5 delta32 (a 32-base deletion): measured from the insert sizes of read pairs that span them (`core.repeat_insert_size`), because short reads soft-clip an Alu insertion
    and under-call a 32-base deletion (public HG00097: 0.18 of reads showed delta32). A 287-base shift would stand out, but ACE is NOT estimated: a chromosome carrying the insertion yields few spanning pairs (its mates fall inside an Alu), so every public genome read D/D at 100%; the row says so and gives the evidence, not a probability. A 32-base shift needs many pairs.

Every estimate carries the label Estimated, the numbers behind it, a likely genotype with its probability and the reason it is uncertain. The row's `call_state` stays "no_call" and `risk_copies` stays None.
"""
from __future__ import annotations

import math
from typing import Any

from core.provenance_labels import ESTIMATED
from core.repeat_insert_size import estimate_locus

SLIPPAGE = 0.10
MIN_DEPTH = 10
#: rsID -> how it is read. GRCh38 coordinates are left-aligned and REF-verified (core.variant_norm), the same as data/curated_indel_coordinates.tsv.
ESTIMATED_ROWS: dict[str, dict[str, Any]] = {
    "rs80338939": {"label": "GJB2 35delG", "method": "read_fraction", "chrom": "13", "pos": 20_189_546, "ref": "AC", "alt": "A", "run": "six C"},
    "rs2066847": {"label": "NOD2 1007fs", "method": "read_fraction", "chrom": "16", "pos": 50_729_867, "ref": "G", "alt": "GC", "run": "three C"},
    "rs1799750": {"label": "MMP1 1G/2G", "method": "read_fraction", "chrom": "11", "pos": 102_799_764, "ref": "TC", "alt": "T", "run": "two C"},
    "rs1799752": {"label": "ACE I/D", "method": "ace_breakpoints", "gene": "ACE", "chrom": "17", "left": 63_488_515, "right": 63_488_560, "shifts": {"D": 0.0, "I": 287.0}, "ploidy": 2, "classes": {}, "relaxed": True, "biased_against": "I",
                  "source": "the 287-base Alu insertion: PMID 11985486 (Niu et al., Drugs 2002); the reference carries the deletion allele (no insertion)", "size": "287-base Alu insertion"},
    "rs333": {"label": "CCR5 delta32", "method": "insert_size", "gene": "CCR5", "chrom": "3", "left": 46_373_447, "right": 46_373_490, "shifts": {"wild type": 0.0, "delta32": -32.0}, "ploidy": 2, "classes": {},
              "source": "the 32-base deletion named in the curated row; the reference carries the wild type", "size": "32-base deletion"},
}
CAVEAT = "Estimated from the reads; the call stays a no-call and no public truth for this site has validated the estimate."


def _binom_logpmf(k: int, n: int, p: float) -> float:
    p = min(max(p, 1e-9), 1 - 1e-9)
    return k * math.log(p) + (n - k) * math.log(1 - p)


def _fraction_estimate(source, spec: dict) -> dict:
    from core.read_build import source_refusal
    wrong_build = source_refusal(source, ("grch37", "grch38"), f"the {spec['label']} site is known for GRCh37 and GRCh38 only (ledger E-794)")
    if wrong_build:                      # a count at a position of another build is a count at another locus
        return {"label": ESTIMATED, "method": "read_fraction", "caveat": CAVEAT, "state": "not_assessable", "reason": wrong_build}
    if getattr(source, "build", "grch38") == "grch37":
        from core import grch37_positions as G37
        lifted = G37.indel_estimate(spec["label"])
        if not lifted or (lifted["ref"], lifted["alt"]) != (spec["ref"], spec["alt"]):
            return {"label": ESTIMATED, "method": "read_fraction", "caveat": CAVEAT, "state": "not_assessable", "reason": f"the {spec['label']} site has no GRCh37 position in the table"}
        spec = {**spec, "chrom": lifted["chrom"], "pos": int(lifted["pos"])}
    delta = len(spec["alt"]) - len(spec["ref"])
    kw: dict[str, Any] = {"expect_delta": delta}
    if delta > 0:
        kw["expect_insert"] = spec["alt"][len(spec["ref"]):]
    else:
        kw["del_start0"] = spec["pos"] - 1 + len(spec["alt"])
    ev = source.indel_support(spec["chrom"], spec["pos"], len(spec["ref"]), **kw)
    k, n = int(ev["indel_reads"]), int(ev["depth"])
    base = {"label": ESTIMATED, "method": "read_fraction", "caveat": CAVEAT}
    if n < MIN_DEPTH:
        return {**base, "state": "not_assessable", "depth": n, "reason": f"only {n} usable reads at the site (at least {MIN_DEPTH} are needed)"}
    probs = {"ref/ref": SLIPPAGE, "ref/alt": 0.5, "alt/alt": 1.0 - SLIPPAGE}
    ll = {g: _binom_logpmf(k, n, p) for g, p in probs.items()}
    top = max(ll.values())
    w = {g: math.exp(v - top) for g, v in ll.items()}
    z = sum(w.values())
    post = {g: v / z for g, v in w.items()}
    return {**base, "state": "estimated", "reads_with_event": k, "depth": n, "fraction": round(k / n, 3), "posterior": post, "most_likely": max(post, key=post.get), "prior": "flat",
            "uncertain_because": (f"a one-base change in a run of {spec['run']}: slippage and alignment placement make the fraction of reads unreliable here, so the likelihood assumes a {SLIPPAGE:.0%} error floor and ceiling"),
            "event": f"{spec['ref']} to {spec['alt']} at chr{spec['chrom']}:{spec['pos']}"}


def _insert_estimate(source, spec: dict) -> dict:
    r = estimate_locus(source, spec["label"], {**spec, "gene": spec["gene"]})
    r["method"] = "insert_size"
    if r.get("state") == "estimated" and spec.get("biased_against"):
        # MEASURED ON FIVE PUBLIC GENOMES: every one read D/D at 100% (read pairs spanning the site 23 to 62). A read of the 287-base insertion lies inside an Alu that the aligner places at many sites or not at all, so a chromosome
        # that carries the insertion yields few spanning pairs and the deletion chromosomes outnumber them in the sample whatever the genotype. A probability that cannot go below 100% for D/D would be a false statement.
        return {"label": ESTIMATED, "method": "insert_size", "state": "not_assessable", "n_pairs": r["n_pairs"], "span_mean": r["span_mean"], "control_mean": r["control_mean"], "caveat": CAVEAT,
                "reason": (f"{r['n_pairs']} read pairs span the site (mean fragment {r['span_mean']} against {r['control_mean']} elsewhere), but a chromosome that carries the {spec['size']} yields few spanning pairs "
                           "(its mates fall inside an Alu the aligner cannot place), so the deletion allele is over-called whatever the genotype and no probability is given; a laboratory ACE I/D assay settles it")}
    if r.get("state") == "estimated":
        r["uncertain_because"] = (f"measured from the insert sizes of {r['n_pairs']} read pairs spanning the {spec['size']}, because short reads cannot count it directly; "
                                  + ("a 287-base shift is large against a fragment-length spread of about 50 bases" if spec["shifts"].get("I") == 287.0 else "a 32-base shift is less than the spread of fragment lengths, so tens of pairs cannot always separate it"))
    return r


def _ace_estimate(source) -> dict:
    """ACE I/D from the reads at the Alu's breakpoints (`core.ace_alu`, the project's request of 2026-12-03), shaped like the other estimates; replaces the insert-size reading, which over-called D/D."""
    from core.ace_alu import estimate as _ace
    r = _ace(source)
    r["method"] = "breakpoint_reads"
    if r.get("state") == "estimated":
        r["uncertain_because"] = r.get("uncertain_because") or ("measured from the reads at the two flank junctions of the 287-base Alu (clipped reads) and from reads that span the empty site; the rates per x of depth were fitted on public genomes, "
                                                                "and no laboratory ACE I/D assay confirms this person")
    return r


def attach_estimates_to_no_calls(rows: Any, source) -> int:
    """Add `read_estimate` to each no-call row of the five; returns how many rows were annotated. A row with a genotype, or any other row, is untouched, and no call is changed."""
    n = 0
    for row in rows:
        spec = ESTIMATED_ROWS.get(str(row.get("rsid")))
        if spec is None or row.get("call_state") != "no_call":
            continue
        try:
            est = (_fraction_estimate(source, spec) if spec["method"] == "read_fraction" else _ace_estimate(source) if spec["method"] == "ace_breakpoints" else _insert_estimate(source, spec))
            row["read_estimate"] = {**est, "row": spec["label"]}
        except (OSError, ValueError, KeyError, RuntimeError, AttributeError) as exc:
            row["read_estimate"] = {"label": ESTIMATED, "state": "not_assessable", "row": spec["label"], "reason": f"the reads could not be read ({type(exc).__name__})", "caveat": CAVEAT}
        n += 1
    return n


def estimate_text(e: dict) -> str:
    """The estimate in one plain sentence, as the page prints it."""
    if e.get("state") != "estimated":
        return f"Estimated from the reads: not assessed ({e.get('reason', '')}). A no call."
    top = sorted(e["posterior"].items(), key=lambda kv: -kv[1])[:3]
    probs = ", ".join(f"{g} {p:.0%}" for g, p in top)
    if e["method"] == "read_fraction":
        ev = f"{e['reads_with_event']} of {e['depth']} usable reads carry {e['event']} (fraction {e['fraction']:.2f})"
    elif e["method"] == "breakpoint_reads":
        ev = (f"{e['spanning_reads']} reads span the empty site and {e['left_junction_clips'] + e['right_junction_clips']} reads are clipped at the Alu's two junctions, at {e['coverage']:g}x depth")
        all3 = ", ".join(f"{g} {p:.0%}" for g, p in sorted(e["posterior"].items(), key=lambda kv: -kv[1]))
        why = f" Uncertain because {e['uncertain_because']}." if e.get("uncertain_because") else ""
        return (f"{e.get('label_detail', 'Estimated from the reads')}: {ev}; posterior {all3}.{why} Not counted below 95%: a laboratory ACE I/D assay settles it. {e.get('frequencies_text', '')}. A no call.")
    else:
        ev = f"{e['n_pairs']} read pairs span the site (mean fragment {e['span_mean']} against {e['control_mean']} elsewhere)"
    return f"Estimated from the reads: {ev}; likely genotype {e['most_likely']} ({max(e['posterior'].values()):.0%}); {probs}. Uncertain because {e['uncertain_because']}. A no call."
