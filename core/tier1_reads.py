# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""What the reads show at a curated locus the callset left without a genotype (G3 L16, 2026-12-03).

Layer: core. `core/tier1.py` turns a curated locus that resolved to no usable call (no genotype, a reference block below the depth floor, outside the confident region) into a row of its own: "no genotype at this
position". On a run with an alignment attached the reads can speak to exactly those positions. This module asks them, by the same four states the carrier panel uses (`core.reads.assess_site`), and writes the
answer onto the row as `read_state` and `read_basis`. It does NOT invent a genotype: the row stays a no-call with `risk_copies` None, and the page prints the reads' statement beside it. Turning a read statement
into a counted genotype is a calling policy of its own and is not made here.
"""
from __future__ import annotations

import csv
import logging
from functools import lru_cache
from pathlib import Path
from types import SimpleNamespace
from typing import Any

from core.reads import assess_site

logger = logging.getLogger(__name__)
_TABLE = Path(__file__).resolve().parents[1] / "data" / "rsid_grch38_coordinates.tsv"
_WORDS = {"screened_negative": "no alternate allele in the reads", "alternate_observed": "alternate allele seen in the reads",
          "not_assessable": "not assessable from the reads", "not_covered": "no usable reads"}


@lru_cache(maxsize=1)
def _positions() -> dict[str, tuple[str, int, str, tuple[str, ...]]]:
    out: dict[str, tuple[str, int, str, tuple[str, ...]]] = {}
    try:
        with open(_TABLE, newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                ref = (r.get("ref") or "").upper()
                if r.get("validation_status") == "validated" and (r.get("pos_grch38") or "").isdigit() and len(ref) == 1:
                    out[r["rsid"]] = (str(r["chrom"]), int(r["pos_grch38"]), ref, tuple(a.upper() for a in (r.get("alt") or "").split(",") if len(a) == 1))
    except (OSError, csv.Error, KeyError):
        return {}
    return out


LABEL = "from the reads (callset no-call)"


def _positions_for(build: str) -> dict[str, tuple[str, int, str, tuple[str, ...]]]:
    """`_positions()` for an alignment of `build`: the GRCh38 table, or the same loci at their GRCh37 positions (core/grch37_positions.py; a locus that does not map is absent)."""
    base = _positions()
    if build != "grch37":
        return base
    from core import grch37_positions as G37
    out = {}
    for rsid, (chrom, _pos, ref, alts) in base.items():
        lifted = G37.snv(rsid)
        if lifted and lifted[0] == chrom:
            out[rsid] = (chrom, lifted[1], ref, alts)
    return out


def _indel_sites_for(build: str) -> dict[str, tuple[str, int, str, str]]:
    """`_indel_sites()` for an alignment of `build`."""
    base = _indel_sites()
    if build != "grch37":
        return base
    from core import grch37_positions as G37
    return {rsid: v for rsid in base if (v := G37.indel(rsid))}


def _site(row: dict, build: str = "grch38"):
    hit = _positions_for(build).get(str(row.get("rsid")))
    if not hit:
        return None
    chrom, pos, ref, alts = hit
    risk = str(row.get("risk_allele") or "").upper()
    alt = risk if risk in alts and risk != ref else next((a for a in alts if a != ref), "")
    return (chrom, pos, ref, alt) if alt else None


_INDEL_TABLE = Path(__file__).resolve().parents[1] / "data" / "curated_indel_coordinates.tsv"


@lru_cache(maxsize=1)
def _indel_sites() -> dict[str, tuple[str, int, str, str]]:
    """rsID -> (chrom, position, REF, ALT) for the insertions and deletions with a canonical, left-aligned coordinate: the carrier panel's (data/carrier_coordinates.tsv) and the curated ones
    (data/curated_indel_coordinates.tsv, E-298), each REF-verified against the assembly. A run-embedded one-base change and an Alu insertion are deliberately absent from both."""
    out: dict[str, tuple[str, int, str, str]] = {}
    try:
        from core.genome_input import _carrier_position_map
        recs: dict[tuple[str, int], Any] = _carrier_position_map()
        out.update({str(r.rsid): (str(c), int(p), str(r.ref).upper(), str(r.alt).upper()) for (c, p), r in recs.items() if len(str(r.ref)) != len(str(r.alt))})
    except (ImportError, OSError, ValueError, KeyError, TypeError, csv.Error) as exc:   # without the table no panel indel is read, and that is said
        logger.warning("the canonical indel coordinates could not be read (%s: %s); no carrier-panel indel is read from the reads", type(exc).__name__, exc)
    try:
        with open(_INDEL_TABLE, newline="") as fh:
            for r in csv.DictReader((ln for ln in fh if not ln.startswith("#")), delimiter="\t"):
                out.setdefault(r["rsid"], (str(r["chrom"]), int(r["pos"]), r["ref"].upper(), r["alt"].upper()))
    except (OSError, ValueError, KeyError, csv.Error) as exc:
        logger.warning("the curated indel coordinates could not be read (%s: %s); none of them is read from the reads", type(exc).__name__, exc)
    return out


def _indel_genotype(row: dict, source, assess, min_depth: int) -> dict | None:
    """The counted genotype of an insertion or deletion row from the reads, or None (`core.indel_reads.indel_copies_from_reads`, the rule every indel reader shares)."""
    from core.indel_reads import indel_copies_from_reads
    site = _indel_sites_for(getattr(source, "build", "grch38")).get(str(row.get("rsid")))
    if site is None:
        return None
    chrom, pos, ref, alt = site
    got, _why = indel_copies_from_reads(source, chrom, pos, ref, alt, assess=assess, min_depth=min_depth)
    if got is None:
        return None
    copies, total, n_alt, delta = got["copies"], got["depth"], got["alt_reads"], len(alt) - len(ref)
    risk_is_insertion = str(row.get("risk_allele") or "").upper() in ("INS", "I")
    risk_copies = copies if (delta > 0) == risk_is_insertion else 2 - copies
    gt = "/".join([ref] * (2 - copies) + [alt] * copies)
    return {"genotype": gt, "alt_copies": copies, "risk_copies": risk_copies, "ref": ref, "alt": alt, "label": LABEL, "depth": total, "counts": {"reference": total - n_alt, "carrying the event": n_alt},
            "statement": f"{LABEL}: {n_alt} of {total} usable reads carry the {abs(delta)}-base {'insertion' if delta > 0 else 'deletion'} ({ref} to {alt}); counted as {gt}"}


def _ace_genotype(row: dict, source) -> dict | None:
    """The ACE I/D genotype from the breakpoint reads when its posterior is at least `core.ace_alu.COUNT_AT`, as the I/D letters the curated row counts; None below it (the row stays a no-call and shows the posteriors)."""
    from core import ace_alu
    e = ace_alu.estimate(source)
    if e.get("state") != "estimated":
        return None
    best = e["most_likely"]
    if e["posterior"][best] < ace_alu.COUNT_AT:
        return None
    letters = {"D/D": "DD", "I/D": "ID", "I/I": "II"}[best]
    risk = str(row.get("risk_allele") or "D").upper()[:1]
    n_clips = e["left_junction_clips"] + e["right_junction_clips"]
    post = ", ".join(f"{g} {p:.0%}" for g, p in sorted(e["posterior"].items(), key=lambda kv: -kv[1]))
    return {"genotype": letters, "alt_copies": letters.count("I"), "risk_copies": letters.count(risk), "ref": "D", "alt": "I", "label": ace_alu.LABEL_DETAIL, "depth": e["coverage"],
            "counts": {"spanning reads": e["spanning_reads"], "junction clips": n_clips},
            "statement": (f"{ace_alu.LABEL_DETAIL}: posterior {post}; {e['spanning_reads']} reads span the empty site and {n_clips} reads are clipped at the Alu's two junctions, at {e['coverage']:g}x depth; counted as {letters}. "
                          f"{ace_alu.CALLED_FREQUENCIES_TEXT}.")}


def read_genotypes(rows: Any, source, *, assess=assess_site, min_depth: int = 10) -> dict[str, dict]:
    """The genotype the reads give at each no-call curated locus that clears the house read rules (the coordinator's ruling of 2026-12-03), keyed by rsID.

    The rules are the ones `core.abo_reads` already uses: usable depth of at least `min_depth` behind `assess_site`'s mapping-quality gate; the alternate fraction in bands with a gap
    (<= 0.10 none, 0.25 to 0.75 one copy, >= 0.85 two, anything else no call); and at least `MIN_ALT_READS` alternate reads before any copy is called. A site below them is simply absent from
    the result and stays a no-call. The genotype is in plus-strand letters (reference and alternate), the form every other genotype in the frame is in."""
    from core.abo_reads import copies_from_fraction
    from core.read_build import source_refusal
    from core.reads import MIN_ALT_READS
    out: dict[str, dict] = {}
    build = getattr(source, "build", "grch38")
    wrong_build = source_refusal(source, ("grch37", "grch38"), "the curated loci have no table for that build (ledger E-790)")
    if wrong_build:                       # reads at GRCh38 coordinates of another build are other loci: nothing is counted, and every no-call stays one
        logger.info("no-call reads not used: %s", wrong_build)
        return out
    for row in rows:
        if row.get("call_state") != "no_call":
            continue
        if str(row.get("rsid")) == "rs1799752":                    # ACE I/D: its own caller (core/ace_alu.py, the project's request), counted at 95% or more
            g = _ace_genotype(row, source)
            if g is not None:
                out["rs1799752"] = g
            continue
        if str(row.get("risk_allele") or "").upper() in ("INS", "DEL", "I", "D"):
            g = _indel_genotype(row, source, assess, min_depth)
            if g is not None:
                out[str(row["rsid"])] = g
            continue
        site = _site(row, build)
        if site is None:
            continue
        chrom, pos, ref, alt = site
        try:
            d = assess(source, chrom, pos, SimpleNamespace(ref=ref, alt=alt, vclass=""), is_indel=False, min_depth=min_depth)
            if d["state"] not in ("screened_negative", "alternate_observed"):
                continue
            counts = {b: int(n) for b, n in source.allele_counts(chrom, pos).counts.items()}
        except (OSError, ValueError, KeyError, TypeError, AttributeError, RuntimeError) as exc:   # a check that cannot run calls nothing
            logger.info("reads at %s:%s could not be counted for %s (%s)", chrom, pos, row.get("rsid"), type(exc).__name__)
            continue
        total = sum(counts.values())
        if total < min_depth:
            continue
        n_alt = counts.get(alt, 0)
        copies = copies_from_fraction(n_alt / total)
        if copies is None or (copies > 0 and n_alt < MIN_ALT_READS):
            continue
        out[str(row["rsid"])] = {"genotype": ref * (2 - copies) + alt * copies, "alt_copies": copies, "ref": ref, "alt": alt, "label": LABEL, "depth": total, "counts": counts,
                                 "statement": (f"{LABEL}: {n_alt} of {total} usable reads carry {alt} ({ref} {counts.get(ref, 0)}, {alt} {n_alt}); counted as {ref * (2 - copies) + alt * copies}")}
    return out


def attach_reads_to_no_calls(rows: Any, source, *, assess=assess_site, min_depth: int = 10) -> int:
    """Add `read_state` and `read_basis` to every no-call row whose position is known; returns how many rows were annotated. Rows with a genotype are not touched."""
    from core.read_build import source_refusal
    n = 0
    build = getattr(source, "build", "grch38")
    wrong_build = source_refusal(source, ("grch37", "grch38"), "the curated loci have no table for that build (ledger E-790)")
    for row in rows:
        if row.get("call_state") != "no_call":
            continue
        hit = _positions_for(build).get(str(row.get("rsid")))
        if not hit:
            continue
        chrom, pos, ref, alts = hit
        risk = str(row.get("risk_allele") or "").upper()
        alt = risk if risk in alts and risk != ref else next((a for a in alts if a != ref), "")
        if not alt:
            continue
        try:
            d = ({"state": "not_assessable", "reason": wrong_build} if wrong_build
                 else assess(source, chrom, pos, SimpleNamespace(ref=ref, alt=alt, vclass=""), is_indel=False, min_depth=min_depth))
        except Exception as exc:                                    # a screen that cannot run says so; it is never a negative
            d = {"state": "not_assessable", "reason": f"the read check could not run ({type(exc).__name__})"}
        depth = d.get("effective_depth")
        row["read_state"] = d["state"]
        row["read_basis"] = (f"Reads: {_WORDS.get(d['state'], d['state'])}" + (f": {d['reason']}" if d.get("reason") else "")
                             + (f" ({depth:g}x usable depth)" if depth is not None else ""))
        n += 1
    return n
