# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Build data/repeat/repeat_rules.json: the repeat-size categories the program may apply, from the sourced evidence. 2026-11-07.

    python3 -m tools.builders.build_repeat_rules [--population scans.jsonl]            # prints what it would keep and drop, and why
    python3 -m tools.builders.build_repeat_rules --population scans.jsonl --write

TWO TIERS, each checked against healthy public genomes.
  1. A PRIMARY SOURCE READ DIRECTLY: one file per catalog locus in docs/evidence/repeats/ (each category read from GeneReviews or a guideline, with the quoted sentence,
     `verification_status` read_directly). Not for a locus on UNMAPPED, where the source counts a different unit from the catalog.
  2. STRCHIVE for a locus tier 1 cannot cover: the expert-curated database of repeat disease loci (Hiatt et al., Genome Med 2025; CC BY 4.0), the fields for these 31 loci vendored in
     docs/evidence/repeats/STRCHIVE-SUBSET.json at a recorded commit. Used only when its evidence grade is Definitive or Moderate (never Disputed) and the locus is not on
     STRCHIVE_EXCLUDED. STRchive records the reference copy number of the tract it counts; where that differs from the catalog's reference tract by d units the two may count
     differently, so the top ceil(d) units of the normal band become "indeterminate": a count that might be misplaced is never called normal. A difference larger than MAX_UNIT_GAP
     refuses the locus.
THE POPULATION CHECK (when scans are given): the median allele measured confidently in the healthy public genomes must lie in the normal band, and no such allele may lie in a pathogenic
or full-mutation band. Intermediate, reduced-penetrance and premutation alleles occur in healthy people and are counted, not held against the rule. A rule that disagrees with healthy
people's alleles is a unit mismatch until shown otherwise, and tier 2 also needs at least MIN_POPULATION_ALLELES confident alleles.
HTT and AR keep the rules written in core/repeat_calls.py. A locus neither tier covers gets NO category: the report shows its count and says no sourced rule exists.
"""
from __future__ import annotations

import argparse
import json
import math
import re
import statistics
from pathlib import Path

from core.paths import SCRIPT_DIR

EVIDENCE = SCRIPT_DIR / "docs" / "evidence" / "repeats"
STRCHIVE = EVIDENCE / "STRCHIVE-SUBSET.json"
OUT = SCRIPT_DIR / "data" / "repeat" / "repeat_rules.json"
UNMAPPED = {
    "PABPN1": "the chapter counts all GCN codons (normal is exactly 10) while the catalog counts the GCG run; the offset was derived from the reference, not verified against a control",
    "ATXN3": "the catalog's reference tract is below the chapter's smallest normal allele, so the cut points sit at an unresolved offset; the chapter also gives two different top values",
    "ATXN8OS": "the chapter's ranges apply to the combined CTA and CTG length; the scan reports one catalog segment at a time",
    "RFC1": "pathogenicity is decided by motif identity and by having two expanded alleles, which a unit count of the degenerate catalog motif cannot show",
}
#: Loci tier 2 may not cover either, with the reason.
STRCHIVE_EXCLUDED = {
    "RFC1": UNMAPPED["RFC1"],
    "ATXN8OS": "GeneReviews applies the ranges to the combined CTA and CTG length, while STRchive places the same numbers on the CTG tract alone; the two sources disagree on what is counted",
    "PABPN1": "GeneReviews counts all GCN codons with normal exactly 10, STRchive's reference tract holds 7 copies and the catalog's 6 GCG units: three counting conventions, none verified against a control",
}
STRCHIVE_NAME = {"NOTCH2NL": "NOTCH2NLC"}
STRCHIVE_GRADES = {"Definitive", "Moderate"}
MAX_UNIT_GAP = 6.0
MIN_POPULATION_ALLELES = 20
FULLY_PATHOGENIC = {"pathogenic", "full_mutation"}
TARGET_SEGMENT = {"HTT": 0, "FXN": 1}                 # the disease tract of a two-segment catalog locus



def _one_date_label(text: str) -> str:
    """The evidence files copied GeneReviews' own "Last Update:" or "Last Revision:" label into a field that already says "Last Update:"; print the label once."""
    return re.sub(r"Last Update: (Last (?:Update|Revision): )", r"\1", text)

def _band_of(bands, n: int) -> str:
    for lo, hi, cat in bands:
        if n >= lo and (hi is None or n <= hi):
            return cat
    return "indeterminate"


def population_check(gene: str, bands, scans: list[dict]) -> dict | None:
    """Sizes of confident calls in the supplied public genomes against the bands, or None when no genome gave a confident call at this locus."""
    sizes = []
    for r in scans:
        c = (r.get("loci") or {}).get(gene)
        if c and c["status"] == "direct_repeat_call":
            sizes.extend(c["alleles"])
    if not sizes:
        return None
    med = statistics.median(sizes)
    by_band: dict[str, int] = {}
    for n in sizes:
        by_band[_band_of(bands, n)] = by_band.get(_band_of(bands, n), 0) + 1
    in_path = sum(v for k, v in by_band.items() if k in FULLY_PATHOGENIC)
    return {"n_alleles": len(sizes), "min": min(sizes), "median": med, "max": max(sizes), "median_band": _band_of(bands, int(med)), "alleles_by_band": by_band,
            "agrees": _band_of(bands, int(med)) == "normal" and in_path == 0}


def catalog_units() -> dict[str, float]:
    """Reference units of each catalog locus's disease tract (region length over motif length), from the installed ExpansionHunter catalog; {} when it is not installed."""
    try:
        from core.external_callers import resolve_tool
        from core.repeat_eh import load_catalog
        cat = load_catalog(resolve_tool("expansion_hunter").root)
    except Exception:
        return {}
    out = {}
    for e in cat:
        regs = e["ReferenceRegion"]
        regs = [regs] if isinstance(regs, str) else regs
        motifs = re.findall(r"\(([A-Z]+)\)", e["LocusStructure"])
        i = TARGET_SEGMENT.get(e["LocusId"], 0)
        a, b = (int(x) for x in regs[i].split(":")[1].split("-"))
        gene = "C9orf72" if e["LocusId"] == "C9ORF72" else e["LocusId"]
        out[gene] = (b - a) / len(motifs[i])
    return out


def strchive_bands(s: dict, unit_gap: float) -> list[list]:
    """STRchive's ranges as contiguous bands, the normal band shortened by ceil(unit_gap) at its top and every gap filled with "indeterminate"."""
    shrink = math.ceil(unit_gap) if unit_gap >= 1 else 0
    pts = []
    if s.get("benign_min") is not None and s.get("benign_max") is not None:
        pts.append([int(s["benign_min"]), int(s["benign_max"]) - shrink, "normal"])
    if s.get("intermediate_min") is not None and s.get("intermediate_max") is not None:
        pts.append([int(s["intermediate_min"]), int(s["intermediate_max"]), "intermediate"])
    if s.get("pathogenic_min") is not None:
        pts.append([int(s["pathogenic_min"]), None, "pathogenic"])
    bands, cur = [], 0
    for lo, hi, cat in pts:
        lo = max(lo, cur)
        if hi is not None and hi < lo:
            continue
        if lo > cur:
            bands.append([cur, lo - 1, "indeterminate"])
        bands.append([lo, hi, cat])
        cur = (hi + 1) if hi is not None else None
        if cur is None:
            break
    if cur is not None:
        bands.append([cur, None, "indeterminate"])
    return bands


def _inheritance(text) -> str:
    t = " ".join(text) if isinstance(text, list) else str(text or "")
    return "XL" if ("X" in t.split()[0:1] or "X-linked" in t or t.startswith("X")) else "AR" if t.startswith("AR") else "AD" if t.startswith("AD") else t


def build(scans: list[dict] | None) -> dict:
    kept, dropped = {}, {}
    strc = {x["gene"]: x for x in json.loads(STRCHIVE.read_text())["loci"]} if STRCHIVE.is_file() else {}
    meta = json.loads(STRCHIVE.read_text())["_meta"] if STRCHIVE.is_file() else {}
    units = catalog_units()
    for f in sorted(EVIDENCE.glob("*.json")):
        if f.name == STRCHIVE.name:
            continue
        d = json.loads(f.read_text())
        gene = "C9orf72" if d["gene"].upper() == "C9ORF72" else d["gene"]
        s = strc.get(STRCHIVE_NAME.get(gene, gene))
        cross = ({"strchive_benign": [s.get("benign_min"), s.get("benign_max")], "strchive_pathogenic_min": s.get("pathogenic_min"), "strchive_evidence": s.get("evidence"),
                  "strchive_ref_copies": s.get("ref_copies"), "catalog_ref_units": units.get(gene)} if s else None)
        if gene in ("HTT", "AR"):
            dropped[gene] = "kept in core/repeat_calls.py (the rule written and re-read there)"
            continue
        why1 = None
        if d.get("verification_status") != "read_directly":
            why1 = f"primary source status {d.get('verification_status')}"
        elif gene in UNMAPPED:
            why1 = UNMAPPED[gene]
        if why1 is None:
            bands = [[lo, hi, cat] for lo, hi, cat in d["bands"]]
            chk = population_check(gene, bands, scans) if scans else None
            if chk is not None and not chk["agrees"]:
                why1 = f"measured public-genome alleles disagree with the sourced bands: {json.dumps(chk)}"
            else:
                quotes = d.get("threshold_quotes") or []
                kept[gene] = {
                    "tier": "primary", "diseases": d.get("disease_names") or [], "inheritance": _inheritance(d.get("inheritance")), "inheritance_text": d.get("inheritance"),
                    "catalog_motif": d.get("catalog_motif", ""), "bands": bands, "caveat": d.get("caveats", ""),
                    # the source's name and identifier only: GeneReviews text is licensed for noncommercial use, so its wording stays in the evidence file and never ships
                    "source": ("; ".join(dict.fromkeys(f"{_one_date_label(q.get('source', ''))} ({q.get('pmid_or_url', '')})" for q in quotes[:3]))
                               + f", read directly; the threshold sentences are quoted in docs/evidence/repeats/{f.name}") if quotes else "see docs/evidence/repeats/" + f.name,
                    "verification": "read_directly", "evidence_file": f"docs/evidence/repeats/{f.name}", "population_check": chk, "strchive_cross_check": cross}
                continue
        # tier 2: STRchive
        why2 = None
        if s is None:
            why2 = "not in STRchive"
        elif gene in STRCHIVE_EXCLUDED:
            why2 = STRCHIVE_EXCLUDED[gene]
        elif not set(s.get("evidence") or []) & STRCHIVE_GRADES:
            why2 = f"STRchive grades the disease association {', '.join(s.get('evidence') or ['ungraded'])}"
        elif gene not in units or s.get("ref_copies") is None:
            why2 = "the reference tract cannot be compared with the catalog's"
        else:
            gap = abs(units[gene] - float(s["ref_copies"]))
            if gap > MAX_UNIT_GAP:
                why2 = f"STRchive's reference tract holds {s['ref_copies']} copies against the catalog's {units[gene]:.1f}: the two count different spans"
            else:
                bands = strchive_bands(s, gap)
                chk = population_check(gene, bands, scans) if scans else None
                if chk is None or chk["n_alleles"] < MIN_POPULATION_ALLELES:
                    why2 = f"too few confident public-genome alleles to check STRchive's bands against ({0 if chk is None else chk['n_alleles']})"
                elif not chk["agrees"]:
                    why2 = f"measured public-genome alleles disagree with STRchive's bands: {json.dumps(chk)}"
                else:
                    refs = ", ".join((s.get("references") or [])[:4])
                    kept[gene] = {
                        "tier": "strchive", "diseases": [s.get("disease")] if s.get("disease") else [], "inheritance": _inheritance(s.get("inheritance")),
                        "inheritance_text": s.get("inheritance"), "catalog_motif": d.get("catalog_motif", ""), "bands": bands,
                        "caveat": (d.get("caveats") or "") + (f" STRchive's reference tract differs from the catalog's by {gap:.1f} units, so the top {math.ceil(gap)} of its normal range "
                                                              "is shown with no category." if gap >= 1 else ""),
                        "source": (f"STRchive ({meta.get('citation', '')}; {meta.get('license', '')}), {s.get('id')}, evidence {', '.join(s.get('evidence') or [])}: benign "
                                   f"{s.get('benign_min')}-{s.get('benign_max')}, intermediate {s.get('intermediate_min')}-{s.get('intermediate_max')}, pathogenic from "
                                   f"{s.get('pathogenic_min')}; its references include {refs}"),
                        "verification": f"strchive_{'_'.join(sorted(set(s.get('evidence') or []) & STRCHIVE_GRADES)).lower()}",
                        "evidence_file": "docs/evidence/repeats/STRCHIVE-SUBSET.json", "unit_gap": round(gap, 2), "population_check": chk,
                        "primary_source_status": why1}
                    continue
        dropped[gene] = f"{why1}; STRchive: {why2}"
    rule_text = __doc__.split("TWO TIERS, each checked against healthy public genomes.")[1].split("HTT and AR")[0].strip()
    return {"_meta": {"built_from": "docs/evidence/repeats/*.json and docs/evidence/repeats/STRCHIVE-SUBSET.json", "rule": rule_text}, "rules": kept, "not_applied": dropped}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--population", action="append", help="scans.jsonl written by tools/benchmark/validate_read_scans.py (repeatable)")
    ap.add_argument("--write", action="store_true")
    a = ap.parse_args(argv)
    scans = [json.loads(line) for p in (a.population or []) for line in Path(p).read_text().splitlines()] or None
    doc = build(scans)
    print(f"kept {len(doc['rules'])}: " + ", ".join(f"{g} ({r['tier']})" for g, r in doc["rules"].items()))
    for g, why in doc["not_applied"].items():
        print(f"  not applied {g}: {why[:220]}")
    if a.write:
        OUT.parent.mkdir(parents=True, exist_ok=True)
        OUT.write_text(json.dumps(doc, indent=1, ensure_ascii=False) + "\n")
        print(f"wrote {OUT}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
