# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""What the mitochondrial scan means: curated pathogenic variants with their heteroplasmy, the aminoglycoside (MT-RNR1) pharmacogenomic result, the haplogroup and the caveats. 2026-11-07.

INPUT. A `core.mito_reads.MitoScan` (mutserve's variants with their levels, HaploGrep's haplogroup, Haplocheck's contamination call). OUTPUT. A plain dict for the report and the economics.

WHAT IS CALLED A FINDING. A detected variant that is on the curated list in data/mito/pathogenic_variants.json: ClinVar germline classification Pathogenic or Likely pathogenic, with the review status and the
evidence tier stored beside it (ClinVar is public domain; MITOMAP is not a data source). The list holds SNVs only; large mitochondrial deletions are not looked for and are said so.
Every level is a BLOOD level. It is printed as measured and nothing here turns it into a statement about muscle, brain or any other tissue (McCormick 2020, Hum Mutat, quoted in the data file).

MT-RNR1. m.1555A>G, m.1494C>T and m.1095T>C raise the risk of permanent hearing loss from aminoglycoside antibiotics (CPIC guideline, Strong; data/mito/aminoglycoside.json). The guideline defines no
heteroplasmy level that makes an aminoglycoside safe, so any detected level triggers the avoid advice; the level is shown and never softens it. A scan that found none of them says "none detected" and
repeats the guideline's own caution that this is not proof of normal risk.
"""
from __future__ import annotations

import json
from functools import lru_cache

from core.paths import SCRIPT_DIR

DATA = SCRIPT_DIR / "data" / "mito"
CAVEATS = (
    "Every level is measured in blood. Blood does not bound the level in muscle, brain or other tissue, and levels change with age.",
    "Only single-base changes on the curated list are looked for. Large mitochondrial deletions, and any variant not on the list, are not assessed.",
    "The share of mutant mtDNA in blood can be too low to detect even when muscle or urine carries more, so finding no variant here does not rule one out (GeneReviews, Primary Mitochondrial Disorders Overview).",
    "A variant seen at a few percent of reads near the detection floor can be a sequencing artifact or a nuclear copy of mtDNA; a clinical laboratory confirms before anyone acts on it.",
    "This is not a diagnosis. A variant on the list is a reason to ask a genetics clinician, not a result to act on alone.",
)

#: WHAT THE SCAN CAN FIND AT THE DEPTH OF A RUN (D24b, 2026-11-25, ledger E-040). The report used to print "detection floor 1%" at any depth and, below 100x,
#: "a variant at a few percent cannot be told from noise". Measured on six public samples (D24, `docs/evidence/MT-READ-DEPTH.md`): the 1% floor holds only
#: far above 1,000x, and at 100x to 200x the scan misses real variants (a 10% to 50% variant was found again 75% of the time; two at 15% and 16% were missed
#: in every scan). The table below is that evidence in the form the report reads, tied to the evidence file by `tests/unit/test_mito_depth_wording.py`
#: (`reliability_from_evidence` rebuilds it, and the test compares). `found_again` is the percent of the variants the full-depth scan called, by their level
#: there, that a scan at this depth called again; `reliable_above` is the lowest level from which every higher band was found again in at least
#: `RELIABLE_RATE` of the cases; `level_error_p95` is the 95th percentile of the error in a level that was called again.
#:
#: WHY 85%. The cells hold 6 to 69 variants, so any cut is a convention. 0.85 sits above the 75% the 10% to 50% band reaches at 100x and 200x (which
#: must not count as reliable) and below the 88% the 500x cells reach (which should).
RELIABLE_RATE = 0.85
LEVEL_BANDS = ("0.01-0.02", "0.02-0.05", "0.05-0.10", "0.10-0.50", "0.50-0.95")


def reliability_from_evidence(evidence: dict) -> tuple[dict, ...]:
    """The depth table, deepest first, rebuilt from the evidence file's rows."""
    out = []
    for row in sorted(evidence["rows"], key=lambda r: -r["target_depth"]):
        rates = {b: row["heteroplasmic_recall_by_full_depth_level"][b]["rate"] for b in LEVEL_BANDS}
        floor = None
        for band in reversed(LEVEL_BANDS):                 # from the top band down, while the rate holds
            if rates[band] < RELIABLE_RATE:
                break
            floor = float(band.split("-")[0])
        out.append({"depth": row["target_depth"], "reliable_above": floor, "level_error_p95": row["level_error_p95"],
                    "found_again": {b: round(100 * rates[b]) for b in LEVEL_BANDS}})
    return tuple(out)


DEPTH_RELIABILITY: tuple[dict, ...] = (
    {"depth": 5000, "reliable_above": 0.01, "level_error_p95": 0.007,
     "found_again": {"0.01-0.02": 100, "0.02-0.05": 100, "0.05-0.10": 100, "0.10-0.50": 100, "0.50-0.95": 100}},
    {"depth": 2000, "reliable_above": 0.01, "level_error_p95": 0.013,
     "found_again": {"0.01-0.02": 87, "0.02-0.05": 100, "0.05-0.10": 100, "0.10-0.50": 100, "0.50-0.95": 100}},
    {"depth": 1000, "reliable_above": 0.02, "level_error_p95": 0.017,
     "found_again": {"0.01-0.02": 78, "0.02-0.05": 100, "0.05-0.10": 100, "0.10-0.50": 100, "0.50-0.95": 100}},
    {"depth": 500, "reliable_above": 0.02, "level_error_p95": 0.021,
     "found_again": {"0.01-0.02": 48, "0.02-0.05": 100, "0.05-0.10": 88, "0.10-0.50": 88, "0.50-0.95": 100}},
    {"depth": 200, "reliable_above": 0.5, "level_error_p95": 0.048,
     "found_again": {"0.01-0.02": 7, "0.02-0.05": 60, "0.05-0.10": 71, "0.10-0.50": 75, "0.50-0.95": 100}},
    {"depth": 100, "reliable_above": 0.5, "level_error_p95": 0.074,
     "found_again": {"0.01-0.02": 1, "0.02-0.05": 17, "0.05-0.10": 54, "0.10-0.50": 75, "0.50-0.95": 94}},
    {"depth": 50, "reliable_above": 0.5, "level_error_p95": 0.14,
     "found_again": {"0.01-0.02": 1, "0.02-0.05": 3, "0.05-0.10": 25, "0.10-0.50": 54, "0.50-0.95": 100}},
    {"depth": 20, "reliable_above": 0.5, "level_error_p95": 0.16,
     "found_again": {"0.01-0.02": 0, "0.02-0.05": 0, "0.05-0.10": 0, "0.10-0.50": 8, "0.50-0.95": 100}},
    {"depth": 10, "reliable_above": 0.5, "level_error_p95": 0.204,
     "found_again": {"0.01-0.02": 0, "0.02-0.05": 0, "0.05-0.10": 0, "0.10-0.50": 4, "0.50-0.95": 94}},
)


def depth_reading(mean_depth) -> dict | None:
    """The table row for a run: the deepest tested depth at or below its mean depth, or the shallowest when it is below all of them. None when no depth was measured."""
    if mean_depth is None:
        return None
    for row in DEPTH_RELIABILITY:
        if mean_depth >= row["depth"]:
            return row
    return DEPTH_RELIABILITY[-1]


def depth_note(mean_depth) -> str | None:
    """One plain statement of what the scan could and could not find at this depth, or None where it found every variant at 2% and above (1,000x and deeper)."""
    row = depth_reading(mean_depth)
    if row is None or (row["reliable_above"] is not None and row["reliable_above"] <= 0.02):
        return None
    found = row["found_again"]
    points = max(1, round(100 * row["level_error_p95"]))
    text = (f"At about {mean_depth:.0f}x, a variant at 10% to 50% of reads was found again in {found['0.10-0.50']}% of reduced-depth test scans and one at 2% to 5% in "
            f"{found['0.02-0.05']}%, so a real variant can be missed here, and a level printed here can be off by {points} percentage point{'s' if points != 1 else ''} or more. ")
    text += (f"Only variants above about {row['reliable_above']:.0%} of reads were reliably found again at this depth."
             if row["reliable_above"] is not None else "No level was reliably found again at this depth.")
    if mean_depth < DEPTH_RELIABILITY[-1]["depth"]:
        text += " This is below the lowest depth tested."
    return text


@lru_cache(maxsize=1)
def _variants() -> dict:
    doc = json.loads((DATA / "pathogenic_variants.json").read_text())
    return {(int(v["pos_rCRS"]), v["ref"], v["alt"]): v for v in doc["variants"]}


@lru_cache(maxsize=1)
def _aminoglycoside() -> dict:
    return json.loads((DATA / "aminoglycoside.json").read_text())


def _txt(block) -> str | None:
    """The program's own wording of a heteroplasmy or penetrance field, with its source. Never a source's quoted text: the quote stays in the evidence files."""
    if isinstance(block, dict):
        t = block.get("text")
        if not (t and block.get("source")):
            return t
        src = block["source"].split("(")[0].strip().rstrip(",")
        return f"{t} ({src if src.startswith('GeneReviews') else src.split(',')[0]})"
    return None


def interpret(scan) -> dict:
    """The report-ready reading of a MitoScan. `available` is False when the scan did not run, with its reason; nothing else is asserted then."""
    if scan is None or not scan.usable:
        return {"available": False, "reason": getattr(scan, "reason", "") or "the mitochondrial scan did not run", "findings": [], "aminoglycoside": None}
    cat, amg = _variants(), _aminoglycoside()
    risk = {(v["pos"], v["ref"], v["alt"]): v for v in amg["increased_risk_variants"]}
    findings, amg_hits = [], []
    contaminated = (scan.contamination or "").upper() == "YES"
    reading = depth_reading(scan.mean_depth)
    floor = reading["reliable_above"] if reading else None
    for v in scan.variants:
        key = (v.pos, v.ref, v.alt)
        rec = cat.get(key)
        if key in risk:
            amg_hits.append({"variant": v.name, "level": v.level, "depth": v.depth, "homoplasmic": v.homoplasmic})
        if rec is None:
            continue
        cv = rec.get("clinvar") or {}
        findings.append({
            "variant": v.name, "gene": rec["gene"], "disease": rec["disease"], "inheritance": rec.get("inheritance"),
            "level": v.level, "depth": v.depth, "homoplasmic": v.homoplasmic,
            "classification": cv.get("germline_classification_as_read"), "review_status": cv.get("review_status"),
            "evidence_tier": (rec.get("evidence") or {}).get("tier"), "clinvar_variation_id": cv.get("variation_id"),
            "heteroplasmy_text": _txt(rec.get("heteroplasmy_disease_level")) or _txt(rec.get("heteroplasmy_note")),
            "penetrance_text": _txt(rec.get("penetrance")),
            "pmids": [p["pmid"] for p in (rec.get("pmids") or [])[:3]],
            "near_floor": v.level < max(0.05, floor or 0.0), "contamination_warning": contaminated,
        })
    findings.sort(key=lambda f: -f["level"])
    hets = [v for v in scan.variants if not v.homoplasmic]
    aminoglycoside = {
        "carrier": bool(amg_hits), "variants": amg_hits, "none_detected_note": None if amg_hits else amg["negative_caveat"],
        "recommendation": amg["recommendation"], "heteroplasmy_rule": amg["heteroplasmy_rule"], "maternal_note": amg["maternal_note"],
        "guideline": amg["guideline"], "drugs": amg["drugs"]}
    return {
        "available": True, "haplogroup": scan.haplogroup, "haplogroup_quality": scan.haplogroup_quality,
        "contamination": scan.contamination, "contamination_level": scan.contamination_level,
        "mean_depth": scan.mean_depth, "low_depth": scan.low_depth, "detection_floor": floor, "depth_note": depth_note(scan.mean_depth),
        "n_variants": len(scan.variants), "n_heteroplasmic": len(hets), "findings": findings, "aminoglycoside": aminoglycoside,
        "caveats": list(CAVEATS), "provenance": dict(scan.provenance),
    }
