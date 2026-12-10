# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Checks on a PGS Catalog score's identity and trust, kept apart from the scorer (risk/pgs_catalog.py) for size (RC7, 2026-12-02).

  - D-A-400: a card's label must be its score's Catalog trait (`label_trait_mismatch`).
  - D-A-406: a result's confidence follows the score's validated performance and size, not coverage alone (`validation_level`,
    `cap_by_validation`).
"""
from __future__ import annotations

import json
from pathlib import Path

SCRIPT_DIR = Path(__file__).parent.parent


#: Each card's label, against its score's own trait in the PGS Catalog (data/provenance/pgs_licenses.json): the words that make them the
#: same trait (RC7 D-A-400). A card whose label meets none of its trait's words is withheld at run time (`label_trait_mismatch`).
TRAIT_SYNONYMS: dict[str, tuple[str, ...]] = {
    "coronary artery disease": ("coronary artery disease",), "type 2 diabetes": ("type 2 diabetes",), "breast cancer": ("breast cancer",),
    "prostate cancer": ("prostate cancer",), "alzheimer": ("alzheimer",), "atrial fibrillation": ("atrial fibrillation",),
    "body mass index": ("bmi", "body mass index"), "depress": ("depress",), "systolic blood pressure": ("systolic", "hypertension"),
    "ischemic stroke": ("ischemic stroke",), "c-reactive protein": ("c-reactive protein",), "asthma": ("asthma",),
    "stroke": ("stroke",), "keratoconus": ("keratoconus",),
}


def merged_scores(stem: str) -> dict:
    """The `scores` of data/provenance/<stem>.json and of every <stem>_*.json beside it (one file per RC8 batch, so lanes never edit the same JSON), later files adding keys."""
    out: dict = {}
    base = SCRIPT_DIR / "data" / "provenance"
    for f in [base / f"{stem}.json", *sorted(base.glob(f"{stem}_*.json"))]:
        try:
            out.update(json.loads(f.read_text()).get("scores") or {})
        except (OSError, ValueError):
            continue
    return out


def _license_traits() -> dict[str, str]:
    return {k: str(v.get("trait") or "") for k, v in merged_scores("pgs_licenses").items()}


def label_trait_mismatch(pgs_id: str, label: str) -> str | None:
    """Why a card's label is not its score's Catalog trait, or None when they agree (or the license file does not name the score)."""
    trait = _license_traits().get(pgs_id, "").lower()
    if not trait:
        return None
    words = tuple(merged_scores("pgs_licenses").get(pgs_id, {}).get("label_words") or ())     # an RC8 batch's own words, kept in its provenance file
    if words:
        return None if any(w in label.lower() for w in words) else (
            f"{pgs_id} is a {_license_traits()[pgs_id].strip()} score in the PGS Catalog, not {label}: it is not scored under this label (data/provenance/pgs_licenses*.json)")
    for key, words in TRAIT_SYNONYMS.items():
        if key in trait:
            if any(w in label.lower() for w in words):
                return None
            break
    return (f"{pgs_id} is a {_license_traits()[pgs_id].strip()} score in the PGS Catalog, not {label}: it is not scored under this label "
            "(data/provenance/pgs_licenses.json)")


#: RC7 D-A-406 (2026-12-02): a score's confidence also needs validated performance and enough variants, not coverage alone ("HIGH
#: CONFIDENCE 3 of 3 panel variants typed"; a 15-variant 2013 asthma score in the Elevated/High headline). From the PGS Catalog's
#: European-ancestry evaluations (data/provenance/pgs_performance.json, tools/builders/build_pgs_performance.py).
VALIDATED_DISCRIMINATION = 0.60        # median AUROC / C-index
VALIDATED_EFFECT_PER_SD = 1.20         # median OR / HR per SD
MIN_EVALUATIONS = 2
HEADLINE_MIN_VARIANTS = 100
_RANK = {"none": 0, "low": 1, "moderate": 2, "high": 3}


def _performance() -> dict:
    return merged_scores("pgs_performance")


def validation_level(pgs_id: str, n_variants: int) -> dict:
    """How far a score's own validation lets its result be trusted: "high", "moderate" or "low", with the reason and whether it may lead
    the headline. Validated = a median European AUROC/C-index of at least 0.60, or OR/HR per SD of at least 1.20, over 2+ evaluations."""
    perf = _performance().get(pgs_id) or {}
    d, dn = perf.get("discrimination_median"), int(perf.get("discrimination_n") or 0)
    e, en = perf.get("effect_per_sd_median"), int(perf.get("effect_per_sd_n") or 0)
    validated = (d is not None and d >= VALIDATED_DISCRIMINATION and dn >= MIN_EVALUATIONS) or \
                (e is not None and e >= VALIDATED_EFFECT_PER_SD and en >= MIN_EVALUATIONS)
    some = d is not None or e is not None
    what = ", ".join(x for x in ((f"median AUROC/C-index {d:g} over {dn}" if d is not None else ""),
                                 (f"median OR/HR per SD {e:g} over {en}" if e is not None else "")) if x) or "no performance metric"
    if validated and n_variants >= HEADLINE_MIN_VARIANTS:
        level = "high"
    elif validated or some:
        level = "moderate"
    else:
        level = "low"
    return {"level": level, "validated": validated, "n_variants": n_variants, "headline_eligible": validated and n_variants >= HEADLINE_MIN_VARIANTS,
            "basis": (f"PGS Catalog, European evaluations: {what}; {n_variants:,} variants"
                      + ("" if n_variants >= HEADLINE_MIN_VARIANTS else f" (under {HEADLINE_MIN_VARIANTS}, so never a headline)"))}


def cap_by_validation(result: dict, pgs_id: str) -> None:
    """Lower a computed result's confidence to its score's validation level and record the basis (in place)."""
    if result.get("status") != "computed" or not pgs_id:
        return
    n = int((result.get("coverage") or {}).get("total") or 0)
    v = validation_level(pgs_id, n)
    result["validation"] = v
    if any("linkage disequilibrium" in f for f in result.get("range_flags") or []):
        v = {**v, "level": "low", "headline_eligible": False, "basis": v["basis"] + "; the z is not calibrated for linkage disequilibrium"}
        result["validation"] = v
    elif result.get("null_basis"):
        # VALIDATED ON A SEQUENCING CALLSET (E-541, 2026-12-03): leave-one-out on three of the 503 from their own 1000G calls (z within 0.06)
        # and NA12878's DRAGEN 30x gVCF (within 0.32 SD on all five scores, once scored at its own build). The score keeps its validation
        # level and may reach the headline under the headline policy; the basis says what it was checked against.
        # an RC8 batch's null file states what its own scores were checked against (`validation`); the base file's five, the sentence below
        v = {**v, **({"level": "low", "headline_eligible": False} if result["null_basis"].get("hold_low") else {}),
             "basis": v["basis"] + "; " + (result["null_basis"].get("validation") or (
            "z calibrated on 503 1000 Genomes EUR genomes, checked leave-one-out on three of them and on a 30x sequencing callset (NA12878, "
            "within 0.32 SD); European genomes only"))}
        result["validation"] = v
    cov_level = result.get("confidence") or "low"
    if _RANK.get(v["level"], 0) < _RANK.get(cov_level, 0):
        result["confidence"] = v["level"]
        result["confidence_note"] = (result.get("confidence_note") or "") + f" Capped at {v['level']} by validation: {v['basis']}."


#: |z| beyond this is outside what a score centered on its reference population gives (RC7 R-02); flagged, never withheld
PGS_PLAUSIBLE_Z = 6.0


#: a score this dense lies largely in linkage disequilibrium: its independence-based variance understates the spread (RC7, 2026-12-02)
PGS_LD_DENSE_VARIANTS = 100_000


def range_flags(z: float, dose_ratio: float, sources: str, n_used: int = 0, ratio_gate: float = 1.5) -> list[str]:
    """Why a calculated score sits outside the reference range, stated beside it (the author, 2026-12-02: "If it's calculated, it's not
    impossible."). Every z and percentile prints; these flags say what to weigh it against, with the frequencies' provenance."""
    out = []
    if abs(z) > PGS_PLAUSIBLE_Z:
        out.append(f"z {z:+.1f} is outside the ±{PGS_PLAUSIBLE_Z:g} range of the reference population the score's null is built on "
                   f"(frequencies: {sources or 'none stated'}); a value this far out more often means the frequencies do not match "
                   "this genome's ancestry than an extreme genetic load")
    if n_used >= PGS_LD_DENSE_VARIANTS:
        # Measured on NA12878 (DRAGEN gVCF, 1000 Genomes EUR frequencies, every dose ratio 0.99-1.04): the 1.7-6.9 million-variant
        # scores gave z -2.0 to -10.6. Their variance is summed as if the variants were independent; most are in linkage
        # disequilibrium, so the true spread is far wider and the z overstates the distance from average.
        out.append(f"this score's {n_used:,} variants lie largely in linkage disequilibrium, and its variance is summed as if they were "
                   "independent, so the z and percentile overstate the distance from average; an empirical reference distribution "
                   "(the score computed on reference genomes) would calibrate it")
    if dose_ratio and dose_ratio < 1.0 / ratio_gate:
        out.append(f"the carried dose is {dose_ratio:.2f}x what the frequencies predict, below the "
                   f"{1.0 / ratio_gate:.2f} a score centered on this genome's population gives "
                   f"(frequencies: {sources or 'none stated'})")
    return out


#: the five genome-wide scores' spread across the 503 EUR genomes of 1000 Genomes phase 3 (tools/builders/build_pgs_empirical_null.py)
EMPIRICAL_NULL = SCRIPT_DIR / "data" / "provenance" / "pgs_empirical_null_1kg_eur.json"


def _empirical_null() -> dict:
    """The base null file, with the `scores` of every <stem>_*.json beside it merged in (one file per RC8 batch, as `merged_scores` reads)."""
    try:
        doc = json.loads(EMPIRICAL_NULL.read_text())
    except (OSError, ValueError):
        doc = {}
    scores = dict(doc.get("scores") or {})
    for f in sorted(EMPIRICAL_NULL.parent.glob(EMPIRICAL_NULL.stem + "_*.json")):
        try:
            fd = json.loads(f.read_text())
        except (OSError, ValueError):
            continue
        scores.update({k: {**({"validation": fd["validation"]} if fd.get("validation") else {}), **e} for k, e in (fd.get("scores") or {}).items()})
    return {**doc, "scores": scores} if (doc or scores) else {}


def apply_empirical_null(result: dict, pgs_id: str, doc: dict | None = None) -> None:
    """Replace a genome-wide score's independence-based z with its place among the 503 EUR genomes of 1000 Genomes (in place).

    The null supplies the SPREAD; the centering is the scorer's own expected mean, over the same variants as the raw score (E-540,
    2026-12-03). Centering on the null's mean was wrong: the builder leaves out variants the scorer counts (multi-allelic records among
    them), so the two sets differ by a constant per score (0.24 to 0.41 here), which moved every genome by up to 3.4 SD. Checked on three
    of the 503 null genomes (NA12878, HG00096, NA20502), scored from their own 1000 Genomes genotypes: z = (raw - expected mean) / null
    SD lands within 0.1 of each one's true place in the null on all five scores. The percentile is the normal curve at z. The
    independence z is kept beside it; the linkage-disequilibrium flag, which this answers, is removed, and so is the out-of-range flag
    when the calibrated z is within range."""
    from risk.pgs_catalog import _norm_cdf, _tier_for
    doc = doc if doc is not None else _empirical_null()
    null = (doc.get("scores") or {}).get(pgs_id)
    if result.get("status") != "computed" or not null or not null.get("sd"):
        return
    raw = float(result.get("raw_score_exact", result.get("raw_score") or 0.0))
    z = (raw - float(result.get("expected_mean") or 0.0)) / float(null["sd"])
    pct = _norm_cdf(z) * 100.0
    tier, cls = _tier_for(pct)
    result.update(z_independence=result.get("z_score"), z_score=round(z, 3), percentile=round(pct, 1), tier=tier, tier_class=cls,
                  null_basis={"label": doc.get("label", "Calculated from published data (1000G EUR empirical distribution, n=503)"),
                              "ancestry_scope": doc.get("ancestry_scope", ""), "mean": null["mean"], "sd": null["sd"],
                              "n_genomes": null.get("n_genomes"), "variants_matched": null.get("variants_matched"),
                              **({"validation": null["validation"]} if null.get("validation") else {}),
                              **({"hold_low": True} if null.get("hold_low") else {})})
    flags = [f for f in (result.get("range_flags") or []) if "linkage disequilibrium" not in f
             and not (f.startswith("z ") and "outside the" in f and abs(z) <= PGS_PLAUSIBLE_Z)]
    if flags:
        result["range_flags"] = flags
    else:
        result.pop("range_flags", None)


def refuse_other_build(vcf_path: str | None, build: str | None, conditions: dict) -> dict | None:
    """The expanded-PGS result for a callset whose header names the other build, or None (E-541, 2026-12-03).

    A GRCh38 gVCF scored at GRCh37 positions reads whatever reference block sits at each wrong coordinate: on NA12878's DRAGEN file a
    third of the score sites changed dose, two scores moved by 3 SD, and every dose ratio stayed near 1, so no other gate noticed. Where the
    header's contig lengths name the other build, nothing is scored, and each panel says why."""
    if not (vcf_path and build):
        return None
    from core.genome_input import detect_build_from_vcf_header
    hdr, want = detect_build_from_vcf_header(str(vcf_path)), str(build).lower()
    if hdr not in ("grch37", "grch38") or hdr == want:
        return None
    names = {"grch37": "GRCh37", "grch38": "GRCh38"}
    why = (f"the callset's header names {names[hdr]} (its contig lengths) and it was to be scored at {names.get(want, want)} positions; "
           "scoring it there would read the wrong sites, so no score is computed")
    return {"available": True, "build_mismatch": {"header": hdr, "requested": want},
            "panels": {slug: {**info, "result": {"status": "insufficient_data", "confidence": "none", "reason": why},
                              "scoring_path": "none", "scoring_path_reason": why} for slug, info in conditions.items()},
            "headline_findings": [], "n_panels": len(conditions)}


def batch_absolute_risk(panel: dict, z: float, sex: str | None = None) -> dict | None:
    """An RC8 condition's absolute lifetime risk (or prevalence, as its baseline is) at `z`: the published baseline's odds scaled by the score's
    effect per SD. Reads the registry entry's own `lifetime_risk` (a fraction, or one per sex), `effect_per_sd`, `population_lifetime_risk` and
    `sd_source`; None when any is missing. Labeled Calculated from published data; in no total."""
    from math import exp, log
    base, per_sd = panel.get("lifetime_risk"), panel.get("effect_per_sd")
    if isinstance(base, dict):
        s = (sex or "").lower()[:1]
        base = base.get("male") if s == "m" else base.get("female") if s == "f" else None
    if base is None or per_sd is None or not 0.0 < float(base) < 1.0 or float(per_sd) <= 0.0:
        return None
    odds = float(base) / (1.0 - float(base)) * exp(log(float(per_sd)) * z)
    return {"lifetime_risk": round(odds / (1.0 + odds), 5), "population_lifetime_risk": float(base), "z": round(z, 2), "effect_per_sd": float(per_sd),
            "label": panel.get("effect_label") or "Calculated from published data",
            "basis": (f"{panel.get('population_lifetime_risk', '')}, scaled by an odds ratio of {float(per_sd):g} per SD ({panel.get('sd_source', '')}) at "
                      f"z = {z:+.2f}; assumes the effect transports from the evaluated European cohorts and holds at this z")}


def finish_panel(panel: dict, sex: str | None = None) -> None:
    """The last steps for one scored panel, in order: the empirical null, the validation cap, then (RC8) the condition's labeled absolute risk.
    The absolute risk uses the calibrated z, so a dense score still flagged for linkage disequilibrium (no null yet) gets none."""
    r = panel.get("result") or {}
    pid = panel.get("pgs_id", "")
    apply_empirical_null(r, pid)
    cap_by_validation(r, pid)
    if r.get("status") == "computed" and "effect_per_sd" in panel and not r.get("absolute_risk") \
            and not any("linkage disequilibrium" in f for f in r.get("range_flags") or []):
        ar = batch_absolute_risk(panel, float(r.get("z_score") or 0.0), sex)
        if ar:
            r["batch_absolute_risk"] = ar
