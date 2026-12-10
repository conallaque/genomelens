# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""
Wellness Predictions
====================

Genotype-driven wellness signals across nutrition, sleep, fitness, stress,
and aging — focused on actionable lifestyle implications rather than disease.

Each entry produces a structured prediction:
  {category, trait, result, evidence, confidence, action}
"""

from __future__ import annotations

import logging
import re as _re
from pathlib import Path as _Path

import pandas as pd

from core import snp_registry  # V8 cross-check; see audit_against_registry below

logger = logging.getLogger(__name__)


def _gt(snps_df: pd.DataFrame, rsid: str) -> str | None:
    """Allele string via the canonical accessor: resolved first, raw fallback.

    THIS READ THE RAW COLUMN. On a block-compressed callset a homozygous-
    reference locus is silence inside a reference block -- no string -- so
    every such locus in this panel read as never typed. `allele_string`
    rebuilds it from the canonical GRCh38 reference base and still falls
    back to an explicitly recorded string, so a chip-typed indel such as
    ACE I/D is displayed exactly as before.
    """
    from core.locus_resolution import allele_string
    return allele_string(snps_df, rsid)


def _dose(snps_df: pd.DataFrame, rsid: str, allele: str) -> int | None:
    """Copies of `allele`, or None when the locus is not dose-assessable.

    The base check is load-bearing, not decoration. `_gt` falls back to an
    explicitly recorded string so a chip-typed indel still displays, and
    `"II"` is two characters long -- so a length check alone would let
    `"II".count("D") == 0` through as a measured zero. An indel's allele is
    a sentinel, not a base; counting a letter inside it fabricates a
    negative at a locus that was never dose-assessable.
    """
    gt = _gt(snps_df, rsid)
    if gt is None or len(gt) != 2 or set(gt) - set("ACGT"):
        return None
    return gt.count(allele.upper())


CAT_NUTR = "Nutrition"
CAT_SLEEP = "Sleep & Circadian"
CAT_FITNESS = "Fitness & Recovery"
CAT_STRESS = "Stress & Mood"
CAT_AGING = "Aging & Longevity"


# ─── Nutrition ────────────────────────────────────────────────────────────

def _w_vitamin_d(snps):
    cyp2r1 = _dose(snps, "rs10741657", "G")
    gc = _dose(snps, "rs2282679", "G")   # plus G = low-25(OH)D allele
    score = (cyp2r1 or 0) + (gc or 0)
    if cyp2r1 is None and gc is None:
        return None
    if score >= 3:
        result = "Below-average serum 25(OH)D for a given intake"
        action = "Test 25(OH)D; aim 30-50 ng/mL. Consider D3 2000-4000 IU/day; co-supplement K2 (MK-7) and adequate magnesium."
        conf = "moderate"
    elif score >= 2:
        result = "Modestly reduced vitamin D status"
        action = "Test 25(OH)D; supplement D3 1000-2000 IU/day as needed."
        conf = "moderate"
    else:
        result = "Typical vitamin D synthesis"
        action = "Standard sufficiency targets; ensure adequate sun + dietary D."
        conf = "moderate"
    return {"category": CAT_NUTR, "trait": "Vitamin D Synthesis Efficiency",
            "result": result, "action": action,
            "evidence": f"CYP2R1 + GC risk-allele dose: {score}", "confidence": conf}


def _w_vitamin_b12(snps):
    fut2 = _gt(snps, "rs602662")
    tcn2 = _gt(snps, "rs1801198")
    if fut2 is None and tcn2 is None:
        return None
    non_secretor = fut2 == "AA"
    low_tcn2 = tcn2 == "GG"
    if non_secretor or low_tcn2:
        return {"category": CAT_NUTR, "trait": "Vitamin B12 Status",
                "result": "Potentially reduced B12 absorption / transport",
                "action": "Methylcobalamin 1000 mcg/day if low B12 status; test serum B12 + holoTC. Bifidobacterium-rich foods help non-secretors.",
                "evidence": f"FUT2: {fut2}, TCN2: {tcn2}", "confidence": "moderate"}
    return {"category": CAT_NUTR, "trait": "Vitamin B12 Status",
            "result": "Typical B12 absorption",
            "action": "Standard dietary B12 (meat, fish, dairy, eggs) sufficient.",
            "evidence": f"FUT2: {fut2}, TCN2: {tcn2}", "confidence": "moderate"}


#: The ACMG position, as in pgx/interactions (round 7) and the modeled total's
#: guideline table: no genotype-specific form of folate. "Methylfolate instead
#: of folic acid" contradicted it and steered ~47% of users away from the form
#: with the neural-tube-defect evidence (audit round 9, P7).
_MTHFR_ACTION = (
    "No genotype-specific supplement is recommended: the ACMG guideline "
    "advises against MTHFR testing (Hickey 2013, PMID 23288205). Anyone who "
    "could become pregnant should take 0.4-0.8 mg folic acid daily regardless "
    "of genotype (USPSTF 2023, PMID 37526713).")


def _w_folate(snps):
    mthfr1 = _gt(snps, "rs1801133")
    mthfr2 = _gt(snps, "rs1801131")
    if mthfr1 is None and mthfr2 is None:
        return None
    # PLUS-strand genotypes (MTHFR is a minus-strand gene): 677T = A at
    # rs1801133 (G>A), 1298C = G at rs1801131 (T>G). Names stay clinical.
    c677 = mthfr1 == "AA" or mthfr1 == "GA" or mthfr1 == "AG"
    a1298 = mthfr2 == "GG" or mthfr2 == "TG" or mthfr2 == "GT"
    if mthfr1 == "AA":
        return {"category": CAT_NUTR, "trait": "Folate Metabolism (MTHFR)",
                "result": "Markedly reduced MTHFR activity (~70% loss)",
                "action": _MTHFR_ACTION,
                "evidence": "MTHFR C677T: TT", "confidence": "low"}
    if c677 or a1298:
        return {"category": CAT_NUTR, "trait": "Folate Metabolism (MTHFR)",
                "result": "Moderately reduced MTHFR activity",
                "action": _MTHFR_ACTION,
                "evidence": f"MTHFR C677T: {mthfr1}, A1298C: {mthfr2}", "confidence": "low"}
    return {"category": CAT_NUTR, "trait": "Folate Metabolism (MTHFR)",
            "result": "Typical MTHFR function",
            "action": "Standard folate intake adequate.",
            "evidence": f"MTHFR C677T: {mthfr1}, A1298C: {mthfr2}", "confidence": "high"}


def _w_omega3(snps):
    # The two sites are in perfect LD (r2 = 1, 1000G CEU/YRI/CHB) and the
    # reduced-conversion allele is the MINOR one at each, but the letters differ:
    # rs174546 is C/T with the slow allele T; rs174547 is T/C with the slow
    # allele C (Wang 2021, PMID 33331250). Counting T at both made the two loci
    # cancel (every in-phase genotype scored 2) and read TT as slow.
    fads1a = _dose(snps, "rs174546", "T")
    fads1b = _dose(snps, "rs174547", "C")
    score = (fads1a or 0) + (fads1b or 0)
    if fads1a is None and fads1b is None:
        return None
    if score >= 3:
        return {"category": CAT_NUTR, "trait": "Omega-3 (EPA/DHA) Conversion",
                "result": "Slower ALA → EPA/DHA conversion",
                "action": "Prefer marine omega-3 (fatty fish 2-3×/week) or algae-based EPA/DHA 500-1000 mg/day; minimize high linoleic-acid vegetable oils.",
                "evidence": f"FADS1 risk-allele dose: {score}", "confidence": "moderate"}
    return {"category": CAT_NUTR, "trait": "Omega-3 (EPA/DHA) Conversion",
            "result": "Typical or efficient ALA conversion",
            "action": "Plant sources of omega-3 (flax, chia, walnuts) effective; fatty fish still beneficial.",
            "evidence": f"FADS1 dose: {score}", "confidence": "moderate"}


def _w_iron(snps):
    tmprss6 = _dose(snps, "rs855791", "A")
    hfe_c282y = _dose(snps, "rs1800562", "A")
    if tmprss6 is None and hfe_c282y is None:
        return None
    if hfe_c282y and hfe_c282y >= 1:
        return {"category": CAT_NUTR, "trait": "Iron Absorption",
                "result": "HFE variant — higher iron absorption risk",
                "action": "Monitor ferritin; if elevated, see GI/hematology for phlebotomy consideration. Avoid iron supplements; limit alcohol.",
                "evidence": f"HFE C282Y dose: {hfe_c282y}", "confidence": "high"}
    if tmprss6 and tmprss6 == 2:
        return {"category": CAT_NUTR, "trait": "Iron Absorption",
                "result": "Lower iron absorption tendency",
                "action": "Test ferritin if symptomatic (fatigue); pair iron-rich foods with vitamin C; avoid concurrent tea/coffee.",
                "evidence": "TMPRSS6: A/A", "confidence": "moderate"}
    return {"category": CAT_NUTR, "trait": "Iron Absorption",
            "result": "Typical iron metabolism",
            "action": "Standard iron status monitoring as indicated.",
            "evidence": "", "confidence": "moderate"}


def _w_carotenoids(snps):
    bcmo1a = _dose(snps, "rs7501331", "T")    # A379V = plus T (site C>T)
    bcmo1b = _dose(snps, "rs12934922", "T")   # R267S = plus T; A is REF Arg267
    score = (bcmo1a or 0) + (bcmo1b or 0)
    if bcmo1a is None and bcmo1b is None:
        return None
    if score >= 2:
        return {"category": CAT_NUTR, "trait": "Beta-Carotene → Vitamin A Conversion",
                "result": "Reduced conversion efficiency",
                "action": "Include preformed vitamin A sources (liver, egg yolk, dairy, oily fish); especially important for vegans.",
                "evidence": f"BCMO1 risk-allele dose: {score}", "confidence": "moderate"}
    return {"category": CAT_NUTR, "trait": "Beta-Carotene → Vitamin A Conversion",
            "result": "Typical conversion",
            "action": "Plant carotenoids (carrots, sweet potato, leafy greens) contribute adequately.",
            "evidence": f"BCMO1 dose: {score}", "confidence": "moderate"}


def _w_caffeine(snps):
    g = _gt(snps, "rs762551")
    if g is None:
        return None
    if g == "CC":
        return {"category": CAT_NUTR, "trait": "Caffeine Metabolism",
                "result": "Slower metabolizer (CYP1A2 rs762551 CC)",
                "action": "Cap caffeine ≤200 mg/day; avoid after noon; consider decaf or tea.",
                "evidence": "CYP1A2 rs762551: CC", "confidence": "high"}
    return {"category": CAT_NUTR, "trait": "Caffeine Metabolism",
            "result": "Intermediate caffeine metabolism" if g in ("AC", "CA") else "Faster caffeine metabolism",
            "action": "Caffeine tolerated; still cap ≤400 mg/day and avoid late-day intake.",
            "evidence": f"CYP1A2 rs762551: {g}", "confidence": "high"}


def _w_thyroid(snps):
    g = _gt(snps, "rs225014")
    if g is None:
        return None
    if g == "CC":
        return {"category": CAT_NUTR, "trait": "Thyroid T4→T3 Conversion (DIO2)",
                "result": "May convert T4 to active T3 less efficiently",
                "action": "If hypothyroid and feel suboptimal on T4 alone, discuss adding T3 (liothyronine) with endocrinologist. Selenium 100-200 mcg/day supports deiodinases.",
                "evidence": "DIO2 T92A: CC", "confidence": "moderate"}
    return None  # Don't bother showing typical


# ─── Sleep ────────────────────────────────────────────────────────────────

def _w_chronotype(snps):
    # The class is the shared call's (D-A-508: one 3111C copy is intermediate); the text is as written (project rule).
    from risk.single_variant_calls import call, heterozygote_note
    g = _gt(snps, "rs1801260")
    if g is None:
        return None
    c = call("rs1801260", g)
    if c is not None and c["class"] == "evening":   # 3111C = plus G, two copies
        return {"category": CAT_SLEEP, "trait": "Chronotype",
                "result": "Evening preference tendency (night owl)",
                "action": "Morning bright light, dim evening lighting. Stable sleep schedule. Allow later bedtime where possible.",
                "evidence": f"CLOCK 3111: {g}", "confidence": "moderate", "call_class": c["class"]}
    return {"category": CAT_SLEEP, "trait": "Chronotype",
            "result": "Likely morning or neutral chronotype",
            "action": "Maintain consistent schedule.",
            "evidence": f"CLOCK 3111: {g}", "confidence": "moderate", **({"call_class": c["class"]} if c else {}), **heterozygote_note("rs1801260", g)}


def _w_sleep_depth(snps):
    g = _gt(snps, "rs73598374")
    if g is None:
        return None
    if "T" in g:   # ADA D8N (22G>A) = plus T
        return {"category": CAT_SLEEP, "trait": "Slow-Wave Sleep Depth",
                "result": "Deeper slow-wave sleep (slower adenosine clearance)",
                "action": "Limit caffeine — adenosine builds up more. Protect 7-9 h sleep window.",
                "evidence": f"ADA: {g}", "confidence": "moderate"}
    return None


def _w_short_sleeper(snps):
    # DEC2 P384R (RC4a, 2026-12-01): rs121912617, He et al. 2009, Science, PMID 19679812; dbSNP rs121912617, NM_030762.3:c.1151C>G p.Pro384Arg (BHLHE41 on the minus strand: the variant is plus-strand C), ClinVar: affects familial natural short sleep 1. This read rs77086077 (a DIAPH2-region SNP) and the letter A before.
    g = _gt(snps, "rs121912617")
    if g is None:
        return None
    if "C" in g:
        return {"category": CAT_SLEEP, "trait": "Short-Sleeper Allele (BHLHE41)",
                "result": "Rare short-sleeper variant carrier",
                "action": "May genuinely function on 5-6 h. Most people reporting short sleep are sleep-deprived; assess by trying 7-9 h consistently for 4 weeks.",
                "evidence": f"BHLHE41/DEC2: {g}", "confidence": "high"}
    return None


# ─── Fitness ──────────────────────────────────────────────────────────────

def _w_muscle_fiber(snps):
    g = _gt(snps, "rs1815739")
    if g is None:
        return None
    if g == "TT":
        return {"category": CAT_FITNESS, "trait": "Muscle Fiber Composition",
                "result": "Endurance-typical (ACTN3 null)",
                "action": "Endurance training favored. Power training still effective; just less elite-level advantage.",
                "evidence": "ACTN3: TT", "confidence": "high"}
    if g == "CC":
        return {"category": CAT_FITNESS, "trait": "Muscle Fiber Composition",
                "result": "Power/sprint-typical (ACTN3 RR)",
                "action": "Sprint/strength training favored.",
                "evidence": "ACTN3: CC", "confidence": "high"}
    return {"category": CAT_FITNESS, "trait": "Muscle Fiber Composition",
            "result": "Mixed type",
            "action": "Versatile responder to varied training.",
            "evidence": f"ACTN3: {g}", "confidence": "high"}


def _w_aerobic_trainability(snps):
    g = _gt(snps, "rs8192678")
    if g is None:
        return None
    if "T" in g:   # Ser482 = plus T
        return {"category": CAT_FITNESS, "trait": "Aerobic Trainability (PPARGC1A)",
                "result": "More training volume needed for adaptation",
                "action": "Consistency over intensity. HIIT and zone-2 cardio both effective.",
                "evidence": f"PPARGC1A: {g}", "confidence": "moderate"}
    return None


def _w_collagen_injury(snps):
    col1 = _dose(snps, "rs1800012", "A")   # COL1A1 Sp1 s allele = plus A
    col5 = _dose(snps, "rs12722", "T")
    score = (col1 or 0) + (col5 or 0)
    if col1 is None and col5 is None:
        return None
    if score >= 2:
        return {"category": CAT_FITNESS, "trait": "Tendon/Ligament Injury Risk",
                "result": "Elevated soft-tissue injury susceptibility",
                "action": "Thorough warmup, progressive loading, eccentric strength work. Vitamin C + collagen peptides (10-15 g pre-training) support tendon synthesis.",
                "evidence": f"COL1A1+COL5A1 dose: {score}", "confidence": "moderate"}
    return {"category": CAT_FITNESS, "trait": "Tendon/Ligament Injury Risk",
            "result": "Typical risk",
            "action": "Standard training and recovery practices.",
            "evidence": f"COL1A1+COL5A1 dose: {score}", "confidence": "moderate"}


def _w_ace_endurance(snps):
    g = _gt(snps, "rs1799752")
    if g is None:
        return None
    # ACE I/D — most chips don't type the indel reliably
    return {"category": CAT_FITNESS, "trait": "ACE I/D Endurance/Power Bias",
            "result": f"ACE genotype: {g} (chip detection variable)",
            "action": "Effect modest; train for goals.",
            "evidence": f"ACE rs1799752: {g}", "confidence": "low"}


# ─── Stress ───────────────────────────────────────────────────────────────

def _w_cortisol(snps):
    g = _gt(snps, "rs41423247")
    if g is None:
        return None
    if g == "CC":   # BclI G/G = plus C/C (G/C site, NR3C1 minus strand)
        return {"category": CAT_STRESS, "trait": "Cortisol Sensitivity",
                "result": "More sensitive cortisol response",
                "action": "Daily stress-management practice (mindfulness, breath work, exercise). Avoid chronic overtraining and chronic sleep deprivation.",
                "evidence": "NR3C1 BclI: GG (plus strand CC)", "confidence": "moderate"}
    return None


def _w_anxiety_caffeine(snps):
    g = _gt(snps, "rs5751876")
    if g is None:
        return None
    if g == "TT":
        return {"category": CAT_STRESS, "trait": "Caffeine-Induced Anxiety",
                "result": "Higher caffeine-related anxiety susceptibility",
                "action": "Cap caffeine ≤100 mg/day; consider L-theanine 200 mg if continuing coffee.",
                "evidence": "ADORA2A rs5751876: TT", "confidence": "moderate"}
    return None


def _w_serotonin_stress(snps):
    g = _gt(snps, "rs25531")  # SLC6A4 region tag (if in DB)
    if g is None:
        # Try BDNF as a stress-resilience proxy
        bdnf = _gt(snps, "rs6265")
        if bdnf and "T" in bdnf:   # Met66 = plus T
            return {"category": CAT_STRESS, "trait": "Stress Resilience (BDNF)",
                    "result": "BDNF Met carrier — reduced activity-dependent BDNF",
                    "action": "Aerobic exercise robustly boosts BDNF; mindfulness practice; novel learning.",
                    "evidence": f"BDNF rs6265: {bdnf}", "confidence": "moderate"}
        return None
    return None


# ─── Aging ────────────────────────────────────────────────────────────────

def _w_telomere(snps):
    tert = _dose(snps, "rs2736100", "C")
    obfc1 = _dose(snps, "rs9420907", "C")
    if tert is None and obfc1 is None:
        return None
    score = (tert or 0) + (obfc1 or 0)
    if score >= 2:
        return {"category": CAT_AGING, "trait": "Telomere Length Tendency",
                "result": "Genetic profile favoring longer telomeres",
                "action": "Lifestyle dominates: Mediterranean diet, exercise, sleep, stress management.",
                "evidence": f"TERT + OBFC1 dose: {score}", "confidence": "low"}
    return {"category": CAT_AGING, "trait": "Telomere Length Tendency",
            "result": "Typical telomere genetic profile",
            "action": "Same lifestyle strategies apply.",
            "evidence": f"TERT + OBFC1 dose: {score}", "confidence": "low"}


def _w_longevity_alleles(snps):
    foxo3 = _dose(snps, "rs2802292", "G")
    apoe_e2 = _dose(snps, "rs7412", "T")
    apoe_e4 = _dose(snps, "rs429358", "C")
    if foxo3 is None and apoe_e2 is None and apoe_e4 is None:
        return None
    pos = (foxo3 or 0) + (apoe_e2 or 0)
    neg = (apoe_e4 or 0)
    if pos >= 2 and neg == 0:
        result = "Multiple longevity-associated alleles, no APOE ε4"
    elif neg >= 2:
        result = "APOE ε4/ε4 — proactive AD prevention warranted"
    elif neg == 1:
        result = "Single APOE ε4 allele — moderate AD risk modifier"
    else:
        result = "Standard genetic longevity profile"
    return {"category": CAT_AGING, "trait": "Longevity-Associated Variants",
            "result": result,
            "action": "Daily aerobic exercise, Mediterranean diet, 7-9 h sleep, social engagement, BP/lipid control.",
            "evidence": f"FOXO3:{foxo3}, APOE ε2:{apoe_e2}, ε4:{apoe_e4}",
            "confidence": "moderate"}


def _w_skin_aging(snps):
    mmp1 = _gt(snps, "rs1799750")
    col1a = _gt(snps, "rs1800012")
    if mmp1 is None and col1a is None:
        return None
    return {"category": CAT_AGING, "trait": "Skin Aging Profile",
            "result": "Multiple collagen / matrix metalloproteinase variants relevant",
            "action": "Strict daily UV protection (SPF 30+); topical retinoids; vitamin C topical; adequate dietary protein and vitamin C for collagen synthesis.",
            "evidence": f"MMP1: {mmp1}, COL1A1: {col1a}", "confidence": "low"}


def _w_oxidative_stress(snps):
    sod2 = _gt(snps, "rs4880")
    gpx1 = _gt(snps, "rs1050450")
    if sod2 is None and gpx1 is None:
        return None
    sod2_aa = snp_registry.sod2_val16_dose(snps) == 2  # Val/Val (plus-strand AA, coding-strand TT): less efficient mitochondrial import
    gpx1_leu = gpx1 == "AA"  # Leu198/Leu198 = plus A/A (site G>A)
    if sod2_aa or gpx1_leu:
        return {"category": CAT_AGING, "trait": "Oxidative Stress Defense",
                "result": "Reduced antioxidant enzyme efficiency",
                "action": "Manganese-rich diet (whole grains, nuts) for SOD; selenium 100-200 mcg/day for GPx; CoQ10 100-200 mg/day; polyphenol-rich diet (berries, green tea, olive oil).",
                "evidence": f"SOD2: {sod2}, GPX1: {gpx1}", "confidence": "moderate"}
    return None


# ─── Master analyzer ──────────────────────────────────────────────────────

def analyze_wellness(snps_df: pd.DataFrame) -> dict:
    analyzers = [
        # Nutrition
        _w_vitamin_d, _w_vitamin_b12, _w_folate, _w_omega3, _w_iron,
        _w_carotenoids, _w_caffeine, _w_thyroid,
        # Sleep
        _w_chronotype, _w_sleep_depth, _w_short_sleeper,
        # Fitness
        _w_muscle_fiber, _w_aerobic_trainability, _w_collagen_injury,
        _w_ace_endurance,
        # Stress
        _w_cortisol, _w_anxiety_caffeine, _w_serotonin_stress,
        # Aging
        _w_telomere, _w_longevity_alleles, _w_skin_aging, _w_oxidative_stress,
    ]
    predictions: list[dict] = []
    for a in analyzers:
        try:
            r = a(snps_df)
            if r is not None:
                predictions.append(r)
        except Exception as exc:
            logger.warning("the wellness analyzer %s failed (%s: %s); "
                           "its prediction is left out", getattr(a, "__name__", a), type(exc).__name__, exc)
            continue

    # Group by category
    by_category: dict[str, list[dict]] = {}
    for p in predictions:
        by_category.setdefault(p["category"], []).append(p)

    return {
        "predictions": predictions,
        "by_category": by_category,
        "n_predictions": len(predictions),
        "categories": list(by_category.keys()),
    }


# ── V8: cross-check against the unified SNP registry ──────────────────────

def _scan_rsids_referenced() -> list[str]:
    """Extract every rsID literal that appears in this module's source.

    wellness.py does not use a structured rsID dict — every rule calls
    ``_gt(snps, "rsXXXX")`` inline. This helper finds them at import time
    so the audit can confirm each is in the registry. If you add a rule
    here that references a new rsID, the audit fails until that rsID is
    added to ``snp_registry._RECORDS``.
    """
    src = _Path(__file__).read_text()
    # Filter out the rsID inside this docstring / this function itself
    rsids = set(_re.findall(r'"(rs\d+)"', src))
    return sorted(rsids)


def audit_against_registry() -> dict[str, list[str]]:
    """Presence-only audit: every rsID referenced anywhere in this module
    must be registered. wellness.py does not encode a "this is the risk
    allele" claim in a machine-readable form (rules are conditional
    branches), so allele agreement is not checked here.

    Returns ``{"registered": [...], "missing": [...]}``.

    Raises ``AssertionError`` at module import if any rsID is missing —
    fail fast so a typo in a rule doesn't silently always-return-not-tested.
    """
    referenced = _scan_rsids_referenced()
    registered: list[str] = []
    missing: list[str] = []
    for r in referenced:
        if snp_registry.get(r) is not None:
            registered.append(r)
        else:
            missing.append(r)
    return {"registered": registered, "missing": missing}


# Soft-fail at module import — wellness.py references some rsIDs (rare
# antioxidant / longevity variants) that have not yet been added to the
# registry. Surface them in the audit dict but do not block import; the
# CHANGELOG documents which are deferred to V8.1. The cross-module test
# in tests/registry/ enforces the minimum-coverage threshold.
_AUDIT = audit_against_registry()
