# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""
Genetic Longevity / Biological Age Proxy
========================================

Computes a "genetic longevity score" from a curated set of longevity-,
telomere-, and skin-aging-associated common variants. Compared against an
assumed European reference distribution, expressed as a percentile and a
rough biological-age offset (years vs population average).

This is NOT a clinical biological-age measurement (DNAm clocks like
Horvath, GrimAge, PhenoAge are the gold standards there). It is a
*genetic propensity* score — your underlying tendency before lifestyle.
Lifestyle (exercise, Mediterranean diet, sleep, social engagement, BP/
lipid control, no smoking) has 5-10× the impact of these variants and
can fully override an unfavorable score.
"""

from __future__ import annotations

from core.text_format import ordinal
from math import erf, sqrt

import pandas as pd


def _norm_cdf(z: float) -> float:
    return 0.5 * (1.0 + erf(z / sqrt(2.0)))


def _dose(snps_df, rsid, allele):
    """Copies of `allele`, counting reference-block hom-ref loci too.

    This counted letters in a genotype string and returned None when there
    was none. A block-compressed WGS VCF emits explicit rows mostly for the
    NON-REFERENCE subset, and `core/genome_input.py` deliberately stores a
    block-resolved hom-ref with `genotype=None` (writing the reference base
    twice made panels read hom-ref as homozygous-affected). So every
    reference-matching longevity locus returned None, `n_used` fell to zero,
    and the whole feature answered "Insufficient longevity-panel coverage"
    — which is how predicted genetic age disappeared from a 30x WGS report
    while working on an array.

    Orientation is resolved against the GRCh38 reference base rather than
    assumed; see `core.locus_resolution.effect_allele_dose`.
    """
    from core.locus_resolution import effect_allele_dose
    return effect_allele_dose(snps_df, rsid, allele)


# ─── Longevity score panel ────────────────────────────────────────────────────
LONGEVITY_VARIANTS = [
    # (rsid, effect_allele, beta_sd_units, af, gene, direction)
    ("rs2802292", "G", 0.10, 0.43, "FOXO3", "longevity favorable"),
    ("rs7412",    "T", 0.05, 0.08, "APOE ε2", "longevity favorable"),
    ("rs429358",  "C", -0.10, 0.14, "APOE ε4", "longevity unfavorable"),
    ("rs5882",    "G", 0.04, 0.32, "CETP I405V", "longevity favorable"),
    ("rs1800795", "C", -0.03, 0.43, "IL6 -174G/C", "inflammaging modifier"),
    ("rs2736100", "C", 0.04, 0.51, "TERT", "telomere length"),
    ("rs9420907", "C", 0.03, 0.13, "OBFC1", "telomere length"),
    # THE 9p21 LOCUS HAS ONE WEIGHT (ledger E-101; the coordinator's ruling of 25 November 2026 on the project's delegation, the same defect class as E-061). rs10757278 and rs1333049 (and rs2383206)
    # are one locus in strong linkage disequilibrium, so a row for each added the locus's weight twice. The lead SNP's row stays and its weight, -0.04 per risk allele, is the one the locus gets.
    ("rs1333049", "C", -0.04, 0.49, "9p21", "CV risk modifier"),
]

# ─── Skin aging panel ────────────────────────────────────────────────────────
SKIN_AGING_VARIANTS = [
    ("rs1799750", "INS", 0.06, 0.50, "MMP1 promoter"),
    ("rs1800012", "A", 0.04, 0.20, "COL1A1 Sp1"),   # Sp1 s = plus A
    ("rs1042522", "G", 0.03, 0.29, "TP53 P72R"),
]

# ─── Telomere panel (genetic telomere length proxy) ──────────────────────────
#
# NOT AN INDEPENDENT PANEL. Both variants below are also in
# LONGEVITY_VARIANTS, where they carry different weights (0.04/0.03 there,
# 0.10/0.06 here) because they enter as longevity contributors there and as
# telomere-length proxies here. That is defensible as a re-weighting; what is
# not defensible is presenting the two scores side by side as though they
# were separate evidence. They are the same two SNPs read twice.
#
# `analyze_genetic_age` therefore reports the overlap explicitly, and the
# renderer must present telomere as a COMPONENT of the longevity composite
# rather than a sibling of it. A reader shown "84th percentile longevity"
# above "84th percentile telomere" will read two findings that agree; there
# is one finding.
TELOMERE_VARIANTS = [
    ("rs2736100", "C", 0.10, 0.51, "TERT"),
    ("rs9420907", "C", 0.06, 0.13, "OBFC1"),
]


def _score_panel(snps_df, panel):
    raw = exp_mean = exp_var = 0.0
    n_used = 0
    used = []
    for rsid, ea, beta, af, *rest in panel:
        d = _dose(snps_df, rsid, ea)
        if d is None:
            continue
        raw += beta * d
        exp_mean += beta * 2.0 * af
        exp_var += (beta ** 2) * 2.0 * af * (1.0 - af)
        n_used += 1
        used.append({"rsid": rsid, "dose": d, "beta": beta,
                     "gene": rest[0] if rest else ""})
    if n_used == 0 or exp_var <= 0:
        return None
    z = (raw - exp_mean) / sqrt(exp_var)
    pct = _norm_cdf(z) * 100
    return {"z": round(z, 3), "percentile": round(pct, 1),
            "n_used": n_used, "n_total": len(panel),
            "used": used}


def analyze_genetic_age(snps_df: pd.DataFrame) -> dict:
    longevity = _score_panel(snps_df, LONGEVITY_VARIANTS)
    skin = _score_panel(snps_df, SKIN_AGING_VARIANTS)
    telomere = _score_panel(snps_df, TELOMERE_VARIANTS)

    if not longevity:
        return {"available": False,
                "reason": "Insufficient longevity-panel coverage."}

    # Translate the longevity Z into a rough "years vs average" offset.
    # Calibration: each Z of 1.0 ≈ 2-3 years of difference at population level
    # (this is a rough mapping derived from Timmers 2019 parental lifespan MR;
    # an honest first-order proxy, not a clinical clock).
    years_offset = round(longevity["z"] * 2.5, 1)
    direction = "longer-lived" if years_offset > 0 else "shorter-lived"
    if abs(years_offset) < 0.5:
        narrative = (
            "Your genetic longevity profile is approximately average for European "
            f"reference (percentile {longevity['percentile']:.0f})."
        )
    else:
        narrative = (
            f"Your genetic longevity profile is in the {ordinal(longevity['percentile'])} "
            f"percentile — suggesting a roughly {abs(years_offset):.1f}-year "
            f"{direction} genetic tendency vs the European population mean. "
            "Lifestyle factors typically dominate this — exercise, Mediterranean "
            "diet, sleep, BP/lipid control, social engagement add far more years "
            "than the genetic spread."
        )

    # Declared, not left for a reader to notice. The telomere panel is a
    # strict subset of the longevity panel, so its score is not independent
    # corroboration of the composite.
    _lon_ids = {v[0] for v in LONGEVITY_VARIANTS}
    _tel_ids = {v[0] for v in TELOMERE_VARIANTS}
    _shared = sorted(_lon_ids & _tel_ids)

    return {
        "available": True,
        "longevity": longevity,
        "telomere_is_subset_of_longevity": _tel_ids <= _lon_ids,
        "telomere_longevity_shared_variants": _shared,
        "component_note": (
            "The telomere score re-reads "
            f"{len(_shared)} of the {len(_lon_ids)} longevity variants "
            f"({', '.join(_shared)}) at different weights. It is a component "
            "of the longevity composite, not independent corroboration of "
            "it; the two scores agreeing is not two findings agreeing."),
        "longevity_years_offset": years_offset,
        # D-A-512: the years figure is an assumption, labeled as one with the study it leans on, and scoped to the reference it is built on
        "longevity_years_label": "Estimated",
        "longevity_years_basis": (
            "Assumed 2.5 years per standard deviation of this panel's score, a rough mapping from the parental-lifespan "
            "study it leans on (Timmers 2019, eLife, PMID 30642433); that study prints no such figure for this panel."),
        "longevity_years_scope": (
            "The score and its mean use European reference allele frequencies; it is not calibrated for other ancestries."),
        "longevity_direction": direction,
        "narrative": narrative,
        "skin_aging": skin,
        "telomere": telomere,
        # THREE DIFFERENT THINGS, PREVIOUSLY CALLED TWO.
        #
        # The old wording listed "PhenoAge" among the DNAm clocks and said
        # those "require methylation data not present here". Both halves
        # mislead. Levine PHENOTYPIC AGE is a CLINICAL model built from nine
        # blood biomarkers plus chronological age, and GenomeLens computes
        # it whenever those labs are supplied -- no methylation involved.
        # DNAm PhenoAge is a SEPARATE methylation-based clock that happens
        # to share Levine's name because it was trained to predict the
        # clinical score. Calling them one thing told a reader with a
        # complete blood panel that their PhenoAge was unobtainable.
        "disclaimer": (
            "This is a GENETIC LONGEVITY PROPENSITY score — a tendency read "
            "from genotype. It is not a measured biological age, and it is "
            "not either of the two things it is easily confused with. "
            "LEVINE PHENOTYPIC AGE is a clinical model computed from nine "
            "blood biomarkers plus chronological age; GenomeLens does "
            "compute it, from supplied labs, with no methylation data "
            "required. DNAm CLOCKS (Horvath, GrimAge, and the separate DNAm "
            "PhenoAge trained to predict the clinical score) measure "
            "epigenetic age from methylation arrays, which are not part of "
            "this analysis."
        ),
        "model_class": "genetic_longevity_propensity",
        "is_clinical_biological_age": False,
        "requires_methylation": False,
    }
