# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""
Polygenic / Curated-Variant Risk Scores
---------------------------------------

Per-trait weighted risk scores computed from genotyped variants with
published effect sizes (log-OR from GWAS / replicated meta-analyses).

This is NOT a million-SNP clinical-grade PGS. It is a transparent,
literature-derived curated-variant risk score (CVRS): a weighted sum
of effect alleles at well-replicated GWAS hits, expressed as a Z-score
against a European reference distribution and translated into a
percentile and risk tier.

Math:
    raw_score = Σ log(OR_i) × dosage_i
    expected_mean = Σ log(OR_i) × 2 × AF_i        (Hardy-Weinberg)
    expected_var  = Σ log(OR_i)² × 2 × AF_i × (1-AF_i)
    z_score = (raw_score - expected_mean) / sqrt(expected_var)
    percentile = the person's rank in the EXACT distribution of raw_score under the
                 same model (each dosage Binomial(2, AF_i), variants independent; the
                 middle of the score's step), `risk.score_distribution` (E-103)

The percentile used to be Φ(z_score), the normal curve. A score led by one rare large
effect is skewed and the curve put 8% to 10% of Europeans in the top 5% of three panels
(breast, Alzheimer's, atrial fibrillation; 1000 Genomes, 2,504 genomes); the exact rank
fills it as the word says. The z-score is unchanged and is still reported, as is the old
curve's value (`percentile_normal_curve`) for anyone comparing.

Missing variants are dropped from the score, the expectation AND the distribution the
percentile is read in, so callability does not bias the result.

Limitations (called out in the report):
  * Curated subset, not full PGS — effect magnitude understates true PRS.
  * Reference distribution is European; non-European ancestry interpretation
    is less reliable.
  * Lifetime-risk estimates are population-derived approximations.
  * Not a clinical diagnostic.
"""

from math import erf, sqrt
from typing import TYPE_CHECKING

import numpy as np
import pandas as pd

from core import provenance_labels as _pl
from risk.effect_size_sources import pmids as source_pmids
from risk.score_distribution import exact_percentile

if TYPE_CHECKING:
    from risk.contracts import PrsResult


# ─── Helper: standard-normal CDF (so we don't need scipy) ─────────────────────
def _norm_cdf(z: float) -> float:
    return 0.5 * (1.0 + erf(z / sqrt(2.0)))


#: What the `percentile` of a computed panel is a percentile OF (E-103). It is a rank in a model population, not in a sample of people, and the model is European.
PERCENTILE_BASIS = ("exact distribution of the panel's own model (Hardy-Weinberg, independent variants, European reference allele frequencies); "
                    "the share of that model population below the score plus half the share equal to it")


#: What the `percentile` of a calibrated panel is a percentile OF (X1, 2026-11-27): the person's rank among the reference people closest to them in ancestry, so it starts "within-ancestry" for the economics
#: row's evidence line. `risk/prs_calibration.py` has the method and `docs/evidence/PRS-ANCESTRY-CALIBRATION.md` the held-out test that chose it.
CALIBRATED_BASIS = ("within-ancestry: the person's rank among the {k} nearest of {n:,} unrelated 1000 Genomes reference people in ancestry (first {pcs} principal components), "
                    "on the variants this score used")


def _calibration_context(snps_df: pd.DataFrame) -> dict:
    """What the ancestry calibration needs for this person, or why it cannot be made: the installed reference panel (`ancestry/pc_panel.py`), the person's coordinates in it (`ancestry/pc_projection.py`) and the reference
    prepared for ranking (`risk/prs_calibration.py`). Never raises: a run without the reference, or with too few of its SNPs read, is a run with the old percentile and the reason on each panel."""
    try:
        from ancestry.pc_projection import person_pcs
        from risk import prs_calibration as C
        pp = person_pcs(snps_df)
        if not pp.available:
            return {"available": False, "reason": pp.reason}
        panel = pp.panel
        if not panel.prs:
            return {"available": False, "reason": "the installed reference panel holds no genotypes at the polygenic panels' variants"}
        ref = getattr(panel, "_prs_reference", None)
        if ref is None:
            ref = C.make_reference(panel.model().ref_pcs, panel.superpop, panel.samples)
            panel._prs_reference = ref
        return {"available": True, "panel": panel, "ref": ref, "pcs": np.asarray(pp.pcs, dtype=float)[: C.NEIGHBOR_PCS], "regression_pcs": panel.model().ref_pcs[:, : C.REGRESSION_PCS],
                "n_snps_read": pp.n_used, "n_snps_in_panel": pp.n_panel, "build": pp.build}
    except Exception as exc:                                                   # a calibration that fails must never stop a score
        return {"available": False, "reason": f"the calibration could not be made ({type(exc).__name__}: {exc})"}


# ─── PRS panels ───────────────────────────────────────────────────────────────
#
# Each variant entry:
#   rsid               — rsID
#   effect_allele      — the risk-raising allele (or protective if log_or < 0)
#   log_or             — natural log of per-allele OR from large GWAS
#   af                 — European reference allele frequency for effect_allele
#   gene               — gene symbol for display
#
# Effect sizes derived from published GWAS meta-analyses / consortium reports
# (CARDIoGRAMplusC4D, DIAGRAM/MAGIC, BCAC, PRACTICAL, IGAP, AFGen, GIANT). Where
# the same variant appears in multiple panels (e.g. APOE in AD), entries are
# panel-specific.
#
# ONE SIGNAL IS COUNTED ONCE (A25, 2026-11-25; E-061). The score adds each variant's
# weighted dosage as if the variants were independent, so two variants of one locus in
# strong linkage count one signal twice, and the score's spread is too wide. The
# rule, fixed before it was measured: variants of one panel with r2 of at least 0.5 in
# the 1000 Genomes European samples are one signal, counted once through the member
# with the largest published |log OR| (a tie goes to the first listed). The
# measurement and each decision are in data/validation/prs_ld_clusters.json (aggregate
# only; the 40 sites of the six panels). Variants at 0.2 up to 0.5 are listed there and
# left alone. 1p13 (CAD) was cut to one variant under the same reasoning in audit
# round 9; this applies it to every panel. A variant left out of a panel stays in the
# SNP database and every other module that reads it.
#

PRS_PANELS: dict[str, dict] = {
    "Coronary Artery Disease": {
        "trait_short": "CAD",
        "description": (
            "Lifetime risk of clinical coronary artery disease (myocardial "
            "infarction, angina, coronary revascularization). Combines "
            "well-replicated CAD-locus variants with classic Lp(a) and "
            "LDL-pathway effects."
        ),
        "reference": "CARDIoGRAMplusC4D Consortium 2015 + Inouye 2018 + Klarin 2017",
        "population_lifetime_risk": "~30–40% lifetime (men 50%+, women ~30%)",
        # THE TIER TEXT STATES WHAT THIS PANEL'S OWN EFFECTS IMPLY (ledger cad_tier_text_top_5pct_implied_odds, found by Lane A in A28): taken at face value, the panel's published
        # effects put the top 5% of its score at about 2.0 times the odds of the rest in European-ancestry samples (2.1 until E-109 corrected the sign of MORF4L1's effect); the figure of 3 the text used to print is the literature's, for
        # genome-wide scores. The second sentence it used to carry (that aggressive prevention is well supported by trials) is a clinical claim this panel cannot carry.
        "high_tier_implication": (
            "On this panel's own published effects, the top 5% of the score carries about 2.0 times the odds of the rest in "
            "European-ancestry samples (a favorable estimate that takes the published effects at face value; the higher "
            "figure often quoted comes from genome-wide scores)."
        ),
        "variants": [
            {"rsid": "rs10455872", "effect_allele": "G", "log_or": 0.378, "af": 0.07, "gene": "LPA"},      # OR 1.46
            {"rsid": "rs3798220",  "effect_allele": "C", "log_or": 0.531, "af": 0.02, "gene": "LPA"},      # OR 1.7
            # 9p21: ONE locus, now one SNP (A25, E-061). rs1333049 (C, log OR 0.247)
            # and rs2383206 (G, 0.231) are the same signal as rs10757278 (r2 0.85 to
            # 0.97 between the three in 1000 Genomes Europeans): counting all three
            # counted one signal three times. The largest published effect stands for
            # the locus, as rs12740374 does for 1p13 below.
            {"rsid": "rs10757278", "effect_allele": "G", "log_or": 0.262, "af": 0.50, "gene": "9p21"},     # OR 1.3
            # 1p13 SORT1/CELSR2/PSRC1: ONE locus, now one SNP (audit round 9,
            # P3). Three SNPs in strong LD counted it three times, and all three
            # stored the MINOR letter against an af of 0.78 -- the major
            # allele's frequency -- so every genome's CAD z ran ~1 SD low
            # (median percentile 16.8). The risk (LDL-raising) allele is the
            # major G at rs12740374 (the minor T raises hepatic SORT1 and
            # lowers LDL; Musunuru 2010), gnomAD G 0.779.
            {"rsid": "rs12740374", "effect_allele": "G", "log_or": 0.148, "af": 0.78, "gene": "CELSR2"},
            {"rsid": "rs11591147", "effect_allele": "T", "log_or": -0.598, "af": 0.02, "gene": "PCSK9 R46L"},  # protective
            {"rsid": "rs11206510", "effect_allele": "T", "log_or": 0.140, "af": 0.81, "gene": "PCSK9"},
            {"rsid": "rs6511720",  "effect_allele": "T", "log_or": -0.163, "af": 0.10, "gene": "LDLR"},        # protective
            {"rsid": "rs693",      "effect_allele": "A", "log_or": 0.075, "af": 0.51, "gene": "APOB"},
            {"rsid": "rs17465637", "effect_allele": "C", "log_or": 0.110, "af": 0.74, "gene": "MIA3"},
            {"rsid": "rs7173743",  "effect_allele": "C", "log_or": -0.085, "af": 0.42, "gene": "MORF4L1"},  # protective: the risk allele is T (E-109, GWAS Catalog)
            {"rsid": "rs17228212", "effect_allele": "C", "log_or": 0.060, "af": 0.30, "gene": "SMAD3"},
            {"rsid": "rs5882",     "effect_allele": "G", "log_or": -0.080, "af": 0.32, "gene": "CETP I405V"}, # protective
        ],
    },

    "Type 2 Diabetes": {
        "trait_short": "T2D",
        "description": (
            "Lifetime risk of type 2 diabetes mellitus. Captures the "
            "strongest replicated common T2D variants from DIAGRAM/MAGIC "
            "meta-analyses."
        ),
        "reference": "DIAGRAM Consortium 2018 + Mahajan 2018",
        "population_lifetime_risk": "~30–40% lifetime in US/UK populations",
        "high_tier_implication": (
            "Top decile PRS ~2× T2D risk; with obesity, ~4×. Lifestyle "
            "prevention (DPP-style) reduces incidence ~58% at any genetic risk."
        ),
        "variants": [
            {"rsid": "rs7903146",  "effect_allele": "T", "log_or": 0.336, "af": 0.30, "gene": "TCF7L2"},   # OR 1.4
            # FTO, MTNR1B and WFS1 each count once (A25, E-061): rs8050136 (A, 0.149),
            # rs1387153 (T, 0.092) and rs1801214 (C, 0.060) are the same signal as the
            # variant listed (r2 0.99, 0.72 and 0.97 in 1000 Genomes Europeans).
            {"rsid": "rs9939609",  "effect_allele": "A", "log_or": 0.166, "af": 0.42, "gene": "FTO"},      # OR 1.18
            {"rsid": "rs10830963", "effect_allele": "G", "log_or": 0.105, "af": 0.30, "gene": "MTNR1B"},
            {"rsid": "rs13266634", "effect_allele": "C", "log_or": 0.140, "af": 0.72, "gene": "SLC30A8"},
            {"rsid": "rs5219",     "effect_allele": "T", "log_or": 0.122, "af": 0.40, "gene": "KCNJ11"},
            {"rsid": "rs7754840",  "effect_allele": "C", "log_or": 0.140, "af": 0.30, "gene": "CDKAL1"},
            {"rsid": "rs1111875",  "effect_allele": "C", "log_or": 0.140, "af": 0.55, "gene": "HHEX"},
            {"rsid": "rs10811661", "effect_allele": "T", "log_or": 0.182, "af": 0.83, "gene": "CDKN2A/B"},
            {"rsid": "rs2241766",  "effect_allele": "G", "log_or": 0.122, "af": 0.13, "gene": "ADIPOQ"},
            {"rsid": "rs1501299",  "effect_allele": "T", "log_or": 0.075, "af": 0.32, "gene": "ADIPOQ"},
            {"rsid": "rs864745",   "effect_allele": "T", "log_or": 0.092, "af": 0.50, "gene": "JAZF1"},
            {"rsid": "rs2943641",  "effect_allele": "C", "log_or": 0.110, "af": 0.62, "gene": "IRS1"},
            # af is the frequency of the counted letter: gnomAD C 0.835 (it
            # was 0.20, the other allele's; round 9, P3)
            {"rsid": "rs2287019",  "effect_allele": "C", "log_or": 0.080, "af": 0.83, "gene": "GIPR"},
            {"rsid": "rs10010131", "effect_allele": "G", "log_or": 0.075, "af": 0.60, "gene": "WFS1"},
            {"rsid": "rs10885122", "effect_allele": "G", "log_or": 0.058, "af": 0.86, "gene": "ADRA2A"},
        ],
    },

    "Breast Cancer": {
        "trait_short": "BC",
        "applies_to": "female",
        "description": (
            "Lifetime risk of female breast cancer from common-variant "
            "polygenic burden. Does NOT capture high-penetrance BRCA1/2/PALB2 "
            "mutations — those require separate panel testing."
        ),
        "reference": "BCAC + DRIVE 2017 + Mavaddat 2019 (313-SNP PRS basis)",
        "population_lifetime_risk": "~12% (1 in 8) in Western populations",
        "high_tier_implication": (
            "Top 5% PRS confers ~3-fold relative risk (~30% lifetime). "
            "Eligibility for enhanced screening (annual mammogram ± MRI, "
            "earlier start age) follows risk-stratification guidelines."
        ),
        "variants": [
            # FGFR2: ONE locus, now one SNP (A25, E-061). rs2981579 (A, 0.236) and
            # rs1219648 (G, 0.182) are the same signal as rs2981582 (r2 0.86 to 0.95
            # between the three in 1000 Genomes Europeans); rs2981582 is listed first
            # of the equal largest effects.
            {"rsid": "rs2981582",  "effect_allele": "A", "log_or": 0.236, "af": 0.38, "gene": "FGFR2"},  # OR 1.27
            {"rsid": "rs3803662",  "effect_allele": "A", "log_or": 0.182, "af": 0.26, "gene": "TOX3"},
            {"rsid": "rs17879961", "effect_allele": "G", "log_or": 0.470, "af": 0.005, "gene": "CHEK2 I157T"}, # OR ~1.6
            {"rsid": "rs1799966",  "effect_allele": "C", "log_or": 0.040, "af": 0.40, "gene": "BRCA1 common"},
            {"rsid": "rs1801516",  "effect_allele": "A", "log_or": 0.090, "af": 0.16, "gene": "ATM D1853N"},
            {"rsid": "rs1042522",  "effect_allele": "G", "log_or": 0.050, "af": 0.29, "gene": "TP53 P72R"},   # af was 0.45 (E-104): neither allele's European frequency; G is 0.285 in 1000 Genomes Europeans (n 503)
            {"rsid": "rs1801320",  "effect_allele": "C", "log_or": 0.080, "af": 0.05, "gene": "RAD51 G135C"},
            {"rsid": "rs861539",   "effect_allele": "A", "log_or": 0.060, "af": 0.35, "gene": "XRCC3 T241M"},
        ],
    },

    "Prostate Cancer": {
        "trait_short": "PCa",
        "applies_to": "male",
        "description": (
            "Lifetime risk of clinical prostate cancer from common-variant "
            "polygenic burden. Most additive risk in the 8q24 region."
        ),
        "reference": "PRACTICAL Consortium 2018 + Schumacher 2018",
        "population_lifetime_risk": "~12% lifetime, much of which is indolent",
        "high_tier_implication": (
            "Top decile ~2.5× risk for clinically significant disease. "
            "Discuss informed PSA screening starting age 40–45 with urologist."
        ),
        "variants": [
            {"rsid": "rs1447295",   "effect_allele": "A", "log_or": 0.262, "af": 0.10, "gene": "8q24"},   # OR 1.3
            # rs10505477 (A, 0.140, CASC8) is the same signal as rs6983267 (r2 0.91 in
            # 1000 Genomes Europeans) and is counted through it (A25, E-061). rs1447295
            # and rs10086908 are separate signals of 8q24 (r2 below 0.2) and stay.
            {"rsid": "rs6983267",   "effect_allele": "G", "log_or": 0.182, "af": 0.50, "gene": "8q24"},
            {"rsid": "rs10993994",  "effect_allele": "A", "log_or": 0.182, "af": 0.39, "gene": "MSMB",
             # the chr10q11 region is INVERTED between builds: GRCh37 T>C, GRCh38 A>G
             "effect_allele_by_build": {"grch37": "T", "grch38": "A"},
             "allele_pair_by_build": {"grch37": "TC", "grch38": "AG"}},
            {"rsid": "rs2735839",   "effect_allele": "G", "log_or": 0.095, "af": 0.85, "gene": "KLK3 (PSA)"},
            {"rsid": "rs401681",    "effect_allele": "C", "log_or": 0.070, "af": 0.55, "gene": "CLPTM1L/TERT"},
            {"rsid": "rs2736098",   "effect_allele": "T", "log_or": 0.075, "af": 0.30, "gene": "TERT"},
            # af = gnomAD frequency of the counted T, 0.724 (was 0.40; round 9,
            # P3). Effect direction not re-verified against its GWAS.
            {"rsid": "rs10086908",  "effect_allele": "T", "log_or": 0.080, "af": 0.72, "gene": "8q24"},
        ],
    },

    "Alzheimer's Disease (Late-onset)": {
        "trait_short": "LOAD",
        "description": (
            "Lifetime risk of late-onset Alzheimer's disease (age 65+). "
            "Dominated by APOE-ε4 dosage; modulated by the polygenic "
            "background from IGAP-replicated loci."
        ),
        "reference": "IGAP 2019 + Lambert 2013 + Kunkle 2019",
        "population_lifetime_risk": "~10% by age 80, ~30% by age 90",
        "high_tier_implication": (
            "APOE-ε4 homozygotes have ~8–12× AD risk. High polygenic-plus-"
            "APOE risk warrants aggressive prevention: aerobic exercise, "
            "MIND diet, sleep, BP control, hearing care, social engagement."
        ),
        "variants": [
            # APOE is contributed via rs429358 / rs7412 — they appear here as
            # separate weights; the actual ε4 dosage effect is captured by
            # rs429358's strong log-OR.
            {"rsid": "rs429358",    "effect_allele": "C", "log_or": 1.099, "af": 0.14, "gene": "APOE ε4"},  # OR ~3
            {"rsid": "rs7412",      "effect_allele": "T", "log_or": -0.511, "af": 0.08, "gene": "APOE ε2"}, # protective
            {"rsid": "rs75932628",  "effect_allele": "T", "log_or": 1.099, "af": 0.003, "gene": "TREM2 R47H"}, # OR ~3
            {"rsid": "rs744373",    "effect_allele": "G", "log_or": 0.140, "af": 0.27, "gene": "BIN1"},
            # PICALM and CLU each count once (A25, E-061): rs10792832 (A, 0.095) and
            # rs11136000 (T, 0.075) are the same signal as the variant listed (r2 0.99
            # and 0.91 in 1000 Genomes Europeans).
            {"rsid": "rs3851179",   "effect_allele": "T", "log_or": -0.095, "af": 0.36, "gene": "PICALM"},  # protective: the risk allele is C (E-109, GWAS Catalog)
            {"rsid": "rs6656401",   "effect_allele": "A", "log_or": 0.140, "af": 0.20, "gene": "CR1"},
            {"rsid": "rs9331896",   "effect_allele": "T", "log_or": 0.095, "af": 0.60, "gene": "CLU"},   # af was 0.38 (E-104): the OTHER allele's frequency (C is 0.396); T, the risk allele (IGAP-based OR per T allele 1.16), is 0.604 in Europeans
            {"rsid": "rs3764650",   "effect_allele": "G", "log_or": 0.182, "af": 0.10, "gene": "ABCA7"},
            {"rsid": "rs610932",    "effect_allele": "T", "log_or": 0.060, "af": 0.40, "gene": "MS4A6A"},
            {"rsid": "rs11218343",  "effect_allele": "C", "log_or": -0.182, "af": 0.04, "gene": "SORL1"},  # protective
            {"rsid": "rs10498633",  "effect_allele": "T", "log_or": -0.080, "af": 0.20, "gene": "SLC24A4"},  # protective: the risk allele is G (E-109, GWAS Catalog)
            # af = gnomAD frequency of the counted T, 0.779 (was 0.30; round 9, P3)
            {"rsid": "rs1476679",   "effect_allele": "T", "log_or": 0.060, "af": 0.78, "gene": "ZCWPW1"},
            {"rsid": "rs28834970",  "effect_allele": "C", "log_or": 0.090, "af": 0.36, "gene": "PTK2B"},
            {"rsid": "rs7274581",   "effect_allele": "C", "log_or": -0.060, "af": 0.08, "gene": "CASS4"},  # protective: the risk allele is T (E-109, GWAS Catalog)
            {"rsid": "rs9275595",   "effect_allele": "C", "log_or": 0.060, "af": 0.20, "gene": "HLA-DRB1"},
            # TOMM40 rs6857 (T, log OR 0.500) was listed as "tags APOE haplotype" and
            # weighed beside rs429358; r2 0.71 with rs429358 in 1000 Genomes Europeans
            # says it is the same signal, so the epsilon-4 effect is counted once, in
            # rs429358's weight (A25, E-061).
        ],
    },

    "Atrial Fibrillation": {
        "trait_short": "AFib",
        "description": (
            "Lifetime risk of atrial fibrillation (any-cause). The PITX2 "
            "locus on 4q25 dominates common-variant heritability."
        ),
        "reference": "AFGen 2017 + Roselli 2018",
        "population_lifetime_risk": "~25% lifetime over age 40",
        "high_tier_implication": (
            "Top decile ~3× AF risk. Aggressive risk-factor management: "
            "BP <130/80, body weight, sleep apnea screening, moderate "
            "alcohol (<7 drinks/wk), avoid extreme endurance loads."
        ),
        "variants": [
            {"rsid": "rs2200733",  "effect_allele": "T", "log_or": 0.531, "af": 0.12, "gene": "PITX2 (4q25)"},  # OR 1.7
            {"rsid": "rs2106261",  "effect_allele": "T", "log_or": 0.182, "af": 0.18, "gene": "ZFHX3"},
            {"rsid": "rs10033464", "effect_allele": "T", "log_or": 0.140, "af": 0.13, "gene": "KCNN3"},
        ],
    },

    "BMI / Obesity Tendency": {
        "trait_short": "BMI",
        "description": (
            "Continuous additive contribution to BMI from common variants. "
            "Reported in PRS standard deviations rather than disease risk; "
            "informative for weight-management planning."
        ),
        "reference": "GIANT Consortium 2018 + Locke 2015",
        "population_lifetime_risk": "Mean BMI ~26 in US adults; obesity ~40%",
        "high_tier_implication": (
            "Top decile genetic BMI tendency carries ~2 BMI-units of additive "
            "risk vs. average. Lifestyle (≥250 min/wk activity, higher-"
            "protein meals) overcomes most genetic tendency."
        ),
        "variants": [
            # rs8050136 (A, 0.149) is the same FTO signal as rs9939609 (r2 0.99 in 1000
            # Genomes Europeans): counted once (A25, E-061). The two MC4R variants are
            # separate signals and stay.
            {"rsid": "rs9939609",  "effect_allele": "A", "log_or": 0.166, "af": 0.42, "gene": "FTO"},
            {"rsid": "rs17782313", "effect_allele": "C", "log_or": 0.110, "af": 0.24, "gene": "MC4R"},
            {"rsid": "rs2229616",  "effect_allele": "T", "log_or": -0.140, "af": 0.02, "gene": "MC4R V103I"}, # protective
            {"rsid": "rs7799039",  "effect_allele": "A", "log_or": 0.060, "af": 0.50, "gene": "LEP"},
            {"rsid": "rs1137101",  "effect_allele": "G", "log_or": 0.060, "af": 0.55, "gene": "LEPR Q223R"},
            {"rsid": "rs5082",     "effect_allele": "G", "log_or": 0.085, "af": 0.39, "gene": "APOA2"},   # af was 0.25 (E-104): neither allele's European frequency; G is 0.387 in Europeans
            {"rsid": "rs6232",     "effect_allele": "C", "log_or": 0.080, "af": 0.07, "gene": "PCSK1"},
        ],
    },
}


# Coverage thresholds for these small curated panels. Because each panel has
# only ~15-20 variants and the expected variance shrinks as variants drop out,
# a score built on a small fraction of the panel is unreliable.
PRS_MIN_USED = 3           # absolute floor of typed variants for any score
PRS_LOW_COVERAGE_PCT = 50  # below this the score is downgraded to "low"
PRS_HIGH_COVERAGE_PCT = 80  # at/above this coverage the score is "high"


#: a curated panel needs at least this many variants before full coverage reads "high" (RC7 D-A-406)
PRS_HIGH_MIN_VARIANTS = 20


def _prs_confidence(n_used: int, n_total: int) -> tuple:
    """Map curated-panel coverage to an explicit confidence level + note."""
    pct = 100.0 * n_used / max(n_total, 1)
    base = f"{n_used} of {n_total} panel variants typed ({pct:.0f}%)"
    if n_used < PRS_MIN_USED or pct < PRS_LOW_COVERAGE_PCT:
        return "low", (
            f"{base}. Too few variants for a reliable percentile — the score is "
            "shown for transparency only and should not be interpreted."
        )
    if pct < PRS_HIGH_COVERAGE_PCT:
        return "moderate", f"{base}. Missing variants add uncertainty to the percentile."
    # SIZE, NOT ONLY COVERAGE (RC7 D-A-406, 2026-12-02): "HIGH CONFIDENCE, 3 of 3 panel variants typed" said a three-variant panel was a
    # reliable percentile because all three were read. A short curated panel carries a small share of the trait's genetic variance,
    # so it is at most "moderate" however fully it is typed.
    if n_total < PRS_HIGH_MIN_VARIANTS:
        return "moderate", (f"{base}. A panel of {n_total} variant{'s' if n_total != 1 else ''} carries a small share of the trait's "
                            f"genetic variance, so it is at most moderate confidence (under {PRS_HIGH_MIN_VARIANTS} variants).")
    return "high", f"{base}."


# ─── Core scoring ─────────────────────────────────────────────────────────────
def _effect_allele(snps_df: pd.DataFrame, v: dict) -> str:
    """The GRCh38 plus-strand effect allele, or the build's own letter where
    the region is inverted between builds (`effect_allele_by_build`). The
    build is read from the genotype's letter pair: the two builds' pairs are
    complementary and non-palindromic, so they cannot be confused. A locus
    with no genotype string resolves against the GRCh38 reference."""
    by = v.get("effect_allele_by_build")
    if not by:
        return v["effect_allele"]
    gt = ""
    if "genotype" in getattr(snps_df, "columns", ()) and v["rsid"] in snps_df.index:
        gt = str(snps_df.loc[v["rsid"], "genotype"] or "")
    letters = set(gt.upper()) & set("ACGT")
    if letters and letters <= set(v["allele_pair_by_build"]["grch37"]):
        return by["grch37"]
    return by["grch38"]


def _dosage(snps_df: pd.DataFrame, rsid: str, effect_allele: str):
    """Effect-allele dosage via the canonical accessor.

    This used to take a genotype STRING and count letters in it. On a
    block-compressed WGS callset most panel loci carry no genotype string at
    all -- they are hom-reference inside a gVCF reference block -- so every
    one of them returned None and landed in `missing`. The panel then scored
    only the explicitly-recorded, mostly NON-REFERENCE rows, which measures
    variant ascertainment rather than the sample's polygenic burden, and
    reported the shortfall as "not typed on this chip" on a 30x genome.
    """
    from core.locus_resolution import allele_dose
    return allele_dose(snps_df, rsid, effect_allele)


def _score_panel(snps_df: pd.DataFrame, panel: dict, sex: str | None = None, cal: dict | None = None, exclude_reference_samples: set[str] | None = None) -> dict:
    """Compute z-score / percentile / tier for a single panel. `cal` is `_calibration_context(snps_df)`: when it is available the percentile is the ancestry-calibrated one."""
    applies_to = panel.get("applies_to")
    if applies_to == "female" and sex == "male":
        return {"status": "not_applicable", "confidence": "n/a",
                "reason": "Female-specific risk score; not applicable."}
    if applies_to == "male" and sex == "female":
        return {"status": "not_applicable", "confidence": "n/a",
                "reason": "Male-specific risk score; not applicable."}

    raw_score = 0.0
    expected_mean = 0.0
    expected_var = 0.0
    used: list[dict] = []
    missing: list[dict] = []

    sequencing_gaps = 0
    for v in panel["variants"]:
        rsid = v["rsid"]
        obs = _dosage(snps_df, rsid, _effect_allele(snps_df, v))
        if not obs.callable:
            # Keep the typed reason. "We never sequenced it" and "we
            # sequenced it and could not orient the effect allele" are
            # different failures and only the first is the genome's fault.
            missing.append({**v, "reason": obs.reason, "source": obs.source})
            if obs.is_sequencing_gap:
                sequencing_gaps += 1
            continue
        dose = obs.dose
        beta = v["log_or"]
        af = v["af"]
        raw_score += beta * dose
        expected_mean += beta * 2.0 * af
        expected_var += (beta ** 2) * 2.0 * af * (1.0 - af)
        # DISPLAY GENOTYPE FROM THE RESOLVER, not the raw column. The dosage
        # beside it already came from the canonical accessor, so reading the
        # column here made a block-resolved locus show an empty genotype next
        # to a correct dose -- the same split that printed "NONE" in the PGx
        # table.
        from core.locus_resolution import resolve_locus
        gt_txt = resolve_locus(snps_df, rsid).genotype
        used.append({**v, "dosage": dose,
                     "genotype": str(gt_txt).upper() if gt_txt else "",
                     "evidence": obs.source,
                     "orientation_verified": obs.orientation_verified})

    n_total = len(panel["variants"])
    # ASCERTAINMENT (2026-09-26): on a variant-only callset -- no reference
    # block, no callable-region mask -- only sites carrying an ALT are
    # recorded, so the panel would score variant ascertainment, not burden
    # (the failure this module's _dosage docstring describes). Unless some
    # scored site carries REFERENCE evidence, the score is refused.
    from core.locus_resolution import REFBLOCK as _REFBLOCK
    _ref_evidence = {_REFBLOCK, "region_mask", "explicit_hom_ref"}
    if (getattr(snps_df, "attrs", {}) or {}).get("variant_only_callset") and used \
            and not any(u.get("evidence") in _ref_evidence for u in used):
        return {
            "status": "insufficient_data",
            "ascertainment_biased": True,
            "reason": (
                "Technically unresolved: a variant-only callset without reference "
                "blocks or a callable-region mask records only sites carrying an "
                f"alternate allele, so the {len(used)} scorable panel sites would "
                "measure variant ascertainment rather than polygenic burden."),
            "confidence": "none", "n_used": len(used), "n_expected": n_total,
            "n_sequencing_gaps": sequencing_gaps,
            "callability": round(100.0 * len(used) / n_total, 1),
            "used": used, "missing": missing,
        }
    if not used or expected_var <= 0 or len(used) < PRS_MIN_USED:
        # WHAT THE TYPED SITES GIVE (HV-24; the project's 2026-11-29 rule): the z-score and exact percentile over the 1 or 2 typed variants, flagged as computed, not based on published data, and in no tier,
        # headline or total. Zero typed variants stays an inability.
        partial = None
        if used and expected_var > 0:
            _z = (raw_score - expected_mean) / sqrt(expected_var)
            partial = {"z": round(_z, 3), "percentile": round(exact_percentile([(u["log_or"], u["af"]) for u in used], [u["dosage"] for u in used]), 1),
                       "n_used": len(used), "total": n_total,
                       "basis": f"the panel's own model over the {len(used)} of {n_total} variants that were typed; fewer than {PRS_MIN_USED} cannot be interpreted",
                       "flag": f"{_pl.CALCULATED_FROM_PUBLISHED}: not clinically supported; not in any tier, headline or total"}
        return {
            "status": "insufficient_data",
            "partial_estimate": partial,
            "reason": (
                f"Only {len(used)} of {n_total} panel variants could be scored "
                f"(min {PRS_MIN_USED}) — not enough for a score."
                + (f" {sequencing_gaps} were not covered by this genome."
                   if sequencing_gaps else "")
            ),
            "confidence": "none",
            "n_used": len(used),
            "n_expected": n_total,
            "n_sequencing_gaps": sequencing_gaps,
            "callability": round(100.0 * len(used) / n_total, 1),
            "used": used,
            "missing": missing,
        }

    confidence, confidence_note = _prs_confidence(len(used), n_total)

    z_score = (raw_score - expected_mean) / sqrt(expected_var)
    # THE PERCENTILE IS THE EXACT RANK UNDER THE PANEL'S OWN MODEL, not the normal curve (E-103): over exactly the variants scored here, the same ones the z-score used.
    percentile = exact_percentile([(u["log_or"], u["af"]) for u in used], [u["dosage"] for u in used])
    normal_curve_percentile = _norm_cdf(z_score) * 100.0

    # ANCESTRY CALIBRATION (X1, 2026-11-27; the project's 11-27 approval of "the calibrated percentile drives the tier and the economics when the reference is installed, the raw value kept for audit"). The European
    # model's percentile and z stay as `percentile_eur_hwe` and `z_eur_hwe`; with the reference installed and this person's coordinates read, `percentile`, `z_score` and the tier are the person's rank among their nearest
    # reference people. Where it cannot be made (no reference, too few of its SNPs read, nobody near enough, a variant the reference lacks) the European values stand and `calibration` says why.
    percentile_eur_hwe, z_eur_hwe = percentile, z_score
    percentile_basis = PERCENTILE_BASIS
    if cal is not None and cal.get("available"):
        from risk import prs_calibration as _C
        calibration = _C.calibrate_score(cal["panel"].prs, cal["ref"], used, raw_score, cal["pcs"], exclude_reference_samples, cal["regression_pcs"])
        calibration["n_snps_read"] = cal["n_snps_read"]
        calibration["build"] = cal["build"]
    else:
        calibration = {"applied": False, "reason": (cal or {}).get("reason") or "no ancestry calibration was attempted"}
    if calibration.get("applied"):
        percentile, z_score = calibration["percentile"], calibration["z"]
        percentile_basis = CALIBRATED_BASIS.format(k=calibration["neighbors"], n=calibration["n_ref"], pcs=calibration["n_pcs"])

    if percentile >= 95:
        tier = "High"
        tier_class = "tier-high"
    elif percentile >= 80:
        tier = "Elevated"
        tier_class = "tier-elevated"
    elif percentile >= 20:
        tier = "Average"
        tier_class = "tier-average"
    elif percentile >= 5:
        tier = "Below Average"
        tier_class = "tier-below"
    else:
        tier = "Low"
        tier_class = "tier-low"

    return {
        "status": "computed",
        "raw_score": round(raw_score, 4),
        "expected_mean": round(expected_mean, 4),
        "z_score": round(z_score, 3),
        "percentile": round(percentile, 1),
        "percentile_basis": percentile_basis,
        "percentile_eur_hwe": round(percentile_eur_hwe, 1),
        "z_eur_hwe": round(z_eur_hwe, 3),
        "calibration": calibration,
        "percentile_normal_curve": round(normal_curve_percentile, 1),
        "tier": tier,
        "tier_class": tier_class,
        "confidence": confidence,
        "confidence_note": confidence_note,
        "n_used": len(used),
        "n_expected": n_total,
        "n_sequencing_gaps": sequencing_gaps,
        "used": used,
        "missing": missing,
        "callability": round(100.0 * len(used) / n_total, 1),
    }


def analyze_polygenic_scores(snps_df: pd.DataFrame, sex: str | None = None, exclude_reference_samples: set[str] | None = None) -> "PrsResult":
    """Run all PRS panels. `sex` may be 'male', 'female', or None (auto). `exclude_reference_samples` names reference samples to leave out of the ancestry calibration (the person's own, when they are in the reference)."""
    if sex is None:
        # The QC rule (calls, not rows; audit round 6): a row count read
        # female arrays with chrY no-call rows as male and anything without
        # >100 chrY rows as female. Undecided stays None, so sex-specific
        # panels are not excluded on a guess.
        from core.qc import sex_from_calls
        sex = sex_from_calls(snps_df)
        if sex not in ("male", "female"):
            sex = None
    elif not str(sex).lower().startswith(("m", "f")):
        sex = None

    cal = _calibration_context(snps_df)
    panels: dict[str, dict] = {}
    for name, panel in PRS_PANELS.items():
        result = _score_panel(snps_df, panel, sex=sex, cal=cal, exclude_reference_samples=exclude_reference_samples)
        panels[name] = {
            "trait_short": panel.get("trait_short", ""),
            "description": panel["description"],
            "reference": panel["reference"],
            "pmids": source_pmids("prs", name),      # E-426: the PubMed record(s) of the reference typed in the table
            "population_lifetime_risk": panel.get("population_lifetime_risk", "—"),
            "high_tier_implication": panel.get("high_tier_implication", ""),
            "result": result,
        }

    # Headline findings: panels with tier Elevated or High — but only when
    # coverage is good enough to trust the percentile. A "High" tier built on a
    # handful of typed variants is not a headline finding.
    headline = [
        (name, p) for name, p in panels.items()
        if p["result"].get("tier") in ("Elevated", "High")
        and p["result"].get("confidence") in ("moderate", "high")
    ]
    return {
        "inferred_sex": sex,
        "panels": panels,
        "headline_findings": headline,
    }
