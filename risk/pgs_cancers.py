# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The RC8 batch 2 cancer scores: one registry entry per condition (2026-12-03). Data only; `risk/pgs_catalog.py` merges `CANCER_CONDITIONS` into `CONDITIONS` in one line.

Layer: risk. Each score was chosen from the PGS Catalog by this rule: a published, disease-specific score of at most a few hundred variants that has a European evaluation with a per-SD odds or hazard ratio, from one uniform source where one exists
(Graff et al. 2021, PMID 33579919, 16 cancers in UK Biobank), else the best disease-specific score; a genome-wide score of a million variants (Hu 2026, PMID 42758802, PGS019946 to PGS020001) was NOT chosen, because its file is dense in linkage disequilibrium and its European
evaluation is a single FinnGen-trained set, so it cannot be calibrated here without the 1000 Genomes re-extract. Colon polyps (PGS005151, 496,139 variants) and actinic keratosis (PGS020001, 6,794,567 variants) are genome-wide scores calibrated on 503 1000 Genomes EUR genomes (`data/provenance/pgs_empirical_null_1kg_eur_cancers.json`, built with `tools/builders/build_pgs_empirical_null.py`); neither has a lifetime risk or a verified per-SD effect, so each shows a z and no absolute risk.

`lifetime_risk` is the SEER lifetime risk of being diagnosed (2021 to 2023 data, https://seer.cancer.gov/statfacts/, retrieved 2026-12-03), a fraction, for the whole population or the sex named. It is `None` where no US lifetime risk was located; then only the relative risk is shown.
`effect_per_sd` is the published OR per standard deviation of the score, verified in the paper's own methods (Graff 2021 and Seviiri 2022 state ORs per SD); it is `None` where the paper reports a quintile or a high-versus-average contrast, or where per-SD was not verified. `sd_source` names it. Every value is labeled `Calculated from published data` when it is turned into an absolute risk (`absolute_lifetime_risk`), kept out of every total.
"""
from __future__ import annotations

from math import exp, log

_PFS = "CMS Physician Fee Schedule CY2026, non-facility total RVU x $33.4009 (PPRRVU2026_Jul_nonQPP)"   # the same source and conversion factor as the other RC8 batches

#: slug -> registry entry, in the shape of `risk.pgs_catalog.CONDITIONS` plus the three cancer fields above
CANCER_CONDITIONS: dict[str, dict] = {
    "colorectal_cancer": {"effect_per_sd": 1.37, "pgs_id": "PGS000074", "label": "Colorectal Cancer", "short": "CRC", "lifetime_risk": 0.039, "population_lifetime_risk": "~3.9% lifetime (SEER 2021-2023)",
                          "sd_source": "Graff 2021 (PMID 33579919), UK Biobank, OR per SD 1.37",
                          "decision": {"test": "a colonoscopy", "cpt": "45378", "usd": 378.10, "year": 2026, "schedule": _PFS}},
    "melanoma": {"effect_per_sd": 1.44, "pgs_id": "PGS000079", "label": "Melanoma of the Skin", "short": "Melanoma", "lifetime_risk": 0.022, "population_lifetime_risk": "~2.2% lifetime (SEER 2021-2023)",
                 "sd_source": "Graff 2021 (PMID 33579919), UK Biobank, OR per SD 1.44"},
    "basal_cell_carcinoma": {"effect_per_sd": 1.56, "pgs_id": "PGS003417", "label": "Basal Cell Carcinoma", "short": "BCC", "lifetime_risk": None, "population_lifetime_risk": "no US lifetime risk located (SEER does not count it); relative risk only",
                             "sd_source": "Seviiri 2022 (PMID 36496446), UK Biobank score evaluated in CLSA, OR per SD 1.56"},
    "squamous_cell_skin_cancer": {"effect_per_sd": None, "pgs_id": "PGS005209", "label": "Cutaneous Squamous Cell Carcinoma", "short": "cSCC", "lifetime_risk": None, "population_lifetime_risk": "no US lifetime risk located (SEER does not count it); relative risk only",
                                  "sd_source": "Gibson 2024 (PMID 38454124): OR 1.20 as the Catalog reports it; whether it is per SD was not verified, so no absolute risk is computed"},
    "lung_cancer": {"effect_per_sd": 1.12, "pgs_id": "PGS000078", "label": "Lung Cancer", "short": "Lung", "lifetime_risk": 0.052, "population_lifetime_risk": "~5.2% lifetime (SEER 2021-2023); smoking dominates",
                    "sd_source": "Graff 2021 (PMID 33579919), UK Biobank, OR per SD 1.12",
                    "decision": {"test": "a low-dose CT lung cancer screening scan", "cpt": "71271", "usd": 136.28, "year": 2026, "schedule": _PFS}},
    "pancreatic_cancer": {"effect_per_sd": 1.44, "pgs_id": "PGS000083", "label": "Pancreatic Cancer", "short": "Pancreas", "lifetime_risk": 0.017, "population_lifetime_risk": "~1.7% lifetime (SEER 2021-2023)",
                          "sd_source": "Graff 2021 (PMID 33579919), UK Biobank, OR per SD 1.44"},
    "endometrial_cancer": {"effect_per_sd": 1.19, "pgs_id": "PGS000075", "label": "Endometrial (Uterine) Cancer", "short": "Endometrial", "applies_to": "female", "lifetime_risk": 0.031, "population_lifetime_risk": "~3.1% of women (SEER 2021-2023, uterine)",
                           "sd_source": "Graff 2021 (PMID 33579919), UK Biobank, OR per SD 1.19"},
    "thyroid_cancer": {"effect_per_sd": 1.55, "pgs_id": "PGS000087", "label": "Thyroid Cancer", "short": "Thyroid", "lifetime_risk": 0.011, "population_lifetime_risk": "~1.1% lifetime (SEER 2021-2023)",
                       "sd_source": "Graff 2021 (PMID 33579919), UK Biobank, OR per SD 1.55"},
    "testicular_cancer": {"effect_per_sd": 2.29, "pgs_id": "PGS000086", "label": "Testicular Cancer", "short": "Testis", "applies_to": "male", "lifetime_risk": 0.004, "population_lifetime_risk": "~0.4% of men (SEER 2021-2023)",
                          "sd_source": "Graff 2021 (PMID 33579919), UK Biobank, OR per SD 2.29"},
    "chronic_lymphocytic_leukemia": {"effect_per_sd": 1.42, "pgs_id": "PGS000077", "label": "Chronic Lymphocytic Leukemia", "short": "CLL", "lifetime_risk": 0.006, "population_lifetime_risk": "~0.6% lifetime (SEER 2021-2023)",
                                     "sd_source": "Graff 2021 (PMID 33579919), UK Biobank, OR per SD 1.42"},
    "multiple_myeloma": {"effect_per_sd": None, "pgs_id": "PGS002281", "label": "Multiple Myeloma", "short": "Myeloma", "lifetime_risk": 0.008, "population_lifetime_risk": "~0.8% lifetime (SEER 2021-2023); MGUS precedes it in most cases",
                         "sd_source": "Canzian 2021 (PMID 34845334): highest versus lowest quintile OR 3.18 (no per-SD figure published)"},
    "glioma": {"effect_per_sd": None, "pgs_id": "PGS000155", "label": "Glioma", "short": "Glioma", "lifetime_risk": 0.006, "population_lifetime_risk": "~0.6% lifetime for all brain and other nervous system cancers (SEER 2021-2023); glioma is most of it",
               "sd_source": "Shi 2019 (PMID 30968590): high versus average OR 1.8 (no per-SD figure published)"},
    "polycythemia_vera": {"effect_per_sd": None, "pgs_id": "PGS001810", "label": "Polycythemia Vera (a myeloproliferative neoplasm)", "short": "PV", "lifetime_risk": None,
                          "population_lifetime_risk": "incidence 1.57 per 100,000 person-years (SEER, PMID 34689695); no lifetime risk located; relative risk only. Covers PV, not all myeloproliferative neoplasms",
                          "sd_source": "Prive 2022 (PMID 34995502): no per-SD figure in the Catalog"},
    "oral_cavity_cancer": {"effect_per_sd": 1.08, "pgs_id": "PGS000081", "label": "Oral Cavity and Pharynx Cancer", "short": "Oral", "lifetime_risk": 0.012, "population_lifetime_risk": "~1.2% lifetime (SEER 2021-2023); tobacco and alcohol dominate",
                           "sd_source": "Graff 2021 (PMID 33579919), UK Biobank, OR per SD 1.08"},
    "colon_polyps": {"effect_per_sd": None, "pgs_id": "PGS005151", "label": "Colon Polyps", "short": "Polyps", "lifetime_risk": None, "population_lifetime_risk": "no US lifetime risk located; relative risk only",
                     "sd_source": "Jung 2025 (PMID 40045046): the Catalog reports a beta of 1.15 in East Asian evaluations only (HEXA, TPMI); no European per-SD figure, so no absolute risk is computed"},
    "actinic_keratosis": {"effect_per_sd": None, "pgs_id": "PGS020001", "label": "Actinic Keratosis", "short": "AK", "lifetime_risk": None, "population_lifetime_risk": "no US lifetime risk located; relative risk only",
                          "sd_source": "Parasuraman 2026 (PMID 42595125): ORs of 2.38 and 5.06 in QSKIN (European) as the Catalog reports them; whether per SD was not verified, so no absolute risk is computed"},
    "neuroblastoma": {"effect_per_sd": None, "pgs_id": "PGS002261", "label": "Neuroblastoma", "short": "NB", "lifetime_risk": None,
                      "population_lifetime_risk": "childhood: 11.7 per million per year, ages 0-14 (SEER 1990-2012, PMID 29250786); no lifetime risk located; relative risk only",
                      "sd_source": "Testori 2022 (PMID 35131881): no per-SD figure in the Catalog"},
}

#: The first-year (initial-phase) cancer-attributable cost of treating one case, medical services (Medicare Parts A and B) plus oral prescription drugs (Part D), in 2019 US dollars, SEER-Medicare, adults 65 and older: Mariotto et al., Cancer Epidemiol Biomarkers
#: Prev 2020, PMID 32522832, Table 2 (row names as the paper's). Medicare-allowed prices; a commercial or under-65 first year is higher (the program applies a ratio of 1.2 elsewhere; not applied here). Not in that paper, so not priced: testicular, basal and squamous cell skin cancer,
#: polycythemia vera, neuroblastoma. Brain is the paper's all-brain row, used for glioma. Each is a cost of illness, never a screening or prevention decision.
COST_OF_ILLNESS_SOURCE = "Mariotto 2020, Cancer Epidemiol Biomarkers Prev (PMID 32522832), Table 2: initial phase, medical services plus oral prescription drugs, SEER-Medicare ages 65 and older"
COST_OF_ILLNESS_PRICE_YEAR = 2019
COST_OF_ILLNESS_TABLE_2: dict[str, tuple[float, float, str]] = {   # slug -> (medical USD thousands, oral drugs USD thousands, the paper's row)
    "colorectal_cancer": (63.9, 0.5, "Colorectal"),
    "melanoma": (8.3, 0.6, "Melanoma"),
    "lung_cancer": (65.7, 3.5, "Lung"),
    "pancreatic_cancer": (103.9, 5.3, "Pancreas"),
    "endometrial_cancer": (37.5, 0.2, "Uterus"),
    "thyroid_cancer": (23.9, 1.0, "Thyroid"),
    "chronic_lymphocytic_leukemia": (24.6, 0.7, "CLL"),
    "multiple_myeloma": (74.0, 28.8, "Myeloma"),
    "glioma": (134.4, 2.3, "Brain"),
    "oral_cavity_cancer": (56.4, 0.5, "Oral Cavity"),
}


#: words that make a card's label the Catalog's trait (`risk.pgs_quality.TRAIT_SYNONYMS`, keyed by the Catalog trait in lower case)
CANCER_TRAIT_SYNONYMS: dict[str, tuple[str, ...]] = {
    "colorectal cancer": ("colorectal",), "melanoma": ("melanoma",), "basal cell carcinoma": ("basal cell",), "squamous cell": ("squamous",), "lung cancer": ("lung",),
    "pancreatic cancer": ("pancrea",), "endometrial cancer": ("endometrial",), "thyroid cancer": ("thyroid",), "testicular cancer": ("testicular",),
    "lymphocytic leukemia": ("lymphocytic",), "multiple myeloma": ("myeloma",), "glioma": ("glioma",), "polycythemia vera": ("polycythemia",),
    "oral cavity": ("oral cavity",), "neuroblastoma": ("neuroblastoma",), "colon polyp": ("colon polyp",), "actinic keratosis": ("actinic",),
}


def absolute_lifetime_risk(slug: str, z: float) -> dict | None:
    """The person's lifetime risk implied by the published population lifetime risk and the score's effect per SD, at `z` SDs from the mean: odds scaled by `effect_per_sd ** z`. A calculated estimate, not a prediction; None when no lifetime risk or no per-SD effect is published.

    The odds-ratio-per-SD model is the one the cited evaluations report. It assumes the per-SD effect transports from UK Biobank (European, age 40 to 69) to the person and holds across the range of z; both are stated in `basis`."""
    c = CANCER_CONDITIONS[slug]
    base = c.get("lifetime_risk")
    per_sd = c.get("effect_per_sd")
    if per_sd is None:
        return None
    if base is None or not 0.0 < base < 1.0 or per_sd <= 0.0:
        return None
    odds = base / (1.0 - base) * exp(log(per_sd) * z)
    risk = odds / (1.0 + odds)
    return {"lifetime_risk": round(risk, 5), "population_lifetime_risk": base, "z": round(z, 2), "effect_per_sd": per_sd,
            "basis": f"the {c['population_lifetime_risk']} scaled by an odds ratio of {per_sd:g} per SD ({c['sd_source']}) at z = {z:+.2f}; assumes the effect transports from the evaluated European cohort and holds at this z"}


def priced_exposure(slug: str, z: float) -> dict | None:
    """The first-year treatment cost at stake for this person, as a labeled calculation: the absolute lifetime risk (`absolute_lifetime_risk`) times the published first-year cost of treating one case. A cost of illness
    exposure for the first year after a diagnosis, not a lifetime cost and not the value of any screening or prevention step; kept out of every total. None unless both an absolute risk and a first-year cost exist."""
    risk = absolute_lifetime_risk(slug, z)
    row = COST_OF_ILLNESS_TABLE_2.get(slug)
    if risk is None or row is None:
        return None
    cost = round((row[0] + row[1]) * 1000.0, 2)
    return {"absolute_lifetime_risk": risk["lifetime_risk"], "first_year_cost_usd": cost, "price_year": COST_OF_ILLNESS_PRICE_YEAR,
            "expected_first_year_cost_usd": round(risk["lifetime_risk"] * cost, 2), "label": "Calculated from published data", "in_totals": False,
            "basis": f"{risk['basis']}; times {COST_OF_ILLNESS_SOURCE} (${cost:,.0f} in {COST_OF_ILLNESS_PRICE_YEAR} dollars, Medicare-allowed prices, row {row[2]})"}


def exposure_note(slug: str) -> str:
    """Why no absolute risk is shown for this cancer's score (the first missing input), or '' when one can be."""
    c = CANCER_CONDITIONS[slug]
    if c.get("lifetime_risk") is None:
        return "no US lifetime risk was located for this cancer, so only the percentile (a rank, not a probability) is shown"
    if c.get("effect_per_sd") is None:
        return "the score's paper gives no verified odds ratio per standard deviation (a quintile or high-versus-average contrast only), so no absolute risk is computed"
    return ""
