# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The RC8 batch 1 cardiometabolic and liver scores: one registry entry per condition (2026-12-03). Data plus one calculation; `risk/pgs_catalog.py`
merges `CARDIOMETABOLIC_CONDITIONS` into `CONDITIONS` in one line.

Layer: risk. Each score was chosen from the PGS Catalog by this rule: the Catalog trait is the disease itself (not a lab value such as LDL, urate, liver
fat or bone density), and among those the score with the most European evaluations reporting an odds or hazard ratio per SD; an additive file only
(PGS000024, a type 1 diabetes score with HLA interaction terms, was not chosen). Three scores the Catalog lists for hypercholesterolemia, myocardial
infarction and heart failure with ORs per SD of 2.4 to 3.1 (PGS018409/018410/018412) were NOT chosen: their publication (PMID 42373625) is a
cardiac-MRI trait study, not an evaluation of a disease score. Candidates and the Catalog's responses are kept in validation-public/pgs-cardiometabolic/.

`lifetime_risk` is the published US lifetime risk (or, where the field publishes none, the prevalence the card names), a fraction, either one number or
by sex. It is `None` where no printed US figure was located; then only the score's standing is shown. `effect_per_sd` is the median odds or hazard
ratio per SD over the score's European evaluations, as the PGS Catalog reports them (`sd_source` names them); `None` where the Catalog has none.
`absolute_lifetime_risk` scales the baseline's odds by `effect_per_sd ** z`, labeled `Calculated from published data`, in no total.

`decision` is the test that would act on the result, at its CY2026 Medicare national price (Clinical Laboratory Fee Schedule, or the Physician Fee
Schedule non-facility total RVU x the CY2026 conversion factor $33.4009, `PPRRVU2026_Jul_nonQPP.csv`). Where no screening test is recommended for
the condition (venous thromboembolism, gallstones), it is the test used when symptoms appear, and says so. No decision names or doses a drug.
"""
from __future__ import annotations

from math import exp, log

_CLFS = "CMS Clinical Laboratory Fee Schedule CY2026 (PUF_CLFS_CY2026_Q3V1), national"
_PFS = "CMS Physician Fee Schedule CY2026, non-facility total RVU x the conversion factor 33.4009 (PPRRVU2026_Jul_nonQPP)"


def _cat(n: int, med: float) -> str:
    return f"PGS Catalog European evaluations: median OR/HR per SD {med:g} over {n}"


#: slug -> registry entry, in the shape of `risk.pgs_catalog.CONDITIONS` plus `lifetime_risk`, `effect_per_sd`, `sd_source` and `decision`
CARDIOMETABOLIC_CONDITIONS: dict[str, dict] = {
    "hyperlipidemia": {
        "pgs_id": "PGS002764", "label": "Hypercholesterolemia", "short": "High cholesterol", "lifetime_risk": None,
        "validation_note": "Low validation (1 evaluation): Mars 2022, PMID 36347255",
        "population_lifetime_risk": "no printed US lifetime risk located; relative standing only",
        "effect_per_sd": 1.72, "sd_source": _cat(1, 1.72) + " (Mars 2022, PMID 36347255)",
        "decision": {"test": "a lipid panel", "cpt": "80061", "usd": 13.39, "year": 2026, "schedule": _CLFS}},
    "myocardial_infarction": {
        "pgs_id": "PGS000710", "label": "Myocardial Infarction", "short": "MI",
        "lifetime_risk": {"male": 0.424, "female": 0.249},
        "population_lifetime_risk": ("coronary events other than isolated angina (MI, coronary insufficiency or coronary death) by age 40: 42.4% of "
                                     "men, 24.9% of women (Framingham, Lloyd-Jones 1999, PMID 10023892); a proxy, MI is most of it"),
        "effect_per_sd": 1.19, "sd_source": _cat(1, 1.19) + " (Sinnott-Armstrong 2021, PMID 33462484)",
        "decision": {"test": "a coronary artery calcium CT scan", "cpt": "75571", "usd": 99.53, "year": 2026, "schedule": _PFS}},
    "peripheral_artery_disease": {
        "pgs_id": "PGS005217", "label": "Peripheral Artery Disease", "short": "PAD", "lifetime_risk": 0.19,
        "population_lifetime_risk": "~19% lifetime for white men and women, 80-year horizon (Matsushita 2019, PMID 31500474)",
        "effect_per_sd": 1.46, "sd_source": _cat(4, 1.46) + " (Flores 2025, PMID 40397457)",
        "decision": {"test": "an ankle-brachial index", "cpt": "93922", "usd": 83.17, "year": 2026, "schedule": _PFS}},
    "abdominal_aortic_aneurysm": {
        "pgs_id": "PGS000753", "label": "Abdominal Aortic Aneurysm", "short": "AAA", "lifetime_risk": None,
        "population_lifetime_risk": "no printed US lifetime risk located; relative standing only",
        "effect_per_sd": 1.37, "sd_source": _cat(5, 1.37) + " (Klarin 2020, PMID 32981348, OR per SD)",
        "decision": {"test": "a screening abdominal aorta ultrasound", "cpt": "76706", "usd": 105.88, "year": 2026, "schedule": _PFS}},
    "heart_failure": {
        "pgs_id": "PGS005085", "label": "Congestive Heart Failure", "short": "HF", "lifetime_risk": {"male": 0.30, "female": 0.32},
        "validation_note": "Low validation (1 evaluation): Gunn 2024, PMID 39323095",
        "population_lifetime_risk": ("from age 45 through 95: 30% to 42% of white men and 32% to 39% of white women (Huffman 2013, PMID 23500287); "
                                     "the lower end of each range is used"),
        "effect_per_sd": 1.44, "sd_source": _cat(1, 1.44) + " (Gunn 2024, PMID 39323095)",
        "decision": {"test": "an NT-proBNP blood test", "cpt": "83880", "usd": 39.26, "year": 2026, "schedule": _CLFS}},
    "venous_thromboembolism": {
        "pgs_id": "PGS000043", "label": "Venous Thromboembolism (DVT and PE)", "short": "VTE", "lifetime_risk": 0.081,
        "population_lifetime_risk": "8.1% remaining lifetime risk at age 45 (ARIC, Bell 2016, PMID 26597668)",
        # E-544: the score's 297 variants include F5 and F2 region variants (rs6032, rs966751, rs5896) but NOT factor V Leiden (rs6025) or
        # prothrombin G20210A (rs1799963); the report reads those two as single variants, so the card says how the two readings combine
        "single_variant_note": ("This score does not include factor V Leiden (F5 rs6025) or prothrombin G20210A (F2 rs1799963). The report reads "
                                "those two as single variants: where you carry one, its own risk applies in addition to this score (8.1% "
                                "lifetime on average, 17.1% in factor V Leiden heterozygotes, Bell 2016), and a lower score here does not "
                                "offset it."),
        "effect_per_sd": 1.30, "sd_source": _cat(4, 1.30) + " (Klarin 2019, PMID 31676865)",
        "decision": {"test": "a D-dimer blood test when symptoms appear (no screening test is recommended)", "cpt": "85379", "usd": 10.18,
                     "year": 2026, "schedule": _CLFS}},
    "type_1_diabetes": {
        "pgs_id": "PGS004874", "label": "Type 1 Diabetes", "short": "T1D", "lifetime_risk": None,
        "population_lifetime_risk": "no printed US lifetime risk located; relative standing only",
        "effect_per_sd": 1.60, "sd_source": _cat(8, 1.60) + " (Jermy 2024, PMID 38866767)",
        "decision": {"test": "an islet autoantibody test (one antibody)", "cpt": "86341", "usd": 23.57, "year": 2026, "schedule": _CLFS}},
    "fatty_liver": {
        "pgs_id": "PGS000656", "label": "Non-Alcoholic Fatty Liver Disease", "short": "NAFLD", "lifetime_risk": 0.371,
        "validation_note": "Low validation (1 evaluation): Namjou 2019, PMID 31311600",
        "population_lifetime_risk": ("prevalence among US adults in 2017-2018 by transient elastography: 37.1% (NHANES, Ciardullo 2021, PMID "
                                     "33590934); a prevalence, not a lifetime risk"),
        # coordinator 2026-12-03 ("estimate, don't refuse"): the Catalog gives no per-SD effect. Its AUC 0.76 (PPM001342) is for SEVERITY (NAFLD
        # activity score >= 5, 79 vs 156 patients) in a model with sex, age, PCs, BMI and site, so it overstates the score's effect on NAFLD itself.
        # The paper's own score-only figure for the card's endpoint (any NAFLD, 1,106 cases vs 8,571 controls) is AUC 0.60 for the score's ten
        # published SNPs (GRS-10; Fig. 6a). Under the binormal model with equal variances d = sqrt(2) x probit(0.60) = 0.358 and the log odds per
        # SD is d, so OR per SD = e^d = 1.43 (an estimate)
        "effect_per_sd": 1.43, "effect_label": "Estimated",
        "sd_source": ("Estimated from AUC 0.60 (Namjou 2019, PMID 31311600, Fig. 6a: ten of the score's eleven SNPs, any NAFLD, score only): binormal "
                      "d = sqrt(2) x probit(0.60) = 0.36, OR per SD = e^d = 1.43; assumes equal case and control variances. The Catalog's AUC 0.76 is "
                      "for NAFLD severity in a model with covariates and is not used"),
        "decision": {"test": "a liver elastography", "cpt": "91200", "usd": 33.73, "year": 2026, "schedule": _PFS}},
    "gallstones": {
        "pgs_id": "PGS000705", "label": "Gallstones", "short": "Gallstones", "lifetime_risk": {"male": 0.086, "female": 0.166},
        "population_lifetime_risk": ("prevalence of gallbladder disease (gallstones or cholecystectomy) at ages 20-74: 8.6% of white men, 16.6% of "
                                     "white women (NHANES III, Everhart 1999, PMID 10464139); a prevalence, not a lifetime risk"),
        "effect_per_sd": 1.34, "sd_source": _cat(1, 1.34) + " (Sinnott-Armstrong 2021, PMID 33462484)",
        "decision": {"test": "an abdominal ultrasound when symptoms appear (no screening test is recommended)", "cpt": "76705", "usd": 86.17,
                     "year": 2026, "schedule": _PFS}},
    "gout": {
        "pgs_id": "PGS004871", "label": "Gout", "short": "Gout", "lifetime_risk": {"male": 0.052, "female": 0.027},
        "population_lifetime_risk": ("prevalence among US adults in 2015-2016: 5.2% of men, 2.7% of women (NHANES, Chen-Xu 2019, PMID 30618180); "
                                     "a prevalence, not a lifetime risk"),
        "effect_per_sd": 1.68, "sd_source": _cat(8, 1.68) + " (Jermy 2024, PMID 38866767)",
        "decision": {"test": "a serum uric acid test", "cpt": "84550", "usd": 4.52, "year": 2026, "schedule": _CLFS}},
    "hypothyroidism": {
        "pgs_id": "PGS000820", "label": "Hypothyroidism", "short": "Hypothyroid", "lifetime_risk": 0.046,
        "population_lifetime_risk": ("prevalence in the US population: 4.6% (0.3% clinical, 4.3% subclinical; NHANES III, Hollowell 2002, "
                                     "PMID 11836274); a prevalence, not a lifetime risk"),
        "effect_per_sd": 1.34, "sd_source": _cat(5, 1.34) + " (Luo 2021, PMID 34244291, OR per SD)",
        "decision": {"test": "a TSH blood test", "cpt": "84443", "usd": 16.80, "year": 2026, "schedule": _CLFS}},
    "osteoporosis": {
        "pgs_id": "PGS002768", "label": "Osteoporosis", "short": "Osteoporosis", "lifetime_risk": 0.126,
        "validation_note": "Low validation (1 evaluation): Mars 2022, PMID 36347255",
        "population_lifetime_risk": ("age-adjusted prevalence among US adults aged 50 and over in 2017-2018: 12.6% (NCHS Data Brief 405, Sarafrazi "
                                     "2021, PMID 34029181, key findings); a prevalence, not a lifetime risk"),
        "effect_per_sd": 1.31, "sd_source": _cat(1, 1.31) + " (Mars 2022, PMID 36347255)",
        "decision": {"test": "a DXA bone density scan", "cpt": "77080", "usd": 39.41, "year": 2026, "schedule": _PFS}},
}

#: words that make a card's label the Catalog's trait (keyed by the Catalog trait in lower case; `label_words` on each license row)
CARDIOMETABOLIC_TRAIT_SYNONYMS: dict[str, tuple[str, ...]] = {
    "hypercholesterolemia": ("hypercholesterol",), "myocardial infarction": ("myocardial infarction",), "peripheral artery disease": ("peripheral artery",),
    "abdominal aortic aneurysm": ("aortic aneurysm",), "congestive heart failure": ("heart failure",), "venous thromboembolism": ("thromboembolism",),
    "type 1 diabetes": ("type 1 diabetes",), "fatty liver": ("fatty liver",), "gallstones": ("gallstones",), "gout": ("gout",),
    "hypothyroidism": ("hypothyroidism",), "osteoporosis": ("osteoporosis",),
}


def _baseline(c: dict, sex: str | None) -> float | None:
    b = c.get("lifetime_risk")
    if isinstance(b, dict):
        s = (sex or "").lower()[:1]
        return b.get("male") if s == "m" else b.get("female") if s == "f" else None
    return b


def absolute_lifetime_risk(slug: str, z: float, sex: str | None = None) -> dict | None:
    """The person's lifetime risk (or prevalence, as the baseline is) implied by the published baseline and the score's effect per SD at `z`: odds
    scaled by `effect_per_sd ** z`. A calculated estimate in no total; None when no baseline (or none for an undetermined sex) or no per-SD effect.

    The model is the odds-ratio-per-SD one the cited evaluations report (as `risk.pgs_cancers.absolute_lifetime_risk` uses); it assumes the effect
    transports from the evaluated European cohorts to the person and holds across the range of z; `basis` says so."""
    c = CARDIOMETABOLIC_CONDITIONS[slug]
    base, per_sd = _baseline(c, sex), c.get("effect_per_sd")
    if base is None or per_sd is None or not 0.0 < base < 1.0 or per_sd <= 0.0:
        return None
    odds = base / (1.0 - base) * exp(log(per_sd) * z)
    return {"lifetime_risk": round(odds / (1.0 + odds), 5), "population_lifetime_risk": base, "z": round(z, 2), "effect_per_sd": per_sd,
            "basis": (f"{c['population_lifetime_risk']}, scaled by an odds ratio of {per_sd:g} per SD ({c['sd_source']}) at z = {z:+.2f}; assumes the "
                      "effect transports from the evaluated European cohorts and holds at this z")}
