# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The biomarker reference table: every lab marker GenomeLens reads, with its aliases, unit, clinical and optimal ranges,
and the markers derived from others (computed, never measured).

Layer: core (lab data). Moved out of `wellness/bloodwork.py` on 2026-11-15 so that `core.clinical_measurement` and the
other `core` lab modules can read the marker definitions without importing `wellness`. `wellness.bloodwork` re-imports
every name here, so `bloodwork._BM_BY_ID`, `_ALIAS_TO_ID`, `_ranges_for` and `compute_derived_markers` are these same
objects.
"""
from __future__ import annotations

import math as _math


def _normalize_key(k: str) -> str:
    return k.strip().lower().replace(" ", "_").replace("-", "_")


def _bm(id, name, unit, system, direction, clinical, optimal, desc,
        aliases=(), critical=(None, None), sex=None, high_action="",
        low_action="", genes=(), rsids=()):
    """Construct one biomarker definition.

    direction: 'high' (higher = worse), 'low' (lower = worse),
               'both' (out either side is bad), 'window' (a target window).
    clinical/optimal: (low, high) tuples; either bound may be None (one-sided).
    sex: optional {'M': {'clinical':(...), 'optimal':(...)},
                   'F': {...}} to override the unisex ranges.
    """
    return {
        "id": id, "name": name, "unit": unit, "system": system,
        "direction": direction, "clinical": clinical, "optimal": optimal,
        "critical": critical, "sex": sex, "desc": desc,
        "aliases": tuple(aliases), "high_action": high_action,
        "low_action": low_action, "genes": tuple(genes), "rsids": tuple(rsids),
    }


_BIOMARKERS: list[dict] = [
    # ---- Lipids & cardiovascular ----
    _bm("total_cholesterol", "Total Cholesterol", "mg/dL", "Lipids & Cardiovascular",
        "high", (None, 200), (150, 199),
        "Sum of all cholesterol; a crude first-pass cardiovascular marker (ApoB/LDL are better).",
        aliases=("total_chol", "cholesterol", "tc"), critical=(None, 300),
        high_action="Focus on LDL/ApoB and the TG:HDL ratio; diet, fiber, exercise.",
        genes=("APOE",), rsids=(("rs429358", "APOE"),)),
    _bm("ldl", "LDL Cholesterol", "mg/dL", "Lipids & Cardiovascular",
        "high", (None, 100), (50, 99),
        "Primary atherogenic ('bad') cholesterol and the main lipid treatment target.",
        aliases=("ldl_c", "ldl_cholesterol"), critical=(None, 190),
        high_action="Reduce saturated fat, add soluble fiber & plant sterols, exercise; discuss statin/ezetimibe if persistently high or with high Lp(a)/ApoB.",
        genes=("LDLR", "PCSK9", "APOB", "APOE"),
        rsids=(("rs429358", "APOE"), ("rs7412", "APOE"))),
    _bm("hdl", "HDL Cholesterol", "mg/dL", "Lipids & Cardiovascular",
        "low", (40, None), (60, None),
        "'Good' cholesterol involved in reverse cholesterol transport.",
        aliases=("hdl_c", "hdl_cholesterol"),
        sex={"M": {"clinical": (40, None), "optimal": (55, None)},
             "F": {"clinical": (50, None), "optimal": (65, None)}},
        low_action="Aerobic exercise, monounsaturated fats, moderate carbohydrate; low HDL often tracks insulin resistance."),
    _bm("triglycerides", "Triglycerides", "mg/dL", "Lipids & Cardiovascular",
        "high", (None, 150), (None, 100),
        "Circulating fat; high levels track insulin resistance and excess refined carbohydrate/alcohol.",
        aliases=("tg", "trigs"), critical=(None, 500),
        high_action="Cut refined carbs/sugar/alcohol; omega-3s; the TG:HDL ratio is a strong insulin-resistance proxy.",
        genes=("APOA5", "LPL", "GCKR")),
    _bm("apob", "Apolipoprotein B", "mg/dL", "Lipids & Cardiovascular",
        "high", (None, 100), (None, 90),
        "Counts every atherogenic particle — the single best lipid predictor of cardiovascular risk.",
        aliases=("apo_b",), critical=(None, 130),
        high_action="The most reliable lipid target; lower with the same measures as LDL. <80 mg/dL is a common secondary-prevention goal.",
        genes=("APOB", "PCSK9")),
    _bm("lp_a", "Lipoprotein(a)", "mg/dL", "Lipids & Cardiovascular",
        "high", (None, 30), (None, 30),
        "A largely genetic, independent cardiovascular & aortic-stenosis risk factor. Measure once in a lifetime.",
        aliases=("lipoprotein_a", "lpa"), critical=(None, 50),
        high_action="Not diet-responsive; if elevated, drive LDL/ApoB especially low and consider earlier cardiology input. Emerging Lp(a)-lowering drugs are in trials.",
        genes=("LPA",), rsids=(("rs10455872", "LPA"), ("rs3798220", "LPA"))),
    _bm("apoa1", "Apolipoprotein A1", "mg/dL", "Lipids & Cardiovascular",
        "low", (120, None), (140, None),
        "The main protein of HDL particles.", aliases=("apo_a1",)),
    # ---- Glycemic & metabolic ----
    _bm("fasting_glucose", "Fasting Glucose", "mg/dL", "Glycemic & Metabolic",
        "high", (70, 99), (70, 90),
        "Blood sugar after an overnight fast. 100–125 = prediabetes, ≥126 = diabetes range.",
        aliases=("glucose", "fpg", "fasting_blood_glucose"), critical=(54, 250),
        high_action="Reduce refined carbohydrate, add resistance training & post-meal walks; recheck with HbA1c and fasting insulin.",
        low_action="Recurrent lows warrant clinical evaluation.",
        genes=("TCF7L2",), rsids=(("rs7903146", "TCF7L2"),)),
    _bm("hba1c", "HbA1c", "%", "Glycemic & Metabolic",
        "high", (None, 5.7), (None, 5.4),
        "3-month average blood sugar. 5.7–6.4 = prediabetes, ≥6.5 = diabetes range.",
        aliases=("a1c", "hemoglobin_a1c"), critical=(None, 9.0),
        high_action="Same levers as glucose; even 5.7–6.0 is worth acting on early.",
        genes=("TCF7L2",), rsids=(("rs7903146", "TCF7L2"),)),
    _bm("fasting_insulin", "Fasting Insulin", "µIU/mL", "Glycemic & Metabolic",
        "high", (2, 25), (2, 6),
        "Rises years before glucose does — an early insulin-resistance signal.",
        aliases=("insulin",),
        high_action="One of the earliest reversible metabolic markers; low-carb/exercise/weight loss lower it."),
    _bm("c_peptide", "C-Peptide", "ng/mL", "Glycemic & Metabolic",
        "both", (0.5, 2.0), (0.8, 1.8),
        "Reflects the pancreas's own insulin output.", aliases=()),
    # ---- Inflammation ----
    _bm("crp", "hs-CRP", "mg/L", "Inflammation",
        "high", (None, 3.0), (None, 1.0),
        "High-sensitivity C-reactive protein — systemic inflammation & cardiovascular risk. <1 low, 1–3 average, >3 high.",
        aliases=("hs_crp", "c_reactive_protein"), critical=(None, 10),
        high_action="If persistently >3 (and no acute infection), pursue sources: visceral fat, poor sleep, periodontal disease, diet.",
        genes=("CRP", "IL6")),
    _bm("homocysteine", "Homocysteine", "µmol/L", "Inflammation",
        "high", (None, 15), (None, 8),
        "An amino acid tied to B-vitamin status, methylation and vascular risk.",
        aliases=("hcy",), critical=(None, 30),
        high_action="Usually responds to B12, folate (methylfolate if MTHFR variant) and B6.",
        genes=("MTHFR",), rsids=(("rs1801133", "MTHFR C677T"),)),
    _bm("esr", "ESR", "mm/hr", "Inflammation", "high", (None, 20), (None, 10),
        "Erythrocyte sedimentation rate — a slow, non-specific inflammation marker.", aliases=()),
    _bm("uric_acid", "Uric Acid", "mg/dL", "Inflammation",
        "high", (3.4, 7.0), (3.4, 5.5),
        "High levels cause gout and track metabolic syndrome & fructose intake.",
        aliases=("urate",), critical=(None, 10),
        high_action="Limit fructose/alcohol/purines; hydrate; genetics (ABCG2) strongly influence handling.",
        genes=("ABCG2", "SLC2A9"), rsids=(("rs2231142", "ABCG2"),)),
    # ---- Liver ----
    _bm("alt", "ALT", "U/L", "Liver", "high", (7, 56), (None, 30),
        "Liver enzyme; the most specific routine marker of hepatocyte stress (esp. fatty liver).",
        aliases=("sgpt",), critical=(None, 200),
        sex={"M": {"clinical": (7, 56), "optimal": (None, 30)},
             "F": {"clinical": (7, 45), "optimal": (None, 25)}},
        high_action="Most common cause is metabolic (fatty liver) or alcohol; weight loss and reducing alcohol usually normalize it."),
    _bm("ast", "AST", "U/L", "Liver", "high", (10, 40), (None, 30),
        "Liver/muscle enzyme; interpreted alongside ALT.", aliases=("sgot",),
        critical=(None, 200)),
    _bm("ggt", "GGT", "U/L", "Liver", "high", (None, 50), (None, 30),
        "Sensitive to alcohol and biliary/oxidative stress; pairs with ALT for fatty liver.",
        aliases=()),
    _bm("alp", "Alkaline Phosphatase", "U/L", "Liver", "both", (44, 147), (44, 120),
        "Liver/bone enzyme.", aliases=("alkaline_phosphatase",)),
    _bm("bilirubin_total", "Total Bilirubin", "mg/dL", "Liver",
        "high", (0.1, 1.2), (0.1, 1.0),
        "Heme breakdown product. Isolated mild elevation is usually benign Gilbert's syndrome (UGT1A1).",
        aliases=("bilirubin", "total_bilirubin"),
        high_action="If isolated (normal ALT/AST) and mild, most often harmless Gilbert's — not liver disease.",
        genes=("UGT1A1",)),
    _bm("albumin", "Albumin", "g/dL", "Liver", "low", (3.5, 5.0), (4.0, 5.0),
        "Main blood protein; low levels reflect poor synthesis/nutrition or inflammation.", aliases=()),
    # ---- Kidney ----
    _bm("creatinine", "Creatinine", "mg/dL", "Kidney", "high", (0.7, 1.3), (0.7, 1.1),
        "Muscle-derived waste cleared by the kidneys; used to estimate filtration (eGFR).",
        aliases=("creat",), critical=(None, 4.0),
        sex={"M": {"clinical": (0.7, 1.3), "optimal": (0.8, 1.1)},
             "F": {"clinical": (0.6, 1.1), "optimal": (0.6, 1.0)}}),
    _bm("bun", "BUN", "mg/dL", "Kidney", "both", (7, 20), (8, 18),
        "Blood urea nitrogen — kidney function and protein/hydration status.",
        aliases=("blood_urea_nitrogen", "urea")),
    _bm("cystatin_c", "Cystatin C", "mg/L", "Kidney", "high", (0.5, 1.0), (0.5, 0.9),
        "A muscle-independent kidney-filtration marker, often more accurate than creatinine.", aliases=()),
    # ---- Thyroid ----
    _bm("tsh", "TSH", "mIU/L", "Thyroid", "window", (0.4, 4.0), (0.5, 2.5),
        "Pituitary signal to the thyroid — the primary screen. High = underactive, low = overactive.",
        aliases=("thyroid_stimulating_hormone",), critical=(0.1, 10),
        high_action="If high with symptoms, check free T4 and TPO antibodies (autoimmune/Hashimoto's).",
        low_action="If low, evaluate for overactive thyroid."),
    _bm("free_t4", "Free T4", "ng/dL", "Thyroid", "window", (0.8, 1.8), (1.0, 1.6),
        "Circulating thyroid hormone (storage form).", aliases=("ft4", "t4_free")),
    _bm("free_t3", "Free T3", "pg/mL", "Thyroid", "window", (2.3, 4.2), (3.0, 4.0),
        "The active thyroid hormone.", aliases=("ft3", "t3_free")),
    _bm("tpo_ab", "TPO Antibodies", "IU/mL", "Thyroid", "high", (None, 34), (None, 9),
        "Thyroid autoantibodies; high = autoimmune thyroiditis (Hashimoto's).",
        aliases=("tpo", "anti_tpo", "thyroid_peroxidase_ab")),
    # ---- Iron status ----
    _bm("ferritin", "Ferritin", "ng/mL", "Iron Status", "both", (30, 400), (50, 150),
        "Iron storage protein. Low = iron deficiency; high = overload (often HFE), inflammation, or fatty liver.",
        aliases=("ferritin_iron",), critical=(None, 1000),
        sex={"M": {"clinical": (30, 400), "optimal": (50, 150)},
             "F": {"clinical": (15, 200), "optimal": (40, 120)}},
        high_action="Persistently high ferritin + high transferrin saturation warrants HFE hemochromatosis work-up; also driven by inflammation/fatty liver/alcohol.",
        low_action="Low ferritin is the earliest sign of iron deficiency — investigate intake and losses.",
        genes=("HFE",), rsids=(("rs1800562", "HFE C282Y"), ("rs1799945", "HFE H63D"))),
    _bm("iron", "Serum Iron", "µg/dL", "Iron Status", "both", (60, 170), (60, 150),
        "Circulating iron; interpret with TIBC and ferritin.", aliases=("serum_iron",)),
    _bm("tibc", "TIBC", "µg/dL", "Iron Status", "window", (250, 450), (250, 400),
        "Total iron-binding capacity; rises in deficiency, falls in overload.",
        aliases=("total_iron_binding_capacity",)),
    _bm("hemoglobin", "Hemoglobin", "g/dL", "Iron Status", "low", (13.5, 17.5), (14, 16),
        "Oxygen-carrying protein; low = anemia.", aliases=("hgb", "hb"),
        sex={"M": {"clinical": (13.5, 17.5), "optimal": (14, 16.5)},
             "F": {"clinical": (12.0, 15.5), "optimal": (12.5, 15)}}),
    _bm("hematocrit", "Hematocrit", "%", "Iron Status", "both", (38.8, 50), (40, 48),
        "Fraction of blood that is red cells.", aliases=("hct",),
        sex={"M": {"clinical": (38.8, 50), "optimal": (40, 48)},
             "F": {"clinical": (34.9, 44.5), "optimal": (37, 43)}}),
    # ---- CBC ----
    _bm("wbc", "White Blood Cells", "K/µL", "Complete Blood Count", "both",
        (3.4, 10.8), (4.0, 8.0),
        "Immune cell count; high with infection/inflammation, low with marrow/immune issues.",
        aliases=("white_blood_cells", "white_blood_cell_count", "leukocytes")),
    _bm("neutrophils", "Neutrophils", "K/µL", "Complete Blood Count", "both",
        (1.5, 8.0), (2.0, 6.0), "First-line bacterial-defense white cells.", aliases=("neut", "anc")),
    _bm("lymphocytes", "Lymphocytes", "K/µL", "Complete Blood Count", "both",
        (1.0, 4.0), (1.3, 3.5), "Adaptive-immunity white cells.", aliases=("lymph",)),
    _bm("platelets", "Platelets", "K/µL", "Complete Blood Count", "both",
        (150, 400), (175, 350), "Clotting cell fragments.", aliases=("plt", "platelet_count")),
    _bm("mcv", "MCV", "fL", "Complete Blood Count", "window", (80, 100), (82, 96),
        "Average red-cell size; low → iron deficiency, high → B12/folate deficiency or alcohol.",
        aliases=("mean_corpuscular_volume",)),
    _bm("rdw", "RDW", "%", "Complete Blood Count", "high", (11.5, 14.5), (11.5, 13.5),
        "Variation in red-cell size; a rising RDW is a broad early-illness/mortality signal.", aliases=()),
    # ---- Electrolytes & minerals ----
    _bm("sodium", "Sodium", "mmol/L", "Electrolytes & Minerals", "window", (135, 145), (137, 143),
        "Key electrolyte; tight regulation.", aliases=("na",), critical=(120, 160)),
    _bm("potassium", "Potassium", "mmol/L", "Electrolytes & Minerals", "window", (3.5, 5.1), (3.8, 4.8),
        "Electrolyte critical to heart rhythm.", aliases=("k",), critical=(2.5, 6.5)),
    _bm("calcium", "Calcium", "mg/dL", "Electrolytes & Minerals", "window", (8.6, 10.3), (9.0, 10.0),
        "Bone/nerve/muscle mineral (interpret with albumin).", aliases=("ca",)),
    _bm("magnesium", "Magnesium", "mg/dL", "Electrolytes & Minerals", "low", (1.7, 2.2), (2.0, 2.2),
        "Cofactor for 300+ enzymes; serum underestimates deficiency.", aliases=("mg", "magnesium_serum"),
        low_action="Common insufficiency; glycinate/citrate forms, leafy greens, nuts, seeds."),
    # ---- Hormones ----
    _bm("testosterone", "Total Testosterone", "ng/dL", "Hormones", "low", (300, 1000), (500, 900),
        "Primary male androgen; also relevant in women at far lower levels.",
        aliases=("total_testosterone", "test"),
        sex={"M": {"clinical": (300, 1000), "optimal": (500, 900)},
             "F": {"clinical": (15, 70), "optimal": (25, 60)}},
        low_action="Confirm on a morning sample; sleep, resistance training, body composition and SHBG all matter."),
    _bm("shbg", "SHBG", "nmol/L", "Hormones", "window", (20, 60), (25, 55),
        "Binds sex hormones; sets how much testosterone is free/active.", aliases=("sex_hormone_binding_globulin",)),
    _bm("estradiol", "Estradiol", "pg/mL", "Hormones", "window", (10, 40), (15, 35),
        "Primary estrogen (ranges here are a male/premenopausal-low reference).",
        aliases=("e2",)),
    _bm("dhea_s", "DHEA-S", "µg/dL", "Hormones", "window", (100, 500), (150, 400),
        "Adrenal androgen precursor; declines with age.", aliases=("dhea_sulfate", "dheas")),
    _bm("igf1", "IGF-1", "ng/mL", "Hormones", "window", (80, 280), (100, 220),
        "Growth-hormone mediator; both high and low carry trade-offs for growth vs longevity.",
        aliases=("igf_1",)),
    _bm("cortisol", "Cortisol (AM)", "µg/dL", "Hormones", "window", (6, 23), (8, 18),
        "Primary stress hormone (morning reference).", aliases=()),
    # ---- Vitamins ----
    _bm("vitamin_d", "Vitamin D (25-OH)", "ng/mL", "Vitamins", "low", (30, 100), (40, 60),
        "Steroid hormone for bone, immunity and mood. <20 deficient, 20–30 insufficient.",
        aliases=("25_oh_d", "25ohd", "vit_d", "vitamin_d_25oh"), critical=(None, 100),
        # the supplement page sets the dose and runs the CYP24A1 safety check (a CYP24A1 result blocks vitamin D); this page must not prescribe
        low_action="See the supplement page: a low 25(OH)D gives a vitamin D3 card there (dosed from your level and BMI when your body size is given, otherwise a fixed guideline range) unless a CYP24A1 result blocks vitamin D; take D3 with a meal containing fat.",
        genes=("GC", "CYP2R1", "VDR"),
        rsids=(("rs2282679", "GC"), ("rs10741657", "CYP2R1"))),
    _bm("vitamin_b12", "Vitamin B12", "pg/mL", "Vitamins", "low", (200, 900), (500, 900),
        "Nerve/blood/methylation vitamin. Low-normal (200–400) can still be symptomatic.",
        aliases=("b12", "cobalamin"),
        low_action="Consider methylcobalamin; check with MMA/homocysteine if symptomatic.",
        genes=("FUT2",), rsids=(("rs602662", "FUT2"),)),
    _bm("folate", "Folate", "ng/mL", "Vitamins", "low", (3.0, 20), (10, 20),
        "B9; works with B12 in methylation and red-cell production.", aliases=("folic_acid", "b9"),
        genes=("MTHFR",), rsids=(("rs1801133", "MTHFR C677T"),)),
    _bm("omega3_index", "Omega-3 Index", "%", "Vitamins", "low", (4, 12), (8, 12),
        "Red-cell EPA+DHA; a strong cardiovascular/longevity marker. <4% high risk, >8% optimal.",
        aliases=("omega_3_index", "o3_index"),
        low_action="Increase oily fish or EPA/DHA supplementation."),
    # ---- Blood pressure & vitals ----
    _bm("systolic_bp", "Systolic BP", "mmHg", "Blood Pressure", "high", (None, 130), (None, 120),
        "Top blood-pressure number. <120 optimal, 120–129 elevated, ≥130 stage-1 hypertension.",
        aliases=("sbp", "systolic"), critical=(None, 180)),
    _bm("diastolic_bp", "Diastolic BP", "mmHg", "Blood Pressure", "high", (None, 80), (None, 80),
        "Bottom blood-pressure number.", aliases=("dbp", "diastolic"), critical=(None, 120)),
    _bm("resting_hr", "Resting Heart Rate", "bpm", "Blood Pressure", "high", (60, 100), (50, 70),
        "Lower (within reason) reflects better cardiovascular fitness.",
        aliases=("heart_rate", "rhr", "resting_heart_rate")),
]


_BM_BY_ID: dict[str, dict] = {b["id"]: b for b in _BIOMARKERS}


_ALIAS_TO_ID: dict[str, str] = {}


for _b in _BIOMARKERS:
    _ALIAS_TO_ID[_b["id"]] = _b["id"]
    for _a in _b["aliases"]:
        _ALIAS_TO_ID[_normalize_key(_a)] = _b["id"]


# Moved from `wellness/bloodwork.py` (2026-11-16) with its registration, which used to run only when that module
# was imported: before the move, code reading this table from `core` alone saw no derived marker.
# ── derived / calculated markers ──────────────────────────────────────────────

# Definitions for the derived markers (ranges/optimal/genes as applicable)
_DERIVED_BMS: list[dict] = [
    _bm("non_hdl", "Non-HDL Cholesterol", "mg/dL", "Lipids & Cardiovascular",
        "high", (None, 130), (None, 100),
        "All atherogenic cholesterol (total − HDL); a better target than LDL alone."),
    _bm("tc_hdl_ratio", "Total:HDL Ratio", "", "Lipids & Cardiovascular",
        "high", (None, 5.0), (None, 3.5),
        "Cardiovascular-risk ratio; lower is better."),
    _bm("tg_hdl_ratio", "Triglyceride:HDL Ratio", "", "Lipids & Cardiovascular",
        "high", (None, 3.0), (None, 1.5),
        "A strong surrogate for insulin resistance and small-dense LDL. >3 is a red flag."),
    _bm("remnant_chol", "Remnant Cholesterol", "mg/dL", "Lipids & Cardiovascular",
        "high", (None, 30), (None, 20),
        "Cholesterol in triglyceride-rich remnant particles; independently atherogenic."),
    _bm("apob_apoa1", "ApoB:ApoA1 Ratio", "", "Lipids & Cardiovascular",
        "high", (None, 0.8), (None, 0.6),
        "One of the strongest single ratios for cardiovascular risk."),
    _bm("homa_ir", "HOMA-IR", "", "Glycemic & Metabolic",
        "high", (None, 2.5), (None, 1.5),
        "Insulin-resistance index from fasting glucose × insulin. <1.5 optimal, >2.5 resistant."),
    _bm("transferrin_sat", "Transferrin Saturation", "%", "Iron Status",
        "both", (20, 45), (25, 40),
        "Iron / TIBC. >45% (esp. with high ferritin) suggests iron overload / HFE hemochromatosis.",
        aliases=("transferrin_saturation", "tsat", "iron_saturation",
                 "percent_saturation", "tf_sat"),
        genes=("HFE",), rsids=(("rs1800562", "HFE C282Y"),)),
    _bm("nlr", "Neutrophil:Lymphocyte Ratio", "", "Complete Blood Count",
        "high", (None, 3.0), (None, 2.0),
        "A simple systemic-inflammation & stress index; rising values track worse outcomes."),
    _bm("map", "Mean Arterial Pressure", "mmHg", "Blood Pressure",
        "high", (70, 100), (70, 92),
        "Average arterial pressure across the cardiac cycle."),
    _bm("bun_creatinine_ratio", "BUN:Creatinine Ratio", "", "Kidney",
        "window", (10, 20), (10, 16), "Helps distinguish dehydration from kidney causes."),
    _bm("egfr", "eGFR (CKD-EPI)", "mL/min/1.73m²", "Kidney",
        "low", (90, None), (90, None),
        "Estimated kidney filtration. ≥90 normal; 60–89 mildly reduced; <60 flags CKD.",
        low_action="A single low value can reflect hydration/muscle; recheck and consider cystatin C."),
    _bm("free_testosterone", "Free Testosterone (est.)", "ng/dL", "Hormones",
        "low", (5, 25), (9, 25),
        "Bioavailable testosterone estimated from total T and SHBG (approximate)."),
    _bm("fib4", "FIB-4 (liver fibrosis)", "", "Liver",
        "high", (None, 1.3), (None, 1.0),
        "Non-invasive liver-fibrosis index. <1.3 low risk; >2.67 advanced-fibrosis concern."),
]

# A derived marker a lab may also REPORT directly (transferrin saturation is
# printed on most iron panels): its aliases resolve to the derived id, and a
# measured value is kept over the ratio (compute_derived_markers).
for _b in _DERIVED_BMS:
    for _a in _b["aliases"]:
        _ALIAS_TO_ID.setdefault(_normalize_key(_a), _b["id"])
    if _b["aliases"]:
        _ALIAS_TO_ID.setdefault(_b["id"], _b["id"])
for _b in _DERIVED_BMS:
    _BM_BY_ID[_b["id"]] = _b


def _ranges_for(bm: dict, sex: str | None) -> tuple[tuple, tuple]:
    if sex and bm.get("sex") and sex in bm["sex"]:
        s = bm["sex"][sex]
        return s.get("clinical", bm["clinical"]), s.get("optimal", bm["optimal"])
    return bm["clinical"], bm["optimal"]


def compute_derived_markers(vals: dict[str, float], meta: dict) -> dict[str, float]:
    """Compute ratios and formula-based markers from whatever inputs exist.

    ``vals`` is keyed by canonical biomarker id. Returns a dict of derived
    canonical ids → value (only those computable from present inputs)."""
    d: dict[str, float] = {}
    g = vals.get
    sex = (meta.get("sex") or "").upper()[:1]
    age = meta.get("age")

    tc, hdl, ldl, tg = g("total_cholesterol"), g("hdl"), g("ldl"), g("triglycerides")
    if tc is not None and hdl is not None:
        d["non_hdl"] = round(tc - hdl, 1)
        if hdl:
            d["tc_hdl_ratio"] = round(tc / hdl, 2)
    if tg is not None and hdl:
        d["tg_hdl_ratio"] = round(tg / hdl, 2)
    if tc is not None and ldl is not None and hdl is not None:
        d["remnant_chol"] = round(tc - ldl - hdl, 1)
    apob, apoa1 = g("apob"), g("apoa1")
    if apob is not None and apoa1:
        d["apob_apoa1"] = round(apob / apoa1, 2)

    glu, ins = g("fasting_glucose"), g("fasting_insulin")
    if glu is not None and ins is not None:
        d["homa_ir"] = round(glu * ins / 405.0, 2)

    iron, tibc = g("iron"), g("tibc")
    # a lab-REPORTED saturation is a measurement and wins over the ratio
    if iron is not None and tibc and g("transferrin_sat") is None:
        d["transferrin_sat"] = round(100 * iron / tibc, 1)

    neut, lymph = g("neutrophils"), g("lymphocytes")
    if neut is not None and lymph:
        d["nlr"] = round(neut / lymph, 2)

    sbp, dbp = g("systolic_bp"), g("diastolic_bp")
    if sbp is not None and dbp is not None:
        d["map"] = round(dbp + (sbp - dbp) / 3.0, 0)

    bun, creat = g("bun"), g("creatinine")
    if bun is not None and creat:
        d["bun_creatinine_ratio"] = round(bun / creat, 1)

    # eGFR (CKD-EPI 2021, race-free) — needs creatinine + age + sex
    if creat and age and sex in ("M", "F"):
        k = 0.7 if sex == "F" else 0.9
        a = -0.241 if sex == "F" else -0.302
        sex_f = 1.012 if sex == "F" else 1.0
        egfr = (142 * (min(creat / k, 1) ** a) * (max(creat / k, 1) ** -1.200)
                * (0.9938 ** age) * sex_f)
        d["egfr"] = round(egfr, 0)

    # Free testosterone estimate — total T (ng/dL) + SHBG (nmol/L).
    # Coarse free-fraction proxy (monotonically decreasing in SHBG); the report
    # labels this 'est.' and it is not the full Vermeulen equation.
    tt, shbg = g("testosterone"), g("shbg")
    if tt is not None and shbg:
        # Free fraction ~1–3% of total, declining as SHBG rises. This keeps the
        # estimate in the physiological ng/dL range (labeled 'est.').
        ft_frac = 0.025 * (40.0 / (shbg + 40.0))
        d["free_testosterone"] = round(tt * ft_frac, 1)

    # FIB-4 liver fibrosis — age + AST + ALT + platelets
    ast, alt, plt = g("ast"), g("alt"), g("platelets")
    if age and ast is not None and alt and plt:
        d["fib4"] = round((age * ast) / (plt * _math.sqrt(alt)), 2)

    return d


def classify_clinical(value: float, bm: dict, sex: str | None = None) -> str:
    """Return a status key for a value against a biomarker's ranges."""
    (clo, chi), (olo, ohi) = _ranges_for(bm, sex)
    crit_lo, crit_hi = bm.get("critical", (None, None))

    if crit_hi is not None and value >= crit_hi:
        return "critical_high"
    if crit_lo is not None and value <= crit_lo:
        return "critical_low"
    # outside clinical range → high / low
    if chi is not None and value > chi:
        return "high"
    if clo is not None and value < clo:
        return "low"
    # inside clinical range: optimal vs borderline
    in_opt = True
    if olo is not None and value < olo:
        in_opt = False
    if ohi is not None and value > ohi:
        in_opt = False
    if in_opt:
        return "optimal"
    # inside clinical but outside optimal
    return "borderline"
