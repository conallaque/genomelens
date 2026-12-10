# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The report's variant categories, in display order, and the category map of tier-1 results.

Layer: L0 foundation. Moved verbatim from `analyze.py` (restructure Phase 6).
"""
from collections import defaultdict


CATEGORY_ORDER = [
    "Hereditary Conditions",
    "Cardiovascular",
    "Cancer Risk",
    "Alzheimer's/Neurological",
    "Neurological",
    "Blood Clotting",
    "Diabetes",
    "Iron Metabolism",
    "Drug Metabolism/Pharmacogenomics",
    "Stimulant & Medication Response",
    "Methylation & Folate",
    "Diet & Nutrition",
    "Athletic Performance",
    "Dopamine & Mental Health",
    "Testosterone & Hormones",
    "Male Fertility & Sperm",
    "Reproductive Health",
    "Detoxification",
    "Heavy Metal & Environmental Toxin Response",
    "Inflammation",
    "Autoimmune & HLA",
    "Sleep",
    "Skin & Aging",
    "Eye Health",
    "Immune System",
    "Respiratory",
    "Gastrointestinal",
    "Musculoskeletal",
    "Kidney",
    "Dental & Oral",
    "Longevity",
    "Wellness",
    "Ancestry Informative Markers",
]


def build_category_map(tier1_results: list[dict]) -> dict[str, list[dict]]:
    """Group results by category, expanding each result into every category
    listed in its cross_references. Cross-referenced entries are shallow
    copies with summary replaced by the cross-ref implication and an
    is_cross_ref flag set so the renderer can label them.
    """
    by_cat: dict[str, list[dict]] = defaultdict(list)
    for r in tier1_results:
        by_cat[r["category"]].append(r)
        for xref in r.get("cross_references", []) or []:
            xcat = xref.get("category")
            if not xcat:
                continue
            shadow = dict(r)
            shadow["summary"] = xref.get("implication", r["summary"])
            shadow["is_cross_ref"] = True
            shadow["primary_category"] = r["category"]
            by_cat[xcat].append(shadow)
    return by_cat
