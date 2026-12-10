# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The supplement dashboard renderer (wellness/supplement_dashboard.py) on SYNTHETIC results only -- NOT A REAL PERSON.

Every result below is hand-built to the supp-v3/SCHEMA.md contract (or produced by build_supplement_stack from a
synthetic genotype frame); no genome, lab file or run output is read. The contract tests at the bottom re-run the
assertions the old page carried (tests/unit/test_supplements.py, test_supplement_wgs_coverage_language.py,
test_supplement_safety.py, test_supplement_lab_rules.py) against this renderer, so switching
render_supplements_html over to it cannot silently drop one.
"""
from __future__ import annotations

import copy
import json
import re

import pandas as pd
import pytest

from wellness import supplement_dashboard as D

GENO_LABEL = "Genotype association only: no genotype-guided supplement trial"
LAB_LABEL = "Measured deficiency in your bloodwork, at a cited guideline's dose"
CATALOG_COST = "GenomeLens catalog retail estimate (default assumption, not sourced)"
CATALOG_DOSE = "GenomeLens catalog dose (as before 2026-10-09); not set by a genotype-guided trial"
BANNED_ON_WGS = ("chip gap", "chip gaps", "not tested on this chip", "not on your chip")


# ── synthetic results ────────────────────────────────────────────────────────────────────────────────────────────────

def _geno(pid, name, tier, cost, slot, category, nutrients=(), dose="", family="", rule_id="", test=None, marker=None,
          interactions="", snps=()):
    return {
        "name": name, "dose": dose, "timing": slot.replace("_", " "), "form": "synthetic form", "category": category, "tier": tier,
        "reasoning": f"SYNTHETIC genotype reading for {name}. Evidence tier: association only; no genotype-guided supplement trial.",
        "snps": list(snps), "monthly_cost_usd": cost,
        "interactions": (interactions + " " if interactions else "") + "Sources: Synthetic A et al. Fixture J 2020. PMID 10000001.",
        "rule_id": rule_id or pid, "product_id": pid, "family": family or pid, "basis": "genotype_association",
        "evidence_tier": "association_only", "genotype_guided_trial": None, "decision": "genotype_suggested",
        "sources": [{"pmid": "10000001", "citation": "Synthetic A et al. Fixture J 2020."}],
        "basis_label": GENO_LABEL, "dose_basis": CATALOG_DOSE, "cost_basis": CATALOG_COST,
        "nutrients": [dict(n) for n in nutrients], "timing_slot": slot,
        "lab_confirmation": ({"marker": marker, "test": test, "state": "not_measured", "text": f"Confirm with {test}."} if marker
                             else {"marker": None, "test": test or "no validated test", "state": "no_test",
                                   "text": f"Confirming test: {test or 'no validated test'}."}),
    }


def _lab(pid, name, cost, slot, nutrients, family, test, value, unit, below):
    return {
        "name": name, "dose": "1,500-2,000 IU (37.5-50 mcg) daily" if family == "vitamin_d" else "1,000 mcg daily by mouth",
        "timing": slot.replace("_", " "), "form": "synthetic form", "category": "Vitamins & Minerals", "tier": "recommended",
        "reasoning": f"SYNTHETIC: measured {test} is {value} {unit} (threshold {below}).", "snps": [], "monthly_cost_usd": cost,
        "interactions": "Sources: Synthetic guideline B. Fixture Guideline 2011. PMID 10000002.", "rule_id": f"lab_{family}",
        "family": family, "basis": "measured_lab", "evidence_tier": "measured_deficiency", "decision": "recommended_by_measurement",
        "sources": [{"pmid": "10000002", "citation": "Synthetic guideline B. Fixture Guideline 2011."}],
        "measured": {"value": value, "unit": unit}, "safety_layer": False, "product_id": pid, "basis_label": LAB_LABEL,
        "dose_basis": "Dose from the cited guideline for a measured deficiency (a clinician may choose a repletion regimen)",
        "cost_basis": "GenomeLens catalog retail estimate for this product family (default assumption, not sourced)",
        "nutrients": [dict(n) for n in nutrients], "timing_slot": slot,
        "lab_confirmation": {"marker": family, "test": test, "state": "low",
                             "text": f"Measured {value} {unit}: below {below}. Re-measure after about 3 months."},
    }


def _products() -> list[dict]:
    return [
        _lab("lab_vitamin_d3", "Vitamin D3 (cholecalciferol) for a measured low 25(OH)D", 12, "with_largest_meal",
             [{"nutrient": "vitamin_d", "unit": "IU", "low": 1500, "high": 2000}], "vitamin_d", "25(OH)D", 14, "ng/mL", 20),
        _lab("lab_b12_oral", "Vitamin B12 (oral) for a measured low B12", 10, "morning",
             [{"nutrient": "vitamin_b12", "unit": "mcg", "low": 1000, "high": 1000}], "b12", "serum B12", 150, "pg/mL", 200),
        _geno("magnesium_glycinate", "Magnesium Glycinate", "essential", 14, "bedtime", "Neuro & Mood",
              [{"nutrient": "magnesium_supplemental", "unit": "mg", "low": 300, "high": 400}], dose="300-400 mg elemental",
              family="magnesium", rule_id="comt", interactions="Separate from quinolone antibiotics and bisphosphonates.",
              snps=["rs4680 (COMT Val158Met) AA — Met/Met"]),
        _geno("epa_dha", "EPA/DHA (fish or algal oil)", "essential", 22, "with_largest_meal", "Inflammation & Recovery",
              [{"nutrient": "epa_dha", "unit": "g", "low": 2, "high": 2}], dose="2 g EPA+DHA", family="omega3", rule_id="fads1",
              test="omega-3 index", marker="omega3_index", interactions="Mild anticoagulant; check with a physician if on warfarin.",
              snps=["rs174547 (FADS1) TT — T-allele dose 2"]),
        _geno("zinc_picolinate", "Zinc Picolinate", "optional", 7, "evening", "Hormones & Endocrine",
              [{"nutrient": "zinc", "unit": "mg", "low": 15, "high": 15}], dose="15 mg", family="zinc", rule_id="shbg",
              snps=["rs1799941 (SHBG) AG"]),
        _geno("curcumin", "Curcumin (with piperine or phytosome)", "recommended", 20, "with_largest_meal", "Inflammation & Recovery",
              [{"nutrient": "curcuminoids", "unit": "mg", "low": 500, "high": 1000}], dose="500-1000 mg curcuminoids",
              rule_id="il6", interactions="Mild antiplatelet; pause 1 week before surgery.", snps=["rs1800795 (IL6) GG"]),
        _geno("nac", "N-Acetyl Cysteine (NAC)", "recommended", 15, "empty_stomach_morning", "Detox & Antioxidants",
              [{"nutrient": "nac", "unit": "mg", "low": 600, "high": 1200}], dose="600-1200 mg", rule_id="glutathione",
              snps=["rs1695 (GSTP1) AG"]),
        _geno("iron_bisglycinate", "Gentle Iron (bisglycinate)", "optional", 8, "empty_stomach_morning", "Vitamins & Minerals",
              [{"nutrient": "iron", "unit": "mg", "low": 18, "high": 25}], dose="18-25 mg elemental", family="iron",
              rule_id="tmprss6", test="ferritin", marker="ferritin", snps=["rs855791 (TMPRSS6) dose 1"]),
    ]


def _intelligence() -> dict:
    return {
        "status": "ok",
        "upper_limits": [
            {"nutrient": "vitamin_d", "unit": "IU", "stack_low": 1500, "stack_high": 2000, "ul": 4000, "status": "ok",
             "pct_of_ul": 50.0, "source": {"citation": "Synthetic ODS fact sheet (vitamin D)", "url": "https://example.invalid/vitd"},
             "products": ["Vitamin D3 (cholecalciferol) for a measured low 25(OH)D"]},
            {"nutrient": "magnesium_supplemental", "unit": "mg", "stack_low": 300, "stack_high": 400, "ul": 350, "status": "over",
             "pct_of_ul": 114.3, "source": "Synthetic ODS fact sheet (magnesium)", "products": ["Magnesium Glycinate"],
             "note": "The UL covers supplemental magnesium only, not food."},
            {"nutrient": "zinc", "unit": "mg", "stack_low": 15, "stack_high": 15, "ul": 40, "status": "ok", "pct_of_ul": 37.5,
             "source": "Synthetic ODS fact sheet (zinc)", "products": ["Zinc Picolinate"]},
            {"nutrient": "iron", "unit": "mg", "stack_low": 18, "stack_high": 25, "ul": 45, "status": "ok",
             "source": "Synthetic ODS fact sheet (iron)", "products": ["Gentle Iron (bisglycinate)"]},
            {"nutrient": "vitamin_b12", "unit": "mcg", "stack_low": 1000, "stack_high": 1000, "ul": None, "status": "no_ul",
             "source": "Synthetic ODS fact sheet (B12)", "products": ["Vitamin B12 (oral) for a measured low B12"]},
        ],
        "schedule": {
            "slots": [
                {"slot": "empty_stomach_morning", "label": "Empty stomach, on waking", "time": "06:30",
                 "items": [{"name": "Gentle Iron (bisglycinate)", "dose": "18-25 mg elemental"},
                           {"name": "N-Acetyl Cysteine (NAC)", "dose": "600-1200 mg"}]},
                {"slot": "morning", "label": "Morning", "time": "07:30",
                 "items": [{"name": "Vitamin B12 (oral) for a measured low B12", "dose": "1,000 mcg"}]},
                {"slot": "with_largest_meal", "label": "With the largest meal", "time": "18:30",
                 "items": [{"name": "Vitamin D3 (cholecalciferol) for a measured low 25(OH)D", "dose": "2,000 IU"},
                           {"name": "EPA/DHA (fish or algal oil)", "dose": "2 g"},
                           {"name": "Curcumin (with piperine or phytosome)", "dose": "500-1000 mg"}]},
                {"slot": "evening", "label": "Evening", "time": "20:30", "items": [{"name": "Zinc Picolinate", "dose": "15 mg"}]},
                {"slot": "bedtime", "label": "Bedtime", "time": "22:30", "items": [{"name": "Magnesium Glycinate", "dose": "300-400 mg"}]},
            ],
            "separations": [
                {"a": "Gentle Iron (bisglycinate)", "b": "Zinc Picolinate", "hours": 2, "text": "keep iron and zinc 2 h apart",
                 "source": "Synthetic ODS fact sheet (iron)"},
                {"a": "Gentle Iron (bisglycinate)", "b": "Magnesium Glycinate", "hours": 2, "text": "minerals compete for absorption"},
            ],
            "notes": ["SYNTHETIC: clock times are defaults."],
        },
        "drug_interactions": [
            {"product": "EPA/DHA (fish or algal oil)", "product_id": "epa_dha", "drug": "warfarin", "drug_class": "Anticoagulants",
             "severity": "high", "text": "Additive bleeding effect.", "action": "Ask the prescriber before starting.",
             "source": "Synthetic interaction monograph"},
            {"product": "Curcumin (with piperine or phytosome)", "product_id": "curcumin", "drug": "warfarin",
             "drug_class": "Anticoagulants", "severity": "moderate", "text": "Antiplatelet effect; INR may rise."},
        ],
        "class_watchlist": [
            {"product_id": "epa_dha", "drug_class": "Anticoagulants", "severity": "moderate", "text": "Bleeding risk adds.",
             "examples": ["warfarin", "apixaban"]},
            {"product_id": "curcumin", "drug_class": "Anticoagulants", "severity": "moderate", "text": "Antiplatelet effect."},
            {"product_id": "curcumin", "drug_class": "Calcineurin inhibitors", "severity": "moderate", "text": "Tacrolimus levels may rise."},
            {"product_id": "magnesium_glycinate", "drug_class": "Quinolone antibiotics", "severity": "moderate",
             "text": "Chelation: separate by 2 h."},
            {"product_id": "magnesium_glycinate", "drug_class": "Bisphosphonates", "severity": "moderate", "text": "Separate by 2 h."},
            {"product_id": "zinc_picolinate", "drug_class": "Quinolone antibiotics", "severity": "moderate", "text": "Chelation."},
            {"product_id": "iron_bisglycinate", "drug_class": "Levothyroxine", "severity": "moderate", "text": "Separate by 4 h."},
            {"product_id": "nac", "drug_class": "Nitrates", "severity": "low", "text": "May blunt nitroglycerin response."},
            {"product_id": "lab_vitamin_d3", "drug_class": "Thiazide diuretics", "severity": "low", "text": "Hypercalcemia risk."},
        ],
        "nutrient_interactions": [
            {"a": "Zinc", "b": "Copper", "kind": "competes", "text": "Long-term zinc lowers copper."},
            {"a": "Vitamin D", "b": "Magnesium", "kind": "supports", "text": "Magnesium is needed to activate vitamin D."},
        ],
        "pgx_flags": [{"gene": "CYP2C9", "phenotype": "intermediate metabolizer", "product": "EPA/DHA (fish or algal oil)",
                       "severity": "moderate", "text": "SYNTHETIC: relevant only if warfarin is taken."}],
        "retest_plan": [
            {"test": "25(OH)D", "marker": "vitamin_d", "interval_weeks": 12, "why": "Confirm repletion.",
             "products": ["Vitamin D3 (cholecalciferol) for a measured low 25(OH)D"]},
            {"test": "ferritin", "when": "before starting", "why": "Iron only if ferritin is low.", "products": ["Gentle Iron (bisglycinate)"]},
        ],
        "daily_pill_load": 11,
        "cost_per_day_usd": 3.55,
        "notes": ["SYNTHETIC intelligence for the renderer tests."],
    }


def _safety() -> dict:
    return {"CYP24A1": {"state": "not_triggered", "why": "SYNTHETIC: no pathogenic CYP24A1 call."},
            "HFE": {"state": "refused", "why": "SYNTHETIC: HFE was not assessed."},
            "G6PD": {"state": "not_triggered", "why": "SYNTHETIC: no deficiency genotype."},
            "BTD": {"state": "refused", "why": "SYNTHETIC: BTD was not assessed."}}


def _tiers(products: list[dict]) -> dict:
    tiers = {t: [] for t in ("essential", "recommended", "optional", "indicated", "avoid", "caution", "informational", "chip_gap")}
    for p in products:
        tiers[p["tier"]].append(p)
    return tiers


def full_mock() -> dict:
    """8 products across both bases, stack_summary and intelligence: the page every section renders from."""
    products = _products()
    tiers = _tiers(products)
    tiers["caution"] = [{"name": "CAUTION: high-dose biotin interferes with some lab tests", "dose": "—", "timing": "—", "form": "—",
                         "category": "Safety (whole-gene)", "tier": "caution", "reasoning": "SYNTHETIC caution reasoning.",
                         "snps": ["BTD c.1330G>C (synthetic)"], "monthly_cost_usd": 0, "interactions": "", "decision": "caution",
                         "evidence_tier": "guideline", "gene": "BTD", "safety_layer": True,
                         "sources": [{"citation": "Synthetic FDA page", "url": "https://example.invalid/fda"}]}]
    tiers["informational"] = [{"name": "VDR FokI/TaqI: genotype note", "dose": "—", "timing": "—", "form": "—",
                               "category": "Vitamins & Minerals", "tier": "informational",
                               "reasoning": "SYNTHETIC VDR note.", "snps": ["rs2228570 (VDR FokI) AG"], "monthly_cost_usd": 0,
                               "interactions": "Sources: Synthetic C. PMID 10000003.", "rule_id": "vdr",
                               "evidence_tier": "no_established_association", "decision": "informational"}]
    monthly = sum(p["monthly_cost_usd"] for p in products)
    lab_n = sum(1 for p in products if p["basis"] == "measured_lab")
    lab_usd = sum(p["monthly_cost_usd"] for p in products if p["basis"] == "measured_lab")
    return {
        "status": "ok", "assay": "wgs", "tiers": tiers, "avoid": tiers["avoid"], "caution": tiers["caution"],
        "indicated": tiers["indicated"], "informational": tiers["informational"], "chip_gaps": [], "safety": _safety(),
        "safety_blocks": [], "removed_by_safety": [],
        "rule_evidence": {"vdr": {"genes": "VDR FokI (rs2228570), TaqI (rs731236)", "evidence_tier": "no_established_association",
                                  "note": "SYNTHETIC note.", "former": "synthetic former product",
                                  "sources": [{"pmid": "10000003", "citation": "Synthetic C."}]}},
        "bloodwork_notes": ["SYNTHETIC bloodwork note."],
        "lab_status": [{"rule": "vitamin_d", "marker": "vitamin_d", "state": "low", "value": 14.0, "unit": "ng/mL", "threshold": 20.0},
                       {"rule": "vitamin_b12", "marker": "vitamin_b12", "state": "low", "value": 150.0, "unit": "pg/mL", "threshold": 200.0},
                       {"rule": "ferritin", "marker": "ferritin", "state": "high", "value": 520.0, "unit": "ng/mL", "threshold": 30.0,
                        "upper": 400.0},
                       {"rule": "folate", "marker": "folate", "state": "not_measured"}],
        "genetic_suggestions": [{"rule_id": "vdr", "genes": "VDR FokI (rs2228570), TaqI (rs731236)",
                                 "your_file": "rs2228570: AG; rs731236: not read by this file", "carried": "some loci not read",
                                 "would_suggest": "a note only (no product)", "evidence_tier": "no_established_association",
                                 "confirm_with": "25(OH)D", "lab_result": "measured 14 ng/mL: LOW", "status": "association only: no product"}],
        "n_supplements": len(products), "n_essential": len(tiers["essential"]), "n_recommended": len(tiers["recommended"]),
        "n_optional": len(tiers["optional"]), "n_avoid": 0, "n_caution": 1, "n_indicated": 0, "n_informational": 1,
        "n_safety_refused": 2, "n_chip_gaps": 0, "total_estimated_cost_usd_monthly": monthly,
        "notes": "SYNTHETIC result for the dashboard renderer tests. Not a real person.",
        "stack_summary": {"n_items": len(products), "monthly_total_usd": monthly,
                          "by_basis": {"measured_lab": {"n": lab_n, "monthly_usd": lab_usd},
                                       "genotype_association": {"n": len(products) - lab_n, "monthly_usd": monthly - lab_usd}},
                          "cost_basis_note": "GenomeLens catalog retail estimates (default assumptions, not sourced)"},
        "intelligence": _intelligence(),
    }


def empty_mock() -> dict:
    """status ok, zero products (a normal genome with normal labs before v3)."""
    m = full_mock()
    for t in ("essential", "recommended", "optional", "caution", "informational"):
        m["tiers"][t] = []
    m.update(caution=[], informational=[], n_supplements=0, n_essential=0, n_recommended=0, n_optional=0,
             total_estimated_cost_usd_monthly=0,
             stack_summary={"n_items": 0, "monthly_total_usd": 0, "by_basis": {}, "cost_basis_note": ""},
             intelligence={"status": "ok", "upper_limits": [], "schedule": {"slots": [], "separations": [], "notes": []},
                           "drug_interactions": [], "class_watchlist": [], "nutrient_interactions": [], "pgx_flags": [],
                           "retest_plan": [], "daily_pill_load": 0, "cost_per_day_usd": 0.0})
    return m


def no_data_mock() -> dict:
    return {"status": "no_data", "tiers": {}, "n_supplements": 0, "total_estimated_cost_usd_monthly": 0}


def old_shape_mock() -> dict:
    """Cards without any v3 field, no stack_summary, no intelligence (a pre-v3 result)."""
    m = full_mock()
    for t in ("essential", "recommended", "optional"):
        m["tiers"][t] = [{k: v for k, v in c.items() if k in ("name", "dose", "timing", "form", "category", "tier", "reasoning",
                                                               "snps", "monthly_cost_usd", "interactions")} for c in m["tiers"][t]]
    m.pop("stack_summary")
    m.pop("intelligence")
    return m


def malformed_mock() -> dict:
    """Wrong types everywhere a renderer could trip: lists for dicts, strings for numbers, None for lists."""
    m = full_mock()
    m["stack_summary"] = {"n_items": "eight", "monthly_total_usd": "lots", "by_basis": ["not", "a", "dict"], "cost_basis_note": None}
    m["intelligence"] = {"status": "ok", "upper_limits": {"vitamin_d": {"stack_high": "2,000", "ul": "4000"}, "iron": "junk"},
                         "schedule": ["morning", {"slot": "bedtime", "time": 99999, "items": "Magnesium"}, None],
                         "drug_interactions": {"interactions": [None, "warfarin + fish oil", {"severity": 7}]},
                         "class_watchlist": {"epa_dha": ["Anticoagulants", {"class": "NSAIDs", "severity": None}]},
                         "nutrient_interactions": "not a list", "pgx_flags": {"CYP2C9": "a string flag"},
                         "retest_plan": [{"interval_weeks": "twelve"}, 5], "daily_pill_load": {"total": "11"},
                         "cost_per_day_usd": float("nan")}
    m["tiers"]["essential"][0]["nutrients"] = [{"nutrient": None, "low": "x"}, "junk"]
    m["tiers"]["essential"][0]["lab_confirmation"] = ["not", "a", "dict"]
    m["tiers"]["recommended"].append(None)
    m["safety"] = {"HFE": None, "G6PD": "refused"}
    m["lab_status"] = [{"state": "low"}, None, {"marker": "x", "state": "weird_new_state", "value": "1.5"}]
    m["genetic_suggestions"] = [None, {}]
    m["rule_evidence"] = {"x": None}
    m["chip_gaps"] = "not a list"
    return m


def escaping_mock() -> dict:
    m = full_mock()
    bad = '<script>alert("x")</script> & <img src=x onerror=alert(1)>'
    m["tiers"]["essential"][0]["name"] = bad
    m["tiers"]["essential"][0]["basis_label"] = 'Label with "quotes" & <b>tags</b>'
    m["tiers"]["essential"][0]["category"] = '"><script>alert(2)</script>'
    m["notes"] = "</script><script>alert(3)</script>"
    m["intelligence"]["schedule"]["slots"][0]["items"][0]["name"] = "<script>alert(4)</script>"
    return m


MOCKS = {"full": full_mock, "empty": empty_mock, "no_data": no_data_mock, "old_shape": old_shape_mock,
         "malformed": malformed_mock, "escaping": escaping_mock}


# ── helpers ──────────────────────────────────────────────────────────────────────────────────────────────────────────

_RESOURCE = [
    re.compile(r"<script\b[^>]*\bsrc\s*=", re.I),
    re.compile(r"<link\b[^>]*\bhref\s*=", re.I),
    re.compile(r"\burl\(\s*['\"]?\s*(?!data:)[^)\s]", re.I),
    re.compile(r"@import", re.I),
    re.compile(r"\b(?:src|srcset|poster|data|action|formaction|background)\s*=\s*['\"]?\s*(?:https?:)?//", re.I),
    re.compile(r"<(?:iframe|object|embed|img|video|audio|source|base)\b", re.I),
]


def _resource_loads(page: str) -> list[str]:
    return [p.pattern for p in _RESOURCE if p.search(page)]


def _strip_scripts(page: str) -> str:
    return re.sub(r"<script\b.*?</script>", "", page, flags=re.S | re.I)


def _text(fragment: str) -> str:
    """Rough visible text: tags removed (attributes such as title= do not count)."""
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", fragment))


# ── self-contained, no network ───────────────────────────────────────────────────────────────────────────────────────

@pytest.mark.parametrize("name", list(MOCKS))
def test_page_and_section_load_no_external_resource(name):
    page = D.render_dashboard_html(MOCKS[name](), "synthetic.vcf")
    sec = D.render_report_section(MOCKS[name]())
    assert _resource_loads(page) == [] and _resource_loads(sec) == []
    assert "default-src 'none'" in page                                  # the CSP forbids any fetch even if one slipped in
    assert page.count("<script>") == 1 and "<script src" not in page.lower()


def test_source_urls_are_printed_as_text_never_linked():
    page = D.render_dashboard_html(full_mock())
    assert "https://example.invalid/fda" in page                          # the source stays visible ...
    assert 'href="https://' not in page and "href='https://" not in page  # ... but is never a link


def test_inline_svg_carries_no_namespace_url():
    page = D.render_dashboard_html(full_mock())
    assert "<svg" in page and "xmlns" not in page


# ── labels, escaping, sections ───────────────────────────────────────────────────────────────────────────────────────

def test_every_product_card_shows_its_basis_label_and_cost_basis_in_the_card():
    m = full_mock()
    page = D.render_dashboard_html(m)
    cards = re.findall(r'<article class="sp-card sp-(?:essential|recommended|optional) sx-card sx-prod".*?</article>', page, re.S)
    products = [c for t in ("essential", "recommended", "optional") for c in m["tiers"][t]]
    assert len(cards) == len(products) == 8
    for c in products:
        card = next(x for x in cards if f">{c['name']}</h4>" in x)
        for field in ("basis_label", "cost_basis", "dose_basis"):
            assert D._t(c[field]) in card, (c["name"], field)
        assert ("Measured lab" if c["basis"] == "measured_lab" else "Genotype association") in card
        assert "Evidence: " in card and "Lab: " in card


def test_required_labels_survive_with_javascript_disabled():
    page = _strip_scripts(D.render_dashboard_html(full_mock()))
    assert GENO_LABEL in page and LAB_LABEL in page and CATALOG_COST in page and CATALOG_DOSE in page
    for sid in ("sx-overview", "sx-safety", "sx-products", "sx-schedule", "sx-limits", "sx-interactions", "sx-retest",
                "sx-labs", "sx-genetic", "sx-evidence"):
        assert f'id="{sid}"' in page, sid
    # controls that need the script stay hidden until it runs
    assert re.search(r'class="sx-filters" data-sx-js hidden', page)
    assert re.search(r'class="sx-copy" data-sx-js hidden', page)
    assert re.search(r'id="sx-theme" class="sx-theme" data-sx-js hidden', page)
    # ... and no author display rule (.sx-filters{display:flex}) can override the hidden attribute
    assert "[hidden]{display:none!important}" in page


def test_strings_from_the_result_are_escaped_in_text_and_attributes():
    page = D.render_dashboard_html(escaping_mock())
    sec = D.render_report_section(escaping_mock())
    for out in (page, sec):
        assert "<script>alert" not in out and "<img src=x" not in out and "</script><script>" not in out
        assert "&lt;script&gt;alert(&quot;x&quot;)&lt;/script&gt;" in out or "&lt;script&gt;alert(\"x\")&lt;/script&gt;" in out
    assert 'data-category="&quot;&gt;&lt;script&gt;alert(2)&lt;/script&gt;"' in page
    assert "Label with \"quotes\" &amp; &lt;b&gt;tags&lt;/b&gt;" in page   # text nodes keep quotes literal (old _esc parity)
    assert page.count("<script>") == 1


def test_report_section_is_a_scoped_section_that_links_to_the_page():
    sec = D.render_report_section(full_mock())
    assert sec.startswith('<section class="sx-rs"') and sec.endswith("</section>")
    assert 'href="supplements.html"' in sec and "<html" not in sec and "<head" not in sec and "<script" not in sec
    css = re.search(r"<style>(.*?)</style>", sec, re.S).group(1)
    body = re.sub(r"@media[^{]*\{", "", css)                              # unwrap media blocks
    selectors = [s.strip() for block in re.findall(r"([^{}]+)\{[^{}]*\}", body) for s in block.split(",")]
    assert selectors and all(s.startswith(".sx-rs") for s in selectors if s and not s.startswith("@")), \
        [s for s in selectors if not s.startswith(".sx-rs")]
    assert all(i.startswith("sx-rs-") for i in re.findall(r'\bid="([^"]+)"', sec))
    for c in _products():
        assert D._t(c["name"]) in sec and D._t(c["basis_label"]) in sec
    assert "Genotype association" in sec and "Measured lab" in sec and "$108" in sec


def test_report_section_custom_link_and_unsafe_link():
    assert 'href="out/supplements.html"' in D.render_report_section(full_mock(), link="out/supplements.html")
    assert "javascript:" not in D.render_report_section(full_mock(), link="javascript:alert(1)")


def test_intelligence_sections_render_when_present():
    page = D.render_dashboard_html(full_mock())
    for sid in ("sx-schedule", "sx-limits", "sx-interactions", "sx-retest"):
        assert f'id="{sid}"' in page and f'href="#{sid}"' in page, sid
    assert "keep iron and zinc 2 h apart" in page and "Separation rules" in page
    assert 'class="sx-ul sx-ul-over"' in page and 'class="sx-ul sx-ul-ok"' in page and "No UL set" in page
    assert "Drugs you listed" in page and "warfarin" in page and "sx-mx-hit" in page      # listed drug ringed in the matrix
    assert "sx-mx-hitcol" in page and "you take: warfarin" in page
    assert "Pharmacogenomic flags" in page and "CYP2C9" in page
    assert "after 12 weeks" in page and "$3.55" in page and ">11<" in page
    assert "not in the watchlist" in page                                  # an empty cell is never "safe"


@pytest.mark.parametrize("intel", [None, {"status": "unavailable", "reason": "engine not run"}, "garbage"])
def test_intelligence_sections_are_omitted_cleanly_when_absent(intel):
    m = full_mock()
    if intel is None:
        m.pop("intelligence")
    else:
        m["intelligence"] = intel
    page = D.render_dashboard_html(m)
    for sid in ("sx-schedule", "sx-limits", "sx-interactions", "sx-retest"):
        assert f'id="{sid}"' not in page and f'href="#{sid}"' not in page, sid
    assert "were not produced for this run" in page and "not a finding" in page
    assert "could not be rendered" not in page
    assert 'id="sx-products"' in page and 'id="sx-safety"' in page            # the rest of the page is intact
    if isinstance(intel, dict):
        assert "engine not run" in page


def test_empty_stack_renders_zero_without_intelligence_noise():
    page = D.render_dashboard_html(empty_mock())
    assert "No product is in this stack" in page and "could not be rendered" not in page
    for sid in ("sx-schedule", "sx-limits", "sx-interactions", "sx-retest"):
        assert f'id="{sid}"' not in page, sid                               # nothing to schedule or check
    assert "No products: nothing to split by basis" in page


def test_no_data_page_and_section():
    page = D.render_dashboard_html(no_data_mock())
    assert "No supplement recommendations could be generated" in page and page.rstrip().endswith("</html>")
    assert "No supplement recommendations could be generated" in D.render_report_section(no_data_mock())
    assert "No supplement recommendations" in D.render_dashboard_html(None) and D.render_report_section(None).endswith("</section>")


def test_cards_missing_the_new_fields_still_render_with_honest_placeholders():
    page = D.render_dashboard_html(old_shape_mock())
    assert "could not be rendered" not in page
    assert "Basis not stated" in page and "not stated on this card" in page
    assert "Unstated" not in page                                          # the bar legend and filter say "Basis not stated"
    assert "were not produced for this run" in page
    assert "$108" in page                                                  # total from the old key


def test_malformed_values_cost_at_most_a_section_never_the_page():
    page = D.render_dashboard_html(malformed_mock(), "synthetic")
    assert page.rstrip().endswith("</html>") and "Not medical advice" in page
    assert 'id="sx-products"' in page and 'id="sx-safety"' in page
    D.render_report_section(malformed_mock())


def test_refused_safety_genes_are_counted_separately_never_as_clear():
    page = D.render_dashboard_html(full_mock())
    assert "2 not assessed" in page and "not assessed never means clear" in page
    assert "Not assessed (refused)" in page


def test_a_toxic_high_lab_value_is_not_reported_as_not_deficient():
    page = D.render_dashboard_html(full_mock())
    labs = re.search(r'<section class="sx-sec " id="sx-labs".*?</section>', page, re.S).group(0)
    row = re.search(r"<tr[^>]*><th[^>]*>ferritin</th>.*?</tr>", labs, re.S).group(0)
    assert "ABOVE the upper limit 400" in row and "not deficient" not in row


def test_page_survives_the_pipeline_write_chokepoint():
    """pipeline._stamp_html runs reader_text and inserts the build marker before the first </body>."""
    from report.reader_text import reader_text
    page = D.render_dashboard_html(full_mock())
    assert reader_text(page) == page                                      # no engine phrase or " -- snake_case" in CSS/JS
    assert page.count("</body>") == 1 and 'class="sheet"' not in page


def test_static_code_never_names_a_chip_gap():
    """CSS, JS and every static string: the WGS vocabulary rule cannot be broken by this module's own text."""
    static = (D._JS + D._CSS_RULES + D._PRINT_CSS + D._SECTION_CSS).lower()
    assert "chip" not in static
    page = D.render_dashboard_html(full_mock()).lower()                    # a WGS result
    assert not [p for p in BANNED_ON_WGS if p in page]


def test_mock_fixture_is_json_serialisable():
    json.dumps(full_mock())                                               # the mock page generator writes it to disk


# ── the old page's contracts, against this renderer ─────────────────────────────────────────────────────────────────

def _df(**gts):
    return pd.DataFrame({"genotype": list(gts.values())}, index=list(gts))


def test_contract_array_gaps_keep_chip_wording():
    from core import assay
    from wellness import supplements as sup
    result = sup.build_supplement_stack(snps_df=assay.stamp(_df(rs1801133="TT"), assay.ARRAY))
    html = D.render_dashboard_html(result)
    assert result["n_chip_gaps"] >= 14
    assert "Chip gaps" in html and "sp-chip_gap" in html and "[Not tested]" in html
    assert any(p in html.lower() for p in BANNED_ON_WGS)


def test_contract_wgs_gaps_never_claim_a_chip():
    from core import assay
    from wellness import supplements as sup
    result = sup.build_supplement_stack(snps_df=assay.stamp(_df(rs1801133="TT"), assay.WGS))
    html = D.render_dashboard_html(result, "wgs")
    assert result["n_chip_gaps"] >= 14                                    # non-vacuous
    assert "sp-chip_gap" in html and "[Not evaluated]" in html
    assert not [p for p in BANNED_ON_WGS if p in html.lower()]


def test_contract_evidence_table_lists_every_rule_including_mthfr():
    from wellness import supplements as sup
    html = D.render_dashboard_html(sup.build_supplement_stack(snps_df=_df(rs1801133="AA")))
    assert "Evidence tier of every single-SNP rule" in html
    assert "ACMG advises against MTHFR polymorphism testing" in html and "PMID 23288205" in html
    for ev in sup.RULE_EVIDENCE.values():
        assert sup._esc(ev["genes"]) in html


def test_contract_avoid_card_and_safety_screen_heading():
    m = full_mock()
    m["tiers"]["avoid"] = m["avoid"] = [{"name": "AVOID vitamin D supplements", "dose": "—", "timing": "—", "form": "—",
                                         "category": "Safety (whole-gene)", "tier": "avoid", "reasoning": "SYNTHETIC.",
                                         "snps": [], "monthly_cost_usd": 0, "interactions": "", "decision": "avoid",
                                         "evidence_tier": "case_series", "gene": "CYP24A1", "safety_layer": True, "sources": []}]
    html = D.render_dashboard_html(m)
    assert "AVOID vitamin D supplements" in html and "Whole-gene safety screen" in html
    assert html.index("AVOID vitamin D supplements") < html.index('id="sx-products"')   # safety sits above the products
    assert "AVOID vitamin D supplements" in D.render_report_section(m)


def test_contract_lab_page_strings(tmp_path):
    from wellness import bloodwork as bw
    from wellness import supplements as S
    p = tmp_path / "labs.json"
    p.write_text(json.dumps({"vitamin_d": 14}))
    res = S.build_supplement_stack(bloodwork_result=bw.compare_bloodwork(str(p), None, None, {"sex": "male", "age": 40}))
    note = {"rule_id": "vitamin_d", "name": "Vitamin D status genes (CYP2R1, GC): genotype note",
            "former_recommendation": "vitamin D3 + K2", "evidence_tier": S.EV_ASSOCIATION}
    res["genetic_suggestions"] = S.genetic_suggestions([note], res["lab_status"])
    html = D.render_dashboard_html(res)
    assert ("Vitamin D3 (cholecalciferol) for a measured low 25(OH)D" in html and "Lab-driven checks" in html
            and "What the genetic data would suggest" in html and "Your file" in html)


def test_contract_synthetic_chip_fixture_renders_without_a_failed_section(synthetic_snps_df):
    from wellness import supplements as sup
    result = sup.build_supplement_stack(snps_df=synthetic_snps_df)
    html = D.render_dashboard_html(result)
    sec = D.render_report_section(result)
    assert "could not be rendered" not in html and "could not be rendered" not in sec
    assert _resource_loads(html) == []


# ── the stack-intelligence engine's own row shapes ───────────────────────────────────────────────────────────────────

def test_a_not_assessed_upper_limit_row_never_reads_as_within_the_limit():
    m = full_mock()
    m["intelligence"]["upper_limits"] = [{
        "nutrient": "iron", "label": "Iron", "unit": "mg", "stack_low": None, "stack_high": None, "ul": 45, "status": "not_assessed",
        "ul_sources": [{"citation": "Synthetic ODS iron", "url": "https://example.invalid/iron"}], "pct_of_ul_high": None,
        "contributors": ["Gentle Iron (bisglycinate)"], "uncounted": [{"product": "Gentle Iron (bisglycinate)", "reason": "amount not stated"}],
        "note": ""}]
    page = D.render_dashboard_html(m)
    row = re.search(r'<div class="sx-ul sx-ul-na".*?</div></div>', page, re.S).group(0)
    assert "Not assessed" in row and "Within UL" not in row
    assert "Not counted: Gentle Iron (bisglycinate) (amount not stated)" in row and "Source [1]" in row


def test_engine_reference_limit_and_percent_fields_are_read():
    m = full_mock()
    m["intelligence"]["upper_limits"] = [
        {"nutrient": "creatine", "label": "Creatine", "unit": "g", "stack_low": 3, "stack_high": 5, "ul": None, "status": "no_ul",
         "ul_sources": [{"citation": "Synthetic ISSN"}], "reference_limit": {"value": 30, "unit": "g", "basis": "synthetic basis"}},
        {"nutrient": "vitamin_d", "label": "Vitamin D", "unit": "IU", "stack_low": 4000, "stack_high": 4000, "ul": 4000,
         "status": "near", "pct_of_ul_high": 100, "ul_source": {"citation": "Synthetic ODS D"}}]
    page = D.render_dashboard_html(m)
    assert "sx-ul-ref" in page and "Reference: 30 g · synthetic basis" in page
    assert "100% of UL" in page and "Near UL" in page


def test_unmatched_drugs_are_said_to_be_unchecked_not_cleared():
    m = full_mock()
    m["intelligence"]["unmatched_drugs"] = ["synthetic-drug-x"]
    page = D.render_dashboard_html(m)
    assert "Not in the interaction tables" in page and "synthetic-drug-x" in page and "this page cannot clear them" in page


def test_live_engine_output_renders_whatever_state_the_engine_is_in():
    """The real analyze_stack on the synthetic stack: rendered as sections when it is ok, as the honest note when not."""
    si = pytest.importorskip("wellness.supplement_intelligence")         # built in parallel; skip, never fail, without it
    m = full_mock()
    cards = [c for t in ("essential", "recommended", "optional") for c in m["tiers"][t]]
    m["intelligence"] = si.analyze_stack(cards, current_drugs=["warfarin"], age=40, sex="male")
    page = D.render_dashboard_html(m)
    sec = D.render_report_section(m)
    assert "could not be rendered" not in page and "could not be rendered" not in sec
    if m["intelligence"].get("status") == "ok":
        assert 'id="sx-limits"' in page and 'id="sx-interactions"' in page and 'id="sx-schedule"' in page
        if m["intelligence"].get("drug_interactions"):
            # the engine moves a listed drug's class out of class_watchlist; the matrix must still ring it
            assert "sx-mx-hit" in page and "you take: warfarin" in page
    else:
        assert "were not produced for this run" in page


def test_the_engine_severity_scale_is_shown_as_itself_with_its_definitions():
    m = full_mock()
    m["intelligence"]["drug_interactions"] = [
        {"supplement": "Gentle Iron (bisglycinate)", "drug": "levothyroxine", "drug_class": "thyroid hormone",
         "drug_class_key": "thyroid_hormone", "severity": "separate", "mechanism": "Iron binds levothyroxine.", "listed_as": "current"}]
    m["intelligence"]["class_watchlist"] = [
        {"supplement": "N-Acetyl Cysteine (NAC)", "drug_class": "nitrate", "drug_class_key": "nitrate", "severity": "monitor",
         "mechanism": "May blunt the nitrate response."},
        {"supplement": "Curcumin (with piperine or phytosome)", "drug_class": "calcineurin inhibitor", "severity": "avoid",
         "mechanism": "Raised tacrolimus levels."}]
    page = D.render_dashboard_html(m)
    sec = re.search(r'id="sx-interactions".*?</section>', page, re.S).group(0)
    assert ">Separate<" in sec and ">Monitor<" in sec and ">Avoid<" in sec and "Unrated" not in sec
    assert "fine on the same day, taken hours apart" in sec                 # the scale's definition is in the legend
    assert "you take: levothyroxine" in sec                                  # the listed drug's class is a ringed column
