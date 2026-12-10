# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Stack intelligence (wellness/supplement_intelligence.py) on SYNTHETIC cards only -- NOT A REAL PERSON.

Every card below is hand-built to the SCHEMA.md card contract; no genome, lab file or run output is read. The tables
are the vendored JSON in data/supplements/, and the last tests walk every row of all three to check each carries a
source.
"""
from __future__ import annotations

import json

import pytest

from wellness import supplement_intelligence as si

TOP_KEYS = {"status", "upper_limits", "schedule", "drug_interactions", "class_watchlist", "nutrient_interactions",
            "pgx_flags", "retest_plan", "daily_pill_load", "cost_per_day_usd"}


def card(name, family, product_id=None, nutrients=None, tier="recommended", **kw):
    c = {"name": name, "family": family, "product_id": product_id or family, "tier": tier, "dose": kw.pop("dose", "1 capsule"),
         "timing": kw.pop("timing", ""), "monthly_cost_usd": kw.pop("cost", 10), "nutrients": nutrients if nutrients is not None else []}
    c.update(kw)
    return c


def nut(nutrient, unit, low, high=None):
    return {"nutrient": nutrient, "unit": unit, "low": low, "high": low if high is None else high}


VIT_D = card("Vitamin D3 2000 IU", "vitamin_d", "lab_vitamin_d3", [nut("vitamin_d", "IU", 2000, 3000)], timing_slot="with_largest_meal")
D3K2 = card("Vitamin D3 + K2", "vitamin_d", "vitamin_d3_k2", [nut("vitamin_d", "IU", 2000)], timing_slot="with_largest_meal")
FISH = card("Fish oil (EPA/DHA)", "omega3", "epa_dha", [nut("epa_dha", "mg", 1000, 2000)], dose="2 softgels")
IRON = card("Iron bisglycinate 25 mg", "iron", "iron_bisglycinate", [nut("iron", "mg", 25)], timing_slot="empty_stomach_morning")
ZINC = card("Zinc picolinate 15 mg", "zinc", "zinc_picolinate", [nut("zinc", "mg", 15)], timing_slot="empty_stomach_morning")
MAG = card("Magnesium glycinate", "magnesium", "magnesium_glycinate", [nut("magnesium", "mg", 200, 300)])
CREATINE = card("Creatine monohydrate", "creatine", "creatine", [], dose="5 g", timing_slot="any")


def ul_row(out, nutrient):
    return next(r for r in out["upper_limits"] if r["nutrient"] == nutrient)


# ── contract ────────────────────────────────────────────────────────────────────────────────────────────────────────

def test_empty_stack_is_ok_with_empty_lists():
    out = si.analyze_stack([])
    assert out["status"] == "ok"
    assert TOP_KEYS <= set(out)
    for k in ("upper_limits", "drug_interactions", "class_watchlist", "nutrient_interactions", "pgx_flags", "retest_plan"):
        assert out[k] == [], k
    assert out["schedule"]["slots"] == [] and out["schedule"]["separations"] == []
    assert out["daily_pill_load"] == 0 and out["cost_per_day_usd"] == 0


def test_none_cards_and_none_everything_is_ok():
    out = si.analyze_stack(None, current_drugs=None, planned_drugs=None, pgx_result=None, sex=None, age=None, pregnant=None)
    assert out["status"] == "ok" and out["upper_limits"] == []


@pytest.mark.parametrize("junk", [
    [{}],                                                         # every field missing
    [{"name": None, "nutrients": None, "monthly_cost_usd": None}],
    [{"name": "x", "nutrients": "not a list", "family": 7, "timing_slot": 3}],
    [{"name": "y", "nutrients": [None, 5, "vitamin_d", {"nutrient": "vitamin_d"}, {"nutrient": "zinc", "unit": "mg", "low": "abc"}]}],
    ["not a card", 42, None],
    [{"name": "z", "family": "iron", "monthly_cost_usd": "$9", "dose": None, "lab_confirmation": "weird"}],
])
def test_malformed_cards_do_not_crash(junk):
    out = si.analyze_stack(junk, current_drugs=[None, 5, ""], planned_drugs="warfarin, ,", pgx_result={"per_gene": "bad"},
                           sex="unknown — sex sources conflict", age="forty", pregnant="yes")
    assert out["status"] == "ok"
    assert TOP_KEYS <= set(out)
    assert isinstance(out["daily_pill_load"], int) and isinstance(out["cost_per_day_usd"], float)


def test_non_positive_tiers_are_ignored():
    avoid = card("Iron (avoid)", "iron", nutrients=[nut("iron", "mg", 65)], tier="avoid")
    out = si.analyze_stack([avoid])
    assert out["upper_limits"] == [] and out["schedule"]["slots"] == []


def test_unavailable_when_tables_cannot_load(monkeypatch):
    def boom():
        raise FileNotFoundError("upper_limits.json")
    monkeypatch.setattr(si, "load_tables", boom)
    out = si.analyze_stack([VIT_D])
    assert out["status"] == "unavailable" and "reason" in out


# ── upper limits ────────────────────────────────────────────────────────────────────────────────────────────────────

def test_two_vitamin_d_cards_over_the_ul():
    a = card("Vitamin D3 A", "vitamin_d", nutrients=[nut("vitamin_d", "IU", 3000)])
    b = card("Vitamin D3 B", "vitamin_d", nutrients=[nut("vitamin_d", "IU", 3000)])
    out = si.analyze_stack([a, b], age=40)
    r = ul_row(out, "vitamin_d")
    assert r["stack_high"] == 6000 and r["ul"] == 4000 and r["status"] == "over" and r["pct_of_ul_high"] == 150
    assert r["contributors"] == ["Vitamin D3 A", "Vitamin D3 B"]
    assert r["ul_source"]["url"].startswith("https://ods.od.nih.gov/")
    assert any("above the UL" in n for n in out["notes"]) and any("same family" in n for n in out["notes"])


def test_iu_and_mcg_vitamin_d_are_converted_before_summing():
    a = card("D3 in IU", "vitamin_d", nutrients=[nut("vitamin_d", "IU", 2000)])
    b = card("D3 in mcg", "vitamin_d", nutrients=[nut("vitamin_d3", "mcg", 50)])      # 50 mcg = 2000 IU
    r = ul_row(si.analyze_stack([a, b], age=30), "vitamin_d")
    assert r["stack_high"] == 4000 and r["status"] == "near" and r["pct_of_ul_high"] == 100


def test_near_threshold_is_80_percent():
    r = ul_row(si.analyze_stack([card("D", "vitamin_d", nutrients=[nut("vitamin_d", "IU", 3200)])], age=30), "vitamin_d")
    assert r["status"] == "near"
    r = ul_row(si.analyze_stack([card("D", "vitamin_d", nutrients=[nut("vitamin_d", "IU", 3100)])], age=30), "vitamin_d")
    assert r["status"] == "ok"


def test_magnesium_ul_is_supplemental_only():
    r = ul_row(si.analyze_stack([card("Mg", "magnesium", nutrients=[nut("magnesium", "mg", 400)])], age=35), "magnesium")
    assert r["ul"] == 350 and r["status"] == "over"
    assert r["ul_scope"] == "supplemental" and "supplemental only" in r["ul_basis"]
    assert "food" in r["ul_basis"]


def test_creatine_has_no_ul_even_with_empty_nutrients():
    out = si.analyze_stack([CREATINE])
    r = ul_row(out, "creatine")
    assert r["status"] == "no_ul" and r["ul"] is None and r["contributors"] == ["Creatine monohydrate"]
    assert r["ul_source"] and (r["ul_source"]["pmid"] or r["ul_source"]["url"])
    q = ul_row(si.analyze_stack([card("Creatine", "creatine", nutrients=[nut("creatine", "g", 3, 5)])]), "creatine")
    assert q["status"] == "no_ul" and q["stack_high"] == 5


def test_k2_in_a_combination_product_gets_a_no_ul_row():
    out = si.analyze_stack([D3K2])
    assert ul_row(out, "vitamin_d")["status"] == "ok"
    assert ul_row(out, "vitamin_k")["status"] == "no_ul"


def test_calcium_ul_by_age_and_unknown_age_uses_lowest_adult():
    c = card("Calcium citrate", "calcium", nutrients=[nut("calcium", "mg", 2200)])
    assert ul_row(si.analyze_stack([c], age=30), "calcium")["ul"] == 2500
    assert ul_row(si.analyze_stack([c], age=30), "calcium")["status"] == "near"
    assert ul_row(si.analyze_stack([c], age=60), "calcium")["status"] == "over"
    unknown = si.analyze_stack([c], age=None)
    r = ul_row(unknown, "calcium")
    assert r["ul"] == 2000 and r["status"] == "over" and "age not stated" in r["note"]


def test_adolescent_and_pregnancy_bands():
    z = card("Zinc", "zinc", nutrients=[nut("zinc", "mg", 36)])
    assert ul_row(si.analyze_stack([z], age=16), "zinc")["ul"] == 34
    assert ul_row(si.analyze_stack([z], age=16, sex="female", pregnant=True), "zinc")["status"] == "over"
    assert ul_row(si.analyze_stack([z], age=30, sex="female", pregnant=True), "zinc")["status"] == "near"
    child = ul_row(si.analyze_stack([z], age=10), "zinc")
    assert child["status"] == "not_assessed" and child["ul"] is None
    male = si.analyze_stack([z], age=30, sex="male", pregnant=True)
    assert any("Pregnancy was stated but sex is male" in n for n in male["notes"])


def test_missing_amount_is_not_assessed_never_ok():
    lab = card("Vitamin D3 for a measured low 25(OH)D", "vitamin_d", "lab_vitamin_d3", nutrients=None)
    out = si.analyze_stack([lab])
    r = ul_row(out, "vitamin_d")
    assert r["status"] == "not_assessed" and r["stack_high"] is None and r["uncounted"]
    assert any("not counted" in n for n in out["notes"])


def test_unrecognised_unit_is_not_summed():
    a = card("D drops", "vitamin_d", nutrients=[nut("vitamin_d", "drops", 5)])
    b = card("D tabs", "vitamin_d", nutrients=[nut("vitamin_d", "IU", 1000)])
    r = ul_row(si.analyze_stack([a, b], age=30), "vitamin_d")
    assert r["stack_high"] == 1000 and r["status"] == "ok"
    assert any("not recognized" in u["reason"] for u in r["uncounted"])


def test_catalog_nutrient_names_are_all_recognised():
    """The nutrient keys wellness/supplements.py PRODUCTS uses (2026-10-10), including epa_dha in grams."""
    names = [("vitamin_d", "IU", 2000), ("vitamin_k2", "mcg", 100), ("vitamin_b12", "mcg", 1000), ("iron", "mg", 18),
             ("epa_dha", "g", 1.5), ("zinc", "mg", 15), ("curcuminoids", "mg", 500), ("nac", "mg", 600), ("l_theanine", "mg", 100),
             ("creatine", "g", 3), ("magnesium_supplemental", "mg", 300), ("sam_e", "mg", 200)]
    out = si.analyze_stack([card(f"P{i}", "x", f"p{i}", [nut(n, u, v)]) for i, (n, u, v) in enumerate(names)], age=40)
    assert not [r for r in out["upper_limits"] if r["status"] == "not_assessed"], out["upper_limits"]
    assert ul_row(out, "epa_dha")["stack_high"] == 1500 and ul_row(out, "magnesium")["ul"] == 350


def test_dfe_and_retinol_iu_conversions():
    f = card("Methylfolate", "folate", nutrients=[nut("folate", "mcg DFE", 1700)])        # 1700 DFE = 1020 mcg
    r = ul_row(si.analyze_stack([f], age=30), "folic_acid")
    assert r["stack_high"] == 1020 and r["status"] == "over"
    a = card("Vitamin A", "vitamin_a", nutrients=[nut("retinol", "IU", 10000)])           # 10000 IU = 3000 mcg RAE
    assert ul_row(si.analyze_stack([a], age=30), "vitamin_a")["status"] == "near"


# ── drugs ───────────────────────────────────────────────────────────────────────────────────────────────────────────

def test_listed_warfarin_with_fish_oil_is_a_drug_interaction():
    out = si.analyze_stack([FISH], current_drugs=["warfarin"])
    rows = [r for r in out["drug_interactions"] if r["drug_generic"] == "warfarin"]
    assert rows and rows[0]["substance"] == "omega3" and rows[0]["severity"] == "monitor"
    assert rows[0]["source"]["citation"] and rows[0]["listed_as"] == "current"
    assert not any(r["substance"] == "omega3" and r["drug_class_key"] == "vka" for r in out["class_watchlist"])


def test_brand_name_coumadin_matches_warfarin_and_k2_is_avoid():
    out = si.analyze_stack([D3K2], current_drugs=["Coumadin 5 mg daily"])
    k2 = [r for r in out["drug_interactions"] if r["substance"] == "vitamin_k"]
    assert k2 and k2[0]["drug_generic"] == "warfarin" and k2[0]["severity"] == "avoid"
    assert k2[0]["drug"] == "Coumadin 5 mg daily"
    assert out["unmatched_drugs"] == []


def test_more_brand_names_resolve():
    norm = si.normalize_drugs(["Eliquis", "Xarelto", "Plavix", "Zoloft", "Prozac", "Lexapro", "Synthroid", "Cipro",
                               "carbidopa/levodopa 25/100", "Prilosec"], "current")
    assert [d["generics"] for d in norm] == [["apixaban"], ["rivaroxaban"], ["clopidogrel"], ["sertraline"], ["fluoxetine"],
                                             ["escitalopram"], ["levothyroxine"], ["ciprofloxacin"], ["levodopa"], ["omeprazole"]]


def test_k2_is_not_flagged_with_a_doac():
    out = si.analyze_stack([D3K2], current_drugs=["Eliquis"])
    assert not [r for r in out["drug_interactions"] if r["substance"] == "vitamin_k"]
    assert out["drugs_checked"][0]["generic"] == "apixaban" and out["unmatched_drugs"] == []


def test_fish_oil_with_a_doac_is_monitor():
    out = si.analyze_stack([FISH], planned_drugs=["rivaroxaban"])
    r = [x for x in out["drug_interactions"] if x["drug_generic"] == "rivaroxaban"]
    assert r and r[0]["severity"] == "monitor" and r[0]["listed_as"] == "planned"


def test_drug_specific_label_interval_beats_class_row():
    out = si.analyze_stack([IRON], current_drugs=["moxifloxacin"])
    r = [x for x in out["drug_interactions"] if x["substance"] == "iron"]
    assert len(r) == 1 and r[0]["separation"] == {"drug_before_h": 4, "drug_after_h": 8}
    out = si.analyze_stack([IRON], current_drugs=["ciprofloxacin"])
    assert [x["separation"] for x in out["drug_interactions"] if x["substance"] == "iron"] == [{"drug_before_h": 2, "drug_after_h": 6}]


def test_unmatched_drug_is_reported_not_cleared():
    out = si.analyze_stack([FISH], current_drugs=["zzz-unknown-drug"])
    assert out["unmatched_drugs"] == ["zzz-unknown-drug"]
    assert any("not evidence of no interaction" in n for n in out["notes"])


def test_class_watchlist_only_for_families_in_the_stack():
    out = si.analyze_stack([FISH])
    classes = {(r["substance"], r["drug_class_key"]) for r in out["class_watchlist"]}
    assert ("omega3", "vka") in classes and ("omega3", "antiplatelet") in classes
    assert all(r["substance"] in ("omega3", "*") for r in out["class_watchlist"])
    assert not any(r["substance"] == "vitamin_k" for r in out["class_watchlist"])


def test_watchlist_names_the_required_classes():
    same = card("SAM-e", "sam_e")
    nac = card("NAC 600 mg", "nac")
    cur = card("Curcumin", "curcumin")
    out = si.analyze_stack([same, nac, cur, D3K2, IRON, ZINC, MAG])
    got = {(r["substance"], r["drug_class_key"]) for r in out["class_watchlist"]}
    for pair in [("sam_e", "ssri"), ("sam_e", "maoi"), ("nac", "nitrate"), ("vitamin_k", "vka"), ("curcumin", "vka"),
                 ("curcumin", "calcineurin_inhibitor"), ("iron", "tetracycline"), ("zinc", "fluoroquinolone"),
                 ("magnesium", "fluoroquinolone"), ("iron", "thyroid_hormone"), ("*", "bisphosphonate")]:
        assert pair in got, pair
    assert all(r["source"]["citation"] for r in out["class_watchlist"])


# ── schedule ────────────────────────────────────────────────────────────────────────────────────────────────────────

def _slot_of(out, name):
    return next(s["slot"] for s in out["schedule"]["slots"] for it in s["items"] if it["name"] == name)


def test_iron_goes_to_empty_stomach_morning():
    plain = card("Iron", "iron", nutrients=[nut("iron", "mg", 18)])                     # no timing_slot: family default
    out = si.analyze_stack([plain])
    assert _slot_of(out, "Iron") == "empty_stomach_morning"
    slot = out["schedule"]["slots"][0]
    assert slot["clock"] == "06:30" and slot["items"][0]["why"] and slot["items"][0]["sources"]


def test_iron_and_zinc_together_moves_zinc_and_adds_separation():
    out = si.analyze_stack([IRON, ZINC])
    assert _slot_of(out, IRON["name"]) == "empty_stomach_morning"
    assert _slot_of(out, ZINC["name"]) == "evening"
    sep = [s for s in out["schedule"]["separations"] if {s["a"], s["b"]} == {IRON["name"], ZINC["name"]}]
    assert sep and sep[0]["hours"] == 2 and sep[0]["status"] == "moved" and "Zinc" in sep[0]["moved"]
    assert sep[0]["source"]["citation"]


def test_levothyroxine_anchor_moves_iron_four_hours_away():
    out = si.analyze_stack([IRON, MAG], current_drugs=["Synthroid"])
    assert _slot_of(out, "Levothyroxine (your prescription)") == "empty_stomach_morning"
    assert _slot_of(out, IRON["name"]) == "mid_morning"                     # still between meals, 4 h after the tablet
    for s in out["schedule"]["separations"]:
        if s["status"] != "drug_timing":
            assert s["gap_hours"] >= s["hours"], s


def test_fat_soluble_with_largest_meal_magnesium_evening_theanine_with_coffee():
    th = card("L-theanine", "theanine")
    out = si.analyze_stack([FISH, MAG, th, card("D", "vitamin_d", nutrients=[nut("vitamin_d", "IU", 1000)])])
    assert _slot_of(out, FISH["name"]) == "with_largest_meal" and _slot_of(out, "D") == "with_largest_meal"
    assert _slot_of(out, MAG["name"]) == "evening"
    assert _slot_of(out, "L-theanine") == "morning"
    assert any("caffeine" in n for n in out["schedule"]["notes"])


def test_any_time_item_joins_an_existing_slot():
    out = si.analyze_stack([FISH, CREATINE])
    assert _slot_of(out, CREATINE["name"]) == _slot_of(out, FISH["name"])
    assert len(out["schedule"]["slots"]) == 1


def test_timing_text_used_when_slot_and_family_unknown():
    mystery = card("Mystery blend", "mystery", nutrients=[], timing="take at bedtime")
    assert _slot_of(si.analyze_stack([mystery]), "Mystery blend") == "bedtime"


def test_timing_text_beats_family_default_when_slot_absent():
    z = card("Zinc with dinner text", "zinc", nutrients=[nut("zinc", "mg", 15)], timing="Evening with food")
    assert _slot_of(si.analyze_stack([z]), "Zinc with dinner text") == "evening"          # family default is with_largest_meal
    z2 = card("Zinc no text", "zinc", nutrients=[nut("zinc", "mg", 15)])
    assert _slot_of(si.analyze_stack([z2]), "Zinc no text") == "with_largest_meal"


def test_course_antibiotic_spacing_is_shown_not_scheduled():
    out = si.analyze_stack([ZINC], planned_drugs=["doxycycline"])
    rows = [s for s in out["schedule"]["separations"] if s["status"] == "drug_timing"]
    assert rows and rows[0]["drug_before_h"] == 2 and rows[0]["drug_after_h"] == 6


# ── nutrient interactions, pgx, retest, pill load, cost ─────────────────────────────────────────────────────────────

def test_zinc_copper_fires_at_25_mg_not_at_15():
    hi = card("Zinc 30", "zinc", nutrients=[nut("zinc", "mg", 30)])
    assert any(r["id"] == "zinc_copper" for r in si.analyze_stack([hi])["nutrient_interactions"])
    assert not any(r["id"] == "zinc_copper" for r in si.analyze_stack([ZINC])["nutrient_interactions"])
    assert any(r["id"] == "zinc_copper" for r in si.analyze_stack([hi])["retest_plan"])


def test_iron_calcium_and_d_k2_notes():
    ca = card("Calcium", "calcium", nutrients=[nut("calcium", "mg", 500)])
    ids = {r["id"] for r in si.analyze_stack([IRON, ca, D3K2])["nutrient_interactions"]}
    assert {"iron_calcium", "vitd_k2", "vitd_calcium"} <= ids


PGX_IM = {"per_gene": {"CYP2C9": {"phenotype": "Intermediate Metabolizer (IM)", "phenotype_code": "IM", "indeterminate": False},
                       "VKORC1": {"phenotype": "Normal Warfarin Sensitivity", "phenotype_code": "NM", "indeterminate": False}}}


def test_pgx_warfarin_sensitive_genotype_flags_k2_and_fish_oil():
    out = si.analyze_stack([D3K2, FISH], pgx_result=PGX_IM)
    flags = {(f["gene"], f["substance"]) for f in out["pgx_flags"]}
    assert ("CYP2C9", "vitamin_k") in flags and ("CYP2C9", "omega3") in flags
    assert not any(f["gene"] == "VKORC1" for f in out["pgx_flags"])
    assert all(f["source"]["pmid"] == "28198005" for f in out["pgx_flags"])
    listed = si.analyze_stack([D3K2], pgx_result=PGX_IM, current_drugs=["warfarin"])
    assert listed["pgx_flags"][0]["warfarin_listed"] is True


@pytest.mark.parametrize("pgx", [None, {}, {"per_gene": {}}, {"per_gene": {"CYP2C9": {"phenotype_code": "IND", "indeterminate": True}}},
                                 {"per_gene": {"CYP2C9": {"phenotype_code": "NM"}}}, "not a dict"])
def test_pgx_absent_or_uninformative_gives_no_flags(pgx):
    assert si.analyze_stack([D3K2, FISH], pgx_result=pgx)["pgx_flags"] == []


def test_pgx_from_actionable_findings_only():
    pgx = {"actionable_findings": [{"gene": "VKORC1", "phenotype": "High Warfarin Sensitivity", "phenotype_class": "pheno-pm",
                                    "drug": "Warfarin"}]}
    assert si.analyze_stack([D3K2], pgx_result=pgx)["pgx_flags"][0]["gene"] == "VKORC1"


def test_retest_plan_rows():
    b12 = card("Vitamin B12", "b12", nutrients=[nut("vitamin_b12", "mcg", 1000)],
               lab_confirmation={"marker": "vitamin_b12", "test": "serum B12", "state": "low", "text": ""})
    out = si.analyze_stack([VIT_D, IRON, b12, FISH], current_drugs=["metformin"])
    ids = {r["id"]: r for r in out["retest_plan"]}
    assert {"vitd_25ohd", "iron_ferritin", "b12_serum", "omega3_index", "b12_metformin"} <= set(ids)
    assert ids["omega3_index"]["optional"] is True
    assert ids["b12_serum"]["baseline"] == "Vitamin B12: low"
    assert all(r["source"] and r["related_products"] is not None for r in out["retest_plan"])


def test_vitamin_d_over_ul_adds_calcium_check():
    big = card("D 10000", "vitamin_d", nutrients=[nut("vitamin_d", "IU", 10000)])
    assert any(r["id"] == "vitd_calcium_over_ul" for r in si.analyze_stack([big], age=40)["retest_plan"])
    assert not any(r["id"] == "vitd_calcium_over_ul" for r in si.analyze_stack([VIT_D], age=40)["retest_plan"])


def test_pill_load_and_cost_per_day():
    twice = card("NAC", "nac", dose="600 mg twice daily", cost=15)
    out = si.analyze_stack([FISH, twice, card("B12", "b12", cost="n/a"), card("Mg", "magnesium", pills_per_day=3, cost=None)])
    assert out["daily_pill_load"] == 2 + 2 + 1 + 3
    assert out["cost_per_day_usd"] == round((10 + 15) / 30.4, 2)


# ── every table row carries a source ────────────────────────────────────────────────────────────────────────────────

def _tables():
    return {name: json.loads(path.read_text()) for name, path in
            (("ul", si.UL_PATH), ("ix", si.INTERACTIONS_PATH), ("timing", si.TIMING_PATH))}


def _rows(name: str, t: dict):
    if name == "ul":
        for k, v in t["nutrients"].items():
            yield f"nutrient {k}", v
    elif name == "ix":
        for sect in ("drug_interactions", "nutrient_interactions", "pgx_rules", "pregnancy_notes"):
            for r in t[sect]:
                yield f"{sect} {r.get('id', r.get('substance'))}", r
    else:
        for sect in ("slots", "families", "drug_anchors"):
            for k, v in t[sect].items():
                yield f"{sect} {k}", v
        for sect in ("timing_text_rules", "separations", "retest_rules"):
            for r in t[sect]:
                yield f"{sect} {r.get('id', r.get('pattern'))}", r
        yield "pill_load", t["pill_load"]


@pytest.mark.parametrize("name", ["ul", "ix", "timing"])
def test_every_table_row_has_a_resolvable_source(name):
    t = _tables()[name]
    reg = t["sources"]
    for where, row in _rows(name, t):
        ids = row.get("sources")
        assert ids, f"{name}: {where} has no source"
        for i in ids:
            assert i in reg, f"{name}: {where} cites unknown source {i}"


@pytest.mark.parametrize("name", ["ul", "ix", "timing"])
def test_every_source_has_citation_and_url_or_pmid_or_is_a_labelled_default(name):
    for sid, s in _tables()[name]["sources"].items():
        assert s.get("citation"), sid
        if s.get("kind") == "genomelens_default":
            assert s.get("verified") is False and "GenomeLens default" in s["citation"], sid
        else:
            assert s.get("url") or s.get("pmid"), f"{sid}: needs a url or a pmid"
        if s.get("pmid"):
            assert str(s["pmid"]).isdigit(), sid
        assert isinstance(s.get("verified"), bool), sid


def test_every_output_row_carries_a_source():
    stack = [D3K2, FISH, IRON, ZINC, MAG, CREATINE, card("Curcumin", "curcumin"), card("SAM-e", "sam_e"),
             card("NAC", "nac"), card("Calcium", "calcium", nutrients=[nut("calcium", "mg", 500)])]
    out = si.analyze_stack(stack, current_drugs=["Coumadin", "sertraline", "levothyroxine"], planned_drugs=["cipro"],
                           pgx_result=PGX_IM, age=55)
    for key in ("drug_interactions", "class_watchlist", "nutrient_interactions", "pgx_flags", "retest_plan"):
        assert out[key], key
        for r in out[key]:
            assert r["source"] and r["source"]["citation"], (key, r.get("id"))
    for r in out["upper_limits"]:
        assert r["ul_source"] and r["ul_source"]["citation"], r["nutrient"]
    for s in out["schedule"]["separations"]:
        assert s["source"] and s["source"]["citation"], s
    for slot in out["schedule"]["slots"]:
        for it in slot["items"]:
            assert it["sources"], it["name"]
