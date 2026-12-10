# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Supplements recommended from a MEASURED deficiency, and the genotype suggestions that sit beside them.

SYNTHETIC LABS -- NOT A REAL PERSON. A lab card exists only because a value in the bloodwork file is below a published deficiency threshold, in the unit the rule expects; the gene layer
can only block (CYP24A1 for vitamin D, HFE for iron); the cost is the catalog estimate for the product family, labeled (since 2026-10-10); every card carries its sources.
"""
from __future__ import annotations

import json

import pytest

from wellness import bloodwork as bw
from wellness import supplement_safety as safety
from wellness import supplements as S


def _labs(tmp_path, **vals):
    p = tmp_path / "labs.json"
    p.write_text(json.dumps(vals))
    return bw.compare_bloodwork(str(p), None, None, {"sex": "male", "age": 40})


def _names(res, tier):
    return [r["name"] for r in res["tiers"].get(tier, [])]


def test_low_vitamin_d_and_b12_become_recommended_cards_with_sources_and_a_labelled_cost(tmp_path):
    res = S.build_supplement_stack(bloodwork_result=_labs(tmp_path, vitamin_d=14, vitamin_b12=150))
    rec = {r["rule_id"]: r for r in res["tiers"][S.TIER_RECOMMENDED]}
    assert set(rec) == {"lab_vitamin_d", "lab_vitamin_b12"}
    d = rec["lab_vitamin_d"]
    assert d["dose"] == "1,500-2,000 IU (37.5-50 mcg) daily" and d["measured"] == {"value": 14.0, "unit": "ng/mL"}
    assert {s["pmid"] for s in d["sources"]} >= {"21646368", "21118827"} and "PMID 21646368" in d["interactions"]
    # a cost is stated, and its basis is structural: a default assumption unless a researched retail median replaced it
    for c in rec.values():
        assert c["monthly_cost_usd"] > 0 and c["basis"] == S.BASIS_LAB and c["basis_label"] == S.LAB_BASIS_LABEL
        assert "default assumption, not sourced" in c["cost_basis"] or c["cost_basis"].startswith("US retail median")
    assert res["n_supplements"] == 2
    assert res["total_estimated_cost_usd_monthly"] == pytest.approx(sum(c["monthly_cost_usd"] for c in rec.values()))
    assert res["stack_summary"]["by_basis"][S.BASIS_LAB]["n"] == 2


def test_adequate_values_recommend_nothing_and_say_so(tmp_path):
    res = S.build_supplement_stack(bloodwork_result=_labs(tmp_path, vitamin_d=45, vitamin_b12=600, ferritin=90, folate=12))
    assert res["n_supplements"] == 0 and not res["tiers"][S.TIER_INDICATED]
    states = {s["marker"]: s["state"] for s in res["lab_status"]}
    assert {states[m] for m in ("vitamin_d", "vitamin_b12", "ferritin", "folate")} == {"not_deficient"}
    assert {v for m, v in states.items() if m not in ("vitamin_d", "vitamin_b12", "ferritin", "folate")} <= {"not_measured"}


def test_the_threshold_is_strict_below(tmp_path):
    assert "lab_vitamin_d" not in {r["rule_id"] for r in S.build_supplement_stack(bloodwork_result=_labs(tmp_path, vitamin_d=20))["tiers"][S.TIER_RECOMMENDED]}
    assert "lab_vitamin_d" in {r["rule_id"] for r in S.build_supplement_stack(bloodwork_result=_labs(tmp_path, vitamin_d=19.9))["tiers"][S.TIER_RECOMMENDED]}


def test_low_ferritin_and_folate_are_clinician_directed_not_self_started(tmp_path):
    res = S.build_supplement_stack(bloodwork_result=_labs(tmp_path, ferritin=18, folate=2.5))
    ind = {r["rule_id"]: r for r in res["tiers"][S.TIER_INDICATED]}
    assert set(ind) == {"lab_ferritin", "lab_folate"} and res["n_supplements"] == 0
    assert ind["lab_ferritin"]["dose"] == "set by a clinician" and "gastrointestinal" in ind["lab_ferritin"]["reasoning"]


def test_a_unit_the_rule_does_not_recognise_is_not_evaluated(tmp_path):
    br = _labs(tmp_path, vitamin_d=14)
    for sysrow in br["clinical"]["systems"]:
        for m in sysrow["markers"]:
            if m["id"] == "vitamin_d":
                m["unit"] = "IU/mL"
    res = S.build_supplement_stack(bloodwork_result=br)
    assert res["n_supplements"] == 0 and any(s["state"] == "unit_not_recognised" for s in res["lab_status"])


def test_a_unit_the_rule_can_convert_is_converted_not_refused(tmp_path):
    """Until 2026-11-22 each rule needed its own unit spelled exactly, so a 25(OH)D row in nmol/L was refused.
    14 nmol/L is 5.6 ng/mL (2.496 nmol/L per ng/mL), well below the 20 ng/mL threshold."""
    br = _labs(tmp_path, vitamin_d=14)
    for sysrow in br["clinical"]["systems"]:
        for m in sysrow["markers"]:
            if m["id"] == "vitamin_d":
                m["unit"] = "nmol/L"
    res = S.build_supplement_stack(bloodwork_result=br)
    row = next(s for s in res["lab_status"] if s["marker"] == "vitamin_d")
    assert row["state"] == "low" and row["value"] == pytest.approx(14 / 2.496, abs=1e-3) and row["unit"] == "ng/mL"


def test_a_gene_block_turns_the_vitamin_d_card_into_a_caution_without_a_dose(tmp_path):
    res = S.lab_driven(_labs(tmp_path, vitamin_d=14), blocks=[safety.BLOCK_VITAMIN_D])[0]
    (card,) = res
    assert card["tier"] == S.TIER_CAUTION and card["dose"] == "—" and "blocks this product" in card["reasoning"]


def test_no_labs_means_no_lab_cards_and_every_check_says_not_measured():
    res = S.build_supplement_stack()
    assert res["n_supplements"] == 0 and {s["state"] for s in res["lab_status"]} == {"not_measured"}


def test_genotype_suggestions_say_what_decides_them_and_follow_the_measurement(tmp_path):
    note = {"rule_id": "vitamin_d", "name": "Vitamin D status genes (CYP2R1, GC): genotype note", "former_recommendation": "vitamin D3 + K2 at 1000-4000 IU scaled by genotype", "evidence_tier": S.EV_ASSOCIATION}
    for vals, expect in (({"vitamin_d": 14}, "LOW"), ({"vitamin_d": 45}, "not deficient"), ({"ldl": 100}, "not in your bloodwork file")):
        status = S.lab_driven(_labs(tmp_path, **vals))[1]
        row = next(r for r in S.genetic_suggestions([note], status) if r["rule_id"] == "vitamin_d")
        assert expect in row["lab_result"] and row["confirm_with"] == "25(OH)D" and row["status"].startswith("association only") and row["carried"] == "variant carried"
    mthfr = next(r for r in S.genetic_suggestions([], []) if r["rule_id"] == "mthfr_c677t")
    assert "ACMG advises against" in mthfr["confirm_with"]


def test_every_rule_gets_a_row_for_any_file_and_says_what_the_file_shows(tmp_path):
    import pandas as pd
    rows = S.genetic_suggestions([], [], None)
    assert [r["rule_id"] for r in rows] == list(S.RULE_EVIDENCE) and all(r["carried"] == "loci not read by this file" for r in rows)
    chip = pd.DataFrame({"genotype": {"rs1801133": "CT", "rs4680": "GG"}})
    got = {r["rule_id"]: r for r in S.genetic_suggestions([], [], chip)}
    assert "rs1801133: CT" in got["mthfr_c677t"]["your_file"] and got["mthfr_c677t"]["carried"] == "studied variant not carried"
    assert got["vitamin_d"]["carried"] == "loci not read by this file"


def test_the_page_renders_the_cards_the_lab_checks_and_the_suggestions(tmp_path):
    res = S.build_supplement_stack(bloodwork_result=_labs(tmp_path, vitamin_d=14))
    note = {"rule_id": "vitamin_d", "name": "Vitamin D status genes (CYP2R1, GC): genotype note", "former_recommendation": "vitamin D3 + K2", "evidence_tier": S.EV_ASSOCIATION}
    res["genetic_suggestions"] = S.genetic_suggestions([note], res["lab_status"])      # a genome with the genotype note present
    html = S.render_supplements_html(res)
    assert "Vitamin D3 (cholecalciferol) for a measured low 25(OH)D" in html and "Lab-driven checks" in html and "What the genetic data would suggest" in html and "Your file" in html


# ── the measured value reaches each rule in the rule's own unit, through every door ──
#
# A lab value reaches these rules through a JSON file (units declared under "units" or "unit_system"), a PDF, or a
# structured health record (each row's unit as printed). Each rule compares against a threshold in one unit, so every
# door must hand it the value in that unit, or refuse it. Before 2026-11-22 the PDF and record doors dropped the unit on
# the way (`BloodworkIngestion.labs()`), and the JSON door converted only 25(OH)D and B12, so, for example, a 25(OH)D
# of 40 nmol/L (16 ng/mL, deficient) was read as 40 ng/mL and called "not deficient".

def _through_ingest(*, pages=None, records=None):
    """Synthetic page text or record rows, through the ingest boundary and the bloodwork layer, as the pipeline runs them."""
    from wellness.bloodwork_ingest import (
        BloodworkIngestion,
        BloodworkState,
        _markers_from_lab_values,
        _markers_from_pages,
    )
    if pages is not None:
        markers, _ = _markers_from_pages(list(pages), "synthetic.pdf")
        fmt = "PDF"
    else:
        markers, _ = _markers_from_lab_values(records, "synthetic.xml", fmt="health record")
        fmt = "health record"
    ing = BloodworkIngestion(BloodworkState.PARSE_OK, markers, "synthetic", fmt, {})
    return bw.compare_bloodwork(ing, None, None, {"sex": "male", "age": 40})


def _row(stack, marker):
    return next(s for s in stack["lab_status"] if s["marker"] == marker)


def _record(label, value, unit):
    from types import SimpleNamespace
    return SimpleNamespace(label=label, value=value, unit=unit, ref_low=None, ref_high=None, source_page=None)


def test_a_pdf_25ohd_in_nmol_per_liter_is_read_in_ng_per_ml():
    stack = S.build_supplement_stack(bloodwork_result=_through_ingest(pages=["Vitamin D, 25-Hydroxy\n40 nmol/L\n"]))
    row = _row(stack, "vitamin_d")
    assert row["state"] == "low" and row["value"] == pytest.approx(40 / 2.496, abs=1e-3)
    card = next(c for c in stack["tiers"][S.TIER_RECOMMENDED] if c["rule_id"] == "lab_vitamin_d")
    assert card["measured"]["as_reported"] == {"value": 40.0, "unit": "nmol/L"}
    assert "reported as 40 nmol/L" in card["reasoning"]


def test_a_health_record_folate_in_nmol_per_liter_is_read_in_ng_per_ml():
    stack = S.build_supplement_stack(bloodwork_result=_through_ingest(records=[_record("Folate", 5.0, "nmol/L")]))
    row = _row(stack, "folate")
    assert row["state"] == "low" and row["value"] == pytest.approx(5 / 2.266, abs=1e-3)
    assert "lab_folate" in {c["rule_id"] for c in stack["tiers"][S.TIER_INDICATED]}


def test_a_json_magnesium_declared_in_mmol_per_liter_is_converted(tmp_path):
    """0.6 mmol/L is 1.46 mg/dL: low, and above the 1.2 mg/dL prompt-care line, so a product card, not the
    "check the unit" card that reading 0.6 as mg/dL gave."""
    stack = S.build_supplement_stack(bloodwork_result=_labs(tmp_path, magnesium=0.6, units={"magnesium": "mmol/L"}))
    row = _row(stack, "magnesium")
    assert row["state"] == "low" and row["value"] == pytest.approx(0.6 * 2.4305, abs=1e-3)
    assert "lab_magnesium" in {c["rule_id"] for c in stack["tiers"][S.TIER_RECOMMENDED]}


def test_a_json_si_file_reads_folate_and_magnesium_in_si(tmp_path):
    stack = S.build_supplement_stack(bloodwork_result=_labs(tmp_path, folate=5, magnesium=0.8, unit_system="si"))
    assert _row(stack, "folate")["state"] == "low"
    assert _row(stack, "magnesium")["state"] == "not_deficient"
    assert _row(stack, "magnesium")["value"] == pytest.approx(0.8 * 2.4305, abs=1e-3)


def test_an_unknown_unit_is_refused_through_every_door(tmp_path):
    """Fail closed: a value whose unit is not one of its marker's known units is never read as the default unit."""
    from_pdf = S.build_supplement_stack(bloodwork_result=_through_ingest(pages=["Ferritin\n25 IU/mL\n"]))
    from_record = S.build_supplement_stack(bloodwork_result=_through_ingest(records=[_record("Ferritin", 25.0, "IU/mL")]))
    from_json = S.build_supplement_stack(bloodwork_result=_labs(tmp_path, ferritin=25, units={"ferritin": "IU/mL"}))
    for stack in (from_pdf, from_record, from_json):
        row = _row(stack, "ferritin")
        assert row["state"] == "unit_not_recognised" and row["unit"] == "IU/mL"
        assert "lab_ferritin" not in {c["rule_id"] for t in stack["tiers"].values() for c in t}


@pytest.mark.parametrize("unit", ["ug/L", "µg/L", "μg/L", "mcg/L", "ng/ml", "NG/ML"])
def test_spellings_of_the_same_unit_are_the_same_unit(unit):
    stack = S.build_supplement_stack(bloodwork_result=_through_ingest(records=[_record("Ferritin", 25.0, unit)]))
    row = _row(stack, "ferritin")
    assert row["state"] == "low" and row["value"] == 25.0


def test_b12_in_ng_per_liter_is_pg_per_ml():
    stack = S.build_supplement_stack(bloodwork_result=_through_ingest(records=[_record("Vitamin B12", 150.0, "ng/L")]))
    assert _row(stack, "vitamin_b12")["state"] == "low" and _row(stack, "vitamin_b12")["value"] == 150.0


def test_crp_is_not_touched_by_the_rule_units():
    """The conversion is limited to the six rule markers: CRP's canonical unit is mg/L, and converting it is the
    double-conversion trap the ingest boundary's docstring describes."""
    from wellness.bloodwork_ingest import (
        BloodworkIngestion,
        BloodworkState,
        _markers_from_lab_values,
    )
    markers, _ = _markers_from_lab_values([_record("CRP", 0.9, "mg/L")], "synthetic.xml", fmt="health record")
    assert BloodworkIngestion(BloodworkState.PARSE_OK, markers, "s", "health record", {}).labs()["crp"] == 0.9


def test_every_rule_unit_is_its_markers_catalog_unit():
    from wellness import lab_units as LU
    for rid, r in S.LAB_RULES.items():
        assert LU.normalize_unit(r["unit"]) == LU.normalize_unit(LU.canonical_unit(r["marker"])), rid
        assert LU.factor(r["marker"], r["unit"]) == 1.0, rid


def test_the_conversion_factors_agree_with_the_rest_of_the_program():
    from wellness import lab_units as LU
    from wellness import vitamin_d_dosing as V
    assert LU.factor("vitamin_d", "nmol/L") == pytest.approx(bw._SI_TO_US["vitamin_d"][1])
    assert LU.factor("vitamin_b12", "pmol/L") == pytest.approx(bw._SI_TO_US["vitamin_b12"][1])
    assert LU.factor("vitamin_d", "nmol/L") == pytest.approx(1 / V.NMOL_PER_NG, rel=1e-3)
