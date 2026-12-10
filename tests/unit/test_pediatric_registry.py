# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
import copy
import pytest

from risk import pediatric_registry as pr


def test_shipped_registry_is_valid_and_complete():
    doc = pr.load()
    assert len(doc["conditions"]) == 111   # 110 from the evidence map + hereditary hemochromatosis (2026-10-13)
    assert pr.problems(doc) == []


def test_every_held_model_says_why():
    """A held model states its reason; XLH's was empty until 2026-10-31 (decision D-005)."""
    held = [c for c in pr.load()["conditions"] if c["calculation"]["status"] == "modelled_not_wired"]
    assert held and all(str(c["calculation"].get("not_wired_reason") or "").strip() for c in held)


def test_received_entry_needs_header_sources_and_numeric_outputs():
    doc = copy.deepcopy(pr.load())
    doc["conditions"][1]["calculation"]["status"] = "received"   # Noonan: not wired
    p = pr.problems(doc)
    assert any("perspective missing" in x for x in p)
    assert any("output icer is not numeric" in x for x in p)
    assert any("empty without a note" in x for x in p)


def test_value_without_source_is_rejected():
    doc = copy.deepcopy(pr.load())
    c = doc["conditions"][1]["calculation"]
    c["status"] = "received"
    c["inputs"]["uptake"]["value"] = 0.8
    assert any("uptake has a value but no source" in x for x in pr.problems(doc))


def test_top25_pathways_are_loaded_with_shared_modules():
    doc = pr.load()
    paths = [c for c in doc["conditions"] if "pathway" in c]
    assert len(paths) == 25 and len(doc["shared_modules"]) == 9
    assert all(c["pathway"]["status"] == "specification_only" for c in paths)
    original = {5, 19, 27, 35, 39, 44, 48, 58, 64, 70, 99, 11, 17, 18, 66, 69, 93}
    wired = {c["original_rank"] for c in doc["conditions"] if c["calculation"]["status"] == "modeled"}
    assert original <= wired and len(wired) == 58                       # 17 researched models + 39 analyst scenarios + COL2A1 Stickler (2026-10-12) + hereditary hemochromatosis ped111 (2026-10-13)
    held = {c["original_rank"] for c in doc["conditions"] if c["calculation"]["status"] == "modelled_not_wired"}
    # XLH and OTC (X-linked), CHI (assumption-only) and PDE (benefit ignores the result turnaround) + 11 scenarios the screen cannot read
    # + six of the seven rare-disease wave-1 models (2026-10-12): HFI, PCD, NF2, Gaucher, Alagille, NF1 (Stickler's COL2A1 row is priced, its COL11A1 row held)
    assert {52, 86, 91, 92} <= held and {50, 23, 68, 81, 95, 8} <= held and 22 not in held and len(held) == 21
    assert all(c["calculation"].get("not_wired_reason") for c in doc["conditions"] if c["original_rank"] in (86, 91, 92))
    assert all(c["calculation"]["status"] == "awaiting_calculation" for c in doc["conditions"]
               if c["original_rank"] not in wired | held)


def test_pathway_missing_field_is_rejected():
    doc = copy.deepcopy(pr.load())
    next(c for c in doc["conditions"] if "pathway" in c)["pathway"]["comparator"] = ""
    assert any("comparator missing" in x for x in pr.problems(doc))


def test_anchors_are_context_only_and_unpriced():
    doc = pr.load()
    anchors = [a for c in doc["conditions"] for a in c.get("anchors", [])]
    assert len(anchors) >= 15
    assert all(a["is_screening_value"] is False for a in anchors)
    assert all(a["cost_year"] is None for a in anchors if a["unit"].startswith("USD"))


def test_anchor_claiming_screening_value_is_rejected():
    doc = copy.deepcopy(pr.load())
    next(c for c in doc["conditions"] if c.get("anchors"))["anchors"][0]["is_screening_value"] = True
    assert any("is_screening_value false" in x for x in pr.problems(doc))


def test_next25_contract_is_loaded_fail_closed():
    doc = pr.load()
    cs = [c for c in doc["conditions"] if "engine_contract" in c]
    assert len(cs) == 25 and {c["engine_contract"]["economic_route"] for c in cs} == set(pr.CONTRACT_ROUTES)
    assert all(c["engine_contract"]["economic_value"] is None for c in cs)
    # a contract row is awaiting its calculation, except the wave-1 models (NF1, NF2, Gaucher, Alagille), held with a reason
    assert all(c["calculation"]["status"] == "awaiting_calculation" for c in cs if c["original_rank"] not in (8, 68, 81, 95))
    assert all(c["calculation"]["status"] == "modelled_not_wired" and c["calculation"]["not_wired_reason"]
               for c in cs if c["original_rank"] in (8, 68, 81, 95))
    assert doc["next25_contract"]["shared_parameter_contract"]["shared_cost_ledger"]


def test_a_held_route_cannot_carry_a_calculation():
    import copy
    doc = copy.deepcopy(pr.load())
    c = next(x for x in doc["conditions"] if x.get("engine_contract", {}).get("economic_route") == "special_assay_hold")
    c["calculation"]["status"] = "modeled"
    c["calculation"]["assumptions"] = [{"name": "x", "value": 1, "reason": "y"}]
    assert any("may not carry a calculation" in p for p in pr.problems(doc))


def test_rpe65_is_owned_by_lca_not_retinitis_pigmentosa():
    doc = pr.load()
    rp = next(c for c in doc["conditions"] if c["original_rank"] == 9)
    assert rp["engine_contract"]["shares_value_with"] == [69] and rp["calculation"]["status"] == "awaiting_calculation"


def test_analyst_scenarios_are_loaded_unwired_and_recompute():
    import copy
    doc = pr.load()
    sc = [c for c in doc["conditions"] if c.get("analyst_scenario")]
    assert len(sc) == 50 and sorted(c["analyst_scenario"]["ease_rank"] for c in sc) == list(range(51, 91)) + list(range(101, 111))
    assert all(c["analyst_scenario"]["hypothetical"] and not c["analyst_scenario"]["wired"] for c in sc)
    assert all(c["calculation"]["status"] in ("awaiting_calculation", "modeled", "modelled_not_wired") for c in sc)
    bad = copy.deepcopy(doc)
    next(c for c in bad["conditions"] if c.get("analyst_scenario"))["analyst_scenario"]["parameters"]["assay_cost"] = 0.0
    assert any("recomputed" in p for p in pr.problems(bad))


def test_the_stated_mld_scenario_matches_the_notes():
    mld = next(c for c in pr.load()["conditions"] if c.get("analyst_scenario", {}).get("ease_rank") == 76)["analyst_scenario"]["results"]
    assert mld["base"] == -117_520 and mld["triple"] == -73_360 and mld["break_even_assay"] == pytest.approx(-0.425, abs=0.001)


def test_every_wired_parameter_is_cited_and_every_citation_resolves():
    doc, cites = pr.load(), pr.load_citations()
    assert pr.citation_problems(doc, cites) == []
    assert len(cites["pubmed"]) > 250 and not cites["unresolved_pmids"]


def test_a_published_parameter_without_a_citation_is_rejected():
    import copy
    doc = copy.deepcopy(pr.load())
    c = next(x for x in doc["conditions"] if x["original_rank"] == 44)
    p = next(p for p in c["calculation"]["parameters"] if p["tier"] in ("published", "derived"))
    p["sources"] = []
    assert any("has no citation" in x for x in pr.citation_problems(doc, pr.load_citations()))
