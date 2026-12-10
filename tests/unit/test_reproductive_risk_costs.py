# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Owner, 2026-10-21: "make it so this value chart shows up on every report" and "all reproductive risks that are identified in a
person show the cost, even if it's assumption, but label it as such"."""
from __future__ import annotations

import re

import pytest

from econ.reproductive_risk_costs import HYPOTHETICAL_LABEL, reproductive_risk_costs
from risk import carrier_clinical as CC
from risk.carrier import CARRIER_VARIANTS
from risk.family_planning import _RECESSIVE_CARRIER_FREQ as FREQ
from risk.reproductive import analyze_reproductive

_E = {}
for _e in CARRIER_VARIANTS:
    if _e.get("panel_status") != "retired_identity":
        _E.setdefault(_e["gene"], _e)


def _carriers(*genes, dose=1):
    return [dict(_E[g], dosage=dose) for g in genes]


ALL = sorted(_E)


def test_every_identified_risk_gets_one_costed_row_matching_the_report_section():
    cr = {"carriers": _carriers(*ALL), "affected": _carriers("PAH", "HFE", dose=2)}
    out = reproductive_risk_costs(cr, ancestry="European", sex="M")
    scen = analyze_reproductive(cr)["scenarios"]
    assert len(out["rows"]) == out["n_identified"] == len(scen) == len(ALL) + 2
    assert [(r["gene"], r["variant"]) for r in out["rows"]] == [(s["gene"], s["variant"]) for s in scen]
    for r in out["rows"]:
        assert r["test_cost"] > 0, r["gene"]                      # every row carries a cost
        assert r["label"] == HYPOTHETICAL_LABEL and r["assumptions"]
        assert r["additive_to_any_total"] is False and r["beneficiary"] == "prospective_child"
        assert (r["child_cost"] is None) == (r["cost_rung"] == "none")
        if r["child_cost"] is None:
            assert "no cost of the child's condition is registered" in r["child_cost_missing"]


def test_the_chance_follows_the_inheritance_and_the_person():
    pf, (lo, hi) = FREQ["CFTR"]["freq"]["European"], FREQ["CFTR"]["penetrance"]
    rows = {(r["gene"], r["status"]): r for r in reproductive_risk_costs(
        {"carriers": _carriers("CFTR", "F5", "G6PD", "IRF6"), "affected": _carriers("CFTR", dose=2)},
        ancestry="European", sex="F")["rows"]}
    assert rows["CFTR", "carrier"]["p_child"] == pytest.approx(pf * 0.25 * (lo + hi) / 2, rel=1e-5)
    assert rows["CFTR", "affected"]["p_child"] == pytest.approx(pf * 0.5 * (lo + hi) / 2, rel=1e-5)
    assert rows["F5", "carrier"]["p_child"] == 0.5                              # dominant: no partner term
    assert rows["G6PD", "carrier"]["p_child"] == 0.25                           # X-linked, the mother: half of sons
    assert rows["IRF6", "carrier"]["inheritance_class"] == "undeclared"
    male = reproductive_risk_costs({"carriers": _carriers("G6PD")}, ancestry="European", sex="M")["rows"][0]
    assert male["p_child"] < 0.25                                               # the father: only with a carrier partner


def test_costs_come_from_the_engines_own_sources_with_the_rung_named():
    rows = {r["gene"]: r for r in reproductive_risk_costs(
        {"carriers": _carriers("CFTR", "GBA", "HFE", "GALT", "HLA-DQB1", "MEFV")}, ancestry="European")["rows"]}
    assert rows["CFTR"]["cost_rung"] == "canonical_record" and rows["CFTR"]["child_cost_high"] > rows["CFTR"]["child_cost"]
    assert rows["CFTR"]["test_cost"] == 556.60                                  # CPT 81220
    assert rows["GBA"]["cost_rung"] == "averted_outcomes"
    assert rows["HFE"]["cost_rung"] == "monitor_pathway" and rows["HFE"]["test_cost"] == 65.36
    assert rows["GALT"]["cost_rung"] == "pediatric_registry" and "identifying" in rows["GALT"]["child_cost_meaning"]
    assert rows["GALT"]["child_qaly_meaning"] == "QALYs gained by identifying the child early"
    assert rows["HLA-DQB1"]["cost_rung"] == "carrier_economics_placeholder"
    assert rows["MEFV"]["cost_rung"] == "none" and rows["MEFV"]["expected_cost_per_pregnancy"] is None
    r = rows["CFTR"]
    assert r["expected_cost_per_pregnancy"] == pytest.approx(r["p_child"] * r["child_cost"], abs=0.01)


def test_the_value_chart_renders_on_every_surface_even_when_empty():
    from report.economic_opportunity import render_hypothetical_value
    from report.findings_first import render_findings_first
    from report.payload import EconomicsReportPayload
    empty = EconomicsReportPayload()
    for html in (render_hypothetical_value(empty, standalone=True), render_findings_first(empty)):
        assert "HYPOTHETICAL:" in html and "data-econ-illustrative" in html
        assert "No reproductive risk was identified" in html and "No finding of this genome is left uncounted" in html
        assert "Base case (published evidence)" in html and "Scenario (GenomeLens assumptions)" in html


def test_the_reproductive_rows_print_in_the_chart_and_add_to_no_total():
    from report.payload import build_report_payload
    from tools.econ_reference_scenario import artifacts, build
    b = build()
    rows = b["reproductive_risk_costs"]["rows"]
    assert rows
    for name, html in artifacts(b).items():
        assert html.count("HYPOTHETICAL: base case and GenomeLens assumption scenario") == 1, name
        txt = re.sub(r"<[^>]+>", " ", html)
        for r in rows:
            assert f"{r['gene']} {r['variant']}" in txt, (name, r["gene"])
    kw = dict(substitution_econ=b["substitution_econ"], reproductive_econ=b["reproductive_econ"], metadata={"is_synthetic": True})
    args = (b["economics_result"], b["voi_result"], b["personal_econ"], {})
    with_rows = build_report_payload(*args, reproductive_risk_costs=b["reproductive_risk_costs"], **kw)
    without = build_report_payload(*args, **kw)
    assert with_rows.qualified_economics == without.qualified_economics
    assert with_rows.modeled_total == without.modeled_total
    assert with_rows.reproductive_risk_costs["rows"] == rows and without.reproductive_risk_costs == {}


def test_the_pipelines_ancestry_labels_reach_the_frequency_table():
    """pipeline._resolve_ancestry says "Ashkenazi" and "African"; the table says "Ashkenazi Jewish" and "African American"."""
    for label, key in (("Ashkenazi", "Ashkenazi Jewish"), ("African", "African American")):
        [r] = reproductive_risk_costs({"carriers": _carriers("HEXA" if label == "Ashkenazi" else "HBB")}, ancestry=label,
                                      ancestry_provenance="observed")["rows"]
        assert f"registered carrier frequency for {key} ancestry" in r["p_terms"][0], r["p_terms"]


def test_a_woman_with_two_x_linked_copies_passes_one_to_every_son():
    [r] = reproductive_risk_costs({"affected": _carriers("G6PD", dose=2)}, sex="F")["rows"]
    assert r["p_child"] == 0.5


def test_the_sheet_and_the_family_planning_cards_carry_the_costs():
    from report.pages.economics.personal_sheet import render_economic_analysis_html
    from report.payload import EconomicsReportPayload
    from report.renderers import build_family_planning_html
    from risk.family_planning import analyze_family_planning
    assert "HYPOTHETICAL:" in render_economic_analysis_html({}, payload=EconomicsReportPayload())
    cr = {"carriers": _carriers("CFTR", "F5")}
    fp = analyze_family_planning(carrier_result=cr, ancestry="European")
    html = build_family_planning_html(fp, reproductive_risk_costs(cr, ancestry="European"))
    assert html.count("HYPOTHETICAL: cost of this risk") == 2 and "$557" in html


def test_a_dominant_susceptibility_allele_states_no_expected_cost():
    """Final audit C2: 0.5 x the curated cost, with no penetrance, overstated a risk most carriers never develop."""
    from report.economic_opportunity import reproductive_risk_li
    rows = {r["gene"]: r for r in reproductive_risk_costs({"carriers": _carriers("PTPN22", "F5", "CFTR")}, ancestry="European")["rows"]}
    for g in ("PTPN22", "F5"):
        r = rows[g]
        assert r["p_child"] == 0.5 and r["child_cost"] is not None and r["test_cost"] > 0     # transmission, outcome cost and test stay
        assert r["expected_cost_per_pregnancy"] is None and r["expected_value_per_pregnancy"] is None and r["expected_withheld"]
        assert "not stated" in reproductive_risk_li(r)
    assert rows["CFTR"]["expected_cost_per_pregnancy"] > 0                                    # a recessive risk keeps its expectation


def test_only_a_c282y_carrier_is_priced_from_the_c282y_homozygote_model():
    """Final audit M7: the HFE registry row prices a C282Y/C282Y boy; an H63D carrier cannot pass that genotype on."""
    from econ.reproductive_value import value_carrier_findings
    rows = {e["variant"]: e for e in CARRIER_VARIANTS if e["gene"] == "HFE"}
    c282y, h63d = (next(e for v, e in rows.items() if "C282Y" in v), next(e for v, e in rows.items() if "H63D" in v))
    got = {k: reproductive_risk_costs({"carriers": [dict(e, dosage=1)]}, ancestry="European")["rows"][0]
           for k, e in (("c282y", c282y), ("h63d", h63d))}
    assert got["c282y"]["cost_rung"] == "monitor_pathway" and got["c282y"]["child_cost"] is not None
    assert got["h63d"]["cost_rung"] == "none" and got["h63d"]["child_cost"] is None and got["h63d"]["test_cost"] > 0
    assert value_carrier_findings(["HFE"], carrier_rsids=[c282y["rsid"]])["findings"]
    arm = value_carrier_findings(["HFE"], carrier_rsids=[h63d["rsid"]])
    assert not arm["findings"] and "not C282Y" in arm["unpriced"][0]["reason"]


def test_an_allele_that_cannot_make_an_affected_child_states_no_chance_or_cost():
    """Final audit cohort, 2026-10-22: ATP7B K832R (rs1061472, a common polymorphism the engine classifies as of uncertain significance and
    values at zero elsewhere) was priced as a Wilson-disease child at $40,585 in 8 of 10 public couples. CFTR R117H without its poly-T
    reading is the same case. The engine's own rule: such an allele cannot complete an affected genotype."""
    k832r = next(e for e in CARRIER_VARIANTS if e.get("rsid") == "rs1061472")
    [r] = reproductive_risk_costs({"carriers": [dict(k832r, dosage=1)]}, ancestry="European")["rows"]
    assert r["p_child"] is None and r["child_cost"] is None and r["expected_cost_per_pregnancy"] is None
    assert "uncertain significance" in r["child_cost_missing"] and r["test_cost"] > 0
    r117h = [e for e in CARRIER_VARIANTS if e.get("rsid") == "rs78655421"]
    if r117h:
        [r] = reproductive_risk_costs({"carriers": [dict(r117h[0], dosage=1)]}, ancestry="European")["rows"]
        assert r["p_child"] is None and "modifier dependent" in r["child_cost_missing"]
    h1069q = next(e for e in CARRIER_VARIANTS if e.get("rsid") == "rs76151636")                    # the common Wilson disease allele
    [h] = reproductive_risk_costs({"carriers": [dict(h1069q, dosage=1)]}, ancestry="European")["rows"]
    assert h["p_child"] > 0 and h["child_cost"] is not None and h["expected_cost_per_pregnancy"] > 0


def _catalog_significance(rsid):
    return {CC.BIOLOGICAL_VARIANTS[i].significance for i in CC.RSID_TO_CANONICAL.get(rsid, ())}


_DISEASE = {CC.SignificanceState.PATHOGENIC, CC.SignificanceState.LIKELY_PATHOGENIC, CC.SignificanceState.MILD_OR_MODIFYING}
_NON_DISEASE = [e for e in CARRIER_VARIANTS if e.get("panel_status") != "retired_identity" and _catalog_significance(e.get("rsid"))
                and not (_catalog_significance(e.get("rsid")) & _DISEASE)]


@pytest.mark.parametrize("entry", _NON_DISEASE, ids=lambda e: f"{e['gene']}-{e['rsid']}")
@pytest.mark.parametrize("dose", [1, 2])
def test_no_benign_or_uncertain_allele_generates_a_reproductive_cost(entry, dose):
    """Every panel allele the engine does not classify as disease-causing (benign polymorphism, uncertain significance, modifier-dependent,
    risk or susceptibility allele), carried or homozygous: no recessive or X-linked chance of an affected child and no cost of the child's
    condition, and no expected cost for any inheritance. The test that resolves it may stay priced."""
    out = reproductive_risk_costs({"carriers" if dose == 1 else "affected": [dict(entry, dosage=dose)]}, ancestry="European", sex="F")
    for r in out["rows"]:
        assert r["expected_cost_per_pregnancy"] is None and r["expected_value_per_pregnancy"] is None, r
        assert r["additive_to_any_total"] is False
        if r["inheritance_class"] in ("recessive", "x-linked"):
            assert r["p_child"] is None and r["child_cost"] is None, r


def test_the_non_disease_set_is_not_vacuous():
    assert {e["rsid"] for e in _NON_DISEASE} >= {"rs1061472", "rs78655421", "rs6025"}


def test_a_benign_polymorphism_has_no_partner_test_priced_in_the_reports_but_a_modifier_dependent_allele_keeps_its_test():
    """Second reading, 2026-10-23: the genomics summary offered a partner a priced carrier test for ATP7B K832R, which the same report calls benign
    on the person's own row. A common polymorphism leaves no risk for a test to resolve; CFTR R117H (modifier-dependent) keeps its test."""
    from report import economic_opportunity as EO
    k832r = next(e for e in CARRIER_VARIANTS if e.get("rsid") == "rs1061472")
    out = reproductive_risk_costs({"carriers": [dict(k832r, dosage=1)]}, ancestry="European")
    [r] = out["rows"]
    assert r.get("no_risk_to_resolve") is True and r["test_cost"] > 0 and "none is priced" in r["child_cost_missing"]
    assert r["status"] == "common polymorphism, not a disease allele"          # R6 H4: not "carrier (uncertain)" for a benign allele
    rows = EO.appraisal_parts([], out, None)["repro_rows"]
    t = " ".join(rows)
    assert "No test priced: no risk to resolve" in t and "$%s" % f"{r['test_cost']:,.0f}" not in t
    r117h = [e for e in CARRIER_VARIANTS if e.get("rsid") == "rs78655421"]
    if r117h:
        [h] = reproductive_risk_costs({"carriers": [dict(r117h[0], dosage=1)]}, ancestry="European")["rows"]
        assert not h.get("no_risk_to_resolve")
    h1069q = next(e for e in CARRIER_VARIANTS if e.get("rsid") == "rs76151636")
    [d] = reproductive_risk_costs({"carriers": [dict(h1069q, dosage=1)]}, ancestry="European")["rows"]
    assert not d.get("no_risk_to_resolve")


def test_maple_syrup_urine_disease_carries_the_converted_uk_lifetime_cost_with_its_flags_and_citation():
    """E-174, 2026-11-28: the two MSUD founder rows read the registry's cost of identifying a child early, which is $0 (the condition is already
    on newborn screening), as the cost of the child's condition. A PubMed search that day found no US lifetime or annual cost of illness, so the
    figure is the UK model of Bessey et al.: since 2026-11-30 rebuilt from its supplementary Tables S2f, S3a and S3b at the engine's 3%, to the
    health-care sector (`msud_lifetime_cost`; it was Table 1's GBP 432,070 + GBP 531,328 at 1.5% with social care, kept beside it), moved to
    2026 dollars by the engine's own conversion, flagged as a transfer and a lower bound, and no QALY loss (the paper prints none)."""
    from econ.parameters import currency
    from econ.pathways.reproductive import msud_lifetime_cost as M
    from report.economic_opportunity import reproductive_risk_li
    from report.public_export import public_sources
    rows = {r["gene"]: r for r in reproductive_risk_costs(
        {"carriers": _carriers("BCKDHA", "BCKDHB")}, ancestry="Ashkenazi Jewish", ancestry_provenance="observed")["rows"]}
    c = M.screened_child(0.03)
    conv = currency.to_usd(c["health_care_sector"], "GBP", 2012)
    assert 4.6e5 < c["health_care_sector"] < 4.8e5 and 1.0e6 < conv.value < 1.15e6   # GBP ~470,951 x 1.5853 x 1.4281: a unit error would miss by 1,000 times
    for gene in ("BCKDHA", "BCKDHB"):
        r = rows[gene]
        assert r["cost_rung"] == "converted_foreign_cost" and r["child_cost"] == round(conv.value, 2) != 0.0   # not the registry's $0
        assert r["child_cost_high"] is None and r["child_qaly"] is None and r["expected_value_per_pregnancy"] is None
        assert "no QALY loss" in r["child_qaly_meaning"] and "cost alone" in r["value_meaning"]
        assert r["label"] == HYPOTHETICAL_LABEL and r["additive_to_any_total"] is False and r["beneficiary"] == "prospective_child"
        assert r["expected_cost_per_pregnancy"] == pytest.approx(r["p_child"] * r["child_cost"], rel=1e-3)   # p_child is printed to six places
        # flagged: a transfer, the source's perspective and discount rate, the printed intervals (not combined), no QALY loss derived
        text = " | ".join(r["assumptions"])
        for needle in ("A transfer from another health system, not a US price", "found no US lifetime or annual cost of illness",
                       "LOWER BOUND for the health-care sector", "Table S3c", "shown here and not counted", "NOT reproduced",
                       "GBP 432,070", "GBP 531,328", "printed 11,654", "printed 3,391", "taken as dystonic, an assumption", "No interval",
                       "no QALY loss is stated"):
            assert needle in text, (gene, needle)
        assert "discounted at 3.0%" in r["cost_basis"] and "lower bound" in r["child_cost_meaning"]
        # cited beside the figure: author, journal, year, tables, PMID and DOI; the public export keeps the citable part
        assert "Bessey et al., Int J Neonatal Screen 2020;6:93, supplementary Tables S2f, S3a and S3b" in r["cost_basis"] and "PMID 33233828" in r["cost_basis"]
        assert "Bessey 2020, Tables S2f and S3a-S3b, rebuilt at 3%" in r["child_cost_meaning"]
        assert public_sources(r["cost_basis"]) == "PMID 33233828; doi:10.3390/ijns6040093"
        li = reproductive_risk_li(r)
        assert "Bessey 2020, Tables S2f and S3a-S3b" in li and "no QALY loss is registered" in li and "0 QALYs" not in li and "or None" not in li
    # the figure follows the DISEASE, so a third gene of the same condition (DBT, not on the panel yet) gets the same rung and the same cost
    [d] = reproductive_risk_costs({"carriers": [dict(_E["BCKDHA"], gene="DBT", dosage=1)]}, ancestry="European")["rows"]
    assert d["cost_rung"] == "converted_foreign_cost" and d["child_cost"] == rows["BCKDHA"]["child_cost"]


def test_the_us_sourced_rungs_still_come_first_and_the_registry_still_serves_a_condition_with_no_foreign_cost():
    rows = {r["gene"]: r for r in reproductive_risk_costs({"carriers": _carriers("CFTR", "GBA", "HFE", "GALT")}, ancestry="European")["rows"]}
    assert [rows[g]["cost_rung"] for g in ("CFTR", "GBA", "HFE", "GALT")] == ["canonical_record", "averted_outcomes", "monitor_pathway",
                                                                              "pediatric_registry"]


def test_the_family_planning_card_carries_the_flag_and_the_citation_beside_a_converted_cost_and_only_then():
    """Owner, 2026-11-28: an uncertain figure is flagged and cited on or under it. The card prints the expected cost of an MSUD child, so it names the paper and says
    it is not a US price; a card whose cost is a US figure is unchanged."""
    from report.renderers import build_family_planning_html
    from risk.family_planning import analyze_family_planning
    msud = {"carriers": _carriers("BCKDHB")}
    html = build_family_planning_html(analyze_family_planning(carrier_result=msud, ancestry="Ashkenazi Jewish"),
                                      reproductive_risk_costs(msud, ancestry="Ashkenazi Jewish"))
    assert html.count("HYPOTHETICAL: cost of this risk") == 1
    assert "Bessey 2020, Tables S2f and S3a-S3b" in html and "a transfer, not a US price" in html
    cftr = {"carriers": _carriers("CFTR")}
    plain = build_family_planning_html(analyze_family_planning(carrier_result=cftr, ancestry="European"), reproductive_risk_costs(cftr, ancestry="European"))
    assert "a transfer, not a US price" not in plain and "Bessey" not in plain
