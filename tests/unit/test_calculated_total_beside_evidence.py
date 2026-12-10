# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The calculated total is shown beside the evidence-qualified figure, labeled, and changes no total (project, 2026-12-01).

His words: "the economic values are hidden. even if we calculate it it should be front and center in the section." The program computed a
projected personal total (`econ.totals.projected_value`) and printed it only inside a table of Part 2; the top of the report and the head of
Part 2 read "$0" alone. Synthetic inputs only; no run touches any person's data.
"""
from __future__ import annotations

import re

from core.privacy_mode import ExecutionMode, active_mode, set_active_mode

_LABEL = "Calculated from published data"
_TILE = "Calculated for this genome"


def _report(mt):
    from report import renderers as R_
    prev = active_mode()
    set_active_mode(ExecutionMode.PERSONAL_LOCAL)
    try:
        return R_.build_html_report(
            tier1_results=[], apoe_genotype=None, ai_results={}, exec_summary=None, dna_filepath="/synthetic/t.vcf.gz",
            no_ai=True, model="none", economics_result={}, voi_result={"available": True, "modeled_total": mt})
    finally:
        set_active_mode(prev)


def _mt(research=120.0):
    return {"available": True, "evidence_supported_value": 0.0, "research_value": research, "evidence_zero_kind": "not_established"}


def test_the_calculated_tile_is_on_page_one_and_at_the_head_of_part_two():
    html = _report(_mt())
    assert html.count(_TILE) >= 2, "the calculated figure must appear in the hero banner and at the head of Part 2"


def test_the_calculated_tile_carries_the_provenance_label_and_the_not_clinically_supported_words():
    html = _report(_mt())
    i = html.index(_TILE)
    block = html[i:i + 1500]
    # mostly assumptions (research 120 of a total that is all research value), so the tile is labeled Estimated, not Calculated from published data
    assert "Estimated" in block and "mostly assumptions" in block
    assert "not clinically supported" in block.lower()
    assert "never added to the evidence-qualified figure" in block.lower()


def test_the_figure_is_the_projected_total_not_a_second_computation():
    from econ.totals.projected_value import projected_values
    expect = projected_values({}, _mt(120.0))["total"]["value"]
    html = _report(_mt(120.0))
    i = html.index(_TILE)
    text = re.sub(r"<[^>]+>", " ", html[i:i + 1500])
    assert f"${expect:,.0f}" in text


def test_a_failure_building_the_total_prints_no_tile_and_breaks_nothing(monkeypatch):
    import econ.totals.projected_value as pv

    def boom(*a, **k):
        raise RuntimeError("synthetic failure")
    monkeypatch.setattr(pv, "projected_values", boom)
    from report.calculated_total import tile_html
    assert tile_html({}, _mt()) == ""


# ── a value on every row ─────────────────────────────────────────────────────────────────────────────────────────────────────────

def _entry(state, finding="F", projected=None, sound_text="Not able to be computed soundly", **kw):
    return {"finding": finding, "gene": "", "state": state, "projected_value": projected, "sound_value": None, "sound_text": sound_text, **kw}


def _table(entries, monkeypatch):
    import econ.totals.projected_value as pv
    monkeypatch.setattr(pv, "projected_values", lambda *a, **k: {"entries": entries, "total": {"value": 0.0}})
    from report.calculated_total import by_finding_html
    return by_finding_html({}, {})


def test_every_finding_has_a_row_and_a_calculated_cell_and_none_says_not_valued(monkeypatch):
    entries = [_entry("assumption_based", "A", 4277.0), _entry("computed_zero", "B", 4368.0, "Computed: zero from the published evidence"),
               _entry("held_not_supported", "C", 8852.0), _entry("conditional", "D", 24.64), _entry("no_model_yet", "E"),
               _entry("counted_elsewhere", "G"), _entry("reproductive", "H"), _entry("population_average", "I", 1.25)]
    html = _table(entries, monkeypatch)
    assert html.count("<tr>") == len(entries) + 1            # header row plus one per finding
    assert "not valued" not in html.lower()
    assert "$4,277" in html and "$8,852" in html and ("$24.64" in html or "$25" in html)


def test_a_measured_null_prints_the_contradicted_figure_beside_the_zero_labeled(monkeypatch):
    """PROJECT DECISION 2026-12-02 ("Show it, labeled"), reversing the 2026-09-24/10-24 rule that kept the contradicted figure off the page."""
    html = _table([_entry("computed_zero", "OPRM1", 4368.0, "Computed: zero from the published evidence (measured null)")], monkeypatch)
    assert "zero" in html.lower() and "$4,368" in html
    assert "contradicted by a measured null; never summed" in html and "Calculated from published data" in html


def test_the_contradicted_figure_is_in_no_total():
    from econ.totals.projected_value import projected_values
    econ = {"findings_with_economics": [{"finding": "OPRM1 finding", "gene": "OPRM1"}]}
    assert projected_values(econ, {"wtp": 118_891.36})["total"]["value"] >= 0.0       # anti-vacuity: the total builds
    from report.calculated_total import _SUMMED
    assert "computed_zero" not in _SUMMED


def test_figures_carry_a_provenance_label_and_a_held_one_is_never_summed(monkeypatch):
    html = _table([_entry("held_not_supported", "C", 8852.0), _entry("population_average", "D", 1.25)], monkeypatch)
    assert "Calculated from published data" in html and "Estimated" in html          # a placeholder or held model is Estimated (E-03)
    assert "never summed" in html


def test_a_row_with_no_model_says_so_and_invents_no_number(monkeypatch):
    html = _table([_entry("no_model_yet", "HFE")], monkeypatch)
    assert "No model yet" in html and "$" not in html.split("<tbody>")[1]


# ── the longer-run model views ───────────────────────────────────────────────────────────────────────────────────────────────

_STATE = {"established": False, "reason": "no finding in the value-of-information model carries a priced value"}


def _voi():
    return {"available": True,
            "health_capital": {"available": True, "monetized_gain": 2669, "src": "Grossman (1972)"},
            "real_option": {"available": True, "value_test_now": -599, "option_value_of_waiting": 294, "src": "Dixit & Pindyck (1994)",
                            "recommendation": "deferring ~5 year(s) is modeled as marginally better", "voi_state": _STATE},
            "behavioral": {"available": True, "prospect_theory_value": -1505, "adoption_gap": -117, "src": "Kahneman & Tversky (1979)"}}


def test_the_model_views_show_each_figure_with_its_state_and_no_verdict():
    from report.calculated_total import model_views_html
    html = model_views_html(_voi())
    for fig in ("$2,669", "-$599", "-$1,505"):
        assert fig in html
    assert "Calculated from published data" in html
    assert "no finding in the value-of-information model carries a priced value" in html.replace("N", "n", 1) or "carries a priced value" in html
    assert "marginally better" not in html and "Worth doing" not in html


def test_a_degenerate_timing_row_says_so_and_the_header_does_not_cover_rows_with_a_positive_input_d_a_116():
    """D-A-116: the header said "the figures below are the cost of the test set against nothing" over rows with a positive gain, while the timing row
    (exactly minus the test price) was the only degenerate one. The row says it; the header names which rows it covers."""
    from report.calculated_total import model_views_html
    html = model_views_html(_voi())
    assert html.count("Degenerate: no finding carries a priced value, so this equals minus the test price") == 2          # value now, option value
    assert "The figures below are therefore" not in html and "timing rows marked degenerate" in html
    only_hc = model_views_html({"health_capital": _voi()["health_capital"]})
    assert "Degenerate" not in only_hc


def test_no_model_views_print_nothing():
    from report.calculated_total import model_views_html
    assert model_views_html({}) == ""


# ── the ledger prints as cards ───────────────────────────────────────────────────────────────────────────────────────────────

def _ledger_html():
    from report.renderers import build_qualified_economics_html
    from tools.econ_reference_scenario import build
    return build_qualified_economics_html(build()["qualified"])


def test_the_ledger_has_one_print_card_per_row_and_the_full_table_stays_for_the_screen():
    html = _ledger_html()
    rows = html.split('econ-ledger-table')[1].split('</tbody>')[0].count("<tr")
    cards = html.count('class="econ-ledger-card"')
    assert cards >= 1 and cards in (rows, rows - 1), (cards, rows)


def test_the_print_stylesheet_hides_the_wide_table_and_shows_the_cards():
    from report.components.report_css import REPORT_CSS as css
    assert ".econ-ledger-cards{display:none;" in css
    printed = css.split("@media print{", 1)[1]
    assert ".econ-ledger-table{display:none!important}" in printed and ".econ-ledger-cards{display:block}" in printed


def test_a_card_carries_the_figure_the_qualification_and_the_reason():
    html = _ledger_html()
    card = html.split('class="econ-ledger-card"')[1].split("</div></div>")[0]
    assert "econ-qual-" in card and "booked:" in card and "comparator:" in card


def test_the_markov_figure_is_shown_as_a_generic_cohort_model_not_this_genomes_value():
    from report.calculated_total import model_views_html
    v = _voi()
    v["markov"] = {"available": True, "nmb_at_wtp": 56257.21, "incremental_cost": -2765.97}
    html = model_views_html(v)
    assert "$56,257" in html and "-$2,766" in html
    assert "not this genome" in html and "no genomic mechanism" in html


# ── a finding with a labeled estimate never reads "No model yet" (project, 2026-11-29: estimate, don't refuse) ────────────────────────

_EST = {"kind": "prss1", "genes": ["PRSS1"], "label": "Calculated from published data", "value_usd": 1234.0, "flag": "estimate",
        "text": "Expected lifetime value of surveillance: $1,234 per carrier", "basis": "a stated-assumption model, cited"}


def test_a_value_the_entry_carries_prints_on_its_row_instead_of_no_model_yet(monkeypatch):
    shown = [{"label": "Calculated from published data", "text": "Expected value $77 per carrier", "basis": "a cited model"}]
    html = _table([_entry("no_model_yet", "HFE modifier", shown_values=shown)], monkeypatch)
    assert "Expected value $77 per carrier" in html and "Calculated from published data" in html
    assert "No model yet" not in html


def test_the_whole_path_a_row_with_an_estimate_never_prints_no_model_yet():
    """Real `projected_values` over an economics payload and a modeled total that carries the row estimate: the table prints the estimate."""
    from report.calculated_total import by_finding_html
    econ = {"findings_with_economics": [{"finding": "PRSS1 pathogenic", "gene": "PRSS1"}]}
    html = by_finding_html(econ, {"row_estimates": [_EST], "wtp": 118_891.36})
    assert "PRSS1 pathogenic" in html
    assert "Expected lifetime value of surveillance: $1,234 per carrier" in html
    assert "No model yet" not in html


def test_an_entry_that_reached_the_table_without_its_estimate_gets_the_matching_one(monkeypatch):
    from report.calculated_total import _with_row_estimates
    e = _entry("no_model_yet", "PRSS1 pathogenic", gene="PRSS1")
    (out,) = _with_row_estimates([e], {"row_estimates": [_EST]})
    assert out["shown_values"][0]["estimate"] == "prss1"
    (other,) = _with_row_estimates([_entry("no_model_yet", "HFE carrier", gene="HFE")], {"row_estimates": [_EST]})
    assert not other.get("shown_values")                       # an estimate lands only on its own row
    valued = _entry("assumption_based", "PRSS1 pathogenic", 500.0, gene="PRSS1")
    (same,) = _with_row_estimates([valued], {"row_estimates": [_EST]})
    assert not same.get("shown_values")                        # a row with a figure of its own takes no second one


def test_an_estimate_is_in_no_total():
    from econ.totals.projected_value import projected_values
    econ = {"findings_with_economics": [{"finding": "PRSS1 pathogenic", "gene": "PRSS1"}]}
    with_est = projected_values(econ, {"row_estimates": [_EST], "wtp": 118_891.36})
    without = projected_values(econ, {"wtp": 118_891.36})
    assert with_est["total"]["value"] == without["total"]["value"]


def test_a_placeholder_figure_is_labeled_estimated_never_calculated_from_published_data(monkeypatch):
    """E-03 (RC7 G1): "Calculated from published data" printed beside the words "Placeholder estimate (assumption)". A figure on a curated
    placeholder, an unconfirmed call or a held model is an estimate; only a figure from published inputs is a calculation from them."""
    for state in ("assumption_based", "call_not_established", "held_not_supported", "conditional"):
        html = _table([_entry(state, "F", 500.0)], monkeypatch)
        cell = html.split("<tbody>")[1]
        assert 'data-prov="estimated"' in cell and 'data-prov="computed"' not in cell, state
    html = _table([_entry("population_average", "F", 1.25)], monkeypatch)
    assert 'data-prov="computed"' in html.split("<tbody>")[1]          # a published average keeps its own label


def _stub_entry(finding, gene, ptr, state="computed_zero", value=None, source=""):
    return {"finding": finding, "gene": gene, "state": state, "projected_value": value, "pointer": ptr, "source": source, "shown_values": None,
            "why": "", "label": "x", "projected_terms": None, "assumptions": [], "sound_value": None, "sound_text": ""}


def test_two_names_for_one_decision_are_listed_once_and_summed_once(monkeypatch):
    from econ.totals import projected_value as pv
    """E-01 / D-A-113 ("each finding once"): OPRM1 was two entries (neurochemistry table and addiction panel) for one decision, with two different
    scenario input sets; a gene's different drugs stay apart. The kept entry is the one that cites a source and names the other."""
    es = {"OPRM1 A118G": _stub_entry("OPRM1 A118G", "OPRM1", "'OPRM1-guided naltrexone'", source="Kranzler 2013"),
          "OPRM1 variant": _stub_entry("OPRM1 variant", "OPRM1", "'OPRM1-guided naltrexone'"),
          "CYP2D6 codeine": _stub_entry("CYP2D6 codeine", "CYP2D6", "codeine route", "assumption_based", 54.0),
          "CYP2D6 TCA": _stub_entry("CYP2D6 TCA", "CYP2D6", "tricyclic route", "assumption_based", 10.0),
          "VKORC1 a": _stub_entry("VKORC1 a", "VKORC1", "warfarin dosing", "assumption_based", 5.0),
          "VKORC1 b": _stub_entry("VKORC1 b", "VKORC1", "warfarin dosing", "assumption_based", 7.0, source="CPIC")}
    monkeypatch.setattr(pv, "entry_for", lambda r, m, model=None: dict(es[r["finding"]]))
    out = pv.projected_values({"findings_with_economics": [{"finding": k} for k in es]}, {"wtp": 118_891.36})
    names = [e["finding"] for e in out["entries"]]
    assert names == ["OPRM1 A118G", "CYP2D6 codeine", "CYP2D6 TCA", "VKORC1 b"] and out["n_entries"] == 4
    assert out["entries"][0]["also_listed_as"] == ["OPRM1 variant"] and out["entries"][3]["also_listed_as"] == ["VKORC1 a"]
    assert out["total"]["projected_findings"] == 54.0 + 10.0 + 7.0                         # the duplicate VKORC1 row's 5.0 is not summed again


def test_a_decision_priced_by_two_published_models_is_counted_once_in_the_assessment():
    """E-15 / D-A-113: the assessment counted labels, so one decision priced by two published models (the antidepressant selection, Ghanbarian 2023
    and the PREPARE estimate) was two, beside two different drugs of one gene (which stay two) and a distinct risk with a parenthetical of its own."""
    from econ.qualification.monetization_state import assessment, decision_name
    rows = [("excluded", "CYP2C19 (Pharmacogenomic-guided antidepressant selection (Ghanbarian 2023, 20-year model))", "DEMONSTRATED_NULL"),
            ("excluded", "CYP2C19 (Pharmacogenomic-guided antidepressant selection (PREPARE psychiatry estimate))", "DEMONSTRATED_NULL"),
            ("excluded", "CYP2D6 Intermediate Metabolizer (IM) (codeine / tramadol)", "NOT_ASSESSABLE"),
            ("excluded", "CYP2D6 Intermediate Metabolizer (IM) (tricyclic antidepressants)", "NOT_ASSESSABLE"),
            ("excluded", "vitamin D (at age 45)", "DEMONSTRATED_NULL")]
    inv = {"rows": [{"where": w, "label": label, "state": st, "value": None} for w, label, st in rows]}
    a = assessment({}, inv)
    assert len(a["reasons"]["SUPPORTED_ZERO_OR_NEGATIVE"]) == 2 and len(a["reasons"]["TECHNICALLY_UNRESOLVED"]) == 2
    assert a["n_unquantified"] == 2 and decision_name("MR: BMI → CAD (RR 1.07)") == "MR: BMI → CAD (RR 1.07)"


def test_prevalence_and_no_value_rows_stay_in_the_calculated_total_and_the_split_says_so_d_a_103_d_a_109(monkeypatch):
    """The coordinator's ruling (2026-12-02): a scenario whose chance is the curated population prevalence (D-A-109) and a row whose own verdict
    says no value (D-A-103) STAY in the calculated total, which is labeled calculated and is never the evidence-qualified figure. The total shows the
    split; a scenario that uses the genotype's own chance is neither. Disjoint, no-value first."""
    from econ.totals import projected_value as pv

    def ent(name, state, value, why="", inputs=None):
        return {**_stub_entry(name, "", "", state, value), "why": why, "projected_terms": {"inputs": inputs or {}, "net": value}}
    es = {"prev": ent("prev", "assumption_based", 100.0, inputs={pv.PREVALENCE_INPUT: 0.12}),
          "none": ent("none", "assumption_based", 50.0, why="No disease model of its own yet", inputs={pv.PREVALENCE_INPUT: 0.05}),
          "nochange": ent("nochange", "conditional", 40.0, why="A guideline: the genotype does not change prevention", inputs={}),
          "own": ent("own", "assumption_based", 7.0, inputs={"chance it arises (this genotype's own risk)": 0.4}),
          "cond": ent("cond", "conditional", 3.0, why="valued once the decision arises")}
    monkeypatch.setattr(pv, "entry_for", lambda r, m, model=None: dict(es[r["finding"]]))
    out = pv.projected_values({"findings_with_economics": [{"finding": k} for k in es]}, {"wtp": 118_891.36, "evidence_supported_value": 0.0})
    t = out["total"]
    assert t["projected_findings"] == 100.0 + 50.0 + 40.0 + 7.0 + 3.0 and t["n_projected_findings"] == 5 and t["evidence_supported"] == 0.0
    assert t["of_which"] == {"no_value_verdict": {"value": 90.0, "n": 2}, "population_prevalence": {"value": 100.0, "n": 1},
                             "person_specific": {"value": 10.0, "n": 2}}
    assert all(e["state"] in ("assumption_based", "conditional") for e in out["entries"])            # none is demoted


def test_the_tile_and_the_basis_sentence_print_the_split():
    from report.calculated_total import basis_sentence
    total = {"n_projected_findings": 5, "share_on_assumptions": 1.0,
             "of_which": {"no_value_verdict": {"value": 90.0, "n": 2}, "population_prevalence": {"value": 100.0, "n": 1},
                          "person_specific": {"value": 10.0, "n": 2}}}
    t = basis_sentence(total)
    assert "$100 rests on population prevalence, not your genotype" in t and "$90 on rows whose evidence verdict is no value" in t
    assert "Never added to the evidence-qualified figure." in t
    assert "Of the calculated figure" not in basis_sentence({"n_projected_findings": 1, "share_on_assumptions": 0.0,
                                                           "of_which": {"person_specific": {"value": 5.0, "n": 1}}})


def test_a_curated_row_with_its_genotypes_own_chance_uses_it_instead_of_the_prevalence_and_says_so_d_a_109():
    from econ.totals import projected_value as pv
    from econ.totals.health_economics import curated_projection
    base = {"curated_outcome_value": 10_000.0, "curated_qaly_gain": 1.0, "prevalence": 0.12, "intervention_cost": 100.0, "category": "Pharmacogenomic / genomic"}
    pop, own = curated_projection(base), curated_projection({**base, "personal_chance": 0.5})
    assert pv.PREVALENCE_INPUT in pop["inputs"] and pv.PREVALENCE_INPUT not in own["inputs"]
    assert own["inputs"]["chance it arises (this genotype's own risk)"] == 0.5 and own["net"] > pop["net"]


def test_a_finding_the_excluded_list_holds_twice_is_one_decision_in_the_assessment_d_a_113():
    """D-A-113: VKORC1 sat in the excluded list as its phenotype row and as the top-drug row ("prescribing guidance applies") for the same genes
    and the same reason, so "3 clinically actionable, economically unquantified" was two findings. The same genes and reason count once."""
    from econ.qualification.monetization_state import assessment
    reason = "actionable finding with no economic anchor"
    mt = {"excluded": [{"label": "VKORC1 Intermediate Warfarin Sensitivity", "genes": ["VKORC1"], "reason": reason},
                       {"label": "VKORC1 — top-drug actionable (warfarin)", "genes": ["VKORC1"], "reason": reason},
                       {"label": "SLCO1B1 Decreased Function (simvastatin)", "genes": ["SLCO1B1"], "reason": reason},
                       {"label": "CYP2D6 IM (codeine)", "genes": ["CYP2D6"], "reason": reason},
                       {"label": "CYP2D6 IM (tricyclics)", "genes": ["CYP2D6"], "reason": "no disease model of its own yet"}]}
    inv = {"rows": [{"where": "excluded", "label": e["label"], "state": "ACTIONABLE_FINDING_NO_ECONOMIC_ANCHOR", "value": None}
                    for e in mt["excluded"][:4]]}
    a = assessment(mt, inv)
    assert len(a["reasons"]["ACTIONABLE_ECONOMICALLY_UNQUANTIFIED"]) == 3 and a["n_unquantified"] == 3
    assert "3 clinically actionable, economically unquantified" in a["sentence"]


def test_two_drugs_of_one_gene_stay_two_decisions_in_the_assessment_d_a_113():
    from econ.qualification.monetization_state import assessment
    reason = "actionable finding with no economic anchor"
    rows = ["CYP2D6 Intermediate Metabolizer (IM) (codeine / tramadol)", "CYP2D6 Intermediate Metabolizer (IM) (tricyclic antidepressants)"]
    mt = {"excluded": [{"label": r, "genes": ["CYP2D6"], "reason": reason} for r in rows]}
    inv = {"rows": [{"where": "excluded", "label": r, "state": "ACTIONABLE_FINDING_NO_ECONOMIC_ANCHOR", "value": None} for r in rows]}
    assert assessment(mt, inv)["n_unquantified"] == 2


def test_the_calculated_total_shows_the_kinds_it_adds_s04():
    """S-04: the total added the evidence-supported value, the research models' rows and the projected scenarios, three kinds of figure, as one
    number. The sentence beside it names each kind and its part; one kind alone adds no clause."""
    from report.calculated_total import basis_sentence
    mixed = {"n_projected_findings": 4, "share_on_assumptions": 1.0, "evidence_supported": 0.0, "research_rows": 2396.4, "projected_findings": 24333.0}
    t = basis_sentence(mixed)
    assert "It adds $2,396 from research models, $24,333 projected scenarios (Estimated)." in t and "evidence-supported" not in t
    assert "It adds" not in basis_sentence({"n_projected_findings": 1, "share_on_assumptions": 1.0, "evidence_supported": 0.0, "research_rows": 0.0,
                                            "projected_findings": 100.0})


def test_a_duplicate_names_measured_null_figure_is_not_dropped_with_its_row_e01_regression(monkeypatch):
    """Batch 36's smoke (HG006): two names for the OPRM1-guided naltrexone decision, each a measured null with its own contradicted figure ($4,368 from
    the neurochemistry table, $2,446 from the addiction panel). Listing the decision once dropped the second name's figure from four pages. The kept
    row now carries it, labeled and never summed, so each figure is printed once, on the one row, and the page text prints it wherever the row prints."""
    from econ.totals import projected_value as pv
    from report import economic_opportunity as EO

    def ent(name, value, source):
        return {**_stub_entry(name, "OPRM1", "'OPRM1-guided naltrexone' (a measured null)", "computed_zero", value, source),
                "sound_value": 0.0, "sound_text": "Computed: zero from the published evidence (measured null)", "assumptions": [],
                "projected_terms": {"inputs": {}, "net": value}}
    es = {"OPRM1 A118G": ent("OPRM1 A118G", 4368.0, "Kranzler 2013"), "OPRM1 variant": ent("OPRM1 variant", 2446.0, "")}
    monkeypatch.setattr(pv, "entry_for", lambda r, m, model=None: dict(es[r["finding"]]))
    out = pv.projected_values({"findings_with_economics": [{"finding": k} for k in es]}, {"wtp": 118_891.36})
    assert len(out["entries"]) == 1 and out["entries"][0]["finding"] == "OPRM1 A118G" and out["entries"][0]["also_listed_as"] == ["OPRM1 variant"]
    texts = [v["text"] for v in out["entries"][0]["shown_values"]]
    assert "Also listed as OPRM1 variant: $2,446 contradicted by a measured null; never summed" in texts
    rows = " ".join(EO.appraisal_parts([], None, out)["findings_rows"])
    plain = re.sub(r"<[^>]+>", " ", rows)
    assert "$4,368" in plain and "$2,446 contradicted by a measured null; never summed" in plain
    from report.calculated_total import numeric_cells
    assert "$2,446" in " ".join(numeric_cells(out["entries"][0])) and "$4,368" in " ".join(numeric_cells(out["entries"][0]))
    assert out["total"]["projected_findings"] == 0.0                                                   # a measured null is no term of the sum


def test_a_scenario_whose_source_is_flagged_misattributed_says_its_inputs_are_unsourced_e19():
    """E-19: Table 1 printed the scenario's inputs (25,000; 0.6) beside "Source: MISATTRIBUTED + SOURCE-GENRE MISMATCH" with no word that the inputs
    are therefore unsourced. The scenario is still calculated and shown, never refused, and its assumptions now say so."""
    from econ.totals.projected_value import entry_for
    base = {"finding": "OPRM1 A118G", "gene": "OPRM1", "category": "Neurochemistry", "curated_outcome_value": 25000.0, "curated_qaly_gain": 0.6,
            "prevalence": 0.12, "intervention_cost": 200.0}
    flagged = entry_for({**base, "src": "MISATTRIBUTED + SOURCE-GENRE MISMATCH. Kranzler et al. (2013) is Addiction Biology"}, {})
    clean = entry_for({**base, "src": "Kranzler et al. (2013) Addiction Biology"}, {})
    assert flagged["projected_value"] == clean["projected_value"] and flagged["projected_value"] is not None
    assert any("UNSOURCED placeholders" in a for a in flagged["assumptions"]) and not any("UNSOURCED" in a for a in clean["assumptions"])


def test_the_value_of_information_using_estimated_values_is_shown_labeled_and_not_established_l11(monkeypatch):
    """L11: the evidence rule says the value of information is not established when no finding carries a priced value, and that stays. Beside it, one
    labeled line computes it with the calculated total in place of the missing priced values, less the test price charged (0 where the sequencing is
    sunk): Estimated, not established, in no total."""
    from econ.totals import projected_value as pv
    from report.calculated_total import model_views_html
    es = {"A": {**_stub_entry("A", "G", "", "assumption_based", 1000.0), "projected_terms": {"inputs": {}, "net": 1000.0}},
          "B": {**_stub_entry("B", "H", "", "assumption_based", 234.0), "projected_terms": {"inputs": {}, "net": 234.0}}}
    monkeypatch.setattr(pv, "entry_for", lambda r, m, model=None: dict(es[r["finding"]]))
    econ = {"findings_with_economics": [{"finding": "A"}, {"finding": "B"}]}
    voi = _voi()
    voi["modeled_total"] = {"test_cost_charged": 0.0, "sequencing_sunk": True, "wtp": 118_891.36}
    html = model_views_html(voi, econ)
    plain = " ".join(re.sub(r"<[^>]+>", " ", html).split())
    assert "Value of information using estimated values (not established)" in plain and "$1,234" in plain
    assert plain.count("$1,234") == 1          # the figure stands once, in its labeled container; the basis words point to the tile
    assert 'data-prov="estimated"' in html and "the sequencing is sunk and not charged" in plain and "not the evidence-qualified value of information" in plain
    voi["modeled_total"] = {"test_cost_charged": 599.0, "wtp": 118_891.36}
    assert "$635" in " ".join(re.sub(r"<[^>]+>", " ", model_views_html(voi, econ)).split())                   # 1,234 less the 599 charged
    t = pv.projected_values(econ, {"wtp": 118_891.36, "test_cost_charged": 599.0})["total"]["voi_using_estimates"]
    assert t == {"value": 635.0, "calculated_total": 1234.0, "test_price_charged": 599.0, "established": False}
    assert "Value of information using estimated" not in model_views_html(_voi())                           # no economics result: no line
