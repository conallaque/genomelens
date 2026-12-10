# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""No "not valued" row of the qualified ledger stands without a calculated value or a reason beside it (project, 2026-12-02).

His words, through the coordinator: every finding row in "Economic results - qualified" still printed "expected cost offset: not valued" with no
calculated figure beside it, even where the side-by-side table held a labeled estimate for the same finding. His standing rule: the calculated
value sits BESIDE the "not supported" caveat, labeled, in no total, and nothing calculated is hidden. Synthetic inputs only; no run touches any
person's data.
"""
from __future__ import annotations

import re

import pytest

from econ.totals import projected_value as pv
from report.calculated_total import CalculatedBeside
from report.pages.economics.tables import build_qualified_economics_html, calculated_beside
from tools.econ_reference_scenario import build

_BESIDE = "Calculated for this genome, in no total:"


@pytest.fixture(scope="module")
def scenario():
    return build()


def _with_lookup(scenario, lookup=None):
    lookup = lookup or CalculatedBeside(scenario["economics_result"], (scenario["voi_result"] or {}).get("modeled_total"))
    with calculated_beside(lookup):
        return build_qualified_economics_html(scenario["qualified"])


def _strip_blocks(html: str) -> str:
    """The page without what this change adds: each `econ-calc-beside` span and each count-tile note, found by balanced tags."""
    out, i = "", 0
    pat = re.compile(r'<span class="econ-calc-beside"|<div class="econ-sub" style="font-size:\.78em">Calculated for the rows behind')
    while True:
        m = pat.search(html, i)
        if not m:
            return out + html[i:]
        out += html[i:m.start()]
        tag = "span" if m.group(0).startswith("<span") else "div"
        depth, j = 0, m.start()
        for t in re.finditer(rf"<{tag}\b|</{tag}>", html[m.start():]):
            depth += 1 if t.group(0).startswith("<" + tag) else -1
            if depth == 0:
                j = m.start() + t.end()
                break
        i = j


def test_every_not_valued_value_cell_has_a_calculated_value_or_a_reason_beside_it(scenario):
    html = _with_lookup(scenario)
    # a value cell is "<quantity>: not valued" (the entries and the ledger cards) or a bare "not valued" table cell; a sentence is not a cell
    cell = re.compile(r"(?:expected cost offset|net present value \(benefit minus spending\)|[A-Za-z\u0394 ]+): not valued(?!,)|<td>not valued(?!,)")
    found = list(cell.finditer(html))
    assert found, "anti-vacuity: the reference scenario has rows with no value"
    for m in found:
        assert html[m.end():].startswith('<span class="econ-calc-beside"'), html[m.start():m.end() + 120]


def test_the_ledger_table_and_cards_also_carry_it(scenario):
    html = _with_lookup(scenario)
    assert html.count(_BESIDE) >= 3 * len([r for r in scenario["qualified"].results if r.value is None])


def test_without_the_lookup_the_page_is_what_it_was(scenario):
    base = build_qualified_economics_html(scenario["qualified"])
    assert _BESIDE not in base and "Calculated for the rows behind" not in base
    assert _strip_blocks(_with_lookup(scenario)) == base      # nothing the evidence side prints changes, byte for byte


def test_a_row_with_an_estimate_prints_it_beside_not_valued(scenario, monkeypatch):
    q = scenario["qualified"]
    row = next(r for r in q.results if r.value is None and r.benefit_id.startswith("provisional:gene:monogenic:oprm1"))
    finding = next(x for x in q.as_dict()["results"] if x["benefit_id"] == row.benefit_id)["source_finding"]
    est = [{"label": "Calculated from published data", "text": "Estimate: $321 per carrier, from a cited model", "basis": "a cited paper"}]
    entry = {"finding": finding, "gene": "OPRM1", "state": "no_model_yet", "projected_value": None, "shown_values": est,
             "sound_value": None, "sound_text": "Not able to be computed soundly"}
    monkeypatch.setattr(pv, "projected_values", lambda *a, **k: {"entries": [entry], "total": {"value": 0.0}})
    html = _with_lookup(scenario, CalculatedBeside({}, {}))
    i = html.index("Estimate: $321 per carrier")
    assert "not valued" in html[max(0, i - 700):i]
    assert "Calculated from published data" in html[i - 300:i]


def test_a_row_with_no_estimate_says_why_in_one_line(scenario):
    html = _with_lookup(scenario, CalculatedBeside({}, {}))        # no entries at all: every row falls to a reason
    assert "No calculated value is registered for this row" in html or "pooled quantity" in html
    assert "not valued<" not in html.replace('<span class="econ-calc-beside"', "").replace("not valued<span", "")


def test_the_count_tiles_show_the_calculated_total_of_their_rows(scenario, monkeypatch):
    q = scenario["qualified"]
    d = q.as_dict()
    refused = [x for x, r in zip(d["results"], q.results, strict=True) if r.qualification.status.value == "refused" and x["source_finding"]]
    assert refused, "anti-vacuity: the scenario refuses a finding"
    f = refused[0]["source_finding"]
    entry = {"finding": f, "gene": "", "state": "assumption_based", "projected_value": 100.0, "shown_values": None, "sound_value": None,
             "sound_text": "x"}
    monkeypatch.setattr(pv, "projected_values", lambda *a, **k: {"entries": [entry], "total": {"value": 100.0}})
    html = _with_lookup(scenario, CalculatedBeside({}, {}))
    tile = html.split("Calculated for the rows behind \u201cRefused on policy\u201d")[1][:600]
    assert "$100" in tile and "In no total" in tile
    assert "Calculated from published data" in tile


def test_the_evidence_qualified_figures_and_verdicts_are_unchanged(scenario):
    base = build_qualified_economics_html(scenario["qualified"])
    withc = _with_lookup(scenario)
    def keep(h):
        return re.findall(r'econ-card-v">\s*([^<]+?)\s*<', h)[:2] + re.findall(r'class="econ-badge">([^<]+)<', h)
    assert keep(withc) == keep(base)


# ── the projected table: a "No model yet" cell carries its estimate ───────────────────────────────────────────────────────────────

def test_the_projected_tables_scenario_cell_carries_the_estimate_not_no_model_yet():
    from report.economic_opportunity import appraisal_parts
    est = [{"label": "Calculated from published data", "text": "Estimate $55 per carrier", "basis": "a cited model"}]
    e = {"finding": "HFE carrier", "gene": "HFE", "state": "no_model_yet", "projected_value": None, "sound_value": None, "shown_values": est,
         "why": "", "pointer": "", "assumptions": [], "source": "", "sound_text": "x", "projected_terms": None}
    parts = appraisal_parts([], None, {"entries": [e], "total": {"value": 0.0}})
    row = next(r for r in "".join(parts["findings_rows"]).split("<tr>") if "HFE carrier" in r)
    scn = row.split('class="num scn">')[1].split("</td>")[0]
    assert "Estimate $55 per carrier" in scn and "No model yet" not in scn
    assert row.count("Estimate $55 per carrier") == 1                     # shown once, in the cell, not again in the basis
    bare = {**e, "shown_values": None}
    row2 = next(r for r in "".join(appraisal_parts([], None, {"entries": [bare], "total": {"value": 0.0}})["findings_rows"]).split("<tr>")
                if "HFE carrier" in r)
    assert "No model yet" in row2.split('class="num scn">')[1].split("</td>")[0]


# ── the whole report ────────────────────────────────────────────────────────────────────────────────────────────────────────────

def test_the_personal_report_prints_no_bare_not_valued_cell(scenario):
    from core.privacy_mode import ExecutionMode, active_mode, set_active_mode
    from report import renderers as R_
    prev = active_mode()
    set_active_mode(ExecutionMode.PERSONAL_LOCAL)
    try:
        html = R_.build_html_report(tier1_results=[], apoe_genotype=None, ai_results={}, exec_summary=None, dna_filepath="/synthetic/t.vcf.gz",
                                    no_ai=True, model="none", economics_result=scenario["economics_result"], voi_result=scenario["voi_result"])
    finally:
        set_active_mode(prev)
    assert "Economic results" in html and _BESIDE in html
    cell = re.compile(r"(?:EXPECTED_COST_OFFSET|NPV_BENEFIT_MINUS_SPEND|expected cost offset|net present value \(benefit minus spending\)): not valued(?!,)")
    found = list(cell.finditer(html))
    assert found, "anti-vacuity: the personal report has qualified rows with no value"
    for m in found:
        assert html[m.end():].startswith('<span class="econ-calc-beside"'), html[m.start():m.end() + 120]


# ── the project's second reading (2026-12-02) ──────────────────────────────────────────────────────────────────────────────────

_GENERIC = "Not able to be computed soundly"


def test_the_evidence_qualified_cell_gives_the_rows_own_reason_never_the_generic_phrase(monkeypatch):
    from report.calculated_total import by_finding_html
    entries = [
        {"finding": "CYP2D6 tricyclic", "gene": "CYP2D6", "state": "no_model_yet", "projected_value": None, "sound_value": None,
         "sound_text": _GENERIC, "shown_values": None,
         "why": "One verdict per finding: no earlier figure; the decision models' verdict: not assessable from this input: the partner gene is not called"},
        {"finding": "Warfarin", "gene": "CYP2C9", "state": "population_average", "projected_value": 1.25, "sound_value": None,
         "sound_text": _GENERIC, "why": "", "pointer": "a published population average"},
        {"finding": "Nothing known", "gene": "", "state": "no_model_yet", "projected_value": None, "sound_value": None,
         "sound_text": _GENERIC, "why": "", "pointer": ""}]
    monkeypatch.setattr(pv, "projected_values", lambda *a, **k: {"entries": entries, "total": {"value": 0.0}})
    html = by_finding_html({}, {})
    assert _GENERIC not in html
    assert "Not evidence-qualified: not assessable from this input: the partner gene is not called" in html
    assert "One verdict per finding" not in html and "decision models&#x27; verdict" not in html
    assert html.count("Not evidence-qualified:") == 3                      # the third has no verdict text: it says so, not the generic phrase


def test_the_generic_phrase_never_prints_in_the_whole_report(scenario):
    from core.privacy_mode import ExecutionMode, active_mode, set_active_mode
    from report import renderers as R_
    prev = active_mode()
    set_active_mode(ExecutionMode.PERSONAL_LOCAL)
    try:
        html = R_.build_html_report(tier1_results=[], apoe_genotype=None, ai_results={}, exec_summary=None, dna_filepath="/synthetic/t.vcf.gz",
                                    no_ai=True, model="none", economics_result=scenario["economics_result"], voi_result=scenario["voi_result"])
    finally:
        set_active_mode(prev)
    side = html.split("Every finding, valued side by side")[1].split("Longer-run model views")[0]
    assert _GENERIC not in side


def test_the_incomplete_assessment_carries_the_calculated_value_beside_each_count(scenario, monkeypatch):
    import report.calculated_total as ct
    mt = dict(scenario["voi_result"]["modeled_total"])
    reasons = mt["assessment"]["reasons"]
    label = next(v[0] for k, v in reasons.items() if k == "ACTIONABLE_ECONOMICALLY_UNQUANTIFIED" or k == "EVIDENCE_INSUFFICIENT")
    lookup = CalculatedBeside({}, {})
    lookup.entries = [{"finding": label, "gene": "", "state": "assumption_based", "projected_value": 321.0, "shown_values": None}]
    tok = ct._REPORT_LOOKUP.set(lookup)
    try:
        text = re.sub(r"<[^>]+>", " ", ct.assessment_html(mt))
    finally:
        ct._REPORT_LOOKUP.reset(tok)
    assert "INCOMPLETE ASSESSMENT" in text and "$321" in text and "in no total" in text
    from econ.qualification.monetization_state import INCOMPLETE_REASONS, REASON_PLAIN
    for k in reasons:
        if k in INCOMPLETE_REASONS:
            assert re.search(re.escape(REASON_PLAIN[k]) + r"\s*\((calculated:|no calculated value is registered)", " ".join(text.split())), k
    assert "The quantified subtotal is not a conclusion" in text           # the engine's closing sentence is kept


def test_the_alternate_threshold_is_named_a_sensitivity_beside_the_base_lambda(scenario):
    from core.privacy_mode import ExecutionMode, active_mode, set_active_mode
    from report import renderers as R_
    prev = active_mode()
    set_active_mode(ExecutionMode.PERSONAL_LOCAL)
    try:
        html = R_.build_html_report(tier1_results=[], apoe_genotype=None, ai_results={}, exec_summary=None, dna_filepath="/synthetic/t.vcf.gz",
                                    no_ai=True, model="none", economics_result=scenario["economics_result"], voi_result=scenario["voi_result"])
    finally:
        set_active_mode(prev)
    text = re.sub(r"<[^>]+>", " ", html)
    assert "Sensitivity at $150,000/QALY (ICER upper benchmark; base $118,891)" in text
    assert "At $150,000/QALY:" not in text


def test_a_row_the_table_does_not_value_fills_its_columns_from_its_own_figure():
    from report.pages.economics.tables import _refused_row_html
    est = {"finding": "Polygenic X", "state": "assumption_based", "projected_value": 738.0,
           "projected_terms": {"avoided": 300, "qaly": 0.03, "qaly_value": 600, "intervention": 100, "net": 738, "adherence": 0.5},
           "shown_values": None, "sound_text": "x"}
    zero = {"finding": "Measured null", "state": "computed_zero", "projected_value": 3675.0, "sound_text": "Computed: zero from the published evidence (measured null)",
            "projected_terms": {"avoided": 699, "qaly": 0.03, "qaly_value": 3077, "intervention": 100, "net": 3675}}
    estimate_only = {"finding": "HFE modifier", "state": "no_model_yet", "projected_value": None, "projected_terms": None, "sound_text": "x",
                     "shown_values": [{"label": "Calculated from published data", "text": "Estimate $55 per carrier", "basis": "a cited model"}]}
    nothing = None

    def row(e):
        def box(f):
            return ""
        box.entry = lambda f: e
        return _refused_row_html({"finding": "F", "clinical_benefit": ""}, "high", "", "refused", box)

    r1, r2, r3, r4 = row(est), row(zero), row(estimate_only), row(nothing)
    for r in (r1, r2, r3, r4):          # the five figure columns never say "not valued"; the verdict cell keeps the evidence side's words
        cells = re.findall(r"<td>(.*?)</td>", r, re.S)
        assert not any("not valued" in c for c in cells[1:6]), r
        assert "Evidence-qualified value: not valued" in cells[6]
    assert "$738" in r1 and "Calculated" in r1 and "in no total" in r1 and "$1,100" not in r1
    assert "$0" in r2 and "measured zero" in r2 and 'data-econ-zero-kind="measured_null"' in r2     # a true zero prints $0 with its kind
    # the curated figure the evidence contradicts is shown beside it (project, 2026-12-02: "Show it, labeled"), said to be contradicted
    # and never summed
    assert "$3,675" in r2 and "contradicted by a measured null; never summed" in r2
    assert "Estimate $55 per carrier" in r3
    assert "No calculated value is registered" in r4


def test_a_chip_beside_a_labeled_estimate_never_says_no_model_yet():
    from report.economic_opportunity import projected_chip
    est = [{"label": "Calculated from published data", "text": "Estimate $55", "basis": "b", "estimate": "hfe"}]
    base = {"finding": "HFE", "state": "no_model_yet", "projected_value": None, "sound_value": None, "sound_text": "x", "shown_values": est}
    assert "no model yet" not in projected_chip(base)
    placeholder = {**base, "state": "assumption_based", "projected_value": 7500.0}
    assert "placeholder" not in projected_chip(placeholder).lower() and "$7,500" in projected_chip(placeholder)
    assert "no model yet" in projected_chip({**base, "shown_values": None})            # without an estimate the words stay


def test_the_dossier_says_no_model_only_where_no_value_exists(monkeypatch):
    import report.calculated_total as ct
    from report.pages import clinical
    monkeypatch.setattr("econ.output.literature_draft.dossier_rows",
                        lambda cv: [{"gene": "PRSS1", "condition": "pancreatitis", "dossier": None},
                                    {"gene": "ZZZ9", "condition": "none", "dossier": None}])
    lookup = CalculatedBeside({}, {})
    lookup.entries = [{"finding": "PRSS1 pathogenic", "gene": "PRSS1", "state": "no_model_yet", "projected_value": None,
                       "shown_values": [{"label": "Calculated from published data", "text": "Estimate $0 (printed risk)", "basis": "a cited paper"}]}]
    tok = ct._REPORT_LOOKUP.set(lookup)
    try:
        html = clinical._literature_dossier_html({})
    finally:
        ct._REPORT_LOOKUP.reset(tok)
    prss, zzz = html.split("<li>")[1], html.split("<li>")[2]
    assert "Estimate $0 (printed risk)" in prss and "in no total" in prss and "no model and no draft dossier yet" not in prss
    assert "no model and no draft dossier yet" in zzz


def test_the_gate_exempts_only_a_zero_with_one_of_the_two_kinds():
    from tools.audit.econ_gates import _valued_zeros_out
    ok = ('<span data-econ-zero-kind="measured_null">$0</span> <span data-econ-zero-kind="no_change_in_care">$0</span>')
    assert "$0" not in _valued_zeros_out(ok)
    for bad in ("<span>$0</span>", '<span data-econ-zero-kind="">$0</span>', '<span data-econ-zero-kind="unknown">$0</span>',
                '<span data-econ-state="REFUSED">$0</span>'):
        assert "$0" in _valued_zeros_out(bad), bad


def test_a_zero_of_no_known_kind_prints_the_word_not_a_dollar_zero():
    from report.calculated_total import numeric_cells
    cells = numeric_cells({"finding": "F", "state": "computed_zero", "projected_value": None, "sound_text": "Computed: zero from the published evidence"})
    assert "$0" not in "".join(cells) and "Zero" in cells[1]


# ── RC7 G1, E-14: the category sections read the same entries as the tables beside them ─────────────────────────────────────────────

def test_sections_c_and_d_list_the_conditional_and_scenario_findings_the_tables_carry(scenario):
    import report.calculated_total as ct
    from report.pages.economics.categories import economic_category_parts as economic_categories
    lookup = CalculatedBeside({}, {})
    lookup.entries = [
        {"finding": "Clopidogrel finding", "gene": "CYP2C19", "state": "conditional", "projected_value": 24.64, "conditional_value": 988.0,
         "context": "a prescription arises", "shown_values": None},
        {"finding": "Polygenic finding", "gene": "", "state": "assumption_based", "projected_value": 4277.0, "shown_values": None},
        {"finding": "Warfarin finding", "gene": "CYP2C9", "state": "population_average", "projected_value": 1.25, "shown_values": None}]
    payload = scenario["payload"]
    base = {t[0]: t for t in economic_categories(payload)["sections"]}
    tok = ct._REPORT_LOOKUP.set(lookup)
    try:
        with_ = {t[0]: t for t in economic_categories(payload)["sections"]}
    finally:
        ct._REPORT_LOOKUP.reset(tok)
    c = next(v for k, v in with_.items() if k.startswith("C."))
    d = next(v for k, v in with_.items() if k.startswith("D."))
    assert any("Clopidogrel finding" in x and "$25" in re.sub(r"<[^>]+>", " ", x) and "In no evidence-qualified total" in x for x in c[2])
    assert any("Polygenic finding" in x for x in d[2]) and any("Warfarin finding" in x for x in d[2])
    # anti-vacuity: without the report's calculated values the sections are what they were
    base_c = next(v for k, v in base.items() if k.startswith("C."))
    assert not any("Clopidogrel finding" in x for x in base_c[2])


def test_one_verdict_for_the_tacrolimus_row_in_every_section():
    """E-29 (RC7 G1): one drug-gene row said "REMOVED ON A DEMONSTRATED NULL" in one section and "not a measured null" in five others. The trials'
    null is on the mechanism endpoint (time in target); no effect on rejection was measured. Both sources now say that, in the same words."""
    from econ.pathways.pgx.pgx_value_qualification import QUALIFICATION
    from econ.totals.row_estimates import tacrolimus_estimate
    reason = QUALIFICATION["CYP3A5"].reason.lower()
    estimate = (tacrolimus_estimate(wtp=118_891.36)["basis"] + " " + tacrolimus_estimate(wtp=118_891.36)["text"]).lower()
    for text in (reason, estimate):
        assert "demonstrated null" not in text and "not a measured null" not in text
        assert "mechanism" in text and "rejection" in text
    assert "no effect on rejection was measured" in reason and "no effect on rejection was measured" in estimate


def test_routing_table_reads_the_ledger_entries_for_the_same_rows(scenario):
    """E-10 (RC7 G1): the routing table said "no dollar figure" / "scenario only" for rows the ledger beside it carries a labeled figure for.

    Its last column now reads the same projected entries as the ledger, so one source answers for a row; the design-time route stays as the
    class, and a row the report calculated says so beside it.
    """
    from report.pages.economics.tables import build_finding_routing_html
    lookup = CalculatedBeside(scenario["economics_result"], (scenario["voi_result"] or {}).get("modeled_total"))
    with calculated_beside(lookup):
        html = build_finding_routing_html()
    assert "<th>In this report</th>" in html
    assert "design-time class" in html
    assert "In no evidence-qualified total." in html  # at least one routed row carries the ledger's own labeled cell
    # without a report lookup (a standalone call) the table keeps its four columns
    assert "<th>In this report</th>" not in build_finding_routing_html()


def test_unresolved_comparator_text_says_the_estimate_names_one_but_it_is_not_registered():
    """E-06 (RC7 G1): the row said "no usual-care arm is registered" while the RC2 estimate beside it named standard tacrolimus dosing as the
    usual-care comparator: two states for one comparator. One state: not a registered arm (so the dimension stays unestablished), and the
    estimate's named comparator is labeled as the estimate's own and not a registered counterfactual."""
    import inspect
    import re

    from econ.totals import health_economics as he
    src = re.sub(r'"\s*\n\s*"', "", inspect.getsource(he))
    assert "no usual-care arm is registered for this" not in src
    assert "is not a registered arm" in src


_STALE_SENTENCE = "Reported without a figure, which is not a figure of zero."


def _row_with_stale_reason(scenario, monkeypatch):
    """The first not-valued ledger row, its reason set to the engine's own "reported without a figure" sentence, and a lookup holding a labeled
    value for its finding (the HLA-A*31:01 carbamazepine row of the project's report: an estimate beside "Reported without a figure", E-32)."""
    q = scenario["qualified"]
    d = q.as_dict()
    r, row = next((r, row) for r, row in zip(q.results, d["results"], strict=True) if r.value is None and row.get("source_finding"))
    orig = type(r).reason
    stale = f"Clinically actionable and not valued: no p_rx recorded. {_STALE_SENTENCE}"
    monkeypatch.setattr(type(r), "reason", property(lambda self: stale if self is r else orig.fget(self)))
    lookup = CalculatedBeside({}, {})
    lookup.entries = [{"finding": row["source_finding"], "gene": "", "state": "assumption_based", "projected_value": 321.0,
                       "shown_values": [{"label": "Estimated", "basis": "a stated assumption", "text": "about $321 per carrier"}]}]
    return r, lookup


def test_no_ledger_reason_says_reported_without_a_figure_beside_a_calculated_value(scenario, monkeypatch):
    """E-32: the ledger's table column, its cards and the routing table printed the engine's reason raw, so "Reported without a figure" stood
    beside a labeled figure for the same row. Beside a calculated value the sentence is made exact (`fresh_reason`) in every printer."""
    _, lookup = _row_with_stale_reason(scenario, monkeypatch)
    html = _with_lookup(scenario, lookup)
    assert "Clinically actionable and not valued: no p_rx recorded" in html          # anti-vacuity: the row's own reason is printed
    assert _STALE_SENTENCE not in html and "Reported without a figure" not in html


def test_no_numeric_column_of_the_per_finding_table_is_a_bare_dash_e31():
    """E-31: the Cost, QALY gain, ROI and NPV columns printed an em dash on rows the entry could not fill, six of the eighteen rows of NA12878's
    per-finding table. Each unfilled cell now says why; a labeled estimate that carries a QALY gain or a net value fills its own column."""
    from report.calculated_total import numeric_cells
    base = {"finding": "F", "gene": "G", "projected_value": None, "projected_terms": None, "shown_values": None}
    est = {"label": "Estimated", "text": "t", "basis": "b", "value_usd": 1234.0, "qaly": 0.0904}
    entries = [None, {**base, "state": "no_model_yet"}, {**base, "state": "computed_zero", "sound_text": "Computed: zero (measured null)"},
               {**base, "state": "no_model_yet", "shown_values": [est]},
               {**base, "state": "assumption_based", "projected_value": 5.0, "projected_terms": {"net": 5.0, "avoided": 0, "qaly_value": 5, "qaly": 0.1, "intervention": 0}}]
    for e in entries:
        cells = numeric_cells(e)
        assert "&mdash;" not in cells and all(c.strip() for c in cells), e
    cost, outcome, qaly, roi, npv = numeric_cells(entries[3])
    assert "0.0904" in qaly and "$1,234" in npv and "Estimated" in qaly and "no QALY input" not in qaly


def test_the_reproductive_table_says_when_the_partner_ancestry_is_a_default_e26():
    """E-26: Table 2 said "ancestry used: European" with no word that no ancestry was declared for the partner."""
    from report import economic_opportunity as EO
    default = EO.appraisal_parts([], {"ancestry": "European", "ancestry_provenance": "model_default", "rows": []}, {})["ancestry"]
    observed = EO.appraisal_parts([], {"ancestry": "East Asian", "ancestry_provenance": "observed", "rows": []}, {})["ancestry"]
    assert default.startswith("European, the model's default") and "not declared" in default
    assert observed == "East Asian"
    assert EO.appraisal_parts([], None, {})["ancestry"] == "not stated"


def test_a_personal_report_shows_the_cohort_and_payer_blocks_labeled_e34():
    """E-34: a personal report replaced the clinic and payer projections with one omission line. It now prints them, inside an illustration container
    that says first they are not this person, in no total; the parity audit reads their dollars as an illustration only because the badge is there."""
    from core.privacy_mode import ExecutionMode, active_mode, set_active_mode
    from report.pages.economics.tables import _personal_report_cohort_blocks
    from tools.audit import econ_parity as ep
    prev = active_mode()
    set_active_mode(ExecutionMode.PERSONAL_LOCAL)
    try:
        clinic, payer = _personal_report_cohort_blocks("<p>Clinic: $1,234 per screened patient</p>", "<p>Payer: $5,678 budget impact</p>")
    finally:
        set_active_mode(prev)
    assert clinic == "" and "ILLUSTRATION:" in payer and "$1,234" in payer and "$5,678" in payer and "not shown" not in payer
    art = ep._Artifact("t.html", f"<html><body>{payer}</body></html>", whole_scope=True)
    kinds = {r["value"]: r["kind"] for r in ep._audit_artifact(art, {}, {}, detail=False, ratio_scan=False)["rows"]}
    assert kinds == {1234.0: "ILLUSTRATIVE", 5678.0: "ILLUSTRATIVE"}
    set_active_mode(ExecutionMode.PUBLIC_BENCHMARK)
    try:
        assert _personal_report_cohort_blocks("<p>c</p>", "<p>p</p>") == ("<p>c</p>", "<p>p</p>")           # any other mode is unchanged
    finally:
        set_active_mode(prev)


def test_a_not_valued_cell_prints_no_unit_and_one_badge_e05(scenario):
    """E-05: "not valued USD" (a unit after a word, 49 lines) and a state badge printed twice with no space ("UNRESOLVEDUNRESOLVED"). A cell with no
    number has no unit; the state under the label is dropped when it says the same words, and is separated from it when it does not."""
    html = _with_lookup(scenario)
    assert "not valued USD" not in html and "not valued</td><td>USD" not in html and not re.search(r"not valued[^<]*</span>\s*USD", html)
    plain = re.sub(r"<[^>]+>", " ", html)
    assert "not valued USD" not in " ".join(plain.split())
    for m in re.finditer(r'<span class="econ-conf[^"]*">([^<]+)</span>(?: )?(?:<div class="econ-sub">([^<]+)</div>)?', html):
        assert not (m.group(2) and m.group(1).strip().lower() == m.group(2).strip().lower()), m.group(0)


def test_the_prepare_line_is_whole_and_no_report_text_says_donor_e17_e20(monkeypatch):
    """E-17: "...against no from the per-drug rows above" (an empty interpolation). E-20: "never this donor's total" in a report about a person."""
    from report.pages.economics.summary import _prepare_paragraph
    mt = {"prepare_scenario": {"label": "PREPARE panel", "value_today": 100.0, "value_if_initiating": 900.0, "per_drug_rows_sum": None,
                               "status": "assumption_driven", "sources": ["PREPARE"], "role": "a scenario"}}
    from report import econ_anchor as _ea
    monkeypatch.setattr(_ea, "anchor", lambda e, text, **k: text)
    monkeypatch.setattr(_ea, "row", lambda *a, **k: "")
    from report.pages.economics import summary as _sm
    monkeypatch.setattr(_sm, "economic_category_badge", lambda e: "ASSUMPTION-DRIVEN")
    one = other = object()
    out = re.sub(r"<[^>]+>", " ", _prepare_paragraph(mt, {"d:MODELED_PREPARE_TODAY": one, "d:MODELED_PREPARE_IF": other}))
    assert "$100" in out and "against no" not in out and "no per-drug rows to compare it against" in out
    both = re.sub(r"<[^>]+>", " ", _prepare_paragraph({"prepare_scenario": {**mt["prepare_scenario"], "per_drug_rows_sum": 40.0}},
                                                      {"d:MODELED_PREPARE_TODAY": one, "d:MODELED_PREPARE_IF": other, "d:MODELED_PREPARE_SUM": one}))
    assert "against $40 from the per-drug rows above" in both
    from pathlib import Path
    root = Path(__file__).resolve().parents[2]
    for rel in ("report/economic_opportunity.py", "report/pages/economics/categories.py", "report/findings_first.py"):
        assert "this donor" not in (root / rel).read_text(encoding="utf-8"), rel


def test_the_per_finding_intro_and_basis_state_the_method_not_its_history_e28():
    """E-28: "an earlier version accrued it every year, which tripled it" and "wired at every layer and silently producing nothing until a set of
    string mismatches was found ... They now appear" were development history in a report, and "1 are reported" was ungrammatical."""
    import inspect

    from report.pages.economics import tables as T
    src = inspect.getsource(T)
    assert "tripled it" not in src and "silently producing nothing" not in src and "finding(s) here" not in src
    from tools.econ_reference_scenario import build
    html = T.build_economics_html(build()["economics_result"])
    plain = " ".join(re.sub(r"<[^>]+>", " ", html).split())
    assert not re.search(r"\b1 are\b", plain) and not re.search(r"\b0 is\b", plain) and "earlier version" not in plain


def test_the_per_finding_tables_name_columns_keep_their_words_whole_in_print_e33():
    from report.components import report_css
    css = " ".join(str(getattr(report_css, n)) for n in dir(report_css) if isinstance(getattr(report_css, n), str))
    assert "#health-economics .econ-tbl td:nth-child(-n+2)" in css and "min-width:8em;overflow-wrap:break-word" in css


def test_each_count_of_what_qualifies_the_pgx_figures_names_its_findings_e30():
    """E-30: "What qualifies the pharmacogenomic figures that remain: 1 — cannot yet be confirmed...; 1 — ...; 1 — ..." named no finding."""
    from report.pages.economics.tables import _pgx_qualification_html
    res = {"findings_with_economics": [{"finding": "CYP2C9 Intermediate Metabolizer (warfarin)", "cea_review_status": "RESEARCH_GAP"},
                                       {"finding": "CYP3A5 Poor Metabolizer (tacrolimus)", "cea_review_status": "DEFENSIBLE_PROVENANCE_NOT_CANONICALLY_WIRED"},
                                       {"finding": "SLCO1B1 Decreased Function (simvastatin)", "cea_review_status": "RESEARCH_GAP"}]}
    plain = " ".join(re.sub(r"<[^>]+>", " ", _pgx_qualification_html(res)).split())
    assert "cannot yet be confirmed or rejected; retained and flagged: CYP2C9 Intermediate Metabolizer (warfarin); SLCO1B1 Decreased Function (simvastatin)" in plain
    assert "not yet connected to the model's cost-effectiveness inputs: CYP3A5 Poor Metabolizer (tacrolimus)" in plain
