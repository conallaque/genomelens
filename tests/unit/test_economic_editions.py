# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The audience editions of the economic report and their shared views (project, 2026-10-22: the report upgraded for HEOR firms, payers
and genomics organizations): the payer brief, the HEOR technical dossier, the genomics partner summary and the cohort view.

Fixtures: the economic sections of seven PUBLIC research genomes (tests/fixtures/presentation; see test_economic_presentation.py).
Presentation only: these tests check what each edition shows and refuses to show, never that it computes."""
from __future__ import annotations

import gzip
import html
import json
import re
from pathlib import Path

import pytest

from econ.parameters import params as ep
from report import economic_editions as ED
from report import economic_opportunity as eo
from report import economic_report as er
from report import economic_views as V
from report.public_export import payload_from_json
from tools import econ_parity

FX = Path(__file__).resolve().parents[1] / "fixtures" / "presentation"
NAMES = ("hu4AE0F2", "hu9B70F8", "huB74692", "HG003", "huFE0257", "huC8266A", "NA12878")
EDITIONS = {"payer": (ED.render_payer_brief, ED.PAYER_SECTIONS), "heor": (ED.render_heor_dossier, ED.HEOR_SECTIONS),
            "genomics": (ED.render_genomics_summary, ED.GENOMICS_SECTIONS)}


def _raw(name: str) -> dict:
    with gzip.open(FX / f"{name}.json.gz") as f:
        return json.load(f)


def _payload(name: str):
    return payload_from_json(_raw(name))


def _text(h: str) -> str:
    h = re.sub(r"<style.*?</style>", " ", h, flags=re.S)
    return re.sub(r"\s+", " ", html.unescape(re.sub(r"<[^>]+>", " ", h))).strip()


def _sheets(h: str) -> list:
    return re.findall(r'<section class="sheet".*?</section>', h, re.S)


def _labels(h: str) -> list:
    return [m.group(1) for m in re.finditer(r'class="seclabel">([^<]*)<', h)]


@pytest.fixture(scope="module")
def docs():
    return {(k, n): fn(_payload(n), f"{n}.vcf.gz") for k, (fn, _) in EDITIONS.items() for n in NAMES}


# ── structure ─────────────────────────────────────────────────────────────────────────────────────────────────────────────────
def test_each_edition_carries_its_sections_in_order(docs):
    for (k, n), h in docs.items():
        labels = [l for l in _labels(h) if not l.endswith("(continued)")]
        want = [ED.COVER] + list(EDITIONS[k][1])   # a cover first; a genome without a modeled value still has its model-card sheet
        if k == "heor":     # model cards repeat, one sheet per page of cards
            labels = [l for i, l in enumerate(labels) if i == 0 or l != labels[i - 1]]
        assert labels == want, (k, n, labels)


def test_every_sheet_states_the_state_of_its_figures(docs):
    for (k, n), h in docs.items():
        for sh in _sheets(h):
            assert econ_parity.STATE_STATEMENT in _text(sh), (k, n)


def test_every_dollar_figure_is_one_the_payload_carries(docs):
    """Purity, as the parity audit holds the detail artifacts: a dollar figure on an edition is a payload value, never computed."""
    for (k, n), h in docs.items():
        raw = _raw(n)
        raw.setdefault("metadata", {}).setdefault("willingness_to_pay", float(ep.value("wtp_per_qaly")))   # a run's payload carries its threshold
        res = econ_parity.purity(raw, h)
        assert res["figures"] and not res["not_in_payload"], (k, n, res["not_in_payload"][:5])
        assert res["pages_stating_state"] >= res["pages"], (k, n)


def test_editions_are_detail_artifacts_of_every_run():
    for f in ("economic_payer_brief.html", "economic_heor_dossier.html", "economic_genomics_summary.html"):
        assert f in econ_parity.RUN_ARTIFACTS and f in econ_parity.DETAIL_ARTIFACTS


# ── what no edition shows ─────────────────────────────────────────────────────────────────────────────────────────────────────
def test_no_ratio_but_the_one_calculated_from_the_leads_own_figures(docs):
    """The only cost per QALY in an edition is the payer brief's, calculated from the lead value's own components and wrapped so the
    audit checks it. A ratio a source prints may appear as that source's quotation (an input in a model card, a population-evidence
    box), written in USD without a dollar sign, which is reserved for the engine's own money."""
    for (k, n), h in docs.items():
        t = _text(re.sub(r'<span data-econ-derived="ratio"[^>]*>.*?</span>', " ", h, flags=re.S))
        assert not re.search(r"\bICER\b[^.;]{0,40}\$\d", t), (k, n)
        assert not re.search(r"\$[\d,]+(?:\.\d+)?\s*(?:per|/)\s*QALY gained", t), (k, n)
        assert not re.search(r"budget impact[^.]{0,80}\$\d", t, re.I), (k, n)


def test_payer_brief_calculates_cost_per_qaly_beside_the_engines_statement(docs):
    """Owner, 2026-10-23: keep the statement that the engine stores no ratio, and beside it the calculated value."""
    for n in NAMES:
        h = eo.opportunity_items(_payload(n))["headline"]
        t = _text(docs[("payer", n)])
        assert "Cost per QALY gained: the engine stores none" in t, n
        if h and h.get("dq") and float(h["dq"]) > 0 and h.get("dc") and float(h["dc"]) > 0:
            icer = f"${float(h['dc']) / float(h['dq']):,.0f}"
            assert f"QALYs it is {icer} per QALY gained" in t, (n, icer)
            assert re.search(r'<span data-econ-derived="ratio"[^>]*>' + re.escape(icer) + '</span>', docs[("payer", n)]), n
    assert "$21,121 per QALY gained, below the $118,891 threshold" in _text(docs[("payer", "hu4AE0F2")])
    assert "budget impact is not modeled per genome" in _text(docs[("payer", "hu4AE0F2")])


def test_the_audit_checks_the_calculated_ratio_against_the_entitys_components(tmp_path, docs):
    raw = _raw("hu4AE0F2")
    (tmp_path / "economics-payload.json").write_text(json.dumps(raw))

    def derived_fails(h):
        (tmp_path / "economic_payer_brief.html").write_text(h)
        a = econ_parity.audit_run_dir(tmp_path)
        return [f for f in a["failures"] if f["code"] == "DERIVED_RATIO_MISMATCH"]
    h = docs[("payer", "hu4AE0F2")]
    assert derived_fails(h) == []
    assert derived_fails(h.replace(">$21,121</span>", ">$25,000</span>"))         # a wrong ratio fails
    pur = econ_parity.purity(dict(raw, metadata={**raw.get("metadata", {}), "willingness_to_pay": float(ep.value("wtp_per_qaly"))}), h)
    assert not pur["not_in_payload"]                                                # and it is not matched against the payload


def test_no_cost_of_a_childs_condition_and_no_chance_for_a_mild_allele():
    """Carrier rows as the payload stores them (hu4AE0F2's two, with a child's-condition cost added to prove it is never shown)."""
    class P:
        reproductive_risk_costs = {"rows": [
            {"gene": "HFE", "variant": "H63D", "disease": "Hereditary Hemochromatosis (mild variant)", "inheritance_class": "recessive",
             "status": "carrier", "p_child": 0.25, "test_cost": 65.0, "test_what": "the partner's carrier test",
             "child_condition_cost": 123456.0},
            {"gene": "ATP7B", "variant": "K832R", "disease": "Wilson Disease", "inheritance_class": "recessive", "status": "carrier",
             "p_child": 0.25, "test_cost": 387.0, "test_what": "the partner's carrier test", "child_condition_cost": 654321.0}]}
    t = _text(V.carrier_html(P()))
    assert "No cost of a child's condition is shown" in t
    assert "not stated: a mild or modifying allele" in t          # HFE H63D: its chance withheld
    assert "1 in 4 of an affected child" in t                     # ATP7B: Mendelian, if the partner also carries
    assert "123,456" not in t and "654,321" not in t
    assert "$65" in t and "$387" in t


def test_nothing_is_added_across_classes(docs):
    """The editions never print a sum of the primary, alternative and cascade values (each sum a reader might form)."""
    for n in NAMES:
        m = eo.opportunity_items(_payload(n))
        vals = [float(i["value"]) for i in er._valued(m) if i["cls"] in (eo.PRIMARY, eo.ALTERNATIVE, eo.FAMILY)]
        if len(vals) < 2:
            continue
        total = eo._m(sum(vals))
        for k in EDITIONS:
            assert total not in _text(docs[(k, n)]) or any(eo._m(v) == total for v in vals), (k, n, total)


# ── the cost-effectiveness plane ──────────────────────────────────────────────────────────────────────────────────────────────
def test_the_plane_plots_only_like_for_like_expected_values():
    for n in NAMES:
        m = eo.opportunity_items(_payload(n))
        entries, off = V.plane_entries(m)
        for e in entries:
            for it in (e["group"] or [e["it"]]):
                assert it["cls"] in V.PLANE_CLASSES, (n, it["cls"])
                assert it.get("dq") is not None and it.get("dc") is not None and not eo._person(it)
        for it in off:
            assert (it["cls"] not in V.PLANE_CLASSES or it.get("dq") is None or it.get("dc") is None
                    or eo._person(it) or not it.get("dc_counted", True)), (n, it["finding"])


def test_the_plane_says_each_point_is_a_different_decision():
    h, _ = V.ce_plane_html(eo.opportunity_items(_payload("hu4AE0F2")), fig_no=1, table_no=1)
    assert "Each point is a different decision" in _text(h) and "no two are added" in _text(h)


def test_one_validated_colour_per_class_and_marker():
    assert set(V.CLASS_COL) == set(eo.CLASS_ORDER)
    assert set(V.KIND_COL) == {"p", "alt", "fam", "neg"}
    assert len(set(V.KIND_COL.values())) == 4
    assert [c for c, *_ in V.FLOW_ORDER] == list(eo.CLASS_ORDER)


# ── the HEOR technical dossier ───────────────────────────────────────────────────────────────────────────────────────────────
def test_the_dossier_prints_every_selected_result_with_its_badge(docs):
    for n in NAMES:
        raw = _raw(n)
        t = _text(docs[("heor", n)])
        for r in (raw.get("qualified_economics") or {}).get("results") or ():
            if (r.get("mechanism") == "modeled_total" and (r.get("identity") or {}).get("aggregation_role") == "PRIMARY"
                    and r.get("arm") in ("", "individual_health") and r.get("value") is not None):
                v = float(r["value"])
                fig = (f"-${abs(v):,.2f}" if v < 0 else f"${v:,.2f}") if 0 < abs(v) < 10 else (f"-${abs(v):,.0f}" if v < 0 else f"${v:,.0f}")
                assert fig in t, (n, fig)


def test_the_dossier_claims_verification_not_validation(docs):
    for n in NAMES:
        t = _text(docs[("heor", n)])
        assert "Technically verified" in t and "External validation" in t and "none is external validation" in t
        assert not re.search(r"\b(?:clinically|externally) validated (?:model|value|result)", t)


def test_cheers_maps_all_28_items_and_never_claims_compliance():
    # one checklist, answered from the payload (A4, 2026-11-22)
    from report import economic_cheers as CK
    rows = CK.checklist(_payload("hu4AE0F2"))
    assert [r["n"] for r in rows] == list(range(1, 29))
    assert {r["status"] for r in rows} <= set(CK.STATUSES)
    owner = {r["n"] for r in rows if r["reads"] == "author statement"}
    assert owner == {4, 21, 25, 27, 28}
    t = _text(ED.render_heor_dossier(_payload("hu4AE0F2"), "hu4AE0F2.vcf.gz"))
    assert "not a claim of compliance" in t
    assert not re.search(r"\b(?:is|are|fully) (?:CHEERS[- ])?compliant\b", t, re.I)


def test_no_model_card_is_taller_than_a_sheet():
    for n in NAMES:
        m = eo.opportunity_items(_payload(n))
        for _h, est in ED._cards(m):
            assert est <= V.CARD_MAX + 40, (n, est)


def test_model_card_facts_are_whole_and_implementation_free():
    m = eo.opportunity_items(_payload("huC8266A"))
    t = _text("".join(h for h, _ in ED._cards(m)))
    assert "econ/" not in t and "lynch_surveillance" not in t
    # the PERSPECTIVE row states a perspective and its cost basis, not the sentence that describes the model (third review, 2026-10-24)
    assert "engine lifetime model from published inputs" not in t


# ── the payer brief and the genomics summary ────────────────────────────────────────────────────────────────────────────────
def test_the_payer_brief_leads_with_the_primary_value_and_its_strict_test(docs):
    t = _text(docs[("payer", "hu4AE0F2")])
    assert "$40,160" in t and "Supported calculation at assumed age 45" in t
    assert "stated for this run, not observed" in t


def test_the_payer_brief_names_a_payer_only_when_the_perspective_is_one(docs):
    for n in NAMES:
        m = eo.opportunity_items(_payload(n))
        h = m["headline"]
        if h and "payer" not in str(h.get("setting") or "").lower():
            assert "Cost to the payer" not in _text(docs[("payer", n)]), n


def test_a_genome_without_a_lead_says_why_in_the_rules_own_words(docs):
    t = _text(docs[("payer", "HG003")])
    assert "No headline value" in t and "their role in a total is not recorded" in t
    assert "they arise only once a decision arises" not in t


def test_the_genomics_summary_flows_counts_not_money(docs):
    for n in NAMES:
        h = docs[("genomics", n)]
        svg = re.search(r'aria-label="Findings to value flow".*?</svg>', h, re.S)
        if svg:
            assert "$" not in _text(svg.group(0)), n
        assert "stated for this run, not observed" in _text(h), n


# ── the classifier's reasons and labels ────────────────────────────────────────────────────────────────────────────────────────
def test_the_no_lead_reason_is_the_rule_the_result_fails():
    base = {"cls": eo.PRIMARY, "value": 400.0, "dq": None, "price_year": "2019", "ent": object()}
    assert "no QALY change" in eo.no_lead_reason(base)
    assert eo.no_lead_reason({**base, "role_absent": True}) == "their role in a total is not recorded"
    assert eo.no_lead_reason({**base, "cls": eo.TRUE_ZERO, "value": 0.0}) == "they are measured nulls"
    assert eo.no_lead_reason({**base, "dq": 0.1, "price_year": "unknown"}) == "the source's cost price year is not printed"
    assert eo.no_lead_reason({**base, "cls": eo.CONDITIONAL}) == "they hold only in a stated clinical context"


def test_a_label_cut_short_ends_in_an_ellipsis():
    assert eo._tidy_cut("lifts an intermediate-clinical-risk (FINDRISC 1") == "lifts an intermediate-clinical-risk…"
    assert eo._tidy_cut("a counselor-led intensive lifestyle program (") == "a counselor-led intensive lifestyle program…"
    assert eo._tidy_cut("Hereditary Hemochromatosis (mild variant)") == "Hereditary Hemochromatosis (mild variant)"


def test_implementation_paths_are_scrubbed_and_prose_is_not():
    assert V.scrub_impl("US; engine lifetime model (econ/lynch_surveillance)") == "US; engine lifetime model"
    assert V.scrub_impl("screening and/or (and/or) testing") == "screening and/or (and/or) testing"


def test_a_year_input_is_printed_as_a_year():
    assert V.input_value({"name": "US survival, period life table 2015 (m_x)", "value": 2015, "tier": "derived"}) == "2015"
    assert V.input_value({"name": "Carriers screened", "value": 2015, "tier": "published"}) == "2,015"


# ── the cohort view ───────────────────────────────────────────────────────────────────────────────────────────────────────────
@pytest.fixture(scope="module")
def cohort():
    rows = [ED.cohort_row(n, _payload(n)) for n in NAMES]
    return rows, ED.render_cohort_view(rows, sources="test genomes")


def test_the_cohort_view_is_never_summed_and_says_it_is_not_prevalence(cohort):
    rows, h = cohort
    t = _text(h)
    assert "Not a prevalence estimate" in t and "never added across genomes" in t
    leads = [float(r["lead_value"]) for r in rows if r.get("lead_value")]
    if len(leads) > 1:
        assert eo._m(sum(leads)) not in t


def test_the_cohort_view_counts_are_the_rows_own(cohort):
    rows, h = cohort
    t = _text(h)
    n = len(rows)
    lead = sum(1 for r in rows if r.get("lead_value"))
    assert f"{lead} of {n}" in t
    for r in rows:
        assert r["n_results"] == sum(r["classes"].values())


def test_a_kg_row_is_left_out_of_the_cohort_view():
    rows = [ED.cohort_row(n, _payload(n)) for n in NAMES]
    rows[0]["kg"] = True
    t = _text(ED.render_cohort_view(rows, sources="test genomes"))
    assert f"What {len(NAMES) - 1} public research genomes yield" in t


# ── the parity row rule, the plane, the flow and the sources (found by the gates on the final run, 2026-10-22) ──────────────────
def test_every_anchored_figure_sits_in_a_row_that_declares_it(docs):
    """The parity audit's row rule on every edition: each anchored figure's nearest declared row lists it (a model card is one row,
    so its header figure is declared with the results the card's state badge sits beside)."""
    for (k, n), h in docs.items():
        art = econ_parity._Artifact(k, h, whole_scope=False)
        for node in art.anchors:
            row = econ_parity._ancestor(node, lambda x: "data-econ-row" in x.attrs)
            assert row is not None, (k, n, node.attrs.get("data-econ-key"))
            assert node.attrs.get("data-econ-key") in row.attrs.get("data-econ-row", "").split(), (k, n)


def test_coincident_plane_markers_are_moved_apart_with_a_leader():
    svg = V._panel_svg([(1, 0.001, 20.0, "p"), (2, 0.001, 20.0, "p"), (3, 0.001, 20.0, "alt")], 500, 240)
    centers = re.findall(r'<circle cx="([\d.]+)" cy="([\d.]+)" r="9.5"', svg)
    assert len(centers) == 3 and len(set(centers)) == 3
    assert svg.count('r="2.6"') == 2          # the true point of each moved marker, joined to it by a leader


def test_the_flow_labels_keep_their_own_lines_when_the_first_band_is_thin():
    items = [{"cls": eo.PRIMARY, "ent": object(), "value": 10.0}] + [{"cls": eo.TRUE_ZERO, "ent": None, "value": None}] * 11
    svg = V.flow_svg({"items": items})
    y1 = float(re.search(r'y="([\d.]+)"[^>]*>with a modeled value', svg).group(1))
    y2 = float(re.search(r'y="([\d.]+)"[^>]*>valued at zero or without a figure', svg).group(1))
    assert y2 - y1 >= 27


def test_a_source_is_cited_without_parameter_keys_or_stored_files():
    assert V.source_text({"citation": "doi:10.1158/1055-9965.EPI-19-1534", "ref": "coi_colorectal"}, 100) == \
        "doi:10.1158/1055-9965.EPI-19-1534"
    t = V.source_text({"citation": "NCHS United States Life Tables, 2024 (NVSR 75-5), Table 1, l(x), total population "
                                   "(gap_sources/nvsr_75-05_Table01.xlsx, SHA-256 d9ce5588); the table the engine's QALE uses"}, 100)
    assert "SHA-256" not in t and ".xlsx" not in t
    assert t == "NCHS United States Life Tables, 2024 (NVSR 75-5), Table 1, l(x), total population; the table the engine's QALE uses"
    assert V.source_text({"citation": "Human Mortality Database, USA 2015",
                          "ref": "data/LifeTable_USA_Mx_2015.csv (via DARTH)"}, 100) == "Human Mortality Database, USA 2015 · via DARTH"


def test_no_edition_or_report_speaks_the_engines_internal_vocabulary(docs):
    """What the IP scan reads as internal wording or a repository path is never in an edition's visible text."""
    for (k, n), h in docs.items():
        t = _text(h)
        assert not re.search(r"\bledger\b", t), (k, n)
        assert not re.search(r"\b(?:econ|report|core|tools|data|sources)/[\w./-]+\.(?:py|csv|json|xlsx|txt)\b", t), (k, n)


def test_a_label_cut_short_takes_no_second_stop_on_its_tile():
    it = {"ent": None, "badge": "UNRESOLVED", "value": 2101.0, "finding": "lifts an intermediate-clinical-risk…", "decision": ""}
    h = eo._tile(it, "Primary modeled", "its role in a total is not recorded")
    assert "risk…</strong> its role" in h and "…</strong>." not in h
    it = dict(it, finding="CYP2C19 Intermediate Metabolizer")
    assert "Metabolizer</strong>. its role" in eo._tile(it, "Primary modeled", "its role in a total is not recorded")
