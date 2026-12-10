# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Selection of one value per clinical decision, with provenance (project brief,
2026-09-26): models of one strategy, alternative strategies, and compatible
interventions are three different situations, and no supported candidate may
disappear without a recorded reason. Expected values are checked against
independent arithmetic, not against a snapshot of the output."""
import pytest

from econ import modeled_total as MT
from econ import params as ep
from tools import ryr1_worked_comparison as WC

WTP = float(ep.value("wtp_per_qaly"))     # the registry's threshold (2026 dollars), not a typed $100,000


def _b(rows, fwe=(), **kw):
    return MT.build(disease_rows=list(rows), fwe_rows=list(fwe), pgx_table={},
                    evidence_haircut=lambda c: 1.0, wtp=WTP, test_cost=599.0,
                    alt_wtp=None, **kw)


def _coi(gene, coi="Colorectal", **extra):
    return dict({"kind": "coi", "gene": gene, "label": f"{gene} pathogenic",
                 "coi_key": coi, "condition": coi, "econ_inert": False,
                 "clinical_state": ""}, **extra)


def _rec(mt, key):
    (r,) = [x for x in mt["selection"] if x["decision_key"] == key]
    return r


def _row(name, key, strategy, status, nmb, **extra):
    return dict({"decision": name, "decision_key": key, "strategy": strategy,
                 "label": name, "status": status, "nmb": nmb, "inputs": [],
                 "priority": 1}, **extra)


# ── 1. a supported, applicable candidate cannot silently disappear ────────
def test_every_candidate_of_a_decision_is_in_its_selection_record():
    mt = _b([_coi("MLH1")], sex="male", age=46)
    rec = _rec(mt, "colorectal_surveillance")
    roles = {(c["decision"], c["role"]) for c in rec["considered"]}
    # F6 (2026-10-23) selected the engine's own model at 46, recomputed at the person's age (hypothetical). Decision D-045 (2026-11-19):
    # that model rests on the marginal-cost fraction, now an assumption, so it is DEFAULT / ASSUMPTION and Guzauskas's published row,
    # for identification at 30 and carried to 46, is selected: selected carrier_lynch_mlh1_male -> carrier_lynch. The engine model and
    # Bennette's (ranked below on its penetrance caveat) are alternative models; the engine's high-effect inputs are a scenario; none
    # disappears
    models = {("carrier_lynch", MT.ROLE_SELECTED), ("carrier_lynch_mlh1_male", MT.ROLE_ALT_MODEL),
              ("carrier_lynch_b45", MT.ROLE_ALT_MODEL)}
    assert {r for r in roles if r[1] != MT.ROLE_SCENARIO} == models
    alt = next(c for c in rec["considered"] if c["decision"] == "carrier_lynch_b45")
    assert alt["reason"] and alt.get("nmb", alt.get("value")) is not None and alt["in_total"] is False
    eng = next(c for c in rec["considered"] if c["decision"] == "carrier_lynch_mlh1_male")
    assert eng["reason"] and eng["status"] == MT.STATUS_DEFAULT and eng["in_total"] is False
    # and every "same clinical decision" exclusion names a considered candidate
    labels = {c["label"] for r in mt["selection"] for c in r["considered"]}
    for e in mt["excluded"]:
        if str(e.get("reason", "")).startswith(MT.EXCL_SAME_DECISION):
            assert e["label"] in labels
    # Decision D-045: the engine's high-effect inputs (Jarvinen 2000's effect, an upper bound, 74,024.71 here) joined this record as a
    # scenario while the engine model was selected. The record took scenarios only from counted rows, so with the engine model an
    # alternative its scenario dropped out. A11 (2026-11-23) lists it again, as the ALTERNATIVE MODEL'S scenario: flagged not
    # defensible, never in a total, never read by the highest-defensible scenario (tests/unit/test_selection_alt_model_scenarios_a11.py)
    assert roles == models | {("carrier_lynch_mlh1_male", MT.ROLE_SCENARIO)}
    scen = next(c for c in rec["considered"] if c["role"] == MT.ROLE_SCENARIO)
    assert scen["decision"] == "carrier_lynch_mlh1_male" and scen["scenario_of"] == MT.ROLE_ALT_MODEL
    assert scen["value"] == pytest.approx(74_024.71, abs=0.005) and scen["not_defensible"] and scen["in_total"] is False


def test_the_alternative_figure_reaches_the_report():
    from report import econ_anchor as EA
    from report.renderers import render_modeled_total_section
    mt = _b([_coi("MLH1")], sex="male", age=46)
    html = render_modeled_total_section({"modeled_total": mt})
    alts = EA.selection_alternatives(mt)
    assert alts and 'data-econ-key="d:MODELED_SEL:a"' in html
    i = html.index("How each decision was valued")
    assert "not counted" in html[i:] and "not corrected for ascertainment" in html[i:]


#: an EMHG-listed diagnostic variant: the MH value needs one (closure pass
#: 2026-09-28); an unnamed variant fails closed (test_closure_2026_09_28.py)
def _ryr1_emhg():
    return dict(_coi("RYR1", "Pathogenic"), hgvs="RYR1 c.7300G>A")


def test_ryr1_the_hidden_engine_chain_and_bennette_are_both_visible():
    """The baseline dropped the genome-first chain as 'same clinical decision'
    behind Bennette's row; now the chain is selected on applicability and
    Bennette's model stays visible, in its context, uncounted."""
    mt = _b([_ryr1_emhg()], sex="male", age=45)
    rec = _rec(mt, "ryr1_anesthesia")
    roles = {c["decision"]: c["role"] for c in rec["considered"]}
    assert roles == {"ryr1_anesthesia": MT.ROLE_SELECTED,
                     "carrier_mh_b45": MT.ROLE_CONDITIONAL}
    assert rec["relationship"] == MT.REL_MODELS
    assert "RYR1/CACNA1S: non-triggering anesthesia (malignant hyperthermia)" not in {
        e["label"] for e in mt["excluded"]}


# ── 2. comparable eligible strategies: the highest expected NMB ───────────
def test_among_supported_strategies_the_highest_expected_nmb_is_selected():
    rows = [_row("s1", "d", "s1", MT.STATUS_DERIVED, 100.0),
            _row("s2", "d", "s2", MT.STATUS_DERIVED, 250.0),
            _row("s3", "d", "s3", MT.STATUS_MODELLED, 900.0)]
    out, dropped, sel = MT.one_per_decision(rows)
    assert [r["decision"] for r in out] == ["s2"]
    (rec,) = sel
    by = {c["decision"]: c for c in rec["considered"]}
    assert rec["relationship"] == MT.REL_STRATEGIES
    assert by["s1"]["role"] == MT.ROLE_ALT_STRATEGY and "lower expected NMB" in by["s1"]["reason"]
    # the higher research-only strategy stays visible and does not replace it
    assert by["s3"]["role"] == MT.ROLE_ALT_STRATEGY and "research-only" in by["s3"]["reason"]
    assert {d["label"] for d in dropped} == {"s1", "s3"}


def test_among_research_strategies_the_highest_is_selected():
    out, _d, _s = MT.one_per_decision([_row("a", "d", "a", MT.STATUS_MODELLED, 10.0),
                                       _row("b", "d", "b", MT.STATUS_MODELLED, 30.0)])
    assert [r["decision"] for r in out] == ["b"]


# ── 3. competing models of one intervention: distinguishable, counted once ─
def test_models_of_one_strategy_are_chosen_on_evidence_and_fit_never_on_size():
    fit = _row("published", "d", None, MT.STATUS_MODELLED, 10.0, priority=0)
    caveat = {"name": "age at identification", "tier": MT.TIER_ASSUMPTION}
    unfit = _row("engine", "d", None, MT.STATUS_MODELLED, 5_000.0, inputs=[caveat])
    out, _d, sel = MT.one_per_decision([fit, unfit])
    assert [r["decision"] for r in out] == ["published"]
    # swap the fit: the other model wins, whatever its size or type
    fit2 = dict(fit, inputs=[caveat])
    unfit2 = dict(unfit, inputs=[])
    out, _d, sel = MT.one_per_decision([fit2, unfit2])
    assert [r["decision"] for r in out] == ["engine"]
    assert sel[0]["relationship"] == MT.REL_MODELS
    # size alone never decides between models
    out, _d, _s = MT.one_per_decision([dict(fit, nmb=1.0), dict(unfit, nmb=1e9)])
    assert [r["decision"] for r in out] == ["published"]


def test_competing_models_enter_a_total_once():
    mt = _b([_coi("MLH1")], sex="male", age=46)
    (d,) = [x for x in mt["decisions"] if x["decision_key"] == "colorectal_surveillance"]
    tot = mt["evidence_supported_value"] + mt["research_value"]
    assert tot == pytest.approx(d["nmb"], abs=0.02)


# ── 4. compatible interventions are not collapsed for sharing a gene ──────
def test_two_decisions_for_one_gene_both_count():
    mt = _b([_coi("PMS2")], sex="female", age=45)
    keys = {r["decision_key"]: r["selected"] for r in mt["selection"]}
    assert keys["colorectal_surveillance"] == "carrier_lynch_pms2_female"
    assert keys["gynecologic_risk_reduction"] == "carrier_pms2_gyn"
    both = sum(d["nmb"] for d in mt["decisions"]
               if d["decision"] in ("carrier_lynch_pms2_female", "carrier_pms2_gyn"))
    assert mt["research_value"] == pytest.approx(both, abs=0.02)


# ── 5. conditional and research values keep their labels ─────────────────
def test_conditional_and_research_values_keep_their_labels():
    from report.renderers import render_modeled_total_section
    mt = _b([_ryr1_emhg()], sex="male", age=45)
    (c,) = [x for x in mt["conditional"] if x["decision"] == "carrier_mh_b45"]
    assert c["in_total"] is False
    (d,) = [x for x in mt["decisions"] if x["decision"] == "ryr1_anesthesia"]
    assert d["status"] in MT.RESEARCH and mt["evidence_supported_value"] == 0.0
    cons = {x["decision"]: x for x in _rec(mt, "ryr1_anesthesia")["considered"]}
    assert cons["carrier_mh_b45"]["status"] == "CONDITIONAL"
    html = render_modeled_total_section({"modeled_total": mt})
    i = html.index("How each decision was valued")
    seg = html[i:i + 4000]
    assert "Conditional" in seg and "UNRESOLVED" in seg and "not counted" in seg
    assert "never added to either total" in html


# ── 6. unsupported or technically unresolved findings stay excluded ───────
def test_a_hypothetical_panel_row_creates_no_candidate():
    mt = _b([dict(_coi("RYR1", "Pathogenic", registry_basis="hypothetical"), hgvs="RYR1 c.7300G>A")],
            sex="male", age=45)
    assert not [r for r in mt["selection"] if r["decision_key"] == "ryr1_anesthesia"]
    assert not mt["conditional"]


def test_a_technically_unresolved_cyp2d6_call_is_never_selected():
    fwe = [{"kind": "pgx", "gene": "CYP2D6", "drug": "codeine",
            "finding": "CYP2D6 Intermediate Metabolizer (IM) (codeine)",
            "phenotype": "Intermediate Metabolizer"}]
    mt = _b([], fwe, sex="male", age=45)
    assert not [d for d in mt["decisions"] if "CYP2D6" in (d.get("genes") or ())
                and d.get("nmb")]
    assert any(e["reason"] == MT.EXCL_CYP2D6_CNV for e in mt["excluded"])


# ── independent arithmetic for the corrected RYR1 value ───────────────────
def test_the_ryr1_value_matches_the_independent_worked_comparison():
    mt = _b([_ryr1_emhg()], sex="male", age=45)
    (d,) = [x for x in mt["decisions"] if x["decision"] == "ryr1_anesthesia"]
    ind = WC.engine_chain(45.0, "male", costs=True, disclosure=True)
    # the engine rounds the episode risk to 1.70e-3 (1.6966e-3 exact)
    assert d["nmb"] == pytest.approx(ind["nmb"], abs=1.0)
    assert d["exposure"] == pytest.approx(ind["expected_anesthetics"], abs=1e-3)
    assert d["cost_terms"]["discounted_anesthetics"] == pytest.approx(
        ind["discounted_anesthetics"], abs=1e-3)
    # Bennette's value is its printed Table 2 figure plus the disclosure
    (c,) = [x for x in mt["conditional"] if x["decision"] == "carrier_mh_b45"]
    assert c["value_if_context"] == pytest.approx(WC.bennette_printed()["nmb"], abs=0.01)


def test_the_selected_reason_describes_what_sits_beside_it():
    """Written before the conditional value and the scenario joined the
    record, the reason said 'the only candidate' beside another candidate."""
    mt = _b([_ryr1_emhg()], sex="male", age=45)
    sel = next(c for c in _rec(mt, "ryr1_anesthesia")["considered"] if c["role"] == MT.ROLE_SELECTED)
    assert "only candidate for this decision" not in sel["reason"]
    assert "stated context" in sel["reason"]
    mt = _b([_coi("PMS2")], sex="male", age=45)
    rec = _rec(mt, "colorectal_surveillance")
    sel = next(c for c in rec["considered"] if c["role"] == MT.ROLE_SELECTED)
    assert "scenario" in sel["reason"] and rec["relationship"] == "single model, with a scenario"
