# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""One verdict per finding (audit 2026-09-27): the per-finding surface states
what the modeled total actually did for THIS genome, never a curated figure
beside an unquantified verdict, never a claim no row honors."""
from econ import per_finding_reconcile as R


def _mt(**kw):
    base = {"available": True, "decisions": [], "conditional": [], "excluded": [],
            "no_change_in_care": []}
    base.update(kw)
    return base


def test_a_curated_figure_is_withheld_where_the_gene_has_no_model():
    """G6PD was printed at $20,000 (a guideline cited as a dollar figure)
    beside the modeled total's 'no economic anchor'."""
    er = {"findings_with_economics": [{
        "finding": "G6PD — G6PD deficiency — oxidative drug avoidance", "gene": "G6PD",
        "cost": 150, "outcome_value": 20_000, "qaly_gain": 0.4}]}
    mt = _mt(excluded=[{"label": "G6PD Deficiency affected -- x_linked_homozygous_affected",
                        "genes": ["G6PD"], "method": "ACTIONABLE_FINDING_NO_ECONOMIC_ANCHOR",
                        "reason": "actionable finding with no economic anchor yet: CPIC ..."}])
    assert R.reconcile(er, mt)["reconciled"] == 1
    why = er["findings_with_economics"][0]["not_valued_reason"]
    assert why.startswith(R.MARK) and "no earlier figure" in why and "CPIC" in why
    # the refusal is what every downstream surface reads
    from econ.pathway import economic_refusal
    assert economic_refusal(er["findings_with_economics"][0]) == why


def test_an_honoured_claim_names_the_executed_decision_without_a_figure():
    er = {"findings_with_economics": [{
        "finding": "CYP2C19 Intermediate Metabolizer (IM) (clopidogrel)", "gene": "CYP2C19",
        "drug": "clopidogrel", "intervention_cost": 100}]}
    mt = _mt(decisions=[{"decision": "clopidogrel", "label": "CYP2C19-guided antiplatelet",
                         "genes": ["CYP2C19"], "nmb": 4.67, "value_if_exposed": 2251.66,
                         "exposure": 0.002395, "status": "EXPECTED / MODELED"}])
    R.reconcile(er, mt)
    why = er["findings_with_economics"][0]["not_valued_reason"]
    # it names the executed decision; the figure stays on that anchored row,
    # never repeated in prose
    assert "valued once" in why and "CYP2C19-guided antiplatelet" in why
    assert "$" not in why


def test_a_claim_nothing_honours_states_the_real_reason():
    """'priced in the modeled total by antidepressant selection' for a rapid
    metabolizer whose antidepressant decision never ran."""
    er = {"findings_with_economics": [{
        "finding": "CYP2C19 — top-drug actionable (amitriptyline)", "gene": "CYP2C19"}]}
    mt = _mt(decisions=[{"decision": "clopidogrel", "label": "x", "genes": ["CYP2C19"],
                         "nmb": 0.0}],
             excluded=[{"label": "CYP2C19 — top-drug actionable (amitriptyline)",
                        "method": "ACTIONABLE_FINDING_NO_ECONOMIC_ANCHOR",
                        "reason": "actionable finding with no economic anchor yet: PMID 27997040"}])
    R.reconcile(er, mt)
    why = er["findings_with_economics"][0]["not_valued_reason"]
    assert "valued once" not in why and "PMID 27997040" in why


def test_a_gene_the_modeled_total_does_not_decide_is_left_alone():
    row = {"finding": "Wellness trait", "gene": "XYZ9", "cost": 10, "outcome_value": 5}
    er = {"findings_with_economics": [dict(row)]}
    assert R.reconcile(er, _mt())["reconciled"] == 0
    assert er["findings_with_economics"][0] == row


def test_no_finding_in_the_pool_means_no_life_years():
    """The Markov arm takes no finding input; with no finding in the pool its
    0.2988 life-years were printed on every report (audit 2026-09-27)."""
    from econ.qualified_surface import from_pooled_economics
    voi = {"pooled_economics": {"available": False,
                                "unavailable_reason": "no finding enters the pooled model"},
           "markov": {"incremental_life_years": 0.2988,
                      "life_years_evidence_qualified": False}}
    (ly,) = [r for r in from_pooled_economics(voi) if r.quantity == "ΔLY"]
    assert ly.value is None
    voi["pooled_economics"] = {"available": True, "cea": {}}
    (ly,) = [r for r in from_pooled_economics(voi) if r.quantity == "ΔLY"]
    assert ly.value == 0.2988      # shown (not bookable) only when a pool exists


def test_a_non_us_vka_row_is_not_a_duplicate_of_the_warfarin_decision():
    """The warfarin model values warfarin; acenocoumarol is not marketed in
    the US, so its top-drug row is a sourced zero, not 'counted elsewhere'."""
    from econ import modeled_total as MT
    fwe = [{"kind": "pgx", "gene": "CYP2C9", "drug": "", "registry_basis": "hypothetical",
            "finding": "CYP2C9 — top-drug actionable (acenocoumarol)"}]
    out = MT.build(disease_rows=[], fwe_rows=fwe, pgx_table={},
                   evidence_haircut=lambda c: 1.0, wtp=1e5, test_cost=599.0,
                   alt_wtp=None, sex="male", age=45, pgx_called={"CYP2C9", "VKORC1"})
    (e,) = [x for x in out["excluded"] if "acenocoumarol" in x["label"]]
    assert e["method"] == "ZERO_DECISION_DELTA" and "not marketed in the US" in e["reason"]


def test_every_rewritten_row_carries_its_verdict_state():
    """The table's badge and the classification read the same verdict: a
    reproductive carrier row is reproductive information, not 'no model'."""
    er = {"findings_with_economics": [
        {"finding": "HBB carrier — heterozygote health", "gene": "HBB"},
        {"finding": "LDLR familial hypercholesterolemia (heterozygous)", "gene": "LDLR"}]}
    mt = _mt(decisions=[{"decision": "carrier_fh", "label": "FH statin", "genes": ["LDLR"],
                         "nmb": 14100.0, "exposure": 1.0, "status": "EXPECTED / MODELED"}],
             excluded=[{"label": "HBB carrier — heterozygote health", "genes": ["HBB"],
                        "reason": "value belongs to another beneficiary",
                        "method": "REPRODUCTIVE_INFORMATION_VALUE"}])
    R.reconcile(er, mt)
    hbb, ldlr = er["findings_with_economics"]
    assert hbb["per_finding_state"] == "REPRODUCTIVE_INFORMATION_VALUE"
    assert "reproductive ledger" in hbb["not_valued_reason"]
    assert ldlr["per_finding_state"] == "COUNTED_ELSEWHERE"
    assert "'FH statin'" in ldlr["not_valued_reason"]


def test_the_two_unread_producer_reasons_are_classified():
    from econ.monetization_state import classify_legacy, State
    assert classify_legacy({"reason": "Reported as a signal, not monetized: the composite "
                                      "aggregates variants already valued individually"}) \
        is State.HYPOTHETICAL_NO_MODEL      # a signal, not a decision: no claim
                                            # that another row prices it
    assert classify_legacy({"reason": "No economic pathway owns this finding: its producer "
                                      "emits no valuation for it."}) is State.HYPOTHETICAL_NO_MODEL


def test_the_findings_first_cell_reads_the_verdict():
    """A no-change finding reads "No change in care", not "Not yet
    economically modeled" (audit 2026-09-27, defect 4c)."""
    from types import SimpleNamespace
    from report.findings_first import _verdict_cell
    f = SimpleNamespace(reason_not_monetized=R.MARK + "valued at zero: care does not "
                        "change under a guideline (Endocrine Society 2024)")
    assert "No change in care" in _verdict_cell(f)
    assert _verdict_cell(SimpleNamespace(reason_not_monetized="other")) == ""


def test_a_reproductive_row_points_to_its_ledger_in_findings_first():
    from types import SimpleNamespace
    from report.findings_first import _verdict_cell
    f = SimpleNamespace(reason_not_monetized="Reproductive decision information: what "
                                             "partner testing would resolve ...")
    assert "Reproductive information" in _verdict_cell(f)        # reader wording, not the internal ledger name (final audit)
