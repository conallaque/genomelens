# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The projected layer matches a finding to a decision model by its DRUG, never by its gene alone (E-129).

`econ/totals/projected_value.py::_decisions_for` took every decision of the row's gene, so a CYP2D6 poor metabolizer's tricyclic row (the
gene's second curated row, `PGX_EXTRA_DECISION_ROWS`) read "Computed: zero from the published evidence (measured null)" pointing at the
codeine/tramadol analgesia trial, while its own one-verdict reason said "actionable, with no economic estimate yet" (one rc14 genome), and
an amitriptyline row of CYP2C19 was "valued by" the clopidogrel model. A row that names a drug now takes only that drug's decisions
(`modeled_total.named_decisions`, the rule `resolve_gene_route` and the modeled total's router keep), and so do the no-change rows,
conditional values and testing strategies the gene meets after it. A drug with no decision of its own shows its own value: here the
drug's own trial, `Published` with its citation (the project's rules of 2026-11-28 and 2026-11-29), never another drug's null and never a
measured-null state. Synthetic phenotypes through the economics layer's own finding builder and the modeled total; no person, no genome.
"""
from __future__ import annotations

import pytest
from _drug_keyed_e1 import PHENOTYPES, build, rows_for, scenario

from core import provenance_labels as pl
from econ.pathways.pgx.pgx_value_qualification import PRINTED_RESULTS
from econ.qualification import per_finding_reconcile as PFR
from econ.totals import health_economics as he
from econ.totals import modeled_total as M
from econ.totals import projected_value as PV

_OPIOID = "CYP2D6-guided opioid analgesia"


def _entry(econ: dict, mt: dict, drug: str) -> dict:
    (r,) = [r for r in econ["findings_with_economics"] if r.get("drug") == drug]
    return PV.entry_for(r, mt)


def test_the_cyp2d6_tricyclic_row_no_longer_borrows_the_opioid_null():
    econ, mt = scenario("CYP2D6", "Poor Metabolizer")
    assert any(d.get("decision") == "opioid_analgesia" and d.get("status") == "MEASURED NULL" for d in mt["decisions"]), "anti-vacuity"
    tri = _entry(econ, mt, "tricyclic antidepressants")
    assert tri["state"] == PV.NO_MODEL_YET and tri["sound_value"] is None
    assert _OPIOID not in tri["pointer"] and "measured null" not in tri["sound_text"]
    assert all("analgesia" not in v["text"] for v in tri.get("shown_values") or ())
    codeine = _entry(econ, mt, "codeine / tramadol")
    assert codeine["state"] == PV.COMPUTED_ZERO and _OPIOID in codeine["pointer"], "the codeine row keeps its own trial's null"


def test_the_tricyclic_row_shows_its_own_drugs_trial_published_and_cited():
    econ, mt = scenario("CYP2D6", "Poor Metabolizer")
    [v] = _entry(econ, mt, "tricyclic antidepressants")["shown_values"]
    pr = PRINTED_RESULTS["CYP2D6"]
    assert v == {"label": pl.PUBLISHED, "text": pr.statement, "basis": pr.citation}
    assert "PMID 40769295" in v["basis"] and "codeine" not in v["text"], "the codeine row's scope line is not printed here"


def test_a_printed_result_is_named_by_its_own_drug():
    """Each gene's printed result names the drug it is about, and that drug's word is in its own statement (they cannot drift apart)."""
    assert set(PV.PRINTED_RESULT_DRUG) == set(PRINTED_RESULTS)
    for g, word in PV.PRINTED_RESULT_DRUG.items():
        assert word in PRINTED_RESULTS[g].statement.lower(), g


def test_a_drug_row_takes_no_other_drugs_decision_of_its_gene():
    econ, mt = scenario("CYP2C19", "Poor Metabolizer", ("amitriptyline",))
    assert any(d.get("decision") == "clopidogrel" for d in mt["decisions"]), "anti-vacuity"
    ami = _entry(econ, mt, "amitriptyline")
    assert ami["state"] not in (PV.VALUED_BY_DECISION, PV.COMPUTED_ZERO) and "antiplatelet" not in ami["pointer"]
    assert _entry(econ, mt, "clopidogrel")["state"] == PV.VALUED_BY_DECISION
    # a split row (`_after_10y`) is its base decision's
    econ, mt = scenario("DPYD", "Poor Metabolizer", ("capecitabine",))
    assert _entry(econ, mt, "capecitabine")["state"] == PV.VALUED_BY_DECISION


def test_a_drug_row_takes_only_its_own_drugs_no_change_row():
    """CYP2C19 IM: the SSRI guideline's no-change rows value the amitriptyline row at zero, as its verdict says, and nothing else."""
    econ, mt = scenario("CYP2C19", "Intermediate Metabolizer", ("amitriptyline",))
    assert {z.get("decision") for z in mt["no_change_in_care"]} >= {"antidepressant_long_horizon"}, "anti-vacuity"
    ami = _entry(econ, mt, "amitriptyline")
    assert ami["state"] == PV.COMPUTED_ZERO and "SSRI" in ami["pointer"]
    row = {"finding": "CYP2C19 Intermediate Metabolizer (clopidogrel)", "gene": "CYP2C19", "drug": "clopidogrel"}
    assert PV._no_change_for(row, mt) is None


def test_a_drug_row_takes_no_other_drugs_conditional_value():
    mt = {"conditional": [{"decision": "cyp2c19_p2y12_deescalation", "genes": ["CYP2C19"], "value_if_context": 120.0,
                           "label": "de-escalation", "context": "after a stent"}]}
    clo = {"finding": "CYP2C19 Poor Metabolizer (clopidogrel)", "gene": "CYP2C19", "drug": "clopidogrel"}
    ami = {"finding": "CYP2C19 Poor Metabolizer (amitriptyline)", "gene": "CYP2C19", "drug": "amitriptyline"}
    assert PV._conditionals_for(clo, mt) and not PV._conditionals_for(ami, mt)


def test_a_drug_row_takes_no_other_drugs_testing_strategy():
    ts = [{"decision": "clopidogrel", "genes": ["CYP2C19"], "nmb_per_patient_tested": 50.0, "label": "x"}]
    ami = {"finding": "CYP2C19 Poor Metabolizer (amitriptyline)", "gene": "CYP2C19", "drug": "amitriptyline"}
    assert PV._population_projection(ami, ts) is None
    # (the clopidogrel side is reached only through a sourced chance of a prescription; the key alone is checked)
    assert PV._keyed(PV._drug_keys({"drug": "clopidogrel"}), "clopidogrel")


@pytest.mark.parametrize("row, want", [
    ({"drug": "codeine / tramadol"}, {"opioid_analgesia"}),
    ({"drug": "tricyclic antidepressants"}, {"antidepressant_long_horizon", "antidepressant_selection"}),
    ({"drug": "ondansetron"}, set()),                                          # a named drug no decision values has none
    ({"finding": "CYP2C19 Poor Metabolizer (clopidogrel)"}, {"clopidogrel", "clopidogrel_stroke"}),   # the label's drug
    ({"finding": "Hereditary hemochromatosis (mild variant)"}, None),          # a parenthesis that names no drug is not one
    ({"finding": "RYR1 pathogenic", "gene": "RYR1"}, None),                    # no drug: the gene is the only key
])
def test_the_rows_drug_keys(row, want):
    assert PV._drug_keys(row) == want


def _rows():
    """Every production-shaped curated drug row (each gene's rows, its second-decision rows included) at every actionable phenotype."""
    for gene in sorted(set(he.PGX_ECONOMICS) | set(he.PGX_EXTRA_DECISION_ROWS)):
        for ph in PHENOTYPES:
            if he._is_actionable_pgx(ph):
                rows = rows_for(gene, ph)
                if rows and M.GENE_DECISIONS.get(gene):
                    yield gene, ph


@pytest.mark.parametrize("gene, ph", list(_rows()))
def test_every_curated_drug_row_is_valued_only_by_its_own_drugs_decisions_and_agrees_with_its_verdict(gene, ph):
    rows = rows_for(gene, ph)
    mt = build(rows)
    econ = {"findings_with_economics": [dict(r) for r in rows]}
    PFR.reconcile(econ, mt)
    labels = {str(d.get("decision") or "").removesuffix("_after_10y"): str(d.get("label") or "") for d in mt.get("decisions") or ()}
    for r in econ["findings_with_economics"]:
        e = PV.entry_for(r, mt)
        own = M.named_decisions(r.get("drug"))
        for k, lab in labels.items():
            if k not in own and lab:
                assert f"'{lab}'" not in e["pointer"], f"{r['finding']}: another drug's decision {k}"
        if e["state"] == PV.VALUED_BY_DECISION:
            assert e["decision"].removesuffix("_after_10y") in own
        st = r.get("per_finding_state")
        if st == "COUNTED_ELSEWHERE":
            assert e["state"] in (PV.VALUED_BY_DECISION, PV.COMPUTED_ZERO), r["finding"]
        elif st == "ZERO_DECISION_DELTA":
            # a CYP2C19 rapid or ultrarapid clopidogrel row meets its OWN drug's de-escalation value (conditional) while its verdict reads
            # "valued at zero": a disagreement main already has, not another drug's verdict (logged in the error ledger, open)
            own_cond = e["state"] == PV.CONDITIONAL and r.get("drug") == "clopidogrel"
            assert e["state"] == PV.COMPUTED_ZERO or own_cond, r["finding"]
        elif st:
            # a verdict that is not a zero is never a computed zero either (E-210: the SLCO1B1 simvastatin rows read "no change in care")
            assert e["state"] not in (PV.VALUED_BY_DECISION, PV.COMPUTED_ZERO) and "measured null" not in e["sound_text"], r["finding"]
