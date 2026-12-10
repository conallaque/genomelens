# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""External review, 2026-11-24 (Lane E, P0-1): an adjudication belongs to (gene, drug, decision), never to the gene alone.

The modeled total's person-level gate answered "the CPIC SSRI guideline starts a CYP2C19 intermediate metabolizer at the standard
dose: no change in care" for the antidepressant decisions, and then restated every routed finding row of the same gene with that
verdict, among them "CYP2C19 Intermediate Metabolizer (clopidogrel)", a finding priced by four clopidogrel decisions. A poor
metabolizer's clopidogrel row said the same about "an alternative to citalopram or escitalopram", and in the public cohort a CYP2C19
row took a CYP2D6 reason. This file pins the modeled total's own entries (`excluded`, `no_change_in_care`, `decisions`); the printed
per-finding verdict that reads them is pinned in test_drug_keyed_verdicts_e1.py.

Each test below fails on the code at batch 1 (0f5603ad) and passes on the fix. Synthetic inputs only."""
from __future__ import annotations

import pytest
from _drug_keyed_e1 import (
    ANTIDEPRESSANT_KEYS,
    SSRI_WORDS,
    build,
    drug_names_of,
    excluded,
    multi_drug_genes,
    rows_for,
    scenario,
    scenarios,
    wrong_drugs,
)

from econ import modeled_total as MT


# ── the claim: CYP2C19 clopidogrel carries the SSRI guideline's verdict ────────────────────────────────────────────────────
@pytest.mark.parametrize("phenotype", ["Intermediate Metabolizer", "Poor Metabolizer"])
def test_the_clopidogrel_row_is_not_restated_by_the_ssri_guideline(phenotype):
    _, mt = scenario("CYP2C19", phenotype)
    (e,) = excluded(mt, f"CYP2C19 {phenotype} (clopidogrel)")
    assert not any(w in e["reason"] for w in SSRI_WORDS), e["reason"]
    assert e["reason"] == MT.EXCL_BY_DECISION and e["method"] == "COUNTED_ELSEWHERE"
    assert e["drug"] == "clopidogrel" and set(e["decisions"]) == {"clopidogrel", "clopidogrel_stroke"}
    # priced by its own decisions, whose money is untouched; the antidepressant decisions are not among them
    priced = [d for d in mt["decisions"] if d["decision"].startswith("clopidogrel")]
    assert {d["decision"] for d in priced} >= {"clopidogrel", "clopidogrel_stroke"}
    assert all(d.get("nmb") is not None for d in priced)
    assert not any(d["decision"] in ANTIDEPRESSANT_KEYS for d in mt["decisions"])


def test_a_cyp2d6_poor_metabolizer_does_not_lend_its_reason_to_a_cyp2c19_row():
    """The cohort's huAA16BD printed 'a CYP2D6 poor or ultrarapid metabolizer ... paroxetine' on its CYP2C19 clopidogrel row:
    the antidepressant outcome reads CYP2D6 first, and the row took it."""
    mt = build(rows_for("CYP2C19", "Intermediate Metabolizer") + rows_for("CYP2D6", "Poor Metabolizer"))
    (e,) = excluded(mt, "CYP2C19 Intermediate Metabolizer (clopidogrel)")
    assert e["reason"] == MT.EXCL_BY_DECISION


# ── nothing is dropped: the SSRI verdict stays, under the decision it is about ────────────────────────────────────────────
def test_an_intermediate_metabolizers_ssri_verdict_stays_in_the_no_change_table():
    _, mt = scenario("CYP2C19", "Intermediate Metabolizer")
    rows = [z for z in mt["no_change_in_care"] if z.get("decision") in ANTIDEPRESSANT_KEYS]
    assert {z["decision"] for z in rows} == set(ANTIDEPRESSANT_KEYS)
    assert all("SSRI" in z["reason"] and z["nmb"] == 0.0 for z in rows)


def test_a_poor_metabolizers_ssri_verdict_stays_as_an_exclusion_labeled_by_its_decision():
    _, mt = scenario("CYP2C19", "Poor Metabolizer")
    ex = [e for e in mt["excluded"] if set(e.get("decisions") or ()) & set(ANTIDEPRESSANT_KEYS)]
    assert {k for e in ex for k in e["decisions"]} == set(ANTIDEPRESSANT_KEYS)
    for e in ex:
        assert e["method"] == "ACTIONABLE_FINDING_NO_ECONOMIC_ANCHOR" and "SSRI" in e["reason"]
        assert MT.DECISIONS[e["decisions"][0]].label in e["label"]


def test_a_cyp2d6_findings_antidepressant_half_is_stated_under_its_own_decision():
    """B17 split the lumped 'codeine / antidepressants' finding into two (batch 2). The opioid row is priced by the opioid decision (a measured
    null), so it stays 'priced by the clinical decision it changes'; the tricyclic row states the antidepressant decisions' own actionable,
    unquantified verdict as its exclusion, and nothing of it is written onto the opioid row."""
    _, mt = scenario("CYP2D6", "Poor Metabolizer")
    (e,) = excluded(mt, "CYP2D6 Poor Metabolizer (codeine / tramadol)")
    assert e["reason"] == MT.EXCL_BY_DECISION
    assert set(e["decisions"]) == {"opioid_analgesia"}
    (t,) = excluded(mt, "CYP2D6 Poor Metabolizer (tricyclic antidepressants)")
    assert set(t["decisions"]) == set(ANTIDEPRESSANT_KEYS) and t["method"] == "ACTIONABLE_FINDING_NO_ECONOMIC_ANCHOR"
    ex = [x for x in mt["excluded"] if set(x.get("decisions") or ()) <= set(ANTIDEPRESSANT_KEYS) and x.get("decisions")]
    assert {k for x in ex for k in x["decisions"]} == set(ANTIDEPRESSANT_KEYS)
    assert all(x["method"] == "ACTIONABLE_FINDING_NO_ECONOMIC_ANCHOR" for x in ex)
    assert [d["decision"] for d in mt["decisions"]] == ["opioid_analgesia"]


# ── another drug of the same gene is restated by ITS adjudication ──────────────────────────────────────────────────────────
def test_a_citalopram_row_of_the_same_gene_still_takes_the_ssri_verdict():
    _, mt = scenario("CYP2C19", "Poor Metabolizer", ("citalopram",))
    (cit,) = excluded(mt, "CYP2C19 Poor Metabolizer (citalopram)")
    assert set(cit["decisions"]) == set(ANTIDEPRESSANT_KEYS)
    assert "SSRI" in cit["reason"] and cit["method"] == "ACTIONABLE_FINDING_NO_ECONOMIC_ANCHOR"
    (clo,) = excluded(mt, "CYP2C19 Poor Metabolizer (clopidogrel)")
    assert clo["reason"] == MT.EXCL_BY_DECISION


# ── the key itself ─────────────────────────────────────────────────────────────────────────────────────────────────────────
@pytest.mark.parametrize("drug, genes, want", [
    ("clopidogrel", {"CYP2C19"}, ("clopidogrel", "clopidogrel_stroke")),
    ("citalopram", {"CYP2C19"}, ANTIDEPRESSANT_KEYS),
    ("amitriptyline", {"CYP2C19"}, ANTIDEPRESSANT_KEYS),
    ("codeine / antidepressants", {"CYP2D6"}, ("antidepressant_long_horizon", "antidepressant_selection", "opioid_analgesia")),
    ("fluoropyrimidines (5-fluorouracil / capecitabine)", {"DPYD"}, ("dpyd", "dpyd_breast")),
    ("thiopurines (azathioprine / 6-MP)", {"NUDT15"}, ("thiopurine",)),
    ("simvastatin", {"SLCO1B1"}, ("statin_slco1b1",)),
    # a finding that names no drug is priced by all of its gene's decisions: the gene is the only key it has
    (None, {"CYP2C19"}, tuple(sorted(MT.GENE_DECISIONS["CYP2C19"]))),
    ("", {"RYR1"}, ("ryr1_anesthesia",)),
    # a drug none of the gene's decisions values falls back to the gene's, never to another gene's
    ("warfarin", {"CYP2C19"}, tuple(sorted(MT.GENE_DECISIONS["CYP2C19"]))),
])
def test_decisions_of_keys_a_finding_by_gene_and_drug(drug, genes, want):
    assert MT.decisions_of(drug, genes) == tuple(sorted(want))


def test_an_adjudication_restates_a_row_only_for_its_own_decision_and_only_when_none_of_the_rows_decisions_is_left():
    clopidogrel_row = {"decisions": ["clopidogrel", "clopidogrel_stroke"]}
    ssri_row = {"decisions": list(ANTIDEPRESSANT_KEYS)}
    gene_row = {"decisions": sorted(MT.GENE_DECISIONS["CYP2C19"])}
    assert not MT._adjudicates(clopidogrel_row, set(ANTIDEPRESSANT_KEYS), set())
    assert MT._adjudicates(ssri_row, {"antidepressant_long_horizon"}, {"clopidogrel"})
    assert not MT._adjudicates(gene_row, set(ANTIDEPRESSANT_KEYS), {"clopidogrel"})   # still priced by clopidogrel
    assert MT._adjudicates(gene_row, set(ANTIDEPRESSANT_KEYS), set())                 # nothing left: the verdict is its own
    assert not MT._adjudicates({}, set(ANTIDEPRESSANT_KEYS), set())                   # an entry that names no decision is never restated


# ── the guard: every gene, every actionable phenotype ──────────────────────────────────────────────────────────────────────
def test_the_guard_is_in_scope_where_the_defect_was():
    multi = multi_drug_genes()
    assert {"CYP2C19", "CYP2D6"} <= multi, multi
    assert "CYP2C19" in MT.GENE_DECISIONS and "clopidogrel" in MT.DRUG_DECISION


def test_the_guard_flags_the_defect_it_guards_against():
    """Non-vacuity: the text that was printed on the clopidogrel row fails the check; its own decision's text passes."""
    old = ("Valued at zero: no change in care for this genotype: CPIC 2023 SSRI guideline starts a CYP2C19 normal, rapid or "
           "intermediate metabolizer on citalopram, escitalopram or sertraline at the recommended starting dose")
    assert wrong_drugs(old, "clopidogrel", ["clopidogrel", "clopidogrel_stroke"]) == {"citalopram", "escitalopram", "sertraline"}
    assert not wrong_drugs(old, "citalopram", ANTIDEPRESSANT_KEYS)
    assert not wrong_drugs(MT.EXCL_BY_DECISION, "clopidogrel", ["clopidogrel"])
    assert {"citalopram", "clopidogrel"} <= drug_names_of(MT.GENE_DECISIONS["CYP2C19"])


def test_no_exclusion_names_a_drug_that_is_not_its_findings_across_every_gene_and_phenotype():
    checked = 0
    genes_checked: set[str] = set()
    bad: list[str] = []
    for gene, ph in scenarios():
        rows = rows_for(gene, ph)
        if not rows:
            continue
        _, mt = scenario(gene, ph)
        drug = {r["finding"]: str(r.get("drug") or "") for r in rows}
        for e in mt["excluded"]:
            if e["label"] not in drug:
                continue                      # an entry about a finding row of this scenario (the oracle needs its drug)
            checked += 1
            genes_checked |= set(e.get("genes") or ())
            for w in wrong_drugs(str(e.get("reason") or ""), drug[e["label"]], e.get("decisions") or ()):
                bad.append(f"{gene} {ph}: excluded '{e['label']}' names {w}")
    assert not bad, "\n".join(bad)
    # not vacuous: the multi-drug genes were reached, with routed entries in each
    assert checked >= 8, checked
    assert {"CYP2C19", "CYP2D6"} <= genes_checked, genes_checked


def test_several_drug_rows_of_one_gene_each_keep_their_own_exclusion():
    """The synthetic path builds one first-drug row per gene; the PGx section lists several drugs per phenotype. Feed three."""
    for ph in ("Poor Metabolizer", "Intermediate Metabolizer"):
        econ, mt = scenario("CYP2C19", ph, ("citalopram", "amitriptyline"))
        own = {f["finding"]: f["drug"] for f in econ["findings_with_economics"]}
        assert len(own) == 3
        for e in mt["excluded"]:
            if e["label"] in own:
                assert not wrong_drugs(e["reason"], own[e["label"]]), (ph, e["label"], e["reason"])
