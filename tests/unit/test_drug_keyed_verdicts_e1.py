# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""External review, 2026-11-24 (Lane E, P0-1), the printed side: the per-finding verdict (stage 20, `per_finding_reconcile`).

`verdict_for` read the exclusion with the finding's label first, so "CYP2C19 Intermediate Metabolizer (clopidogrel)" printed
"valued at zero: no change in care ... CPIC 2023 SSRI guideline ... citalopram, escitalopram or sertraline" in the main report, the
economics page and the findings-first page, with "TRUE ZERO" beside it and the clopidogrel decision's own $5.19 (a scenario) next to
it; the "decision model(s) of this report" branch never ran. Its gene-level fallback also took any exclusion of the gene. A verdict
now rests on the decisions the finding's own drug names, and a finding that stands for two drugs (CYP2D6 "codeine / antidepressants")
states both halves. The PGx section itself says "AVOID standard dose. Use prasugrel or ticagrelor" for a CYP2C19 intermediate
metabolizer on clopidogrel, so the old verdict also contradicted the report's own PGx page.

Each test fails on the code at batch 1 (0f5603ad) and passes on the fix. Synthetic inputs only."""
from __future__ import annotations

import pytest
from _drug_keyed_e1 import SSRI_WORDS, rows_for, scenario, scenarios, verdict, wrong_drugs

from econ.qualification import per_finding_reconcile as PFR


@pytest.mark.parametrize("phenotype", ["Intermediate Metabolizer", "Poor Metabolizer"])
def test_the_clopidogrel_verdict_is_the_clopidogrel_decisions(phenotype):
    econ, mt = scenario("CYP2C19", phenotype)
    v = verdict(econ, f"CYP2C19 {phenotype} (clopidogrel)")
    assert not any(w in v for w in SSRI_WORDS), v
    assert v.startswith(PFR.MARK + "valued once, by the decision model(s) of this report")
    assert PFR.state_of(v) == "COUNTED_ELSEWHERE"
    for d in mt["decisions"]:
        assert f"'{d['label']}'" in v          # every priced decision is named, none is another drug's
    assert "antidepressant" not in v.lower()


def test_a_cyp2d6_findings_two_drugs_each_keep_their_own_verdict():
    """B17 split the lumped 'codeine / antidepressants' finding into two (batch 2): the opioid row's verdict is the priced opioid decision (a
    measured null) and says nothing of antidepressants; the tricyclic row's is the antidepressant decisions' actionable, unquantified verdict
    and says nothing of the opioid decision. Neither half is dropped, and neither is written onto the other."""
    econ, mt = scenario("CYP2D6", "Poor Metabolizer")
    vo = verdict(econ, "CYP2D6 Poor Metabolizer (codeine / tramadol)")
    assert "CYP2D6-guided opioid analgesia" in vo and "a measured null" in vo and "antidepressant" not in vo.lower()
    vt = verdict(econ, "CYP2D6 Poor Metabolizer (tricyclic antidepressants)")
    assert "actionable, with no economic estimate yet" in vt and "tricyclic" in vt and "opioid analgesia" not in vt


def test_a_citalopram_row_of_the_same_gene_keeps_the_ssri_verdict_and_clopidogrel_does_not():
    econ, _ = scenario("CYP2C19", "Poor Metabolizer", ("citalopram",))
    assert "SSRI" in verdict(econ, "CYP2C19 Poor Metabolizer (citalopram)")
    assert "SSRI" not in verdict(econ, "CYP2C19 Poor Metabolizer (clopidogrel)")


def test_a_genes_exclusion_is_not_read_as_the_verdict_of_a_finding_of_another_drug():
    """The gene-level fallback (no decision priced for the gene) takes an exclusion only if it is about one of the finding's decisions."""
    antidepressant = {"label": "Pharmacogenomic-guided antidepressant selection (CYP2C19)", "genes": ["CYP2C19"],
                      "decisions": ["antidepressant_selection"], "method": "ACTIONABLE_FINDING_NO_ECONOMIC_ANCHOR",
                      "reason": "actionable finding, person-level value not quantified: CPIC 2023 SSRI guideline"}
    mt = {"decisions": [], "excluded": [antidepressant], "conditional": [], "no_change_in_care": []}
    clopidogrel = {"finding": "CYP2C19 Poor Metabolizer (clopidogrel)", "gene": "CYP2C19", "drug": "clopidogrel"}
    citalopram = {"finding": "CYP2C19 Poor Metabolizer (citalopram)", "gene": "CYP2C19", "drug": "citalopram"}
    assert "SSRI" not in str(PFR.verdict_for(clopidogrel, mt))
    assert "SSRI" in str(PFR.verdict_for(citalopram, mt))


def test_no_verdict_names_a_drug_that_is_not_its_findings_across_every_gene_and_phenotype():
    checked = 0
    genes_checked: set[str] = set()
    bad: list[str] = []
    for gene, ph in scenarios():
        if not rows_for(gene, ph):
            continue
        econ, _ = scenario(gene, ph)
        for f in econ["findings_with_economics"]:
            checked += 1
            genes_checked.add(gene)
            for w in wrong_drugs(str(f.get("per_finding_verdict") or ""), str(f.get("drug") or "")):
                bad.append(f"{gene} {ph}: verdict on '{f['finding']}' names {w}")
    assert not bad, "\n".join(bad)
    assert checked >= 8 and {"CYP2C19", "CYP2D6"} <= genes_checked, (checked, genes_checked)


def test_several_drug_rows_of_one_gene_each_keep_their_own_verdict():
    for ph in ("Poor Metabolizer", "Intermediate Metabolizer"):
        econ, _ = scenario("CYP2C19", ph, ("citalopram", "amitriptyline"))
        assert len(econ["findings_with_economics"]) == 3
        for f in econ["findings_with_economics"]:
            assert not wrong_drugs(f["per_finding_verdict"], f["drug"]), (ph, f["finding"], f["per_finding_verdict"])
        assert "SSRI" not in verdict(econ, f"CYP2C19 {ph} (clopidogrel)")
