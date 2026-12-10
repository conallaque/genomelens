# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The tricyclic genotype-informed estimate reaches the CYP2D6 row as well as the CYP2C19 row of the same prescribing decision (E-886). SYNTHETIC ROWS ONLY."""
from __future__ import annotations

from core import provenance_labels as pl
from econ.totals import row_estimates as re_

WTP = 118_891.36


def _rows(gene, drug):
    return [{"gene": gene, "drug": drug, "finding": f"{gene} (prescribing guidance applies) ({drug})"}]


def test_a_cyp2d6_tricyclic_row_and_a_cyp2c19_one_carry_the_same_single_figure():
    kw = dict(pgx_unresolved=[], wtp=WTP)
    d6 = re_.build(**kw, rows=_rows("CYP2D6", "amitriptyline"))
    c19 = re_.build(**kw, rows=_rows("CYP2C19", "amitriptyline"))
    assert [e["kind"] for e in d6] == [e["kind"] for e in c19] == ["tricyclic_genotype_informed"]
    assert d6[0]["value_usd"] == c19[0]["value_usd"] > 0
    both = re_.build(**kw, rows=_rows("CYP2D6", "amitriptyline") + _rows("CYP2C19", "amitriptyline"))
    assert len(both) == 1                                              # one figure per decision, not one per gene


def test_other_tricyclics_count_and_other_drugs_do_not():
    kw = dict(pgx_unresolved=[], wtp=WTP)
    for drug in ("nortriptyline", "clomipramine", "imipramine", "doxepin"):
        assert [e["kind"] for e in re_.build(**kw, rows=_rows("CYP2D6", drug))] == ["tricyclic_genotype_informed"]
    assert not re_.build(**kw, rows=_rows("CYP2D6", "codeine"))
    assert not re_.build(**kw, rows=_rows("CYP2C19", "clopidogrel"))


def test_the_figure_is_labeled_cited_and_flagged_and_shown_on_both_genes_rows():
    est = re_.build(pgx_unresolved=[], wtp=WTP, rows=_rows("CYP2D6", "amitriptyline"))
    (e,) = est
    assert e["label"] == pl.CALCULATED_FROM_PUBLISHED and "PMID 40769295" in e["basis"] and "PMID 15590749" in e["basis"] and "Not in any total" in e["basis"]
    assert "no result by gene or phenotype" in e["flag"] and "may understate" in e["basis"]
    for gene in ("CYP2D6", "CYP2C19"):
        (s,) = re_.shown_for({"gene": gene, "finding": f"{gene} (prescribing guidance applies) (amitriptyline)", "drug": "amitriptyline"}, est)
        assert s["estimate"] == "tricyclic_genotype_informed" and s["value_usd"] == e["value_usd"]
    assert not re_.shown_for({"gene": "CYP2D6", "finding": "CYP2D6 Poor Metabolizer (codeine)", "drug": "codeine"}, est)


def _prow(gene, drug, phenotype):
    return [{"gene": gene, "drug": drug, "phenotype": phenotype, "finding": f"{gene} {phenotype} ({drug})"}]


def test_a_reduced_function_cyp2d6_row_gets_the_pooled_value_allocated_by_phenotype():
    pooled = re_.amitriptyline_estimate(wtp=WTP)
    for ph in ("Intermediate Metabolizer", "Poor Metabolizer"):
        (e,) = re_.build(pgx_unresolved=[], wtp=WTP, rows=_prow("CYP2D6", "amitriptyline", ph))
        assert e["kind"] == "tricyclic_phenotype" and e["label"] == pl.ESTIMATED
        share = re_._D6_POOR + re_._D6_INTERMEDIATE
        assert e["weight"] == round(1 / share, 3) and abs(e["value_usd"] - pooled["value_usd"] / share) < 0.5      # the average over everyone is the trial's figure
        lo, hi = e["interval_usd"]
        assert lo < 0 < hi and lo < e["value_usd"] < hi                                                         # the trial's QALY interval crosses zero and is shown
        assert e["text"].startswith("Estimated, low confidence") and "no study prints a result by phenotype" in e["basis"]
        for pmid in ("40769295", "15590749"):
            assert pmid in e["basis"]
        assert "Not in any total" in e["basis"] and "lower bound" in e["basis"]


def test_the_allocation_conserves_the_trials_average_over_the_population():
    share = re_._D6_POOR + re_._D6_INTERMEDIATE
    e = re_.tricyclic_phenotype_estimate(wtp=WTP, phenotype="intermediate")
    pooled = re_.amitriptyline_estimate(wtp=WTP)["value_usd"]
    assert share * e["value_usd"] == __import__("pytest").approx(pooled, abs=0.5)


def test_ultrarapid_normal_and_a_row_without_a_phenotype_keep_the_pooled_figure():
    assert re_.tricyclic_phenotype_estimate(wtp=WTP, phenotype="ultrarapid") is None
    for rows in (_prow("CYP2D6", "amitriptyline", "Ultrarapid Metabolizer"), _prow("CYP2D6", "amitriptyline", "Normal Metabolizer"), _rows("CYP2C19", "amitriptyline")):
        assert [e["kind"] for e in re_.build(pgx_unresolved=[], wtp=WTP, rows=rows)] == ["tricyclic_genotype_informed"]


def test_one_figure_per_decision_when_both_genes_have_rows():
    rows = _prow("CYP2D6", "amitriptyline", "Intermediate Metabolizer") + _rows("CYP2C19", "amitriptyline")
    est = re_.build(pgx_unresolved=[], wtp=WTP, rows=rows)
    assert [e["kind"] for e in est] == ["tricyclic_phenotype"]
    for r in rows:
        assert re_.shown_for(r, est)
