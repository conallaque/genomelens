# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Pharmacogenomic benefit ids are keyed by the DECISION, not the gene (route 05, lane B, B2, 2026-11-22).

`_canonical_pgx_benefit_id` matched the gene and returned the first decision found, so a second decision for a mapped gene
would have been booked under the first one's id (docs/evidence/opportunities/PGX-SCAN.md, "A precondition defect that would
manufacture collisions"). The resolver now reads the drug against the words each declared decision is known by.
"""
from __future__ import annotations

import pytest

from econ.pathways.pgx import pgx_pathways as P
from econ.totals import health_economics as he

#: The gene-to-id mapping every live PGx row carried before this change; production must not move.
LIVE_IDS = {
    "CYP2C9": "benefit:pgx:warfarin_dosing", "VKORC1": "benefit:pgx:warfarin_dosing",
    "CYP2C19": "benefit:pgx:clopidogrel",
    "CYP3A5": "benefit:pgx:tacrolimus_dosing", "TPMT": "benefit:pgx:thiopurines_azathioprine_6_mercaptopurine",
    "NUDT15": "benefit:pgx:thiopurines_azathioprine_6_mercaptopurine", "SLCO1B1": "benefit:pgx:simvastatin_myopathy_avoidance",
    "UGT1A1": "benefit:pgx:irinotecan_dosing", "DPYD": "benefit:pgx:fluoropyrimidines_5_fluorouracil_capecitabine",
    "HLA-B*57:01": "benefit:pgx:abacavir",
}
#: CYP2D6 informs two decisions since the split (lane B, B17), one live row each, so its id is by drug and not by gene
CYP2D6_IDS = {"codeine / tramadol": "benefit:pgx:codeine_tramadol_analgesia", "tricyclic antidepressants": "benefit:pgx:tricyclic_dosing"}


@pytest.mark.parametrize("gene, drug", [("CYP2C19", "voriconazole"), ("CYP2C9", "phenytoin"), ("CYP2D6", "tamoxifen"),
                                        ("CYP2D6", "ondansetron"), ("CYP2C9", "celecoxib (NSAID)")])
def test_a_second_decision_for_a_mapped_gene_is_not_booked_under_the_first(gene, drug):
    """The three collisions the scan names: each pair is undeclared, so it gets no id, not its gene's first decision's id."""
    assert he._canonical_pgx_benefit_id(gene, drug) == ""
    if gene in LIVE_IDS:
        assert he._canonical_pgx_benefit_id(gene, "") == LIVE_IDS[gene]      # the gene's one declared decision still resolves
    else:
        assert he._canonical_pgx_benefit_id(gene, "") == ""                  # CYP2D6 has two: which one cannot be told


def test_every_live_row_keeps_its_id():
    for gene, econ in he.PGX_ECONOMICS.items():
        rows = (econ, *he.PGX_EXTRA_DECISION_ROWS.get(gene, ()))
        for row in rows:
            want = LIVE_IDS[gene] if gene in LIVE_IDS else CYP2D6_IDS[row["drug"]]
            assert he._canonical_pgx_benefit_id(gene, row["drug"]) == want, (gene, row["drug"])
    res = he.analyze_health_economics(findings={"pgx_summary": {g: {"phenotype": "Poor Metabolizer"} for g in he.PGX_ECONOMICS}},
                                      snps_df=None)
    rows = res["findings_with_economics"]
    assert rows and all(f["canonical_benefit_id"] == (LIVE_IDS.get(f["gene"]) or CYP2D6_IDS[f["drug"]]) for f in rows)


def test_both_captions_of_each_pathway_resolve_to_its_decision():
    """`PGX_ECONOMICS` and the pathway registry caption the same drug differently ("6-MP" against "6-mercaptopurine")."""
    for p in P.DRUG_GENE_PATHWAYS:
        assert P.benefit_id_for(p.gene, p.drug) == p.economic_benefit_id, p.gene
        live = he.PGX_ECONOMICS.get(p.gene)
        if live:
            assert P.benefit_id_for(p.gene, live["drug"]) == p.economic_benefit_id, p.gene


def test_every_declared_decision_has_drug_words():
    declared = {d for ds in P.DECISIONS_BY_GENE.values() for d in ds}
    assert declared == set(P.DECISION_DRUG_TERMS) and all(P.DECISION_DRUG_TERMS[d] for d in declared)
    assert declared <= set(P.DECISION_IDENTITY)


def test_the_gene_view_holds_only_genes_with_one_decision():
    view = P.SECONDARY_BENEFIT_IDS
    # CYP2D6 left the view when it gained a second decision; HLA-B*58:01 joined it with an identity only (lane B, phase 3), and is not a live PGx_ECONOMICS row
    assert view == {**{g: LIVE_IDS[g] for g in ("CYP2C9", "VKORC1", "CYP3A5", "SLCO1B1", "UGT1A1")}, "HLA-B*58:01": "benefit:pgx:allopurinol"}
    one_each = {g: (d,) for g, d in P.SECONDARY_BENEFIT_IDS.items()}
    assert {g: P.DECISIONS_BY_GENE[g] for g in one_each} == one_each


@pytest.fixture
def tamoxifen(monkeypatch):
    """A second CYP2D6 decision, declared the way a future pathway would be."""
    secondary = dict(P.SECONDARY_DECISIONS, **{"benefit:pgx:tamoxifen": ("CYP2D6",)})
    by_gene = P.decisions_by_gene(secondary=secondary)
    monkeypatch.setattr(P, "SECONDARY_DECISIONS", secondary)
    monkeypatch.setattr(P, "DECISIONS_BY_GENE", by_gene)
    monkeypatch.setattr(P, "DECISION_DRUG_TERMS", dict(P.DECISION_DRUG_TERMS, **{"benefit:pgx:tamoxifen": ("tamoxifen",)}))
    return P.secondary_gene_view(by_gene, secondary)


def test_a_declared_third_decision_resolves_by_its_drug(tamoxifen):
    assert he._canonical_pgx_benefit_id("CYP2D6", "tamoxifen") == "benefit:pgx:tamoxifen"
    assert he._canonical_pgx_benefit_id("CYP2D6", "codeine / tramadol") == "benefit:pgx:codeine_tramadol_analgesia"
    assert he._canonical_pgx_benefit_id("CYP2D6", "") == ""                 # three decisions: which one cannot be told
    assert "CYP2D6" not in tamoxifen and tamoxifen["CYP2C9"] == LIVE_IDS["CYP2C9"]


def test_a_caption_naming_two_decisions_of_one_gene_resolves_to_neither(tamoxifen):
    assert he._canonical_pgx_benefit_id("CYP2D6", "codeine or tamoxifen") == ""


def test_a_decision_shared_by_two_genes_is_still_one_id():
    assert P.benefit_id_for("CYP2C9", "warfarin") == P.benefit_id_for("VKORC1", "warfarin") == "benefit:pgx:warfarin_dosing"
    assert P.benefit_id_for("tpmt", "Thiopurines (azathioprine / 6-MP)") == P.benefit_id_for("NUDT15", "azathioprine")
    audit = P.audit_decision_identity()
    assert audit["converging_decisions"]["benefit:pgx:warfarin_dosing"] == ["CYP2C9", "VKORC1"]
    assert audit["decisions_without_identity"] == []
