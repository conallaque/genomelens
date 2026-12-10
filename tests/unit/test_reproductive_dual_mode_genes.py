# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""One copy in a dominant gene with a recessive childhood disorder gets the reproductive arm's labeled estimate (RC7 D-A-312, coordinator 12-02).

BRCA2/FANCD1, BRCA1/FANCS, PALB2/FANCN, BRIP1/FANCJ, RAD51C/FANCO and ATM/A-T: the partner's carrier frequency (gnomAD v4 x ClinVar P/LP,
the carrier-panel table's method, for the genes the panel lacks), the one-in-four chance per pregnancy when both are carriers, and a labeled
floor for the child's condition, in no total. SYNTHETIC findings only.
"""
from __future__ import annotations

import json

import pytest

from econ.parameters.currency import TARGET_YEAR, inflate_usd
from econ.pathways.reproductive import reproductive_information as R
from econ.totals import modeled_total as M
from econ.voi.value_of_information import reproductive_carrier_genes
from report.pages.economics.summary import _condition_evidence
from risk.clinical_variants import _classify

GENES = ("BRCA2", "BRCA1", "PALB2", "BRIP1", "RAD51C", "ATM")


def _f(gene, i=1, zygosity="heterozygous"):
    return dict(chrom="13", pos=1000 + i, ref="A", alt="G", gene=gene, condition="x", significance="Pathogenic", stars=2,
                vc="single_nucleotide_variant", is_vus=False, mc="frameshift_variant", zygosity=zygosity)


def test_every_named_gene_reaches_the_reproductive_list_without_changing_its_bucket():
    cvr = _classify([_f(g, i) for i, g in enumerate(GENES)], 0, "female")
    cats = {f["gene"]: f["category"] for f in cvr["findings"]}
    assert cats["BRCA2"] == cats["BRCA1"] == cats["PALB2"] == "actionable"
    assert cats["ATM"] == cats["BRIP1"] == "uncertain_inheritance" and cats["RAD51C"] == "dominant_risk"
    assert reproductive_carrier_genes(cvr) == sorted(GENES)


@pytest.mark.parametrize("gene", GENES)
def test_each_gene_has_a_partner_probability_and_a_labeled_condition_floor(gene):
    r = R.partner_testing(gene)
    p = r["partner_carrier_probability"]
    assert 0 < p < 0.02 and r["p_affected_per_pregnancy"] == pytest.approx(p / 4)
    lo, hi = r["partner_carrier_range_by_ancestry"]
    assert lo <= p <= hi
    cc = r["condition_evidence"]["cost_of_condition"]
    assert cc["label"] == "Hypothetical, based on assumptions" and cc["usd"] > 0 and "in no total" in cc["note"]
    assert gene not in {u["gene"] for u in M.reproductive_unresolved([], extra_genes=[gene])}


def test_the_panel_genes_keep_the_panel_source_and_the_others_name_theirs():
    assert R.partner_testing("ATM")["partner_frequency_source"] == R.SOURCE
    assert R.partner_testing("BRCA2")["partner_frequency_source"] == R.DUAL_SOURCE


def test_the_dual_table_reproduces_the_panel_table_on_two_genes():
    prov = json.loads(R.DUAL_TABLE.read_text())["provenance"]
    assert set(prov["reproduction"]) == {"FANCA", "ATM"}
    assert all(0.9 <= v["ratio"] <= 1.1 for v in prov["reproduction"].values())


def test_the_fanconi_floor_is_the_transplant_share_times_the_drg_014_payment():
    cc = R.partner_testing("BRCA2")["condition_evidence"]["cost_of_condition"]
    assert cc["usd"] == pytest.approx(130 / 193 * round(inflate_usd(150_978.32, 2024, TARGET_YEAR), 2), abs=0.01)
    assert any("D1" in a and "may not apply" in a for a in cc["assumptions"])


def test_the_page_states_the_floor_and_no_published_incidence_it_does_not_have():
    html = _condition_evidence(R.partner_testing("BRCA2")["condition_evidence"])
    assert "Hypothetical, based on assumptions" in html and "published estimates" not in html
    assert 'data-econ-illustrative="method">HYPOTHETICAL: cost of the condition' in html          # the parity audit's illustration mark
    abca3 = _condition_evidence(R.partner_testing("ABCA3")["condition_evidence"])
    assert "published estimates are far higher" in abca3                    # the ABCA3 sentence is unchanged
