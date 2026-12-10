# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""M-17 (RC9): a gene the registry withholds for lack of an adult anchor but the carrier values do price says where it is valued, instead of
"no registry anchor exists" alone; a gene in both tables carries the note."""
from econ.parameters.gene_anchors import NOT_VALUED_GENES
from econ.totals.modeled_total import CARRIER_VALUES


def test_every_gene_in_both_tables_says_it_is_valued_elsewhere():
    priced = {str(g).upper() for v in CARRIER_VALUES for g in (v.genes or ())}
    both = sorted(g for g in NOT_VALUED_GENES if g.upper() in priced)
    assert {"RET", "SCN5A", "KCNQ1", "KCNH2", "MYH7", "MYBPC3", "RB1", "TP53"} <= set(both)
    assert [g for g in both if "valued elsewhere" not in NOT_VALUED_GENES[g]["reason"]] == []


def test_no_gene_claims_to_be_valued_elsewhere_that_no_carrier_value_prices():
    priced = {str(g).upper() for v in CARRIER_VALUES for g in (v.genes or ())}
    assert [g for g, e in NOT_VALUED_GENES.items() if "valued elsewhere" in e["reason"] and g.upper() not in priced] == []


def test_the_reason_names_no_internal_decision_id():
    assert [g for g, e in NOT_VALUED_GENES.items() if "carrier_" in e["reason"]] == []


def test_the_fh_penetrance_leads_are_closed_by_the_full_text_m27():
    """RC9 M-27: the three FH genes' penetrance lead (PMID 28008010, Abul-Husn 2016) was read in full on 2026-12-03 (project-attested, from the
    author's reading notes), so the leads are closed and the figure lives in `econ.parameters.fh_discovehr`."""
    from econ.parameters.gene_anchors import PENETRANCE_SOURCING_LEADS as L
    assert not {"LDLR", "APOB", "PCSK9"} & set(L)
