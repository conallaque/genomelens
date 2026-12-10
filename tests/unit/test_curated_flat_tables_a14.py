# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A14 (2026-11-23; route 08): the curated-table audit counts a flat table's numbers, and the four Lynch costs name their source.

`audit_curated_tables` counted the numeric fields of each table's DICT-valued entries. `APOE_E4_ECONOMICS` and
`VO2MAX_ECONOMICS` are flat, one entry's fields written directly, so none of their values is a dict and their eight numbers
(cost, outcome value, prevalence and QALY gain, in each) were in no count: the same species of hole as the 84 figures a
shortlist once hid. A flat table is now one entry named for the table, and its figures count as what they are, unsourced.

The Lynch `cost` figures are the optimal-strategy costs Kastrinos 2021 prints in Table 2 (read in full from PubMed Central,
PMC9330543, on 2026-11-23); they were counted as judgment because no field map named them. Synthetic tables and the repository's
own curated tables only; no genome is read.
"""
from __future__ import annotations

import pytest

from econ.methods import uncertainty_register as ureg
from econ.parameters import curated_field_sources as cfs
from econ.parameters import params as ep
from econ.parameters.gene_anchors import GENE_ANCHORS
from econ.pathways.cancer import lynch_surveillance as ls
from econ.totals import health_economics as he

NON_PARAMETER_KEYS = {"n", "count", "year", "version", "n_variants", "n_genes", "priority", "rank", "tier", "order"}
FLAT = ("APOE_E4_ECONOMICS", "VO2MAX_ECONOMICS")


def numeric(fields: dict) -> int:
    return sum(1 for k, v in fields.items() if isinstance(v, int | float) and not isinstance(v, bool) and k not in NON_PARAMETER_KEYS)


def every_numeric_figure() -> int:
    """Written here, apart from the code under test: every numeric field of every curated table, whatever the table's shape."""
    total = 0
    for _name, table in ep._curated_tables(he):
        if not isinstance(table, dict):
            continue
        total += sum(numeric(v) for v in table.values() if isinstance(v, dict))
        total += numeric({k: v for k, v in table.items() if not isinstance(v, dict)})
    return total


def test_a_flat_table_is_one_entry_named_for_the_table():
    assert ep.curated_entries("T", {"cost": 5, "prevalence": 0.1, "src": "PMID: 1"}) == [
        ("T", {"cost": 5, "prevalence": 0.1, "src": "PMID: 1"})]
    assert ep.curated_entries("T", {"a": {"cost": 1}, "b": {"cost": 2}}) == [("a", {"cost": 1}), ("b", {"cost": 2})]
    assert ep.curated_entries("T", {"a": {"cost": 1}, "default_cost": 7}) == [("a", {"cost": 1}), ("T", {"default_cost": 7})]
    assert ep.curated_entries("T", {}) == []


def test_the_two_flat_tables_are_flat_and_hold_four_figures_each():
    for name in FLAT:
        table = getattr(he, name)
        assert not any(isinstance(v, dict) for v in table.values()), name
        assert numeric(table) == 4, name
        assert str(table.get("src") or "").startswith("NO SOURCE"), f"{name} now names a source: map the figures it prints in BY_TABLE"
        assert name in cfs.BY_TABLE and cfs.BY_TABLE[name] == {name: {}}, f"{name} is counted field by field, none credited"


def test_the_audit_counts_every_numeric_figure_of_every_curated_table():
    a = ep.audit_curated_tables()
    assert a["available"] and a["n_params"] == every_numeric_figure()
    assert a["n_params"] == a["n_resolvable"] + a["n_attributed"] + a["n_missing"]


def test_the_flat_tables_are_counted_as_unsourced_never_credited():
    rows = {t["table"]: t for t in ep.audit_curated_tables()["tables"]}
    for name in FLAT:
        assert rows[name] == {"table": name, "resolvable": 0, "attributed": 0, "missing": 4}, name


def test_the_unregistered_counter_the_burden_and_the_register_agree_with_the_audit():
    n = ep.audit_curated_tables()["n_params"]
    assert ep.count_unregistered_parameters() == n
    assert ep.assumption_burden()["n_unregistered"] == n
    assert ureg.curated_populations()["n_numeric_fields"] == n


# ── the four Lynch costs ────────────────────────────────────────────────────────────────────────────────────────────────
#: Kastrinos 2021 Table 2, "Cost" of the optimal strategy for each gene (PMC9330543). 2019 USD, as printed.
KASTRINOS_TABLE_2 = {"MLH1": 40_783.80, "MSH2": 26_231.66, "MSH6": 14_072.41, "PMS2": 11_491.14}


@pytest.mark.parametrize("gene, printed", sorted(KASTRINOS_TABLE_2.items()))
def test_each_lynch_cost_is_the_figure_table_2_prints_rounded_to_the_dollar(gene, printed):
    cost = GENE_ANCHORS[gene]["cost"]
    assert cost == round(printed)
    fs = cfs.source_of("GENE_ANCHORS", gene, "cost", cost)
    assert fs is not None and fs.status == cfs.SOURCED
    assert "PMID:33839100" in fs.id and "doi:10.1053/j.gastro.2021.04.010" in fs.id
    assert f"${printed:,.2f}" in fs.basis and "2019 USD" in fs.basis
    assert ls.OPTIMAL[gene].total_cost_per_carrier == printed          # the module the table reads says the same
    assert ep.resolve_curated_source(fs.id)["state"] == "resolvable"


def test_a_changed_lynch_cost_is_not_sourced_by_the_paper_that_printed_the_old_one():
    assert cfs.source_of("GENE_ANCHORS", "MLH1", "cost", 40_784 * 1.1) is None
    assert cfs.source_of("GENE_ANCHORS", "MLH1", "cost", 40_784) is not None


def test_the_msh2_text_and_table_disagree_and_the_basis_says_which_was_used():
    """The paper's text gives MSH2's optimal strategy a cost of $32,261.21, which Table 2 prints for ANNUAL surveillance; the biennial
    strategy the text names as optimal costs $26,231.66 in the table. The table is used, and the basis says so."""
    fs = cfs.source_of("GENE_ANCHORS", "MSH2", "cost", GENE_ANCHORS["MSH2"]["cost"])
    assert fs is not None and "$32,261.21" in fs.basis and "Table 2" in fs.basis


def test_the_remaining_judgment_in_the_two_mapped_tables_is_the_recorded_count():
    """120 numeric fields in `PGX_ECONOMICS` and `GENE_ANCHORS`: the field map names 43, so 77 rest on judgment (84 before A14; the three familial hypercholesterolemia
    anchors' penetrance and lipid share are mapped to the printed figures they are derived from)."""
    rows = {t["table"]: t for t in ep.audit_curated_tables()["tables"]}
    assert rows["PGX_ECONOMICS"]["resolvable"] + rows["GENE_ANCHORS"]["resolvable"] == 43
    assert rows["PGX_ECONOMICS"]["missing"] + rows["GENE_ANCHORS"]["missing"] == 77
