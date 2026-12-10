# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""One field map, two readers (HEOR-RWE review 2026-11-18, L2-02).

The provenance audit credited each curated entry's one citation to every number in it, so the report printed that 3.9% of
the model rests on judgment; the row builders credited none of them. `econ.parameters.curated_field_sources` records which
numbers of `PGX_ECONOMICS` and `GENE_ANCHORS` their own source prints, and both readers count from it."""
from __future__ import annotations

from collections import defaultdict

import pytest

from econ.parameters import curated_field_sources as cfs
from econ.parameters import params
from econ.parameters.gene_anchors import GENE_ANCHORS
from econ.totals import modeled_total as mt
from econ.totals.health_economics import PGX_ECONOMICS

TABLES = {"PGX_ECONOMICS": PGX_ECONOMICS, "GENE_ANCHORS": GENE_ANCHORS}


def _numeric(entry: dict) -> dict:
    return {k: v for k, v in entry.items() if isinstance(v, int | float) and not isinstance(v, bool)}


def test_every_mapped_field_is_in_its_table_at_the_value_its_source_gives():
    for name, fields_by_entry in cfs.BY_TABLE.items():
        for entry, fields in fields_by_entry.items():
            for field, fs in fields.items():
                assert fs.status in (cfs.SOURCED, cfs.DERIVED), (name, entry, field)
                assert cfs.source_of(name, entry, field, TABLES[name][entry][field]) is fs, (name, entry, field)
                assert fs.basis.strip(), (name, entry, field)


def test_every_mapped_source_is_one_a_reader_can_follow():
    for fields_by_entry in cfs.BY_TABLE.values():
        for fields in fields_by_entry.values():
            for fs in fields.values():
                assert params.resolve_curated_source(fs.id)["state"] == "resolvable", fs.id


def test_a_changed_number_is_not_sourced_by_the_paper_that_printed_the_old_one():
    fs = cfs.PGX_FIELD_SOURCES["CYP2C9"]["p_adr"]
    assert cfs.source_of("PGX_ECONOMICS", "CYP2C9", "p_adr", fs.value) is fs
    assert cfs.source_of("PGX_ECONOMICS", "CYP2C9", "p_adr", fs.value * 1.1) is None
    assert cfs.source_of("PGX_ECONOMICS", "CYP2C9", "p_rx", PGX_ECONOMICS["CYP2C9"]["p_rx"]) is None   # never mapped


def test_the_audit_counts_the_two_tables_field_by_field():
    rows = {t["table"]: t for t in params.audit_curated_tables()["tables"]}
    for name, table in TABLES.items():
        n_fields = sum(len(_numeric(e)) for e in table.values() if isinstance(e, dict))
        n_mapped = sum(1 for e, fields in cfs.BY_TABLE[name].items() for f in fields
                       if cfs.source_of(name, e, f, table[e][f]) is not None)
        assert rows[name]["resolvable"] == n_mapped and rows[name]["attributed"] == 0, name
        assert rows[name]["missing"] == n_fields - n_mapped, name


def test_judgment_alone_is_the_declared_assumptions_plus_the_unsourced_curated_figures():
    b = params.assumption_burden()
    assert b["model_pct_unsourced"] == pytest.approx(
        100.0 * (b["n_assumption"] + b["n_curated_missing"]) / b["n_total_known"], abs=0.05)
    assert b["model_pct_unsourced"] > 20.0          # it printed 3.9% while crediting one citation to every number


@pytest.mark.parametrize("gene", sorted(PGX_ECONOMICS))
def test_the_pgx_rows_cite_exactly_the_fields_the_audit_counts_as_sourced(gene):
    econ = PGX_ECONOMICS[gene]
    by_name = {i.name: i for i in mt.pgx_inputs(gene, econ, null=False, cost_per_exposure=100.0)}
    read = {"p_rx": "P(prescribed)", "p_adr": "P(adverse event | prescribed)", "adr_cost": "cost of an adverse event",
            "qaly_gain": "QALYs lost per adverse event"}
    for key, name in read.items():
        sourced = cfs.source_of("PGX_ECONOMICS", gene, key, econ[key]) is not None
        assert (by_name[name].tier != mt.TIER_ASSUMPTION) == sourced, (gene, key)
    assert by_name["P(prescribed)"].tier == mt.TIER_ASSUMPTION      # no source gives an exposure probability


def test_the_anchor_rows_cite_the_mapped_fields():
    for gene, fields in cfs.ANCHOR_FIELD_SOURCES.items():
        for field, fs in fields.items():
            i = mt._anchor_field("x", gene, field, GENE_ANCHORS[gene][field])
            assert i.tier != mt.TIER_ASSUMPTION, (gene, field)
            if (gene, field) not in mt.VERIFIED_ANCHOR_FIELDS:
                assert fs.id in i.citation, (gene, field)
    assert mt._anchor_field("x", "BRCA1", "penetrance", GENE_ANCHORS["BRCA1"]["penetrance"]).tier == mt.TIER_ASSUMPTION


#: Fields where two entries cite one source and hold different values for the same quantity, outside the map: one source
#: cannot print two values of one quantity unless it is a per-gene table, and then the field belongs in the map. 2026-11-19:
#: the gene anchors' penetrance and outcome-value ladders, the LDLR/APOB effect and the Lynch costs (Kastrinos prints strategy
#: totals, not the cost of acting). The count may only fall.
SHARED_SOURCE_FLOOR = 19


def test_a_shared_citation_does_not_source_two_values_of_one_quantity():
    found = []
    for name, table in TABLES.items():
        groups = defaultdict(list)
        for entry, e in table.items():
            if isinstance(e, dict) and e.get("src"):
                groups[str(e["src"])].append(entry)
        for entries in groups.values():
            keys = {k for entry in entries for k in _numeric(table[entry])}
            for k in keys:
                vals = {table[entry][k] for entry in entries if k in table[entry]}
                if len(vals) < 2:
                    continue
                found += [(name, entry, k) for entry in entries if k in table[entry]
                          and cfs.source_of(name, entry, k, table[entry][k]) is None]
    assert len(found) <= SHARED_SOURCE_FLOOR, f"a new value under a shared citation is not sourced by it: {sorted(found)}"
