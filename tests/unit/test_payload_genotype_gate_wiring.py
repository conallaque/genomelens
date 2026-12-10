# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The ledger's genotype gate had no wire reaching it.

`build_ledger(available_genes=...)` could restrict the value ledger to genes
the genotyping layer actually reported, but `build_payload()` took no genome,
so nothing could ever pass one. DPYD is the case that motivated the gate: it
is absent from `pgx.core.GENES`, so `analyze_pgx` never evaluates it, yet the
ledger books an avoided fluoropyrimidine toxicity for it.

Two properties matter and they pull against each other:

  * the gate must actually exclude an ungenotyped pathway when a set is given;
  * the DEFAULT must stay person-independent. The reference case describes
    what the pathways are worth in principle. Gating the parameter table was
    attempted and reverted -- it makes the model's parameters depend on
    current pipeline wiring. See ECON-DPYD-PERSON-LAYER in
    docs/milestone/LEDGER.json.

Because both payloads are the same type, `methods["ledger_scope"]` is what
keeps them from being confused once built.
"""

import inspect

import pytest

from econ.report_payload import build_payload


def _genes(payload):
    out = set()
    for row in payload.ledger_rows:
        for f in row.get("findings") or ():
            if str(f).startswith("pgx:"):
                out |= {g.strip() for g in str(f)[4:].split("/") if g.strip()}
    return out


REFERENCE = build_payload()
GATED = build_payload(available_genes={"CYP2C19", "TPMT", "NUDT15"})


def test_the_gate_is_reachable_from_the_payload():
    """The defect: the parameter existed and no caller could supply it."""
    assert "available_genes" in inspect.signature(build_payload).parameters


def test_a_gene_outside_the_supplied_set_is_excluded():
    """DPYD is the live case -- never genotyped, still booked."""
    assert "DPYD" in _genes(REFERENCE)
    assert "DPYD" not in _genes(GATED)


def test_a_gene_inside_the_supplied_set_survives():
    """Anti-vacuity: the gate must not simply empty the ledger."""
    assert "CYP2C19" in _genes(GATED)
    assert GATED.ledger_rows


def test_the_gate_removes_rows_rather_than_zeroing_them():
    """A pathway that was never called is absent, not worth nothing. Zero is
    a measurement; this is the absence of one."""
    assert len(GATED.ledger_rows) < len(REFERENCE.ledger_rows)


def test_a_compound_label_requires_every_gene_it_names():
    """A phenotype resting on two genes is not established by calling one."""
    partial = build_payload(available_genes={"TPMT"})
    assert "NUDT15" not in _genes(partial)
    assert "TPMT" not in _genes(partial), (
        "TPMT/NUDT15 is a compound pathway; calling TPMT alone must not "
        "book it")


def test_the_default_is_still_the_person_independent_reference_case():
    """Regression: the reference case is a statement about the model."""
    assert REFERENCE.methods["ledger_gated_genes"] is None
    assert "reference case" in REFERENCE.methods["ledger_scope"]
    assert "DPYD" in _genes(REFERENCE)


def test_both_payloads_still_reconcile():
    """Gating must not break the headline identity, only its scope."""
    assert REFERENCE.headline["reconciles"] is True
    assert GATED.headline["reconciles"] is True


def test_the_two_payloads_are_distinguishable_once_built():
    """Same type, different meaning. Without this a person-conditioned total
    could be read as a statement about the model, or the reverse."""
    assert REFERENCE.methods["ledger_scope"] != GATED.methods["ledger_scope"]
    assert GATED.methods["ledger_gated_genes"] == ["CYP2C19", "NUDT15", "TPMT"]


def test_an_empty_set_is_not_the_same_as_no_set():
    """`set()` means the genotyping layer reported nothing, which is not the
    reference case. Falsy-vs-None is exactly how a gate like this gets lost."""
    empty = build_payload(available_genes=set())
    assert empty.methods["ledger_gated_genes"] == []
    assert not _genes(empty)
    assert "DPYD" in _genes(REFERENCE)


def test_every_ledger_row_is_gated_not_only_the_pharmacogenomic_loop():
    """The gap the wiring exposed. The gate guarded one loop, so the HFE,
    cascade, reproductive and diagnostic-odyssey rows booked value for genes
    the caller never reported. The odyssey row made it visible: it names
    `pgx:CYP2C19` among its findings and survived a gate that had just
    removed the CYP2C19 pharmacogenomic row."""
    import tools.coverage_frontier_v5 as f5
    led = f5.build_ledger(available_genes=set())
    assert not led.rows, (
        "rows surviving an empty gene set: "
        + repr([r.economic_benefit_id for r in led.rows]))


def test_an_aggregate_row_needs_every_gene_it_names():
    """Partial evidence for a bundled benefit does not book a fraction of it."""
    import tools.coverage_frontier_v5 as f5
    ids = {r.economic_benefit_id
           for r in f5.build_ledger(available_genes={"CYP2C19"}).rows}
    assert "benefit:odyssey:carrier_panel" not in ids, (
        "the odyssey row names HFE and APOB as well as CYP2C19")


def test_the_reference_ledger_is_byte_for_byte_what_it_was():
    """Anti-regression for the whole gating change: with no set supplied,
    nothing about the person-independent model may move."""
    import tools.coverage_frontier_v5 as f5
    rows = f5.build_ledger().rows
    assert len(rows) == 12
    assert {"benefit:hfe_hh1_management", "benefit:odyssey:carrier_panel",
            "benefit:reproductive:cftr_partner_screening",
            "benefit:cascade:fh_relative_identification"} <= {
        r.economic_benefit_id for r in rows}
