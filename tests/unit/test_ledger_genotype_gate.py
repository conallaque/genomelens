# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""No value may become bookable merely because a pathway exists in the table.

DPYD WAS the worked case: it was absent from `pgx.core.GENES`, so `analyze_pgx`
never evaluated it and no per-patient result existed. It is now genotyped, for
its three identity-verified alleles, so the gate no longer removes it. The gate
below is therefore exercised against a gene set that WITHHOLDS a gene rather
than against DPYD's wiring status -- a gate proven only by today's gene list
stops proving anything the moment that list changes.

WHERE THE DEFECT IS AND IS NOT. The person path already fails closed:
`_pgx_findings` iterates the person's own PGx summary, which cannot contain a
gene the genotyping layer never called — verified against a real run payload,
which carries no DPYD row anywhere. The priced pathway lives in the
reference-case ledger, which is person-independent by construction and
describes what pathways are worth in principle.

So `build_ledger` gains an optional gate rather than an unconditional one.
Gating the table itself would make the model's parameters depend on today's
pipeline wiring, and would zero a pathway that
`test_dpyd_attribution_is_not_zeroed_by_a_foreign_guideline` protects for an
unrelated and valid reason.
"""

import pytest

import tools.coverage_frontier_v5 as f5
from econ.attribution_model import ATTRIBUTIONS


def _genotyped():
    from pgx.core import GENES
    return set(GENES.keys()) if hasattr(GENES, "keys") else set(GENES)


def test_dpyd_is_now_genotyped_by_the_pipeline():
    """The premise, REVISITED DELIBERATELY rather than deleted.

    DPYD was wired into `pgx.core.GENES` for its three identity-verified
    alleles. The gate is unchanged and still enforced; what changed is that
    DPYD is no longer an example of a gene the pipeline never calls, so the
    gate's removal case is now constructed explicitly below.
    """
    assert "DPYD" in _genotyped()


def test_the_default_ledger_is_the_person_independent_reference_case():
    """Unchanged by default: the frontier describes pathways in principle."""
    assert len(f5.build_ledger().rows) == 12


def test_gating_removes_a_pathway_whose_gene_was_never_called():
    """Constructed, not incidental: DPYD is withheld from the gene set.

    This is what the gate is for -- a run whose callset never yielded the gene,
    which is still possible for any gene regardless of the panel's contents.
    """
    withheld = _genotyped() - {"DPYD"}
    gated = f5.build_ledger(available_genes=withheld)
    assert len(gated.rows) < len(f5.build_ledger(
        available_genes=_genotyped()).rows)
    assert not any("dpyd" in str(getattr(r, "economic_benefit_id", "")).lower()
                   for r in gated.rows)


def test_a_genotyped_dpyd_is_no_longer_removed_by_the_gate():
    """The other half: the gate must not suppress a gene that IS called."""
    gated = f5.build_ledger(available_genes=_genotyped())
    assert any("dpyd" in str(getattr(r, "economic_benefit_id", "")).lower()
               for r in gated.rows)


def test_a_genotyped_pathway_survives_the_gate():
    """Anti-vacuity: the gate must not empty the ledger."""
    gated = f5.build_ledger(available_genes=_genotyped())
    assert gated.rows


def test_a_compound_label_requires_every_gene_it_names():
    """A phenotype resting on two genes is not established by calling one."""
    a = ATTRIBUTIONS["tpmt_nudt15_thiopurine"]
    assert "/" in a.gene
    only_one = {g for g in _genotyped() if g != "NUDT15"}
    gated = f5.build_ledger(available_genes=only_one)
    assert not any("thiopurine" in str(getattr(r, "economic_benefit_id", "")).lower()
                   for r in gated.rows)


def test_an_empty_gene_set_books_no_pharmacogenomic_pathway():
    """Fail closed for the gated class.

    The ledger also carries rows the PGx gene set does not govern -- iron
    management, cascade identification, reproductive screening. Those are not
    pharmacogenomic attributions and are not gated here, so the invariant is
    that no PGx pathway survives, not that the ledger empties.
    """
    ids = {str(getattr(r, "economic_benefit_id", "")).lower()
           for r in f5.build_ledger(available_genes=set()).rows}
    assert not any(i.startswith("benefit:pgx:") for i in ids), \
        f"a pharmacogenomic pathway booked with no genotyped gene: {ids}"
