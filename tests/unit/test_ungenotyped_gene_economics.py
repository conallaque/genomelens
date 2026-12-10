# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A pathway cannot be worth anything for a gene nobody genotyped.

DPYD WAS the live case. `pgx.core.GENES` did not contain it, so `analyze_pgx`
never evaluated it and no per-patient result existed — yet the economics priced
an avoided fluoropyrimidine toxicity at $11,600, and the payload hardcoded the
pathway to render as identity-verified, overriding its own
`substitution_valid=False`.

That is not a conservative estimate of an uncertain benefit. It is a benefit
asserted for a measurement that was never taken.

DPYD is now genotyped for its three identity-verified alleles, so the
measurement IS taken and the predicate reports True for it. Two things did NOT
change: `substitution_valid` remains False, because a three-allele analysis
does not replace the four-allele clinical test while HapB3 is unreadable; and
the predicate itself is unchanged and still structural. The predicate's False
case is therefore exercised against a CONSTRUCTED gene below, so that proof no
longer depends on which genes the panel happens to carry today.
"""

import pytest

from econ.attribution_model import ATTRIBUTIONS


def test_dpyd_is_now_genotyped_by_the_pipeline():
    """Revisited deliberately, per the instruction this test used to carry."""
    from pgx.core import GENES
    names = set(GENES.keys()) if hasattr(GENES, "keys") else set(GENES)
    assert "DPYD" in names


def test_the_predicate_identifies_the_ungenotyped_pathway():
    """The predicate is correct; the enforcement point is not this table.

    An earlier attempt gated `attributable_at` on this property, which broke
    headline reconciliation and zeroed a pathway that
    `test_dpyd_attribution_is_not_zeroed_by_a_foreign_guideline` protects for
    an unrelated and valid reason. `ATTRIBUTIONS` is a person-independent
    parameter table; gating it would make the MODEL's parameters depend on
    today's pipeline wiring. The gate belongs where per-person findings are
    emitted.
    """
    import dataclasses
    # A gene no panel carries. Constructed rather than borrowed from the table,
    # because every pathway in the table is now genotyped and a predicate with
    # no reachable False case is not a tested predicate.
    never_called = dataclasses.replace(
        ATTRIBUTIONS["dpyd_fluoropyrimidine"], gene="NOT_A_GENOTYPED_GENE")
    assert never_called.genotyping_available is False
    assert ATTRIBUTIONS["dpyd_fluoropyrimidine"].genotyping_available is True
    assert ATTRIBUTIONS["cyp2c19_clopidogrel"].genotyping_available is True


def test_a_partial_panel_does_not_claim_to_replace_the_clinical_test():
    """Wiring three of four alleles does not make the analysis a substitute.

    HapB3 (rs56038477) has no establishable plus-strand identity here, so the
    avoided-assay leg stays refused even though the gene is now genotyped.
    """
    a = ATTRIBUTIONS["dpyd_fluoropyrimidine"]
    assert a.genotyping_available is True
    assert a.substitution_valid is False


def test_the_parameter_table_still_reconciles():
    """The table must keep describing what the pathway is worth in principle."""
    assert ATTRIBUTIONS["dpyd_fluoropyrimidine"].attributable_range is not None


def test_a_compound_gene_label_resolves_to_every_gene_it_names():
    """"TPMT/NUDT15" matches neither name under a plain membership test, which
    would have suppressed a pathway whose genes are both genotyped."""
    a = ATTRIBUTIONS["tpmt_nudt15_thiopurine"]
    assert "/" in a.gene
    assert a.genotyping_available is True


def test_the_gate_is_structural_not_a_name_list():
    """A stale exemption list is how the previous defect survived. The check
    must read the genotyping layer so adding or removing a gene changes the
    economics automatically."""
    import ast
    import inspect
    from econ import attribution_model
    src = inspect.getsource(attribution_model.PgxAttribution.genotyping_available.fget)
    assert "from pgx.core import GENES" in src

    # Check the CODE, not the prose. The docstring names DPYD as the worked
    # example, which is exactly what a reader needs; a text scan would fail on
    # the explanation of the defect it is guarding against.
    tree = ast.parse(inspect.cleandoc(src.strip()))
    fn = tree.body[0]
    doc = ast.get_docstring(fn, clean=False)
    gene_literals = [
        n.value for n in ast.walk(fn)
        if isinstance(n, ast.Constant) and isinstance(n.value, str)
        and n.value != doc and n.value.isupper() and len(n.value) > 2]
    assert not gene_literals, (
        f"the gate must not name specific genes in code: {gene_literals}")


def test_no_pathway_may_declare_itself_identity_verified():
    """The payload read `substitution_valid or pathway == 'dpyd_...'`, which
    exempted the one gene with no genotype layer from the identity check."""
    import ast
    import pathlib
    src = (pathlib.Path(__file__).resolve().parents[2]
           / "econ" / "audit" / "report_payload.py").read_text()
    tree = ast.parse(src)
    literals = {n.value for n in ast.walk(tree)
                if isinstance(n, ast.Constant) and isinstance(n.value, str)}
    # the pathway key may appear as a prose lookup key; what must not exist is
    # a comparison of it inside the identity expression
    assert '"identity": "verified" if a.substitution_valid else "tag proxy"' in src \
        or "'identity': 'verified' if a.substitution_valid else 'tag proxy'" in src, \
        "identity must rest on substitution_valid alone"
