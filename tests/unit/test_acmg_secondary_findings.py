# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Upgrading the secondary-findings list has three traps."""

from econ.acmg_secondary_findings import (ADDED_IN_V33, CITATION,
                                          CONSIDERED_AND_REJECTED,
                                          CONSTRAINTS, GENE_COUNT_V32,
                                          GENE_COUNT_V33, PMID,
                                          REMOVED_IN_V33,
                                          SUPERSEDED_PMID, VERSION, audit,
                                          constraints_lost_by_table_reparse,
                                          is_superseded)


def test_the_pinned_version_is_superseded():
    assert VERSION == "3.3"
    assert is_superseded("3.2") and is_superseded("3.0")
    assert not is_superseded("3.3")
    assert audit()["update_cadence"] == "annual"


def test_the_citation_changed_with_the_version():
    """The first author differs between versions. Carrying the old
    author string onto the new version is a mis-citation."""
    assert CITATION.startswith("Lee K")
    assert "Miller DT" not in CITATION.split(";")[0]
    assert PMID != SUPERSEDED_PMID


def test_three_genes_added_and_none_removed():
    assert GENE_COUNT_V33 - GENE_COUNT_V32 == len(ADDED_IN_V33) == 3
    assert set(ADDED_IN_V33) == {"PLN", "ABCD1", "CYP27A1"}
    assert REMOVED_IN_V33 == ()


def test_rejected_candidates_are_not_removals():
    """Genes considered and declined were never on the list, so their
    absence is not a removal and must not be reported as one."""
    assert set(CONSIDERED_AND_REJECTED) & set(ADDED_IN_V33) == set()
    assert "RUNX1" in CONSIDERED_AND_REJECTED
    assert "RUNX1" not in REMOVED_IN_V33


def test_a_reparse_would_silently_widen_ryr1():
    """THE TRAP THAT MATTERS MOST. The footnote scoping RYR1 to
    malignant hyperthermia was removed from the table and moved to an
    external resource. The policy still holds, so re-parsing the table
    turns a scoped finding into an unscoped one -- a widening produced
    by an edit that looks like a tidy-up."""
    lost = constraints_lost_by_table_reparse()
    assert [c.gene for c in lost] == ["RYR1"]
    assert lost[0].still_in_force and not lost[0].in_published_table
    assert "malignant hyperthermia" in lost[0].rule


def test_the_new_x_linked_gene_inverts_its_neighbours_rule():
    """The two X-linked genes already listed DO report heterozygous
    females. The new one does not. Generalizing from the neighbors
    gets it wrong."""
    by_gene = {c.gene: c for c in CONSTRAINTS}
    assert "must NOT be reported" in by_gene["ABCD1"].rule
    for g in ("GLA", "OTC"):
        assert "ARE reported" in by_gene[g].rule


def test_the_ttn_change_is_flagged_not_asserted_equivalent():
    by_gene = {c.gene: c for c in CONSTRAINTS}
    assert "NOT asserted as equivalent" in by_gene["TTN"].why_it_matters


def test_the_machine_readable_mirror_is_public_domain():
    """The article grants no reuse of the list; the mirror is CC0. Gene
    symbols match, disease strings do not."""
    from econ.acmg_secondary_findings import (MACHINE_READABLE_CAVEAT,
                                              MACHINE_READABLE_LICENCE)
    assert "CC0" in MACHINE_READABLE_LICENCE
    assert "Disease strings and identifiers do NOT" in MACHINE_READABLE_CAVEAT


def test_the_list_reconciles_two_independent_ways():
    """84 unique symbols, and removing the three additions leaves
    exactly the previous total. Either check alone could be a
    coincidence; both agreeing is why the list can be trusted."""
    from econ.acmg_secondary_findings import genes, genes_v32
    assert len(genes()) == GENE_COUNT_V33 == 84
    assert len(set(genes())) == len(genes())        # no duplicates
    assert len(genes_v32()) == GENE_COUNT_V32 == 81
    assert audit()["list_reconciles"]


def test_the_section_tallies_are_rows_not_unique_genes():
    """The source's per-section counts are smaller than the symbols
    listed under them, because a section counts gene-disease rows and a
    gene against two diseases is listed once. Flagged so the mismatch is
    not read as a transcription error."""
    from econ.acmg_secondary_findings import GENES_BY_SECTION, genes
    listed = sum(len(v) for v in GENES_BY_SECTION.values())
    assert listed == len(genes())     # sections do not overlap here
    assert listed == 84


def test_the_previous_list_is_derived_not_transcribed():
    """Nothing was removed this revision, so the earlier list is this
    one minus the additions. Deriving it keeps the two from drifting."""
    from econ.acmg_secondary_findings import genes, genes_v32
    assert set(genes()) - set(genes_v32()) == set(ADDED_IN_V33)
    assert set(genes_v32()) - set(genes()) == set()


def test_the_constrained_genes_are_actually_on_the_list():
    """A reporting constraint for a gene that is not listed would be
    dead configuration."""
    from econ.acmg_secondary_findings import genes
    for c in CONSTRAINTS:
        assert c.gene in genes(), f"{c.gene} is constrained but unlisted"


def test_the_list_matches_the_public_domain_mirror():
    """VERIFIED SYMBOL-FOR-SYMBOL, not just by count.

    A transcription can reconcile on count and still have wrong members.
    Two genes long associated with this list are absent from the current
    version, which looked at first like a transcription error and was
    not -- the mirror confirms they are genuinely off the list.
    """
    from econ.acmg_secondary_findings import (LIST_VERIFIED_AGAINST_MIRROR,
                                              is_on_current_list)
    assert LIST_VERIFIED_AGAINST_MIRROR
    assert audit()["list_verified_against_mirror"]
    assert not is_on_current_list("CDH1")
    assert not is_on_current_list("EPCAM")
    assert is_on_current_list("PLN") and is_on_current_list("pln")


def test_the_variant_path_is_reconciled_against_the_current_list():
    """The screen's gene map IS the current list (2026-11-23, lane B, B7b). The gap this test used to pin (38 genes of the list not carried,
    and CDH1 and EPCAM carried though the list no longer has them) is closed in both directions."""
    from econ.acmg_secondary_findings import reconcile_with
    from risk.clinical_variants import _ACMG_SF_INHERITANCE

    r = reconcile_with(_ACMG_SF_INHERITANCE)
    assert r["aligned"], r
    assert r["downstream"] == 84 and r["current_list"] == 84
    assert r["on_list_not_reported"] == [] and r["reported_not_on_list"] == []


def test_reconciliation_reports_both_directions_separately():
    """They are different defects and must not be summed into one
    'mismatch' count."""
    from econ.acmg_secondary_findings import genes, reconcile_with
    r = reconcile_with(genes())
    assert r["aligned"]
    assert r["on_list_not_reported"] == [] == r["reported_not_on_list"]
