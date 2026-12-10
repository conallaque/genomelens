# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Disposition and qualification answer different questions."""

from econ.attribution_status import (AttributionStatus, is_refuted,
                                     pathways_a_refusal_must_not_suppress,
                                     verdict_for)
from econ.pathway_decisions import ComparatorStatus, decide, reconcile
from tests.unit.test_finding_disposition_accounting import _RESULTS

_D = reconcile(_RESULTS)


def test_both_layers_total_thirty_six_and_are_not_collapsed():
    """THE REGRESSION TEST FOR THE 13-VERSUS-9 CONFUSION. Two totals
    that differ are not a contradiction when they count different
    things; reporting one as the other is what made them look
    inconsistent."""
    assert _D["total"] == 40  # 38 before lane B, B17: the CYP2D6 decision was split in two, and the tricyclic decision adds two rows; 36 before the DPYD production row
    assert sum(_D["disposition_layer"].values()) == 40  # 38 before lane B, B17: the CYP2D6 decision was split in two, and the tricyclic decision adds two rows; 36 before the DPYD production row
    assert sum(_D["qualification_layer"].values()) == 40  # 38 before lane B, B17: the CYP2D6 decision was split in two, and the tricyclic decision adds two rows; 36 before the DPYD production row
    # They are genuinely different partitions, not copies.
    assert _D["disposition_layer"] != _D["qualification_layer"]
    assert _D["reporting_is_consistent"]


def test_every_row_has_a_decided_comparator_and_attribution():
    """A decision includes UNESTABLISHED WITH A REASON. What is
    forbidden is a row nobody asked about."""
    assert _D["all_comparators_decided"]
    assert sum(_D["comparator_decisions"].values()) == 40  # 38 before lane B, B17: the CYP2D6 decision was split in two, and the tricyclic decision adds two rows; 36 before the DPYD production row
    assert sum(_D["attribution_decisions"].values()) == 40  # 38 before lane B, B17: the CYP2D6 decision was split in two, and the tricyclic decision adds two rows; 36 before the DPYD production row
    for r in _D["rows"]:
        assert r.comparator_reason, r.economic_pathway_id
        assert r.attribution_reason, r.economic_pathway_id


def test_every_row_carries_a_canonical_pathway_identity():
    assert _D["rows_with_pathway_id"] == 40  # 38 before lane B, B17: the CYP2D6 decision was split in two, and the tricyclic decision adds two rows; 36 before the DPYD production row
    for r in _D["rows"]:
        assert r.economic_pathway_id != "(none)"
        assert r.economic_pathway_id.startswith("benefit:")


def test_a_prevent_refusal_is_pathway_specific_not_gene_wide():
    """THE OVER-BROAD REFUSAL THIS GUARDS AGAINST. A first attempt keyed
    the refusal on gene and silently suppressed the lipid-disorder
    MANAGEMENT pathway using a finding about the RISK-EQUATION
    attribution pathway. They are different economic questions that
    happen to share genes."""
    assert is_refuted("benefit:prevent:ascvd_primary_prevention")
    for gene in ("LDLR", "APOB", "PCSK9"):
        for other in pathways_a_refusal_must_not_suppress(gene):
            assert not is_refuted(other), (
                f"{other} was suppressed by a refusal belonging to a "
                "different pathway")


def test_the_same_gene_keeps_another_valid_pathway():
    """Rows for those genes still exist and are not refused."""
    fh = [r for r in _D["rows"]
          if r.economic_pathway_id.startswith("benefit:monogenic:")
          and any(g in r.economic_pathway_id
                  for g in ("ldlr", "apob", "pcsk9"))]
    assert len(fh) == 6
    assert all(r.attribution != "REFUTED" for r in fh)
    assert all(r.comparator is not ComparatorStatus.REFUSED_BY_PATHWAY_LOGIC
               for r in fh)


def test_refuted_does_not_erase_the_evidence_that_remains():
    """Zero incremental attribution is not zero clinical relevance."""
    v = verdict_for("benefit:prevent:ascvd_primary_prevention")
    assert v.status is AttributionStatus.REFUTED
    assert v.status.is_terminal and not v.status.permits_a_value
    assert len(v.preserves) >= 3
    assert any("cascade screening" in p for p in v.preserves)


def test_a_registered_comparator_does_not_qualify_a_gross_quantity():
    """An arm that exists does not license a number computed against
    nothing. Sixteen rows sit in exactly that state, and calling them
    established would repeat the defect this layer exists to catch.

    WAS EIGHTEEN. CYP2D6 and CYP3A5 left this state when the CEA audit
    withheld their value: a refused quantity derives REFUSED on every
    dimension including comparator, so it is no longer a number computed
    against the wrong arm -- it is a number that is not published at all.
    The two rows are still counted in the 36; only their comparator
    disposition moved.
    """
    # WAS SIXTEEN (round 8, 2026-09-26): the ten monogenic rows are now
    # refused by the pool rule in this no-age, no-sex configuration, so they
    # are not a number computed against the wrong arm but no number at all.
    # WAS SIX (2026-10-14): TPMT's two rows left this state when its event
    # cost was found not established -- with no offset there is no quantity
    # to compute against any arm, so both carry a typed data gap instead.
    # WAS FOUR (2026-10-14 to 10-15): TPMT's two rows are back, because its
    # event cost is now a labeled default (the project's rule: everything has
    # a cost), so there is a quantity again -- computed against a different
    # arm, like the other four.
    n = _D["comparator_decisions"].get(
        "QUANTITY_INCREMENTAL_AGAINST_A_DIFFERENT_ARM", 0)
    assert n == 6
    assert not any(
        r.comparator is ComparatorStatus.QUANTITY_INCREMENTAL_AGAINST_A_DIFFERENT_ARM
        and r.attribution == "ESTABLISHED" for r in _D["rows"]), (
        "attribution was established on a quantity with nothing to "
        "attribute")


def test_nothing_is_booked_unless_both_layers_permit_it():
    for r in _D["rows"]:
        assert r.layers_agree_on_bookability, r.economic_pathway_id


def test_no_gross_quantity_is_published_as_net_monetary_benefit():
    """THE HIGHEST-SEVERITY LABELING DEFECT, pinned.

    A curated row once published its expected cost offset under the
    label NMB. That figure has no QALY term at all, never subtracts the
    test cost, and weights its benefit by exposure while leaving the
    cost unweighted. NMB = WTP x dQALY - dCost; a number is not one
    because it is denominated in currency.
    """
    from tests.unit.test_finding_disposition_accounting import _RESULTS
    # The invariant is about rows that PUBLISH A NUMBER. A refusal may
    # carry the label with value None -- no quantity is asserted, so no
    # claim is made about what it is.
    publishing = [r for r in _RESULTS
                  if str(getattr(r, "quantity", "")) == "NMB"
                  and getattr(r, "value", None) is not None]
    assert publishing, "no row publishes an NMB at all"
    for r in publishing:
        assert str(getattr(r, "benefit_id", "")).startswith(
            "benefit:pooled:"), (
            f"{r.benefit_id} publishes a value under the NMB label "
            "without computing WTP x dQALY - dCost")
    # And the curated rows no longer borrow the label.
    assert not any(
        str(getattr(r, "quantity", "")) == "NMB"
        and str(getattr(r, "benefit_id", "")).startswith("benefit:pgx:")
        for r in _RESULTS)


def test_the_two_sign_conventions_never_share_a_label():
    """One path returns benefit minus spend, where POSITIVE is a saving.
    The other returns test cost minus averted, where POSITIVE is
    costlier. Published under one label they were indistinguishable in a
    currency bucket and partially canceled when summed."""
    from tests.unit.test_finding_disposition_accounting import _RESULTS
    labels = {str(getattr(r, "quantity", "")) for r in _RESULTS}
    assert "NPV_BENEFIT_MINUS_SPEND" in labels
    npv = [r for r in _RESULTS
           if str(getattr(r, "quantity", "")) == "NPV_BENEFIT_MINUS_SPEND"]
    assert all("positive = saving" in (getattr(r, "notes", None) or ())
               for r in npv)
    # And it is not sharing the incremental-cost label.
    # (the NPV's label follows its record's horizon since review Q10, so any "N-year NPV" note counts)
    assert not any(str(getattr(r, "quantity", "")) == "ΔCost"
                   and any(str(x).endswith("-year NPV") or str(x) == "NPV"
                           for x in (getattr(r, "notes", None) or ()))
                   for r in _RESULTS)
    assert any(str(x).endswith("-year NPV") for r in npv for x in (getattr(r, "notes", None) or ())), \
        "vacuous: no NPV result carries its horizon label"


def test_one_pathway_contributes_once_to_a_total():
    """Measured on a relaxed build, one pathway added a benefit figure
    AND a net figure that already contained it -- the same benefit twice
    with the cost netted once."""
    from econ.qualified_surface import collect
    from tests.unit.test_finding_disposition_accounting import _surface
    q = _surface()
    ids = [str(getattr(r, "benefit_id", "")) for r in q.headline_eligible
           if r.unit == "USD" and r.value is not None]
    assert len(ids) == len(set(i for i in ids if i)) or not ids, (
        "a pathway appears more than once among headline-eligible rows")
