# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""One clinical outcome receives one economic credit."""

from econ.double_counting import (LEDGER, EconomicCredit, Intervention,
                                  Outcome, audit, cluster_value, clusters,
                                  collisions, credited, deduplicated_total,
                                  naive_total, suppressed,
                                  unresolved_clusters)


def test_five_findings_claim_one_prevented_atherosclerotic_event():
    """THE HEADLINE OVERLAP. A coronary polygenic score, three familial
    hypercholesterolemia genes and an ischemic-stroke score are five
    findings and one intervention preventing one outcome in a person
    with one cardiovascular system."""
    c = collisions()
    key = (Intervention.LIPID_LOWERING.value,
           Outcome.ATHEROSCLEROTIC_EVENT.value)
    assert len(c[key]) == 5
    assert audit()["largest_cluster"] == 5


def test_deduplication_removes_most_of_the_headline_value():
    """Booking every finding independently sums to $1.19M of prevented
    disease. Nine claims resolve to three pairs."""
    a = audit()
    assert naive_total() == 1_190_000.0
    assert a["double_counted_avoided"] == 930_000.0
    assert deduplicated_total() < naive_total() / 4
    assert a["distinct_intervention_outcome_pairs"] == 3
    assert a["credits_claimed"] == 9


def test_a_suppressed_finding_is_still_reported():
    """Losing the value collision does not make a finding worthless. It
    is still reported; it is simply not a second prevented event."""
    ids = {c.finding_id for c in suppressed()}
    assert "prs:coronary_artery_disease" in ids
    assert len(ids) == 6
    # And it is still in the ledger, not deleted from the report.
    assert {c.finding_id for c in LEDGER} > ids


def test_monogenic_outranks_polygenic_in_a_collision():
    """A pathogenic variant changes management on its own; a score
    usually modifies intensity."""
    lipid = [c for c in credited()
             if c.outcome is Outcome.ATHEROSCLEROTIC_EVENT]
    assert len(lipid) == 1
    assert lipid[0].finding_id.startswith("monogenic:")


def test_an_unresolved_cluster_is_not_a_zero():
    """PALB2 correctly outranks the breast polygenic score and carries
    no registered value. Crediting the winner's zero loses the cluster;
    falling back to the runner-up would attribute polygenic economics to
    a monogenic pathway. Unresolved is the honest third answer."""
    assert unresolved_clusters() == [
        (Intervention.ENHANCED_SCREENING.value, Outcome.BREAST_CANCER.value)]
    breast = clusters()[(Intervention.ENHANCED_SCREENING.value,
                         Outcome.BREAST_CANCER.value)]
    assert cluster_value(breast) is None
    # It is excluded from the total, not added as 0.0.
    assert audit()["clusters_unresolved"] == 1


def test_adding_a_finding_to_a_claimed_pair_adds_no_value():
    """MUTATION TEST for the failure this module exists to prevent: a
    new finding must not mechanically increase the total."""
    before = deduplicated_total()
    extra = EconomicCredit("prs:another_cad_score", "hypothetical",
                           Intervention.LIPID_LOWERING,
                           Outcome.ATHEROSCLEROTIC_EVENT,
                           500_000.0, 3.0, 1)
    after = deduplicated_total(LEDGER + (extra,))
    assert after == before, (
        "a half-million-dollar finding was added to an already-claimed "
        "pair and the total moved; deduplication is not holding")


def test_a_genuinely_new_pair_does_add_value():
    """The guard must not be so blunt that nothing can ever count."""
    before = deduplicated_total()
    fresh = EconomicCredit("monogenic:LYNCH", "hypothetical",
                           Intervention.ENHANCED_SCREENING,
                           Outcome.COLORECTAL_CANCER, 90_000.0, 1.0, 3)
    assert deduplicated_total(LEDGER + (fresh,)) == before + 90_000.0
