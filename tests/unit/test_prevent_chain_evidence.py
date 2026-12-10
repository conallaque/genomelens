# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The ASCVD refusal must name which link breaks, and why."""

from econ.prevent_chain_evidence import (CHAIN, PREVENT_INPUTS,
                                         PREVENT_OPTIONAL_INPUTS,
                                         THRESHOLD_DIRECTION, Link,
                                         LinkStatus, audit,
                                         refusal_is_justified, status_for)


def test_prevent_accepts_no_genetic_input():
    """LINK 1 FAILS ARITHMETICALLY. The predictor list is closed and
    contains no genetic term, so a finding cannot reclassify risk in a
    model with nowhere to put it."""
    every = " ".join(PREVENT_INPUTS + PREVENT_OPTIONAL_INPUTS).lower()
    for term in ("polygenic", "genetic", "variant", "genotype",
                 "family history", "genomic"):
        assert term not in every
    assert audit()["prevent_accepts_genetic_input"] is False


def test_the_fh_chain_is_void_not_merely_unevidenced():
    """STRUCTURALLY_VOID is a stronger claim than NOT_EVIDENCED and must
    not be softened into it. LDL-C at or above 190 begins high-intensity
    statin WITHOUT calculating risk, so no threshold is evaluated and
    the finding changes no decision the phenotype has not made."""
    fh = [c for c in CHAIN if "familial" in c.finding.lower()]
    assert len(fh) == 1
    assert fh[0].status is LinkStatus.STRUCTURALLY_VOID
    assert "without calculating" in fh[0].verbatim
    assert audit()["fh_incremental_value"] == 0.0
    assert not status_for("familial")["chain_complete"]


def test_the_threshold_link_breaks_independently():
    """Repairing link 1 would not rescue the chain. An enhancer favors
    initiation within a band; it does not move the numeric threshold,
    and only threshold crossing is what an incremental model needs."""
    enh = [c for c in CHAIN
           if c.link is Link.THRESHOLD and "enhancer" in c.finding]
    assert enh and enh[0].status is LinkStatus.NOT_EVIDENCED
    assert "favor initiation" in enh[0].verbatim


def test_treatment_change_is_evidenced_but_outcome_change_is_not():
    """The one link that genuinely holds is prescribing change on a
    surrogate endpoint. The outcome link rests on eleven events in a
    post-hoc preprint."""
    a = audit()
    assert a["evidenced"] == 1
    treat = [c for c in CHAIN if c.link is Link.TREATMENT_CHANGE]
    assert treat[0].status is LinkStatus.EVIDENCED
    out = [c for c in CHAIN if c.link is Link.OUTCOME_CHANGE]
    assert out[0].status is LinkStatus.NOT_EVIDENCED
    assert "ELEVEN EVENTS" in out[0].evidence


def test_the_polygenic_evidence_is_discrimination_not_utility():
    """Conflating the two is the failure mode this registry guards."""
    prs = [c for c in CHAIN if "discrimination claim" in c.finding]
    assert prs and "DISCRIMINATION claim, not a utility claim" \
        in prs[0].evidence


def test_the_direction_of_travel_is_against_monetisation():
    """PREVENT made thresholds harder to cross, not easier: mean risk
    fell and the statin-eligible population shrank."""
    t = THRESHOLD_DIRECTION
    assert t["mean_10y_ascvd_risk_prevent"] < \
        t["mean_10y_ascvd_risk_pooled_equations"]
    assert t["statin_eligible_millions_prevent"] < \
        t["statin_eligible_millions_pooled"]
    assert t["reclassified_lower_share"] > 100 * t["reclassified_higher_share"]


def test_the_refusal_stands_and_would_visibly_stop_if_evidence_changed():
    assert refusal_is_justified()
    assert audit()["structurally_void"] == 2
    # Marking every link evidenced is what would lift the refusal.
    assert not all(c.status.completes_chain for c in CHAIN)
