# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Canonical health-economic arithmetic, verified independently of genomics.

WHY THESE ARE GENOMICS-FREE. Every fixture here is synthetic and every
expected answer is calculated by hand in the docstring, so a failure means the
economic mathematics is wrong -- not that a variant was misinterpreted
upstream. That separation is the point: economic correctness has to be
falsifiable on its own.

The cases are the seven the project specified, plus the identity gate, which
is the rule that economics may be built now while unverified findings stay
economically ineligible.
"""
from __future__ import annotations

import pytest

from econ.pathway import (DEFAULT_WTP_PER_QALY, Dominance, EconArm,
                          EconPathway, EconStatus, EvidenceQuality, Money,
                          Uncertainty, compute, dominance, expected_value,
                          gate_on_identity, icer, identity_permits_value,
                          incremental_cost, incremental_qaly,
                          net_monetary_benefit, present_value, total_for_arm)


def _verified(**kw) -> EconPathway:
    base = dict(finding_id="F", identity_status="identity_verified")
    base.update(kw)
    return EconPathway(**base)


# ── Case 1 — simple expected cost avoidance ────────────────────────────────

def test_case_1_expected_cost_avoidance():
    """event p=10%, event cost $20,000, intervention prevents it, cost $500.

    Hand calculation:
        comparator cost   = 0.10 x 20,000 = $2,000   (expected event cost)
        intervention cost = $500           (event fully prevented, so no
                                            residual event cost)
        incremental cost  = 500 - 2,000    = -$1,500  (cost saving)
        costs avoided     = $2,000
        NMB with no QALY effect = 100,000 x 0 - (-1,500) = $1,500
    """
    expected_event_cost = expected_value(0.10, 20_000)
    assert expected_event_cost == pytest.approx(2_000.0)

    ic = incremental_cost(cost_intervention=500.0,
                          cost_comparator=expected_event_cost)
    assert ic == pytest.approx(-1_500.0)

    nmb = net_monetary_benefit(inc_qaly=0.0, inc_cost=ic)
    assert nmb == pytest.approx(1_500.0)

    # The saving must NOT be counted again as a separate positive term.
    double_counted = nmb + expected_event_cost
    assert double_counted == pytest.approx(3_500.0)
    assert double_counted != pytest.approx(nmb), (
        "adding costs avoided on top of an incremental cost that already "
        "reflects them overstates the benefit by the avoided amount")


# ── Case 2 — positive QALY gain ────────────────────────────────────────────

def test_case_2_positive_qaly_gain():
    """inc QALY 0.01, lambda $100,000, inc cost $250.

        100,000 x 0.01 = $1,000
        1,000 - 250    = $750
    """
    assert net_monetary_benefit(0.01, 250.0, 100_000.0) == pytest.approx(750.0)
    # and the threshold must be explicit, not implied
    assert net_monetary_benefit(0.01, 250.0, 50_000.0) == pytest.approx(250.0)
    assert net_monetary_benefit(0.01, 250.0, 150_000.0) == pytest.approx(1_250.0)


# ── Case 3 — dominant ──────────────────────────────────────────────────────

def test_case_3_dominant_intervention():
    """Cheaper AND more effective. An ICER here is negative and reads like
    poor value, so it must be refused in favor of the verdict."""
    ic, iq = -800.0, 0.05
    assert dominance(ic, iq) is Dominance.DOMINANT
    ratio, verdict = icer(ic, iq)
    assert ratio is None, "an ICER in the dominant quadrant is misleading"
    assert verdict is Dominance.DOMINANT
    # 2026 dollars (D-038): the default threshold is 118,891.36 (was 100,000), so 118,891.36 x 0.05 + 800 = 6,744.57 (was 5,800)
    assert net_monetary_benefit(iq, ic) == pytest.approx(DEFAULT_WTP_PER_QALY * 0.05 + 800.0)


# ── Case 4 — dominated ─────────────────────────────────────────────────────

def test_case_4_dominated_intervention():
    """Costlier AND less effective. The ratio is also negative here, which is
    why sign alone cannot distinguish the two quadrants."""
    ic, iq = 900.0, -0.04
    assert dominance(ic, iq) is Dominance.DOMINATED
    ratio, verdict = icer(ic, iq)
    assert ratio is None
    assert verdict is Dominance.DOMINATED
    # 2026 dollars (D-038): 118,891.36 x -0.04 - 900 = -5,655.65 (was -4,900)
    assert net_monetary_benefit(iq, ic) == pytest.approx(DEFAULT_WTP_PER_QALY * -0.04 - 900.0)


def test_dominant_and_dominated_ratios_would_be_indistinguishable():
    """The concrete reason ICER is refused in both quadrants: raw division
    gives a negative number in each, so a reader cannot tell them apart."""
    assert (-800.0 / 0.05) < 0
    assert (900.0 / -0.04) < 0


def test_a_tradeoff_reports_a_real_icer():
    ratio, verdict = icer(500.0, 0.01)
    assert verdict is Dominance.TRADEOFF
    assert ratio == pytest.approx(50_000.0)


# ── Case 5 — discounting ───────────────────────────────────────────────────

def test_case_5_discounting_matches_an_analytic_present_value():
    """$100 per year for 3 years at 3%, period 0 undiscounted:

        100 + 100/1.03 + 100/1.03^2
      = 100 + 97.0873786 + 94.2595909
      = 291.3469695
    """
    pv = present_value([100.0, 100.0, 100.0], rate=0.03)
    assert pv == pytest.approx(291.3469695, abs=1e-6)

    # The first-period convention changes the answer, so it is a parameter.
    pv_shifted = present_value([100.0, 100.0, 100.0], rate=0.03,
                               first_period_discounted=True)
    assert pv_shifted == pytest.approx(291.3469695 / 1.03, abs=1e-6)
    assert pv != pytest.approx(pv_shifted)

    # zero rate must be identity, not a division artifact
    assert present_value([10.0] * 5, rate=0.0) == pytest.approx(50.0)


# ── Case 6 — zero benefit cannot become positive value ─────────────────────

def test_case_6_zero_benefit_yields_zero_not_positive_value():
    """A finding with no modeled benefit must not acquire value from
    defaults or formatting."""
    p = compute(_verified(
        cost_intervention=Money(0.0, 2024), cost_comparator=Money(0.0, 2024),
        qaly_intervention=1.0, qaly_comparator=1.0))
    assert p.status is EconStatus.ECON_MODELED
    assert p.expected_incremental_cost == pytest.approx(0.0)
    assert p.expected_incremental_qaly == pytest.approx(0.0)
    assert p.expected_nmb == pytest.approx(0.0)
    assert p.dominance_verdict is Dominance.NO_DIFFERENCE
    ratio, _ = icer(0.0, 0.0)
    assert ratio is None


def test_an_intervention_with_cost_and_no_benefit_is_negative_not_zero():
    p = compute(_verified(
        cost_intervention=Money(300.0, 2024), cost_comparator=Money(0.0, 2024),
        qaly_intervention=1.0, qaly_comparator=1.0))
    assert p.expected_nmb == pytest.approx(-300.0)


# ── Case 7 — missing evidence fails closed ─────────────────────────────────

def test_case_7_missing_parameters_fail_closed_and_name_themselves():
    """A missing input must never be silently read as zero: an unknown cost
    and a zero cost produce the same arithmetic and opposite decisions."""
    p = compute(_verified(cost_intervention=Money(500.0, 2024)))
    assert p.status is EconStatus.ECON_MISSING_PARAMETER
    assert p.expected_nmb is None
    assert p.expected_incremental_cost is None
    for name in ("cost_comparator", "qaly_intervention", "qaly_comparator"):
        assert name in p.exclusion_reason
    assert "not substituted with zero" in p.exclusion_reason


def test_no_status_is_equivalent_to_a_zero_estimate():
    """$0 and unknown are different states, structurally."""
    for s in EconStatus:
        assert not s.is_zero_estimate, s
    assert sum(1 for s in EconStatus if s.carries_value) == 1


# ── the identity gate ──────────────────────────────────────────────────────

@pytest.mark.parametrize("status", ["identity_partial", "identity_unknown",
                                    "identity_conflict", "identity_retired"])
def test_an_unverified_identity_cannot_generate_economic_value(status):
    """THE HARD RULE. Economics may be modeled now, but a finding whose
    biological identity is unverified must stay economically ineligible."""
    assert not identity_permits_value(status)
    p = compute(EconPathway(
        finding_id="F", identity_status=status,
        cost_intervention=Money(500.0, 2024),
        cost_comparator=Money(50_000.0, 2024),
        qaly_intervention=2.0, qaly_comparator=1.0))
    assert p.status is EconStatus.ECON_IDENTITY_NOT_VERIFIED
    assert p.expected_nmb is None
    assert p.expected_incremental_cost is None
    assert p.expected_incremental_qaly is None
    assert not p.carries_value
    assert p.exclusion_reason and status in p.exclusion_reason


def test_the_gate_runs_before_any_arithmetic():
    """An ineligible pathway must never acquire numbers a later stage could
    surface, even accidentally."""
    p = gate_on_identity(EconPathway(
        finding_id="F", identity_status="identity_conflict",
        expected_nmb=999_999.0, expected_incremental_qaly=5.0,
        uncertainty=Uncertainty(n_simulations=10_000, mean_nmb=999_999.0)))
    assert p.expected_nmb is None
    assert p.expected_incremental_qaly is None
    assert not p.uncertainty.available


def test_a_verified_identity_passes_through_unchanged():
    assert identity_permits_value("identity_verified")
    p = compute(_verified(
        cost_intervention=Money(500.0, 2024),
        cost_comparator=Money(2_500.0, 2024),
        qaly_intervention=1.01, qaly_comparator=1.00))
    assert p.status is EconStatus.ECON_MODELED
    # 2026 dollars (D-038): the default threshold is 118,891.36 (was 100,000): 118,891.36 x 0.01 + 2,000 = 3,188.91 (was 3,000)
    assert p.expected_nmb == pytest.approx(DEFAULT_WTP_PER_QALY * 0.01 + 2_000.0)


# ── arms must not be silently summed ───────────────────────────────────────

def test_only_the_individual_health_arm_is_additive_to_itself():
    additive = [a for a in EconArm if a.additive_to_individual_health]
    assert additive == [EconArm.INDIVIDUAL_HEALTH]


def test_totalling_one_arm_ignores_the_others():
    """A reproductive value contingent on an unmeasured partner genotype must
    not land in a personal-health total."""
    common = dict(identity_status="identity_verified",
                  cost_intervention=Money(0.0, 2024),
                  cost_comparator=Money(1_000.0, 2024),
                  qaly_intervention=1.0, qaly_comparator=1.0)
    ind = compute(EconPathway(finding_id="A", arm=EconArm.INDIVIDUAL_HEALTH,
                              pathway_id="p_a", **common))
    rep = compute(EconPathway(finding_id="B", arm=EconArm.REPRODUCTIVE,
                              pathway_id="p_b", **common))
    rep_cost = compute(EconPathway(finding_id="C",
                                   arm=EconArm.REPLACEMENT_TESTING,
                                   pathway_id="p_c", **common))
    t = total_for_arm([ind, rep, rep_cost], EconArm.INDIVIDUAL_HEALTH)
    assert t["n_pathways"] == 1
    assert t["total_nmb"] == pytest.approx(1_000.0)
    assert total_for_arm([ind, rep, rep_cost],
                         EconArm.REPRODUCTIVE)["n_pathways"] == 1


def test_two_pathways_sharing_a_pathway_id_are_not_added_twice():
    """The double-counting guard: one canonical benefit identifier means an
    overlap is detectable rather than a matter of opinion."""
    common = dict(identity_status="identity_verified",
                  arm=EconArm.INDIVIDUAL_HEALTH,
                  cost_intervention=Money(0.0, 2024),
                  cost_comparator=Money(1_000.0, 2024),
                  qaly_intervention=1.0, qaly_comparator=1.0)
    a = compute(EconPathway(finding_id="A", pathway_id="statin_ascvd", **common))
    b = compute(EconPathway(finding_id="B", pathway_id="statin_ascvd", **common))
    t = total_for_arm([a, b], EconArm.INDIVIDUAL_HEALTH)
    assert t["n_pathways"] == 1
    assert t["n_duplicates_suppressed"] == 1
    assert t["duplicates"] == [("B", "A")]
    assert t["total_nmb"] == pytest.approx(1_000.0)


# ── auditability of the output contract ────────────────────────────────────

def test_the_output_contract_carries_its_audit_trail():
    p = compute(_verified(
        cost_intervention=Money(500.0, 2024, source_amount=450.0,
                                source_base_year=2019),
        cost_comparator=Money(2_500.0, 2024),
        qaly_intervention=1.01, qaly_comparator=1.00,
        intervention="annual screening", comparator="usual care",
        evidence_quality=EvidenceQuality.MODERATE,
        source_ids=("PMID:12345",), assumptions=("uptake assumed 70%",),
        pathway_id="screen_x", model_version="v1"))
    d = p.as_dict()
    for k in ("finding_id", "identity_status", "arm", "intervention",
              "comparator", "expected_incremental_cost",
              "expected_incremental_qaly", "expected_nmb", "costs_avoided",
              "time_horizon_years", "discount_rate", "willingness_to_pay",
              "uncertainty", "evidence_quality", "source_ids", "assumptions",
              "model_status", "exclusion_reason", "pathway_id"):
        assert k in d, k
    assert d["willingness_to_pay"] == DEFAULT_WTP_PER_QALY
    assert d["evidence_quality"] == "moderate"
    # the original source value survives normalization for auditability
    assert d["cost_intervention"]["source_amount"] == 450.0
    assert d["cost_intervention"]["source_base_year"] == 2019


def test_uncertainty_is_absent_rather_than_fabricated():
    p = compute(_verified(
        cost_intervention=Money(0.0, 2024), cost_comparator=Money(0.0, 2024),
        qaly_intervention=1.0, qaly_comparator=1.0))
    assert p.as_dict()["uncertainty"] is None, (
        "a pathway with no PSA must report no interval, not a zero-width one")


def test_evidence_quality_is_exposed_not_multiplied_into_the_estimate():
    """Discounting a point estimate by a quality factor buries a statement
    about confidence inside a statement about magnitude."""
    common = dict(identity_status="identity_verified",
                  cost_intervention=Money(250.0, 2024),
                  cost_comparator=Money(0.0, 2024),
                  qaly_intervention=1.01, qaly_comparator=1.00)
    strong = compute(EconPathway(finding_id="A",
                                 evidence_quality=EvidenceQuality.HIGH, **common))
    weak = compute(EconPathway(finding_id="B",
                               evidence_quality=EvidenceQuality.EXPLORATORY,
                               **common))
    assert strong.expected_nmb == pytest.approx(weak.expected_nmb)
    assert strong.evidence_quality is not weak.evidence_quality


def test_money_keeps_its_base_year_so_two_are_never_added_blind():
    m = Money(1_000.0, 2015)
    assert m.base_year == 2015 and m.source_base_year == 2015
    assert m.currency == "USD" and m.perspective == "healthcare_sector"


# ── source-genomic provenance on the economic pathway ──────────────────────

def test_a_pathway_names_the_genomic_modality_behind_its_value():
    """Every economic result must be traceable to the evidence that created
    it, without the economic layer becoming a second genomic database: a
    stable finding reference plus a modality, not a copy of the genomics."""
    from econ.pathway import SourceVariantClass
    p = compute(_verified(
        finding_id="GRCh38-17-43057062-T-TG",
        source_variant_class=SourceVariantClass.STRUCTURAL_VARIANT,
        source_callset="provider_sv_vcf",
        clinical_pathway_id="brca1_surveillance",
        pathway_id="mri_surveillance",
        cost_intervention=Money(500.0, 2024),
        cost_comparator=Money(1_500.0, 2024),
        qaly_intervention=1.01, qaly_comparator=1.00))
    d = p.as_dict()
    assert d["source_variant_class"] == "structural_variant"
    assert d["source_callset"] == "provider_sv_vcf"
    assert d["clinical_pathway_id"] == "brca1_surveillance"
    assert d["pathway_id"] == "mri_surveillance"
    assert d["finding_id"] == "GRCh38-17-43057062-T-TG"


def test_clinical_and_economic_pathway_ids_are_separate_concepts():
    """Several clinical routes can share one economic benefit, which is
    precisely the overlap deduplication must catch. Collapsing the two ids
    would make that overlap invisible."""
    from econ.pathway import SourceVariantClass
    common = dict(identity_status="identity_verified",
                  arm=EconArm.INDIVIDUAL_HEALTH,
                  pathway_id="mri_surveillance",
                  cost_intervention=Money(0.0, 2024),
                  cost_comparator=Money(1_000.0, 2024),
                  qaly_intervention=1.0, qaly_comparator=1.0)
    snv = compute(EconPathway(
        finding_id="snv1", clinical_pathway_id="brca1_pathogenic_snv",
        source_variant_class=SourceVariantClass.SMALL_VARIANT, **common))
    sv = compute(EconPathway(
        finding_id="sv1", clinical_pathway_id="brca1_exon_deletion",
        source_variant_class=SourceVariantClass.STRUCTURAL_VARIANT, **common))
    assert snv.clinical_pathway_id != sv.clinical_pathway_id
    assert snv.pathway_id == sv.pathway_id
    # two genomic findings, two clinical routes, ONE economic benefit
    t = total_for_arm([snv, sv], EconArm.INDIVIDUAL_HEALTH)
    assert t["n_pathways"] == 1
    assert t["n_duplicates_suppressed"] == 1
    assert t["total_nmb"] == pytest.approx(1_000.0)


def test_an_unsupported_sv_type_cannot_carry_value():
    """The limitation is this software's, not the literature's, and the status
    says so rather than implying the evidence is weak."""
    assert not EconStatus.ECON_UNSUPPORTED_SV_TYPE.carries_value
    assert not EconStatus.ECON_UNSUPPORTED_SV_TYPE.is_zero_estimate


def test_source_variant_class_defaults_to_unknown_not_small_variant():
    """A pathway that never declared its modality must not be silently
    assumed to be a SNV."""
    from econ.pathway import SourceVariantClass
    assert EconPathway(finding_id="x").source_variant_class is \
        SourceVariantClass.UNKNOWN


# ── the evidence bridge ────────────────────────────────────────────────────

def _ev(state, **kw):
    from econ.pathway import EvidenceRef
    base = dict(evidence_state=state, depth=25, genotype_quality=127,
                caller="bcftools_mpileup", variant_class="snv")
    base.update(kw)
    return EvidenceRef(**base)


def _priced(**kw):
    base = dict(finding_id="F", identity_status="identity_verified",
                cost_intervention=Money(500.0, 2024),
                cost_comparator=Money(2_500.0, 2024),
                qaly_intervention=1.01, qaly_comparator=1.00)
    base.update(kw)
    return compute(EconPathway(**base))


def test_the_bridge_carries_evidence_that_used_to_be_discarded():
    """`risk.carrier._attach_evidence` writes eleven fields onto every carrier
    record and `_carrier_findings` referenced exactly one, so ten were lost at
    the economic boundary."""
    from econ.pathway import EvidenceRef
    rec = {"evidence_state": "positive", "evidence_reason": "observed 0/1",
           "depth": 30, "allele_fraction": 0.5333, "genotype_quality": 99,
           "min_block_depth": None, "caller": "bcftools_mpileup",
           "variant_class": "snv",
           "evidence": {"allele_depths": [14, 16], "filter_status": "PASS"}}
    ref = EvidenceRef.from_carrier_record(rec)
    assert ref.evidence_state == "positive"
    assert ref.depth == 30
    assert ref.allele_depths == (14, 16)
    assert ref.allele_fraction == pytest.approx(0.5333)
    assert ref.genotype_quality == 99
    assert ref.filter_status == "PASS"
    assert ref.caller == "bcftools_mpileup"
    d = _priced(evidence=ref).as_dict()["genomic_evidence"]
    assert d["depth"] == 30 and d["allele_depths"] == [14, 16]


def test_adequate_evidence_and_all_other_gates_passing_is_eligible():
    p = _priced(evidence=_ev("positive"))
    assert p.status is EconStatus.ECON_MODELED
    # 2026 dollars (D-038): the default threshold is 118,891.36 (was 100,000): 118,891.36 x 0.01 + 2,000 = 3,188.91 (was 3,000)
    assert p.expected_nmb == pytest.approx(DEFAULT_WTP_PER_QALY * 0.01 + 2_000.0)


@pytest.mark.parametrize("state", ["insufficient_coverage", "low_quality",
                                   "unresolved", "unsupported_by_short_read"])
def test_inadequate_sequence_evidence_is_not_valued(state):
    p = _priced(evidence=_ev(state))
    assert p.status is EconStatus.ECON_EVIDENCE_NOT_ADEQUATE
    assert p.expected_nmb is None
    assert not p.carries_value
    assert state in p.exclusion_reason


def test_missing_evidence_is_unknown_rather_than_zero():
    p = _priced(evidence=_ev("not_tested"))
    assert p.status is EconStatus.ECON_EVIDENCE_NOT_ADEQUATE
    assert p.expected_nmb is None, "unknown must not be rendered as $0"
    assert not p.status.is_zero_estimate
    assert "unknown, not zero" in p.exclusion_reason


def test_a_successful_negative_has_no_pathway_rather_than_weak_evidence():
    """A measured negative is a successful measurement, not a failure of
    evidence, and not a pathway worth zero."""
    p = _priced(evidence=_ev("negative_with_adequate_evidence"))
    assert p.status is EconStatus.ECON_NO_FINDING_TO_VALUE
    assert p.status is not EconStatus.ECON_EVIDENCE_NOT_ADEQUATE
    assert p.expected_nmb is None
    assert "not the same as a pathway worth zero" in p.exclusion_reason


def test_identity_is_checked_before_evidence():
    """An unidentified variant's depth tells you nothing useful, so identity
    must fail first and say so."""
    p = _priced(identity_status="identity_partial", evidence=_ev("positive"))
    assert p.status is EconStatus.ECON_IDENTITY_NOT_VERIFIED
    p2 = _priced(identity_status="identity_conflict",
                 evidence=_ev("insufficient_coverage"))
    assert p2.status is EconStatus.ECON_IDENTITY_NOT_VERIFIED


def test_evidence_gating_is_opt_in():
    """Unmigrated routes keep working; migration is deliberate, as with
    `declared_coi_key`."""
    assert _priced(evidence=None).status is EconStatus.ECON_MODELED


def test_economics_does_not_reinterpret_read_evidence():
    """The gate reads the upstream VERDICT. Depth and quality travel for
    audit; a second opinion computed here would be a second source of truth
    about the genome."""
    from econ.pathway import evidence_permits_value
    # deep, high-quality, but upstream called it unresolved -> still refused
    p = _priced(evidence=_ev("unresolved", depth=200, genotype_quality=99))
    assert p.status is EconStatus.ECON_EVIDENCE_NOT_ADEQUATE
    # shallow, but upstream called it positive -> accepted
    p2 = _priced(evidence=_ev("positive", depth=8, genotype_quality=21))
    assert p2.status is EconStatus.ECON_MODELED
    assert evidence_permits_value("positive")
    assert not evidence_permits_value("negative_with_adequate_evidence")


# ── the four confidence axes stay apart ────────────────────────────────────

def test_the_four_confidence_axes_are_independent():
    """The production defect: five findings sourced from "generic actionable
    PGx flag" all carried `evidence_confidence: "high"`, so the strongest
    labels sat on the weakest provenance."""
    from econ.pathway import ConfidenceProfile
    c = ConfidenceProfile(genomic_call=EvidenceQuality.HIGH,
                          identity=EvidenceQuality.HIGH,
                          clinical_evidence=EvidenceQuality.HIGH,
                          economic_evidence=EvidenceQuality.LOW)
    d = c.as_dict()
    assert d["genomic_call"] == "high" and d["economic_evidence"] == "low"
    assert c.weakest is EvidenceQuality.LOW, (
        "the weakest axis is the binding constraint on trust")


def test_a_strong_clinical_pathway_cannot_launder_weak_economics():
    from econ.pathway import ConfidenceProfile
    c = ConfidenceProfile(genomic_call=EvidenceQuality.HIGH,
                          identity=EvidenceQuality.HIGH,
                          clinical_evidence=EvidenceQuality.HIGH,
                          economic_evidence=EvidenceQuality.EXPLORATORY)
    assert c.weakest is EvidenceQuality.EXPLORATORY


def test_confidence_is_exposed_not_folded_into_the_estimate():
    from econ.pathway import ConfidenceProfile
    strong = _priced(confidence=ConfidenceProfile(
        genomic_call=EvidenceQuality.HIGH, identity=EvidenceQuality.HIGH,
        clinical_evidence=EvidenceQuality.HIGH,
        economic_evidence=EvidenceQuality.HIGH))
    weak = _priced(confidence=ConfidenceProfile())
    assert strong.expected_nmb == pytest.approx(weak.expected_nmb), (
        "a quality haircut buries confidence inside magnitude")
    assert strong.confidence.weakest is not weak.confidence.weakest


def test_all_four_axes_default_to_the_weakest_value():
    """A pathway that declares nothing must not look confident."""
    from econ.pathway import ConfidenceProfile
    c = ConfidenceProfile()
    for axis in (c.genomic_call, c.identity, c.clinical_evidence,
                 c.economic_evidence):
        assert axis is EvidenceQuality.EXPLORATORY


# ── precision vs presentation ──────────────────────────────────────────────

def test_internal_precision_is_preserved_and_not_rounded_to_look_tidy():
    """118891.36 * 0.01 - (-2000) is 3188.9136000000008 in binary floating point
    (it was 100000 * 0.01 - (-2000) = 3000.000000000001 at the old threshold).
    The stored value keeps full precision; only presentation rounds."""
    p = _priced()
    assert p.expected_nmb == pytest.approx(DEFAULT_WTP_PER_QALY * 0.01 + 2_000.0)
    assert p.expected_nmb != 3_188.9136, (
        "the raw value is a float artifact and must not be pre-rounded in "
        "the model")
    assert f"${p.expected_nmb:,.0f}" == "$3,189"
