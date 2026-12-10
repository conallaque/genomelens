# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""One gateway, and no modality may route around it.

Synthetic findings and contexts only.
"""
from __future__ import annotations

import pytest

from econ import params as ep
from econ.parameters.currency import usd
from core.clinical_state import (Actionability, ClinicalState, ParameterFit,
                                 PathwayOwner)
from core.finding_adapters import from_carrier_result
from core.genomic_finding import (EvidenceStatus, Modality, Provenance,
                                  ResolvedGenomicFinding, SmallVariantPayload)
from core.hla_state import HlaTypingMethod, resolve_hla_state
from core.modality_resolvers import (resolve_mito_variant, resolve_noncoding,
                                     resolve_prs, resolve_repeat_locus)
from core.use_context import (EMPTY_CONTEXT, ClinicalUseContext,
                              MedicationExposure, Tristate)
from econ.eligibility_surfaces import SURFACES, audit
from econ.gateway import (ContextRequirement, PathwaySpec,
                          resolve_all, resolve_economic_pathway,
                          total_present_value)
from econ.mendelian_pathways import HFE_C282Y_HOMOZYGOUS, decomposition
from econ.mendelian_pathways import spec_for as mendelian_spec
from econ.pathway import EconArm, EconStatus
from econ.pgx_pathways import (DRUG_GENE_PATHWAYS, PATHWAYS_BY_GENE,
                               spec_for as pgx_spec)
from econ.value_mechanism import ValueMechanism, ValueRealizationState
from econ.audit.pgx_value import resolve_pgx_value
from pgx.state import MedicationContext, resolve_pgx_state

# The threshold is read from the registry (one price year, 2026), never typed.
WTP = float(ep.value("wtp_per_qaly"))
# HFE management, by hand from its published parts (penetrance 0.25, RRR 0.30, adherence 0.65, 1 QALY and $40,000 per event, $200
# program): the QALY term moves with the threshold; the event and program costs carry no price year and are not restated.
HFE_NMB = 0.25 * 0.30 * 0.65 * 1.0 * WTP + (0.25 * 0.30 * 0.65 * 40_000.0 - 200.0)    # $6,625.00 at the old $100,000


def _drug_ctx(drug: str) -> ClinicalUseContext:
    return ClinicalUseContext(medications=(
        MedicationExposure(drug, contemplated=Tristate.YES),))


def _pgx_finding(gene: str, pheno: str = "Poor Metabolizer (PM)"):
    return resolve_pgx_state(gene, diplotype="*2/*2", phenotype=pheno,
                             callset="synthetic").finding


# ── 1. every supported modality reaches the one gateway ────────────────────
def test_every_supported_modality_reaches_the_gateway():
    """A small variant, a compound state, a PGx haplotype, an HLA type and a
    polygenic score all resolve through `resolve_economic_pathway`."""
    findings = [
        ResolvedGenomicFinding(
            "small:x", Modality.SMALL_VARIANT,
            identity_status="identity_verified",
            evidence_status=EvidenceStatus.POSITIVE,
            payload=SmallVariantPayload(rsid="rs1", allele_count=2)),
        ResolvedGenomicFinding(
            "compound:HBB", Modality.COMPOUND_GENE_STATE,
            identity_status="identity_verified",
            evidence_status=EvidenceStatus.POSITIVE),
        _pgx_finding("CYP2C19"),
        resolve_hla_state("HLA-B*57:01", present=True,
                          typing_method=HlaTypingMethod.DIRECT)["finding"],
        ResolvedGenomicFinding(
            "prs:x", Modality.POLYGENIC,
            identity_status="identity_verified",
            evidence_status=EvidenceStatus.POSITIVE),
    ]
    spec = PathwaySpec("p", "b", clinical_state=ClinicalState.PGX,
                       actionability=Actionability.GUIDELINE_INDICATED,
                       parameter_fit=ParameterFit.GENOTYPE_SPECIFIC,
                       cost_intervention=100.0, cost_comparator=0.0,
                       qaly_intervention=0.1, qaly_comparator=0.0)
    for f in findings:
        r = resolve_economic_pathway(f, spec)
        assert r.finding_id == f.finding_id
        assert r.modality is f.modality
        assert isinstance(r.eligibility_status, EconStatus), (
            f"{f.modality.value} did not produce a gateway verdict")


def test_exactly_one_surface_decides_economics():
    assert audit() == []
    assert sum(1 for s in SURFACES if s.decides_economics) == 1


# ── 2. legacy surfaces cannot bypass the gateway ───────────────────────────
def test_pgx_surface_delegates_to_the_gateway():
    v = resolve_pgx_value("CYP2C19", "Poor Metabolizer (PM)")
    assert v["delegated_to"] == "econ.gateway"
    assert "econ_status" in v, "the gateway's verdict must be carried through"


def test_gateway_and_econ_eligibility_agree():
    """The retained small-variant surface must not drift from the gateway."""
    from econ.pathway import EconEligibility
    cases = [
        ("identity_conflict", ClinicalState.RECESSIVE_AFFECTED,
         Actionability.GUIDELINE_INDICATED, ParameterFit.STATE_SPECIFIC,
         EconStatus.ECON_IDENTITY_NOT_VERIFIED),
        ("identity_verified", ClinicalState.SUSCEPTIBILITY_ALLELE,
         Actionability.GUIDELINE_INDICATED, ParameterFit.STATE_SPECIFIC,
         EconStatus.ECON_NO_ACTIONABLE_PATHWAY),
        ("identity_verified", ClinicalState.RECESSIVE_AFFECTED,
         Actionability.BELOW_ACTIONABILITY_THRESHOLD,
         ParameterFit.STATE_SPECIFIC,
         EconStatus.ECON_NOT_ACTIONABLE_AT_THIS_GENOTYPE),
        ("identity_verified", ClinicalState.RECESSIVE_AFFECTED,
         Actionability.GUIDELINE_INDICATED, ParameterFit.MISSING,
         EconStatus.ECON_MISSING_PARAMETER),
    ]
    for ident, state, act, fit, expected in cases:
        e = EconEligibility("x", identity_status=ident, clinical_state=state,
                            actionability=act, parameter_fit=fit)
        assert e.status is expected, f"EconEligibility drifted: {ident}/{state}"
        f = ResolvedGenomicFinding(
            "x", Modality.SMALL_VARIANT, identity_status=ident,
            evidence_status=EvidenceStatus.POSITIVE,
            payload=SmallVariantPayload())
        spec = PathwaySpec("p", "b", clinical_state=state, actionability=act,
                           parameter_fit=fit, cost_intervention=1.0,
                           cost_comparator=0.0, qaly_intervention=0.1,
                           qaly_comparator=0.0)
        assert resolve_economic_pathway(f, spec).eligibility_status is expected


def test_modality_booleans_are_clinical_not_economic():
    """The retired surfaces answer a clinical question, and their modality's
    economic axis is UNSUPPORTED so the gateway refuses them regardless."""
    from core.capability_matrix import MODALITY_CAPABILITY
    from core.capabilities import CapabilityState
    for mod in (Modality.MITOCHONDRIAL, Modality.REPEAT_EXPANSION,
                Modality.POLYGENIC, Modality.NONCODING_REGULATORY):
        assert (MODALITY_CAPABILITY[mod].economic_modeling
                is CapabilityState.UNSUPPORTED)

    # A clinically positive resolution still cannot reach economics.
    r = resolve_prs(score_id="P", trait="CAD", absolute_risk=0.2,
                    decision_threshold=0.075, threshold_name="ACC/AHA",
                    changed_intervention="statin", validated=True,
                    ancestry_calibrated_for="European",
                    sample_ancestry="European")
    assert r.may_carry_value, "clinically eligible"
    spec = PathwaySpec("p", "b", clinical_state=ClinicalState.PGX,
                       actionability=Actionability.GUIDELINE_INDICATED,
                       parameter_fit=ParameterFit.GENOTYPE_SPECIFIC,
                       cost_intervention=1.0, cost_comparator=0.0,
                       qaly_intervention=0.1, qaly_comparator=0.0)
    g = resolve_economic_pathway(r.finding, spec)
    assert g.eligibility_status is EconStatus.ECON_UNSUPPORTED_SV_TYPE
    assert not g.carries_present_value


@pytest.mark.parametrize("resolver,kwargs", [
    (resolve_mito_variant, dict(position=3243, ref="A", alt="G",
                                heteroplasmy_fraction=0.9)),
    (resolve_repeat_locus, dict(locus="HTT")),
    (resolve_noncoding, dict(chrom="11", pos=1, ref="G", alt="A")),
])
def test_unsupported_modalities_cannot_book_value(resolver, kwargs):
    r = resolver(**kwargs)
    spec = PathwaySpec("p", "b", clinical_state=ClinicalState.PGX,
                       actionability=Actionability.GUIDELINE_INDICATED,
                       parameter_fit=ParameterFit.GENOTYPE_SPECIFIC,
                       cost_intervention=1.0, cost_comparator=0.0,
                       qaly_intervention=0.1, qaly_comparator=0.0)
    assert not resolve_economic_pathway(
        r.finding, spec).carries_present_value


# ── 3-6. medication context makes PGx conditional, not realized ────────────
def test_an_unmeasured_effect_reports_no_conditional_payoff():
    """NUDT15 without the drug in play is still conditional, and its payoff
    is absent rather than the -$100 its held-at-0.0 effect would compute."""
    pathway = PATHWAYS_BY_GENE["NUDT15"][0]
    r = resolve_economic_pathway(_pgx_finding("NUDT15"), pgx_spec(pathway),
                                 context=EMPTY_CONTEXT,
                                 evaluating_route=PathwayOwner.PGX)
    assert r.eligibility_status is EconStatus.ECON_CONDITIONAL
    assert r.conditional is not None
    assert r.conditional.value_if_triggered is None
    assert not r.carries_present_value


@pytest.mark.parametrize("gene", ["CYP2C19", "TPMT", "DPYD"])
def test_missing_medication_context_is_conditional_not_realized(gene):
    pathway = PATHWAYS_BY_GENE[gene][0]
    r = resolve_economic_pathway(_pgx_finding(gene), pgx_spec(pathway),
                                 context=EMPTY_CONTEXT,
                                 evaluating_route=PathwayOwner.PGX)
    assert r.eligibility_status is EconStatus.ECON_CONDITIONAL
    assert r.realization is ValueRealizationState.CONDITIONAL_ON_MEDICATION
    assert not r.carries_present_value
    assert r.present_value_nmb is None
    assert r.conditional is not None
    assert r.conditional.value_if_triggered, (
        "the payoff must still be reported")


@pytest.mark.parametrize("gene", ["CYP2C19", "TPMT", "DPYD"])
def test_pgx_value_realizes_only_with_the_drug_in_play(gene):
    pathway = PATHWAYS_BY_GENE[gene][0]
    r = resolve_economic_pathway(_pgx_finding(gene), pgx_spec(pathway),
                                 context=_drug_ctx(pathway.drug),
                                 evaluating_route=PathwayOwner.PGX)
    assert r.eligibility_status is EconStatus.ECON_MODELED
    assert r.realization is ValueRealizationState.CURRENTLY_ACTIONABLE
    assert r.carries_present_value
    assert r.present_value_nmb is not None
    assert r.value_mechanism is ValueMechanism.PHARMACOGENOMIC
    # The sign is the pathway's, not the gateway's. Clopidogrel's switch cost more than it saved on a one-year horizon (2026-10-14, a
    # horizon artifact); on a lifetime horizon (2026-10-15) it pays marginally, +$218, with the sign not established.
    assert r.present_value_nmb > 0


def test_an_effect_that_is_not_established_is_refused_with_the_drug_in_play():
    """NUDT15's dose-reduction effect has never been measured. Its pathway's
    parameter is MISSING, so the gateway names the gap rather than pricing a
    0.0 placeholder as though acting were worthless."""
    pathway = PATHWAYS_BY_GENE["NUDT15"][0]
    r = resolve_economic_pathway(_pgx_finding("NUDT15"), pgx_spec(pathway),
                                 context=_drug_ctx(pathway.drug),
                                 evaluating_route=PathwayOwner.PGX)
    assert r.eligibility_status is EconStatus.ECON_MISSING_PARAMETER
    assert not r.carries_present_value
    assert r.present_value_nmb is None


def test_a_recorded_absence_of_the_drug_is_still_conditional():
    """Recorded as not taking it is not the same as taking it, and neither is
    a license to book value."""
    pathway = PATHWAYS_BY_GENE["CYP2C19"][0]
    ctx = ClinicalUseContext(medications=(
        MedicationExposure("clopidogrel", current=Tristate.NO,
                           contemplated=Tristate.NO),))
    r = resolve_economic_pathway(_pgx_finding("CYP2C19"), pgx_spec(pathway),
                                 context=ctx,
                                 evaluating_route=PathwayOwner.PGX)
    assert r.eligibility_status is EconStatus.ECON_CONDITIONAL
    assert not r.carries_present_value


def test_hla_b5701_abacavir_requires_both_typing_and_context():
    pathway = PATHWAYS_BY_GENE["HLA-B*57:01"][0]
    spec = pgx_spec(pathway)
    tag = resolve_hla_state("HLA-B*57:01", present=True,
                            typing_method=HlaTypingMethod.TAG_PROXY)["finding"]
    direct = resolve_hla_state("HLA-B*57:01", present=True,
                               typing_method=HlaTypingMethod.DIRECT)["finding"]
    # tag identity is not sufficient, even with the drug in play
    r_tag = resolve_economic_pathway(tag, spec, context=_drug_ctx("abacavir"),
                                     evaluating_route=PathwayOwner.PGX)
    assert r_tag.eligibility_status is EconStatus.ECON_IDENTITY_NOT_VERIFIED
    # direct typing without context is conditional
    r_noctx = resolve_economic_pathway(direct, spec, context=EMPTY_CONTEXT,
                                       evaluating_route=PathwayOwner.PGX)
    assert r_noctx.eligibility_status is EconStatus.ECON_CONDITIONAL
    # both together realize
    r_ok = resolve_economic_pathway(direct, spec,
                                    context=_drug_ctx("abacavir"),
                                    evaluating_route=PathwayOwner.PGX)
    assert r_ok.carries_present_value


# ── 7. DPYD cannot price while identity is blocked ─────────────────────────
def test_dpyd_identity_was_repaired_by_a_strand_check():
    from pgx.dpyd import DPYD_ALLELES, verified_alleles
    assert set(verified_alleles()) == {"rs3918290", "rs55886062",
                                       "rs67376798", "rs56038477", "rs115232898"}
    # the exchanged labels are recorded, not silently corrected
    assert DPYD_ALLELES["rs55886062"].mislabelled_as == "D949V"
    assert DPYD_ALLELES["rs67376798"].mislabelled_as == "I560S"
    # HapB3 is verified too (2026-11-23), by the same check, and is recorded as a TAG
    assert DPYD_ALLELES["rs56038477"].identity_status == "identity_verified"
    assert "c.1129-5923C>G" in DPYD_ALLELES["rs56038477"].tag_of


def test_an_unverified_dpyd_allele_blocks_the_activity_score(monkeypatch):
    """DPD activity is the input to a dose decision that can be fatal. HapB3 stands in for any allele whose identity is not established."""
    import dataclasses

    from pgx import dpyd
    unverified = dataclasses.replace(dpyd.DPYD_ALLELES["rs56038477"], identity_status=dpyd.UNKNOWN, pos_grch38=None, plus_ref="",
                                     plus_alt="", registered_alts=())
    monkeypatch.setitem(dpyd.DPYD_ALLELES, "rs56038477", unverified)
    score, why = dpyd.activity_score({"rs56038477": 1})
    assert score is None
    assert "unverified" in why


def test_dpyd_cannot_price_when_identity_is_blocked():
    """Simulates the pre-repair state: an attractive pathway must not relax
    the identity gate."""
    import dataclasses
    pathway = PATHWAYS_BY_GENE["DPYD"][0]
    blocked = dataclasses.replace(_pgx_finding("DPYD"),
                                  identity_status="identity_conflict")
    r = resolve_economic_pathway(blocked, pgx_spec(pathway),
                                 context=_drug_ctx(pathway.drug),
                                 evaluating_route=PathwayOwner.PGX)
    assert r.eligibility_status is EconStatus.ECON_IDENTITY_NOT_VERIFIED
    assert not r.carries_present_value


# ── 8-9. duplicate routes cannot double count ──────────────────────────────
def test_direct_hla_and_snp_tag_cannot_double_count():
    pathway = PATHWAYS_BY_GENE["HLA-B*57:01"][0]
    spec = pgx_spec(pathway)
    pairs = [
        (resolve_hla_state("HLA-B*57:01", present=True,
                           typing_method=m)["finding"], spec)
        for m in (HlaTypingMethod.DIRECT, HlaTypingMethod.TAG_PROXY)
    ]
    rs = resolve_all(pairs, context=_drug_ctx("abacavir"),
                     evaluating_route=PathwayOwner.PGX)
    booked = [r for r in rs if r.carries_present_value]
    assert len(booked) == 1, "one abacavir-avoidance benefit"
    t = total_present_value(rs)
    assert t["present_value_nmb"] == booked[0].nmb


def test_two_genes_governing_one_drug_decision_yield_one_benefit():
    """TPMT and NUDT15 both control thiopurine dosing.

    Since 2026-10-14 NUDT15 is refused on its missing effect before the
    duplicate rule is reached, so the rule is also checked on a NUDT15 spec
    whose effect is supposed established -- the case it exists for."""
    import dataclasses
    tp, nu = PATHWAYS_BY_GENE["TPMT"][0], PATHWAYS_BY_GENE["NUDT15"][0]
    assert tp.economic_benefit_id == nu.economic_benefit_id
    pairs = [(_pgx_finding("TPMT"), pgx_spec(tp)),
             (_pgx_finding("NUDT15"), pgx_spec(nu))]
    rs = resolve_all(pairs, context=_drug_ctx(tp.drug),
                     evaluating_route=PathwayOwner.PGX)
    assert sum(1 for r in rs if r.carries_present_value) == 1
    assert sum(1 for r in rs if r.eligibility_status
               is EconStatus.ECON_MISSING_PARAMETER) == 1
    # TPMT's chain: 0.89 x 0.229 x (0.033 x WTP + event cost) - $100. The event cost
    # is $117.53 (2024 Medicare unit prices, the labeled default for managing TOPIC's
    # milder reaction, 2026-10-15) in the price year's dollars: $123.53. At the old
    # $100,000 and unrestated $117.53 this was $596.53 (WAS $572.57 with no event cost).
    t = total_present_value(rs)
    assert t["present_value_nmb"] == pytest.approx(
        0.89 * 0.229 * (0.033 * WTP + usd(117.53, 2024)) - 100, abs=0.01)
    assert t["present_value_nmb"] == pytest.approx(724.81, abs=0.01)

    measured = dataclasses.replace(
        nu, parameter_fit=ParameterFit.GENOTYPE_SPECIFIC)
    rs = resolve_all([(_pgx_finding("TPMT"), pgx_spec(tp)),
                      (_pgx_finding("NUDT15"), pgx_spec(measured))],
                     context=_drug_ctx(tp.drug),
                     evaluating_route=PathwayOwner.PGX)
    assert sum(1 for r in rs if r.carries_present_value) == 1
    assert sum(1 for r in rs
               if r.eligibility_status is EconStatus.ECON_DUPLICATE_PATHWAY) == 1


def test_duplicate_check_is_keyed_on_benefit_arm_and_beneficiary():
    """The same benefit id in a different arm is not a duplicate."""
    f = _pgx_finding("CYP2C19")
    base = pgx_spec(PATHWAYS_BY_GENE["CYP2C19"][0])
    import dataclasses
    other_arm = dataclasses.replace(
        base, arm=EconArm.REPRODUCTIVE,
        clinical_state=ClinicalState.RECESSIVE_CARRIER)
    rs = resolve_all([(f, base), (f, other_arm)],
                     context=_drug_ctx("clopidogrel"),
                     evaluating_route=PathwayOwner.PGX)
    dupes = [r for r in rs
             if r.eligibility_status is EconStatus.ECON_DUPLICATE_PATHWAY]
    assert not dupes, "different arms are different benefits"


# ── 10-11. value_if_triggered is not an expected value ─────────────────────
def test_value_if_triggered_is_distinct_from_expected_value():
    pathway = PATHWAYS_BY_GENE["CYP2C19"][0]
    r = resolve_economic_pathway(_pgx_finding("CYP2C19"), pgx_spec(pathway),
                                 context=EMPTY_CONTEXT,
                                 evaluating_route=PathwayOwner.PGX)
    c = r.conditional
    # WAS 6,250; the pathway's inputs were read from sources on 2026-10-14, and
    # the payoff is the pathway's own chain (test_pgx_payoff_identity.py)
    p = pathway
    assert c.value_if_triggered == pytest.approx(
        (p.qaly_intervention - p.qaly_comparator) * WTP
        - (p.cost_intervention - p.cost_comparator), abs=0.01)
    assert c.value_if_triggered > 0     # WAS < 0 on the one-year horizon; +$218 on the lifetime event (2026-10-15)
    assert c.expected_value is None
    assert not c.probability_supported


def test_a_missing_trigger_probability_never_defaults_to_one():
    from econ.value_mechanism import ConditionalValue
    assert ConditionalValue("t", value_if_triggered=1_000).expected_value is None
    # present but unsourced is still absent
    assert ConditionalValue("t", value_if_triggered=1_000,
                            trigger_probability=0.5).expected_value is None
    ok = ConditionalValue("t", value_if_triggered=1_000,
                          trigger_probability=0.5,
                          trigger_probability_source="declared")
    assert ok.expected_value == pytest.approx(500.0)


def test_population_p_rx_is_not_used_as_a_trigger_probability():
    """A population prescription rate is not this person's probability."""
    for p in DRUG_GENE_PATHWAYS:
        spec = pgx_spec(p)
        assert spec.trigger_probability is None
        assert spec.trigger_probability_source == ""
        assert p.population_p_rx > 0, "it is documented, just not used"


def test_totals_exclude_conditional_payoffs():
    rs = [resolve_economic_pathway(_pgx_finding(g),
                                   pgx_spec(PATHWAYS_BY_GENE[g][0]),
                                   context=EMPTY_CONTEXT,
                                   evaluating_route=PathwayOwner.PGX)
          for g in ("CYP2C19", "TPMT", "DPYD")]
    t = total_present_value(rs)
    assert t["present_value_nmb"] == 0.0
    assert t["conditional_value_if_triggered"] > 0
    assert t["conditional_expected_value"] == 0.0
    assert t["n_conditional_without_trigger_probability"] == 3


# ── 12-13. one resolution feeds reporting ──────────────────────────────────
def test_one_resolution_object_carries_everything_reporting_needs():
    pathway = PATHWAYS_BY_GENE["CYP2C19"][0]
    r = resolve_economic_pathway(_pgx_finding("CYP2C19"), pgx_spec(pathway),
                                 context=_drug_ctx("clopidogrel"),
                                 evaluating_route=PathwayOwner.PGX)
    d = r.as_dict()
    for key in ("eligibility_status", "exclusion_reason",
                "clinical_pathway_id", "economic_benefit_id", "analysis_arm",
                "beneficiary", "value_mechanism", "realization",
                "parameter_set", "parameter_fit", "identity_status",
                "evidence_status", "nmb", "present_value_nmb",
                "carries_present_value", "is_zero_estimate"):
        assert key in d, f"reporting needs {key}"
    assert d["is_zero_estimate"] is False


def test_reporting_reads_present_value_and_does_not_recompute():
    """`present_value_nmb` is None unless the pathway is modeled AND the
    trigger is live, so a reporter that sums it cannot resurrect a refusal."""
    pathway = PATHWAYS_BY_GENE["CYP2C19"][0]
    cond = resolve_economic_pathway(_pgx_finding("CYP2C19"),
                                    pgx_spec(pathway), context=EMPTY_CONTEXT,
                                    evaluating_route=PathwayOwner.PGX)
    assert cond.present_value_nmb is None
    assert cond.nmb is None, "no arithmetic runs on a refused pathway"


# ── the first non-PGx pathway ──────────────────────────────────────────────
def test_hfe_pathway_is_state_specific_not_a_disease_population_proxy():
    spec = mendelian_spec(HFE_C282Y_HOMOZYGOUS)
    assert spec.parameter_fit is ParameterFit.STATE_SPECIFIC
    assert HFE_C282Y_HOMOZYGOUS.penetrance == pytest.approx(0.25)
    assert "conservative" in HFE_C282Y_HOMOZYGOUS.penetrance_source


def test_hfe_pathway_is_unconditional_and_books_present_value():
    f = ResolvedGenomicFinding(
        "small:HFE:p.C282Y", Modality.SMALL_VARIANT, gene="HFE",
        identity_status="identity_verified",
        evidence_status=EvidenceStatus.POSITIVE,
        provenance=Provenance(curated_source="risk.carrier.CARRIER_VARIANTS"),
        payload=SmallVariantPayload(rsid="rs1800562", allele_count=2))
    r = resolve_economic_pathway(f, mendelian_spec(HFE_C282Y_HOMOZYGOUS),
                                 context=EMPTY_CONTEXT,
                                 evaluating_route=PathwayOwner.CARRIER)
    assert r.realization is ValueRealizationState.CURRENTLY_ACTIONABLE
    assert r.carries_present_value
    assert r.present_value_nmb == pytest.approx(HFE_NMB)   # 7,545.95 now; 6,625.00 at WTP $100,000


def test_hfe_weaker_factors_are_declared_not_buried():
    """Three of four factors are genotype- or condition-specific; the
    remaining two weaknesses must be stated."""
    assert len(HFE_C282Y_HOMOZYGOUS.weaker_factors) == 2
    joined = " ".join(HFE_C282Y_HOMOZYGOUS.weaker_factors)
    assert "generic" in joined and "cancer-screening" in joined
    d = decomposition(HFE_C282Y_HOMOZYGOUS)
    # the figure is checkable by hand from its parts
    assert d["qaly_monetized"] + d["net_cost_saving"] == pytest.approx(d["nmb"])


def test_carrier_findings_adapt_into_the_gateway():
    """The carrier production route reaches the same gateway."""
    import pandas as pd
    from risk.carrier import CARRIER_VARIANTS, analyze_carriers
    row = next(r for r in CARRIER_VARIANTS if r["rsid"] == "rs1800562")
    alt = str(row["pathogenic_allele"])
    cr = analyze_carriers(pd.DataFrame({"genotype": [alt * 2]},
                                       index=["rs1800562"]))
    findings = from_carrier_result(cr)
    hfe = [f for f in findings if f.gene == "HFE"]
    assert hfe
    r = resolve_economic_pathway(hfe[0],
                                 mendelian_spec(HFE_C282Y_HOMOZYGOUS),
                                 evaluating_route=PathwayOwner.CARRIER)
    assert r.carries_present_value
    assert r.source_route == "risk.carrier.CARRIER_VARIANTS", (
        "source provenance must survive the adaptation")


# ── 35-37. a hypothetical context cannot leak into a real total ────────────
def _hfe_finding() -> ResolvedGenomicFinding:
    return ResolvedGenomicFinding(
        "small:HFE:p.C282Y", Modality.SMALL_VARIANT, gene="HFE",
        identity_status="identity_verified",
        evidence_status=EvidenceStatus.POSITIVE,
        provenance=Provenance(curated_source="risk.carrier.CARRIER_VARIANTS"),
        payload=SmallVariantPayload(rsid="rs1800562", allele_count=2))


def _scenario_ctx(*drugs: str) -> ClinicalUseContext:
    return ClinicalUseContext(
        medications=tuple(MedicationExposure(d, contemplated=Tristate.YES)
                          for d in drugs),
        is_scenario=True, context_source="test scenario")


@pytest.mark.parametrize("gene", ["CYP2C19", "TPMT", "DPYD"])
def test_a_scenario_context_cannot_book_present_value(gene):
    """The obvious way to exercise a conditional pathway is to assert every
    trigger at once. That figure must not be bookable."""
    pathway = PATHWAYS_BY_GENE[gene][0]
    r = resolve_economic_pathway(_pgx_finding(gene), pgx_spec(pathway),
                                 context=_scenario_ctx(pathway.drug),
                                 evaluating_route=PathwayOwner.PGX)
    assert r.realization is ValueRealizationState.SCENARIO_ONLY
    assert not r.carries_present_value
    assert r.present_value_nmb is None
    assert r.nmb is not None and r.nmb != 0, (
        "the figure is still computed and reported")


def test_a_scenario_context_does_not_price_an_unmeasured_effect():
    pathway = PATHWAYS_BY_GENE["NUDT15"][0]
    r = resolve_economic_pathway(_pgx_finding("NUDT15"), pgx_spec(pathway),
                                 context=_scenario_ctx(pathway.drug),
                                 evaluating_route=PathwayOwner.PGX)
    assert not r.carries_present_value
    assert r.present_value_nmb is None


def test_a_scenario_context_still_suppresses_a_duplicate_benefit():
    """REGRESSION. Claim bookkeeping once keyed on `carries_present_value`,
    so the moment a shared benefit stopped being bookable, TPMT and NUDT15
    both reported the same thiopurine-dosing payoff."""
    import dataclasses
    tpmt, nudt15 = PATHWAYS_BY_GENE["TPMT"][0], PATHWAYS_BY_GENE["NUDT15"][0]
    assert tpmt.economic_benefit_id == nudt15.economic_benefit_id
    # NUDT15's own pathway is refused on its unmeasured effect before the
    # duplicate rule; supposing the effect measured exercises the rule.
    nudt15 = dataclasses.replace(
        nudt15, parameter_fit=ParameterFit.GENOTYPE_SPECIFIC)
    out = resolve_all(
        [(_pgx_finding("TPMT"), pgx_spec(tpmt)),
         (_pgx_finding("NUDT15"), pgx_spec(nudt15))],
        context=_scenario_ctx(tpmt.drug, nudt15.drug),
        evaluating_route=PathwayOwner.PGX)
    assert sum(1 for r in out
               if r.eligibility_status is EconStatus.ECON_DUPLICATE_PATHWAY) == 1
    assert sum(1 for r in out if r.claims_benefit) == 1


def test_an_unconditional_pathway_is_also_scenario_only_under_a_scenario():
    """HFE needs no medication, but a run whose premise is hypothetical
    reports no bookable total at all -- the safe direction."""
    r = resolve_economic_pathway(
        _hfe_finding(), mendelian_spec(HFE_C282Y_HOMOZYGOUS),
        context=_scenario_ctx("clopidogrel"),
        evaluating_route=PathwayOwner.CARRIER)
    assert r.realization is ValueRealizationState.SCENARIO_ONLY
    assert not r.carries_present_value
    assert total_present_value([r])["present_value_nmb"] == 0


def test_resolve_all_defaults_to_each_pathways_own_owning_route():
    """REGRESSION. The frontier used to sweep once per route and append, so a
    carrier-owned pathway came back twice -- ownership-rejected by the PGx
    pass, valued by the carrier pass -- inflating counts and splitting the
    claim set. One call, each spec judged by its own owner."""
    pairs = [(_pgx_finding("CYP2C19"), pgx_spec(PATHWAYS_BY_GENE["CYP2C19"][0])),
             (_hfe_finding(), mendelian_spec(HFE_C282Y_HOMOZYGOUS))]
    out = resolve_all(pairs, context=_drug_ctx("clopidogrel"))
    assert len(out) == 2, "nothing is resolved twice"
    assert all(r.carries_present_value for r in out), (
        "each pathway is judged by the route that owns it, so neither is "
        "rejected for ownership")
    # clopidogrel's payoff (negative since 2026-10-14; $6,250 before) plus HFE's
    p = PATHWAYS_BY_GENE["CYP2C19"][0]
    clop = ((p.qaly_intervention - p.qaly_comparator) * WTP
            - (p.cost_intervention - p.cost_comparator))
    assert total_present_value(out)["present_value_nmb"] == pytest.approx(
        clop + HFE_NMB, abs=0.01)


def test_an_explicit_route_still_asks_the_narrower_ownership_question():
    out = resolve_all([(_hfe_finding(), mendelian_spec(HFE_C282Y_HOMOZYGOUS))],
                      context=EMPTY_CONTEXT, evaluating_route=PathwayOwner.PGX)
    assert not out[0].carries_present_value
