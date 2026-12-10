# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Genome x bloodwork: state resolution, realization, and attribution.

Synthetic laboratory values throughout. No personal bloodwork or genome is
read by any test in this file.
"""
from __future__ import annotations

from datetime import date

import pytest

from core.clinical_measurement import (STALE_AFTER_DAYS, MeasurementSet,
                                       measurement_from_lab_value,
                                       measurement_set_from_labs,
                                       measurement_set_from_series)
from core.clinical_state import (Actionability, ClinicalState, ParameterFit,
                                 PathwayOwner)
from core.genome_phenotype import (APOB_LIPID, ExpressionState, G6PD_ENZYME,
                                   HEMOGLOBINOPATHY_CBC, HFE_IRON)
from core.genomic_finding import (EvidenceStatus, Modality, Provenance,
                                  ResolvedGenomicFinding, SmallVariantPayload)
from core.phenotype_evidence import PhenotypeState
from core.use_context import (EMPTY_CONTEXT, ClinicalUseContext,
                              MedicationExposure, Tristate)
from econ.gateway import (ContextRequirement, PathwaySpec, resolve_all,
                          resolve_economic_pathway, total_present_value)
from econ.hfe_iron_pathways import (BENEFIT_ID, HFE_MODEL, surveillance_spec,
                                    treatment_spec)
from econ.incremental_information import (AttributionFactor,
                                          IncrementalAttribution,
                                          IncrementalInformationRole,
                                          attribution_totals)
from econ.lipid_pathways import LIPID_BENEFIT_ID, apob_lipid_spec
from econ.mendelian_pathways import HFE_C282Y_HOMOZYGOUS
from econ.mendelian_pathways import spec_for as mendelian_spec
from econ.pathway import EconStatus
from econ.pgx_pathways import PATHWAYS_BY_GENE
from econ.pgx_pathways import spec_for as pgx_spec
from econ.value_mechanism import ValueRealizationState
from pgx.state import resolve_pgx_state

OVERLOAD = {"ferritin": 640, "iron": 165, "tibc": 300}
NORMAL_IRON = {"ferritin": 120, "iron": 90, "tibc": 330}
TODAY = "2026-06-01"
AS_OF = date(2026, 6, 15)


def _hfe_finding() -> ResolvedGenomicFinding:
    return ResolvedGenomicFinding(
        "small:HFE:p.C282Y", Modality.SMALL_VARIANT, gene="HFE",
        identity_status="identity_verified",
        evidence_status=EvidenceStatus.POSITIVE,
        provenance=Provenance(curated_source="risk.carrier.CARRIER_VARIANTS"),
        payload=SmallVariantPayload(rsid="rs1800562", allele_count=2))


def _apob_finding() -> ResolvedGenomicFinding:
    return ResolvedGenomicFinding(
        "small:APOB:p.R3527Q", Modality.SMALL_VARIANT, gene="APOB",
        identity_status="identity_verified",
        evidence_status=EvidenceStatus.POSITIVE,
        provenance=Provenance(curated_source="synthetic:test"),
        payload=SmallVariantPayload(rsid="rs5742904", allele_count=1))


def _ctx(labs: dict, *, ts: str | None = TODAY, sex: str = "M",
         **kw) -> ClinicalUseContext:
    ms = (measurement_set_from_labs(labs, sex=sex, timestamp=ts)
          if labs else MeasurementSet(sex=sex))
    return ClinicalUseContext(sex=sex, measurements=ms, **kw)


# ── 1. the existing implementation is used, not duplicated ────────────────
def test_the_existing_bloodwork_catalog_is_the_only_range_authority():
    """No second reference range exists. The canonical measurement reads the
    same catalog the rendered report reads."""
    from wellness.bloodwork import _BM_BY_ID, classify_clinical

    m = measurement_from_lab_value("ferritin", 640, timestamp=TODAY)
    assert m.interpret("M").status == classify_clinical(
        640, _BM_BY_ID["ferritin"], "M")
    # and the sex-specific range really is the catalog's
    i = m.interpret("F")
    assert (i.reference_low, i.reference_high) == \
        _BM_BY_ID["ferritin"]["sex"]["F"]["clinical"]


def test_derived_markers_come_from_the_existing_computation():
    """Transferrin saturation is computed by `compute_derived_markers`, not
    reimplemented -- so there is one definition of iron/TIBC."""
    ms = measurement_set_from_labs({"iron": 165, "tibc": 300},
                                   sex="M", timestamp=TODAY)
    tsat = ms.latest("transferrin_sat")
    assert tsat is not None, "the derived marker must resolve"
    assert tsat.value == pytest.approx(55.0, abs=0.1)


# ── 2. missing is not normal ──────────────────────────────────────────────
def test_a_missing_lab_is_not_a_normal_lab():
    """The invariant. C282Y/C282Y with no ferritin means the biochemical
    state is unresolved, not that there is no iron overload."""
    r = HFE_IRON.resolve(MeasurementSet(sex="M"), sex="M")
    assert r.phenotype.state is PhenotypeState.MISSING
    assert r.phenotype.state is not PhenotypeState.BIOCHEMICALLY_NORMAL
    assert r.expression is ExpressionState.UNRESOLVED
    assert r.expression is not ExpressionState.NOT_EXPRESSING
    assert not r.supports_treatment_pathway


def test_a_partial_panel_is_unresolved_not_normal():
    r = HFE_IRON.resolve(
        measurement_set_from_labs({"ferritin": 640}, sex="M", timestamp=TODAY),
        sex="M")
    assert r.phenotype.state is PhenotypeState.INSUFFICIENT
    assert r.expression is ExpressionState.UNRESOLVED


# ── 3-4. the HFE state ladder ─────────────────────────────────────────────
@pytest.mark.parametrize("labs,expected", [
    ({}, ExpressionState.UNRESOLVED),
    (NORMAL_IRON, ExpressionState.NOT_EXPRESSING),
    (OVERLOAD, ExpressionState.EXPRESSING),
    ({**OVERLOAD, "alt": 95}, ExpressionState.ORGAN_INVOLVEMENT_SUSPECTED),
])
def test_iron_indices_move_the_hfe_state(labs, expected):
    ms = (measurement_set_from_labs(labs, sex="M", timestamp=TODAY)
          if labs else MeasurementSet(sex="M"))
    assert HFE_IRON.resolve(ms, sex="M").expression is expected


def test_the_genotype_alone_does_not_imply_biochemical_disease():
    """Penetrance is not a diagnosis. With no labs the treatment arm is
    conditional and books nothing."""
    r = resolve_economic_pathway(_hfe_finding(), treatment_spec(),
                                 context=_ctx({}),
                                 evaluating_route=PathwayOwner.CARRIER)
    assert r.eligibility_status is EconStatus.ECON_CONDITIONAL
    assert r.realization is ValueRealizationState.CONDITIONAL_ON_PHENOTYPE
    assert not r.carries_present_value


def test_normal_labs_do_not_negate_the_genotype():
    """A normal ferritin resolves expression, not the genotype. The pathway
    stays conditional rather than being refused as absent."""
    r = resolve_economic_pathway(_hfe_finding(), treatment_spec(),
                                 context=_ctx(NORMAL_IRON),
                                 evaluating_route=PathwayOwner.CARRIER)
    assert r.realization is ValueRealizationState.CONDITIONAL_ON_PHENOTYPE
    assert r.eligibility_status is not EconStatus.ECON_NO_FINDING_TO_VALUE
    assert "surveillance" in r.exclusion_reason
    assert not HFE_IRON.requirement.normal_result_negates_genotype


# ── 5. abnormal labs change the realization state ─────────────────────────
def test_confirmatory_labs_convert_conditional_into_currently_actionable():
    """The Phase G requirement: bloodwork moves the REALIZATION state, not
    just a multiplier."""
    before = resolve_economic_pathway(_hfe_finding(), treatment_spec(),
                                      context=_ctx({}),
                                      evaluating_route=PathwayOwner.CARRIER)
    after = resolve_economic_pathway(_hfe_finding(), treatment_spec(),
                                     context=_ctx(OVERLOAD),
                                     evaluating_route=PathwayOwner.CARRIER)
    assert before.realization is ValueRealizationState.CONDITIONAL_ON_PHENOTYPE
    assert after.realization is ValueRealizationState.CURRENTLY_ACTIONABLE
    assert after.expression_state == "expressing"


def test_a_confirmed_state_still_books_nothing_while_parameters_are_unsourced():
    """State resolution being defensible does not make the economics
    defensible.

    This assertion used to be `len(unresolved_parameters) >= 2`, which was a
    count standing in for the claim. Sourcing the surveillance cost and the
    combined penetrance endpoint dropped the count to 1 and broke the test
    without touching what it exists to protect. The count was scaffolding: a
    fact about the evidence base on the day it was written, not an invariant.

    What must hold is the refusal itself, and the reason for it. The
    two-rung penetrance ladder is what `point_estimate` gates on, and it is
    still unsourced -- Allen 2008 measures the combined endpoint, not the
    decomposition, and that endpoint has no point value because sex moves it
    by a factor of 24. So nothing is booked, and it is not booked because a
    required probability is genuinely missing rather than because a counter
    happened to be above a threshold.
    """
    r = resolve_economic_pathway(_hfe_finding(), treatment_spec(),
                                 context=_ctx(OVERLOAD),
                                 evaluating_route=PathwayOwner.CARRIER)
    assert not r.carries_present_value
    assert r.nmb is None
    assert HFE_MODEL.point_estimate() is None
    # No assertion on `unresolved_parameters`: sourcing the phlebotomy unit price (CMS CPT 99195, 2026) resolved the last one, and the count
    # was always scaffolding. The refusal's cause is the decomposition below, which is still missing.
    assert HFE_MODEL.ladder.clinical_absolute is None, (
        "point_estimate gates on the decomposition; if that ever resolves, "
        "this test is asserting a refusal that no longer has a cause")


# ── 6. one benefit, not two ───────────────────────────────────────────────
def test_genome_and_lab_evidence_create_one_benefit_not_two():
    """Surveillance, treatment and the superseded legacy model are three
    descriptions of one management decision."""
    ids = {surveillance_spec().economic_benefit_id,
           treatment_spec().economic_benefit_id,
           mendelian_spec(HFE_C282Y_HOMOZYGOUS).economic_benefit_id}
    assert ids == {BENEFIT_ID}


def test_the_legacy_hfe_model_cannot_book_alongside_the_new_arms():
    """REGRESSION GUARD. The replacement arms were first written with a new
    benefit id, which would NOT have collided with the legacy pathway -- so
    an analysis holding both would have booked iron-overload management
    twice."""
    f = _hfe_finding()
    out = resolve_all([(f, mendelian_spec(HFE_C282Y_HOMOZYGOUS)),
                       (f, surveillance_spec()),
                       (f, treatment_spec())],
                      context=_ctx(OVERLOAD))
    assert sum(1 for r in out if r.claims_benefit) <= 1
    booked = [r for r in out if r.carries_present_value]
    assert len(booked) <= 1, "one management decision, at most one benefit"


# ── 7. a lab-decided management change is not the genome's ────────────────
def test_a_lab_decisive_pathway_attributes_nothing_to_the_genome():
    """An LDL of 230 indicates a statin without any genomic result."""
    r = resolve_economic_pathway(_apob_finding(), apob_lipid_spec(),
                                 context=_ctx({"ldl": 230, "apob": 150}),
                                 evaluating_route=PathwayOwner.CLINICAL_VARIANTS)
    assert r.attribution is not None
    assert r.attribution.role is IncrementalInformationRole.LAB_DECISIVE
    assert r.genomic_incremental_nmb is None
    assert "lab_decisive" in r.attribution.unresolved_reason


def test_lab_decisive_returns_none_rather_than_zero():
    """None and 0.0 must not print the same: one says the genome added
    nothing, the other says we have not worked it out."""
    a = IncrementalAttribution(IncrementalInformationRole.LAB_DECISIVE,
                               50_000.0, 0.9, "sourced", True)
    assert a.genomic_incremental_nmb is None
    assert a.total_pathway_nmb == 50_000.0


# ── 8. earlier care can carry incremental value ───────────────────────────
def test_genomic_information_that_acts_earlier_can_carry_incremental_value():
    """The mechanism works when the counterfactual is sourced. No pathway
    currently has one, which is why every real figure is unresolved."""
    a = IncrementalAttribution(
        IncrementalInformationRole.GENOME_DECISIVE,
        total_pathway_nmb=20_000.0,
        counterfactual_detection_probability=0.15,
        counterfactual_source="synthetic test source",
        counterfactual_is_sourced=True, lead_time_years=12.0)
    assert a.genomic_incremental_nmb == pytest.approx(17_000.0)
    assert a.is_resolved
    assert a.genomic_incremental_nmb < a.total_pathway_nmb, (
        "the genome's share is never the whole of the management value")


def test_an_unsourced_counterfactual_leaves_incremental_value_unresolved():
    a = IncrementalAttribution(IncrementalInformationRole.GENOME_DECISIVE,
                               20_000.0, 0.15, "hand-waving", False)
    assert a.genomic_incremental_nmb is None
    assert "not sourced" in a.unresolved_reason


# ── 9. stale labs ─────────────────────────────────────────────────────────
def test_stale_labs_do_not_silently_count_as_current():
    old = date(AS_OF.year - 3, 1, 1).isoformat()
    ms = measurement_set_from_labs(OVERLOAD, sex="M", timestamp=old)
    r = HFE_IRON.resolve(ms, sex="M", as_of=AS_OF)
    assert r.phenotype.state is PhenotypeState.STALE
    assert r.expression is ExpressionState.UNRESOLVED
    assert not r.supports_treatment_pathway


def test_an_undated_value_is_never_treated_as_current():
    """The common input shape: a bloodwork snapshot carries no date at all."""
    ms = measurement_set_from_labs(OVERLOAD, sex="M", timestamp=None)
    r = HFE_IRON.resolve(ms, sex="M")
    assert r.phenotype.state is PhenotypeState.INSUFFICIENT
    assert r.expression is ExpressionState.UNRESOLVED


def test_the_staleness_window_is_a_named_policy():
    assert STALE_AFTER_DAYS == 365
    m = measurement_from_lab_value("ferritin", 640,
                                   timestamp="2024-01-01")
    assert m.is_stale(AS_OF) is True
    assert m.age_in_days(AS_OF) > STALE_AFTER_DAYS


# ── 10. repeated measurements ─────────────────────────────────────────────
def test_repeated_measurements_are_kept_and_not_averaged():
    ms = MeasurementSet((
        measurement_from_lab_value("ferritin", 200, timestamp="2024-06-01"),
        measurement_from_lab_value("ferritin", 420, timestamp="2025-06-01"),
        measurement_from_lab_value("ferritin", 640, timestamp="2026-06-01"),
    ), sex="M")
    assert len(ms.all_of("ferritin")) == 3
    assert ms.latest("ferritin").value == 640, "the latest, not the mean"
    assert ms.trend("ferritin") == "rising"
    assert [m.value for m in ms.all_of("ferritin")] == [200.0, 420.0, 640.0]


def test_the_latest_measurement_decides_and_the_series_survives():
    """Serial panels, through the same `history` shape the existing feature
    already accepts -- so each timepoint gets its derived transferrin
    saturation computed by the catalog rather than silently missing."""
    ms = measurement_set_from_series([
        {"date": "2024-06-01", **OVERLOAD},
        {"date": "2026-06-01", **NORMAL_IRON},
    ], sex="M")
    r = HFE_IRON.resolve(ms, sex="M", as_of=AS_OF)
    assert r.expression is ExpressionState.NOT_EXPRESSING, (
        "a resolved recent panel decides, even though an older value was high")
    assert ms.trend("ferritin") == "falling"


# ── 11. APOB + LDL is one decision ────────────────────────────────────────
def test_apob_and_ldl_do_not_double_count_one_lipid_decision():
    """The benefit id names the DECISION, so the variant and the lipid
    measurement collapse onto one benefit rather than accumulating two."""
    assert "ldl_lowering_management" in LIPID_BENEFIT_ID
    f = _apob_finding()
    spec = apob_lipid_spec()
    out = resolve_all([(f, spec), (f, spec)],
                      context=_ctx({"ldl": 230, "apob": 150}))
    assert sum(1 for r in out if r.carries_present_value) == 0
    assert len({spec.economic_benefit_id}) == 1


# ── 12. route ownership survives the lab layer ────────────────────────────
def test_the_lab_layer_does_not_let_a_foreign_route_claim_a_pathway():
    r = resolve_economic_pathway(_apob_finding(), apob_lipid_spec(),
                                 context=_ctx({"ldl": 230}),
                                 evaluating_route=PathwayOwner.PGX)
    assert r.eligibility_status is EconStatus.ECON_DUPLICATE_PATHWAY
    assert not r.carries_present_value


def test_an_unsupported_phenotype_pathway_is_declared_not_approximated():
    """G6PD enzyme activity is not in the biomarker catalog, so the pathway
    is declared unsupported rather than proxied from hemoglobin."""
    assert not G6PD_ENZYME.supported
    assert "not in the biomarker catalog" in G6PD_ENZYME.unsupported_reason
    r = G6PD_ENZYME.resolve(MeasurementSet())
    assert r.expression is ExpressionState.NOT_APPLICABLE
    assert not r.supports_treatment_pathway


def test_the_hemoglobinopathy_pathway_declares_its_missing_markers():
    """MCV is present; hemolysis markers are not. The limit is written down
    rather than worked around."""
    assert "NO hemolysis markers" in HEMOGLOBINOPATHY_CBC.requirement.rationale
    ms = measurement_set_from_labs({"mcv": 70, "hemoglobin": 11},
                                   sex="M", timestamp=TODAY)
    assert HEMOGLOBINOPATHY_CBC.resolve(ms, sex="M").expression is \
        ExpressionState.EXPRESSING


# ── 13. scenario-only cannot enter a total ────────────────────────────────
def test_scenario_only_value_cannot_enter_a_present_value_total():
    ctx = _ctx(OVERLOAD, is_scenario=True)
    r = resolve_economic_pathway(_hfe_finding(), treatment_spec(),
                                 context=ctx,
                                 evaluating_route=PathwayOwner.CARRIER)
    assert not r.carries_present_value
    assert total_present_value([r])["present_value_nmb"] == 0


def _bookable_phenotype_spec() -> PathwaySpec:
    """A fully parameterized phenotype-gated pathway.

    Needed because every REAL phenotype pathway currently refuses at
    parameter fit, so "a scenario lab panel cannot book value" would pass
    against them for the wrong reason -- nothing books either way. This spec
    books when the labs confirm expression, which makes the scenario case a
    real test.
    """
    return PathwaySpec(
        clinical_pathway_id="pathway:test:phenotype_gated",
        economic_benefit_id="benefit:test:phenotype_gated",
        owner=PathwayOwner.CARRIER,
        clinical_state=ClinicalState.RECESSIVE_AFFECTED,
        actionability=Actionability.GUIDELINE_INDICATED,
        parameter_fit=ParameterFit.GENOTYPE_SPECIFIC,
        parameter_set="synthetic:test",
        phenotype_spec=HFE_IRON, requires_expression=True,
        cost_intervention=1_000.0, cost_comparator=5_000.0,
        qaly_intervention=0.9, qaly_comparator=0.8)


def test_confirmed_expression_books_value_when_parameters_exist():
    """Control for the scenario test below: with the labs confirming
    expression and parameters present, this pathway does book."""
    r = resolve_economic_pathway(_hfe_finding(), _bookable_phenotype_spec(),
                                 context=_ctx(OVERLOAD),
                                 evaluating_route=PathwayOwner.CARRIER)
    assert r.expression_state == "expressing"
    assert r.carries_present_value
    assert r.present_value_nmb and r.present_value_nmb > 0


def test_a_scenario_lab_panel_cannot_book_a_phenotype_confirmed_pathway():
    """A HYPOTHETICAL ferritin is not a ferritin.

    The phenotype gate must not launder a scenario into a live circumstance:
    expression still reads as confirmed, and the value is still unbookable.
    """
    r = resolve_economic_pathway(
        _hfe_finding(), _bookable_phenotype_spec(),
        context=_ctx(OVERLOAD, is_scenario=True),
        evaluating_route=PathwayOwner.CARRIER)
    assert r.expression_state == "expressing", (
        "the arithmetic still runs and the state still reports")
    assert r.realization is ValueRealizationState.SCENARIO_ONLY
    assert not r.carries_present_value
    assert r.present_value_nmb is None
    assert total_present_value([r])["present_value_nmb"] == 0


def test_a_scenario_context_does_not_override_the_phenotype_gate():
    """Scenario-ness changes bookability, not what the labs say. A scenario
    context with NO labs is still phenotype-unresolved."""
    r = resolve_economic_pathway(
        _hfe_finding(), _bookable_phenotype_spec(),
        context=_ctx({}, is_scenario=True),
        evaluating_route=PathwayOwner.CARRIER)
    assert r.expression_state == "unresolved"
    assert r.eligibility_status is EconStatus.ECON_CONDITIONAL
    assert not r.carries_present_value


# ── 14. the two quantities stay separate ──────────────────────────────────
def test_total_management_value_and_incremental_genomic_value_stay_separate():
    t = total_present_value([])
    assert "total_management_nmb" in t
    assert "genomic_incremental_nmb" in t
    combined = [k for k in t
                if "total" in k and "incremental" in k]
    assert not combined, f"no key may contain both quantities: {combined}"


def test_attribution_totals_never_sum_the_two_quantities():
    items = [
        IncrementalAttribution(IncrementalInformationRole.GENOME_DECISIVE,
                               10_000.0, 0.2, "src", True),
        IncrementalAttribution(IncrementalInformationRole.LAB_DECISIVE,
                               50_000.0, 0.95, "src", True),
    ]
    t = attribution_totals(items)
    assert t["total_management_nmb"] == 60_000.0
    assert t["genomic_incremental_nmb"] == pytest.approx(8_000.0)
    assert t["n_incremental_unresolved"] == 1
    assert t["total_management_nmb"] != t["genomic_incremental_nmb"]


def test_an_attribution_factor_must_be_a_fraction():
    with pytest.raises(ValueError):
        AttributionFactor("bad", 1.4, "src")


# ── 15. PGx medication context remains mandatory ──────────────────────────
@pytest.mark.parametrize("gene", ["CYP2C19", "TPMT", "NUDT15", "DPYD"])
def test_labs_do_not_bypass_the_medication_requirement(gene):
    """Bloodwork may matter for monitoring, and it is not a prescription."""
    pathway = PATHWAYS_BY_GENE[gene][0]
    r = resolve_economic_pathway(
        resolve_pgx_state(gene, diplotype="*2/*2",
                          phenotype="Poor Metabolizer (PM)",
                          callset="synthetic").finding,
        pgx_spec(pathway),
        context=_ctx({**OVERLOAD, "alt": 88, "ldl": 230}),
        evaluating_route=PathwayOwner.PGX)
    assert r.eligibility_status is EconStatus.ECON_CONDITIONAL
    assert r.realization is ValueRealizationState.CONDITIONAL_ON_MEDICATION
    assert not r.carries_present_value


def test_a_pgx_pathway_needs_no_phenotype_and_is_not_blocked_by_its_absence():
    """Demanding labs where they add nothing would manufacture a blocker."""
    pathway = PATHWAYS_BY_GENE["CYP2C19"][0]
    r = resolve_economic_pathway(
        resolve_pgx_state("CYP2C19", diplotype="*2/*2",
                          phenotype="Poor Metabolizer (PM)",
                          callset="synthetic").finding,
        pgx_spec(pathway),
        context=ClinicalUseContext(
            medications=(MedicationExposure(pathway.drug,
                                            contemplated=Tristate.YES),)),
        evaluating_route=PathwayOwner.PGX)
    assert r.phenotype_state == "not_required"
    assert r.carries_present_value
