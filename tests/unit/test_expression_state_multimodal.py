# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Bloodwork changes value: the lab modality, resolved not decorated.

THE DEFECT THIS CLOSES. `tools/hfe_state_demo.py` demonstrated the core
thesis -- one genotype, four bloodwork states, four economic answers -- with
four hand-written dictionaries. Nothing read a measurement. A repo-wide grep
for `hfe_state_demo` returns only its own usage docstring, so no production
path could reach it, and the demo's declared clinical states could drift from
anything the engine actually computes.

It also carried a SECOND benefit id for the HFE action
(`benefit:hfe:iron_overload` against the canonical
`benefit:hfe_hh1_management`). Dedup in this repo is exact string equality on
a tuple containing that id, so two spellings share no bucket and both survive.
"""
from __future__ import annotations

from core.clinical_measurement import (MeasurementSet,
                                       measurement_from_lab_value)
from core.clinical_state_context import (ClinicalStateContext, Diagnosis,
                                         DiagnosisStatus, TemporalContext)
from econ.expression_state import (HFE_SPEC, ExpressionMarker, ExpressionSpec,
                                   ExpressionState, resolve_expression)

_TODAY = "2026-09-11"


def _ctx(**changes) -> ClinicalStateContext:
    base = ClinicalStateContext(
        sample_id="SYN", age_years=48.0, sex="M", is_scenario=True,
        temporal=TemporalContext(analysis_date=_TODAY))
    return base.with_modality(**changes) if changes else base


def _iron(when: str = "2026-06-01", **markers) -> MeasurementSet:
    return MeasurementSet(
        tuple(measurement_from_lab_value(k, v, timestamp=when)
              for k, v in markers.items()), sex="M")


# ── the four states, from measurements ───────────────────────────────────

def test_genotype_with_no_labs_is_unresolved_not_reassuring() -> None:
    """THE CENTRAL INVARIANT. A missing ferritin is not a normal ferritin."""
    r = resolve_expression(HFE_SPEC, _ctx())
    assert r.state is ExpressionState.GENOTYPE_ONLY_UNRESOLVED
    assert r.state is not ExpressionState.NOT_CURRENTLY_EXPRESSING
    assert r.markers_measured == ()
    assert set(r.resolving_test) == {"ferritin", "transferrin_sat"}


def test_normal_iron_studies_mean_not_currently_expressing() -> None:
    r = resolve_expression(HFE_SPEC, _ctx(
        labs=_iron(ferritin=120.0, transferrin_sat=28.0)))
    assert r.state is ExpressionState.NOT_CURRENTLY_EXPRESSING
    assert r.markers_abnormal == () and r.resolving_test == ()


def test_elevated_iron_studies_mean_biochemical_expression() -> None:
    r = resolve_expression(HFE_SPEC, _ctx(
        labs=_iron(ferritin=920.0, transferrin_sat=71.0)))
    assert r.state is ExpressionState.BIOCHEMICAL_EXPRESSION
    assert "ferritin" in r.markers_abnormal


def test_organ_evidence_outranks_normal_biochemistry() -> None:
    """A TREATED patient has normal iron studies and established cirrhosis.
    Reading the markers alone would call that 'not expressing'."""
    r = resolve_expression(HFE_SPEC, _ctx(
        labs=_iron(ferritin=210.0, transferrin_sat=33.0),
        diagnoses=(Diagnosis("hepatic cirrhosis", DiagnosisStatus.ACTIVE),)))
    assert r.state is ExpressionState.ORGAN_INVOLVEMENT
    assert r.markers_abnormal == (), "the labs really are normal"
    assert r.organ_evidence == ("hepatic cirrhosis",)


# ── the invariants that make it one pathway ──────────────────────────────

def test_all_four_states_share_one_benefit_id() -> None:
    ctxs = [_ctx(),
            _ctx(labs=_iron(ferritin=120.0, transferrin_sat=28.0)),
            _ctx(labs=_iron(ferritin=920.0, transferrin_sat=71.0)),
            _ctx(labs=_iron(ferritin=210.0, transferrin_sat=33.0),
                 diagnoses=(Diagnosis("hepatic cirrhosis",
                                      DiagnosisStatus.ACTIVE),))]
    rs = [resolve_expression(HFE_SPEC, c) for c in ctxs]
    assert {r.benefit_id for r in rs} == {"benefit:hfe_hh1_management"}
    assert len({r.state for r in rs}) == 4, "mutually exclusive states"


def test_the_demo_uses_the_canonical_benefit_id() -> None:
    """The second spelling would have shared no dedup bucket with the first."""
    import econ.hfe_iron_pathways as hfe
    import tools.hfe_state_demo as demo
    assert demo.BENEFIT_ID == hfe.BENEFIT_ID


def test_the_demo_resolves_its_states_rather_than_asserting_them() -> None:
    """Section 5's requirement: production consumes ClinicalStateContext.labs
    rather than a demo-specific side channel."""
    import tools.hfe_state_demo as demo
    assert set(demo.RESOLUTIONS) == {"A", "B", "C", "D"}
    assert [demo.RESOLUTIONS[k].state for k in "ABCD"] == [
        ExpressionState.GENOTYPE_ONLY_UNRESOLVED,
        ExpressionState.NOT_CURRENTLY_EXPRESSING,
        ExpressionState.BIOCHEMICAL_EXPRESSION,
        ExpressionState.ORGAN_INVOLVEMENT]
    # The four contexts differ in labs/diagnoses ALONE.
    assert len({(c.age_years, c.sex, c.genomic_findings)
                for c in demo.CONTEXTS.values()}) == 1


def test_normal_labs_reduce_the_genomic_value_they_resolve() -> None:
    """MORE DATA MUST BE ABLE TO REDUCE VALUE. Resolving expression to
    'normal' moves the pathway off the treatment case onto option value."""
    import tools.hfe_state_demo as demo
    states = {d["state"][0]: d for d in demo.STATES}
    treating = states["C"]["attribution"].genomic_incremental_nmb
    not_expressing = states["B"]["attribution"].genomic_incremental_nmb
    assert treating.established and not not_expressing.established


def test_severity_is_not_genomic_value() -> None:
    """C -> D: the disease gets WORSE and the genome is worth LESS, because
    usual care finds symptomatic organ disease anyway."""
    import tools.hfe_state_demo as demo
    states = {d["state"][0]: d for d in demo.STATES}
    c = states["C"]["attribution"].genomic_incremental_nmb
    d = states["D"]["attribution"].genomic_incremental_nmb
    assert c.established and d.established
    assert d.value < c.value


# ── unknown, stale and partial are each their own thing ──────────────────

def test_a_partially_measured_panel_is_unresolved_not_normal() -> None:
    """ferritin is `required`; a normal TSAT alone answers nothing."""
    r = resolve_expression(HFE_SPEC, _ctx(labs=_iron(transferrin_sat=28.0)))
    assert r.state is ExpressionState.GENOTYPE_ONLY_UNRESOLVED
    assert r.markers_missing == ("ferritin",)
    assert "required marker" in r.reason


def test_a_stale_normal_resolves_but_says_it_is_old() -> None:
    r = resolve_expression(HFE_SPEC, _ctx(
        labs=_iron("2019-01-01", ferritin=120.0, transferrin_sat=28.0)))
    assert r.state is ExpressionState.NOT_CURRENTLY_EXPRESSING
    assert set(r.markers_stale) == {"ferritin", "transferrin_sat"}
    assert "STALE" in r.reason


def test_staleness_is_measured_against_the_declared_analysis_date() -> None:
    """One blood draw must not be timeless: the SAME labs read at two
    analysis dates give different staleness."""
    labs = _iron("2025-06-01", ferritin=120.0, transferrin_sat=28.0)
    fresh = resolve_expression(HFE_SPEC, _ctx(
        labs=labs, temporal=TemporalContext(analysis_date="2025-08-01")))
    aged = resolve_expression(HFE_SPEC, _ctx(
        labs=labs, temporal=TemporalContext(analysis_date="2027-08-01")))
    assert fresh.markers_stale == () and aged.markers_stale != ()
    assert fresh.state is aged.state, "staleness is not a state change"


def test_the_absent_genotype_makes_the_ladder_not_applicable() -> None:
    r = resolve_expression(HFE_SPEC, _ctx(), genotype_present=False)
    assert r.state is ExpressionState.NOT_APPLICABLE
    assert r.state is not ExpressionState.GENOTYPE_ONLY_UNRESOLVED


def test_only_the_unresolved_state_claims_a_test_would_help() -> None:
    assert ExpressionState.GENOTYPE_ONLY_UNRESOLVED.measurement_would_resolve
    for s in (ExpressionState.NOT_CURRENTLY_EXPRESSING,
              ExpressionState.BIOCHEMICAL_EXPRESSION,
              ExpressionState.ORGAN_INVOLVEMENT):
        assert not s.measurement_would_resolve


# ── the ladder is generic, not an HFE special case ───────────────────────

def test_a_low_direction_marker_is_not_scored_as_expression() -> None:
    """Alpha-1 antitrypsin deficiency expresses LOW. A ladder that only knew
    'abnormal' would score an iron-DEFICIENT C282Y homozygote as expressing.
    """
    low_spec = ExpressionSpec(
        pathway_id="pathway:test:low", benefit_id="benefit:test:low",
        genotype_label="synthetic low-direction genotype",
        markers=(ExpressionMarker("ferritin", "low", required=True),))
    high = resolve_expression(low_spec, _ctx(labs=_iron(ferritin=920.0)))
    low = resolve_expression(low_spec, _ctx(labs=_iron(ferritin=4.0)))
    assert high.state is ExpressionState.NOT_CURRENTLY_EXPRESSING
    assert low.state is ExpressionState.BIOCHEMICAL_EXPRESSION


# ── a workup is not a diagnosis ──────────────────────────────────────────

def test_a_suspected_organ_disease_does_not_promote_to_organ_involvement() -> None:
    """`known_to_care_system` includes SUSPECTED, which is right for the
    discovery counterfactual and wrong for the ladder: a differential
    diagnosis of cirrhosis must not move someone to the most severe rung."""
    labs = _iron(ferritin=210.0, transferrin_sat=33.0)
    got = {st: resolve_expression(HFE_SPEC, _ctx(
        labs=labs, diagnoses=(Diagnosis("hepatic cirrhosis", st),))).state
        for st in DiagnosisStatus}
    assert got[DiagnosisStatus.ACTIVE] is ExpressionState.ORGAN_INVOLVEMENT
    assert got[DiagnosisStatus.RESOLVED] is ExpressionState.ORGAN_INVOLVEMENT
    assert got[DiagnosisStatus.HISTORY] is ExpressionState.ORGAN_INVOLVEMENT
    for st in (DiagnosisStatus.SUSPECTED, DiagnosisStatus.RULED_OUT,
               DiagnosisStatus.UNKNOWN):
        assert got[st] is ExpressionState.NOT_CURRENTLY_EXPRESSING, st


def test_establishes_disease_is_narrower_than_known_to_care_system() -> None:
    """Two different questions that one property was answering."""
    s = DiagnosisStatus.SUSPECTED
    assert s.known_to_care_system is True, "usual care IS already looking"
    assert s.establishes_disease is False, "but nothing is established"
