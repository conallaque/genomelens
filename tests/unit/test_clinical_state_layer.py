# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Contract tests for the biology -> state -> actionability -> owner chain.

Each test pins a defect that was live, or an architectural property whose loss
would let one back. Nothing here asserts a dollar amount: this layer decides
eligibility, and economics is a separate phase.
"""
from __future__ import annotations

import pytest

from core.clinical_state import (Actionability, ClinicalState,
                                 GenotypeObservation, InheritanceMode,
                                 ParameterFit, PathwayOwner, PenetranceClass,
                                 Sex, SignificanceState,
                                 resolve_clinical_state)
from econ.pathway import EconEligibility, EconStatus
from risk.carrier import CARRIER_VARIANTS
from risk.carrier_clinical import (BIOLOGICAL_VARIANTS, CLINICAL_CONTEXTS,
                                   CONTEXTS_BY_VARIANT, RSID_TO_CANONICAL,
                                   resolve, resolve_all, resolve_sample)

HET = GenotypeObservation(allele_count=1, ploidy=2)
HOM = GenotypeObservation(allele_count=2, ploidy=2)


def _elig(finding, **kw):
    return EconEligibility(**{**finding.eligibility_kwargs(), **kw})


# ── 1. one biological variant, two disease rows, one declaration ───────────
def test_duplicate_variant_needs_one_intrinsic_declaration():
    """HFE H63D once appeared in two table rows under two spellings of one
    disease, and the duplicate has since been removed upstream.

    The intrinsic-declaration rule is unchanged and is what this still pins:
    biology is declared once. What changed is that the panel no longer carries
    a second row for the declaration to speak for -- the two rows differed
    only in "(mild)" against "(mild variant)" and emitted two identical
    carrier records from one dosage.
    """
    ctxs = CONTEXTS_BY_VARIANT["HFE:p.H63D"]
    assert len(ctxs) == 1, "one biology, one intrinsic declaration"

    rows = [v for v in CARRIER_VARIANTS
            if v.get("rsid") == "rs1799945" and v.get("variant") == "H63D"]
    assert len(rows) == 1, (
        "the duplicate HFE row must stay removed; a second row would emit a "
        "second carrier record from the same dosage")
    assert len(ctxs[0].table_rows) == len(rows), (
        "the declaration must speak for exactly the rows that exist")


# ── 2. one variant may carry several clinical contexts ─────────────────────
def test_one_variant_two_clinical_contexts():
    """GBA N370S is a Gaucher carrier allele AND a PD susceptibility allele.

    A single ClinicalState cannot say both, which is why a per-variant state
    field was insufficient.
    """
    found = resolve_all("ctx:GBA-gaucher1", HET)
    assert len(found) == 2
    states = {f.disease: f.clinical_state for f in found}
    assert states["Gaucher Disease Type 1"] is ClinicalState.RECESSIVE_CARRIER
    assert (states["Parkinson's Disease (GBA susceptibility)"]
            is ClinicalState.SUSCEPTIBILITY_ALLELE)


def test_gba_biallelic_changes_gaucher_but_not_parkinsons():
    """Dosage moves the Gaucher context and must not move the PD context:
    two GBA alleles is Gaucher disease, not a Parkinson's diagnosis."""
    found = {f.disease: f for f in resolve_all("ctx:GBA-gaucher1", HOM)}
    gaucher = found["Gaucher Disease Type 1"]
    pd = found["Parkinson's Disease (GBA susceptibility)"]
    assert gaucher.clinical_state is ClinicalState.RECESSIVE_AFFECTED
    assert gaucher.assessment.actionability is Actionability.GUIDELINE_INDICATED
    assert pd.clinical_state is ClinicalState.SUSCEPTIBILITY_ALLELE
    assert not pd.assessment.actionability.supports_value


# ── 3. rsID is not a variant identity, in either direction ─────────────────
def test_the_model_can_express_one_rsid_two_events_but_none_now_needs_it():
    """This test used to assert the defect, not the design.

    rs80357906 carried BOTH BRCA1 185delAG and 5382insC -- variants 66,965 bp
    apart -- so one dosage at that rsID emitted two carrier records for one
    biological event. `RSID_TO_CANONICAL` mapping to a TUPLE is what let the
    repository represent that honestly instead of silently overwriting one
    with the other, and this test pinned the tuple length at 2 as proof.

    185delAG moved to its own verified rs80357914 on 2026-09-22, so no rsID
    denotes two events any more. The expressiveness still matters -- an rsID
    genuinely can annotate two variants and the model must not assume
    otherwise -- but asserting a live instance would now require keeping a
    known defect alive to satisfy a test. So: assert the container type
    permits it, and assert that nothing currently uses it.
    """
    assert all(isinstance(v, tuple) for v in RSID_TO_CANONICAL.values()), (
        "the mapping must stay one-to-many-capable")
    multi = {k: v for k, v in RSID_TO_CANONICAL.items() if len(v) > 1}
    assert not multi, (
        f"an rsID again denotes two biological events, so one genotype can "
        f"emit two carrier records: {multi}")


def test_two_rsids_one_biological_event():
    """rs113993960 and rs121909001 both name CFTR F508del."""
    v = BIOLOGICAL_VARIANTS["CFTR:p.F508del"]
    assert "rs121909001" in v.also_rsids
    assert RSID_TO_CANONICAL["rs121909001"] == ("CFTR:p.F508del",)


# ── 4. AR het and hom must not resolve alike ───────────────────────────────
def test_recessive_het_and_hom_resolve_differently():
    """The het/hom collapse produced byte-identical dollar figures because a
    condition anchor was chosen without reference to the genotype."""
    het = resolve(CLINICAL_CONTEXTS["ctx:MEFV-fmf-M694V"], HET)
    hom = resolve(CLINICAL_CONTEXTS["ctx:MEFV-fmf-M694V"], HOM)
    assert het.clinical_state is ClinicalState.RECESSIVE_CARRIER
    assert hom.clinical_state is ClinicalState.RECESSIVE_AFFECTED
    assert het.assessment.actionability is not hom.assessment.actionability


def test_recessive_carrier_cannot_take_individual_health_value():
    """A carrier is not the patient, so affected-disease economics do not
    apply however actionable the affected state is."""
    het = resolve(CLINICAL_CONTEXTS["ctx:MEFV-fmf-M694V"], HET)
    e = _elig(het, identity_status="identity_verified",
              parameter_fit=ParameterFit.STATE_SPECIFIC)
    assert not e.eligible
    assert "carrier" in e.reason


# ── 5. dominant high-penetrance het is the at-risk individual ──────────────
def test_dominant_pathogenic_het_is_at_risk_individual():
    f = resolve(CLINICAL_CONTEXTS["ctx:APOB-fdb"], HET)
    assert f.clinical_state is ClinicalState.DOMINANT_PATHOGENIC_HET
    assert f.clinical_state.may_carry_individual_health_value


def test_moderate_penetrance_is_a_different_state_from_high():
    """CHEK2 I157T must be excludable without disabling CHEK2 as a gene."""
    i157t = resolve(CLINICAL_CONTEXTS["ctx:CHEK2-I157T"], HET)
    assert i157t.clinical_state is ClinicalState.DOMINANT_RISK_HET
    assert (i157t.clinical_state
            is not ClinicalState.DOMINANT_PATHOGENIC_HET)
    # A hypothetical truncating CHEK2 variant, same gene and mode, high
    # penetrance: it reaches the at-risk state that I157T does not.
    assert resolve_clinical_state(
        InheritanceMode.AUTOSOMAL_DOMINANT, SignificanceState.PATHOGENIC,
        PenetranceClass.HIGH, HET) is ClinicalState.DOMINANT_PATHOGENIC_HET


# ── 6. susceptibility alleles do not become affected by dosage ─────────────
@pytest.mark.parametrize("obs", [HET, HOM])
def test_susceptibility_allele_never_becomes_affected(obs):
    """Two copies of PTPN22 R620W is a larger risk factor, not a diagnosis."""
    f = resolve(CLINICAL_CONTEXTS["ctx:PTPN22-autoimmune"], obs)
    assert f.clinical_state is ClinicalState.SUSCEPTIBILITY_ALLELE
    assert not f.clinical_state.is_affected_state


def test_susceptibility_allele_cannot_inherit_disease_economics():
    """The $3,705 defect: a disease association is not a treatment effect."""
    f = resolve(CLINICAL_CONTEXTS["ctx:PTPN22-autoimmune"], HET)
    e = _elig(f, identity_status="identity_verified",
              parameter_fit=ParameterFit.STATE_SPECIFIC,
              owner=PathwayOwner.NONE)
    assert not e.eligible
    assert e.status is EconStatus.ECON_NO_ACTIONABLE_PATHWAY


# ── 7. X-linked ploidy and sex, structurally ───────────────────────────────
def test_x_linked_male_hemizygous_is_representable():
    """A hemizygous male call does not fit a two-character diploid string.

    That is why a G6PD-deficient male could receive no verdict at all.
    """
    obs = GenotypeObservation(allele_count=1, ploidy=1, sex=Sex.MALE)
    f = resolve(CLINICAL_CONTEXTS["ctx:G6PD-deficiency"], obs)
    assert f.clinical_state is ClinicalState.X_LINKED_HEMIZYGOUS_AFFECTED
    assert f.clinical_state.is_affected_state
    assert f.assessment.actionability is Actionability.GUIDELINE_INDICATED


def test_x_linked_heterozygous_female_is_not_called_a_silent_carrier():
    obs = GenotypeObservation(allele_count=1, ploidy=2, sex=Sex.FEMALE)
    f = resolve(CLINICAL_CONTEXTS["ctx:G6PD-deficiency"], obs)
    assert f.clinical_state is ClinicalState.X_LINKED_HETEROZYGOUS_FEMALE
    assert f.assessment.actionability is Actionability.CONDITIONAL_ON_CONTEXT


@pytest.mark.parametrize("ploidy", [None, 2])
def test_x_linked_missing_sex_is_explicit_uncertainty(ploidy):
    """One ALT on chrX is a hemizygous male or a heterozygous female. Neither
    may be asserted, and the missing input must be NAMED.

    Both shapes matter: `ploidy=2, sex=UNKNOWN` is what production actually
    produces -- a two-character diploid genotype string with no sex call --
    and an earlier version named the gap only when ploidy was also absent.
    """
    obs = GenotypeObservation(allele_count=1, ploidy=ploidy, sex=Sex.UNKNOWN)
    f = resolve(CLINICAL_CONTEXTS["ctx:G6PD-deficiency"], obs)
    assert f.clinical_state is ClinicalState.UNCERTAIN
    assert f.unmet_requirements, "the missing observation must be reported"
    assert any("sex" in r for r in f.unmet_requirements)


def test_hfe_parameter_chain_is_a_proxy_not_state_specific():
    """The only carrier pathway that reaches the arithmetic prices a generic
    probability chain: 0.2 x 0.3 x 0.65 x $40,000, where only the $40,000
    carries hemochromatosis content."""
    ctx = CLINICAL_CONTEXTS["ctx:HFE-HH1"]
    assert ctx.parameter_fit is ParameterFit.DISEASE_POPULATION_PROXY
    assert not ctx.parameter_fit.supports_value_alone
    f = resolve(ctx, HOM)
    e = _elig(f, identity_status="identity_verified",
              evaluating_route=PathwayOwner.CARRIER)
    assert not e.eligible
    assert e.status is EconStatus.ECON_NEEDS_STATE_SPECIFIC_PATHWAY
    assert not e.status.is_zero_estimate, "unmodeled is not an estimate of zero"


# ── 8. modifier-dependent alleles stay unresolved ──────────────────────────
def test_cftr_r117h_stays_modifier_dependent_without_polyt():
    v = BIOLOGICAL_VARIANTS["CFTR:p.R117H"]
    assert v.significance is SignificanceState.MODIFIER_DEPENDENT
    assert v.identity_status == "identity_verified", (
        "the block is biological, not an identity failure")
    for obs in (HET, HOM):
        f = resolve(CLINICAL_CONTEXTS["ctx:CFTR-R117H"], obs)
        assert f.clinical_state is ClinicalState.UNCERTAIN
        assert f.unmet_requirements


def test_r117h_cannot_complete_a_compound_affected_genotype():
    """Counting R117H as a second hit would manufacture a CF diagnosis."""
    f508 = resolve(CLINICAL_CONTEXTS["ctx:CFTR-F508del"], HET)
    r117h = resolve(CLINICAL_CONTEXTS["ctx:CFTR-R117H"], HET)
    _, comps = resolve_sample([f508, r117h])
    assert comps == []


# ── 9. compound states resolve above the single-variant layer ──────────────
def test_hbs_plus_hbc_is_one_compound_affected_state():
    hbs = resolve(CLINICAL_CONTEXTS["ctx:HBB-SCD"], HET)
    hbc = resolve(CLINICAL_CONTEXTS["ctx:HBB-HbC"], HET)
    marked, comps = resolve_sample([hbs, hbc])
    assert len(comps) == 1
    assert comps[0].label == "HbSC disease"
    assert comps[0].clinical_state is ClinicalState.COMPOUND_HET_CANDIDATE
    # both contributors superseded, so neither can be valued separately
    assert all(f.superseded_by == "HbSC disease" for f in marked)


def test_hbs_plus_beta_thal_is_one_compound_state():
    hbs = resolve(CLINICAL_CONTEXTS["ctx:HBB-SCD"], HET)
    thal = resolve(CLINICAL_CONTEXTS["ctx:HBB-bthal"], HET)
    _, comps = resolve_sample([hbs, thal])
    assert len(comps) == 1
    assert comps[0].label == "HbS/beta-thalassemia"


def test_two_cftr_alleles_make_one_compound_state():
    a = resolve(CLINICAL_CONTEXTS["ctx:CFTR-F508del"], HET)
    b = resolve(CLINICAL_CONTEXTS["ctx:CFTR-G542X"], HET)
    _, comps = resolve_sample([a, b])
    assert len(comps) == 1
    assert comps[0].gene == "CFTR"
    assert comps[0].total_pathogenic_alleles == 2


def test_single_cftr_carrier_is_not_a_compound_state():
    a = resolve(CLINICAL_CONTEXTS["ctx:CFTR-F508del"], HET)
    marked, comps = resolve_sample([a])
    assert comps == []
    assert marked[0].clinical_state is ClinicalState.RECESSIVE_CARRIER
    assert not marked[0].superseded_by


def test_superseded_findings_cannot_be_valued():
    """Two carrier hits that together are one condition are one pathway."""
    hbs = resolve(CLINICAL_CONTEXTS["ctx:HBB-SCD"], HET)
    hbc = resolve(CLINICAL_CONTEXTS["ctx:HBB-HbC"], HET)
    marked, _ = resolve_sample([hbs, hbc])
    for f in marked:
        e = _elig(f, identity_status="identity_verified",
                  parameter_fit=ParameterFit.STATE_SPECIFIC,
                  actionability=Actionability.GUIDELINE_INDICATED)
        assert not e.eligible
        assert e.status is EconStatus.ECON_EXCLUDED_BY_POLICY


# ── 10. route ownership prevents duplicate benefit ─────────────────────────
def test_hla_b5701_is_pgx_owned_not_carrier_owned():
    """Genuinely guideline-indicated, and not the carrier route's to value."""
    f = resolve(CLINICAL_CONTEXTS["ctx:HLAB5701-abacavir"], HET)
    assert f.owner is PathwayOwner.PGX
    assert f.assessment.actionability is Actionability.GUIDELINE_INDICATED
    assert f.clinically_actionable, "actionability survives non-ownership"
    e = _elig(f, identity_status="identity_verified",
              parameter_fit=ParameterFit.GENOTYPE_SPECIFIC,
              evaluating_route=PathwayOwner.CARRIER)
    assert not e.eligible
    assert e.status is EconStatus.ECON_DUPLICATE_PATHWAY


def test_brca1_individual_health_benefit_is_owned_once():
    """All five high-penetrance dominant rows are owned by clinical_variants,
    so the carrier route may report and must not value them."""
    for cid in ("ctx:BRCA1-185delAG", "ctx:BRCA1-5382insC",
                "ctx:BRCA2-6174delT", "ctx:MLH1-lynch", "ctx:APOB-fdb"):
        f = resolve(CLINICAL_CONTEXTS[cid], HET)
        assert f.owner is PathwayOwner.CLINICAL_VARIANTS
        e = _elig(f, identity_status="identity_verified",
                  parameter_fit=ParameterFit.STATE_SPECIFIC,
                  evaluating_route=PathwayOwner.CARRIER)
        assert not e.eligible, f"{cid} must not be valued by the carrier route"


def test_ownership_is_the_reason_when_identity_is_sound():
    """Identity is checked BEFORE ownership, so a variant whose identity is
    blocked reports that instead -- MLH1 is the case. Where identity is sound,
    duplicate ownership is the reason."""
    for cid in ("ctx:BRCA2-6174delT", "ctx:APOB-fdb"):
        f = resolve(CLINICAL_CONTEXTS[cid], HET)
        e = _elig(f, identity_status="identity_verified",
                  parameter_fit=ParameterFit.STATE_SPECIFIC,
                  evaluating_route=PathwayOwner.CARRIER)
        assert e.status is EconStatus.ECON_DUPLICATE_PATHWAY, cid
    mlh1 = resolve(CLINICAL_CONTEXTS["ctx:MLH1-lynch"], HET)
    e = _elig(mlh1, parameter_fit=ParameterFit.STATE_SPECIFIC,
              evaluating_route=PathwayOwner.CARRIER)
    assert e.status is EconStatus.ECON_IDENTITY_NOT_VERIFIED


def test_celiac_haplotype_is_gut_owned():
    for cid in ("ctx:DQ25-celiac", "ctx:DQ8-celiac"):
        assert CLINICAL_CONTEXTS[cid].owner is PathwayOwner.GUT


# ── 11. actionability alone does not create value ──────────────────────────
def test_actionable_without_applicable_parameters_yields_no_value():
    """Sickle cell disease: unambiguously actionable, and the closed
    cost-of-illness vocabulary has no sickle key."""
    f = resolve(CLINICAL_CONTEXTS["ctx:HBB-SCD"], HOM)
    assert f.assessment.actionability is Actionability.GUIDELINE_INDICATED
    assert f.parameter_fit is ParameterFit.MISSING
    e = _elig(f, identity_status="identity_verified")
    assert not e.eligible
    assert e.status is EconStatus.ECON_MISSING_PARAMETER
    assert not e.status.is_zero_estimate, "unmodeled is not zero"


def test_generic_proxy_parameters_do_not_support_value():
    """0.20 x 0.30 x 0.50 x $85,000 gave APOB R3500Q and Factor V Leiden
    heterozygosity the same $2,550 for unrelated diseases."""
    assert not ParameterFit.GENERIC_PROXY.supports_value_alone
    assert not ParameterFit.DISEASE_POPULATION_PROXY.supports_value_alone


# ── 12. identity gates the whole chain ─────────────────────────────────────
def test_identity_blocked_variants_produce_no_state_claim():
    v = BIOLOGICAL_VARIANTS["MLH1:Lynch-splice"]
    assert v.significance is SignificanceState.IDENTITY_BLOCKED
    f = resolve(CLINICAL_CONTEXTS["ctx:MLH1-lynch"], HOM)
    assert f.clinical_state is ClinicalState.IDENTITY_BLOCKED
    e = _elig(f, parameter_fit=ParameterFit.STATE_SPECIFIC,
              actionability=Actionability.GUIDELINE_INDICATED)
    assert not e.eligible
    assert e.status is EconStatus.ECON_IDENTITY_NOT_VERIFIED


def test_every_table_row_is_claimed_by_a_context():
    claimed = {d for c in CLINICAL_CONTEXTS.values() for d in c.table_rows}
    missing = {v["disease"] for v in CARRIER_VARIANTS} - claimed
    assert not missing, f"unclaimed disease strings: {sorted(missing)}"


def test_every_table_rsid_has_a_biological_declaration():
    missing = {v["rsid"] for v in CARRIER_VARIANTS} - set(RSID_TO_CANONICAL)
    assert not missing, f"undeclared rsIDs: {sorted(missing)}"


# ── 13. the retired removals stay retired ──────────────────────────────────
@pytest.mark.parametrize("cid", ["ctx:F5-VTE", "ctx:F2-VTE"])
def test_vte_is_not_reintroduced_by_the_state_resolver(cid):
    """EGAPP recommends against intervening; the harm arm dominates."""
    f = resolve(CLINICAL_CONTEXTS[cid], HET)
    assert (f.assessment.actionability
            is Actionability.GUIDELINE_RECOMMENDS_AGAINST)
    e = _elig(f, identity_status="identity_verified",
              parameter_fit=ParameterFit.STATE_SPECIFIC)
    assert not e.eligible
    assert e.status is EconStatus.ECON_NOT_ACTIONABLE_AT_THIS_GENOTYPE


def test_chek2_i157t_is_not_reintroduced():
    f = resolve(CLINICAL_CONTEXTS["ctx:CHEK2-I157T"], HET)
    assert (f.assessment.actionability
            is Actionability.BELOW_ACTIONABILITY_THRESHOLD)
    e = _elig(f, identity_status="identity_verified",
              parameter_fit=ParameterFit.STATE_SPECIFIC)
    assert not e.eligible
    assert e.status is EconStatus.ECON_NOT_ACTIONABLE_AT_THIS_GENOTYPE


def test_no_context_declares_a_value_supporting_generic_anchor():
    """No context may claim a fit that supports value while relying on a
    generic or disease-population proxy."""
    for c in CLINICAL_CONTEXTS.values():
        if c.parameter_fit.supports_value_alone:
            assert c.owner is not PathwayOwner.NONE, (
                f"{c.context_id} claims a value-supporting parameter fit with "
                f"no owning route")


# ── 14. compounds whose second allele is mild on its own ───────────────────
def test_serpina1_sz_compound_is_reachable():
    """SZ carries real deficiency risk; neither MS nor MZ does alone.

    The S allele is MILD_OR_MODIFYING, so a filter admitting only pathogenic
    alleles made this genotype unreachable.
    """
    mz = resolve(CLINICAL_CONTEXTS["ctx:SERPINA1-Z"], HET)
    ms = resolve(CLINICAL_CONTEXTS["ctx:SERPINA1-S"], HET)
    _, comps = resolve_sample([mz, ms])
    assert len(comps) == 1
    assert comps[0].label == "SZ alpha-1 antitrypsin phenotype"


def test_hfe_compound_heterozygote_is_reachable():
    """C282Y/H63D is a recognized genotype that `pgx/interactions.py` already
    handles, so it has to be resolvable here rather than surfacing as two
    unrelated hits."""
    c282y = resolve(CLINICAL_CONTEXTS["ctx:HFE-HH1"], HET)
    h63d = resolve(CLINICAL_CONTEXTS["ctx:HFE-mild"], HET)
    _, comps = resolve_sample([c282y, h63d])
    assert len(comps) == 1
    assert "C282Y/H63D" in comps[0].label


def test_a_mild_allele_cannot_manufacture_an_unnamed_compound():
    """Admitting mild alleles generally would let a benign polymorphism
    invent a 'compound heterozygote'. They may complete a NAMED combination
    and nothing else."""
    for cid_a, cid_b in (("ctx:SERPINA1-S", "ctx:HFE-mild"),
                         ("ctx:HFE-mild", "ctx:HFE-mild")):
        a = resolve(CLINICAL_CONTEXTS[cid_a], HET)
        b = resolve(CLINICAL_CONTEXTS[cid_b], HET)
        _, comps = resolve_sample([a, b])
        assert comps == [], f"{cid_a}+{cid_b} must not form a compound"


def test_every_named_combination_is_reachable():
    """A named combination whose alleles the resolver filters out is dead
    configuration that looks like coverage."""
    from risk.carrier_clinical import _NAMED_COMBINATIONS
    by_variant = {}
    for c in CLINICAL_CONTEXTS.values():
        by_variant.setdefault(c.canonical_id, c)
    for key, (label, _basis) in _NAMED_COMBINATIONS.items():
        found = [resolve(by_variant[cid], HET) for cid in key]
        _, comps = resolve_sample(found)
        assert [c.label for c in comps] == [label], (
            f"named combination {label!r} is not reachable")
