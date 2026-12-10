# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Cross-modal contracts: one benefit per action, and no false negatives.

Synthetic fixtures only. The SV VCF is inlined as a string rather than a file
because `.gitignore` blocks `*.vcf` as a blanket DNA-safety rule, and that
rule is worth more than the convenience of a fixture file.
"""
from __future__ import annotations

import pytest

from core.capability_matrix import (MODALITY_CAPABILITY, may_report_absence,
                                    negative_claim_wording)
from core.capabilities import CapabilityState as S
from core.genomic_finding import (EvidenceStatus, Modality, Provenance,
                                  ResolvedGenomicFinding, SmallVariantPayload,
                                  StructuralVariantPayload, validate_payload)
from core.hla_state import (HLA_CAPABILITY, HlaConsequence, HlaTypingMethod,
                            canonical_hla_benefit_id, resolve_hla_state)
from core.modality_resolvers import (resolve_mito_variant, resolve_noncoding,
                                     resolve_prs, resolve_repeat_locus)
from core.sv_identity import (SvConsequence, SvIdentity, SvMatchLevel, SvType,
                              classify_consequence, match_sv, normalize_svtype,
                              parse_sv_vcf, resolve_sv_finding)
from econ.cross_modal import (BenefitClaim, audit_arm_separation,
                              deduplicate_benefits)
from econ.value_mechanism import (DiagnosticOdysseyCounterfactual,
                                  FutureOptionValue, MechanismClaim,
                                  MechanismStatus, ValueMechanism,
                                  total_by_mechanism)
from econ.audit.pgx_value import resolve_pgx_value
from pgx.state import PGX_CAPABILITY, MedicationContext, resolve_pgx_state

SYNTHETIC_SV_VCF = "\n".join([
    "##fileformat=VCFv4.2",
    "##reference=GRCh38",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE",
    "17\t43044294\tsynth_del_brca1\tN\t<DEL>\t820\tPASS\t"
    "SVTYPE=DEL;END=43125483;SVLEN=-81189;CIPOS=-15,15;CIEND=-20,20\tGT:CN\t0/1:1",
    "17\t43070000\tsynth_del_intronic\tN\t<DEL>\t410\tPASS\t"
    "SVTYPE=DEL;END=43070500;SVLEN=-500\tGT\t0/1",
    "13\t32315085\tsynth_dup_brca2\tN\t<DUP>\t600\tPASS\t"
    "SVTYPE=DUP;END=32400266;SVLEN=85181\tGT:CN\t0/1:3",
    "1\t11106531\tsynth_cnv_nocn\tN\t<CNV>\t300\tPASS\t"
    "SVTYPE=CNV;END=11106800\tGT\t0/1",
    "2\t21001429\tsynth_bnd_apob\tN\tN[5:112707500[\t250\tPASS\t"
    "SVTYPE=BND\tGT\t0/1",
    "3\t37047000\tsynth_cpx_mlh1\tN\t<CPX>\t120\tLowQual\t"
    "SVTYPE=CPX;END=37048000\tGT\t0/1",
])

BRCA1_START, BRCA1_END = 43044295, 43125483
BRCA1_EXONS = ((43045000, 43045200), (43124000, 43124100))


# ══════════════════════════════════════════════════════════════════════════
# cross-modal: one benefit per clinical action
# ══════════════════════════════════════════════════════════════════════════

def test_same_benefit_from_snv_and_sv_counts_once():
    """A BRCA1 pathogenic SNV and a BRCA1 exon deletion are two genomic
    causes of ONE surveillance pathway."""
    claims = [
        BenefitClaim("benefit:hboc:surveillance", modality="small_variant",
                     finding_id="snv:BRCA1", identity_status="identity_verified",
                     amount=40_000, qalys=1.2, eligible=True),
        BenefitClaim("benefit:hboc:surveillance",
                     modality="structural_variant", finding_id="sv:BRCA1:exon2",
                     identity_status="identity_partial",
                     amount=40_000, qalys=1.2, eligible=True),
    ]
    r = deduplicate_benefits(claims)
    assert len(r.kept) == 1
    assert r.n_suppressed == 1
    assert r.total() == 40_000, "not 80,000"
    # the suppressed route stays visible as supporting evidence
    assert "sv:BRCA1:exon2" in r.kept[0].supporting_findings
    assert r.suppressed[0].status == "econ_duplicate_pathway"


def test_same_hla_benefit_from_tag_and_direct_type_counts_once():
    tag = resolve_hla_state("HLA-B*57:01", present=True,
                            typing_method=HlaTypingMethod.TAG_PROXY)
    direct = resolve_hla_state("HLA-B*57:01", present=True,
                               typing_method=HlaTypingMethod.DIRECT)
    assert tag["canonical_benefit_id"] == direct["canonical_benefit_id"]
    claims = [
        BenefitClaim(tag["canonical_benefit_id"], modality="hla",
                     finding_id="hla:tag", identity_status="identity_partial",
                     amount=1_000, eligible=True),
        BenefitClaim(direct["canonical_benefit_id"], modality="hla",
                     finding_id="hla:direct",
                     identity_status="identity_verified",
                     amount=1_000, eligible=True),
    ]
    r = deduplicate_benefits(claims)
    assert len(r.kept) == 1
    assert r.kept[0].finding_id == "hla:direct", (
        "the stronger identity should survive, not the larger value")
    assert r.total() == 1_000


def test_deduplication_does_not_key_on_modality_or_display_text():
    """Modality is the thing that DIFFERS between two routes to one benefit,
    so it must not be part of the key."""
    a = BenefitClaim("benefit:x", modality="small_variant", finding_id="a",
                     amount=100, eligible=True)
    b = BenefitClaim("benefit:x", modality="cnv", finding_id="b",
                     amount=100, eligible=True)
    assert a.dedup_key == b.dedup_key
    assert len(deduplicate_benefits([a, b]).kept) == 1


def test_different_beneficiaries_are_not_deduplicated_together():
    """Individual and reproductive value are different benefits, not a
    duplicate pair."""
    claims = [
        BenefitClaim("benefit:cf", analysis_arm="individual_health",
                     beneficiary="individual", amount=1_000, eligible=True),
        BenefitClaim("benefit:cf", analysis_arm="reproductive",
                     beneficiary="prospective_child",
                     amount=5_000, eligible=True),
    ]
    r = deduplicate_benefits(claims)
    assert len(r.kept) == 2
    assert r.total("individual_health") == 1_000
    assert r.total("reproductive") == 5_000


def test_arm_separation_is_audited():
    assert audit_arm_separation([
        BenefitClaim("a", beneficiary="individual"),
        BenefitClaim("b", beneficiary="relative")])


# ══════════════════════════════════════════════════════════════════════════
# PGx
# ══════════════════════════════════════════════════════════════════════════

def test_verified_genotype_without_medication_context_is_conditional():
    """`resolve_pgx_value` now delegates to the gateway, so the wording of
    the reason comes from there. The assertion is on the MEANING -- the
    verdict is conditional and names its trigger -- rather than on a phrase
    that belongs to whichever layer produced it."""
    v = resolve_pgx_value("CYP2C19", "Poor Metabolizer (PM)")
    assert not v["eligible"]
    assert v["conditional"] is True
    assert v["econ_status"] == "econ_conditional"
    assert v["realization"] == "conditional_on_medication"
    assert "clopidogrel" in v["reason"], "the trigger must be named"
    assert v["value_if_triggered"], "the payoff is still reported"


def test_medication_context_makes_the_pathway_modelable():
    v = resolve_pgx_value("CYP2C19", "Poor Metabolizer",
                          MedicationContext(drug="clopidogrel",
                                            currently_prescribed=True))
    assert v["eligible"]
    assert v["status"] == MechanismStatus.MODELED.value
    assert v["mechanism"] == ValueMechanism.PHARMACOGENOMIC.value


def test_pgx_relevance_is_independent_of_pathogenicity():
    """A benign coding variant can still define a clinically important star
    allele. Nothing in the PGx capability model consults pathogenicity."""
    import dataclasses
    fields = {f.name for f in dataclasses.fields(PGX_CAPABILITY["CYP2C19"])}
    assert not any("pathogen" in f for f in fields)
    assert not any("clinvar" in f for f in fields)


def test_missing_phase_or_copy_number_yields_partial_capability():
    r = resolve_pgx_state("CYP2D6", diplotype="*1/*4")
    cap = r.capability
    assert cap.detection is S.PARTIAL
    assert cap.requires_copy_number and not cap.copy_number_available
    assert r.diplotype_inferred
    assert any("phase" in u for u in r.unmet_requirements)
    assert any("copy number" in u for u in r.unmet_requirements)
    assert not r.finding.payload.phase_known


def test_cyp2d6_cannot_claim_a_confident_normal_metabolizer():
    """An ultrarapid metabolizer arises from a duplication, so a SNP-only
    panel can never identify one -- and therefore cannot call normal."""
    assert not PGX_CAPABILITY["CYP2D6"].may_report_normal_metabolizer


def test_dpyd_identity_is_repaired_and_hapb3_is_verified_but_called_from_a_tag(monkeypatch):
    """WAS: asserted DPYD is UNSUPPORTED with an identity conflict, and then that HapB3 alone could not be verified.

    The first state was repaired at its biological root in `pgx/dpyd.py`: the coding-strand reference base complements the GRCh38
    plus-strand reference at the recorded position, which establishes minus-strand orientation and resolves the exchanged D949V / I560S
    labels. HapB3 was the one variant that could not be verified, because the extract lacked it; the repository's own coordinate table
    has it (2026-11-23), the reference agrees, and it is verified. What must not regress is the capability's honesty: still PARTIAL,
    the tag and the rarer variants named as not typed, and an unverified allele still blocking the score.
    """
    import dataclasses

    from pgx import dpyd
    from pgx.dpyd import DPYD_ALLELES, activity_score

    cap = PGX_CAPABILITY["DPYD"]
    assert cap.detection is S.PARTIAL, (
        "PARTIAL, not SUPPORTED: the cause of HapB3 and six rarer variants are not typed")
    assert cap.identity_status == "identity_verified"
    assert cap.untested_significant_alleles == dpyd.NOT_TYPED_DPYD_ALLELES and not cap.may_report_normal_metabolizer
    assert any("HapB3" in t and "tag" in t for t in cap.tested_star_alleles)

    assert DPYD_ALLELES["rs56038477"].identity_status == "identity_verified"
    monkeypatch.setitem(dpyd.DPYD_ALLELES, "rs56038477", dataclasses.replace(DPYD_ALLELES["rs56038477"], identity_status=dpyd.UNKNOWN))
    score, why = activity_score({"rs56038477": 1})
    assert score is None and "unverified" in why


# ══════════════════════════════════════════════════════════════════════════
# HLA
# ══════════════════════════════════════════════════════════════════════════

def test_disease_susceptibility_hla_carries_no_individual_health_value():
    for allele in ("HLA-B*27", "HLA-DRB1*15:01", "HLA-C*06:02", "HLA-B*51"):
        cap = HLA_CAPABILITY[allele]
        assert cap.consequence is HlaConsequence.DISEASE_SUSCEPTIBILITY
        assert not cap.consequence.may_carry_individual_health_value


def test_drug_contraindication_hla_may_carry_value():
    cap = HLA_CAPABILITY["HLA-B*57:01"]
    assert cap.consequence.may_carry_individual_health_value
    assert cap.drug == "abacavir"


def test_a_tag_proxy_may_not_report_allele_absence():
    r = resolve_hla_state("HLA-B*27", present=False,
                          typing_method=HlaTypingMethod.TAG_PROXY)
    assert not r["may_report_absence"]
    d = resolve_hla_state("HLA-B*27", present=False,
                          typing_method=HlaTypingMethod.DIRECT)
    assert d["may_report_absence"]


def test_untypeable_hla_is_not_a_negative():
    """B*15:02 has no tag in this panel, and carbamazepine SJS/TEN is the
    stake. Untypeable must never read as excluded."""
    r = resolve_hla_state("HLA-B*15:02", present=False)
    assert r["typing_method"] == HlaTypingMethod.UNTYPEABLE.value
    assert not r["may_report_absence"]
    assert r["finding"].evidence_status is EvidenceStatus.CALLER_CANNOT_ASSESS


# ══════════════════════════════════════════════════════════════════════════
# SV / CNV
# ══════════════════════════════════════════════════════════════════════════

@pytest.mark.parametrize("raw,expected", [
    ("DUP:TANDEM", SvType.DUP), ("<DEL>", SvType.DEL), ("CN0", SvType.DEL),
    ("GAIN", SvType.DUP), ("TRA", SvType.BND), ("CPX", SvType.COMPLEX),
    ("nonsense", SvType.UNSUPPORTED),
])
def test_svtype_normalization(raw, expected):
    assert normalize_svtype(raw) is expected


def test_sv_vcf_parses_end_ci_and_breakends():
    svs = parse_sv_vcf(SYNTHETIC_SV_VCF, caller="synthetic")
    assert len(svs) == 6
    brca1 = next(s for s in svs if "synth_del_brca1" in s.external_ids)
    assert brca1.svtype is SvType.DEL
    assert brca1.span == 81_189
    assert brca1.ci_pos == (-15, 15) and brca1.ci_end == (-20, 20)
    assert brca1.copy_number == 1.0
    bnd = next(s for s in svs if s.svtype is SvType.BND)
    assert bnd.partner_chrom == "5" and bnd.partner_pos == 112_707_500


def test_gene_overlap_alone_cannot_establish_pathogenic_identity():
    """The rule this module exists for: overlapping BRCA1 is not being a
    pathogenic BRCA1 deletion."""
    observed = SvIdentity(chrom="17", start=43_044_295, end=43_125_483,
                          svtype=SvType.DEL)
    curated = SvIdentity(chrom="17", start=43_050_000, end=43_120_000,
                         svtype=SvType.DEL, external_ids=("VCV000012345",))
    level, _ = match_sv(observed, curated)
    assert level is SvMatchLevel.NO_MATCH
    assert not level.establishes_identity
    assert not SvMatchLevel.GENE_OVERLAP_ONLY.establishes_identity


def test_exact_external_id_and_exact_event_establish_identity():
    a = SvIdentity(chrom="17", start=1_000, end=2_000, svtype=SvType.DEL,
                   external_ids=("VCV000012345",))
    b = SvIdentity(chrom="17", start=9_000, end=9_500, svtype=SvType.DEL,
                   external_ids=("VCV000012345",))
    assert match_sv(a, b)[0] is SvMatchLevel.EXACT_EXTERNAL_ID
    c = SvIdentity(chrom="17", start=1_000, end=2_000, svtype=SvType.DEL)
    assert match_sv(c, SvIdentity(chrom="17", start=1_000, end=2_000,
                                  svtype=SvType.DEL))[0] \
        is SvMatchLevel.EXACT_NORMALIZED_EVENT


def test_different_builds_are_never_matched():
    a = SvIdentity(build="GRCh38", chrom="17", start=1, end=2,
                   svtype=SvType.DEL)
    b = SvIdentity(build="GRCh37", chrom="17", start=1, end=2,
                   svtype=SvType.DEL)
    assert match_sv(a, b)[0] is SvMatchLevel.NO_MATCH


def test_intronic_overlap_is_not_loss_of_function():
    intronic = SvIdentity(chrom="17", start=43_070_000, end=43_070_500,
                          svtype=SvType.DEL)
    c, _ = classify_consequence(intronic, gene="BRCA1",
                                gene_start=BRCA1_START, gene_end=BRCA1_END,
                                coding_exons=BRCA1_EXONS)
    assert c is SvConsequence.INTRONIC_OR_NONCODING_ONLY
    assert not c.implies_loss_of_function


def test_whole_gene_deletion_implies_loss_of_function():
    whole = SvIdentity(chrom="17", start=43_040_000, end=43_130_000,
                       svtype=SvType.DEL)
    c, _ = classify_consequence(whole, gene="BRCA1", gene_start=BRCA1_START,
                                gene_end=BRCA1_END)
    assert c is SvConsequence.WHOLE_GENE_DELETION
    assert c.implies_loss_of_function


def test_overlap_without_exon_coordinates_is_uncertain():
    sv = SvIdentity(chrom="17", start=43_070_000, end=43_071_000,
                    svtype=SvType.DEL)
    c, why = classify_consequence(sv, gene="BRCA1", gene_start=BRCA1_START,
                                  gene_end=BRCA1_END)
    assert c is SvConsequence.UNCERTAIN
    assert "overlap alone is not a consequence" in why


def test_duplication_does_not_assert_loss_of_function():
    dup = SvIdentity(chrom="17", start=43_045_000, end=43_045_150,
                     svtype=SvType.DUP)
    c, _ = classify_consequence(dup, gene="BRCA1", gene_start=BRCA1_START,
                                gene_end=BRCA1_END,
                                coding_exons=BRCA1_EXONS)
    assert c is SvConsequence.PARTIAL_DUPLICATION
    assert not c.implies_loss_of_function


def test_bnd_and_complex_events_fail_closed():
    for sv in parse_sv_vcf(SYNTHETIC_SV_VCF):
        if sv.svtype not in (SvType.BND, SvType.COMPLEX):
            continue
        f = resolve_sv_finding(sv, gene="X")
        assert f.evidence_status is EvidenceStatus.CALLER_CANNOT_ASSESS
        assert not f.may_produce_clinical_finding
        assert not f.may_report_absence


def test_cnv_without_copy_number_fails_closed():
    cnv = next(s for s in parse_sv_vcf(SYNTHETIC_SV_VCF)
               if s.svtype is SvType.CNV)
    ok, why = cnv.well_formed
    assert not ok
    assert "copy number" in why


def test_sv_payload_cannot_be_a_small_variant_payload():
    bad = ResolvedGenomicFinding(
        "x", Modality.STRUCTURAL_VARIANT,
        payload=SmallVariantPayload(chrom="17", pos=1, ref="A", alt="T"))
    assert validate_payload(bad)
    good = ResolvedGenomicFinding(
        "y", Modality.STRUCTURAL_VARIANT,
        payload=StructuralVariantPayload(chrom="17", start=1, end=2,
                                         svtype="DEL"))
    assert validate_payload(good) == []


def test_structural_payload_has_no_ref_alt_fields():
    """A single anchor base cannot represent an 80 kb deletion, so the fields
    are absent rather than empty."""
    import dataclasses
    names = {f.name for f in dataclasses.fields(StructuralVariantPayload)}
    assert "ref" not in names and "alt" not in names


# ══════════════════════════════════════════════════════════════════════════
# mitochondrial
# ══════════════════════════════════════════════════════════════════════════

def test_heteroplasmy_is_not_diploid_dosage():
    r = resolve_mito_variant(position=3243, ref="A", alt="G",
                             heteroplasmy_fraction=0.62, depth=5_000,
                             tissue="blood", threshold_fraction=0.60,
                             actionable_management="surveillance",
                             detection=S.PARTIAL)
    p = r.finding.payload
    assert p.heteroplasmy_fraction == pytest.approx(0.62)
    assert p.homoplasmic is False
    assert not hasattr(p, "allele_count")
    assert not hasattr(p, "genotype")
    assert r.above_threshold is True
    assert "tissue" in r.tissue_caveat.lower() or "blood" in r.tissue_caveat


def test_mito_without_a_threshold_cannot_be_valued():
    r = resolve_mito_variant(position=3243, ref="A", alt="G",
                             heteroplasmy_fraction=0.30, depth=5_000,
                             actionable_management="surveillance",
                             detection=S.PARTIAL)
    assert not r.may_carry_value
    assert "threshold" in r.reason


def test_mito_detection_defaults_unsupported():
    r = resolve_mito_variant(position=3243, ref="A", alt="G",
                             heteroplasmy_fraction=0.9)
    assert r.finding.evidence_status is EvidenceStatus.CALLER_CANNOT_ASSESS
    assert not r.finding.may_report_absence


# ══════════════════════════════════════════════════════════════════════════
# repeat expansions
# ══════════════════════════════════════════════════════════════════════════

@pytest.mark.parametrize("locus", ["HTT", "FMR1", "DMPK", "C9orf72"])
def test_unsupported_repeat_detection_cannot_report_a_negative(locus):
    r = resolve_repeat_locus(locus)
    assert not r.may_report_absence
    assert r.finding.evidence_status is EvidenceStatus.CALLER_CANNOT_ASSESS
    assert "NOT a negative" in r.reason


def test_repeat_count_straddling_the_threshold_is_not_an_expansion():
    r = resolve_repeat_locus("HTT", repeat_count=41,
                             repeat_count_ci=(38, 44), detection=S.PARTIAL)
    assert not r.may_carry_value
    assert "straddles" in r.reason


def test_repeat_modality_may_not_report_absence_at_class_level():
    assert not may_report_absence(Modality.REPEAT_EXPANSION)
    assert "NOT assessed" in negative_claim_wording(Modality.REPEAT_EXPANSION)


# ══════════════════════════════════════════════════════════════════════════
# polygenic
# ══════════════════════════════════════════════════════════════════════════

def test_high_percentile_alone_produces_no_value():
    r = resolve_prs(score_id="PGS000004", trait="CAD", percentile=99.0)
    assert not r.may_carry_value
    assert "absolute risk" in r.reason


def test_threshold_crossing_with_a_changed_intervention_is_eligible():
    r = resolve_prs(
        score_id="PGS000004", trait="CAD", percentile=97.0,
        absolute_risk=0.14, absolute_risk_horizon_years=10,
        decision_threshold=0.075, threshold_name="ACC/AHA statin",
        changed_intervention="initiate moderate-intensity statin",
        validated=True, ancestry_calibrated_for="European",
        sample_ancestry="European", n_variants=100, n_variants_observed=99)
    assert r.crosses_threshold is True
    assert r.may_carry_value


def test_ancestry_mismatch_blocks_prs_value():
    r = resolve_prs(
        score_id="PGS000004", trait="CAD", absolute_risk=0.14,
        decision_threshold=0.075, threshold_name="ACC/AHA statin",
        changed_intervention="statin", validated=True,
        ancestry_calibrated_for="European", sample_ancestry="African")
    assert not r.may_carry_value
    assert "calibrated" in r.reason


def test_threshold_crossing_without_an_intervention_is_worth_nothing():
    r = resolve_prs(
        score_id="PGS9", trait="trait", absolute_risk=0.9,
        decision_threshold=0.1, threshold_name="t", validated=True,
        ancestry_calibrated_for="European", sample_ancestry="European")
    assert not r.may_carry_value
    assert "no intervention changes" in r.reason


# ══════════════════════════════════════════════════════════════════════════
# noncoding
# ══════════════════════════════════════════════════════════════════════════

def test_predicted_regulatory_consequence_is_not_valued():
    r = resolve_noncoding(chrom="11", pos=5_227_000, ref="G", alt="A",
                          consequence="splice_region", predicted_only=True)
    assert not r.may_carry_value
    assert "prediction" in r.reason


def test_authoritative_pathogenic_noncoding_may_be_valued():
    r = resolve_noncoding(chrom="11", pos=5_227_000, ref="G", alt="A",
                          clinvar_significance="Pathogenic",
                          predicted_only=False,
                          functional_evidence="minigene assay")
    assert r.may_carry_value


def test_conflicting_classification_is_not_authoritative():
    r = resolve_noncoding(chrom="11", pos=5_227_000, ref="G", alt="A",
                          clinvar_significance="Conflicting classifications "
                                               "of pathogenicity",
                          predicted_only=True)
    assert not r.may_carry_value


# ══════════════════════════════════════════════════════════════════════════
# value mechanisms
# ══════════════════════════════════════════════════════════════════════════

def test_diagnostic_odyssey_and_treatment_value_do_not_double_count():
    claims = [
        MechanismClaim(ValueMechanism.INDIVIDUAL_HEALTH, "benefit:wilson",
                       status=MechanismStatus.MODELED, amount=50_000,
                       qalys=2.0),
        MechanismClaim(ValueMechanism.DIAGNOSTIC_ODYSSEY, "benefit:wilson",
                       status=MechanismStatus.MODELED, amount=18_000),
    ]
    t = total_by_mechanism(claims)
    assert t["n_suppressed_as_overlap"] == 1
    assert t["individual_health_amount"] == 50_000


def test_replacement_reproductive_and_cascade_stay_separate_arms():
    claims = [
        MechanismClaim(ValueMechanism.INDIVIDUAL_HEALTH, "b1",
                       status=MechanismStatus.MODELED, amount=10_000),
        MechanismClaim(ValueMechanism.REPLACEMENT_TESTING, "b2",
                       status=MechanismStatus.MODELED, amount=3_000),
        MechanismClaim(ValueMechanism.REPRODUCTIVE, "b3",
                       status=MechanismStatus.MODELED, amount=5_000),
        MechanismClaim(ValueMechanism.FAMILY_CASCADE, "b4",
                       status=MechanismStatus.MODELED, amount=7_000),
    ]
    t = total_by_mechanism(claims)
    assert t["individual_health_amount"] == 10_000
    assert t["separate_arms"]["replacement_testing"] == 3_000
    assert t["separate_arms"]["reproductive"] == 5_000
    assert t["separate_arms"]["family_cascade"] == 7_000
    assert t["grand_total"] is None, (
        "no grand total: different beneficiaries and different units")


def test_asymptomatic_finding_earns_no_diagnostic_odyssey_value():
    ok, status, why = DiagnosticOdysseyCounterfactual(
        symptomatic=False).resolve()
    assert not ok
    assert status is MechanismStatus.NOT_APPLICABLE_ASYMPTOMATIC
    assert "asymptomatic" in why


def test_diagnostic_odyssey_needs_an_explicit_counterfactual():
    ok, status, _ = DiagnosticOdysseyCounterfactual(
        symptomatic=True, ascertainment_reason="unexplained hepatopathy",
        specialist_visits=4, imaging_studies=2).resolve()
    assert not ok, "a probability that the pathway occurs is required"
    assert status is MechanismStatus.COUNTERFACTUAL_NOT_ESTABLISHED
    ok2, status2, _ = DiagnosticOdysseyCounterfactual(
        symptomatic=True, ascertainment_reason="unexplained hepatopathy",
        specialist_visits=4, imaging_studies=2,
        probability_pathway_occurs=0.6, source="declared cohort").resolve()
    assert ok2 and status2 is MechanismStatus.MODELED


def test_future_option_value_is_not_booked_without_parameters():
    ok, status, why = FutureOptionValue().resolve()
    assert not ok
    assert status is MechanismStatus.OPTION_VALUE_UNMODELED
    assert not status.is_zero_estimate
    assert "not parameterized" in why


def test_no_mechanism_status_asserts_a_zero_estimate():
    for st in MechanismStatus:
        assert not st.is_zero_estimate


# ══════════════════════════════════════════════════════════════════════════
# capability invariant
# ══════════════════════════════════════════════════════════════════════════

def test_every_modality_has_a_capability_declaration():
    assert set(MODALITY_CAPABILITY) == set(Modality)


def test_unsupported_detection_never_permits_an_absence_claim():
    for mod, cap in MODALITY_CAPABILITY.items():
        if cap.detection is not S.SUPPORTED:
            assert not cap.may_report_absence, (
                f"{mod.value} may not report absence with "
                f"{cap.detection.value} detection")
            assert "NOT assessed" in cap.negative_claim_wording


def test_economics_requires_identity_clinical_and_econ_axes():
    for mod, cap in MODALITY_CAPABILITY.items():
        if cap.may_produce_economics:
            assert cap.identity_verification is not S.UNSUPPORTED
            assert cap.clinical_interpretation is not S.UNSUPPORTED
            assert cap.economic_modeling is not S.UNSUPPORTED
