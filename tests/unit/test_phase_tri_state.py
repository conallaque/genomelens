# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The carrier panel's phase is three states, per gene (lane B, phase 3; follow-up 7 of B16).

THE GAP. The compound-heterozygote question had one boolean, `phase_known`, and it meant "trans" in the recessive branch (affected) and "no compound question" in the codominant one. A read-backed phasing call (B16)
that finds two pathogenic alleles in CIS had no way to arrive: handed over as `phase_known=True` it would have called a carrier affected. And `resolve_sample` took one flag for the whole sample, though phase belongs to a
pair of alleles in a gene. Nothing passes the flag in production today, so this is the prerequisite and changes no output of a real run.

NOW: `PhaseState` (unknown, trans, cis; the strings the read-backed phasing writes), on the observation and on `resolve_sample` (one state for every gene, or a mapping by gene). Trans makes the compound affected; cis a
carrier of one chromosome that holds both alleles, never affected and never two carrier findings; unknown a candidate. The legacy bool keeps its meaning exactly. SYNTHETIC findings only.
"""
from __future__ import annotations

import pytest

from core.clinical_state import (
    ClinicalState,
    GenotypeObservation,
    InheritanceMode,
    PhaseState,
    SignificanceState,
    resolve_clinical_state,
)
from risk import carrier_clinical as cc
from risk.carrier_clinical import CLINICAL_CONTEXTS, resolve, resolve_sample

HET = GenotypeObservation(allele_count=1, ploidy=2)


def finding(ctx_id):
    return resolve(CLINICAL_CONTEXTS[ctx_id], HET)


def cftr_pair():
    return [finding("ctx:CFTR-F508del"), finding("ctx:CFTR-G542X")]


def hbb_pair():
    return [finding("ctx:HBB-SCD"), finding("ctx:HBB-HbC")]


# ── the vocabulary ──────────────────────────────────────────────────────────────────────────────

def test_the_states_are_the_strings_the_read_backed_phasing_writes():
    assert {s.name: s.value for s in PhaseState} == {"UNKNOWN": "unknown", "TRANS": "trans", "CIS": "cis"}
    for call in ("cis", "trans", "unknown"):
        assert PhaseState(call).value == call, "a read-backed call converts with PhaseState(call.status)"


@pytest.mark.parametrize("value, want", [("cis", PhaseState.CIS), ("TRANS", PhaseState.TRANS), (" Unknown ", PhaseState.UNKNOWN),
                                         ("maybe", None), ("", None), (None, None), (True, None), (1, None)])
def test_parse_names_the_state_a_call_names_and_nothing_for_anything_else(value, want):
    assert PhaseState.parse(value) is want


# ── one variant plus another pathogenic allele in its gene ──────────────────────────────────────

def state(mode, **kw):
    from core.clinical_state import PenetranceClass
    obs = GenotypeObservation(allele_count=1, ploidy=2, other_pathogenic_alleles_in_gene=1, **kw)
    return resolve_clinical_state(mode, PenetranceClass.HIGH, SignificanceState.PATHOGENIC, obs)


@pytest.mark.parametrize("kw, want", [
    ({}, ClinicalState.COMPOUND_HET_CANDIDATE),
    ({"phase": PhaseState.UNKNOWN}, ClinicalState.COMPOUND_HET_CANDIDATE),
    ({"phase": PhaseState.TRANS}, ClinicalState.RECESSIVE_AFFECTED),
    ({"phase": PhaseState.CIS}, ClinicalState.RECESSIVE_CARRIER),
])
def test_a_recessive_variant_with_another_pathogenic_allele_follows_the_phase(kw, want):
    assert state(InheritanceMode.AUTOSOMAL_RECESSIVE, **kw) is want


@pytest.mark.parametrize("kw, want", [
    ({}, ClinicalState.COMPOUND_HET_CANDIDATE),
    ({"phase": PhaseState.UNKNOWN}, ClinicalState.COMPOUND_HET_CANDIDATE),
    ({"phase": PhaseState.TRANS}, ClinicalState.RECESSIVE_AFFECTED),
    ({"phase": PhaseState.CIS}, ClinicalState.CODOMINANT_INTERMEDIATE),
])
def test_a_codominant_variant_with_another_pathogenic_allele_follows_the_phase(kw, want):
    assert state(InheritanceMode.AUTOSOMAL_CODOMINANT, **kw) is want


def test_the_legacy_bool_means_exactly_what_it_always_did():
    """Pinned so the tri-state cannot quietly re-read it: affected in the recessive branch, 'no compound question' in the codominant one."""
    assert state(InheritanceMode.AUTOSOMAL_RECESSIVE, phase_known=True) is ClinicalState.RECESSIVE_AFFECTED
    assert state(InheritanceMode.AUTOSOMAL_RECESSIVE, phase_known=False) is ClinicalState.COMPOUND_HET_CANDIDATE
    assert state(InheritanceMode.AUTOSOMAL_CODOMINANT, phase_known=True) is ClinicalState.CODOMINANT_INTERMEDIATE
    assert state(InheritanceMode.AUTOSOMAL_CODOMINANT, phase_known=False) is ClinicalState.COMPOUND_HET_CANDIDATE


def test_a_stated_phase_overrides_the_legacy_bool():
    assert state(InheritanceMode.AUTOSOMAL_RECESSIVE, phase_known=True, phase=PhaseState.CIS) is ClinicalState.RECESSIVE_CARRIER
    assert state(InheritanceMode.AUTOSOMAL_RECESSIVE, phase_known=True, phase=PhaseState.UNKNOWN) is ClinicalState.COMPOUND_HET_CANDIDATE


def test_a_second_pathogenic_allele_changes_nothing_without_one():
    alone = GenotypeObservation(allele_count=1, ploidy=2, phase=PhaseState.TRANS)
    from core.clinical_state import PenetranceClass
    assert resolve_clinical_state(InheritanceMode.AUTOSOMAL_RECESSIVE, PenetranceClass.HIGH, SignificanceState.PATHOGENIC, alone) is ClinicalState.RECESSIVE_CARRIER


# ── the gene-level compound ─────────────────────────────────────────────────────────────────────

def one(findings, **kw):
    marked, comps = resolve_sample(findings, **kw)
    assert len(comps) == 1
    return marked, comps[0]


def test_with_no_phase_two_alleles_are_a_candidate_as_before():
    marked, c = one(cftr_pair())
    assert (c.clinical_state, c.phase, c.phase_known, c.is_affected) == (ClinicalState.COMPOUND_HET_CANDIDATE, PhaseState.UNKNOWN, False, False)
    assert "Phase is not observed here" in c.basis


def test_trans_makes_the_compound_affected_and_a_named_compound_keeps_its_name():
    _, c = one(cftr_pair(), phase=PhaseState.TRANS)
    assert (c.clinical_state, c.phase, c.phase_known, c.is_affected) == (ClinicalState.RECESSIVE_AFFECTED, PhaseState.TRANS, True, True)
    _, named = one(hbb_pair(), phase=PhaseState.TRANS)
    assert named.label == "HbSC disease" and named.is_affected


def test_cis_is_a_carrier_not_affected_with_its_own_label_and_one_finding_not_two():
    marked, c = one(cftr_pair(), phase=PhaseState.CIS)
    assert (c.clinical_state, c.phase, c.phase_known, c.is_affected) == (ClinicalState.RECESSIVE_CARRIER, PhaseState.CIS, True, False)
    assert "on one chromosome" in c.label and "not an affected genotype" in c.basis and "one finding, not two" in c.basis
    assert all(f.superseded_by == c.label for f in marked), "the two per-variant hits are replaced by the one, so neither is valued apart from it"


def test_cis_never_borrows_a_named_compounds_name_or_its_affected_meaning():
    """HbS and HbC in cis are two alleles on one chromosome, not HbSC disease."""
    _, c = one(hbb_pair(), phase=PhaseState.CIS)
    assert c.label != "HbSC disease" and "on one chromosome" in c.label and not c.is_affected


def test_a_legacy_true_is_trans_for_every_gene_and_the_stated_phase_wins():
    _, legacy = one(cftr_pair(), phase_known=True)
    assert (legacy.clinical_state, legacy.phase) == (ClinicalState.RECESSIVE_AFFECTED, PhaseState.TRANS)
    _, stated = one(cftr_pair(), phase_known=True, phase=PhaseState.CIS)
    assert stated.clinical_state is ClinicalState.RECESSIVE_CARRIER


def test_phase_is_per_gene_when_given_as_a_mapping_and_a_gene_it_omits_is_unknown():
    findings = cftr_pair() + hbb_pair()
    marked, comps = resolve_sample(findings, phase={"CFTR": PhaseState.TRANS, "HBB": PhaseState.CIS})
    by_gene = {c.gene: c for c in comps}
    assert by_gene["CFTR"].is_affected and not by_gene["HBB"].is_affected and by_gene["HBB"].phase is PhaseState.CIS
    _, comps = resolve_sample(findings, phase={"CFTR": PhaseState.TRANS})
    by_gene = {c.gene: c for c in comps}
    assert by_gene["CFTR"].phase is PhaseState.TRANS and by_gene["HBB"].phase is PhaseState.UNKNOWN
    assert by_gene["HBB"].clinical_state is ClinicalState.COMPOUND_HET_CANDIDATE


def test_a_value_that_is_not_a_phase_state_is_no_call_and_asserts_nothing():
    _, c = one(cftr_pair(), phase={"CFTR": "trans"})                        # a bare string is not a PhaseState: no call, never read as trans
    assert c.phase is PhaseState.UNKNOWN and c.clinical_state is ClinicalState.COMPOUND_HET_CANDIDATE


def test_a_gene_with_one_allele_is_unaffected_by_any_phase():
    marked, comps = resolve_sample([finding("ctx:CFTR-F508del")], phase=PhaseState.TRANS)
    assert comps == [] and marked[0].clinical_state is ClinicalState.RECESSIVE_CARRIER


# ── a record's phase reaches the observation ────────────────────────────────────────────────────

@pytest.mark.parametrize("record, want_phase, want_known", [
    ({"dosage": 1, "genotype": "AG"}, None, False),
    ({"dosage": 1, "genotype": "AG", "phase": "cis"}, PhaseState.CIS, False),
    ({"dosage": 1, "genotype": "AG", "phase": "trans"}, PhaseState.TRANS, False),
    ({"dosage": 1, "genotype": "AG", "phase": "unknown"}, PhaseState.UNKNOWN, False),
    ({"dosage": 1, "genotype": "AG", "phase": "sometimes"}, None, False),
    ({"dosage": 1, "genotype": "AG", "phase_known": True}, None, True),
])
def test_the_observation_reads_a_records_phase_and_keeps_the_legacy_flag_separate(record, want_phase, want_known):
    obs = cc.observation_from_record(record)
    assert obs.phase is want_phase and obs.phase_known is want_known


def test_the_carrier_screens_compound_states_say_which_phase_they_rest_on_and_today_it_is_unknown():
    """Nothing hands a phase to the production call yet, so no real run changes; the compound dict carries the key so a read-backed call can arrive without a contract change."""
    import pandas as pd

    from core import assay
    from core.carrier_variants import CARRIER_VARIANTS
    from core.rsid_coordinates import lookup
    from risk.carrier import analyze_carriers
    rows, genotypes = {}, {}
    for rsid in ("rs113993959", "rs77010898"):                              # CFTR G542X and W1282X: two single-base pathogenic alleles of one gene
        c, entry = lookup(rsid), next(e for e in CARRIER_VARIANTS if e["rsid"] == rsid)
        rows[rsid] = {"chrom": str(c.chrom), "pos": int(c.pos)}
        genotypes[rsid] = c.ref.upper() + str(entry["pathogenic_allele"])
    df = pd.DataFrame({"chrom": [r["chrom"] for r in rows.values()], "pos": [r["pos"] for r in rows.values()], "genotype": list(genotypes.values())}, index=list(rows))
    df.index.name = "rsid"
    assay.stamp(df, "array")
    res = analyze_carriers(df)
    compounds = res.get("compound_states") or []
    assert [c["gene"] for c in compounds] == ["CFTR"], "the premise: two heterozygous CFTR alleles make one compound candidate"
    assert compounds[0]["phase"] == "unknown" and compounds[0]["phase_known"] is False and compounds[0]["clinical_state"] == ClinicalState.COMPOUND_HET_CANDIDATE.value
