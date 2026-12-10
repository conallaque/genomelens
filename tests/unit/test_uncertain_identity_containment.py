# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""An unadjudicated identity may not carry a definitive clinical claim.

WHAT IS UNRESOLVED. 44 curated rows store a risk allele equal to the
GRCh38 reference base and the reconciliation audit triages them UNCERTAIN
-- it cannot say whether that is legitimate (the risk-associated allele
being the major allele, as it is for 151 other rows) or a data error.
38 of them are production-exposed: a homozygous-reference genome reports
risk copies with no refusal.

WHY THEY ARE NOT ADJUDICATED HERE. No committed authority can settle them.
`data/clinvar_named_variants.tsv` is a curated 91-rsID subset and covers
ZERO of the 38; `data/rsid_gene_map.tsv` covers 4 and answers only which
gene the variant sits in. Resolving them needs an external ClinVar fetch
(`setup.py --clinvar`), which distils pathogenic/likely-pathogenic only --
so it would adjudicate by ABSENCE from a P/LP table, which is weaker
evidence than a classification and is a clinical judgment rather than a
code change.

WHAT IS GATED INSTEAD, and it is the property that actually protects a
reader: none of them makes a definitive clinical claim today. All 38 sit
at moderate or low curated significance, and none is in a
REF-orientation-critical category. This file is a RATCHET: if one is later
promoted to a hereditary-condition category or to high significance, this
fails and forces adjudication before the claim ships, rather than after.
"""
from __future__ import annotations

import json
import pathlib

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[2]
REPORT = ROOT / "validation" / "uncertain_ref_allele_identity.json"

#: Curated significance values that read as a definitive clinical claim.
DEFINITIVE_SIGNIFICANCE = {"high", "pathogenic", "likely_pathogenic",
                           "likely pathogenic"}

#: Measured 2026-09-22. A CEILING: adjudicating a row lowers it, and
#: nothing may raise it without the adjudication happening first.
#: 44 and 38 when measured; 43 and 37 since 2026-11-27 (ledger E-171: rs492602 is a tag, not W154X, and was renamed; the report's `_adjudication_2026_11_27` says why)
#: 43 and 37 until 2026-11-29 (ledger E-182: TP53, CYP1B1's table row, SLC45A2 and DRD2 were written on the plus strand and left the list; the report's `_adjudication_2026_11_29` says why): 39 and 33
MAX_UNCERTAIN = 39
MAX_PRODUCTION_EXPOSED = 33


@pytest.fixture(scope="module")
def report() -> dict:
    assert REPORT.exists(), f"{REPORT} is missing"
    return json.loads(REPORT.read_text())


@pytest.fixture(scope="module")
def exposed(report) -> list[dict]:
    rows = [r for r in report["rows"] if r["production_exposed"]]
    assert rows, "vacuous: the report lists no production-exposed rows"
    return rows


def test_the_uncertain_set_does_not_grow(report):
    assert report["n_rows"] <= MAX_UNCERTAIN
    assert report["n_production_exposed"] <= MAX_PRODUCTION_EXPOSED


def test_no_unadjudicated_row_carries_a_definitive_significance(exposed):
    """THE INVARIANT. An uncertain identity must not masquerade as a
    verified pathogenic finding."""
    bad = [(r["rsid"], r["significance"]) for r in exposed
           if str(r["significance"]).strip().lower() in DEFINITIVE_SIGNIFICANCE]
    assert not bad, (
        "these rows store a risk allele equal to the reference base, are "
        "unadjudicated, and carry a definitive clinical significance:\n  "
        + "\n  ".join(f"{rsid}: {sig}" for rsid, sig in bad))


def test_no_unadjudicated_row_is_in_a_ref_critical_category(exposed):
    """`analyze.curated_row_is_orientable` gates only
    `Hereditary Conditions`, deliberately -- for a common tag the risk
    allele may legitimately BE the reference base. A row moving INTO that
    category while still unadjudicated would be gated by code that cannot
    tell whether refusing it is right."""
    from analyze import REF_ORIENTATION_CRITICAL_CATEGORIES, load_snp_database

    db = load_snp_database()
    inside = [r["rsid"] for r in exposed
              if (db.get(r["rsid"]) or {}).get("category")
              in REF_ORIENTATION_CRITICAL_CATEGORIES]
    assert not inside, (
        f"unadjudicated REF-equal rows are now in a REF-orientation-"
        f"critical category and must be adjudicated first: {inside}")


def test_none_of_them_is_economically_priced(exposed):
    """Measured at 0 when the set was catalogd. A priced row resting on
    an unadjudicated identity is a dollar figure behind a question mark."""
    priced = [r["rsid"] for r in exposed if r.get("economic_use")]
    assert not priced, f"unadjudicated rows now carry economic value: {priced}"


def test_the_live_triage_still_declines_to_adjudicate(exposed):
    """If the live triage starts resolving these, the ceiling above is
    stale and the set should be re-catalogd rather than left alone."""
    import core.curated_identity as ci

    resolved = [r["rsid"] for r in exposed
                if ci.verdict_for(r["rsid"]).triage != ci.UNCERTAIN]
    assert not resolved, (
        f"live triage now classifies these; re-run the catalog and "
        f"adjudicate rather than carrying them as uncertain: {resolved}")


def test_the_report_states_why_they_are_unresolved(report):
    """A number with no stated reason invites someone to resolve it by
    assumption."""
    policy = report.get("_policy", "")
    assert policy, "the report must state its policy"
    assert "not refused" in policy.lower() or "NOT refused" in policy
    assert "promot" in policy.lower()


def test_no_committed_authority_settles_them():
    """Pins the finding that justifies leaving them open. If a future
    ClinVar refresh covers them, this fails and the adjudication becomes
    possible -- which is the point."""
    import csv

    rows = json.loads(REPORT.read_text())["rows"]
    exposed_ids = {r["rsid"] for r in rows if r["production_exposed"]}
    cv = {r["rsid"] for r in csv.DictReader(
        (ROOT / "data" / "clinvar_named_variants.tsv").open(), delimiter="\t")}
    covered = exposed_ids & cv
    assert not covered, (
        f"committed ClinVar evidence now covers {sorted(covered)}; these "
        f"can be adjudicated and should no longer be carried as uncertain")


# ── the adjudication attempt, and why it resolved nothing ────────────────
def test_the_adjudication_is_recorded_with_its_authority_gap(report):
    """No corrections were made, so the artifact must say WHY rather than
    leave a reader to assume the work was skipped."""
    adj = report.get("_adjudication")
    assert adj, "the adjudication attempt is not recorded"
    assert adj["states"]["UNRESOLVED"] == 38
    assert sum(v for k, v in adj["states"].items() if k != "UNRESOLVED") == 0
    assert "effect allele" in adj["why_no_corrections"].lower()
    assert adj["instrument_needed"]


def test_multiallelic_rows_are_not_promoted(report):
    """The rule that decides 31 of the 38: for a multi-allelic rsID,
    "the allele exists at this site" is not proof of which ALT carries the
    reported effect. At an A/G site the minus-strand form is C/T, so even
    membership-plus-strand-awareness cannot disambiguate three ALTs."""
    exposed = [r for r in report["rows"] if r["production_exposed"]]
    multi = [r for r in exposed if r["multiallelic"]]
    assert len(multi) == 27, f"multi-allelic count moved to {len(multi)}"      # 31 until 2026-11-27 (E-171: rs492602, three ALTs, left the list); 30, then 27 on 2026-11-29 (E-182: TP53, CYP1B1 and SLC45A2 were corrected)
    for r in multi:
        assert r["new_status"] == "UNRESOLVED", (
            f"{r['rsid']} has {r['n_alts']} registered ALTs and was "
            f"promoted to {r['new_status']}")
        assert r["unambiguous_alt"] is None


def test_biallelic_rows_have_a_named_alt_but_are_still_unresolved(report):
    """Identity correctness and effect-allele authority are different
    questions. A biallelic site's ALT is unambiguous; which of REF and ALT
    the literature calls the effect allele is not thereby settled."""
    exposed = [r for r in report["rows"] if r["production_exposed"]]
    bi = [r for r in exposed if not r["multiallelic"]]
    assert len(bi) == 6      # 7 until 2026-11-29 (E-182: DRD2 rs1801028, biallelic, was corrected)
    for r in bi:
        assert r["unambiguous_alt"], f"{r['rsid']} is biallelic with no ALT"
        assert r["new_status"] == "UNRESOLVED"


def test_no_row_was_corrected_without_authority(report):
    """If a future pass corrects one, it must record the authority. This
    fails on a correction that arrives without one."""
    for r in report["rows"]:
        if r["new_status"].startswith("VERIFIED") or r["new_status"] == "CONFLICT":
            assert r.get("authority_used"), (
                f"{r['rsid']} was adjudicated with no authority recorded")
            assert r["authority_used"] != \
                "data/dbsnp_alleles.tsv (site, REF, ALT set)", (
                f"{r['rsid']}: the site/REF/ALT set alone cannot establish "
                f"which allele carries the published effect")


def test_the_ratchet_counts_are_recorded(report):
    r = report["_adjudication"]["ratchet"]
    assert r["uncertain_total_after"] <= r["uncertain_total_before"]
    assert r["production_exposed_after"] <= r["production_exposed_before"]
    assert r["moderate_exposed_after"] <= r["moderate_exposed_before"]
    assert r["newly_priced_rows"] == 0, (
        "this phase created monetary value on an unadjudicated identity")


def test_none_of_them_declares_itself_a_tag(report):
    """TAG_OR_PROXY_VALID was checked and is unavailable: not one curated
    record describes itself as a tag or proxy, so that state cannot be
    claimed for any of them."""
    exposed = [r for r in report["rows"] if r["production_exposed"]]
    assert not [r["rsid"] for r in exposed if r["declares_itself_a_tag"]]


def test_no_exposed_row_renders_a_definitive_claim(report):
    """Recorded from a measured check against the real `tier1_lookup` on a
    homozygous-reference genome: 0 of 38 produce "you carry", "you have",
    "pathogenic", "homozygous for" or "carrier of"."""
    exposed = [r for r in report["rows"] if r["production_exposed"]]
    assert not [r["rsid"] for r in exposed if r["renders_definitive_claim"]]
    assert "0 of 38 render definitive language" in \
        report["_adjudication"]["containment_verified"]


# ── value analysis: is anything defensible being lost? ───────────────────
def test_resolving_these_rows_would_unlock_no_economic_value(report):
    """THE GOVERNING QUESTION, asked of the uncertain set.

    Not "are they safe to leave" but "would resolving them unlock
    defensible actionable value". The answer is no, and it is a principled
    zero: 37 of 38 have no declared cost-of-illness anchor and no
    PGX_ECONOMICS entry, and the one that has an anchor is a
    susceptibility allele.
    """
    v = report.get("_value_analysis")
    assert v, "the value analysis is not recorded"
    assert v["DEFENSIBLE_VALUE_LOST_TO_WIRING"] == 0
    assert v["rows_whose_gene_is_in_PGX_ECONOMICS"] == 0
    assert v["rows_with_a_declared_cost_of_illness_anchor"] <= 1


def test_a_susceptibility_allele_cannot_inherit_a_disease_anchor():
    """The rule that makes the single anchored row a principled zero, and
    it must stay discriminating rather than become a blanket refusal."""
    from core.clinical_state import (Actionability, ClinicalState,
                                     ParameterFit)
    from econ.pathway import EconEligibility, EconStatus

    def resolve(state, fit):
        return EconEligibility(
            finding_id="t", identity_status="identity_verified",
            clinical_state=state, actionability=Actionability.GUIDELINE_INDICATED,
            parameter_fit=fit, coi_key="Celiac",
            clinically_actionable=True).resolve()

    ok, status, why = resolve(ClinicalState.SUSCEPTIBILITY_ALLELE,
                              ParameterFit.DISEASE_POPULATION_PROXY)
    assert not ok
    assert status is EconStatus.ECON_NO_ACTIONABLE_PATHWAY
    assert "not a treatment effect" in why

    # And the contrast, without which the rule could be refusing everything.
    ok2, status2, _ = resolve(ClinicalState.DOMINANT_PATHOGENIC_HET,
                              ParameterFit.GENOTYPE_SPECIFIC)
    assert ok2 and status2 is EconStatus.ECON_MODELED, (
        "the same anchor must still pay for a state that carries "
        "individual-health value, or this is a blanket refusal rather "
        "than a discriminating rule")
