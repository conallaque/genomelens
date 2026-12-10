# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""One benefit id resolves to one arm and one beneficiary, or it raises.

THE DEFECT CLASS. Dedup keys on tuples of free-form strings in four places
(`cross_modal.py:57`, `value_ledger.py:124`, `value_mechanism.py:282`,
`gateway.py:609,772`), so two spellings of one beneficiary land in different
buckets and BOTH SURVIVE. Two live instances were found and fixed before this
module existed: `benefit:hfe:iron_overload` against
`benefit:hfe_hh1_management`, and a `LedgerRow` whose beneficiary
(`prospective_child`) contradicted its own mechanism, whose beneficiary was
then `prospective_offspring_and_couple`.

A test that iterates existing ledger rows passes trivially once the data is
clean. The tests with teeth are the ones that try to BUILD a contradiction.
"""
from __future__ import annotations

import pytest

from econ.benefit_identity import (MECHANISM_ARM, BenefitIdentityConflict,
                                   BenefitIdentityError,
                                   EconomicBenefitIdentity, all_identities,
                                   assert_consistent, audit_identities,
                                   declare, reset_registry, resolve)
from econ.pathway import EconArm
from econ.value_ledger import LedgerRow, ValueLedger
from econ.value_mechanism import ValueMechanism, ValueRealizationState


# ── arm and beneficiary are DERIVED, not declarable ──────────────────────

def test_arm_and_beneficiary_come_from_the_mechanism() -> None:
    i = declare("benefit:t:repro", ValueMechanism.REPRODUCTIVE)
    assert i.canonical_arm is EconArm.REPRODUCTIVE
    assert i.canonical_beneficiary == "prospective_child"


def test_they_are_properties_so_a_contradiction_is_unrepresentable() -> None:
    """A field could be constructed holding a value that disagrees with the
    mechanism. A property cannot."""
    i = EconomicBenefitIdentity("b", ValueMechanism.FAMILY_CASCADE)
    assert isinstance(type(i).canonical_arm, property)
    assert isinstance(type(i).canonical_beneficiary, property)
    with pytest.raises(TypeError):
        EconomicBenefitIdentity("b", ValueMechanism.FAMILY_CASCADE,
                                canonical_beneficiary="individual")


def test_every_mechanism_has_a_declared_arm() -> None:
    """An unmapped mechanism would default into individual health and be
    summed into the reference case."""
    assert set(MECHANISM_ARM) == set(ValueMechanism)


def test_an_unmapped_mechanism_raises_rather_than_defaulting(
        monkeypatch) -> None:
    import econ.benefit_identity as bi
    monkeypatch.setattr(bi, "MECHANISM_ARM", {})
    with pytest.raises(BenefitIdentityError, match="no declared arm"):
        bi._arm_for(ValueMechanism.REPRODUCTIVE)


# ── the registry refuses contradiction, and names both sites ─────────────

def test_redeclaring_the_same_mechanism_is_idempotent() -> None:
    a = declare("benefit:t:same", ValueMechanism.PHARMACOGENOMIC,
                declared_by="first")
    b = declare("benefit:t:same", ValueMechanism.PHARMACOGENOMIC,
                declared_by="second")
    assert a.mechanism is b.mechanism


def test_two_mechanisms_for_one_id_raise() -> None:
    declare("benefit:t:clash", ValueMechanism.REPRODUCTIVE,
            declared_by="module_a")
    with pytest.raises(BenefitIdentityConflict) as e:
        declare("benefit:t:clash", ValueMechanism.REPLACEMENT_TESTING,
                declared_by="module_b")
    msg = str(e.value)
    assert "module_a" in msg and "module_b" in msg, "both sites named"
    assert "survive" in msg and "deduplication" in msg


def test_the_conflict_names_the_resulting_arms_and_beneficiaries() -> None:
    declare("benefit:t:why", ValueMechanism.FAMILY_CASCADE)
    with pytest.raises(BenefitIdentityConflict, match="relative"):
        declare("benefit:t:why", ValueMechanism.REPLACEMENT_TESTING)


# ── construction-time enforcement: the tests with teeth ──────────────────

def test_a_contradictory_ledger_row_cannot_be_constructed() -> None:
    """THE HEADLINE TEST. Not "do existing rows agree" — that passes
    trivially once the data is clean — but "can a contradiction be built".
    This is the exact shape of the reproductive double-book.
    """
    with pytest.raises(BenefitIdentityError, match="contradicts its mechanism"):
        LedgerRow("benefit:t:bad", (), "p", ValueMechanism.REPRODUCTIVE,
                  "prospective_offspring_and_couple",
                  ValueRealizationState.CURRENTLY_ACTIONABLE)


def test_the_old_reproductive_spelling_is_now_rejected_by_name() -> None:
    with pytest.raises(BenefitIdentityError) as e:
        LedgerRow("benefit:reproductive:cftr_partner_screening", (), "p",
                  ValueMechanism.REPRODUCTIVE,
                  "prospective_offspring_and_couple",
                  ValueRealizationState.CURRENTLY_ACTIONABLE)
    assert "book twice" in str(e.value)


def test_a_correct_ledger_row_is_unaffected() -> None:
    """The gate must not block the legitimate case."""
    r = LedgerRow("benefit:t:ok", (), "p", ValueMechanism.REPRODUCTIVE,
                  "prospective_child",
                  ValueRealizationState.CURRENTLY_ACTIONABLE)
    assert r.beneficiary == ValueMechanism.REPRODUCTIVE.beneficiary


def test_a_row_whose_mechanism_flips_under_one_id_raises() -> None:
    ValueLedger().add(LedgerRow(
        "benefit:t:flip", (), "p", ValueMechanism.PHARMACOGENOMIC,
        "individual", ValueRealizationState.CURRENTLY_ACTIONABLE))
    with pytest.raises(BenefitIdentityConflict):
        LedgerRow("benefit:t:flip", (), "p", ValueMechanism.FAMILY_CASCADE,
                  "relative", ValueRealizationState.CURRENTLY_ACTIONABLE)


def test_a_contradictory_benefit_claim_cannot_be_constructed() -> None:
    from econ.cross_modal import BenefitClaim
    declare("benefit:t:claim", ValueMechanism.FAMILY_CASCADE)
    with pytest.raises(BenefitIdentityError):
        BenefitClaim(finding_id="f", modality="small_variant",
                     economic_benefit_id="benefit:t:claim",
                     analysis_arm="individual_health",
                     beneficiary="relative", amount=1.0)


# ── semantic dedup survives spelling variation ───────────────────────────

def test_one_identity_yields_one_dedup_key_whatever_the_caller_says() -> None:
    """Every dedup site keys on a tuple built from ONE source now."""
    i = declare("benefit:t:key", ValueMechanism.REPLACEMENT_TESTING)
    assert i.dedup_key == ("benefit:t:key", "replacement_testing", "payer")
    assert assert_consistent("benefit:t:key").dedup_key == i.dedup_key


def test_the_audit_flags_a_row_contradicting_its_mechanism() -> None:
    class _Fake:
        economic_benefit_id = "benefit:t:fake"
        beneficiary = "wrong_spelling"
        mechanism = ValueMechanism.REPRODUCTIVE
        analysis_arm = "reproductive"
    a = audit_identities([_Fake()])
    assert not a["clean"]
    assert a["contradictions"][0]["problem"] == \
        "row contradicts its own mechanism"


def test_the_audit_flags_an_arm_contradicting_its_mechanism() -> None:
    class _Fake:
        economic_benefit_id = "benefit:t:arm"
        beneficiary = "prospective_child"
        mechanism = ValueMechanism.REPRODUCTIVE
        analysis_arm = "individual_health"
    assert any(c["problem"] == "arm contradicts its own mechanism"
               for c in audit_identities([_Fake()])["contradictions"])


def test_the_audit_is_clean_on_correct_rows() -> None:
    r = LedgerRow("benefit:t:clean", (), "p", ValueMechanism.FAMILY_CASCADE,
                  "relative", ValueRealizationState.CURRENTLY_ACTIONABLE)
    assert audit_identities([r])["clean"] is True


# ── the production-wide check, in one fresh registry ─────────────────────

def test_every_live_ledger_row_has_a_consistent_identity() -> None:
    """The check with teeth: every row the real ledger builds, audited."""
    import tools.coverage_frontier_v5 as f5
    led = f5.build_ledger()
    rows = getattr(led, "rows", None) or led._rows
    a = audit_identities(rows)
    assert a["contradictions"] == [], a["contradictions"]
    assert a["split_identities"] == {}, a["split_identities"]


def test_every_buildable_spec_declares_one_identity() -> None:
    """Enumerate every PathwaySpec the repo can construct into ONE fresh
    registry. A benefit id under two mechanisms raises during enumeration."""
    reset_registry()
    import econ.hfe_iron_pathways as hfe
    import econ.lipid_pathways as lip
    import econ.pgx_pathways as pgx
    n = 0
    for p in getattr(pgx, "DRUG_GENE_PATHWAYS", []):
        s = pgx.spec_for(p)
        declare(s.economic_benefit_id, s.mechanism,
                declared_by=f"pgx:{s.economic_benefit_id}")
        assert_consistent(s.economic_benefit_id, arm=s.arm,
                          beneficiary=s.mechanism.beneficiary)
        n += 1
    for mod in (lip, hfe):
        for nm in ("surveillance_spec", "treatment_spec"):
            f = getattr(mod, nm, None)
            if callable(f):
                s = f()
                declare(s.economic_benefit_id, s.mechanism,
                        declared_by=f"{mod.__name__}.{nm}")
                n += 1
    assert n >= 4, "the enumeration must actually reach some specs"
    assert len(all_identities()) >= 1


def test_the_registry_is_resettable_only_for_tests() -> None:
    declare("benefit:t:reset", ValueMechanism.INDIVIDUAL_HEALTH)
    assert resolve("benefit:t:reset") is not None
    reset_registry()
    assert resolve("benefit:t:reset") is None


# ══════════════════════════════════════════════════════════════════════════
# Aliases: several ids, one clinical decision
# ══════════════════════════════════════════════════════════════════════════
# MEASURED: four PGx decisions carry nine ids across three surfaces, because
# three modules each built an id from what they had — the drug, the pathway,
# the allele:drug pair. Not currently a double-book (the surfaces share no
# dedup bucket and their totals are computed separately, verified by
# intersecting the live ledger ids with the live health-economics ids:
# empty). But nothing STOPS a consumer summing them.

def test_the_alias_map_is_consistent() -> None:
    from econ.benefit_identity import ALIAS_OF, DECISION_ALIASES
    for decision, bids in DECISION_ALIASES.items():
        assert len(bids) > 1, f"{decision} lists only one id"
        assert len(set(bids)) == len(bids), f"{decision} repeats an id"
        for b in bids:
            assert ALIAS_OF[b] == decision


def test_an_id_with_no_alias_is_its_own_decision() -> None:
    from econ.benefit_identity import decision_for
    assert decision_for("benefit:hfe_hh1_management") == \
        "benefit:hfe_hh1_management"


def test_two_spellings_map_to_one_decision() -> None:
    from econ.benefit_identity import decision_for
    assert decision_for("benefit:pgx:clopidogrel") == \
        decision_for("benefit:pgx:cyp2c19_clopidogrel")


def test_the_guard_fires_on_a_deliberate_double_book() -> None:
    """THE TEST WITH TEETH. A guard that has never been shown to fire is
    indistinguishable from one that cannot."""
    from econ.benefit_identity import audit_decision_double_booking as audit
    a = audit([{"canonical_benefit_id": "benefit:pgx:clopidogrel",
                "net": 6250.0},
               {"canonical_benefit_id": "benefit:pgx:cyp2c19_clopidogrel",
                "net": 73.37}])
    assert not a["clean"]
    assert a["double_booked_decisions"]["decision:pgx:clopidogrel"] == [
        "benefit:pgx:clopidogrel", "benefit:pgx:cyp2c19_clopidogrel"]


def test_an_unvalued_alias_does_not_trip_the_guard() -> None:
    """A row that books nothing cannot double-book."""
    from econ.benefit_identity import audit_decision_double_booking as audit
    assert audit([{"canonical_benefit_id": "benefit:pgx:clopidogrel",
                   "net": 6250.0},
                  {"canonical_benefit_id":
                   "benefit:pgx:cyp2c19_clopidogrel"}])["clean"]


def test_summing_the_two_live_surfaces_would_double_book_and_the_audit_says_so() -> None:
    """The assertion is inverted, and the inversion is the point.

    This used to assert `clean` and passed for the wrong reason: `_amount`
    read four key names, none of which is the `outcome_value` that
    `health_economics._econ_record` actually writes, so every economics row
    was skipped and the audit examined only the ledger. A guard that sees one
    of two surfaces cannot report on their combination.

    With `outcome_value` readable, the audit finds what
    `DECISION_ALIASES` was written to make findable: `decision:pgx:clopidogrel`
    is reached by `benefit:pgx:clopidogrel` (economics, keyed on the drug) and
    `benefit:pgx:cyp2c19_clopidogrel` (ledger, keyed on the pathway).

    This is not a live defect -- the surfaces are never summed, and the
    same-id check below proves they do not collide directly. It is a declared
    hazard, and the correct test is that the detector SEES it, because the
    day someone sums these totals is the day it stops being hypothetical.
    """
    from econ import health_economics as he
    from econ.benefit_identity import audit_decision_double_booking as audit

    import tools.coverage_frontier_v5 as f5
    led = f5.build_ledger()
    ledger_rows = list(getattr(led, "rows", None) or led._rows)
    econ = he.analyze_health_economics(
        findings={"pgx_summary": {
            "CYP2C19": {"phenotype": "Poor Metabolizer"},
            "TPMT": {"phenotype": "Poor Metabolizer"}}}, snps_df=None)
    econ_rows = list(econ["findings_with_economics"])

    # Each surface alone is internally clean.
    assert audit(ledger_rows)["clean"], "the ledger double-books itself"
    assert audit(econ_rows)["clean"], "the economics output double-books itself"

    # Combined, the declared alias collision must be detected.
    a = audit(ledger_rows + econ_rows)
    assert a["n_valued_rows"] > audit(ledger_rows)["n_valued_rows"], (
        "economics rows are invisible to the audit again; check that _amount "
        "still reads the key _econ_record writes")
    assert not a["clean"]
    assert "decision:pgx:clopidogrel" in a["double_booked_decisions"]

    # And no id appears twice -- the surfaces alias, they do not repeat.
    assert a["repeated_decisions"] == {}, a["repeated_decisions"]



# ── A fifth live instance of the defect class, found by measurement ──────

def _book(prs_summary=None, urologic=None):
    import pandas as pd

    from econ.health_economics import analyze_health_economics
    r = analyze_health_economics(
        {"prs_summary": prs_summary or {}},
        pd.DataFrame(columns=["rsid", "genotype"]),
        urologic_result=urologic)
    return r.get("findings_with_economics", [])


_PRS_PROSTATE = {"Prostate Cancer": {"tier": "High", "percentile": 95}}
_URO_PROSTATE = {"available": True, "findings": [
    {"gene": "HOXB13", "category": "BPH/Prostate", "impact": "elevated",
     "trait": "prostate risk", "result": "risk allele", "confidence": "high"}]}


def test_one_prostate_receives_one_screening_credit():
    """REGRESSION, measured against the production aggregator, not asserted.

    `PRS_ECONOMICS["Prostate Cancer"]` and `UROLOGIC_ECONOMICS["BPH/Prostate"]`
    both book PRS-augmented PSA + MRI surveillance, off the SAME study. Neither
    declared a canonical benefit id, so dedup fell back to display strings --
    "Elevated prostate-cancer polygenic risk" against "HOXB13 - Prostate-risk
    variant - early screening" -- which share no leading token. Both survived:
    1.2 + 1.0 = 2.2 QALY for one prostate.

    Both rows were already stamped `legacy_display_string` with the reason
    "this row cannot be shown not to double-book". The stamp was correct and
    changed nothing, because a warning on a row that still books is not a
    guard. What was missing was the id.
    """
    rows = _book(_PRS_PROSTATE, _URO_PROSTATE)
    assert len(rows) == 1, (
        "one prostate, one screening schedule, one credit; got "
        f"{[r['finding'] for r in rows]}")
    # The PRS route now carries the VOI polygenic refusal, so the one credit
    # is the urologic route's; the refused route is recorded, not booked.
    from econ.health_economics import UROLOGIC_ECONOMICS
    assert sum(r.get("qaly_gain") or 0 for r in rows) == pytest.approx(
        UROLOGIC_ECONOMICS["BPH/Prostate"]["qaly_gain"])
    assert [d["category"] for d in rows[0]["duplicate_routes_collapsed"]] \
        == ["Polygenic Risk"]


def test_both_prostate_routes_carry_a_canonical_identity():
    # Asserted on each route ALONE. If only one declares the id they stop
    # colliding again, and the test above would still pass whenever a genome
    # happens to trigger just one route.
    for prs, uro in ((_PRS_PROSTATE, None), (None, _URO_PROSTATE)):
        rows = _book(prs, uro)
        assert len(rows) == 1
        assert rows[0].get("canonical_benefit_id") == "benefit:screening:prostate"
        assert rows[0].get("identity_state") == "canonical"


def test_declaring_a_shared_benefit_does_not_collapse_unrelated_rows():
    # The failure mode of the fix: an id broad enough to dedup everything.
    rows = _book({"Prostate Cancer": {"tier": "High"},
                  "Breast Cancer": {"tier": "High"}}, _URO_PROSTATE)
    ids = {r.get("canonical_benefit_id") for r in rows}
    assert len(rows) == 2, "two different cancers are two decisions"
    assert "benefit:screening:prostate" in ids
