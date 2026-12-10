# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Carrier economics routes on a declared key, not on a display string.

THE DEFECT THIS CLOSES. Carrier findings reached their cost-of-illness anchor
through `coi_key_for_finding`, which substring-scans the finding's
human-readable label against `_COI_ROUTES`. That is how
"Cystic Fibrosis carrier -- reproductive planning" -- a record its own
extractor had deliberately refused to price -- came back valued, because the
label contains the words "cystic fibrosis". A display string is not an
identifier, and renaming a label for clarity must not move money.

THE SECOND DEFECT. `_carrier_findings` used to `continue` when a disease had no
`CARRIER_ECONOMICS` entry, so 36 of 42 carrier conditions produced no record at
all -- indistinguishable in the output from a condition genuinely worth $0.
Unsupported is now a stated position with a reason.

Note what was NOT the defect: the six priced diseases match their economics
keys exactly, with zero orphans. An earlier brief described this as a key
mismatch; it is a coverage gap.
"""
from __future__ import annotations

import pandas as pd
import pytest

import econ.health_economics as HE
from econ.engine import COI_KEY_TO_PARAM
from risk.carrier import (CARRIER_COI_CANDIDATES, CARRIER_COI_KEY,
                          CARRIER_VARIANTS, coi_key_for_disease)

PRICED = set(HE.CARRIER_ECONOMICS)


# ── the declaration itself ──────────────────────────────────────────────────

def test_every_detector_disease_declares_a_routing_decision():
    """Bidirectional: no detector string undeclared, no declaration orphaned."""
    detector = {str(e["disease"]) for e in CARRIER_VARIANTS if e.get("disease")}
    assert detector - set(CARRIER_COI_KEY) == set(), "undeclared disease(s)"
    assert set(CARRIER_COI_KEY) - detector == set(), "orphan declaration(s)"
    # WAS 42. Two disease strings left with the panel rows that emitted them:
    # the mislabelled rs80357906 "185delAG" BRCA1 duplicate and the redundant
    # HFE H63D "(mild)" spelling. Both were orphan declarations afterwards.
    assert len(CARRIER_COI_KEY) == 40


def test_the_vocabulary_is_closed():
    """Any anchor must exist in econ.engine.COI_KEY_TO_PARAM. A free-form
    string here would reintroduce exactly the drift being removed."""
    vocab = set(COI_KEY_TO_PARAM)
    for disease, key in CARRIER_COI_KEY.items():
        if key is not None:
            assert key in vocab, f"{disease!r} -> {key!r} outside the vocabulary"
    for disease, key in CARRIER_COI_CANDIDATES.items():
        assert key in vocab, f"candidate {disease!r} -> {key!r}"


def test_an_unregistered_disease_raises_rather_than_returning_none():
    """Silently returning None for an unknown string is indistinguishable from
    a deliberate "no anchor", and would let a new carrier row slip in unpriced
    and unnoticed."""
    with pytest.raises(KeyError) as e:
        coi_key_for_disease("Some Condition Added Next Week")
    assert "no declared coi_key" in str(e.value)


def test_candidates_are_inert():
    """Recording where an anchor would plausibly apply must not activate it:
    each would create value that does not exist today and needs its own
    evidence review."""
    for disease in CARRIER_COI_CANDIDATES:
        assert CARRIER_COI_KEY[disease] is None, (
            f"{disease!r} candidate has been activated without review")


# ── requirement 1: the supported pathways still route ──────────────────────

@pytest.mark.parametrize("disease,expected", [
    ("Hereditary Hemochromatosis (HH, type 1)", "IronOverload"),
    ("Celiac Disease Susceptibility", "Celiac"),
    ("Broad Autoimmunity Susceptibility (T1D, RA, lupus, Graves')", "Autoimmune"),
    ("Hereditary Breast/Colon/Prostate/Kidney Cancer Susceptibility", "Pathogenic"),
    ("Venous Thromboembolism (VTE) Susceptibility", None),   # anchor retired
    ("Cystic Fibrosis", None),          # priced from the curated CF table
])
def test_the_six_priced_diseases_route_as_declared(disease, expected):
    assert disease in PRICED
    assert coi_key_for_disease(disease) == expected


def test_the_vte_anchor_is_retired_not_re_proxied():
    """RESOLVED ON EVIDENCE, not on the size of the number.

    The old mapping routed venous thromboembolism to `CAD` -> `coi_mace`, an
    ARTERIAL event anchor at $85,000. The cost mismatch alone would justify
    re-anchoring; what forbids any anchor is the intervention. EGAPP (2011)
    recommends against testing asymptomatic relatives for primary
    prophylaxis, because major bleeding on warfarin runs 1-3%/yr against
    under 1%/yr thrombosis in the lowest-risk heterozygote. The model was
    booking the benefit arm of an intervention rejected precisely because its
    harm arm dominates, with no bleeding term at all.

    And there is nothing correct to re-anchor to: no VTE cost or utility
    parameter exists in the registry, so C_UNMODELED_PENDING_EVIDENCE is the
    only available disposition.
    """
    assert coi_key_for_disease(
        "Venous Thromboembolism (VTE) Susceptibility") is None
    # the arterial anchor still exists and is still wrong for this endpoint
    assert COI_KEY_TO_PARAM["CAD"][0] == "coi_mace"
    # and no VTE-specific parameter has appeared to re-anchor to
    from econ import params as _p
    names = {n.lower() for n in dir(_p)} | set(
        getattr(_p, "PARAMS", {}) if isinstance(getattr(_p, "PARAMS", None), dict) else {})
    assert not any("vte" in str(n).lower() or "thromboemb" in str(n).lower()
                   for n in names), (
        "a VTE parameter now exists; revisit A_BUILD_VTE_PATHWAY")


def test_retiring_the_vte_anchor_preserves_the_withheld_figures():
    """Zeroing a value and erasing the evidence a value was computed are
    different acts. The curated het/hom distinction survives in the audit
    trail even though the active value is zero -- which also happens to
    preserve a distinction the registry overwrite was erasing."""
    import pandas as pd
    from risk.carrier import CARRIER_VARIANTS, analyze_carriers

    # Driven through the REAL production path rather than a hand-built record.
    # `registry_basis` is now "eligibility-refused" because the clinical-state
    # layer refuses the finding before routing is even consulted -- a stronger
    # refusal than "no anchor is declared". What this test protects is
    # unchanged: the active value is zero and the curated het/hom distinction
    # survives in the audit trail.
    row = next(r for r in CARRIER_VARIANTS if r["rsid"] == "rs6025")
    alt = str(row["pathogenic_allele"])
    other = "ACGT".replace(alt.upper(), "")[0]
    for copies, expected in ((2, 35_000.0), (1, 10_000.0)):
        gt = alt * 2 if copies == 2 else alt + other
        cr = analyze_carriers(pd.DataFrame({"genotype": [gt]}, index=["rs6025"]))
        res = HE.analyze_health_economics({}, pd.DataFrame(), carrier_result=cr)
        rows = [f for f in (res.get("findings_with_economics")
                            or res.get("findings") or [])
                if f.get("category") == "Carrier Screening"]
        assert rows
        for f in rows:
            # withheld, not zero: a refused row is "not valued" (2026-10-21)
            assert f["outcome_value"] is None
            assert f.get("registry_basis") in ("eligibility-refused",
                                               "no-declared-anchor")
            assert f.get("curated_outcome_value") == pytest.approx(expected)


# ── requirement 2: unsupported is explicit, not $0 ─────────────────────────

def _carrier_result(disease: str, gene: str = "GENE", dosage: int = 1) -> dict:
    rec = {"disease": disease, "gene": gene, "variant": "v1",
           "rsid": "rs1", "dosage": dosage}
    return {"carriers": [rec], "affected": [], "not_carriers": [],
            "untested": [], "unresolved": [], "untestable": []}


def test_an_unsupported_carrier_disease_yields_a_visible_unmodeled_record():
    out = HE._carrier_findings(_carrier_result("Tay-Sachs Disease", "HEXA"))
    assert out, "an unsupported disease produced no record at all"
    rec = out[0]
    assert rec["outcome_value"] == 0.0
    assert rec.get("not_valued_reason"), "unsupported must state a reason"
    assert "not an estimate of zero" in rec["not_valued_reason"]
    assert rec["declared_coi_key"] is None


@pytest.mark.parametrize("disease", [
    "Sickle Cell Disease", "Lynch Syndrome (HNPCC)", "Wilson Disease",
    "Phenylketonuria", "Hereditary Breast/Ovarian Cancer"])
def test_unsupported_diseases_do_not_silently_vanish(disease):
    out = HE._carrier_findings(_carrier_result(disease))
    assert out, f"{disease!r} produced no record"
    assert all(r["outcome_value"] == 0.0 for r in out)


# ── requirement 3: a declared None cannot fall through ─────────────────────

def test_a_declared_none_terminates_routing_instead_of_substring_matching():
    """The critical guard. "Cystic Fibrosis carrier — no economic anchor"
    still contains "cystic fibrosis", so the prose scan would still match it.
    """
    rec = HE._unsupported_carrier_record(
        {"gene": "CFTR", "variant": "F508del"}, "Cystic Fibrosis")
    assert HE.coi_key_for_finding(rec["finding"], "Carrier Screening") \
        == "Pathogenic", "prose scan no longer matches; guard not load-bearing"
    res = HE.analyze_health_economics(
        {}, pd.DataFrame(),
        carrier_result=_carrier_result("Tay-Sachs Disease", "HEXA"))
    found = [f for f in (res.get("findings_with_economics")
                         or res.get("findings") or [])
             if "declared_coi_key" in f]
    assert found, "no carrier record carried a declared key into the registry"
    for f in found:
        if f["declared_coi_key"] is None:
            assert f["outcome_value"] is None, f["finding"]   # withheld, not zero
            assert f.get("registry_basis") in (
                "no-declared-anchor", "not-valued-by-policy"), \
                f"{f['finding']}: basis {f.get('registry_basis')!r}"


def test_a_record_that_never_declared_a_key_keeps_the_legacy_route():
    """Migration must be opt-in: `""` omits the field so unmigrated callers
    are untouched."""
    plain = HE._econ_record("f", "b", 0.0, 0.0, "low")
    assert "declared_coi_key" not in plain


# ── requirement 4: a policy refusal overrides a valid key ──────────────────

def test_not_valued_reason_overrides_an_otherwise_valid_anchor():
    """Ordering matters: the refusal guard must run before routing, or a
    perfectly valid anchor would reprice a record the extractor declined."""
    res = HE.analyze_health_economics(
        {}, pd.DataFrame(),
        family_planning_result={"available": True, "recessive_items": [{
            "disease": "Cystic Fibrosis", "gene": "CFTR",
            "partner_carrier_freq": 0.04, "child_clinical_risk": 0.01}]})
    fps = [f for f in (res.get("findings_with_economics")
                       or res.get("findings") or [])
           if f.get("category") == "Family Planning"]
    assert fps
    for f in fps:
        assert f["outcome_value"] is None, f["finding"]   # withheld, not zero
        assert f.get("registry_basis") == "not-valued-by-policy"


# ── requirement 5: a rename cannot silently reroute ────────────────────────

def test_renaming_a_disease_cannot_silently_change_economic_routing():
    """The whole point. Routing reads a declared key, so a relabelled disease
    is an unregistered one and raises -- rather than quietly resolving to
    whatever anchor its new prose happens to match."""
    renamed = "Hereditary Hemochromatosis (type 1, British spelling)"
    assert renamed not in CARRIER_COI_KEY
    with pytest.raises(KeyError):
        coi_key_for_disease(renamed)
    # and the prose scan WOULD have matched something for such a label
    assert HE.coi_key_for_finding("Cystic Fibrosis renamed anything",
                                  "Carrier Screening") == "Pathogenic"
