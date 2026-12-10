# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Canonical reproductive economics: components, probability tree, scenarios.

The rule these tests enforce is that no component may be silently zero, no
probability may apply asymmetrically to cost and health, and no single point
estimate may be presented where the evidence supports only a range.
"""

from __future__ import annotations

import json
import pathlib

import pytest

from econ.reproductive_canonical import (CANONICAL_RECORDS, CFTR_RECORD,
                                         CostComponent, EvidenceTier,
                                         HealthComponent, PriceBasis,
                                         ProbabilityBasis, ReproductiveRecord,
                                         scenarios, waterfall)
from tools.dev.pipeline_source import run_source

WTP = 100_000.0


# ── the structural bug this module exists to fix ─────────────────────────────
def test_probability_applies_symmetrically_to_cost_and_health():
    """THE FIX. The retired path weighted cost by `p_carrier x p_child` and
    QALYs by `p_child` alone, in the same record, inflating the implied QALY
    value by `1/p_carrier` -- 25x at a 4% carrier frequency. Cost and health
    arise from one affected-child event and take one weight.
    """
    base = CFTR_RECORD.evaluate(wtp=WTP)
    c0, q0 = base["expected_cost_averted"], base["expected_qaly"]

    halved = ReproductiveRecord(
        **{**CFTR_RECORD.__dict__,
           "probability": ProbabilityBasis(
               **{**CFTR_RECORD.probability.__dict__,
                  "partner_carrier": CFTR_RECORD.probability.partner_carrier / 2})})
    h = halved.evaluate(wtp=WTP)

    # Both must halve. Neither may move alone.
    assert h["expected_cost_averted"] == pytest.approx(c0 / 2, rel=1e-4)
    assert h["expected_qaly"] == pytest.approx(q0 / 2, rel=1e-4)
    # And the ratio between them is invariant to the probability.
    # rel tolerance accommodates the 6-dp rounding in `evaluate`, and is still
    # four orders tighter than the 25x distortion the old asymmetry produced.
    assert (h["expected_qaly"] / h["expected_cost_averted"]
            == pytest.approx(q0 / c0, rel=1e-3))


@pytest.mark.parametrize("factor", [0.25, 0.5, 2.0, 4.0])
def test_scaling_any_probability_factor_scales_both_terms(factor):
    """Not just partner frequency -- every factor in the tree."""
    base = CFTR_RECORD.evaluate(wtp=WTP)
    for fld in ("partner_carrier", "penetrance", "uptake"):
        rec = ReproductiveRecord(
            **{**CFTR_RECORD.__dict__,
               "probability": ProbabilityBasis(
                   **{**CFTR_RECORD.probability.__dict__,
                      fld: getattr(CFTR_RECORD.probability, fld) * factor})})
        r = rec.evaluate(wtp=WTP)
        assert r["expected_cost_averted"] == pytest.approx(
            base["expected_cost_averted"] * factor, rel=1e-4), fld
        assert r["expected_qaly"] == pytest.approx(
            base["expected_qaly"] * factor, rel=1e-4), fld


def test_an_unknown_probability_factor_yields_no_number():
    """A missing factor must not default to 1.0 and quietly price the record."""
    rec = ReproductiveRecord(
        **{**CFTR_RECORD.__dict__,
           "probability": ProbabilityBasis(
               **{**CFTR_RECORD.probability.__dict__, "uptake": None})})
    r = rec.evaluate(wtp=WTP)
    assert r["weight"] is None
    assert r["nmb"] is None
    assert r["expected_cost_averted"] is None


# ── unknown is not zero ──────────────────────────────────────────────────────
def test_a_missing_component_is_reported_missing_not_zero():
    """Zero asserts a measurement. Unknown admits there isn't one."""
    r = CFTR_RECORD.evaluate(wtp=WTP)
    missing = set(r["missing_components"])
    assert "supportive_palliative_care" in missing
    assert "life_year_loss" in missing
    for c in r["cost_components"]:
        if c["label"] in missing:
            assert c["pv"] is None, f"{c['label']} must be None, not 0"
            assert c["tier"] == EvidenceTier.MISSING.value


def test_every_known_component_carries_provenance():
    """A component that contributes dollars must say where they came from."""
    for c in CFTR_RECORD.costs + CFTR_RECORD.decision_costs + CFTR_RECORD.acting_costs:
        if not c.is_known:
            continue
        assert c.tier is not EvidenceTier.MISSING, c.label
        assert c.currency_year or c.tier is EvidenceTier.ASSUMPTION, c.label
        if c.tier is not EvidenceTier.ASSUMPTION:
            assert c.source_ids, f"{c.label} has no source_ids"
        assert c.notes.strip(), c.label


def test_the_assumption_tier_component_is_labelled_as_such():
    """The QALY term drives roughly a seventh of the value and is uncited.
    That has to be visible, not buried."""
    q = next(h for h in CFTR_RECORD.health if h.label == "qaly_loss")
    assert q.tier is EvidenceTier.ASSUMPTION
    assert not q.source_ids
    assert "ASSUMPTION" in q.notes


# ── list price is a lever, not a finding ─────────────────────────────────────
def test_net_price_factor_scales_only_list_priced_components():
    """Published cost-of-illness figures are not list prices and must not be
    discounted as if they were."""
    full = CFTR_RECORD.evaluate(wtp=WTP)
    half = CFTR_RECORD.evaluate(wtp=WTP, net_price_factor=0.5)
    by_label = {c["label"]: c["pv"] for c in full["cost_components"]}
    half_by = {c["label"]: c["pv"] for c in half["cost_components"]}
    assert half_by["modulator_acquisition"] == pytest.approx(
        by_label["modulator_acquisition"] / 2)
    for lbl in ("disease_management_nondrug",
                "standard_of_care_drugs_nonmodulator"):
        assert half_by[lbl] == by_label[lbl], lbl


# ── scenarios and structural uncertainty ─────────────────────────────────────
def test_scenarios_span_the_structural_range_and_name_no_reference():
    s = scenarios(CFTR_RECORD)
    for k in ("conservative_published_costs_only", "conservative_plus_qaly",
              "estimated_net_price_50pct", "upper_list_price"):
        assert s[k]["nmb"] is not None and s[k]["why"].strip()
    rng = s["_range"]
    assert rng["low"] < rng["high"]
    assert rng["ratio"] > 5, "the structural spread is the point"
    # No reference case may be asserted while the evidence does not support one.
    assert rng["reference_case"] is None
    assert len(rng["why_no_reference"]) > 100
    assert rng["structural_uncertainty_not_in_psa"] is True


def test_scenarios_are_not_pooled_into_a_distribution():
    """Averaging a published-cost structure with a list-price structure would
    produce a number no source supports."""
    s = scenarios(CFTR_RECORD)
    assert "mean" not in s and "median" not in s
    assert "_range" in s and "low" in s["_range"] and "high" in s["_range"]


def test_the_conservative_scenario_rests_on_no_list_price(): 
    s = scenarios(CFTR_RECORD)["conservative_published_costs_only"]
    assert "modulator_acquisition" not in s["counts"]
    assert any("list" in x for x in s["excludes"])
    by = {c.label: c for c in CFTR_RECORD.costs}
    for lbl in s["counts"]:
        assert by[lbl].price_basis is not PriceBasis.LIST


# ── the waterfall ────────────────────────────────────────────────────────────
def test_waterfall_attributes_the_whole_movement():
    rows = waterfall(CFTR_RECORD)
    assert len(rows) >= 6
    # Deltas after the first must sum to the final running total.
    start = rows[0][2]
    assert start + sum(d for _, d, _ in rows[1:]) == pytest.approx(
        rows[-1][2], abs=1.0)
    labels = " ".join(r[0] for r in rows)
    for mech in ("symmetric weighting", "treatment-era", "omitted components",
                 "QALY", "decision cost"):
        assert mech in labels, mech


def test_treatment_era_is_the_dominant_driver():
    """The answer to 'what moves this from ~$1.6k to ~$61k'. If some other
    step ever dominates, the narrative in the report is stale."""
    rows = waterfall(CFTR_RECORD)
    deltas = {lbl: d for lbl, d, _ in rows[1:]}
    era = next(v for k, v in deltas.items() if "treatment-era" in k)
    assert era == max(deltas.values())
    assert era / sum(abs(v) for v in deltas.values()) > 0.5


# ── historical scenarios are comparisons, not targets ────────────────────────
def test_frozen_scenarios_are_labelled_as_history_not_targets():
    p = pathlib.Path("tests/fixtures/reproductive_scenarios_2026_09_09.json")
    d = json.loads(p.read_text(encoding="utf-8"))
    assert "NOT TARGETS" in d["_note"]
    s = d["scenarios"]
    assert s["A_averted_list"]["nmb"] == pytest.approx(58_096.71, abs=0.5)
    assert s["E_affected_child_cost"]["nmb"] == pytest.approx(1_564.23, abs=0.5)
    # The frozen list-price scenario is NOT the canonical answer, and the
    # canonical model differs from it because components were added.
    canon = CFTR_RECORD.evaluate(wtp=WTP)["nmb"]
    assert canon != pytest.approx(s["A_averted_list"]["nmb"], abs=1.0)
    assert canon > s["A_averted_list"]["nmb"], (
        "adding the omitted components should RAISE the figure")


def test_every_canonical_record_gets_the_full_treatment():
    """The original form of this test asserted CFTR was the ONLY record, to
    stop a half-migration leaving two truth sources. Three more landed on
    2026-09-22, so the guard now enforces the thing that rule protected --
    that every record is fully specified -- rather than freezing the count.

    A record that reaches CANONICAL_RECORDS without a probability weight, a
    conservative arm, or declared missing components would be exactly the
    half-migration the original test feared.
    """
    from econ.reproductive_canonical import conservative_labels, scenarios
    assert len(CANONICAL_RECORDS) >= 4, "records were removed, not added"
    for gene, rec in CANONICAL_RECORDS.items():
        assert rec.gene == gene, f"{gene} keyed against {rec.gene}"
        assert rec.probability.weight is not None, (
            f"{gene}: incomplete probability tree, so no expected value can "
            f"be formed")
        assert conservative_labels(rec), (
            f"{gene}: no component rests on an observed cost study, so the "
            f"conservative arm would be empty")
        sc = scenarios(rec)
        assert "_unavailable" not in sc, f"{gene}: {sc['_unavailable']}"
        assert sc["_range"]["reference_case"] is None, (
            f"{gene} names a reference case; selection is the reporter's "
            f"judgment, not the record's")
        # Every unknown component must be declared, never silently zero.
        for c in rec.costs:
            assert c.is_known or c.notes, (
                f"{gene}/{c.label}: missing with no stated reason")


def test_a_record_with_no_observed_cost_is_refused_not_ranged():
    """A range computed over an empty conservative arm is a range over
    nothing. It must refuse rather than return zeros that look like a floor.
    """
    from econ.reproductive_canonical import (CostComponent, EvidenceTier,
                                             PriceBasis, ProbabilityBasis,
                                             ReproductiveRecord, scenarios)
    bare = ReproductiveRecord(
        condition="x", gene="XX", finding_class="x",
        economic_construct="x", basis="x",
        probability=ProbabilityBasis(partner_carrier=0.01,
                                     partner_carrier_basis="t",
                                     penetrance=1.0, uptake=1.0),
        costs=(CostComponent(label="only_a_list_price", one_time_usd=1000.0,
                             tier=EvidenceTier.PUBLISHED_LIST_PRICE,
                             price_basis=PriceBasis.LIST),))
    sc = scenarios(bare)
    assert "_unavailable" in sc
    assert "_range" not in sc


def test_the_legacy_single_figure_is_labelled_superseded():
    """An unlabelled `total_nmb` beside a range is a second truth source in
    the payload built to remove them. The legacy figure may stay for
    continuity only if it says which scenario it is.
    """
    import inspect

    import pipeline
    src = run_source()
    assert "total_nmb_basis" in src
    assert "total_nmb_is_reference_case" in src
    i = src.index("total_nmb_basis")
    window = src[i:i + 700]
    assert "SUPERSEDED" in window
    assert "list price" in window
    assert "not a reference case" in window


# ── anti-invention ratchet ────────────────────────────────────────────────
def test_every_priced_component_cites_a_source():
    """THE RATCHET THIS FILE MOST NEEDS.

    A 2026-08-20 audit of this repository found 65% of economic parameters
    were invented -- numbers with no citation that read exactly like numbers
    with one. The invariant is not "everything is cited": an assumption is
    legitimate. It is that a number must never PASS AS EVIDENCE. So a priced
    component must either cite a source or declare ASSUMPTION tier, and an
    assumption must say in its notes that it is uncited.

    (Written stricter first, which flagged CFTR/genetic_counselling -- a $400
    figure already correctly marked ASSUMPTION and already saying "Uncited in
    its own table". The code was honest and the test was wrong.)
    """
    unsourced = []
    for gene, rec in CANONICAL_RECORDS.items():
        for c in tuple(rec.costs) + tuple(rec.decision_costs) + tuple(rec.acting_costs):
            if not c.is_known or c.source_ids:
                continue
            if c.tier is EvidenceTier.ASSUMPTION and c.notes:
                continue          # declared, not disguised
            unsourced.append(f"{gene}/{c.label} at tier {c.tier.value}")
    assert not unsourced, (
        f"priced components that neither cite a source nor declare "
        f"themselves assumptions: {unsourced}")


def test_no_priced_component_claims_a_published_tier_without_a_pmid():
    """The sharper half of the rule above: claiming PUBLISHED_COST_OF_ILLNESS
    or PUBLISHED_CUA is a claim about evidence, and it must be checkable."""
    bad = []
    for gene, rec in CANONICAL_RECORDS.items():
        for c in tuple(rec.costs) + tuple(rec.decision_costs) + tuple(rec.acting_costs):
            if not c.is_known:
                continue
            if c.tier in (EvidenceTier.PUBLISHED_COST_OF_ILLNESS,
                          EvidenceTier.PUBLISHED_CUA) and not c.source_ids:
                bad.append(f"{gene}/{c.label}")
    assert not bad, f"published tier claimed with no source: {bad}"


def test_health_components_are_sourced_or_declared_assumptions():
    """A utility may be an assumption -- several here are -- but it must SAY
    so through its tier. An unsourced component at a published tier is a
    claim to evidence that does not exist."""
    bad = []
    for gene, rec in CANONICAL_RECORDS.items():
        for h in rec.health:
            if h.is_known and not h.source_ids and h.tier not in (
                    EvidenceTier.ASSUMPTION, EvidenceTier.MISSING):
                bad.append(f"{gene}/{h.label} claims {h.tier.value}")
    assert not bad, bad


def test_list_prices_are_never_in_the_conservative_arm():
    """A list price is a published market fact, not an observation of what
    anyone paid. Letting one into the conservative floor would make the floor
    the very thing the scenario range exists to bracket."""
    from econ.reproductive_canonical import conservative_labels
    for gene, rec in CANONICAL_RECORDS.items():
        cons = conservative_labels(rec)
        for c in rec.costs:
            if c.price_basis is PriceBasis.LIST:
                assert c.label not in cons, (
                    f"{gene}/{c.label} is a list price inside the "
                    f"conservative arm")


def test_transferred_parameters_say_they_are_transferred():
    """Three records reuse the CFTR uptake figure because uptake is a
    property of the screening program, not the disease. That is defensible
    ONLY while it is visible -- an unlabelled transfer is indistinguishable
    from a measurement."""
    for gene, rec in CANONICAL_RECORDS.items():
        basis = rec.probability.uptake_basis
        if rec.probability.uptake is not None and gene != "CFTR":
            assert "TRANSFERRED" in basis, (
                f"{gene} reuses an uptake figure without saying so")


def test_records_state_whether_a_missing_qaly_understates_the_case():
    """SMN1 and HBB omit health and therefore UNDERSTATE. PAH omits it
    because newborn screening already averts the health burden, so its
    omission is correct. Same structure, opposite meaning -- a reader must be
    able to tell which, or they will 'correct' for a gap that is not there.
    """
    # SMN1 still omits health entirely and must say so.
    assert "COSTS ONLY" in (CANONICAL_RECORDS["SMN1"].notes or ""), (
        "SMN1 omits health without flagging the understatement")
    # HBB no longer does -- PMID:37719105 supplied it on 2026-09-22 -- so it
    # must NOT still claim to be costs-only, or the note contradicts the data.
    hbb = CANONICAL_RECORDS["HBB"]
    qaly = [h for h in hbb.health if h.is_known and "qaly" in h.label]
    assert qaly, "HBB lost its sourced health term"
    assert "NO LONGER COSTS ONLY" in (hbb.notes or ""), (
        "HBB carries a sourced QALY but still reads as costs-only")
    pah = CANONICAL_RECORDS["PAH"]
    assert "not health loss" in (pah.notes or "").lower(), (
        "PAH must say its missing health term is correct, not a gap")


def test_ancestry_conditional_records_say_so():
    """HBB uses the African-American carrier frequency, ten-fold above the
    registered European one. Quoted as a population average it would be
    badly wrong."""
    hbb = CANONICAL_RECORDS["HBB"]
    assert "ANCESTRY-CONDITIONAL" in (hbb.notes or "")
    assert "0.008" in hbb.probability.partner_carrier_basis, (
        "the contrasting frequency should be stated, not just alluded to")


# ── ancestry conditioning ─────────────────────────────────────────────────
def test_carrier_frequency_is_conditioned_on_ancestry():
    """HBB carrier frequency is 0.083 in African-American ancestry and 0.008
    European -- a ten-fold spread, and the largest single lever in the tree.
    A record evaluated against its written-in default reports the wrong
    expected value for everyone it was not written for.
    """
    hbb = CANONICAL_RECORDS["HBB"]
    aa = scenarios(hbb, ancestry="African American")["_range"]
    eu = scenarios(hbb, ancestry="European")["_range"]
    assert aa["carrier_freq_used"] == 0.083
    assert eu["carrier_freq_used"] == 0.008
    assert aa["low"] > eu["low"] * 5, (
        f"a ten-fold carrier-frequency difference produced only "
        f"{aa['low']:.0f} vs {eu['low']:.0f}")
    assert aa["carrier_freq_is_ancestry_specific"]


def test_unresolved_ancestry_takes_the_floor_not_the_default():
    """THE UNSAFE DEFAULT THIS GUARDS.

    Records carry the frequency they were written around -- 0.083 for HBB,
    the highest on the panel. Falling back to that when ancestry fails to
    resolve would hand the MAXIMUM expected value to every unresolved sample,
    picking the largest number in the record by accident.
    """
    hbb = CANONICAL_RECORDS["HBB"]
    unresolved = scenarios(hbb, ancestry="Not A Real Ancestry")["_range"]
    assert unresolved["carrier_freq_used"] == 0.008, "fell back to the default"
    assert not unresolved["carrier_freq_is_ancestry_specific"]
    lowest = min(hbb.probability.partner_carrier_by_ancestry.values())
    assert unresolved["carrier_freq_used"] == lowest


def test_not_asking_for_ancestry_leaves_behaviour_unchanged():
    """`ancestry=None` means the caller did not ask to condition, which must
    stay arithmetically identical for every caller predating the field."""
    cftr = scenarios(CANONICAL_RECORDS["CFTR"])
    # 2026 dollars, the costs too (review 2026-11-18, L2-03): each component is restated from its `currency_year`, and the 2016 EUR
    # and 2023 AUD figures convert at the G.5A rates (they were fixed at 1.107 and 0.65, unrestated). Was 2,464.24, then 3,328.84.
    # B11 (2026-11-24) charges the cost of acting in every scenario, 891.17 for CFTR at the default carrier frequency (0.04 x 0.667 x the
    # restated 29,609 USD IVF with PGT-M price): 3,328.84 - 891.17.
    assert cftr["conservative_published_costs_only"]["nmb"] == pytest.approx(
        2437.67, abs=0.01)
    # D-038 moved only the QALY term (60,947.70 -> 62,512.91); restating the costs from their years gives 64,456.41, and charging the cost of acting 63,565.24
    assert cftr["upper_list_price"]["nmb"] == pytest.approx(63565.24, abs=0.01)


def test_the_pipeline_passes_ancestry_rather_than_defaulting():
    """A conditioning mechanism nothing calls conditions nothing."""
    import inspect

    import pipeline
    src = run_source()
    # The stage builds each gene's scenarios in its own loop step since
    # 2026-11-22 (lane B, B3), so one record without a range cannot drop the
    # others; the call is anchored on `_cscen(r, ...` there.
    i = src.index("_s = _cscen(r,")
    assert "ancestry=_anc" in src[i:i + 60], (
        "the canonical scenarios are built without passing ancestry")


def test_every_ancestry_table_matches_the_carrier_frequency_registry():
    """The tables here are copies. A copy that drifts from its source is
    worse than no copy, because it still looks authoritative."""
    from risk.family_planning import _RECESSIVE_CARRIER_FREQ as REG
    for gene, rec in CANONICAL_RECORDS.items():
        table = rec.probability.partner_carrier_by_ancestry
        if not table:
            continue
        assert gene in REG, f"{gene} has an ancestry table but no registry row"
        for anc, freq in table.items():
            assert REG[gene]["freq"].get(anc) == freq, (
                f"{gene}/{anc}: canonical record says {freq}, registry says "
                f"{REG[gene]['freq'].get(anc)}")


def test_a_published_cua_total_is_not_discounted_twice():
    """A Markov model reporting "1.96 QALYs, 3% discount" has already
    discounted. Re-annuitizing it here would silently shrink a sourced
    number, so `discounted_total` passes through untouched."""
    from econ.reproductive_canonical import HealthComponent
    h = HealthComponent(label="qaly_loss", discounted_total=1.96,
                        tier=EvidenceTier.PUBLISHED_CUA,
                        source_ids=("PMID:37719105",))
    assert h.is_known
    assert h.present_value(rate=0.03) == pytest.approx(1.96)
    assert h.present_value(rate=0.10) == pytest.approx(1.96), (
        "an already-discounted total must not move with the rate")


def test_a_discounted_total_cannot_be_paired_with_per_year():
    """Supplying both is the double-discount bug in declarative form."""
    from econ.reproductive_canonical import HealthComponent
    with pytest.raises(ValueError, match="twice"):
        HealthComponent(label="qaly_loss", discounted_total=1.96,
                        per_year=0.3, years=20)
