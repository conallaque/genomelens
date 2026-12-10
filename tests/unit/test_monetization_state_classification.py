# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Method states: what kind of economic object each row is, read, never guessed.

`econ/qualification/monetization_state.py` gives every economic row one
method state so that "not priced" stops being one bucket, and its assessment
turns any unexplained zero into an INCOMPLETE assessment rather than a
conclusion (project, 2026-09-26). The rules these tests hold: an explicit state
wins and an unknown one is UNCLASSIFIED; decision keys map to the method
their value comes from; reasons match on their start; a legacy row that a
priced decision already covers is counted there, not again; and the
assessment names why each unquantified pathway is open, once. Synthetic rows
only.
"""
from __future__ import annotations

import pytest

from econ.qualification.monetization_state import (
    LEGITIMATE_ZERO,
    PRICED,
    UNPRICED,
    VALUED_OUTSIDE_TOTAL,
    State,
    assessment,
    classify_decision,
    classify_exclusion,
    classify_legacy,
    inventory,
    merge_inventories,
    render_counts,
)

# ── an explicit state wins; an unknown one is never guessed ───────────────


def test_an_explicit_method_wins_over_what_the_key_would_suggest() -> None:
    row = {"decision": "clopidogrel", "method": State.DEMONSTRATED_NULL.value}
    assert classify_decision(row) is State.DEMONSTRATED_NULL
    assert classify_exclusion({"reason": "refused: no call",
                               "method": State.EVIDENCE_INSUFFICIENT.value}) \
        is State.EVIDENCE_INSUFFICIENT
    assert classify_legacy({"reason": "recessive carrier",
                            "state": State.FAMILY_CASCADE.value}) \
        is State.FAMILY_CASCADE


def test_an_unknown_method_is_unclassified_rather_than_read_from_the_key() -> None:
    assert classify_decision({"decision": "warfarin", "method": "PRICED_BY_HUNCH"}) \
        is State.UNCLASSIFIED
    assert classify_exclusion({"reason": "refused", "method": "SOMETHING"}) \
        is State.UNCLASSIFIED
    assert classify_legacy({"reason": "recessive carrier", "state": "SOMETHING"}) \
        is State.UNCLASSIFIED


def test_an_unknown_drug_response_method_is_unclassified_rather_than_an_error() -> None:
    inv = inventory({"drug_response": [{"gene": "TPMT", "method": "PRICED_BY_HUNCH",
                                        "nmb": 40.0},
                                       {"gene": "NUDT15", "nmb": 10.0}]})
    assert _states(inv) == {"TPMT": State.UNCLASSIFIED.value,
                            "NUDT15": State.RECONSTRUCTED.value}
    assert inv["n_unclassified"] == 1 and inv["n_priced"] == 1


# ── decision keys and the method their value comes from ───────────────────

@pytest.mark.parametrize("row", [
    {"decision": "warfarin", "basis": "measured null"},
    {"decision": "clopidogrel", "status": "MEASURED NULL"},
    {"decision": "wellness_vitamin_d"},
])
def test_a_measured_null_is_a_demonstrated_null_whatever_its_key(row) -> None:
    assert classify_decision(row) is State.DEMONSTRATED_NULL


@pytest.mark.parametrize("key,state", [
    ("carrier_hh_iron_overload", State.NATURAL_HISTORY),
    ("carrier_palb2_breast", State.NATURAL_HISTORY),
    ("carrier_xl_g6pd", State.NATURAL_HISTORY),
    ("carrier_cftr_partner", State.DIRECT_CEA),
    ("bennette_panel", State.DIRECT_CEA),
    ("prs_cad_statin", State.DIRECT_CEA),
])
def test_carrier_and_score_decisions_take_the_method_of_their_family(key, state) -> None:
    assert classify_decision({"decision": key}) is state


def test_a_future_drug_start_is_option_value_unless_planned_at_intake() -> None:
    assert classify_decision({"decision": "clopidogrel"}) is State.OPTION_VALUE
    assert classify_decision({"decision": "clopidogrel", "intake": "planned"}) \
        is State.RECONSTRUCTED
    assert classify_decision({"decision": "warfarin", "intake": "planned"}) \
        is State.DIRECT_CEA


def test_a_ten_year_variant_inherits_the_method_of_its_base_decision() -> None:
    assert classify_decision({"decision": "dpyd_after_10y"}) is State.OPTION_VALUE
    assert classify_decision({"decision": "dpyd_after_10y", "intake": "planned"}) \
        is State.DIRECT_CEA
    # the declared base is read before the display key
    assert classify_decision({"decision": "something_after_10y",
                              "decision_base": "isoniazid",
                              "intake": "planned"}) is State.RECONSTRUCTED


def test_a_decision_no_rule_knows_is_unclassified() -> None:
    assert classify_decision({"decision": "synthetic_unknown_decision"}) \
        is State.UNCLASSIFIED
    assert classify_decision({}) is State.UNCLASSIFIED


# ── reasons match on their start ──────────────────────────────────────────

def test_an_exclusion_reason_matches_on_its_start_ignoring_case_and_spacing() -> None:
    assert classify_exclusion(
        {"reason": "  Duplicate of a finding already counted (BRCA2)"}) \
        is State.COUNTED_ELSEWHERE
    assert classify_exclusion(
        {"reason": "Valued only in a stated clinical context: surgery"}) \
        is State.CONTEXT_CONDITIONAL
    assert classify_exclusion(
        {"reason": "see note: duplicate of a finding already counted"}) \
        is State.UNCLASSIFIED, "a phrase in the middle of a reason is not its start"
    assert classify_exclusion({}) is State.UNCLASSIFIED


def test_a_counted_elsewhere_legacy_row_for_a_modifier_is_modifier_only() -> None:
    owned = "pathway is owned by the pgx route"
    assert classify_legacy({"reason": owned, "finding": "CYP2C19 *17"}) \
        is State.COUNTED_ELSEWHERE
    assert classify_legacy({"reason": owned, "finding": "F5 R506Q",
                            "decision": "a modifying allele of F2"}) \
        is State.MODIFIER_ONLY
    # the marker turns only a counted-elsewhere row into a modifier
    assert classify_legacy({"reason": "susceptibility allele: association",
                            "finding": "modifier_allele of APOE"}) \
        is State.EVIDENCE_INSUFFICIENT


# ── the inventory ─────────────────────────────────────────────────────────

def _states(inv: dict) -> dict[str, str]:
    return {r["label"]: r["state"] for r in inv["rows"]}


def test_each_section_of_a_modeled_total_carries_its_own_state() -> None:
    mt = {
        "conditions": [{"condition": "cond_a", "nmb": 900.0}],
        "drug_response": [{"gene": "TPMT", "nmb": 40.0},
                          {"label": "dr_labeled", "method": State.DIRECT_CEA.value,
                           "nmb": 10.0}],
        "no_change_in_care": [{"gene": "MTHFR"}],
        "conditional": [{"decision": "cond_key", "value_if_context": 77.0}],
        "reproductive_information": [{"gene": "CFTR"}],
        "reproductive_unresolved": [{"gene": "SMN1"}],
        "family_cascade": [{"decision": "cascade_a", "value_to_relatives": 12.0}],
        "other_beneficiaries": [{"key": "cascade_b", "value": 5.0}],
    }
    inv = inventory(mt)
    assert _states(inv) == {
        "cond_a": State.RECONSTRUCTED.value, "TPMT": State.RECONSTRUCTED.value,
        "dr_labeled": State.DIRECT_CEA.value, "MTHFR": State.ZERO_DECISION_DELTA.value,
        "cond_key": State.CONTEXT_CONDITIONAL.value,
        "CFTR": State.REPRODUCTIVE_INFORMATION.value,
        "SMN1": State.NOT_ASSESSABLE.value,
        "cascade_a": State.FAMILY_CASCADE.value, "cascade_b": State.FAMILY_CASCADE.value,
    }
    values = {r["label"]: r["value"] for r in inv["rows"]}
    assert values["MTHFR"] == 0.0, "no change in care is a supported zero"
    assert values["cond_key"] == 77.0
    assert values["cascade_a"] == 12.0 and values["cascade_b"] == 5.0
    assert values["CFTR"] is None, "reproductive information is not a dollar figure"


def test_the_counts_keep_priced_outside_zero_and_unpriced_rows_apart() -> None:
    mt = {
        "decisions": [{"decision": "warfarin", "intake": "planned", "nmb": 0.4},
                      {"decision": "carrier_cftr_partner", "nmb": -250.0}],
        "conditional": [{"decision": "cond_key", "value_if_context": 77.0}],
        "no_change_in_care": [{"gene": "MTHFR"}],
        "excluded": [{"label": "ex_a", "reason": "evidence insufficient after a search"},
                     {"label": "ex_b", "reason": "no rule knows this reason"}],
    }
    inv = inventory(mt)
    assert inv["n_priced"] == 2
    assert inv["n_priced_nonzero"] == 1, "an NMB under fifty cents is a zero"
    assert inv["n_valued_outside_total"] == 1
    assert inv["n_legitimate_zero"] == 1
    assert inv["n_unpriced"] == 1
    assert inv["n_unclassified"] == 1
    assert sum(inv["counts"].values()) == len(inv["rows"]) == 6


def test_a_legacy_row_is_never_counted_as_a_priced_row() -> None:
    legacy = [{"finding": "a legacy row", "state": State.DIRECT_CEA.value}]
    inv = inventory({}, legacy)
    assert _states(inv) == {"a legacy row": State.DIRECT_CEA.value}
    assert inv["n_priced"] == 0 and inv["n_priced_nonzero"] == 0


def test_a_legacy_row_for_a_finding_a_priced_decision_covers_is_counted_there() -> None:
    mt = {"decisions": [{"decision": "clopidogrel", "genes": ["CYP2C19"],
                         "nmb": 300.0}]}
    legacy = [{"finding": "CYP2C19 poor metabolizer", "reason": "susceptibility allele"},
              {"finding": "Clopidogrel response (label)", "reason": "susceptibility allele"},
              {"finding": "MTHFR C677T", "reason": "susceptibility allele"}]
    states = _states(inventory(mt, legacy))
    assert states["CYP2C19 poor metabolizer"] == State.COUNTED_ELSEWHERE.value
    assert states["Clopidogrel response (label)"] == State.COUNTED_ELSEWHERE.value
    assert states["MTHFR C677T"] == State.EVIDENCE_INSUFFICIENT.value


def test_an_unpriced_decision_does_not_absorb_legacy_rows() -> None:
    mt = {"decisions": [{"decision": "synthetic_unknown_decision",
                         "genes": ["CYP2C19"]}]}
    legacy = [{"finding": "CYP2C19 poor metabolizer", "reason": "susceptibility allele"}]
    assert _states(inventory(mt, legacy))["CYP2C19 poor metabolizer"] \
        == State.EVIDENCE_INSUFFICIENT.value


def test_a_carrier_row_with_partner_testing_information_is_information_not_cost() -> None:
    mt = {"reproductive_information": [{"gene": "cftr"}]}
    legacy = [{"finding": "CFTR F508del carrier", "gene": "CFTR",
               "reason": "recessive carrier"},
              {"finding": "HBB carrier", "gene": "HBB", "reason": "recessive carrier"}]
    states = _states(inventory(mt, legacy))
    assert states["CFTR F508del carrier"] == State.REPRODUCTIVE_INFORMATION.value
    assert states["HBB carrier"] == State.REPRODUCTIVE_COST_ONLY.value


def test_a_priced_gene_does_not_absorb_an_unrelated_finding_containing_its_letters() -> None:
    """A gene symbol is matched as a whole symbol, not as letters: F5 is not
    in F508del, nor ATM in 'treatment', so those unpriced rows stay counted."""
    mt = {"decisions": [{"decision": "factor_v_leiden_anticoagulation",
                         "method": State.RECONSTRUCTED.value, "genes": ["F5"], "nmb": 1200.0},
                        {"decision": "atm_breast_screening",
                         "method": State.DIRECT_CEA.value, "genes": ["ATM"], "nmb": 800.0}]}
    legacy = [{"finding": "CFTR F508del (heterozygous carrier)", "gene": "CFTR",
               "reason": "recessive carrier"},
              {"finding": "PNPLA3 I148M: no treatment changes", "gene": "PNPLA3",
               "reason": "susceptibility allele"}]
    states = _states(inventory(mt, legacy))
    assert states["CFTR F508del (heterozygous carrier)"] \
        == State.REPRODUCTIVE_COST_ONLY.value
    assert states["PNPLA3 I148M: no treatment changes"] \
        == State.EVIDENCE_INSUFFICIENT.value


def test_a_priced_gene_still_absorbs_a_finding_that_names_it_beside_punctuation() -> None:
    mt = {"decisions": [{"decision": "allopurinol", "genes": ["HLA-B"], "nmb": 90.0},
                        {"decision": "clopidogrel", "genes": [" CYP2C19 "], "nmb": 300.0}]}
    legacy = [{"finding": "HLA-B*58:01 present", "reason": "susceptibility allele"},
              {"finding": "CYP2C19*2/*2", "reason": "susceptibility allele"}]
    states = _states(inventory(mt, legacy))
    assert states["HLA-B*58:01 present"] == State.COUNTED_ELSEWHERE.value
    assert states["CYP2C19*2/*2"] == State.COUNTED_ELSEWHERE.value


def test_a_blank_gene_symbol_absorbs_nothing() -> None:
    """An empty symbol is in every text when matched as letters; it names nothing."""
    mt = {"decisions": [{"decision": "warfarin", "intake": "planned", "genes": ["", "  "],
                         "nmb": 50.0}]}
    legacy = [{"finding": "MTHFR C677T", "reason": "susceptibility allele"}]
    assert _states(inventory(mt, legacy))["MTHFR C677T"] == State.EVIDENCE_INSUFFICIENT.value


# ── a panel of runs ───────────────────────────────────────────────────────

def test_merging_runs_sums_rows_and_counts_a_priced_pathway_once() -> None:
    run_a = inventory({"decisions": [{"decision": "clopidogrel", "nmb": 300.0}],
                       "excluded": [{"label": "odd", "reason": "no rule knows this"}]},
                      [{"finding": "legacy priced", "state": State.DIRECT_CEA.value}])
    run_b = inventory({"decisions": [{"decision": "clopidogrel", "nmb": 310.0},
                                     {"decision": "warfarin", "nmb": 50.0}]})
    panel = merge_inventories([run_a, run_b])
    assert panel["n_runs"] == 2
    assert panel["n_priced"] == 3
    assert panel["counts"][State.OPTION_VALUE.value] == 3
    assert panel["distinct"][State.OPTION_VALUE.value] == 2
    assert panel["distinct_priced"] == ["clopidogrel", "warfarin"], \
        "a legacy row never enters the distinct priced pathways"
    assert [r["label"] for r in panel["unclassified_rows"]] == ["odd"]
    text = render_counts(panel)
    assert "UNCLASSIFIED: 1" in text and "odd" in text


# ── the assessment ────────────────────────────────────────────────────────

def test_a_conditional_pathway_listed_under_two_names_is_open_once() -> None:
    mt = {"conditional": [{"decision": "prostate_family_history",
                           "label": "Prostate screening (family history)",
                           "value_if_context": 410.0}],
          "excluded": [{"label": "Prostate screening (family history)",
                        "reason": "valued only in a stated clinical context"}]}
    a = assessment(mt, inventory(mt))
    assert a["reasons"]["CONTEXT_UNRESOLVED"] == ["Prostate screening (family history)"]
    assert a["n_unquantified"] == 1
    assert a["state"] == "INCOMPLETE_ASSESSMENT"
    assert "not a conclusion" in a["sentence"]


def test_with_nothing_priced_and_nothing_open_there_is_no_qualifying_finding() -> None:
    a = assessment({}, inventory({}))
    assert a["state"] == "NO_QUALIFYING_ACTIONABLE_FINDING"
    assert a["n_unquantified"] == 0 and a["reasons"] == {}
    assert a["sentence"] == "No qualifying actionable finding was identified."


def test_a_supported_zero_completes_an_assessment_it_does_not_open() -> None:
    mt = {"no_change_in_care": [{"gene": "MTHFR"}],
          "decisions": [{"decision": "warfarin", "basis": "measured null"}]}
    a = assessment(mt, inventory(mt))
    assert a["state"] == "COMPLETE"
    assert a["reasons"] == {"SUPPORTED_ZERO_OR_NEGATIVE": ["MTHFR", "warfarin"]}
    assert a["n_unquantified"] == 0


def test_an_unresolved_sex_keeps_a_fully_priced_assessment_open() -> None:
    mt = {"decisions": [{"decision": "warfarin", "intake": "planned", "nmb": 50.0}],
          "sex_branches": {"female": {}, "male": {}}}
    a = assessment(mt, inventory(mt))
    assert a["state"] == "INCOMPLETE_ASSESSMENT"
    assert a["reasons"]["CONTEXT_UNRESOLVED"] == ["sex (both branches shown)"]


def test_legacy_rows_neither_open_nor_close_the_assessment() -> None:
    mt = {"decisions": [{"decision": "warfarin", "intake": "planned", "nmb": 50.0}]}
    inv = inventory(mt, [{"finding": "legacy odd row", "reason": "no rule knows this"}])
    assert inv["n_unclassified"] == 1, "the legacy row is in the inventory"
    a = assessment(mt, inv)
    assert a["state"] == "COMPLETE" and a["n_unquantified"] == 0


def test_the_state_families_do_not_overlap() -> None:
    """A row is priced, valued outside the total, a supported zero or
    unpriced, never two, so no row is counted under two of the inventory's
    headings."""
    families = (PRICED, VALUED_OUTSIDE_TOTAL, LEGITIMATE_ZERO, UNPRICED)
    for i, a in enumerate(families):
        for b in families[i + 1:]:
            assert not a & b
    assert State.UNCLASSIFIED not in frozenset().union(*families)
