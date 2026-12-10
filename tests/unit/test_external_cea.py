# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A published number is comparable only if it answers the same question."""

from econ.external_cea import (EXTERNAL_CEAS, Denominator, OutcomeMetric,
                               audit, for_pathway)


def test_not_every_evaluation_produces_a_cost_per_qaly():
    """Reading a cost-consequence analysis as an ICER invents the
    denominator. The allopurinol entry has no utility at all."""
    a = audit()
    assert a["evaluations"] == 9
    assert a["no_utility_produced"] == 1
    allo = EXTERNAL_CEAS["allopurinol_park"]
    assert allo.metric is OutcomeMetric.COST_CONSEQUENCE_NO_UTILITY
    assert not allo.metric.is_an_icer
    assert allo.delta_qaly is None


def test_nothing_transfers_to_a_us_three_percent_model_unchanged():
    """Six are US, and only two have both a known price year and matching
    discount rates: Schackman 2008 (abacavir), whose 2006 price year the full
    text states and was recorded on 2026-11-19 (HEOR-RWE review, L2-06), and
    Jutkowitz 2017 (allopurinol), whose 2016 price year and 3% discounting the
    full text states (read 2026-11-24, lane B, B13). A known price year is
    what a rebasing needs, so it still needs one. Citable evidence; the rest
    are not numbers ready to book."""
    assert audit()["us_based"] == 6
    assert audit()["transferable_without_rebasing"] == 2


def test_the_denominators_are_recorded_and_differ():
    """Per tested and per identified carrier differ by the reciprocal of
    carrier frequency, which is an order of magnitude for a rare
    phenotype."""
    ds = {c.denominator for c in EXTERNAL_CEAS.values()}
    assert Denominator.PER_PATIENT_TESTED in ds
    assert Denominator.PER_IDENTIFIED_CARRIER in ds


def test_the_antiplatelet_entry_records_that_de_escalation_is_required():
    """Escalation alone against universal clopidogrel does not reproduce
    the published result, and that is the whole finding."""
    c = EXTERNAL_CEAS["clopidogrel_vha"]
    assert "de-escalation" in c.caveat
    assert c.delta_cost < 0 and c.delta_qaly > 0
    # Bleeding harm is modeled, not assumed away.
    assert "bleeds caused" in c.caveat


def test_price_obsolescence_is_flagged_where_it_exceeds_the_effect():
    """The FH ICER rests on a 2015 drug price cut sharply since."""
    c = EXTERNAL_CEAS["heterozygous_fh_kazi"]
    assert c.price_year == 2015
    assert "PRICE-OBSOLETE" in c.caveat
    assert c.denominator is Denominator.PER_IDENTIFIED_CARRIER


def test_the_abacavir_icer_is_conditional_on_a_price_gap():
    c = EXTERNAL_CEAS["abacavir_schackman"]
    assert "$4/MONTH" in c.caveat
    assert c.discount_costs == 0.03 and c.discount_health == 0.03
    assert c.price_year == 2006      # "lifetime direct medical costs in 2006 U.S. dollars" (Methods; was None until 2026-11-19)


def test_the_thiopurine_result_is_a_null_not_a_saving():
    c = EXTERNAL_CEAS["thiopurine_topic"]
    assert "null" in c.caveat
    assert c.discount_costs == 0.0


def test_every_entry_cites_a_pmid_and_names_its_comparator():
    for c in EXTERNAL_CEAS.values():
        assert c.pmid.isdigit() and len(c.pmid) >= 7
        assert len(c.comparator) > 10
        assert for_pathway(c.pathway)


def test_the_psychiatric_pathway_is_a_null_and_flips_with_perspective():
    """FIRST ECONOMIC EVIDENCE FOR THIS GENE, AND IT IS A NULL.

    Both quality-adjusted differences straddle zero and the 13-week
    point estimate is negative. More importantly the net benefit SIGN
    REVERSES between the healthcare and societal perspectives at the
    same timepoint, because the societal arm counts productivity losses.
    Reporting one perspective without naming it would let a perspective
    choice masquerade as a finding.
    """
    c = EXTERNAL_CEAS["tricyclic_pgx_trial"]
    assert c.delta_qaly == 0.0012
    assert "straddles zero" in c.icer
    assert "SIGN FLIPS WITH PERSPECTIVE" in c.caveat
    assert "REVERSES the sign" in c.perspective
    # Reproduce both signs from the components the paper published.
    wtp = 50_000.0
    healthcare = wtp * c.delta_qaly - c.delta_cost
    societal = wtp * c.delta_qaly - 1704.0
    assert healthcare > 0 and societal < 0


def test_that_pathway_is_blocked_by_the_null_gate():
    from econ.monetization import Gate, evaluate
    v = evaluate()["codeine_antidepressant_metabolism"]
    assert Gate.RESULT_NOT_NULL in v.failed
    assert v.conditional_nmb is None


def test_the_hla_sources_are_stratified_and_per_patient_tested():
    """The two US analyses the HLA rows needed. Each is per patient in
    the prescribing decision and restricted to, or split by, ancestry, so
    neither can price an unselected carrier."""
    for key, pmid in (("allopurinol_jutkowitz", "27916277"),
                      ("carbamazepine_b1502_choi", "31158306")):
        c = EXTERNAL_CEAS[key]
        assert c.pmid == pmid
        assert c.denominator is Denominator.PER_PATIENT_TESTED
        assert c.currency == "USD"
        # Jutkowitz states 2016 USD and 3% discounting in its full text; Choi's price year is not recorded
        assert c.price_year == (2016 if key == "allopurinol_jutkowitz" else None)
        assert c.delta_qaly is None and c.delta_cost is None
        assert "not per carrier" in c.caveat
    assert "STRATIFIED AT SOURCE" in EXTERNAL_CEAS["allopurinol_jutkowitz"].caveat
    assert "Asian ancestry only" in EXTERNAL_CEAS["carbamazepine_b1502_choi"].caveat


def test_a_second_evaluation_of_one_decision_does_not_replace_the_first():
    """`evaluate` keys on the pathway, so a second registered evaluation
    used to overwrite the first. Both allopurinol entries must still be
    read: the cost-consequence one's reason survives beside the other's."""
    from econ.monetization import Gate, evaluate
    v = evaluate()["allopurinol"]
    assert Gate.COMPONENTS_PRESENT in v.failed
    assert "inventing its denominator" in v.reason
    assert "publishes a ratio without the components" in v.reason
    assert v.conditional_nmb is None


def test_a_decision_passes_only_if_every_evaluation_of_it_passes():
    """Fail closed, and book the lower reading when both pass."""
    from econ.monetization import Gate, _combine, _verdict
    ok_hi = _verdict("x", [], 500.0, "PER_PATIENT_TESTED", "b", "hi")
    ok_lo = _verdict("x", [], 200.0, "PER_PATIENT_TESTED", "b", "lo")
    bad = _verdict("x", [Gate.RESULT_NOT_NULL], None, None, "b", "null")
    assert _combine(ok_hi, ok_lo).conditional_nmb == 200.0
    assert _combine(ok_lo, ok_hi).conditional_nmb == 200.0
    merged = _combine(ok_hi, bad)
    assert not merged.is_monetized and merged.conditional_nmb is None
    assert Gate.RESULT_NOT_NULL in merged.failed
