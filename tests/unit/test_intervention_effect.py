# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""`rrr` must be a guided-vs-usual-care EVENT effect, or it is not rrr."""

from econ.intervention_effect import (EFFECTS, EffectKind, audit,
                                      unsupported_pathways)


def test_only_a_guided_versus_usual_care_event_effect_is_admissible():
    """A genotype relative risk, a drug-vs-placebo efficacy and a
    surrogate endpoint are all real quantities, and none of them is the
    one this field needs."""
    assert EffectKind.GUIDED_VS_USUAL_CARE_EVENT.is_admissible_as_rrr
    for k in (EffectKind.GENOTYPE_RELATIVE_RISK,
              EffectKind.DRUG_VS_PLACEBO_EFFICACY,
              EffectKind.SURROGATE_ENDPOINT,
              EffectKind.PRESCRIBING_BEHAVIOUR,
              EffectKind.NOT_MEASURED):
        assert not k.is_admissible_as_rrr


def test_five_of_seven_reviewed_effects_cannot_support_a_number():
    """Counts moved as the review widened and the gate tightened. The
    screening pathway joined with its randomized trial; the
    anticoagulation pathway left the supported set because what its
    trial established is not what the model prices. NUDT15 joined on
    2026-10-14 with its own entry: it had been reaching the thiopurine
    effect, from a trial that never genotyped it, and the only estimate
    published for it is a genotype risk."""
    a = audit()
    assert a["pathways_with_evidence_reviewed"] == 7
    assert a["registered_rrr_supported"] == 2
    assert set(unsupported_pathways()) == {
        "clopidogrel", "simvastatin_myopathy_avoidance",
        "tacrolimus_dosing", "warfarin_dosing", "nudt15_thiopurine_dosing"}


def test_two_pathways_assert_an_effect_that_was_not_found():
    """WORSE THAN AN UNSOURCED NUMBER.

    SLCO1B1 and CYP3A5 carry rrr values of 0.50 and 0.55 for events that
    randomized trials looked for and did not find. An unsourced parameter
    is missing evidence; this is evidence pointing the other way.
    """
    assert audit()["effect_looked_for_and_not_found"] == 2
    for p in ("simvastatin_myopathy_avoidance", "tacrolimus_dosing"):
        e = EFFECTS[p]
        assert e.kind is EffectKind.NOT_MEASURED
        assert e.registered_rrr is not None
        assert not e.supports_registered_value


def test_a_non_significant_effect_does_not_support_a_point_estimate():
    """TAILOR-PCI is the right kind of evidence and its interval crosses
    one, so it cannot license a 0.50 point estimate."""
    e = EFFECTS["clopidogrel"]
    assert e.kind.is_admissible_as_rrr
    assert e.significant is False
    assert not e.supports_registered_value
    assert "0.43-1.02" in e.estimate


def test_the_thiopurine_denominator_trap_is_recorded():
    """RR 0.11 per carrier and RR 0.93 per patient tested come from the
    same trial. Applying the first to a tested population overstates
    benefit by about an order of magnitude."""
    e = EFFECTS["thiopurines_azathioprine_6_mercaptopurine"]
    assert "per CARRIER" in e.estimate and "per PATIENT TESTED" in e.estimate
    assert "0.11" in e.estimate and "0.93" in e.estimate


def test_the_warfarin_effect_carries_its_surrogate_caveat():
    """The composite is significant and both real events are not. It no
    longer SUPPORTS a number, because what the trial established is not
    what the model prices -- the caveat was always in the verdict and is
    now enforced rather than merely written down."""
    e = EFFECTS["warfarin_dosing"]
    assert not e.supports_registered_value
    assert "surrogate" in e.verdict.lower()
    assert "0.05-1.15" in e.verdict


def test_every_effect_cites_a_pmid():
    for e in EFFECTS.values():
        assert e.pmid.isdigit() and len(e.pmid) >= 7


def test_the_gate_fails_closed_on_an_unreviewed_pathway():
    """D5. The old rule returned True for anything nobody had reviewed,
    reasoning that absence of a review is not a finding either way. True
    epistemically, and operationally it meant unreviewed pathways
    published: the two largest values in the portfolio rested on effects
    no one had examined. Not knowing is a reason to withhold."""
    from econ.intervention_effect import EffectGate, gate_for, may_publish
    # The screening pathway has since been reviewed and left this set,
    # which is what reviewing is for.
    for p in ("irinotecan_dosing", "codeine_antidepressant_metabolism"):
        assert gate_for(p) is EffectGate.EFFECT_UNREVIEWED
        assert not may_publish(p)
    assert not EffectGate.EFFECT_UNREVIEWED.permits_a_published_number
    # And an unreviewed pathway is a research gap; a refuted one is not.
    assert EffectGate.EFFECT_UNREVIEWED.is_a_research_gap
    assert not EffectGate.EFFECT_NOT_ESTABLISHED.is_a_research_gap


def test_there_is_exactly_one_effect_authority():
    """The model's own gate now delegates. Two authorities is how the
    looser one ends up deciding."""
    from econ.conditional_pgx_model import _PATHWAY_FOR_GENE, _effect_status
    from econ.health_economics import PGX_ECONOMICS
    from econ.intervention_effect import may_publish

    for gene, spec in PGX_ECONOMICS.items():
        ok, reason = _effect_status(gene, spec)
        pathway = _PATHWAY_FOR_GENE.get(gene, "")
        assert ok == may_publish(pathway), gene
        assert reason.startswith("["), "the gate reason must be typed"


def test_a_nonsignificant_effect_cannot_publish_a_number():
    """Checking that an effect was MEASURED is not checking that it was
    FOUND. An interval crossing one supports no point estimate."""
    from econ.intervention_effect import EffectGate, gate_for
    assert gate_for("clopidogrel") is EffectGate.EFFECT_NOT_SIGNIFICANT


def test_the_gate_governs_synthesized_models_not_published_ones():
    """A DISTINCTION THE FIRST VERSION OF THIS TEST MISSED.

    The gate governs the REGISTERED effect, which only a synthesized
    two-arm model consumes. A direct published evaluation carries its
    own effect internally and never reads the registered value, so
    holding it to that gate would refuse a number on the strength of a
    parameter it does not use.

    The antiplatelet pathway is exactly this case: its registered effect
    is not significant, and its published value comes from an
    evaluation that estimated its own.
    """
    from econ.intervention_effect import may_publish
    from econ.pathway_model_selection import ModelBasis, selection_report

    for row in selection_report()["rows"]:
        if row["nmb"] is None:
            continue
        if row["basis"] == ModelBasis.SYNTHESIZED_DECISION_MODEL.value:
            assert may_publish(row["pathway"]), (
                f"{row['pathway']} published {row['nmb']} from a "
                "SYNTHESIZED model without passing the effect gate")
        else:
            assert row["basis"] == \
                ModelBasis.DIRECT_PUBLISHED_ECONOMIC_MODEL.value


def test_a_published_model_still_names_its_own_effect_source():
    """Bypassing the registered-effect gate is not bypassing evidence."""
    from econ.vha_antiplatelet_model import PMID, build
    m = build()
    assert PMID.isdigit() and PMID in m.basis
    assert m.probability_dominant is not None


def test_a_composite_effect_cannot_monetise_a_component():
    """D7. The anticoagulation trial established a COMPOSITE carried
    substantially by a surrogate that costs nothing. Its bleeding arm
    rests on 2 events against 8 and crosses one. Monetizing bleeding
    treats as proven something the trial did not show, and the money
    would come from a lab value."""
    from econ.intervention_effect import EFFECTS, EffectGate, gate_for
    e = EFFECTS["warfarin_dosing"]
    assert e.significant is True          # the composite genuinely is
    assert e.established_outcome != e.monetised_outcome
    assert gate_for("warfarin_dosing") is EffectGate.EFFECT_WRONG_OUTCOME


def test_the_model_consumes_the_published_effect_not_the_registered_one():
    """A review that documents a number the engine does not use is not a
    fix. Reviewed pathways read the published figure."""
    from econ.intervention_effect import effective_rrr
    rrr, denom = effective_rrr("abacavir")
    assert rrr == 1.00 and "screened" in denom
    rrr2, denom2 = effective_rrr("thiopurines_azathioprine_6_mercaptopurine")
    assert rrr2 == 0.89 and "carrier" in denom2
    # Unreviewed and blocked pathways yield nothing at all.
    assert effective_rrr("irinotecan_dosing") == (None, "")
    assert effective_rrr("warfarin_dosing") == (None, "")


def test_a_blocked_pathway_reports_nothing_not_zero():
    """A fake zero says 'we modeled this and it is worth nothing' when
    the truth is 'we could not model it'."""
    from econ.conditional_pgx_model import build
    from econ.health_economics import PGX_ECONOMICS
    for gene in ("SLCO1B1", "CYP3A5", "CYP2C9"):
        spec = PGX_ECONOMICS[gene]
        m = build(gene=gene, drug=spec["drug"], spec=spec)
        assert m.executed, gene
        assert m.reportable_nmb is None, gene
        assert not m.effect_supported, gene
