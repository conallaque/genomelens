# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Every axis exists because a number here went wrong that way.

The tests are named for the defect, not for the field, so that a reader
who deletes one can see what they are re-admitting.
"""
from __future__ import annotations

import ast
import dataclasses
import pathlib

import pytest

from econ.double_counting import (AggregationRole, EconomicConstruct,
                                  EconomicIdentity)
from econ.economic_attribution import (AttributedQuantity, AttributionGap,
                                       MonetaryKind, Perspective,
                                       PopulationScope, ProvenanceRef,
                                       UnattributedEconomicNumber,
                                       UncertaintyKind, UncertaintySpec,
                                       ValuationStatus, assert_aggregatable,
                                       assert_renderable, attribution_audit)

ROOT = pathlib.Path(__file__).resolve().parents[2]

IDENT = EconomicIdentity(
    economic_pathway_id="benefit:pgx:allopurinol",
    intervention_id="genotype_guided_allopurinol_avoidance",
    clinical_outcome_id="sjs_ten",
    economic_construct=EconomicConstruct.COST_OFFSET_ONLY,
    aggregation_role=AggregationRole.PRIMARY, perspective=Perspective.HEALTHCARE_SECTOR)


def q(**kw) -> AttributedQuantity:
    base = dict(
        value=45000.0, unit="USD",
        construct=EconomicConstruct.COST_OFFSET_ONLY, identity=IDENT,
        perspective=Perspective.HEALTHCARE_SECTOR,
        valuation_status=ValuationStatus.VALUED,
        provenance=ProvenanceRef(MonetaryKind.PROGRAM_PAYMENT,
                                 "Jutkowitz 2017", "27916277", 2017),
        population=PopulationScope("asian", source_stratified=True,
                                   applies_without_stratum=False),
        uncertainty=UncertaintySpec(UncertaintyKind.INTERVAL_FROM_SOURCE,
                                    40000.0, 90000.0),
        label="allopurinol")
    base.update(kw)
    if "identity" not in kw:      # the identity states the same perspective the quantity does (A17), unless a test says otherwise
        base["identity"] = dataclasses.replace(IDENT, perspective=base["perspective"])
    return AttributedQuantity(**base)


def test_a_fully_attributed_number_is_renderable_and_headline_eligible():
    """Anti-vacuity. A gate that refuses everything proves nothing."""
    good = q()
    assert_renderable(good)
    assert good.may_enter_a_headline
    assert_aggregatable([good, q(label="second")])


# ── 1. identity ──────────────────────────────────────────────────────────
def test_a_bare_dict_cannot_reach_a_renderer():
    """EVPI, budget impact and the dual perspective all emit bare dicts
    today, which is why they are invisible to the credit authority."""
    with pytest.raises(UnattributedEconomicNumber) as e:
        assert_renderable({"voi_expost_point": 39969})
    assert e.value.gap is AttributionGap.IDENTITY_NOT_DECLARED


# ── 2. perspective ───────────────────────────────────────────────────────
def test_a_figure_must_declare_whose_money_it_is():
    with pytest.raises(UnattributedEconomicNumber) as e:
        q(perspective=Perspective.UNSTATED)
    assert e.value.gap is AttributionGap.PERSPECTIVE_NOT_DECLARED


def test_the_societal_figure_may_not_be_summed_with_the_one_it_contains():
    """`engine.py:1085` computes societal as healthcare + extra.

    They are nested, not disjoint, and BOTH ARE INDIVIDUALLY CORRECT --
    which is what makes this the most plausible-looking double-count
    available.
    """
    with pytest.raises(UnattributedEconomicNumber) as e:
        assert_aggregatable([q(), q(perspective=Perspective.SOCIETAL)])
    assert e.value.gap is AttributionGap.NESTED_PERSPECTIVES


def test_out_of_pocket_is_not_additive_with_the_healthcare_sector():
    """A transfer from one perspective is a cost from the other."""
    a = q()
    b = q(perspective=Perspective.PATIENT_OUT_OF_POCKET)
    assert not a.additive_with(b)


# ── 3. valuation status ──────────────────────────────────────────────────
def test_a_refusal_and_a_valuation_must_not_look_alike():
    with pytest.raises(UnattributedEconomicNumber) as e:
        q(valuation_status=ValuationStatus.UNSTATED)
    assert e.value.gap is AttributionGap.VALUATION_STATUS_NOT_DECLARED


def test_a_refused_pathway_carries_no_number():
    with pytest.raises(UnattributedEconomicNumber) as e:
        q(valuation_status=ValuationStatus.REFUSED)
    assert e.value.gap is AttributionGap.REFUSAL_CARRIES_A_NUMBER
    # ...and a refusal with no number is well-formed
    r = q(valuation_status=ValuationStatus.REFUSED, value=None)
    assert not r.may_enter_a_headline


def test_absent_is_not_a_valuation():
    with pytest.raises(UnattributedEconomicNumber) as e:
        q(value=None)
    assert e.value.gap is AttributionGap.VALUATION_CARRIES_NO_NUMBER


def test_a_scenario_figure_never_enters_a_headline():
    s = q(valuation_status=ValuationStatus.CONDITIONAL_ON_SCENARIO)
    assert_renderable(s)                       # may be shown
    assert not s.may_enter_a_headline          # may not be totaled


# ── 4. provenance ────────────────────────────────────────────────────────
def test_a_figure_must_say_what_kind_of_dollar_it_is():
    with pytest.raises(UnattributedEconomicNumber) as e:
        ProvenanceRef(MonetaryKind.UNSTATED)
    assert e.value.gap is AttributionGap.PROVENANCE_NOT_DECLARED


def test_a_monetary_figure_must_declare_its_price_year():
    with pytest.raises(UnattributedEconomicNumber) as e:
        ProvenanceRef(MonetaryKind.PROGRAM_PAYMENT, "x", "1", None)
    assert e.value.gap is AttributionGap.PRICE_YEAR_NOT_DECLARED


def test_a_non_monetary_quantity_needs_no_price_year():
    """A QALY has no price year. Demanding one would be theater."""
    ProvenanceRef(MonetaryKind.NOT_MONETARY, "x", "1", None)


def test_a_subtotal_may_not_mix_monetary_kinds():
    """A submitted charge and a program payment differ by about 12x."""
    with pytest.raises(UnattributedEconomicNumber) as e:
        assert_aggregatable([
            q(),
            q(label="b", provenance=ProvenanceRef(
                MonetaryKind.CONSUMER_LIST_PRICE, "DTC list", "", 2026))])
    assert e.value.gap is AttributionGap.MIXED_MONETARY_KIND


def test_an_author_year_string_is_an_attribution_not_a_resolvable_id():
    """44.9% of this engine's known figures carry only the former."""
    p = ProvenanceRef(MonetaryKind.PROGRAM_PAYMENT, "Smith 2019", "", 2019)
    assert not p.is_mechanically_followable
    assert ProvenanceRef(MonetaryKind.PROGRAM_PAYMENT, "Smith 2019",
                         "31234567", 2019).is_mechanically_followable


# ── 5. population / stratum ──────────────────────────────────────────────
def test_a_stratified_source_may_not_be_charged_to_everyone():
    """THE HLA-B*58:01 DEFECT, made unrepresentable.

    The US analysis reports the test cost-effective in two ancestry
    groups and not in the other two. The engine charges every genome a
    flat $45,000 -- while refusing exactly this for polygenic risk.
    """
    with pytest.raises(UnattributedEconomicNumber) as e:
        PopulationScope("all", source_stratified=True,
                        applies_without_stratum=True)
    assert e.value.gap is AttributionGap.STRATUM_GATE_MISSING


def test_an_unstratified_source_may_apply_to_everyone():
    """Anti-vacuity: the rule must not forbid the legitimate case."""
    PopulationScope("all", source_stratified=False,
                    applies_without_stratum=True)


def test_a_figure_must_name_the_population_it_describes():
    with pytest.raises(UnattributedEconomicNumber) as e:
        PopulationScope("  ", source_stratified=False,
                        applies_without_stratum=True)
    assert e.value.gap is AttributionGap.POPULATION_NOT_DECLARED


# ── 6. uncertainty ───────────────────────────────────────────────────────
def test_a_figure_must_carry_an_interval_or_say_none_exists():
    with pytest.raises(UnattributedEconomicNumber) as e:
        UncertaintySpec(UncertaintyKind.UNSTATED)
    assert e.value.gap is AttributionGap.UNCERTAINTY_NOT_DECLARED


def test_declaring_no_interval_exists_requires_saying_why():
    """Otherwise an omission is indistinguishable from a refusal."""
    with pytest.raises(UnattributedEconomicNumber):
        UncertaintySpec(UncertaintyKind.POINT_WITH_DECLARED_ABSENCE)
    UncertaintySpec(UncertaintyKind.POINT_WITH_DECLARED_ABSENCE,
                    absence_reason="GENE_ANCHORS carries no interval field")


def test_a_zero_width_interval_is_refused_at_the_renderer():
    """`voi.py:2127` sets lo = hi = mean when the PSA does not run, and
    then divides by the resulting width to publish a
    reward-to-variability ratio on a standard deviation of 1e-9."""
    z = q(uncertainty=UncertaintySpec(
        UncertaintyKind.INTERVAL_FROM_SOURCE, 45000.0, 45000.0))
    assert z.uncertainty.is_degenerate
    with pytest.raises(UnattributedEconomicNumber) as e:
        assert_renderable(z)
    assert e.value.gap is AttributionGap.UNCERTAINTY_NOT_DECLARED


def test_an_interval_may_not_be_inverted():
    with pytest.raises(UnattributedEconomicNumber):
        UncertaintySpec(UncertaintyKind.INTERVAL_FROM_SOURCE, 9.0, 1.0)


def test_an_interval_kind_must_actually_supply_bounds():
    with pytest.raises(UnattributedEconomicNumber):
        UncertaintySpec(UncertaintyKind.INTERVAL_FROM_SOURCE, None, None)


# ── 7. aggregation compatibility, derived ────────────────────────────────
def test_aggregation_compatibility_is_derived_not_stored():
    """A stored flag is one more thing that can disagree with the
    construct it describes."""
    assert not hasattr(q(), "additive")
    assert callable(q().additive_with)


def test_unlike_constructs_do_not_sum():
    a = q()
    b = q(label="b",
          construct=EconomicConstruct.NET_MONETARY_BENEFIT_QALY_BASED)
    assert not a.additive_with(b)
    with pytest.raises(UnattributedEconomicNumber) as e:
        assert_aggregatable([a, b])
    assert e.value.gap is AttributionGap.NOT_ADDITIVE


def test_unlike_units_do_not_sum():
    assert not q().additive_with(q(label="b", unit="QALY"))


# ── the refusal must not be swallowable ──────────────────────────────────
def test_a_refusal_cannot_be_downgraded_to_a_log_line():
    swallowed = False
    denied = False
    try:
        try:
            q(perspective=Perspective.UNSTATED)
        except Exception:                      # noqa: BLE001 -- the point
            swallowed = True
    except UnattributedEconomicNumber:
        denied = True
    assert denied and not swallowed
    assert not issubclass(UnattributedEconomicNumber, Exception)


def test_no_bare_handler_encloses_the_attribution_module():
    """`BaseException` is only load-bearing while no bare `except:` runs.

    Asserting the class hierarchy alone would pass with a bare handler
    sitting around the call.
    """
    from core.artifact_emission import audit_handler_shapes
    shapes = audit_handler_shapes(ROOT)
    assert shapes["bare_handlers"] == []
    assert shapes["base_exception_handlers"] == []


# ── the audit reports what the portfolio can say about itself ────────────
def test_the_audit_separates_followable_from_merely_attributed():
    a = attribution_audit([
        q(),
        q(label="b", provenance=ProvenanceRef(
            MonetaryKind.PROGRAM_PAYMENT, "Smith 2019", "", 2019)),
        q(label="c", value=None,
          valuation_status=ValuationStatus.REFUSED)])
    assert a["quantities"] == 3
    # a and c carry a PMID; b carries an author-year string only.
    assert a["mechanically_followable"] == 2
    assert a["attributed_only"] == 1
    assert a["refused"] == 1
    assert a["headline_eligible"] == 2
    assert a["stratum_gated"] == 3


def test_the_audit_counts_declared_absence_separately_from_an_interval():
    a = attribution_audit([
        q(),
        q(label="b", uncertainty=UncertaintySpec(
            UncertaintyKind.POINT_WITH_DECLARED_ABSENCE,
            absence_reason="no interval published"))])
    assert a["carrying_an_interval"] == 1
    assert a["point_with_declared_absence"] == 1


# ── one authority, not two ───────────────────────────────────────────────
def test_the_repo_has_one_perspective_enum_for_the_credit_layer():
    """Four spellings of this dimension already exist. This asserts the
    credit layer reads exactly one of them -- it deliberately does NOT
    assert the other four are gone, because deleting them is a separate
    migration with its own callers."""
    def defined_in(rel: str) -> list[str]:
        tree = ast.parse((ROOT / rel).read_text())
        return [n.name for n in ast.walk(tree) if isinstance(n, ast.ClassDef)]

    # since A17 the enum is defined once, in `econ/qualification/perspective.py` (the credit layer's `EconomicIdentity` carries it
    # and this module imports that layer), and this module re-exports the same class
    assert defined_in("econ/qualification/perspective.py").count("Perspective") == 1
    assert defined_in("econ/attribution/economic_attribution.py").count("Perspective") == 0
    from econ.qualification import perspective as home
    assert Perspective is home.Perspective


def test_every_attribution_gap_is_reachable_from_a_named_refusal():
    """A gap nothing can raise is decoration."""
    src = (ROOT / "econ" / "attribution" / "economic_attribution.py").read_text()
    for gap in AttributionGap:
        assert f"AttributionGap.{gap.name}" in src, gap.name
