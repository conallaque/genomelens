# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""D15 - the PRODUCTION surface asks the canonical ledger.

Reachability proves an import exists. These tests prove the headline is
actually decided by `aggregate_credits`, that no second authority can
answer instead, and that the answer does not depend on row order.

Each test states the mutation it would catch. A test that only checks
"a number came back" would pass against a function that adds
everything it is given, which is the defect.

Contract: docs/evidence/D15-AGGREGATION-SPEC.md §7
"""
from __future__ import annotations

import pathlib

import pytest

from econ.double_counting import (AggregationRole, EconomicConstruct,
                                  EconomicIdentity, IdentitySource)
from econ.economic_result import DimensionStatus, EconomicResultGateway
from econ.qualified_surface import QualifiedEconomics, from_pgx_rows
from econ.qualification.perspective import Perspective

REPO = pathlib.Path(__file__).resolve().parent.parent.parent
NMB_C = EconomicConstruct.NET_MONETARY_BENEFIT_QALY_BASED


def _ident(pathway, intervention, outcome, *, role=AggregationRole.PRIMARY,
           construct=NMB_C):
    return EconomicIdentity(
        economic_pathway_id=pathway, intervention_id=intervention,
        clinical_outcome_id=outcome, economic_construct=construct,
        aggregation_role=role, perspective=Perspective.HEALTHCARE_SECTOR)


def _qualified(value, identity, *, quantity="NMB", unit="USD"):
    """An EVIDENCE_QUALIFIED result, so it reaches the headline."""
    req = EconomicResultGateway.required_dimensions(quantity)
    return EconomicResultGateway.build(
        quantity, value, unit,
        dimensions=[DimensionStatus(d, True, "published") for d in req],
        # "individual", the beneficiary vocabulary the reconciliation and
        # economic_state use; "patient" now fails closed at the headline.
        arm="individual_health", beneficiary="individual",
        benefit_id=identity.economic_pathway_id,
        economic_identity=identity,
        identity_source=IdentitySource.AUTHORITATIVE_MODEL_SPEC)


def _pgx_row(gene, drug, value, kind="pgx"):
    return {"kind": kind, "gene": gene, "canonical_benefit_id": "",
            "outcome_value": value, "finding": f"{gene} ({drug})",
            "comparator": "usual care", "provenance_basis": "synthetic",
            "result_qualification_reason": "synthetic fixture"}


# ── PHASE 36: delegation is proven, not assumed ───────────────────────

def test_the_surface_calls_the_canonical_ledger(monkeypatch):
    """SPY TEST. If the surface ever computes its own total again, the
    canonical function stops being called and this fails -- which
    reachability alone could never detect."""
    import econ.double_counting as dc

    calls = []
    real = dc.aggregate_credits

    def spy(records, **kw):
        calls.append(len(list(records)))
        return real(records, **kw)

    monkeypatch.setattr(dc, "aggregate_credits", spy)
    q = QualifiedEconomics(results=(
        _qualified(1000.0, _ident("p:a", "i1", "o1")),))
    assert q.total() == pytest.approx(1000.0)
    assert calls, "the surface did not consult the canonical ledger"


def test_changing_the_ledger_changes_the_surface(monkeypatch):
    """The stronger form: the surface must not merely CALL the ledger,
    it must USE the answer. A surface that called the ledger and then
    summed the rows itself would pass the spy test above."""
    import econ.double_counting as dc

    monkeypatch.setattr(
        dc, "aggregate_credits",
        lambda records, **kw: dc.EconomicAggregationResult(
            subtotals=((NMB_C, 4242.0),), contributing=(), excluded=(),
            unresolved=(), decomposition=dc.DecompositionMode.PARENTS_AGGREGATE,
            headline_filtered=True))
    q = QualifiedEconomics(results=(
        _qualified(1000.0, _ident("p:a", "i1", "o1")),))
    assert q.total() == pytest.approx(4242.0)


def test_the_surface_has_no_local_dedup_key():
    """Source-level. The old key expression must not return, and the
    shared helper must have exactly one definition."""
    src = (REPO / "econ/qualification/qualified_surface.py").read_text()
    code = "\n".join(ln for ln in src.splitlines()
                     if not ln.lstrip().startswith("#"))
    assert "anon:{id(" not in code
    assert code.count("def headline_key") == 1
    assert "aggregate_results" in code


# ── PHASE 33/34: no forbidden identity anywhere in production ─────────

@pytest.mark.parametrize("rel", ["econ/qualification/qualified_surface.py",
                                 "econ/qualification/double_counting.py",
                                 "report/payload.py"])
def test_no_object_identity_is_used_as_economic_identity(rel):
    """Object identity is fine for ordinary Python. Never for credit:
    it is unique by construction, so it converts a missing identity
    into a guaranteed-unique one."""
    for line in (REPO / rel).read_text().splitlines():
        code = line.split("#", 1)[0]
        assert "id(r)" not in code, (rel, line)
        assert "anon:" not in code, (rel, line)


def test_the_ledger_never_reads_a_gene_or_a_label():
    """The canonical authority must not have acquired a fallback."""
    src = (REPO / "econ/qualification/double_counting.py").read_text()
    code = "\n".join(ln for ln in src.splitlines()
                     if not ln.lstrip().startswith("#"))
    for forbidden in ('.get("gene"', "['gene']", '.lower().split(',
                      '.get("finding"', '.get("condition"'):
        assert forbidden not in code, forbidden


# ── PHASE 42: warfarin, end to end ────────────────────────────────────

def test_two_warfarin_genes_yield_one_economic_identity():
    """TWO GENOMIC ROWS, ONE ECONOMIC DECISION. Both rows stay visible;
    they share one credit slot."""
    rs = from_pgx_rows([_pgx_row("CYP2C9", "warfarin", 120.0),
                        _pgx_row("VKORC1", "warfarin", 120.0)])
    assert len(rs) == 2, "both genomic findings must remain visible"
    ids = {r.economic_identity.economic_pathway_id for r in rs}
    interventions = {r.economic_identity.intervention_id for r in rs}
    outcomes = {r.economic_identity.clinical_outcome_id for r in rs}
    assert ids == {"benefit:pgx:warfarin_dosing"}
    assert len(interventions) == len(outcomes) == 1


def test_warfarin_books_no_credit_because_it_is_a_refusal():
    """STRONGER THAN DEDUPLICATING $210. Warfarin is adjudicated
    VALIDATED_REFUSAL, so the correct count of bookable warfarin
    credits is ZERO -- not one deduplicated credit."""
    rs = from_pgx_rows([_pgx_row("CYP2C9", "warfarin", 120.0),
                        _pgx_row("VKORC1", "warfarin", 120.0)])
    roles = {r.economic_identity.aggregation_role for r in rs}
    assert roles == {AggregationRole.NON_AGGREGATABLE}
    q = QualifiedEconomics(results=tuple(rs))
    assert q.total() is None


def test_warfarin_genes_keep_distinct_genomic_provenance():
    """Economic identity is independent of genomic-row identity. The
    collapse must not erase which gene was found."""
    rs = from_pgx_rows([_pgx_row("CYP2C9", "warfarin", 120.0),
                        _pgx_row("VKORC1", "warfarin", 120.0)])
    assert {r.benefit_id for r in rs} == {"benefit:pgx:warfarin_dosing"}
    assert len(rs) == 2


# ── PHASE 44: variants are not pathways ───────────────────────────────

@pytest.mark.parametrize("variant_axis,a,b", [
    ("perspective", "healthcare_payer", "societal"),
    ("horizon", "13_weeks", "26_weeks"),
    ("wtp", "50000", "150000"),
])
def test_model_variants_are_not_additive_credits(variant_axis, a, b):
    """A PARAMETERIZATION OF ONE RESULT IS ONE RESULT. Two variants
    authored as PRIMARY on one identity must raise, not sum -- summing
    a 13-week and a 26-week estimate double-books the first 13 weeks."""
    from econ.double_counting import DuplicateEconomicCredit
    ident = _ident("pgx:tca", "genotype_guided_cyp2d6_substrate_dosing",
                   "cyp2d6_substrate_dose_related_toxicity")
    q = QualifiedEconomics(results=(
        _qualified(1000.0, ident), _qualified(1800.0, ident)))
    with pytest.raises(DuplicateEconomicCredit):
        q.total()


def test_a_variant_marked_alternate_is_admissible():
    """The same two estimates, one authored BENCHMARK_ALTERNATE, must
    coexist -- and only the PRIMARY may be credited."""
    base = _ident("pgx:tca", "genotype_guided_cyp2d6_substrate_dosing",
                  "cyp2d6_substrate_dose_related_toxicity")
    alt = _ident("pgx:tca", "genotype_guided_cyp2d6_substrate_dosing",
                 "cyp2d6_substrate_dose_related_toxicity",
                 role=AggregationRole.BENCHMARK_ALTERNATE)
    q = QualifiedEconomics(results=(_qualified(1000.0, base),
                                    _qualified(1800.0, alt)))
    assert q.total() == pytest.approx(1000.0)


def test_two_genes_on_one_tca_decision_share_one_identity():
    """CYP2D6 and CYP2C19 both inform one tricyclic dose, so the identity
    names the decision and not a gene. Lane B, B17: the tricyclic decision
    was split from the opioid one and has an identity of its own; the
    retired lumped id has none, so a row that still carries it fails closed."""
    from econ.pgx_pathways import decision_identity
    pair = decision_identity("benefit:pgx:tricyclic_dosing")
    assert pair == ("genotype_guided_tricyclic_dosing",
                    "tricyclic_dose_related_toxicity_or_nonresponse")
    assert "cyp2d6" not in pair[0] and "cyp2c19" not in pair[0]
    assert decision_identity("benefit:pgx:codeine_antidepressant_metabolism") is None


def test_the_lumped_tca_decision_cannot_be_primary():
    """The retired id merged codeine analgesia with antidepressant dosing. A
    union identity deduplicates correctly and still describes two decisions,
    so it must not carry a single credit; the split keeps it refused."""
    from econ.qualified_surface import _role_for_decision
    role = _role_for_decision("benefit:pgx:codeine_antidepressant_metabolism")
    assert role is AggregationRole.NON_AGGREGATABLE


# ── PHASE 43: clopidogrel ─────────────────────────────────────────────

def test_clopidogrel_is_reportable_and_not_a_second_success():
    from econ.open_pathway_adjudication import adjudication
    adj = adjudication("benefit:pgx:clopidogrel")
    assert adj is not None
    assert not adj.aggregation_role.enters_subtotal


# ── PHASE 45/46: fail closed, order-independent ───────────────────────

def test_duplicate_primary_raises_rather_than_choosing():
    from econ.double_counting import DuplicateEconomicCredit
    ident = _ident("p:x", "i", "o")
    q = QualifiedEconomics(results=(_qualified(10.0, ident),
                                    _qualified(99.0, ident)))
    with pytest.raises(DuplicateEconomicCredit):
        q.total()


def test_the_surface_total_is_permutation_invariant():
    """Magnitudes span 1e-9 to 1e6 so that a left-to-right sum would
    differ in the last bits between orderings."""
    import itertools
    rs = [_qualified(v, _ident(f"p:{i}", f"i{i}", f"o{i}"))
          for i, v in enumerate([1234.56, 0.07, 987654.321, 1e-9])]
    base = QualifiedEconomics(results=tuple(rs)).total()
    for perm in itertools.permutations(rs):
        assert QualifiedEconomics(results=perm).total() == base


def test_a_missing_identity_is_excluded_and_reported():
    """PHASE 19/32. Exclude and report -- never guess, never a synthetic
    unique key."""
    from econ.double_counting import ExclusionReason
    bare = EconomicResultGateway.build(
        "NMB", 500.0, "USD",
        dimensions=[DimensionStatus(d, True, "published")
                    for d in EconomicResultGateway.required_dimensions("NMB")],
        arm="individual_health", benefit_id="benefit:unmigrated")
    q = QualifiedEconomics(results=(bare,))
    assert q.total() is None
    reasons = {r for _, r in q.aggregate().excluded}
    assert ExclusionReason.MISSING_ECONOMIC_IDENTITY in reasons


# ── PHASE 40: the legacy illustrative values stay out ─────────────────

def test_the_legacy_illustrative_ledger_cannot_reach_a_production_total():
    """$1,190,000 naive and $260,000 deduplicated. Neither may appear."""
    from econ.double_counting import (LEGACY_CREDIT_RECORDS,
                                      aggregate_credits, naive_total)
    r = aggregate_credits(LEGACY_CREDIT_RECORDS, headline_only=False)
    assert r.contributing == ()
    assert all(v is None for _, v in r.subtotals)
    assert naive_total() == pytest.approx(1_190_000.0)


# ── PHASE 50: constructs never collapse ───────────────────────────────

def test_two_constructs_do_not_become_one_headline():
    # THE REAL PRODUCTION PAIR. Exactly two quantities are
    # headline-admissible -- NMB and NPV_BENEFIT_MINUS_SPEND -- and they
    # are different constructs: one has a QALY term, the other has no
    # health term at all and the opposite sign convention. A single pgx
    # row emits both, so this is not a contrived case.
    q = QualifiedEconomics(results=(
        _qualified(1000.0, _ident("p:a", "i1", "o1")),
        _qualified(50.0, _ident(
            "p:b", "i2", "o2",
            construct=EconomicConstruct.NET_CASH_FLOW_NO_HEALTH_TERM),
            quantity="NPV_BENEFIT_MINUS_SPEND"),
    ))
    agg = q.aggregate()
    assert len(agg.qualifying_constructs) == 2
    assert q.total() is None, (
        "two qualifying constructs have no single headline; returning one "
        "of them would present a cost offset as a net benefit")


# ── PHASE 50/8: buckets obey the cross-construct rule too ─────────────

def test_a_bucket_never_sums_across_constructs():
    """A GUARD ON THE BUCKETS, NOT JUST THE HEADLINE. The two admissible
    quantities are different constructs with OPPOSITE sign conventions
    (NMB: higher is better; NPV_BENEFIT_MINUS_SPEND: positive is a
    saving). Adding them yields a number that is not any quantity, and
    it looks entirely reasonable. Four of five buckets once summed
    every matching row for the same reason."""
    from econ.result_qualification import ResultQualification as R
    src = (REPO / "econ/qualification/qualified_surface.py").read_text()
    body = src[src.index("def bucket("):src.index("def as_dict(")]
    assert "sole_subtotal" in body
    assert "sum(vals)" not in body
    q = QualifiedEconomics(results=(
        _qualified(1000.0, _ident("p:a", "i1", "o1")),
        _qualified(50.0, _ident(
            "p:b", "i2", "o2",
            construct=EconomicConstruct.NET_CASH_FLOW_NO_HEALTH_TERM),
            quantity="NPV_BENEFIT_MINUS_SPEND"),
    ))
    b = q.bucket()
    assert b["evidence_qualified_total"] is None
    assert b["evidence_qualified_total"] != 1050.0
    assert R is not None


# ── PHASE 59: JSON and HTML must call the converter identically ───────

def test_both_arms_call_collect_with_the_same_surfaces():
    """ONE CONVERTER IS NECESSARY AND NOT SUFFICIENT. The two arms
    called `collect()` with different argument lists, so the JSON
    omitted the replacement-testing and reproductive surfaces the HTML
    carried -- while the payload's own comment claimed the shared
    converter made drift impossible. A shared function called
    differently is two result sets."""
    import inspect

    from econ.qualified_surface import collect
    surfaces = {p for p in inspect.signature(collect).parameters
                if p.endswith("_econ") or p.endswith("_result")}

    json_src = (REPO / "report/payload.py").read_text()
    i = json_src.index("_collect_qualified(")
    json_call = json_src[i:i + 400]
    from report import renderers
    html_src = renderers.source_text()
    # The report now collects once, before the hero banner, and reuses it.
    j = html_src.index("_collect_early(\n        economics_result=")
    html_call = html_src[j:j + 400]

    for surface in sorted(surfaces):
        in_json = f"{surface}=" in json_call
        in_html = f"{surface}=" in html_call
        assert in_json == in_html, (
            f"{surface} is passed by one arm and not the other: "
            f"json={in_json} html={in_html}")


def test_the_payload_accepts_every_surface_collect_takes():
    """A surface the payload cannot accept is one the JSON can never
    carry, whatever the call site says."""
    import inspect

    from report.payload import build_report_payload
    params = set(inspect.signature(build_report_payload).parameters)
    for surface in ("substitution_econ", "reproductive_econ",
                    "economics_result", "voi_result", "personal_econ"):
        assert surface in params, surface
