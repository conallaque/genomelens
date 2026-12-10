# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""An age STATED for the run is an assumption, not an observation (2026-09-27).

The public demonstration passes one `--age 45` for every genome because the
public profiles give only an age bracket. The engine read that as the person's
age, so every age-dependent value built on it was labeled evidence-supported,
and the payload said `age_observed: true`. `--age-source` now declares such an
age a STATED ASSUMPTION. The rule, fixed before any cohort output was looked
at:

  * a row whose value reads the age carries the input "age stated, not
    observed" and is research, exactly as a row priced with no age at all
    carries "age not observed";
  * the value itself is unchanged and stays visible;
  * a self-reported or observed age changes nothing;
  * a measured null or a guideline no-change is zero at any age and keeps its
    status.

Completeness is measured rather than listed: every row whose value or
presence changes between the stated age and no age at all must carry the
input. Synthetic inputs only.
"""
from __future__ import annotations

import pytest

from econ import modeled_total as MT

WTP = 100_000.0
STATED = {"value": 45.0, "provenance": "stated_assumption",
          "note": "demonstration age; the public profile gives a bracket"}
SELF = {"value": 45.0, "provenance": "user_supplied",
        "note": "self-reported with --age"}


def _coi(gene, coi, **extra):
    return dict({"kind": "coi", "gene": gene, "label": f"{gene} pathogenic",
                 "coi_key": coi, "condition": coi, "econ_inert": False,
                 "clinical_state": ""}, **extra)


def _pgx(gene, drug, phenotype="Intermediate Metabolizer"):
    return {"kind": "pgx", "finding": f"{gene} {phenotype} ({drug})",
            "gene": gene, "phenotype": phenotype, "drug": drug,
            "registry_basis": "curated",
            "cea_effect_status": "RANDOMISED_CONCURRENT",
            "cea_parameter_status": "COST_AND_UTILITY_SOURCED",
            "canonical_benefit_id": f"benefit:pgx:{drug}"}


DISEASE = [_coi("MSH2", "Colorectal"), _coi("LDLR", "Cardiovascular"),
           _coi("RYR1", "Pathogenic")]
FWE = [_pgx("CYP2C19", "clopidogrel"),
       _pgx("CYP2D6", "codeine", phenotype="Poor Metabolizer (PM)"),
       _pgx("CYP3A5", "tacrolimus")]


def _b(*, age, sex="male", **kw):
    return MT.build(disease_rows=[dict(r) for r in DISEASE],
                    fwe_rows=[dict(r) for r in FWE], pgx_table={},
                    evidence_haircut=lambda c: 1.0, wtp=WTP, test_cost=599.0,
                    alt_wtp=None, sex=sex, age=age, **kw)


def _rows(mt):
    return {r.get("decision") or r.get("condition"): r
            for k in ("conditions", "decisions")
            for r in mt.get(k) or ()}


def _side_rows(mt):
    """The values shown outside both totals: relatives' cascade values and
    context-conditional values. They read the age too."""
    return {r.get("key") or r.get("decision"): r
            for k in ("other_beneficiaries", "conditional")
            for r in mt.get(k) or ()}


def _stated(r):
    return any(i.get("name") == MT.AGE_STATED_INPUT for i in r.get("inputs") or ())


@pytest.fixture(scope="module")
def runs():
    return {"stated": _b(age=45, age_attribute=STATED),
            "self": _b(age=45, age_attribute=SELF),
            "plain": _b(age=45),
            "none": _b(age=None)}


def test_a_stated_age_makes_every_age_reading_row_research(runs):
    rows = _rows(runs["stated"])
    moved = [k for k, r in rows.items() if _stated(r)]
    # the carrier and drug rows this genome prices all read the age
    # (the Lynch decision row: Guzauskas's age-30 row, then the engine's own model from 2026-10-23 (F6), and Guzauskas's age-30 row,
    # carried to the stated age, again since decision D-045 (2026-11-19), which made the engine model DEFAULT / ASSUMPTION:
    # carrier_lynch_msh2_male -> carrier_lynch; Bennette's is an alternative)
    # (closure pass 2026-09-28: no FH value at 45 above Spencer's printed ages)
    assert "carrier_lynch" in set(moved) and "clopidogrel" in set(moved)
    for k in moved:
        assert rows[k]["status"] not in MT.EVIDENCE_SUPPORTED, k
    assert runs["stated"]["age_observed"] is False
    assert runs["stated"]["age_basis"]["stated_assumption"] is True


def test_the_value_is_unchanged_and_still_shown(runs):
    stated, plain = _rows(runs["stated"]), _rows(runs["plain"])
    assert set(stated) == set(plain)
    for k in stated:
        assert stated[k]["nmb"] == plain[k]["nmb"], k


def test_a_self_reported_age_changes_nothing(runs):
    s, p = _rows(runs["self"]), _rows(runs["plain"])
    assert {k: (r["status"], r["nmb"]) for k, r in s.items()} == \
        {k: (r["status"], r["nmb"]) for k, r in p.items()}
    assert not any(_stated(r) for r in s.values())
    assert runs["self"]["age_observed"] is True
    assert runs["self"]["evidence_supported_value"] == \
        runs["plain"]["evidence_supported_value"]


def test_a_measured_null_is_zero_at_any_age_and_keeps_its_status(runs):
    rows = _rows(runs["stated"])
    nulls = [r for r in rows.values()
             if r.get("basis") in (MT.BASIS_MEASURED_NULL, MT.BASIS_NO_CHANGE)]
    assert nulls, "the fixture must include a measured null"
    for r in nulls:
        assert not _stated(r)
        assert r["status"] in MT.EVIDENCE_SUPPORTED


def test_the_evidence_value_moves_to_research_by_exactly_the_marked_rows(runs):
    st, pl = runs["stated"], runs["plain"]
    moved = sum(float(r["nmb"]) for r in _rows(st).values()
                if _stated(r) and _rows(pl)[r.get("decision") or r.get("condition")]
                ["status"] in MT.EVIDENCE_SUPPORTED)
    assert st["evidence_supported_value"] == pytest.approx(
        pl["evidence_supported_value"] - moved, abs=0.02)
    assert st["research_value"] == pytest.approx(
        pl["research_value"] + moved, abs=0.02)


def test_completeness_every_row_that_depends_on_the_age_is_marked(runs):
    """Measured, not listed: a row whose value, status or presence differs
    between the stated age and no age at all reads the age."""
    st, none = _rows(runs["stated"]), _rows(runs["none"])
    for k, r in st.items():
        other = none.get(k)
        reads_age = (other is None or other["nmb"] != r["nmb"]
                     or any("age not observed" in str(i.get("name"))
                            for i in other.get("inputs") or ()))
        if reads_age and r.get("basis") not in (MT.BASIS_MEASURED_NULL,
                                                MT.BASIS_NO_CHANGE):
            assert _stated(r), f"{k} reads the age but is not marked"
        if _stated(r):
            assert reads_age, f"{k} is marked but does not read the age"


def test_values_outside_the_totals_carry_the_stated_age_too(runs):
    """A relatives' cascade value and a context-conditional value are read at
    the carrier's age at identification: shown beside the totals, and
    labeled by the same rule when that age is stated."""
    st, none = _side_rows(runs["stated"]), _side_rows(runs["none"])
    assert st, "anti-vacuity: the fixture carries cascade or conditional values"
    for k, r in st.items():
        if r.get("inputs") is None:
            continue
        other = none.get(k)
        reads_age = (other is None or (other.get("value") or other.get(
            "value_if_context")) != (r.get("value") or r.get("value_if_context")))
        if reads_age:
            assert _stated(r), f"{k} reads the age but is not marked"
            assert r["status"] not in MT.EVIDENCE_SUPPORTED, k


# ── the standardized scenario at the stated age (project, 2026-09-27) ──────

def test_the_scenario_is_the_same_calculation_with_the_age_read_as_fact(runs):
    """"Modeled net monetary benefit at assumed age 45": the rows every model
    input of which is sourced at that age -- exactly what an observed age of
    45 would make evidence-supported -- with nothing requalified."""
    st, pl = runs["stated"], runs["plain"]
    sc = st["scenario_at_stated_age"]
    assert sc["label"] == "Modeled net monetary benefit at assumed age 45"
    assert sc["title"].startswith("Standardized economic scenarios: age 45")
    assert sc["value"] == pytest.approx(pl["evidence_supported_value"], abs=0.01)
    assert sc["further_limited_value"] == pytest.approx(pl["research_value"], abs=0.01)
    assert sc["value_drift_rows"] == []
    want = {d["decision"] for d in pl["decisions"]
            if d["status"] in MT.EVIDENCE_SUPPORTED and d.get("nmb") is not None}
    assert set(sc["rows"]) == want
    # no qualification is promoted: every row the scenario calls supported
    # keeps its assumption-driven status in the run itself
    for d in st["decisions"]:
        if d["decision"] in sc["rows"] and _stated(d):
            assert d["status"] not in MT.EVIDENCE_SUPPORTED
            assert d["hypothetical_status_if_age_observed"] in MT.EVIDENCE_SUPPORTED


def test_no_scenario_without_a_stated_age(runs):
    assert "scenario_at_stated_age" not in runs["self"]
    assert "scenario_at_stated_age" not in runs["plain"]
    assert "scenario_at_stated_age" not in runs["none"]


def test_the_page_leads_with_the_scenario_and_states_no_donor_zero(runs):
    import re
    from econ import qualified_surface as QS
    from report.renderers import render_economic_categories
    st = runs["stated"]
    q = QS.collect(voi_result={"modeled_total": st})
    d = q.as_dict()
    assert d["donor_value"]["state"] == "NOT_ESTABLISHED_CONTEXT"
    h = render_economic_categories({"modeled_total": st, "qualified_economics": d})
    t = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", h))
    sc = st["scenario_at_stated_age"]
    # the section is headed as the strict test since the presentation brief (reviewer, 2026-10-22); the engine's own label above
    # is unchanged
    assert "Supported calculation at assumed age 45" in t
    lead = t[t.index("Supported calculation at assumed age 45"):]
    fig = f"${sc['value']:,.0f}"
    assert fig in lead[:400], lead[:400]
    assert "AGE 45 ASSUMED" in lead[:400]
    assert "EVIDENCE-QUALIFIED" not in lead[:lead.index(fig) + 200]
    # A states the donor value as not established and prints no donor $0
    a = t[t.index("A. Donor-specific economic value"):t.index("B. Other modeled")]
    assert "Not established with available context" in a
    assert not re.search(r"\$0(?![\d,.])[^·]{0,40}(donor|headline)", a)
    # the genuine zeros keep their figures, marked as such
    assert "TRUE ZERO" in a
    # and the carrier row says what supports it and what does not match
    assert "Model evidence: supported" in t
    assert "donor context: not established with available context" in t


def test_the_hypothetical_never_overwrites_the_donors_age_provenance(monkeypatch):
    """The age-45 scenario is an isolated hypothetical: with it attached or
    not, every field of the donor's own record is identical -- the age stays a
    stated assumption, every age-dependent row keeps its stated-age input and
    its research status -- apart from the fields named hypothetical."""
    import copy
    with_h = _b(age=45, age_attribute=STATED)
    monkeypatch.setattr(MT, "_attach_scenario_at_stated_age",
                        lambda out, at, age, why: None)
    without = _b(age=45, age_attribute=STATED)
    assert "scenario_at_stated_age" not in without
    sc = with_h.pop("scenario_at_stated_age")
    assert sc["hypothetical"] is True and sc["provenance"] == "stated_assumption"
    stripped = copy.deepcopy(with_h)
    for k in MT._STATUS_LISTS:
        for r in stripped.get(k) or ():
            r.pop("hypothetical_status_if_age_observed", None)
    for k in ("age_basis", "age_observed", "evidence_supported_value",
              "research_value", *MT._STATUS_LISTS):
        assert stripped.get(k) == without.get(k), k
    assert with_h["age_basis"]["stated_assumption"] is True
    assert with_h["age_observed"] is False
