# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The cohort view's declined list names every declined finding with what the curated model gives ONE person, labeled, never scaled (HV-65).

`_corrected_cohort_items` records each finding it declines (`_decline`: name, category, reason) and the payer panel listed the first 40 names
with their reasons, then "and N more". The curated figure stayed on each row and was never shown. The project's ruling of 2026-11-29 ("fix ALL
hidden values that are calculated"; "visible but marked"), with ruling (c) and the cohort's own rule that scaling a refused value across the
membership would monetize it by the back door: every declined finding is listed, and each one the personal projected table gives a figure
carries that same per-person figure under `Calculated from published data` (a measured null, a guideline no-change row, a duplicate and a
reproductive carrier get none, as on that table); no cohort figure moves. An item the qualified projection leaves out
shows its own corrected per-member figure, not multiplied by the membership. Synthetic rows only.

THE DEFECT FIXED 2026-11-30 (Lane C's batch 15-19 audit, Lane A's confirmation): the cohort view decided each figure with
`entry_for(row, {})`, an empty modeled total, because it is built before the decision models run. A finding the report values by its
decision model, or whose decision model measured a null, never reached that verdict there, so the list printed the curated figure the
personal table withholds (133 rows in 49 of the 50 audit genomes). The cohort view now carries no figure; `with_declined_figures` attaches
each one from the report's own projected entries (the payload and the cohort page apply it).
"""
from __future__ import annotations

import html as _html
import re

import pytest

from core import provenance_labels as pl
from econ.totals import health_economics as he
from econ.totals import projected_value as PV
from report.pages.economics import tables as T

COHORT = 100_000
_PRICED = {"finding": "Priced control", "category": "Cardiometabolic", "prevalence": 0.5, "outcome_value": 100_000, "qaly_gain": 0.4,
           "intervention_cost": 1400.0}


def _refused(i: int, **kw) -> dict:
    return dict(_PRICED, finding=f"Refused finding {i}", outcome_value=0, qaly_gain=0.0, registry_basis="hypothetical",
                curated_outcome_value=20_000 + i, curated_qaly_gain=0.2, prevalence=0.1, intervention_cost=300.0, **kw)


def _text(h: str) -> str:
    return _html.unescape(re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", h)))


ROWS = [dict(_PRICED)] + [_refused(i) for i in range(45)] + [dict(_PRICED, finding="No curated figure", outcome_value=0, qaly_gain=0.0,
                                                                  registry_basis="hypothetical")]


def _aligned(rows: list[dict], mt: dict | None = None) -> dict:
    """The cohort view's correction with each declined row's figure from the projected entries, as the payload and the page attach it."""
    econ = {"findings_with_economics": rows}
    raw = he._corrected_cohort_items(econ)[1]
    return PV.with_declined_figures({"correction": raw}, PV.projected_values(econ, mt or {})["entries"])["correction"]


@pytest.fixture(scope="module")
def corr():
    return _aligned(ROWS)


def test_the_cohort_view_itself_carries_no_per_person_figure():
    """Built before the decision models run, it cannot know the one verdict, so it decides no figure (E-133)."""
    raw = he._corrected_cohort_items({"findings_with_economics": ROWS})[1]["excluded_not_valued"]
    assert len(raw) == 46 and not any("per_person_value" in e or "shown_values" in e for e in raw)


def test_each_declined_row_carries_the_personal_tables_figure(corr):
    excl = {e["finding"]: e for e in corr["excluded_not_valued"]}
    assert len(excl) == 46, "anti-vacuity: 45 refused rows and one with no curated figure"
    for i in range(45):
        e = excl[f"Refused finding {i}"]
        assert e["per_person_value"] == he.curated_projection(_refused(i))["net"]
        [v] = e["shown_values"]
        assert v["label"] == pl.CALCULATED_FROM_PUBLISHED and "not scaled to the cohort" in v["basis"]
        assert f"${e['per_person_value']:,.0f}" in v["text"]
    assert "shown_values" not in excl["No curated figure"] and "per_person_value" not in excl["No curated figure"]


def test_no_cohort_figure_moves():
    t = he._cohort_totals({"findings_with_economics": ROWS}, COHORT, qualified_only=False)
    only = he._cohort_totals({"findings_with_economics": [dict(_PRICED)]}, COHORT, qualified_only=False)
    keys = ("total_intervention_cost", "total_cost_averted", "total_qalys", "incremental_cost", "net_cash", "n_findings", "unique_members_affected",
            "intervention_events")
    assert only["total_cost_averted"], "anti-vacuity: the priced control is projected"
    for k in keys:
        assert t[k] == only[k], k


def test_the_panel_lists_every_name_with_its_figure_and_no_overflow_line(corr):
    html = T._cohort_corrections_html({"correction": corr, "affected_members": 1})
    t = _text(html)
    assert "Declined a value: 46 finding(s)" in t
    for i in range(45):
        assert f"Refused finding {i} " in t
    assert t.count("Per person, on the curated model: about $") == 45 and "more." not in t
    assert t.count(pl.CALCULATED_FROM_PUBLISHED) == 45 and 'data-prov="computed"' in html and "<details" not in html


def test_the_figures_pass_the_audit_as_marked_values(corr):
    from tools.audit import econ_parity as ep
    html = T._cohort_corrections_html({"correction": corr, "affected_members": 1}) + "<p>A figure of $9,876 planted beside it.</p>"
    art = ep._Artifact("t.html", html, whole_scope=True)
    s = art.doc.text.index("Per person, on the curated model: about $") + len("Per person, on the curated model: about ")
    assert art.is_illustrative(s, s + 4)
    j = art.doc.text.index("$9,876")
    assert not art.is_illustrative(j, j + 6)


def test_an_item_left_out_of_the_qualified_projection_shows_its_per_member_figure():
    t = he._cohort_totals({"findings_with_economics": [dict(_PRICED)]}, COHORT)
    [np] = t["not_projected"]
    items = he._corrected_cohort_items({"findings_with_economics": [dict(_PRICED)]})[0]
    [v] = np["shown_values"]
    assert v["label"] == pl.CALCULATED_FROM_PUBLISHED and f"${items[0]['net']:,.0f}" in v["text"] and "not multiplied by the membership" in v["basis"]
    assert t["n_findings"] == 0 and t["total_cost_averted"] is None, "the qualified projection still admits nothing"


def test_the_nothing_to_project_panel_shows_them_too():
    econ = {"findings_with_economics": ROWS}
    econ["payer_impact"] = he.scale_to_payer(econ)
    t = _text(T._cohort_projection_html(econ))
    assert "No finding carried a value to project" in t
    assert t.count("Per person, on the curated model: about $") == 45 and "Per affected member: about $" in t


@pytest.mark.parametrize("kw", [
    # the curated table's guideline row as its producer writes it (its mark, read since E-210, not words in its reason)
    {"not_valued_reason": "No change in care (guideline): a guideline: care does not change", "registry_basis": "guideline-no-change"},
    {"not_valued_reason": "valued at zero: a trial measured the effect and found none (OPRM1-guided naltrexone)"},
    {"not_valued_reason": "duplicate of a finding already counted; a second figure would double count"},
    {"not_valued_reason": "carrier status", "clinical_state": "recessive_carrier"},
], ids=["guideline-no-change", "measured-null", "double-count", "recessive-carrier"])
def test_a_row_whose_projected_table_prints_no_figure_gets_none_here_either(kw):
    """The projected table shows "Not projected" for a figure the evidence contradicts (ruling b) and a pointer where a second figure would be
    wrong; the cohort list follows the same verdict, so it never prints what the personal table withholds."""
    row = dict(_PRICED, finding="Withheld kind", outcome_value=0, qaly_gain=0.0, curated_outcome_value=18_000, curated_qaly_gain=0.3,
               prevalence=0.2, intervention_cost=200.0, **kw)
    assert he.curated_projection(row) is not None, "anti-vacuity: a curated figure exists on the row"
    [e] = _aligned([row])["excluded_not_valued"]
    assert "shown_values" not in e and "per_person_value" not in e
    assert PV.entry_for(row, {})["state"] in (PV.COMPUTED_ZERO, *PV.POINTER_STATES)


def test_a_shown_figure_is_the_projected_tables_own():
    row = _refused(3)
    assert _aligned([row])["excluded_not_valued"][0]["per_person_value"] == PV.entry_for(row, {})["projected_value"]


_BRCA2 = {"finding": "BRCA2 pathogenic variant (heterozygous)", "gene": "BRCA2", "category": "Cancer", "prevalence": 0.2, "outcome_value": 0,
          "qaly_gain": 0.0, "curated_outcome_value": 18_000, "curated_qaly_gain": 0.3, "intervention_cost": 200.0,
          "not_valued_reason": "Not priced"}


@pytest.mark.parametrize("mt", [
    {"decisions": [{"decision": "carrier_brca2_prostate_psa", "genes": ["BRCA2"], "nmb": 41.67, "status": "CALCULATED", "label": "PSA"}]},
    {"decisions": [{"decision": "carrier_brca2_prostate_psa", "genes": ["BRCA2"], "nmb": None, "status": "MEASURED NULL", "label": "PSA"}]},
    {"no_change_in_care": [{"gene": "BRCA2", "reason": "a guideline: care does not change"}]},
], ids=["valued-by-decision", "decision-measured-null", "guideline-no-change-row"])
def test_a_finding_the_decision_models_decide_gets_no_figure_in_the_cohort_list(mt):
    """THE DEFECT: the row's own words give a figure, the report's decision models withhold it; the cohort list follows the models."""
    assert PV.entry_for(_BRCA2, {})["projected_value"], "anti-vacuity: without the decision models the curated figure is reached"
    assert PV.entry_for(_BRCA2, mt)["state"] in (PV.COMPUTED_ZERO, *PV.POINTER_STATES)
    [e] = _aligned([_BRCA2], mt)["excluded_not_valued"]
    assert "per_person_value" not in e and "shown_values" not in e


def test_the_payload_attaches_the_figures_from_its_own_projected_table():
    """Whole path: the payload's cohort view equals `with_declined_figures` over the payload's projected entries, and the cohort view
    the engine computed is not changed by it."""
    import inspect

    from report import payload as P
    assert "_cohort_with_declined_figures(adv.cohort_projection, _pvals)" in inspect.getsource(P.build_report_payload)
    cohort = {"correction": {"excluded_not_valued": [{"finding": "X", "reason": "r", "per_person_value": 5.0, "shown_values": [{}]}]}}
    out = P._cohort_with_declined_figures(cohort, {"entries": [{"finding": "x", "state": PV.COMPUTED_ZERO, "projected_value": 5.0}]})
    assert out["correction"]["excluded_not_valued"] == [{"finding": "X", "reason": "r"}]
    assert cohort["correction"]["excluded_not_valued"][0]["per_person_value"] == 5.0, "the input is not changed"


def test_a_conditional_entry_gets_no_figure_in_the_cohort_list():
    """A conditional value (value if the context arises x its chance) is not 'the curated model', and its rows' verdict disagrees with it
    (E-132, open): the cohort list prints no figure for it, as before the fix."""
    assert PV.declined_figure({"finding": "c", "state": PV.CONDITIONAL, "projected_value": 24.64}) == {}
    assert PV.declined_figure({"finding": "a", "state": PV.CALL_NOT_ESTABLISHED, "projected_value": 54.0})["per_person_value"] == 54.0
