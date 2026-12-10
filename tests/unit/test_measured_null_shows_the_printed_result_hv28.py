# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A measured null shows the result its zero follows from, labeled Published, beside the zero (inventory HV-28).

A finding a decision model values at a measured null read "Zero" in the base case and "Not projected" in the scenario, and the trial's printed
estimate stood nowhere on that table or in the chip. The project's ruling of 2026-11-29 ("fix ALL hidden values that are calculated"; "visible
but marked") with ruling (b) (a figure the evidence contradicts stays unprinted): the source's own result is shown under the `Published` label
with its citation, in the basis column of the projected table (every edition) and under the chip; the scenario cell still prints no figure.
Each printed result holds only the figures in the decision's note; a source that printed only a P value or a finding gets no interval.
Guideline no-change rows are not measured nulls and get nothing. The reference scenario and synthetic rows only.
"""
from __future__ import annotations

import html as _html
import re

import pytest

from core import provenance_labels as pl
from econ.totals import modeled_total as M
from econ.totals import projected_value as PV
from report import economic_opportunity as eo


def _text(h: str) -> str:
    return _html.unescape(re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", h)))


def _null_keys() -> dict[str, str]:
    """Every measured-null decision and wellness null, with the note its printed result must come from."""
    out = {k: d.note for k, d in M.DECISIONS.items() if d.basis == M.BASIS_MEASURED_NULL}
    out.update({f"wellness_{k.replace(' ', '_')}": v[1] for k, v in M.WELLNESS_NULLS.items()})
    return out


def test_every_measured_null_has_a_printed_result_and_nothing_else_does():
    keys = _null_keys()
    assert len(keys) >= 6, "anti-vacuity: the registry's measured nulls"
    assert set(M.PRINTED_NULL_RESULT) == set(keys)


@pytest.mark.parametrize("key", sorted(M.PRINTED_NULL_RESULT))
def test_each_printed_result_holds_only_figures_in_its_decisions_note(key):
    note = " ".join(_null_keys()[key].split())
    entry = M.PRINTED_NULL_RESULT[key]
    figures = re.findall(r"-?\d+(?:\.\d+)?%?|\.\d+", entry["text"])
    assert figures, "anti-vacuity"
    for x in figures:
        assert x.lstrip("-") in note, f"{key}: {x} is not in the decision's note"
    for p in re.findall(r"PMID \d+", entry["basis"]):
        src = M.DECISIONS[key].sources if key in M.DECISIONS else M.WELLNESS_NULLS[key.removeprefix("wellness_").replace("_", " ")][2]
        assert p in src, f"{key}: {p} is not one of the decision's sources"
    if "CI" in entry["text"]:
        assert "CI" in note, f"{key}: an interval the source's note does not print"


def test_the_shown_value_is_published_with_its_citation():
    [v] = M.printed_null_shown_values("naltrexone")
    assert v["label"] == pl.PUBLISHED and "PMID 25760804" in v["basis"] and "P = .32" in v["text"]
    assert M.printed_null_shown_values("warfarin") == [] and M.printed_null_shown_values("") == []


MT = {"decisions": [{"decision": "naltrexone", "label": "OPRM1-guided naltrexone", "genes": ["OPRM1"], "nmb": 0.0, "status": "MEASURED NULL"}]}


def _row(**kw):
    base = {"finding": "OPRM1 A118G", "gene": "OPRM1", "category": "Neurochemistry", "outcome_value": 0, "curated_outcome_value": 15000,
            "curated_qaly_gain": 0.3, "prevalence": 0.25, "intervention_cost": 200, "not_valued_reason": "source mismatch", "src": "curated"}
    base.update(kw)
    return base


def test_a_measured_null_entry_carries_the_result_and_keeps_its_zero():
    e = PV.entry_for(_row(), MT)
    assert e["state"] == PV.COMPUTED_ZERO and e["sound_value"] == 0.0
    assert [v["text"] for v in e["shown_values"]] == [M.PRINTED_NULL_RESULT["naltrexone"]["text"]]


def test_a_guideline_no_change_row_gets_no_printed_result():
    e = PV.entry_for(_row(gene="COMT", finding="COMT Val158Met", not_valued_reason="Valued at zero: a guideline: care does not change"),
                     {"decisions": []})
    assert e["state"] == PV.COMPUTED_ZERO and "shown_values" not in e


@pytest.fixture(scope="module")
def scenario():
    from tools.econ_reference_scenario import build
    return build()


def test_on_the_reference_scenario_both_measured_nulls_reach_the_table_with_their_results(scenario):
    pvs = scenario["payload"].projected_values
    nulls = [e for e in pvs["entries"] if e["state"] == PV.COMPUTED_ZERO and "measured null" in e["sound_text"]]
    assert len(nulls) >= 2 and all(e.get("shown_values") for e in nulls), "anti-vacuity: OPRM1 and vitamin D"
    t = _text(eo.hypothetical_block([], {}, projected=pvs))
    for e in nulls:
        row = t[t.index(e["finding"][:30]):]
        row = row[:row.index(e["shown_values"][0]["text"]) + len(e["shown_values"][0]["text"])]
        # project decision 2026-12-02 ("Show it, labeled"): the private table prints the contradicted curated figure beside the zero, said to be
        # contradicted and never summed (the public edition keeps "Not projected", below)
        assert "Contradicted by a measured null; never summed" in row and pl.PUBLISHED in row and e["shown_values"][0]["basis"] in row
    assert "P = .32" in t and "HR 0.98 (0.89 to 1.08)" in t


def test_the_public_edition_prints_it_too(scenario):
    from report.public_export import PUBLIC
    tok = PUBLIC.set(True)
    try:
        t = _text(eo.hypothetical_block([], {}, projected=scenario["payload"].projected_values))
    finally:
        PUBLIC.reset(tok)
    assert "HR 0.98 (0.89 to 1.08)" in t and "PMID 35939577" in t and "Not projected" in t


def test_the_chip_shows_it_under_the_zero_and_the_contradicted_figure_beside_it():
    e = PV.entry_for(_row(), MT)
    html = eo.projected_chip(e)
    t = _text(html)
    assert "contradicted by a measured null; never summed" in t and "P = .32" in t and pl.PUBLISHED in t and "PMID 25760804" in t
    assert "$" in t, "owner decision 2026-12-02: the contradicted projection is shown beside the zero, labeled"
    assert 'data-prov="published"' in html and "title=" not in html and "<details" not in html


def test_the_printed_result_passes_the_audit_as_an_input():
    from tools.audit import econ_parity as ep
    e = PV.entry_for(_row(), MT)
    html = f"<p>{eo.projected_chip(e)}</p>"
    art = ep._Artifact("t.html", html, whole_scope=True)
    i = art.doc.text.index(".32")
    assert art.is_input(i, i + 3), "a source's printed result sits in an input span"


def test_another_drugs_measured_null_is_not_a_rows_printed_result():
    """A CYP2D6 tricyclic row met the opioid-analgesia null by gene alone (E-129, fixed: the decision is keyed by the row's drug, so the row
    is no longer that null at all; tests/unit/test_projected_decision_keyed_by_drug_e129.py); the analgesia trial's result is never its
    evidence, and the codeine row keeps it."""
    mt = {"decisions": [{"decision": "opioid_analgesia", "label": "CYP2D6-guided opioid analgesia (codeine, tramadol)", "genes": ["CYP2D6"],
                         "nmb": 0.0, "status": "MEASURED NULL"}]}
    tricyclic = PV.entry_for(_row(gene="CYP2D6", finding="CYP2D6 Poor Metabolizer (tricyclic antidepressants)",
                                  drug="tricyclic antidepressants", not_valued_reason="not valued"), mt)
    codeine = PV.entry_for(_row(gene="CYP2D6", finding="CYP2D6 Poor Metabolizer (codeine / tramadol)", drug="codeine / tramadol",
                                not_valued_reason="not valued"), mt)
    assert codeine["state"] == PV.COMPUTED_ZERO and tricyclic["state"] != PV.COMPUTED_ZERO
    assert M.PRINTED_NULL_RESULT["opioid_analgesia"]["text"] not in [v["text"] for v in tricyclic.get("shown_values") or ()]
    assert [v["text"] for v in codeine["shown_values"]] == [M.PRINTED_NULL_RESULT["opioid_analgesia"]["text"]]


def test_the_tacrolimus_result_agrees_with_the_pgx_pages_printed_result():
    """Two `Published` texts cite the CYP3A5 trial on one report (HV-13's page and this table); their figures must not drift apart."""
    from econ.pathways.pgx.pgx_value_qualification import printed_result
    hv13 = printed_result("CYP3A5").statement
    for x in ("37.4%", "35.6%", "p = 0.79"):
        assert x in hv13 and x in M.PRINTED_NULL_RESULT["tacrolimus"]["text"], x
