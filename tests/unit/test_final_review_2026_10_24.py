# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The final independent review of the public candidate (2026-10-24, reviewer R9): the generator defects it found in the demonstration PDFs and what
was changed. Each test names the finding it pins. Synthetic inputs and public fixtures only."""
from __future__ import annotations

import gzip
import json
from pathlib import Path

from econ import modeled_total as MT
from report import economic_opportunity as EO
from report import econ_anchor as EA
from report import renderers as R
from report.public_export import payload_from_json
from report.reader_text import reader_text

FX = Path(__file__).resolve().parents[1] / "fixtures" / "presentation"


def _payload(name):
    with gzip.open(FX / f"{name}.json.gz") as f:
        return payload_from_json(json.load(f))


def test_the_benign_wilson_row_is_never_read_as_a_carrier_finding():
    """R9 M4: "Wilson Disease (variable) carrier (uncertain)" stood beside the row's own reason that the allele is a ClinVar-benign polymorphism."""
    for label in ("Wilson Disease (variable) carrier (uncertain)", "Wilson Disease (variable) affected (uncertain)"):
        out = reader_text(f"<td>{label}</td>")
        assert "benign polymorphism" in out and "carrier" not in out and "affected" not in out, out
    # the same label clipped in a list of findings reported without a value
    assert reader_text("Wilson Disease (variable) carrier…") == "ATP7B rs1061472 (benign polymorphism)…"
    # a Wilson row that is not the curated polymorphism row keeps its own label
    assert reader_text("Wilson Disease carrier (pathogenic)") == "Wilson Disease carrier (pathogenic)"


def test_the_tacrolimus_note_calls_the_rejection_endpoint_an_underpowered_secondary():
    """R9 M3: the engine's own refusal text says the rejection secondary (p = 0.82) is underpowered and deliberately not argued from; the note listed it as
    evidence without saying so."""
    note = MT.DECISIONS["tacrolimus"].note
    assert "rejection, an underpowered secondary endpoint, did not differ (p = 0.82)" in note
    assert "37.4% vs 35.6%, p = 0.79" in note and "CPIC (strong) advises a 1.5 to 2 times starting dose for expressers" in note
    ev = R._null_evidence({"context": {"decision": "tacrolimus"}}, {"decisions": [{"decision": "tacrolimus", "note": note}]})
    assert "CPIC (strong)" in ev, "the clause cut at 640 characters must not drop the guideline clause"


def test_the_measured_null_sentence_names_the_population_it_was_measured_in():
    """R9 M3: the README named kidney transplant recipients; the page never did."""
    note = MT.DECISIONS["tacrolimus"].note
    mt = {"decisions": [{"decision": "tacrolimus", "note": note}]}
    pop = "kidney transplant recipients (the trial: low immunological risk, living donors)"
    t = R._null_health({"context": {"decision": "tacrolimus", "population": pop}}, mt)
    assert t.startswith(f"measured null in {pop}: ")
    assert R._null_health({"context": {"decision": "tacrolimus"}}, mt).startswith("measured null: ")      # no population stored, none invented


def test_a_supported_zero_made_only_of_measured_nulls_is_the_same_true_zero_as_the_finding():
    """R9 M3: the same $0 was badged EVIDENCE-QUALIFIED · TRUE ZERO as a finding and ASSUMPTION-DRIVEN SCENARIO as the supported calculation. A measured
    null does not depend on the assumed age."""
    p = _payload("huC8266A")                                  # the supported calculation is one measured null (naltrexone), $0
    e = {x.key: x for x in EA.modeled_total_entities(p)}["d:SCENARIO_AT_STATED_AGE"]
    assert (e.state, e.qualification, e.value) == ("TRUE_ZERO", "evidence_qualified", 0.0)
    assert R.economic_category_badge(e) == "EVIDENCE-QUALIFIED · TRUE ZERO"


def test_a_supported_value_above_zero_stays_a_scenario_at_the_stated_age():
    """R9 M3 (the other side): only an all-measured-null supported calculation changes its badge; a value that depends on the age does not."""
    for name in ("NA12878", "hu9B70F8"):                     # supported rows include modeled decisions, so the value depends on the age
        p = _payload(name)
        e = {x.key: x for x in EA.modeled_total_entities(p)}["d:SCENARIO_AT_STATED_AGE"]
        assert (e.state, e.qualification) == ("UNRESOLVED", "assumption_driven"), name


def test_the_assumed_step_behind_a_shorter_surveillance_interval_is_stated_and_a_fitted_value_is_not():
    """R9 M8: the 2-yearly hazard ratio (0.535) is the fitted 3-yearly 0.585 less the source's stated 0.05 per year shorter; the page listed the age, the
    timing and the comparator and not this. A 3-yearly protocol uses the fitted value itself and says nothing."""
    def text(gene):
        mt = {"decisions": [{"decision": "x", "inputs": [i.as_dict() for i in MT._lynch_inputs(gene, "male")]}]}
        return EO._effect_assumption(mt, "x")
    assert text("MSH2") == "the 2-yearly effect (hazard ratio 0.535) is the source's assumption: 0.05 below its fitted 3-yearly 0.585"
    assert text("MLH1") == "the yearly effect (hazard ratio 0.487) is the source's assumption: 0.10 below its fitted 3-yearly 0.587"   # 1-yearly: two steps
    assert text("MSH6") == "" and text("PMS2") == ""
    assert EO._effect_assumption({"decisions": [{"decision": "y", "inputs": []}]}, "y") == ""
