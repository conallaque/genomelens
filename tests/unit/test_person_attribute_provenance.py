# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A value the model chose must never print as a fact about the person.

Age 35, wealth 60,000 and ancestry "European" all reached rendered pages for a
genome that supplied none of them. Age is the dominant economic lever — it sets
the horizon of every discounted quantity — so a defaulted age silently
conditions every dollar figure in the report.
"""

import pathlib
import pytest

from core.person_attribute import (AttributeProvenance, PersonAttribute,
                                   model_default, observed, unknown)
from tools.dev.pipeline_source import run_files

ROOT = pathlib.Path(__file__).resolve().parents[2]


# ── the type itself ──────────────────────────────────────────────────────

def test_a_model_default_may_not_render_as_a_fact():
    a = model_default("age", 35.0, "no age supplied")
    assert a.may_render_as_fact is False
    assert a.is_observation is False
    assert "model default" in a.display()
    assert a.display() != "35.0"


def test_an_observation_renders_plainly():
    a = observed("age", 52.0)
    assert a.may_render_as_fact is True
    assert a.display() == "52.0"


def test_unknown_never_invents_a_value():
    a = unknown("ancestry", "nothing declared")
    assert a.value is None
    assert a.display() == "not established"
    assert a.may_render_as_fact is False


def test_provenance_cannot_be_forged_with_a_bare_string():
    """A string would let any caller invent a provenance level."""
    with pytest.raises(TypeError):
        PersonAttribute("age", 35, "observed")


def test_a_model_default_must_say_what_it_defaulted():
    """An undisclosed default is the defect; an unreadable one is no better."""
    with pytest.raises(ValueError):
        model_default("age", 35.0, "")


def test_observation_requires_an_actual_value():
    assert observed("age", None).is_observation is False


# ── the resolver carries provenance ──────────────────────────────────────

def test_resolve_age_reports_a_default_as_a_default():
    from econ.value_of_information import _resolve_age
    a = _resolve_age(None)
    assert a.provenance is AttributeProvenance.MODEL_DEFAULT
    assert a.may_render_as_fact is False


def test_resolve_age_reports_a_real_age_as_observed():
    from econ.value_of_information import _resolve_age
    a = _resolve_age({"chronological_age": 52})
    assert a.provenance is AttributeProvenance.OBSERVED
    assert a.value == 52.0


def test_resolve_ancestry_reports_a_default_as_a_default():
    import pipeline
    a = pipeline._resolve_ancestry(None)
    assert a.provenance is AttributeProvenance.MODEL_DEFAULT
    assert a.may_render_as_fact is False


def test_resolve_ancestry_uses_a_declared_population():
    import pipeline
    a = pipeline._resolve_ancestry({"primary_population": "Ashkenazi Jewish"})
    assert a.provenance is AttributeProvenance.OBSERVED
    assert a.value == "Ashkenazi"


# ── the renderer discloses ───────────────────────────────────────────────

def test_the_ancestry_sentence_discloses_a_default():
    from report.renderers import _ancestry_basis
    assert _ancestry_basis({}) .startswith("not established")
    defaulted = _ancestry_basis({"ancestry_used": "European",
                                 "ancestry_provenance": "model_default"})
    assert "model default" in defaulted
    assert _ancestry_basis({"ancestry_used": "Ashkenazi",
                            "ancestry_provenance": "observed"}) == "Ashkenazi"


POPULATIONS = {"european", "african", "east asian", "south asian",
               "hispanic", "mediterranean", "ashkenazi"}


def _population_used_as_a_default(path):
    """Lines where a population name is a FALLBACK, not a label.

    Matched on the defect's shape rather than on the word: `x.get(k, "European")`
    substitutes a population when none was established, which is what prints a
    default as though the person had declared it. A code-to-label mapping like
    `{"EUR": "European"}` is not that and must not be flagged.

    Scanned on the AST, because a docstring explaining this very defect
    contains the literal a text scan looks for — the text form of this test
    failed on its own documentation.
    """
    import ast
    hits = []
    for node in ast.walk(ast.parse(path.read_text())):
        if not isinstance(node, ast.Call):
            continue
        f = node.func
        if not (isinstance(f, ast.Attribute) and f.attr == "get"):
            continue
        if len(node.args) < 2:
            continue
        d = node.args[1]
        if (isinstance(d, ast.Constant) and isinstance(d.value, str)
                and d.value.strip().lower() in POPULATIONS):
            hits.append((node.lineno, d.value))
    return hits


def test_no_population_literal_is_a_default_in_the_renderer():
    """The literal that printed "European" for a person who declared nothing."""
    from report import renderers
    assert not [p for p in renderers.source_files() if _population_used_as_a_default(p)]


def test_the_pipeline_does_not_hardcode_a_population_at_a_call_site():
    """A call site that hardcodes a population ignores the ancestry module
    entirely and states the default as though it were derived."""
    assert not [p for p in run_files() if _population_used_as_a_default(p)]


# ── the payload publishes it ─────────────────────────────────────────────

def test_the_payload_declares_a_person_inputs_field():
    """Provenance that stops at the engine boundary is provenance nobody can
    act on. The payload is what downstream artifacts read."""
    from report.payload import EconomicsReportPayload
    import dataclasses
    names = {f.name for f in dataclasses.fields(EconomicsReportPayload)}
    assert "person_inputs" in names


def test_the_payload_carries_provenance_through_from_the_engine():
    from report.payload import EconomicsReportPayload
    import dataclasses
    p = EconomicsReportPayload(
        person_inputs={"age": {"value": 35.0, "provenance": "model_default",
                               "is_observation": False, "note": "n/a"}})
    assert p.person_inputs["age"]["is_observation"] is False


def test_a_defaulted_attribute_is_never_marked_an_observation():
    """The one invariant every consumer relies on."""
    from econ.value_of_information import _resolve_age
    from core.person_attribute import AttributeProvenance
    a = _resolve_age(None)
    assert a.as_dict()["is_observation"] is False
    assert a.as_dict()["provenance"] == AttributeProvenance.MODEL_DEFAULT.value
    assert a.as_dict()["note"], "a default must explain itself"
