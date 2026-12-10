# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The health-record lab parser, and the defects real records exposed.

Every fixture below is SYNTHETIC. The public participants' own values are
deliberately not reproduced here: a regression test that encodes one
person's measurements stops testing the parser and starts testing whether
that person's file still exists.

What the real records contributed was the SHAPE of the problem -- attribute
-bearing <tr> tags, a narrative table holding the only numeric result, an
analyte name that a substring alias silently swallowed.
"""
from __future__ import annotations

import pathlib

import pytest

from core.health_record_labs import discover_labs
from wellness.hormone_markers import resolve_marker

_CCR = """<?xml version="1.0"?><ContinuityOfCareRecord><Body><Results><Result>
<Test><DateTime><ExactDateTime>2011-02-23</ExactDateTime></DateTime>
<Description><Text>WBC COUNT</Text></Description>
<TestResult><Value>7.1</Value><Units><Unit>K/uL</Unit></Units></TestResult></Test>
<Test><DateTime><ExactDateTime>2011-02-23</ExactDateTime></DateTime>
<Description><Text>Lymphocytes %, automated count</Text></Description>
<TestResult><Value>31</Value><Units><Unit>%</Unit></Units></TestResult></Test>
<Test><DateTime><ExactDateTime>2011-02-23</ExactDateTime></DateTime>
<Description><Text>CHLAMYDIA RNA</Text></Description>
<TestResult><Value>Negative</Value><Units><Unit></Unit></Units></TestResult></Test>
<Test><DateTime><ExactDateTime>2011-02-23</ExactDateTime></DateTime>
<Description><Text>Glomerular filtration rate</Text></Description>
<TestResult><Value>&gt;60</Value><Units><Unit>mL/min</Unit></Units></TestResult></Test>
</Result></Results></Body></ContinuityOfCareRecord>"""

#: Note the ID attributes on <tr> and <td>. A pattern written as "<tr>"
#: matches none of these, and the parser silently returned zero numeric
#: results from a document full of them.
_CCDA = """<?xml version="1.0"?><ClinicalDocument xmlns="urn:hl7-org:v3">
<component><structuredBody><component><section><title>Results</title><text>
<paragraph>LAB PANEL - Final result (06/15/2016 9:23 AM)</paragraph>
<table><thead><tr><th>Component</th><th>Value</th><th>Ref Range</th></tr></thead>
<tbody>
<tr ID="R1"><td ID="R1N">WBC</td><td>7.10</td><td>3.70 - 10.40 K/uL</td></tr>
<tr ID="R2"><td ID="R2N">MCV</td><td>88.0</td><td>82.0 - 99.0 fL</td></tr>
<tr ID="R3"><td ID="R3N">NRBC %</td><td>0.0</td><td>%</td></tr>
</tbody></table></text></section></component></structuredBody></component>
</ClinicalDocument>"""


@pytest.fixture()
def ccr(tmp_path) -> str:
    p = tmp_path / "rec.xml"
    p.write_text(_CCR, encoding="utf-8")
    return str(p)


@pytest.fixture()
def ccda(tmp_path) -> str:
    p = tmp_path / "ccda.xml"
    p.write_text(_CCDA, encoding="utf-8")
    return str(p)


def test_ccr_numeric_results_are_found(ccr) -> None:
    labs = {d.label: d for d in discover_labs(ccr)}
    assert labs["WBC COUNT"].value == 7.1
    assert labs["WBC COUNT"].unit == "K/uL"
    assert labs["Lymphocytes %, automated count"].value == 31.0


def test_a_word_result_is_kept_but_not_numeric(ccr) -> None:
    """"Negative" is a result. Coercing it to 0 would be a different claim,
    and dropping it would make the miss invisible."""
    labs = {d.label: d for d in discover_labs(ccr)}
    chlamydia = labs["CHLAMYDIA RNA"]
    assert chlamydia.raw_value == "Negative"
    assert chlamydia.value is None
    assert chlamydia.is_numeric is False


def test_a_censored_value_keeps_its_operator(ccr) -> None:
    """">60" is censored. Recording 60 invents precision the laboratory
    explicitly declined to give."""
    gfr = {d.label: d for d in discover_labs(ccr)}["Glomerular filtration rate"]
    assert gfr.value == 60.0
    assert gfr.operator == ">"


def test_ccda_rows_with_attributes_are_parsed(ccda) -> None:
    """The defect PUBLIC_DEV exposed: <tr ID="..."> did not match "<tr>",
    so a document with 610 rows yielded zero numeric results."""
    labs = {d.label: d for d in discover_labs(ccda)}
    assert labs["WBC"].value == 7.10
    assert labs["MCV"].value == 88.0


def test_ccda_reference_intervals_and_units_are_preserved(ccda) -> None:
    wbc = {d.label: d for d in discover_labs(ccda)}["WBC"]
    assert (wbc.ref_low, wbc.ref_high) == (3.70, 10.40)
    assert wbc.unit == "K/uL"


def test_a_unitless_range_cell_does_not_fabricate_bounds(ccda) -> None:
    nrbc = {d.label: d for d in discover_labs(ccda)}["NRBC %"]
    assert nrbc.ref_low is None and nrbc.ref_high is None


# ── the analyte-collapse defect ─────────────────────────────────────────

def test_bioavailable_testosterone_is_not_total_testosterone() -> None:
    """Found against a real public record and fixed generically.

    Bioavailable testosterone runs roughly 50-190 ng/dL; total runs roughly
    300-1000. Resolving one to the other turns an ordinary bioavailable
    result into a profoundly low total-testosterone finding, with the
    laboratory's own interval discarded on the way. The substring alias
    "testosterone" swallowed the qualifier.
    """
    assert resolve_marker("TESTOSTERONE,BIOAVAIL") == "testosterone_bioavailable"
    assert resolve_marker("Bioavailable Testosterone") == "testosterone_bioavailable"
    assert resolve_marker("Testosterone, Total") == "testosterone_total"
    assert resolve_marker("Free Testosterone(Direct)") == "testosterone_free"


@pytest.mark.parametrize("label", [
    "TESTOSTERONE,BIOAVAIL", "Bioavailable Testosterone",
    "Testosterone Bioavail", "non-SHBG bound testosterone",
])
def test_no_bioavailable_spelling_collapses_to_total(label) -> None:
    assert resolve_marker(label) != "testosterone_total", (
        f"{label!r} resolved to total testosterone; the reference interval "
        f"for the two analytes differs by roughly fivefold"
    )
