# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Four extraction states that must never collapse into one another.

    PARSED                        read it, found results
    NO_LABS_PRESENT               read it, it genuinely has none
    UNSUPPORTED_FORMAT            cannot read this kind of document
    LABS_PRESENT_BUT_UNPARSEABLE  recognisably a lab document, no values out

Only the first two justify acting on an empty list, and they say different
things. Collapsing the last two into "empty" is what let a 50-page record
holding 212 values report as a patient with no laboratory history.

Every fixture is synthetic. The public participant's measurements appear
nowhere in this file.
"""
from __future__ import annotations

import pytest

fitz = pytest.importorskip("fitz")

from core.pdf_lab_tables import (ExtractionMethod, LabExtractionState,
                                 extract_pdf_lab_tables)


def _pdf(tmp_path, lines, name="rec.pdf") -> str:
    """Build a PDF by drawing text at explicit coordinates."""
    doc = fitz.open()
    page = doc.new_page()
    for x, y, text in lines:
        page.insert_text((x, y), text, fontsize=9)
    out = tmp_path / name
    doc.save(str(out))
    doc.close()
    return str(out)


#: A two-analyte table in the common clinical layout: header row, then a
#: value row, then the reference intervals beneath each value.
_TABLE = [
    (100, 100, "CHEMISTRY"),
    (100, 120, "Date/Time"), (180, 120, "GLU"), (260, 120, "ALB"),
    (180, 135, "96"),        (260, 135, "4.1"),
    (100, 145, "01/02/2020"),
    (180, 155, "(70-100)"),  (260, 155, "(3.5-5.2)"),
]


def test_a_real_table_is_parsed(tmp_path) -> None:
    state, vals, diag = extract_pdf_lab_tables(_pdf(tmp_path, _TABLE))
    assert state is LabExtractionState.PARSED
    by = {v.label: v for v in vals}
    assert by["GLU"].value == 96.0
    assert by["ALB"].value == 4.1
    assert diag["method"] == ExtractionMethod.EMBEDDED_TEXT_LAYOUT.value


def test_reference_intervals_and_page_are_preserved(tmp_path) -> None:
    _s, vals, _d = extract_pdf_lab_tables(_pdf(tmp_path, _TABLE))
    glu = {v.label: v for v in vals}["GLU"]
    assert (glu.ref_low, glu.ref_high) == (70.0, 100.0)
    assert glu.source_page == 1
    assert glu.date == "01/02/2020"
    assert glu.parser_confidence > 0


@pytest.mark.parametrize("token,flag", [
    ("131(*)", "*"), ("4.2(#)", "#"), ("161(*#)", "*#"), ("5.0", ""),
])
def test_abnormal_flags_are_captured_and_footnotes_are_not(tmp_path, token,
                                                           flag) -> None:
    """`(*)` is a flag. `(1)` is a footnote reference and is not."""
    rows = [(100, 120, "Date/Time"), (180, 120, "GLU"),
            (180, 135, token), (100, 145, "01/02/2020")]
    _s, vals, _d = extract_pdf_lab_tables(_pdf(tmp_path, rows))
    assert vals and vals[0].abnormal_flag == flag


def test_a_footnote_marker_is_not_an_abnormal_flag(tmp_path) -> None:
    rows = [(100, 120, "Date/Time"), (180, 120, "EGFR"),
            (180, 135, "60(1)"), (100, 145, "01/02/2020")]
    _s, vals, _d = extract_pdf_lab_tables(_pdf(tmp_path, rows))
    assert vals[0].abnormal_flag == ""


def test_a_censored_value_keeps_its_operator(tmp_path) -> None:
    rows = [(100, 120, "Date/Time"), (180, 120, "EGFR"),
            (180, 135, ">=60"), (100, 145, "01/02/2020")]
    _s, vals, _d = extract_pdf_lab_tables(_pdf(tmp_path, rows))
    assert vals[0].value == 60.0 and vals[0].operator == ">="


def test_footnote_prose_inside_a_table_is_not_read_as_a_value(tmp_path) -> None:
    """The defect this prevents: "(Abnormal if <60 mL/min)" sat under the
    first column and was extracted as a value of <60 for that analyte. A
    plausible number attributed to the wrong analyte is the worst failure
    available to this parser."""
    rows = list(_TABLE) + [(180, 170, "(Abnormal if <60 mL/min)")]
    _s, vals, _d = extract_pdf_lab_tables(_pdf(tmp_path, rows))
    assert all(v.raw_value != "<60" for v in vals), \
        [v.raw_value for v in vals]


def test_a_single_analyte_table_is_still_a_table(tmp_path) -> None:
    """Requiring two analyte columns skipped a real "Date/Time | RDW"
    table, which silently decided a PhenoAge input was unavailable."""
    rows = [(100, 120, "Date/Time"), (180, 120, "RDW"),
            (180, 135, "12.9"), (100, 145, "01/02/2020"),
            (180, 155, "(11.5-14.5)")]
    state, vals, _d = extract_pdf_lab_tables(_pdf(tmp_path, rows))
    assert state is LabExtractionState.PARSED
    assert vals[0].label == "RDW" and vals[0].value == 12.9


# ── the four states ─────────────────────────────────────────────────────

def test_state_parsed(tmp_path) -> None:
    state, vals, _d = extract_pdf_lab_tables(_pdf(tmp_path, _TABLE))
    assert state is LabExtractionState.PARSED and vals


def test_state_no_labs_present(tmp_path) -> None:
    """Readable, and genuinely contains no laboratory table."""
    rows = [(100, 100, "Discharge Summary"),
            (100, 120, "The patient was seen in clinic and did well.")]
    state, vals, diag = extract_pdf_lab_tables(_pdf(tmp_path, rows))
    assert state is LabExtractionState.NO_LABS_PRESENT
    assert vals == []
    assert "no laboratory table header" in diag["reason"]


def test_state_unsupported_format(tmp_path) -> None:
    p = tmp_path / "notapdf.pdf"
    p.write_bytes(b"this is not a pdf at all")
    state, vals, diag = extract_pdf_lab_tables(str(p))
    assert state is LabExtractionState.UNSUPPORTED_FORMAT
    assert vals == [] and diag["reason"]


def test_state_labs_present_but_unparseable(tmp_path) -> None:
    """A page with no text layer is the scanned-document case. It must not
    become NO_LABS_PRESENT, because nobody read it."""
    doc = fitz.open()
    doc.new_page()          # blank: no text at all
    p = tmp_path / "scan.pdf"
    doc.save(str(p))
    doc.close()
    state, vals, diag = extract_pdf_lab_tables(str(p))
    assert state is LabExtractionState.LABS_PRESENT_BUT_UNPARSEABLE
    assert vals == []
    assert "OCR is not attempted" in diag["reason"]


def test_a_header_with_no_recoverable_values_is_not_no_labs(tmp_path) -> None:
    rows = [(100, 120, "Date/Time"), (180, 120, "GLU")]
    state, vals, diag = extract_pdf_lab_tables(_pdf(tmp_path, rows))
    assert state is LabExtractionState.LABS_PRESENT_BUT_UNPARSEABLE
    assert vals == []
    assert "no value recovered" in diag["reason"]


def test_the_four_states_are_distinct() -> None:
    assert len({s.value for s in LabExtractionState}) == 4


def test_no_ocr_is_attempted(tmp_path) -> None:
    """OCR is not wired in. Every value reports layout extraction, so a
    future OCR path cannot be confused with a high-confidence parse."""
    _s, vals, diag = extract_pdf_lab_tables(_pdf(tmp_path, _TABLE))
    assert diag["method"] == ExtractionMethod.EMBEDDED_TEXT_LAYOUT.value
    assert all(v.extraction_method
               == ExtractionMethod.EMBEDDED_TEXT_LAYOUT.value for v in vals)
