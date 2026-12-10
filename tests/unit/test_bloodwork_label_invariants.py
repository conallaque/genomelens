# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Label-reading invariants, aimed at the one boundary that now owns them.

These were `tests/unit/test_bloodwork_from_pdf.py`, and they tested a SECOND
PDF parser's internals -- its alias table, its regexes, its value
attribution. That parser was retired on 2026-09-23 because it disagreed with
`core.bloodwork_ingest` about the same document, so the tests could not be
kept as they were.

They could not simply be deleted either. Most encode a real extraction
invariant ("a reference range is never read as a result"), and the boundary
tests did not cover them: probing showed `test_pdf_lab_extraction_states.py`
and `test_bloodwork_ingestion_boundary.py` between them covered one of the
seven checked. Deleting would have been a silent coverage regression at
exactly the moment the code was consolidated.

So they are re-aimed. Running them against the boundary immediately found
two labels the retired parser recognized and the boundary did not --
`HgbA1c` (the spaced `hgb a1c` alias never matched the unspaced spelling)
and `Vitamin D, 25-Hydroxy`. Both are now in the canonical alias table.
That is the value of porting rather than dropping: the consolidation was
losing capability, quietly.
"""
import pytest

from core.bloodwork_ingest import _markers_from_pages


def _read(page_text: str) -> dict:
    markers, _ = _markers_from_pages([page_text], "synthetic")
    return {cid: m.value for cid, m in markers.items()}


# ── a number in the name is not a result ──────────────────────────────────
@pytest.mark.parametrize("label,cid,value", [
    ("Hemoglobin A1c", "hba1c", 5.4),
    ("HgbA1c", "hba1c", 5.0),
    ("Vitamin B12", "vitamin_b12", 733.0),
    ("Vitamin D, 25-Hydroxy", "vitamin_d", 49.0),
])
def test_a_digit_inside_a_marker_name_is_not_read_as_the_result(label, cid,
                                                                value):
    """`A1c`, `B12`, `25-Hydroxy` all carry digits in the NAME. Reading one
    as the measurement yields a plausible-looking wrong number."""
    got = _read(f"{label}\n{value} units")
    assert got.get(cid) == value, f"{label!r} -> {got.get(cid)}"


def test_a_reference_range_is_never_read_as_the_result():
    """The range sits on the line after the value and looks just like it."""
    assert _read("Sodium\n139 mmol/L\n135 - 145")["sodium"] == 139.0


def test_the_first_measured_reading_wins_over_a_later_one():
    """One marker, two appearances -- a summary table and a detail table.
    Taking the last would silently prefer whichever the layout happened to
    put second."""
    assert _read("Albumin\n5.1 g/dL\nAlbumin\n4.2 g/dL")["albumin"] == 5.1


# ── the layouts the boundary declares it handles ──────────────────────────
@pytest.mark.parametrize("text", [
    "Albumin\n5.1 g/dL",          # label and value on separate lines
    "albumin = 5.1 g/dL",         # label = value unit
])
def test_each_implemented_layout_is_read(text):
    assert _read(text).get("albumin") == 5.1


def test_the_whitespace_layout_is_a_known_gap_not_a_silent_success():
    """The docstring claimed a third layout that has no matcher. Probing it
    is how that was found. Pinned as a GAP so the day someone implements it
    this test fails and gets updated, rather than the claim drifting back.
    """
    assert _read("Albumin   5.1 g/dL").get("albumin") is None, (
        "the whitespace layout now works -- implement it deliberately and "
        "update this test, do not let the docstring claim outrun the code")
    markers, unresolved = _markers_from_pages(["Albumin   5.1 g/dL"], "s")
    # `unresolved >= 0` stood here and is true of every integer the function can
    # return, so it pinned nothing: the row was neither read nor counted, and
    # the register's claim that the gap "is visible" was false.
    assert unresolved == 1, "an unread whitespace row must be counted"


# ── the gap is VISIBLE: an unread whitespace row is counted, never read ────
@pytest.mark.parametrize("text", [
    "Albumin   5.1 g/dL",            # the declared third layout
    "Albumin 5.1 g/dL",              # one space
    "Hemoglobin A1c   5.4 %",        # a digit inside the name is not the result
    "Vitamin B12   733 pg/mL",
])
def test_a_whitespace_row_is_counted_and_never_read(text):
    markers, unresolved = _markers_from_pages([text], "synthetic")
    assert markers == {}, "the matcher does not exist; nothing may be read"
    assert unresolved == 1


def test_several_whitespace_rows_are_each_counted():
    rows = "Albumin   5.1 g/dL\nGlucose   90 mg/dL\nSodium   139 mmol/L"
    markers, unresolved = _markers_from_pages([rows], "synthetic")
    assert markers == {} and unresolved == 3


def test_a_mixed_layout_page_reads_what_it_can_and_counts_what_it_cannot():
    """THE SILENT CASE. Two markers in an implemented layout, two in the
    whitespace layout: the two read, the two counted. Before this the count
    was 0 and the document was indistinguishable from a complete extraction."""
    page = ("Albumin\n5.1 g/dL\n"
            "sodium = 139 mmol/L\n"
            "Glucose   90 mg/dL\n"
            "Creatinine   0.9 mg/dL\n")
    markers, unresolved = _markers_from_pages([page], "synthetic")
    assert {c: m.value for c, m in markers.items()} == {"albumin": 5.1, "sodium": 139.0}
    assert unresolved == 2


@pytest.mark.parametrize("prose", [
    "Patient was seen on 3 occasions",
    "Sodium intake of 2300 mg per day was discussed",
    "Reference interval 3.5 - 5.0",
    "Page 2 of 3",
    "Collected 10/12/2026 at 08:30",
    "Fasting for 12 hours before collection",
    "Albumin is the main protein of plasma",       # a marker word, no number
])
def test_prose_with_a_number_is_not_counted_as_a_missed_marker(prose):
    """THE FALSE-POSITIVE HALF. The counter exists to make a partial extraction
    visible; a clean document must not be demoted to PARTIAL because a
    sentence contains a digit. Only a line whose words before the first number
    RESOLVE to a known marker is counted."""
    markers, unresolved = _markers_from_pages([prose], "synthetic")
    assert markers == {} and unresolved == 0


def test_a_clean_document_in_the_implemented_layouts_is_not_counted():
    page = "Albumin\n5.1 g/dL\nsodium = 139 mmol/L\nPage 1 of 1\n"
    markers, unresolved = _markers_from_pages([page], "synthetic")
    assert set(markers) == {"albumin", "sodium"} and unresolved == 0


def _pdf(tmp_path, lines):
    fitz = pytest.importorskip("fitz", reason="needs PyMuPDF (fitz) to write the synthetic PDF; no requirements file lists it")
    doc = fitz.open()
    page = doc.new_page()
    y = 60
    for line in lines:
        page.insert_text((60, y), line, fontsize=9)
        y += 14
    out = tmp_path / "w.pdf"
    doc.save(str(out))
    doc.close()
    return str(out)


def test_the_ingestion_state_is_partial_when_a_whitespace_row_was_not_read(tmp_path):
    """End to end through `ingest_bloodwork`, which is what the pipeline logs:
    the state and `unresolved_rows` must carry the shortfall."""
    from core.bloodwork_ingest import BloodworkState, ingest_bloodwork
    ing = ingest_bloodwork(_pdf(tmp_path, ["Albumin", "5.1 g/dL", "Glucose   90 mg/dL"]))
    assert "albumin" in ing.markers and "glucose" not in ing.markers
    assert ing.diagnostics["unresolved_rows"] == 1
    assert ing.state is BloodworkState.PARTIAL


def test_the_ingestion_state_stays_ok_for_a_document_with_nothing_unread(tmp_path):
    from core.bloodwork_ingest import BloodworkState, ingest_bloodwork
    ing = ingest_bloodwork(_pdf(tmp_path, ["Albumin", "5.1 g/dL"]))
    assert ing.diagnostics["unresolved_rows"] == 0
    assert ing.state is BloodworkState.PARSE_OK


# ── the defect that retired the second parser ─────────────────────────────
def test_a_lymphocyte_percentage_is_a_percentage():
    """THE ONE THAT MATTERED. The retired parser put `Lymphocytes 32.0 %`
    into the absolute-count field; PhenoAge then derived 100 x 32.0 / 5.3 =
    603.8% and refused with an empty missing-list."""
    got = _read("Lymphocytes\n32.0 %")
    assert got.get("lymphocyte_pct") == 32.0


def test_an_unrecognised_label_is_counted_not_silently_dropped():
    """A partial extraction read as a complete one is the dangerous failure:
    an absent marker presents as 'not measured' rather than 'not read'."""
    markers, unresolved = _markers_from_pages(
        ["Zorkonium Level\n42 mg/dL"], "synthetic")
    assert unresolved >= 1, "an unreadable row must be counted"


# ── permissively licensed PDF backends (D6, 2026-11-23) ───────────────────
#
# PyMuPDF is AGPL-3.0 and optional (decision D-034); without it every lab PDF used to be refused. pypdf (BSD-3-Clause)
# and pdfminer.six (MIT) now stand behind `_pdf_pages`. The fixture is synthetic and built at test time.

_PDF_LINES = (("Comprehensive Metabolic Panel (CMP)", "Test", "Result", "Reference Range", "Flag",
               "Glucose", "88 mg/dL", "74 - 106", "Normal", "Creatinine", "1.0 mg/dL", "0.66 - 1.25", "Normal",
               "Albumin", "4.4 g/dL", "3.5 - 5.0", "Normal", "WBC", "6.1 x103/mcL", "4.4 - 11.0", "Normal"),
              ("Additional Measured Hormone Results", "MEASURED RESULTS - NOT SYNTHETIC", "testosterone = 512 ng/dL"))


@pytest.fixture(scope="module")
def synthetic_pdf(tmp_path_factory):
    fitz = pytest.importorskip("fitz")                  # only to WRITE the fixture
    out = tmp_path_factory.mktemp("pdf") / "synthetic_labs.pdf"
    doc = fitz.open()
    for lines in _PDF_LINES:
        doc.new_page().insert_text((60, 60), "\n".join(lines), fontsize=9)
    doc.save(str(out))
    doc.close()
    return str(out)


def _read_pdf(path):
    from wellness.bloodwork_ingest import _pdf_pages
    markers, unresolved = _markers_from_pages(_pdf_pages(path), "synthetic.pdf")
    return sorted((k, m.value, m.unit) for k, m in markers.items()), unresolved


@pytest.mark.parametrize("backend", ["pypdf", "pdfminer"])
def test_a_permissive_backend_reads_the_pdf_as_pymupdf_does(synthetic_pdf, monkeypatch, backend):
    pytest.importorskip({"pypdf": "pypdf", "pdfminer": "pdfminer"}[backend])
    from wellness import bloodwork_ingest as B
    monkeypatch.setenv("GENOMELENS_PDF_BACKEND", "pymupdf")
    reference = _read_pdf(synthetic_pdf)

    def pymupdf_must_not_run(path):
        raise AssertionError("PyMuPDF read the file, not the backend under test")
    monkeypatch.setitem(B._PDF_READERS, "pymupdf", pymupdf_must_not_run)
    monkeypatch.setenv("GENOMELENS_PDF_BACKEND", backend)
    assert _read_pdf(synthetic_pdf) == reference
    assert len(reference[0]) == 5 and reference[1] == 0


def test_without_pymupdf_a_permissive_backend_takes_over(synthetic_pdf, monkeypatch):
    """A build that leaves PyMuPDF out (D-034) still reads lab PDFs."""
    pytest.importorskip("pypdf")
    from wellness import bloodwork_ingest as B

    def no_pymupdf(path):
        raise ImportError("No module named 'fitz'")
    monkeypatch.delenv("GENOMELENS_PDF_BACKEND", raising=False)
    monkeypatch.setitem(B._PDF_READERS, "pymupdf", no_pymupdf)
    ing = B.ingest_bloodwork(synthetic_pdf)
    assert ing.state.usable and ing.labs()["fasting_glucose"] == 88.0


def test_with_no_backend_the_pdf_fails_and_says_what_to_install(synthetic_pdf, monkeypatch):
    from wellness import bloodwork_ingest as B

    def missing(path):
        raise ImportError("not installed")
    for name in B.PDF_BACKENDS:
        monkeypatch.setitem(B._PDF_READERS, name, missing)
    monkeypatch.delenv("GENOMELENS_PDF_BACKEND", raising=False)
    with pytest.raises(ImportError, match=r"pypdf \(BSD-3-Clause\) or pdfminer.six \(MIT\)"):
        B._pdf_pages(synthetic_pdf)
    ing = B.ingest_bloodwork(synthetic_pdf)
    assert ing.state.value == "BLOODWORK_PARSE_FAILED" and "pypdf" in ing.diagnostics["error"]


def test_a_named_backend_is_used_alone_and_an_unknown_one_is_refused(monkeypatch):
    from wellness import bloodwork_ingest as B
    monkeypatch.setenv("GENOMELENS_PDF_BACKEND", "pypdf")
    assert B.pdf_backend_order() == ("pypdf",)
    monkeypatch.setenv("GENOMELENS_PDF_BACKEND", "acrobat")
    with pytest.raises(ValueError):
        B.pdf_backend_order()
    monkeypatch.delenv("GENOMELENS_PDF_BACKEND")
    assert B.pdf_backend_order() == ("pymupdf", "pypdf", "pdfminer")
    assert B.PDF_BACKENDS["pypdf"] == "BSD-3-Clause" and B.PDF_BACKENDS["pdfminer"] == "MIT"
