# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The parity harness must verify production semantics, not recreate them.

`validation/real_data_parity.py::_markers` chose its reader by file
extension, resolved labels itself, and built every `MarkerValue` with
`provenance=Provenance.MEASURED` hardcoded. A harness that overwrites
provenance with a constant before comparing cannot detect a provenance
defect -- it agrees with itself however wrong production becomes.

Fixtures here are invented and built in-process. Nothing personal.
"""
import re
from pathlib import Path

import pytest

from core.bloodwork_ingest import ingest_bloodwork

SRC = Path("validation/real_data_parity.py")


# ── the harness delegates ─────────────────────────────────────────────────
def test_the_harness_imports_the_canonical_boundary():
    s = SRC.read_text()
    assert "from core.bloodwork_ingest import ingest_bloodwork" in s


def test_the_harness_keeps_no_independent_extraction_logic():
    """Each of these was a separate decision the harness used to make for
    itself, and each is a way for it to drift from production."""
    body = "\n".join(l for l in SRC.read_text().splitlines()
                     if not l.strip().startswith("#"))
    # strip docstrings so the explanatory prose does not trip the check
    body = re.sub(r'""".*?"""', "", body, flags=re.S)
    for gone in ("Provenance.MEASURED", "resolve_marker(",
                 "extract_pdf_lab_tables(", "discover_labs_with_state(",
                 "MarkerValue("):
        assert gone not in body, f"{gone!r} is still decided in the harness"


def test_no_hardcoded_provenance_anywhere_in_the_harness():
    body = re.sub(r'""".*?"""', "", SRC.read_text(), flags=re.S)
    assert "Provenance." not in body


# ── provenance survives into the harness's view ───────────────────────────
def _pdf(tmp_path, measured_lines, placeholder_lines=None):
    fitz = pytest.importorskip("fitz", reason="needs PyMuPDF (fitz) to write the synthetic PDF; no requirements file lists it")
    doc = fitz.open()
    for lines in ([measured_lines] + ([placeholder_lines]
                                      if placeholder_lines else [])):
        page = doc.new_page()
        y = 60
        for line in lines:
            page.insert_text((60, y), line, fontsize=9)
            y += 14
    out = tmp_path / "s.pdf"
    doc.save(str(out))
    doc.close()
    return str(out)


_MEASURED = ["COMPREHENSIVE METABOLIC PANEL",
             "Albumin", "4.0 g/dL", "WBC", "6.0 x10^3/mcL",
             "Testosterone", "500 ng/dL", "Free Testosterone", "10.0 pg/mL"]
_PLACEHOLDER = ["SYNTHETIC TEST PAGE - NOT PART OF ANY MEDICAL RECORD",
                "The two values below are SYNTHETIC_TEST_INPUT placeholders",
                "supplied for software testing, not measured.",
                "CRP", "2.0 mg/L", "Lymphocytes", "30.0 %"]


@pytest.fixture(scope="module")
def observed(tmp_path_factory):
    import sys
    sys.path.insert(0, str(Path("validation").resolve()))
    from real_data_parity import _markers
    p = _pdf(tmp_path_factory.mktemp("p"), _MEASURED, _PLACEHOLDER)
    return _markers(Path(p))


@pytest.mark.parametrize("cid,expected", [
    ("crp", "synthetic_test_input"),
    ("lymphocyte_pct", "synthetic_test_input"),
    ("testosterone", "measured"),
    ("free_testosterone", "measured"),
])
def test_the_harness_observes_the_real_provenance(observed, cid, expected):
    """THE POINT. Before the refactor every one of these read 'measured'."""
    assert cid in observed, f"{cid} missing from the harness's view"
    assert observed[cid].provenance.value == expected


# ── adversarial: a provenance flip must be detectable ─────────────────────
def test_flipping_synthetic_to_measured_is_detectable(observed):
    """If altering provenance does not change what the harness sees, the
    harness is not testing the production contract."""
    import copy
    from core.marker_provenance import Provenance
    tampered = copy.deepcopy(observed)
    object.__setattr__(tampered["crp"], "provenance", Provenance.MEASURED)
    assert tampered["crp"].provenance != observed["crp"].provenance, (
        "the harness's view is insensitive to provenance")


def test_flipping_measured_to_synthetic_is_detectable(observed):
    import copy
    from core.marker_provenance import Provenance
    tampered = copy.deepcopy(observed)
    object.__setattr__(tampered["testosterone"], "provenance",
                       Provenance.SYNTHETIC_TEST_INPUT)
    assert tampered["testosterone"].provenance != \
        observed["testosterone"].provenance


# ── the boundary gained health-record support, not a new parser ───────────
def test_health_records_now_reach_the_boundary():
    """Two parity samples are XML health records. The boundary handled only
    PDF and JSON, which is why the harness had its own dispatch at all. It
    now routes them to `core.health_record_labs`, the reader this module's
    own docstring already named."""
    s = Path("wellness/bloodwork_ingest.py").read_text()
    assert "discover_labs_with_state" in s
    assert "_markers_from_lab_values" in s


def test_the_shared_builder_is_used_by_the_health_record_path():
    """One label-resolution and provenance path, or the split returns."""
    s = Path("wellness/bloodwork_ingest.py").read_text()
    i = s.index("def _markers_from_lab_values")
    assert "_resolve(" in s[i:i + 2000]      # 1600 until D14 (2026-11-23) added the LOINC line above the call: it is 1,683 characters in
    assert s.count("_markers_from_lab_values(") >= 2, (
        "the helper must be defined and actually called")


# ── behavioral, not source-text: the two source checks above survived
#    mutants that disabled the health-record path entirely ─────────────────
_CCR = """<?xml version="1.0"?>
<ContinuityOfCareRecord xmlns="urn:astm-org:CCR">
 <Body><Results>
  <Result><Test>
   <Description><Text>Albumin</Text></Description>
   <TestResult><Value>4.0</Value><Units><Unit>g/dL</Unit></Units></TestResult>
  </Test></Result>
  <Result><Test>
   <Description><Text>Testosterone</Text></Description>
   <TestResult><Value>500</Value><Units><Unit>ng/dL</Unit></Units></TestResult>
  </Test></Result>
 </Results></Body>
</ContinuityOfCareRecord>"""


@pytest.fixture(scope="module")
def health_record(tmp_path_factory):
    p = tmp_path_factory.mktemp("hr") / "rec.xml"
    p.write_text(_CCR)
    return ingest_bloodwork(str(p))


def test_an_xml_health_record_is_read_by_the_boundary(health_record):
    """Two parity samples are health records. If the boundary cannot read
    them the harness needs its own dispatch again, which is the whole
    defect."""
    assert health_record.state.value == "BLOODWORK_PARSE_OK"
    assert health_record.source_format == "health record"
    assert health_record.markers.get("albumin") is not None


def test_health_record_values_are_measured_not_defaulted(health_record):
    """Kills the mutant that marks every shared-builder value synthetic: a
    structured record states observed results."""
    for cid in ("albumin", "testosterone"):
        m = health_record.markers[cid]
        assert m.provenance.value == "measured", f"{cid} -> {m.provenance}"
        assert "health record" in (m.provenance_evidence or "")


def test_the_harness_reads_a_health_record_through_the_boundary(tmp_path):
    """End to end: the harness's own view of an XML record."""
    import sys
    sys.path.insert(0, str(Path("validation").resolve()))
    from real_data_parity import _markers
    p = tmp_path / "rec.xml"
    p.write_text(_CCR)
    got = _markers(p)
    assert got.get("albumin") is not None
    assert got["albumin"].provenance.value == "measured"
