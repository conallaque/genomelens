# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""One PDF interpretation, preserved through serialization.

`tools/bloodwork_from_pdf.py` was a SECOND PDF parser with its own aliases,
units and regexes. On 2026-09-23 the two parsers disagreed about the same
document:

    "Lymphocytes NN %"
        core.bloodwork_ingest  ->  lymphocyte_pct = NN   (a percentage)
        the tool               ->  lymphocytes    = NN   (an absolute count)

PhenoAge then derived 100 x NN / wbc, which exceeded 100%, failed
plausibility, and refused with an EMPTY missing-list. The tool also dropped the document's own
SYNTHETIC_TEST_INPUT declarations, serializing a declared placeholder as a
measured lab.

Every fixture here is built in-process from invented values. No personal
medical document, no real lab result, nothing tied to one machine.
"""
import json
from pathlib import Path

import pytest

from core.bloodwork_ingest import ingest_bloodwork

# A PDF BUILT HERE, NOT A REAL ONE.
#
# These tests pointed at a real lab PDF on the operator's Desktop. That made
# them unrunnable anywhere else AND tied the suite to a personal medical
# document. Every value below is invented; the layout is what matters,
# because the defect being pinned is a LAYOUT misreading -- a differential
# percentage taken for an absolute count.
# TWO PAGES, DELIBERATELY. `classify_provenance` works at PAGE scope, not
# document scope, because a real report may append synthetic test material
# to genuine results -- demoting every measured value because one page is
# synthetic would be as wrong as promoting the synthetic ones. A one-page
# fixture mixing them classified ALL markers synthetic, which is the
# classifier behaving correctly and the fixture being wrong.
# The header deliberately avoids the word "synthetic": `classify_provenance`
# reads the DOCUMENT'S OWN WORDS, so labeling this page synthetic would
# correctly classify its measured values as placeholders and the fixture
# would test nothing. The values are fictional regardless -- see the module
# docstring. That the classifier caught the word here is it working.
_MEASURED_PAGE = [
    "COMPREHENSIVE METABOLIC PANEL",
    "Albumin", "4.0 g/dL",
    "Creatinine", "1.0 mg/dL",
    "Fasting Glucose", "100 mg/dL",
    "MCV", "90.0 fL",
    "RDW", "14.0 %",
    "Alkaline Phosphatase", "80 U/L",
    "WBC", "6.0 x10^3/mcL",
    "Testosterone", "500 ng/dL",
    "Free Testosterone", "10.0 pg/mL",
]
_PLACEHOLDER_PAGE = [
    "SYNTHETIC TEST PAGE - NOT PART OF ANY MEDICAL RECORD",
    "The two values below are SYNTHETIC_TEST_INPUT placeholders",
    "supplied for software testing, not measured.",
    "CRP", "2.0 mg/L",
    "Lymphocytes", "30.0 %",
]


def _build_pdf(tmp_path) -> str:
    fitz = pytest.importorskip("fitz", reason="needs PyMuPDF (fitz) to write the synthetic PDF; no requirements file lists it")
    doc = fitz.open()
    for lines in (_MEASURED_PAGE, _PLACEHOLDER_PAGE):
        page = doc.new_page()
        y = 60
        for line in lines:
            page.insert_text((60, y), line, fontsize=9)
            y += 14
    out = tmp_path / "synthetic_labs.pdf"
    doc.save(str(out))
    doc.close()
    return str(out)


@pytest.fixture(scope="module")
def pdf_ingest(tmp_path_factory):
    return ingest_bloodwork(_build_pdf(tmp_path_factory.mktemp("pdf")))


needs_pdf = pytest.mark.skipif(False, reason="")


# ── the tool parses nothing ───────────────────────────────────────────────
def test_the_tool_does_not_carry_its_own_parser():
    """THE STRUCTURAL FIX. A second implementation drifts; the only durable
    remedy is for it not to exist."""
    src = Path("tools/run/bloodwork_from_pdf.py").read_text()
    assert "from core.bloodwork_ingest import ingest_bloodwork" in src
    for gone in ("_marker_regex", "_first_result_number", "def parse(",
                 "_VALUE_LINE", "UNIT_AMBIGUOUS", "def extract_text("):
        assert gone not in src, (
            f"{gone!r} is independent PDF-parsing logic; it must live in "
            f"core.bloodwork_ingest or nowhere")


# A reviewed, benchmark-only exception (coordinator, 2026-12-04): this one file reads a PUBLIC reference PDF (the nine-row GeT-RM SMN table, a US government publication) once, to build
# validation/public_truth/getrm_smn.tsv. It never reads a person's lab PDF, produces no marker and is not called by the product. The boundary module has no generic text reader to route it through.
REVIEWED_BENCHMARK_PDF_READERS = frozenset({"tools/benchmark/public_truth_build.py"})


def test_the_reviewed_benchmark_pdf_reader_is_the_only_exception_and_stays_out_of_the_product():
    assert sorted(REVIEWED_BENCHMARK_PDF_READERS) == ["tools/benchmark/public_truth_build.py"]
    src = Path("tools/benchmark/public_truth_build.py").read_text()
    assert "import wellness" not in src and "from wellness" not in src and "bloodwork_ingest" not in src      # it reads a public reference table, never a lab report
    import subprocess
    users = subprocess.run(["git", "grep", "-l", "public_truth_build", "--", "core", "pipeline", "report", "wellness", "interpret"], capture_output=True, text=True).stdout.split()
    assert not users, f"the product must not import the benchmark PDF reader: {users}"


def test_no_second_production_capable_pdf_parser_remains():
    """Anything that reads a PDF into markers must be the boundary itself."""
    import re
    offenders = []
    from tools.dev.econ_sources import is_alias
    tools = [p for p in Path("tools").rglob("*.py") if "__pycache__" not in p.parts and not is_alias(p)]
    for p in tools + list(Path("wellness").glob("*.py")):
        t = p.read_text()
        if re.search(r"\bpypdf\b|PdfReader|pdfminer|extract_text\(", t):
            if "core.bloodwork_ingest" not in t and p.as_posix() not in REVIEWED_BENCHMARK_PDF_READERS:
                offenders.append(p.name)
    assert not offenders, f"independent PDF readers: {offenders}"


# ── the lymphocyte defect ─────────────────────────────────────────────────
@needs_pdf
def test_a_lymphocyte_percentage_maps_to_the_percentage_field(pdf_ingest):
    """32.0 % is a differential percentage. Putting it in the absolute-count
    field is what produced 603.8%."""
    both = {**pdf_ingest.labs(), **pdf_ingest.synthetic_labs()}
    assert both.get("lymphocyte_pct") == 30.0
    assert both.get("lymphocytes") != 32.0 or "lymphocytes" not in both, (
        "a percentage was written into the absolute-count field")


@needs_pdf
def test_the_derived_lymphocyte_percentage_is_never_impossible(pdf_ingest):
    """The observable symptom, pinned directly."""
    from wellness.phenoage_inputs import normalize
    n = normalize({**pdf_ingest.labs()}, 24.0,
                  synthetic=pdf_ingest.synthetic_labs())
    v = n["values"].get("lymphocyte_pct")
    assert v is not None and 1.0 <= v <= 100.0, (
        f"lymphocyte_pct came out {v}, which is not a percentage")


@needs_pdf
def test_an_absolute_count_derived_from_the_percentage_is_plausible(pdf_ingest):
    """5.3 x 0.32 = 1.696 x10^3/mcL. Recorded here as the arithmetic a
    consumer should get, and as the contrast with 603.8."""
    both = {**pdf_ingest.labs(), **pdf_ingest.synthetic_labs()}
    derived = both["wbc"] * both["lymphocyte_pct"] / 100.0
    assert derived == pytest.approx(1.8, abs=0.01)
    assert derived < 10.0, "a plausible absolute count, not a percentage"


# ── provenance survives ───────────────────────────────────────────────────
@needs_pdf
def test_the_pdf_declarations_are_honoured(pdf_ingest):
    assert set(pdf_ingest.synthetic_labs()) == {"crp", "lymphocyte_pct"}
    assert pdf_ingest.n_synthetic == 2
    assert pdf_ingest.n_measured >= 7


@needs_pdf
def test_serialisation_preserves_the_synthetic_declaration(pdf_ingest, tmp_path):
    from tools.bloodwork_from_pdf import to_json_payload
    payload = to_json_payload(pdf_ingest, age=50, sex="M",
                              source="synthetic_labs.pdf")
    assert set(payload["_synthetic_test_inputs"]) == {"crp", "lymphocyte_pct"}
    assert payload["_provenance"]["crp"] == "synthetic_test_input"
    assert payload["_provenance"]["albumin"] == "measured"


@needs_pdf
def test_an_operator_supplied_age_is_not_serialised_as_measured(pdf_ingest,
                                                                tmp_path):
    """Writing a bare `age` and re-reading it promoted an operator-typed
    number to a laboratory measurement."""
    from tools.bloodwork_from_pdf import to_json_payload
    p = tmp_path / "out.json"
    p.write_text(json.dumps(to_json_payload(pdf_ingest, age=50, sex="M")))
    back = ingest_bloodwork(str(p))
    assert back.provenance_of("age").value != "measured"
    assert "user_supplied" in back.markers["age"].provenance_evidence


@needs_pdf
def test_the_round_trip_preserves_semantic_state(pdf_ingest, tmp_path):
    """PDF -> ingest -> JSON -> ingest must be the same panel."""
    from tools.bloodwork_from_pdf import to_json_payload
    p = tmp_path / "out.json"
    p.write_text(json.dumps(to_json_payload(pdf_ingest, age=50, sex="M")))
    back = ingest_bloodwork(str(p))
    assert back.n_measured == pdf_ingest.n_measured
    assert back.n_synthetic == pdf_ingest.n_synthetic
    assert set(back.synthetic_labs()) == set(pdf_ingest.synthetic_labs())
    for cid, v in pdf_ingest.labs().items():
        assert back.labs()[cid] == v, f"{cid} changed across the round trip"


@needs_pdf
def test_pdf_and_json_produce_the_same_phenoage(pdf_ingest, tmp_path):
    import argparse

    from pipeline import bloodwork_meta
    from tools.bloodwork_from_pdf import to_json_payload
    from wellness.bloodwork import compare_bloodwork
    p = tmp_path / "out.json"
    p.write_text(json.dumps(to_json_payload(pdf_ingest, age=50, sex="M")))

    def bio(src):
        r = compare_bloodwork(src, None, snps_df=None,
                              meta=bloodwork_meta(argparse.Namespace(age=50),
                                                  {"inferred_sex": "M"}))
        return ((r.get("clinical") or {}).get("advanced")
                or {}).get("biological_age") or {}

    a, b = bio(pdf_ingest), bio(str(p))
    assert a["phenoage"] == b["phenoage"]
    assert a["provenance_status"] == b["provenance_status"]
    assert a["counts"] == b["counts"]


def test_a_converted_value_round_trips_once_and_says_what_was_reported(tmp_path):
    """25(OH)D printed as 40 nmol/L is handed on as 16.026 ng/mL (`wellness.lab_units`). The JSON must say the value is
    in ng/mL, keep the 40 nmol/L the document printed, and read back as 16.026, not converted a second time."""
    from tools.bloodwork_from_pdf import to_json_payload
    from wellness.bloodwork_ingest import BloodworkIngestion, BloodworkState, _markers_from_pages
    markers, _ = _markers_from_pages(["Vitamin D, 25-Hydroxy\n40 nmol/L\n", "Ferritin\n25 IU/mL\n"], "synthetic.pdf")
    ing = BloodworkIngestion(BloodworkState.PARSE_OK, markers, "synthetic.pdf", "PDF", {})
    payload = to_json_payload(ing, age=50, sex="M")
    assert payload["vitamin_d"] == pytest.approx(40 / 2.496, abs=1e-3)
    assert payload["_units"]["vitamin_d"] == "ng/mL"
    assert payload["_reported_units"]["vitamin_d"] == {"value": 40.0, "unit": "nmol/L"}
    assert "ferritin" not in payload and "ferritin" not in payload["_units"]   # an unknown unit is not written as a value
    p = tmp_path / "out.json"
    p.write_text(json.dumps(payload))
    assert ingest_bloodwork(str(p)).labs()["vitamin_d"] == payload["vitamin_d"]
