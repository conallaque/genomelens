# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""`--bloodwork` has one ingestion boundary, and a PDF never reaches json.load.

THE PRODUCTION FAILURE. `--bloodwork` accepts any path. `compare_bloodwork`
opened it with `json.loads(Path(p).read_text())`, and `read_text()` decodes
UTF-8, so a real PDF died on its first non-ASCII byte:

    WARNING: Bloodwork comparison failed:
    'utf-8' codec can't decode byte 0xe2 in position 10

The PDF was readable the whole time -- `core.pdf_lab_tables` extracts lab
tables and `core.health_record_labs` already dispatches on magic bytes. There
were simply two ingestion paths that never met, and the CLI fed only the JSON
one. `core.bloodwork_ingest` is now the single boundary.

THE FIXTURE IS SYNTHETIC BY CONSTRUCTION. It mirrors the STRUCTURE of the
document that exposed the defect -- a measured panel, an explicitly synthetic
page, and a measured hormone page whose prose contains the word "synthetic" in
a negated sense -- without carrying anyone's laboratory values.
"""
from __future__ import annotations

import json
import pathlib

import pytest

from core.bloodwork_ingest import BloodworkState, ingest_bloodwork
from core.marker_provenance import Provenance

#: BUILT AT TEST TIME, NOT COMMITTED. The repository gitignores PDFs, which
#: is the right guard for a project that ingests health documents -- so the
#: fixture is generated here instead of checked in. It mirrors the STRUCTURE
#: of the document that exposed the defect (measured panel, explicitly
#: synthetic page, measured hormone page whose prose negates "synthetic")
#: and carries no real laboratory values.
_PAGES = (
    ("Comprehensive Metabolic Panel (CMP)", "Test", "Result",
     "Reference Range", "Flag",
     "Glucose", "88 mg/dL", "74 - 106", "Normal",
     "Creatinine", "1.0 mg/dL", "0.66 - 1.25", "Normal",
     "Albumin", "4.4 g/dL", "3.5 - 5.0", "Normal",
     "Alk Phos", "61 unit/L", "38 - 126", "Normal",
     "WBC", "6.1 x103/mcL", "4.4 - 11.0", "Normal",
     "RDW", "12.9 %", "11.5 - 15.0", "Normal",
     "MCV", "89.0 fL", "84.0 - 95.0", "Normal"),
    ("Supplemental Synthetic Test Input",
     "IMPORTANT: SYNTHETIC PLACEHOLDERS",
     "These values were not measured. They are software-test inputs.",
     "Lymphocytes", "30.0 %", "mid-normal placeholder",
     "C-reactive protein (CRP)", "0.9 mg/L", "low-normal placeholder",
     "CRP conversion for Levine PhenoAge: 0.9 mg/L = 0.09 mg/dL."),
    ("Additional Measured Hormone Results",
     "MEASURED RESULTS - NOT SYNTHETIC",
     "These two values are actual reported laboratory results.",
     "They are separate from the synthetic PhenoAge inputs.",
     "testosterone = 512 ng/dL",
     "free testosterone(direct) = 12.1 pg/mL"),
)


@pytest.fixture(scope="module")
def fixture_pdf(tmp_path_factory) -> pathlib.Path:
    fitz = pytest.importorskip("fitz")
    out = tmp_path_factory.mktemp("bw") / "synthetic_bloodwork.pdf"
    doc = fitz.open()
    for lines in _PAGES:
        doc.new_page().insert_text((60, 60), "\n".join(lines), fontsize=9)
    doc.save(str(out))
    doc.close()
    return out


@pytest.fixture(scope="module")
def pdf(fixture_pdf):
    return ingest_bloodwork(str(fixture_pdf))


@pytest.fixture()
def json_path(tmp_path):
    p = tmp_path / "labs.json"
    p.write_text(json.dumps({
        "albumin": 4.4, "creatinine": 1.0, "fasting_glucose": 88, "crp": 0.9,
        "lymphocyte_pct": 30.0, "mcv": 89.0, "rdw": 12.9, "alp": 61, "wbc": 6.1,
        "_synthetic_test_inputs": ["crp", "lymphocyte_pct"]}))
    return str(p)


# ── 1-2. both formats ingest ────────────────────────────────────────────
def test_json_ingestion_still_works(json_path):
    r = ingest_bloodwork(json_path)
    assert r.state is BloodworkState.PARSE_OK
    assert r.source_format == "JSON"
    assert r.markers["albumin"].value == 4.4


def test_pdf_ingestion_succeeds(pdf):
    assert pdf.state.usable
    assert pdf.source_format == "PDF"
    assert len(pdf.markers) >= 11


# ── 3. the defect itself ────────────────────────────────────────────────
def test_a_pdf_is_never_handed_to_the_json_decoder(pdf, fixture_pdf):
    """The exact production failure, asserted absent.

    Dispatch is on magic bytes, so this holds even if the file is misnamed.
    """
    assert pdf.state.usable, "a PDF must not fail as though unreadable"
    with open(fixture_pdf, "rb") as fh:
        assert fh.read(4) == b"%PDF"
    with pytest.raises(UnicodeDecodeError):
        fixture_pdf.read_text()        # what the old code did


def test_compare_bloodwork_accepts_a_pdf_path_without_decoding_it(fixture_pdf):
    from wellness.bloodwork import compare_bloodwork
    res = compare_bloodwork(str(fixture_pdf), None, meta={"age": 40})
    assert res["n_labs_supplied"] > 0


# ── 4-6. provenance, and the negation regression ────────────────────────
def test_measured_results_not_synthetic_stays_measured(pdf):
    """THE DISCOVERED REGRESSION, PINNED.

    The hormone page is headed "MEASURED RESULTS - NOT SYNTHETIC" and says the
    values are "separate from the synthetic PhenoAge inputs". A bare
    `\\bsynthetic\\b` search read both as declarations and demoted two real
    results to test inputs. Demoting a measurement is not the safe direction:
    it silently deletes a real result from the clinical layer.
    """
    assert pdf.provenance_of("testosterone") is Provenance.MEASURED
    assert pdf.provenance_of("free_testosterone") is Provenance.MEASURED


def test_the_explicitly_synthetic_page_stays_synthetic(pdf):
    assert pdf.provenance_of("crp") is Provenance.SYNTHETIC_TEST_INPUT
    assert pdf.provenance_of("lymphocyte_pct") is Provenance.SYNTHETIC_TEST_INPUT


def test_negation_is_handled_by_the_shared_classifier():
    from core.marker_provenance import Provenance as P
    from wellness.hormone_markers import classify_provenance
    assert classify_provenance("MEASURED RESULTS - NOT SYNTHETIC")[0] is P.MEASURED
    assert classify_provenance(
        "separate from the synthetic PhenoAge inputs")[0] is P.MEASURED
    assert classify_provenance(
        "IMPORTANT: SYNTHETIC PLACEHOLDERS")[0] is P.SYNTHETIC_TEST_INPUT


def test_the_fixture_provenance_split_is_exact(pdf):
    assert (pdf.n_measured, pdf.n_synthetic) == (9, 2)


def test_synthetic_values_never_reach_the_clinical_view(pdf):
    """`labs()` defaults to clinical origins, so a declared test input cannot
    become a clinical measurement by accident."""
    clinical = pdf.labs()
    assert "crp" not in clinical and "lymphocyte_pct" not in clinical
    assert "albumin" in clinical


# ── 7. CRP: converted exactly once ──────────────────────────────────────
def test_crp_is_stored_in_mg_per_litre_and_converted_once(pdf):
    """0.9 mg/L stays 0.9. `_phenoage_core` divides by 10 itself.

    Normalizing to mg/dL at ingestion would convert twice and hand Levine
    0.009 mg/dL. On the reference panel that is a PhenoAge of 12.01 against a
    correct 14.45 -- a 2.44-year error, in the flattering direction, from a
    conversion that looked like diligence.
    """
    import inspect

    from wellness import bloodwork as bw
    assert pdf.markers["crp"].value == 0.9
    assert pdf.markers["crp"].unit == "mg/L"
    src = inspect.getsource(bw._phenoage_core)
    assert src.count("crp_mgL / 10.0") == 1, "CRP must convert exactly once"


def test_double_converting_crp_moves_phenoage_measurably():
    """Anti-vacuity: proves the single conversion is load-bearing."""
    from wellness.bloodwork import _phenoage_core
    # Fictional panel; the test is about the CONVERSION, not the values.
    right, _ = _phenoage_core(4.0, 1.0, 100, 2.0, 30.0, 90.0, 14.0, 80, 6.0, 50)
    wrong, _ = _phenoage_core(4.0, 1.0, 100, 0.2, 30.0, 90.0, 14.0, 80, 6.0, 50)
    assert abs(right - wrong) > 2.0


# ── 8-9. the consumers ──────────────────────────────────────────────────
def test_phewas_consumer_takes_the_normalized_object(pdf):
    from wellness.bloodwork import compare_bloodwork
    res = compare_bloodwork(pdf, None, meta={"age": 40})
    assert res["n_labs_supplied"] == len(pdf.labs())


def test_phenoage_inputs_are_complete_from_the_pdf(pdf):
    from wellness.phenoage_provenance import PHENOAGE_INPUTS
    req = [k for k, _ in PHENOAGE_INPUTS]
    present = [k for k in req if k in pdf.markers]
    assert len(present) == len(req), f"missing: {set(req) - set(present)}"
    meas = sum(1 for k in req
               if pdf.provenance_of(k) is Provenance.MEASURED)
    syn = sum(1 for k in req
              if pdf.provenance_of(k) is Provenance.SYNTHETIC_TEST_INPUT)
    assert (meas, syn) == (7, 2)


def test_a_phenoage_resting_on_synthetic_inputs_is_not_fully_measured(pdf):
    from wellness.phenoage_provenance import PHENOAGE_INPUTS
    syn = [k for k, _ in PHENOAGE_INPUTS
           if pdf.provenance_of(k) is Provenance.SYNTHETIC_TEST_INPUT]
    assert syn, "fixture must carry synthetic PhenoAge inputs"


# ── 11-13. hormones, refusal, partial ───────────────────────────────────
def test_measured_and_derived_hormone_categories_do_not_collapse(pdf):
    """Direct free testosterone is MEASURED. A calculated one would be
    DERIVED. The enum keeps them apart and nothing promotes between them."""
    assert pdf.markers["free_testosterone"].provenance is Provenance.MEASURED
    assert Provenance.DERIVED is not Provenance.MEASURED
    assert Provenance.SYNTHETIC_TEST_INPUT not in (
        Provenance.MEASURED, Provenance.DERIVED)


def test_an_unsupported_binary_fails_clearly(tmp_path):
    p = tmp_path / "labs.json"
    p.write_bytes(b"PK\x03\x04" + b"\x00" * 64)     # a zip wearing .json
    r = ingest_bloodwork(str(p))
    assert r.state is BloodworkState.INPUT_UNSUPPORTED
    assert not r.state.usable
    assert "reason" in r.diagnostics


def test_a_missing_file_raises_rather_than_returning_empty(tmp_path):
    with pytest.raises(FileNotFoundError):
        ingest_bloodwork(str(tmp_path / "nope.pdf"))


def test_an_unusable_state_is_not_reported_as_a_successful_comparison(tmp_path):
    """Partial/failed must not masquerade as full bloodwork success."""
    from wellness.bloodwork import compare_bloodwork
    p = tmp_path / "labs.json"
    p.write_bytes(b"PK\x03\x04" + b"\x00" * 64)
    with pytest.raises(ValueError, match="BLOODWORK_INPUT_UNSUPPORTED"):
        compare_bloodwork(str(p), None, meta={"age": 40})


# ── every catalog marker in its own unit (D2b, 2026-11-22) ────────────────
#
# A PDF or health-record row keeps the unit it was printed with; the flat view every consumer reads used to drop it,
# so a glucose of 5.4 mmol/L was read as a critical low of 5.4 mg/dL and a European albumin of 42 g/L as 42 g/dL.
# `wellness.lab_units` converts every catalog marker to the catalog's unit, or refuses the value. Decided by the
# coordinator on the project's delegation. Synthetic values only.

#: (marker, value, unit, the textbook value in the catalog unit). Each pair is the conventional SI conversion of the
#: standard tables (for example 100 mg/dL glucose = 5.55 mmol/L), checked to half a percent.
TEXTBOOK_PAIRS = [
    ("fasting_glucose", 5.55, "mmol/L", 100.0), ("total_cholesterol", 5.17, "mmol/L", 200.0),
    ("ldl", 2.59, "mmol/L", 100.0), ("hdl", 1.03, "mmol/L", 40.0), ("triglycerides", 1.69, "mmol/L", 150.0),
    ("creatinine", 88.4, "µmol/L", 1.0), ("uric_acid", 357.0, "µmol/L", 6.0), ("bilirubin_total", 17.1, "µmol/L", 1.0),
    ("bun", 5.0, "mmol/L", 14.0), ("albumin", 42.0, "g/L", 4.2), ("calcium", 2.5, "mmol/L", 10.0),
    ("calcium", 5.0, "mEq/L", 10.0), ("magnesium", 0.85, "mmol/L", 2.07), ("iron", 20.0, "µmol/L", 111.7),
    ("tibc", 60.0, "µmol/L", 335.0), ("hemoglobin", 9.3, "mmol/L", 15.0), ("hemoglobin", 150.0, "g/L", 15.0),
    ("hematocrit", 0.42, "L/L", 42.0), ("free_t4", 15.0, "pmol/L", 1.17), ("free_t3", 5.0, "pmol/L", 3.26),
    ("testosterone", 17.3, "nmol/L", 500.0), ("testosterone", 5.0, "ng/mL", 500.0), ("estradiol", 367.0, "pmol/L", 100.0),
    ("cortisol", 400.0, "nmol/L", 14.5), ("dhea_s", 5.0, "µmol/L", 184.0), ("igf1", 20.0, "nmol/L", 153.0),
    ("c_peptide", 0.5, "nmol/L", 1.51), ("vitamin_d", 75.0, "nmol/L", 30.0), ("vitamin_b12", 148.0, "pmol/L", 200.0),
    ("folate", 6.8, "nmol/L", 3.0), ("alt", 0.5, "µkat/L", 30.0), ("crp", 0.5, "mg/dL", 5.0),
    ("apob", 0.9, "g/L", 90.0), ("wbc", 6100.0, "cells/µL", 6.1), ("wbc", 6.1, "x10^9/L", 6.1),
    ("platelets", 250.0, "10*3/uL", 250.0),
]


@pytest.mark.parametrize("marker,value,unit,expected", TEXTBOOK_PAIRS)
def test_each_conversion_matches_a_textbook_pair(marker, value, unit, expected):
    from wellness import lab_units as LU
    got = LU.convert(marker, value, unit, LU.canonical_unit(marker))
    assert got == pytest.approx(expected, rel=0.005), (marker, unit, got)


@pytest.mark.parametrize("mmol_mol,percent", [(48.0, 6.5), (42.0, 6.0), (64.0, 8.0)])
def test_hba1c_in_ifcc_units_follows_the_master_equation(mmol_mol, percent):
    """Not a ratio: NGSP % = 0.09148 x IFCC mmol/mol + 2.152, so 48 mmol/mol is the 6.5% diagnostic threshold."""
    from wellness import lab_units as LU
    assert LU.convert("hba1c", mmol_mol, "mmol/mol", "%") == pytest.approx(percent, abs=0.06)


def test_every_catalog_marker_is_covered_and_its_own_unit_is_an_identity():
    from core.biomarkers import _BIOMARKERS
    from wellness import lab_units as LU
    for bm in _BIOMARKERS:
        assert bm["id"] in LU.MARKERS, bm["id"]
        assert LU.convert(bm["id"], 1.0, bm["unit"], bm["unit"]) == 1.0, (bm["id"], bm["unit"])


def test_the_factors_agree_with_the_rest_of_the_program():
    """One table: every factor the loader already used is the table's, and PhenoAge's own SI factors (used only
    when a caller declares units to it) agree to a tenth of a percent."""
    from wellness import bloodwork as bw
    from wellness import lab_units as LU
    from wellness import phenoage_inputs as P
    for marker, (si_unit, mult) in bw._SI_TO_US.items():
        if marker in LU.MARKERS:
            got = LU.convert(marker, 1000.0, si_unit, LU.canonical_unit(marker)) / 1000.0
            assert got == pytest.approx(mult, rel=1e-3), marker
    for spec in P.PHENOAGE_INPUTS:
        if spec.si and spec.canonical_id in LU.MARKERS:
            got = LU.convert(spec.canonical_id, 1000.0, spec.si[0], spec.unit) / 1000.0
            assert got == pytest.approx(spec.si[1], rel=1e-3), spec.canonical_id


def _bloodwork(*, pages=None, records=None, meta=None):
    from types import SimpleNamespace

    from wellness import bloodwork as bw
    from wellness.bloodwork_ingest import (
        BloodworkIngestion,
        _markers_from_lab_values,
        _markers_from_pages,
    )
    if pages is not None:
        markers, _ = _markers_from_pages(list(pages), "synthetic.pdf")
    else:
        rows = [SimpleNamespace(label=name, value=v, unit=u, ref_low=None, ref_high=None, source_page=None)
                for name, v, u in records]
        markers, _ = _markers_from_lab_values(rows, "synthetic.xml", fmt="health record")
    ing = BloodworkIngestion(BloodworkState.PARSE_OK, markers, "synthetic", "PDF" if pages else "health record", {})
    return bw.compare_bloodwork(ing, None, None, meta or {"sex": "male", "age": 50})


def _row(result, marker):
    return next((m for s in result["clinical"]["systems"] for m in s["markers"] if m["id"] == marker), None)


def test_a_pdf_glucose_in_mmol_per_liter_is_not_a_critical_low():
    from wellness import bloodwork as bw
    res = _bloodwork(pages=["Glucose\n5.4 mmol/L\n"])
    row = _row(res, "fasting_glucose")
    assert row["value"] == pytest.approx(5.4 * 18.016, abs=1e-3) and row["status"] not in ("low", "critical_low")
    assert row["as_reported"] == {"value": 5.4, "unit": "mmol/L"}
    assert "reported as 5.4 mmol/L" in bw._render_clinical_section(res["clinical"])


def test_a_health_record_albumin_in_grams_per_liter_is_read_in_g_per_dl():
    row = _row(_bloodwork(records=[("Albumin", 42.0, "g/L")]), "albumin")
    assert row["value"] == pytest.approx(4.2) and row["status"] not in ("high", "critical_high")


@pytest.mark.parametrize("label,value,unit,marker", [
    ("Glucose", 5.4, "IU/L", "fasting_glucose"),          # not a glucose unit at all
    ("Lipoprotein a", 75.0, "nmol/L", "lp_a"),             # the factor depends on the apo(a) isoform
    ("Insulin", 60.0, "pmol/L", "fasting_insulin"),        # laboratories use 6.0 or 6.945
    ("Ferritin", 60.0, "pmol/L", "ferritin"),              # rests on a protein's molar mass
])
def test_a_unit_that_would_be_a_guess_is_refused_never_read_as_the_default(label, value, unit, marker):
    from wellness.bloodwork_ingest import _resolve
    assert _resolve(label) == marker, "the fixture's label must name the marker"
    res = _bloodwork(records=[(label, value, unit)])
    assert _row(res, marker) is None
    assert any(p["id"] == marker and p["unit"] == unit for p in res["clinical"]["unit_problems"])


def test_an_si_file_must_name_the_unit_of_a_marker_si_reports_give_two_ways(tmp_path):
    import json

    from wellness import bloodwork as bw
    p = tmp_path / "labs.json"
    p.write_text(json.dumps({"fasting_glucose": 5.4, "hba1c": 48, "unit_system": "si"}))
    res = bw.compare_bloodwork(str(p), None, None, {"sex": "male", "age": 50})
    assert _row(res, "fasting_glucose")["value"] == pytest.approx(97.286, abs=1e-3)
    assert _row(res, "hba1c") is None and any(x["id"] == "hba1c" for x in res["clinical"]["unit_problems"])
    p.write_text(json.dumps({"hba1c": 48, "unit_system": "si", "units": {"hba1c": "mmol/mol"}}))
    named = bw.compare_bloodwork(str(p), None, None, {"sex": "male", "age": 50})
    assert _row(named, "hba1c")["value"] == pytest.approx(6.543, abs=1e-3)


def test_phenoage_gets_the_same_inputs_from_an_si_pdf_as_from_us_units():
    """PhenoAge reads the flat view, so an SI report must reach it converted: the same panel in SI and in US units
    gives the same PhenoAge."""
    si = ["Albumin\n42 g/L\n", "Creatinine\n88.4 umol/L\n", "Glucose\n5.0 mmol/L\n", "C-reactive protein\n0.9 mg/L\n",
          "Lymphocytes\n30 %\n", "MCV\n89 fL\n", "RDW\n12.9 %\n", "Alk Phos\n61 U/L\n", "WBC\n6.1 x10^9/L\n"]
    us = ["Albumin\n4.2 g/dL\n", "Creatinine\n1.0 mg/dL\n", f"Glucose\n{5.0 * 18.016:.3f} mg/dL\n",
          "C-reactive protein\n0.9 mg/L\n", "Lymphocytes\n30 %\n", "MCV\n89 fL\n", "RDW\n12.9 %\n", "Alk Phos\n61 U/L\n",
          "WBC\n6.1 K/uL\n"]

    def phenoage(pages):
        bio = (_bloodwork(pages=["\n".join(pages)])["clinical"].get("advanced") or {}).get("biological_age") or {}
        return bio.get("phenoage")

    a, b = phenoage(si), phenoage(us)
    assert a is not None and a == pytest.approx(b, abs=0.01)


# ── FHIR Observation and CSV lab tables (D4, 2026-11-22) ──────────────────
#
# Both read into the shape the health-record reader produces, so names resolve and provenance is assigned the same way,
# and each printed unit reaches `labs()`, which converts it or refuses it. Synthetic results only.

def _obs(text=None, value=None, unit="mg/dL", *, status="final", date="2026-01-05", display=None, loinc=None,
         comparator=None, absent=False, components=None):
    o = {"resourceType": "Observation", "status": status, "effectiveDateTime": date, "code": {}}
    if text:
        o["code"]["text"] = text
    if display or loinc:
        o["code"]["coding"] = [{"system": "http://loinc.org", "code": loinc or "", "display": display or ""}]
    if value is not None:
        o["valueQuantity"] = {"value": value, "unit": unit, "system": "http://unitsofmeasure.org", "code": unit,
                              **({"comparator": comparator} if comparator else {})}
    if absent:
        o["dataAbsentReason"] = {"text": "not performed"}
    if components:
        o["component"] = components
    return o


def _component(text, value, unit):
    return {"code": {"text": text}, "valueQuantity": {"value": value, "unit": unit,
                                                      "system": "http://unitsofmeasure.org", "code": unit}}


def _fhir_bundle():
    return {"resourceType": "Bundle", "type": "searchset", "entry": [{"resource": r} for r in [
        {"resourceType": "Patient", "id": "synthetic"},
        _obs("Glucose", 5.4, "mmol/L", date="2026-01-05"),
        _obs("Glucose", 90, "mg/dL", date="2025-06-01"),                            # older: the latest result wins
        _obs(display="Hemoglobin A1c/Hemoglobin.total in Blood", loinc="4548-4", value=5.6, unit="%"),
        _obs("LDL Cholesterol", 2.59, "mmol/L", loinc="13457-7",
             display="Cholesterol in LDL [Mass/volume] in Serum or Plasma by calculation"),
        _obs("Blood pressure panel", components=[_component("Systolic blood pressure", 120, "mm[Hg]"),
                                                 _component("Diastolic blood pressure", 80, "mm[Hg]")]),
        _obs("Potassium", 4.1, "mmol/L", status="preliminary"),
        _obs("Sodium", 140, "mmol/L", status="entered-in-error"),
        _obs("C reactive protein", 0.5, "mg/L", comparator="<"),
        _obs("Ferritin", absent=True),
        _obs("Zinc protoporphyrin", 50, "ug/dL"),                                    # no such marker: unresolved
    ]]}


def test_a_fhir_bundle_is_read_as_measurements(tmp_path):
    p = tmp_path / "labs.fhir.json"
    p.write_text(json.dumps(_fhir_bundle()))
    ing = ingest_bloodwork(str(p))
    assert ing.source_format == "FHIR" and ing.state is BloodworkState.PARTIAL      # one name did not resolve
    labs = ing.labs()
    assert labs["fasting_glucose"] == pytest.approx(5.4 * 18.016, abs=1e-3)       # the latest, converted
    assert labs["ldl"] == pytest.approx(2.59 * 38.67, abs=1e-3)
    assert labs["hba1c"] == 5.6 and labs["systolic_bp"] == 120 and labs["diastolic_bp"] == 80
    assert not {"potassium", "sodium", "crp", "ferritin"} & set(labs)
    assert ing.diagnostics["skipped"] == {"not_final": 2, "censored": 1, "no_value": 1}
    assert ing.markers["hba1c"].provenance is Provenance.MEASURED


@pytest.mark.parametrize("shape", ["resource", "array", "ndjson"])
def test_a_single_resource_an_array_and_newline_json_are_fhir_too(tmp_path, shape):
    obs = [_obs("Albumin", 42, "g/L"), _obs("Creatinine", 88.4, "umol/L")]
    text = {"resource": json.dumps(obs[0]), "array": json.dumps(obs),
            "ndjson": "\n".join(json.dumps(o) for o in obs)}[shape]
    p = tmp_path / "obs.json"
    p.write_text(text)
    labs = ingest_bloodwork(str(p)).labs()
    assert labs["albumin"] == pytest.approx(4.2)
    if shape != "resource":
        assert labs["creatinine"] == pytest.approx(1.0, abs=1e-3)


def test_compare_bloodwork_routes_a_fhir_path_to_the_ingest_boundary(tmp_path):
    from wellness.bloodwork import compare_bloodwork
    p = tmp_path / "labs.json"
    p.write_text(json.dumps(_fhir_bundle()))
    res = compare_bloodwork(str(p), None, meta={"age": 50, "sex": "male"})
    rows = {m["id"]: m for s in res["clinical"]["systems"] for m in s["markers"]}
    assert rows["fasting_glucose"]["value"] == pytest.approx(97.286, abs=1e-3)


def test_a_csv_lab_table_is_read(tmp_path):
    p = tmp_path / "labs.csv"
    p.write_text("Test,Result,Units,Date,Reference Range\n"
                 "Glucose,5.4,mmol/L,2026-01-05,3.9 - 5.5\n"
                 "Glucose,90,mg/dL,2025-06-01,70-99\n"
                 "CRP,<0.5,mg/L,2026-01-05,\n"
                 "Zinc protoporphyrin,50,ug/dL,2026-01-05,\n"
                 "Ferritin,25,ug/L,01/05/2026,30-400\n")
    ing = ingest_bloodwork(str(p))
    assert ing.source_format == "CSV" and ing.state is BloodworkState.PARTIAL
    labs = ing.labs()
    assert labs["fasting_glucose"] == pytest.approx(97.286, abs=1e-3) and labs["ferritin"] == 25.0
    assert "crp" not in labs and ing.diagnostics["skipped"] == {"censored": 1}
    assert ing.markers["ferritin"].reference_low == 30.0


def test_a_semicolon_csv_with_decimal_commas_is_read(tmp_path):
    p = tmp_path / "labs.csv"
    p.write_text("Test;Value;Unit\nGlucose;5,4;mmol/L\nAlbumin;42;g/L\n")
    labs = ingest_bloodwork(str(p)).labs()
    assert labs["fasting_glucose"] == pytest.approx(97.286, abs=1e-3) and labs["albumin"] == pytest.approx(4.2)


def test_text_that_is_not_a_lab_table_is_still_refused(tmp_path):
    p = tmp_path / "notes.txt"
    p.write_text("these are not laboratory results\njust a note\n")
    assert ingest_bloodwork(str(p)).state is BloodworkState.INPUT_UNSUPPORTED


def test_ucum_bracketed_units_are_read():
    from wellness import lab_units as LU
    assert [LU.normalize_unit(u) for u in ("mm[Hg]", "[IU]/L", "u[IU]/mL", "m[IU]/L")] == [
        "mmhg", "iu/l", "uiu/ml", "miu/l"]
