# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Lab results over time (`wellness/lab_trends.py`, D14): every dated result kept, each beside the range its own lab printed, in the
catalog's unit, with a count of what was left out. Synthetic results only."""
from __future__ import annotations

import json
import re

import pytest

from core import artifact_emission as ae
from wellness import lab_trends as T


@pytest.fixture(autouse=True)
def _emission_state_is_not_left_behind():
    ae.reset()
    yield
    ae.reset()


def _obs(text, value, unit, date, *, lab="", low=None, high=None, loinc=None, status="final"):
    o = {"resourceType": "Observation", "status": status, "effectiveDateTime": date, "code": {"text": text},
         "valueQuantity": {"value": value, "unit": unit, "system": "http://unitsofmeasure.org", "code": unit}}
    if loinc:
        o["code"]["coding"] = [{"system": "http://loinc.org", "code": loinc, "display": "x"}]
    if lab:
        o["performer"] = [{"display": lab}]
    if low is not None or high is not None:
        o["referenceRange"] = [{**({"low": {"value": low, "unit": unit}} if low is not None else {}),
                                **({"high": {"value": high, "unit": unit}} if high is not None else {})}]
    return o


def _fhir(tmp_path, name, *observations):
    p = tmp_path / name
    p.write_text(json.dumps({"resourceType": "Bundle", "entry": [{"resource": o} for o in observations]}))
    return p


# ── reading dated results ────────────────────────────────────────────────────

def test_every_dated_result_is_kept_not_only_the_latest(tmp_path):
    p = _fhir(tmp_path, "a.json", _obs("ALT", 22, "U/L", "2025-01-10", lab="Acme", low=7, high=40),
              _obs("ALT", 31, "U/L", "2026-02-11", lab="Acme", low=7, high=40))
    rs, diag = T.readings_from_file(p)
    assert sorted((r.taken, r.value, r.lab) for r in rs) == [("2025-01-10", 22.0, "Acme"), ("2026-02-11", 31.0, "Acme")]
    assert diag == {}
    assert all(r.marker_id == "alt" and r.unit == "U/L" and (r.ref_low, r.ref_high) == (7.0, 40.0) for r in rs)


def test_values_and_range_bounds_are_converted_to_the_catalog_unit_together(tmp_path):
    p = _fhir(tmp_path, "g.json", _obs("Glucose", 5.4, "mmol/L", "2026-01-05", low=3.9, high=5.6))
    (r,), _ = T.readings_from_file(p)
    assert r.unit == "mg/dL" and r.value == pytest.approx(97.3, abs=0.1)
    assert r.ref_low == pytest.approx(70.3, abs=0.1) and r.ref_high == pytest.approx(100.9, abs=0.1)
    assert r.status == "within" and r.original == "5.4 mmol/L"


def test_hba1c_in_mmol_per_mol_is_converted_with_its_offset_and_so_is_its_range(tmp_path):
    p = _fhir(tmp_path, "h.json", _obs("Hemoglobin A1c", 53, "mmol/mol", "2026-01-05", low=20, high=42))
    (r,), _ = T.readings_from_file(p)
    assert r.unit == "%" and r.value == pytest.approx(7.0, abs=0.05) and r.ref_high == pytest.approx(6.0, abs=0.05)
    assert r.status == "above"


def test_what_cannot_be_placed_or_read_is_counted_and_left_out(tmp_path):
    p = _fhir(tmp_path, "m.json",
              _obs("ALT", 22, "U/L", "2025-01-10"),
              _obs("ALT", 23, "U/L", ""),                                   # no date
              _obs("ALT", 24, "U/L", "2025-99-99"),                         # not a real day
              _obs("Zzyzx assay", 5, "U/L", "2025-01-10"),                  # no such marker
              _obs("Ferritin", 40, "pmol/L", "2025-01-10"),                 # a unit the table refuses for ferritin
              _obs("Sodium", 140, "mmol/L", "2025-01-10", status="preliminary"))
    rs, diag = T.readings_from_file(p)
    assert [r.marker_id for r in rs] == ["alt"]
    assert diag == {"undated": 2, "unresolved": 1, "unit_refused": 1, "not_read_not_final": 1}


def test_a_csv_table_with_a_lab_column_and_ranges_and_a_loinc_code_is_read(tmp_path):
    p = tmp_path / "t.csv"
    p.write_text("test,value,unit,date,laboratory,reference range,loinc\n"
                 "Zzyzx 7,0.9,mg/dL,2026-03-01,Beta Lab,0.6 - 1.2,2160-0\n")
    (r,), diag = T.readings_from_file(p)
    assert (r.marker_id, r.lab, r.ref_low, r.ref_high, r.loinc) == ("creatinine", "Beta Lab", 0.6, 1.2, "2160-0") and diag == {}


def test_a_json_history_file_gives_dated_results_with_no_range_and_no_lab(tmp_path):
    p = tmp_path / "hist.json"
    p.write_text(json.dumps({"units": {"vitamin_d": "nmol/L"}, "history": [
        {"date": "2025-06-01", "ldl": 120, "vitamin_d": 50}, {"date": "2026-06-01", "ldl": 100, "vitamin_d": 75}]}))
    rs, diag = T.readings_from_file(p, lab="Home lab")
    by = {(r.marker_id, r.taken): r for r in rs}
    assert by[("ldl", "2026-06-01")].value == 100 and by[("ldl", "2026-06-01")].ref_low is None
    assert by[("vitamin_d", "2026-06-01")].value == pytest.approx(30.0, abs=0.1) and by[("vitamin_d", "2026-06-01")].unit == "ng/mL"
    assert len(rs) == 4 and diag == {}


def test_a_pdf_and_an_unreadable_text_file_are_unsupported_not_guessed_at(tmp_path):
    pdf = tmp_path / "x.pdf"
    pdf.write_bytes(b"%PDF-1.4\n\xe2\x82\xac\xff\xfe binary")
    assert T.readings_from_file(pdf) == ([], {"unsupported_binary_file": 1})
    txt = tmp_path / "x.txt"
    txt.write_text("just some words")
    assert T.readings_from_file(txt) == ([], {"unsupported_text_file": 1})


# ── the trend ────────────────────────────────────────────────────────────────

def _readings(marker, series, *, lab="Acme", low=None, high=None):
    return [T.Reading(marker, d, v, "mg/dL", lab, low, high, "f.json") for d, v in series]


def test_direction_uses_the_five_percent_band_and_names_the_change():
    up = T.build_trends(_readings("ldl", [("2025-01-01", 100), ("2026-01-01", 110)]))[0]
    assert (up.direction, up.change, up.change_pct, up.days) == ("higher", 10.0, 10.0, 365)
    same = T.build_trends(_readings("ldl", [("2025-01-01", 100), ("2026-01-01", 104)]))[0]
    assert same.direction == "about the same"
    down = T.build_trends(_readings("ldl", [("2025-01-01", 100), ("2026-01-01", 90)]))[0]
    assert down.direction == "lower" and down.change_pct == -10.0
    one = T.build_trends(_readings("ldl", [("2025-01-01", 100)]))[0]
    assert (one.direction, one.change, one.sustained) == ("single", None, "")


def test_a_run_of_results_that_all_went_the_same_way_is_said_so_and_a_zigzag_is_not():
    rising = T.build_trends(_readings("ldl", [("2024-01-01", 90), ("2025-01-01", 100), ("2026-01-01", 112)]))[0]
    assert rising.sustained == "rising"
    falling = T.build_trends(_readings("ldl", [("2024-01-01", 120), ("2025-01-01", 105), ("2026-01-01", 95)]))[0]
    assert falling.sustained == "falling"
    zigzag = T.build_trends(_readings("ldl", [("2024-01-01", 90), ("2025-01-01", 110), ("2026-01-01", 100)]))[0]
    assert zigzag.sustained == ""


def test_each_result_is_judged_by_its_own_labs_range_never_another():
    a = _readings("alt", [("2025-01-01", 38)], lab="Acme", low=7, high=40)
    b = _readings("alt", [("2026-01-01", 38)], lab="Beta", low=10, high=35)
    t = T.build_trends(a + b)[0]
    assert [r.status for r in t.readings] == ["within", "above"]
    assert t.ranges_differ and t.crossed == "within to above" and t.latest.lab == "Beta"


def test_no_range_printed_is_not_filled_in_and_a_one_sided_range_is_one_sided():
    none = T.Reading("alt", "2026-01-01", 30, "U/L")
    assert none.status == "none" and none.range_text == ""
    assert T.Reading("crp", "2026-01-01", 4, "mg/L", ref_high=3).status == "above"
    assert T.Reading("crp", "2026-01-01", 4, "mg/L", ref_high=3).range_text == "up to 3"
    assert T.Reading("hdl", "2026-01-01", 30, "mg/dL", ref_low=40).range_text == "at least 40"
    assert T.build_trends([none])[0].crossed == ""


def test_the_same_result_in_two_files_is_kept_once_and_order_does_not_depend_on_the_files():
    rs = _readings("ldl", [("2026-01-01", 100), ("2025-01-01", 90), ("2026-01-01", 100)])
    t = T.build_trends(rs)[0]
    assert [r.taken for r in t.readings] == ["2025-01-01", "2026-01-01"]


# ── the page and the files ───────────────────────────────────────────────────

def _page(tmp_path, *specs):
    out = tmp_path / "out"
    page, data = T.write_pages(list(specs), out)
    return page.read_text(encoding="utf-8"), json.loads(data.read_text(encoding="utf-8"))


def test_the_page_shows_the_latest_the_change_the_lab_and_its_own_range(tmp_path):
    p1 = _fhir(tmp_path, "2025.json", _obs("ALT", 22, "U/L", "2025-01-10", lab="Acme Lab", low=7, high=40))
    p2 = _fhir(tmp_path, "2026.json", _obs("ALT", 45, "U/L", "2026-02-11", lab="Beta Lab", low=10, high=35))
    page, data = _page(tmp_path, (str(p1), ""), (str(p2), ""))
    assert "Lab results over time" in page and "ALT" in page
    assert "Latest 2026-02-11 (Beta Lab)" in page and "Higher than on 2025-01-10 (22)" in page
    assert "above this lab" in page and "ranges printed differ" in page
    assert "10 to 35" in page and "7 to 40" in page and "<svg" in page
    m = data["markers"][0]
    assert m["marker_id"] == "alt" and m["direction"] == "higher" and m["ranges_differ"] is True and len(m["readings"]) == 2
    assert [r["status"] for r in m["readings"]] == ["within", "above"]


def test_a_file_that_names_no_lab_takes_the_name_given_on_the_command_line(tmp_path):
    p = _fhir(tmp_path, "a.json", _obs("ALT", 22, "U/L", "2025-01-10"))
    page, data = _page(tmp_path, (str(p), "Home Lab"))
    assert data["markers"][0]["readings"][0]["lab"] == "Home Lab" and "Home Lab" in page and "none printed" in page


def test_what_was_left_out_is_on_the_page_and_in_the_data(tmp_path):
    p = _fhir(tmp_path, "m.json", _obs("ALT", 22, "U/L", "2025-01-10"), _obs("ALT", 23, "U/L", ""), _obs("Zzyzx", 1, "U/L", "2025-01-10"))
    page, data = _page(tmp_path, (str(p), ""))
    assert "Left out: 1 undated, 1 unresolved." in page and data["left_out"] == {"undated": 1, "unresolved": 1}
    clean = _fhir(tmp_path, "c.json", _obs("ALT", 22, "U/L", "2025-01-10"))
    assert "Nothing was left out." in _page(tmp_path / "x" if (tmp_path / "x").mkdir() is None else tmp_path, (str(clean), ""))[0]


def test_every_value_from_a_file_is_escaped_and_the_page_loads_nothing(tmp_path):
    p = _fhir(tmp_path, "e.json", _obs("ALT", 22, "U/L", "2025-01-10", lab="<script>alert(1)</script>"))
    page, _ = _page(tmp_path, (str(p), ""))
    assert "<script" not in page and "&lt;script&gt;" in page
    assert not re.search(r"https?://(?!loinc\.org)|src=|url\(|@import|<link|<img|<iframe", page, flags=re.I)


def test_a_loinc_code_is_shown_only_when_held_with_its_official_name_and_then_the_notice_follows(tmp_path):
    held = _fhir(tmp_path, "h.json", _obs("Creatinine", 0.9, "mg/dL", "2026-01-05", loinc="2160-0"))
    page, _ = _page(tmp_path, (str(held), ""))
    assert "LOINC 2160-0, Creatinine [Mass/volume] in Serum or Plasma" in page
    assert "This material contains content from LOINC (http://loinc.org)." in page
    other = tmp_path / "o"
    other.mkdir()
    unheld = _fhir(other, "u.json", _obs("Creatinine", 0.9, "mg/dL", "2026-01-05", loinc="99999-9"))
    page2, _ = _page(other, (str(unheld), ""))
    assert "99999-9" not in page2 and "This material contains content from LOINC" not in page2


def test_an_empty_input_says_so(tmp_path):
    p = tmp_path / "e.json"
    p.write_text(json.dumps({"resourceType": "Bundle", "entry": []}))
    page, data = _page(tmp_path, (str(p), ""))
    assert "No dated, readable results were found" in page and data["markers"] == []


def test_the_files_are_written_through_the_emission_boundary(tmp_path):
    p = _fhir(tmp_path, "a.json", _obs("ALT", 22, "U/L", "2025-01-10"))
    T.write_pages([(str(p), "")], tmp_path / "out")
    records = [r for r in ae.emission_records() if r.writer_id.startswith("wellness.lab_trends")]
    assert {r.writer_id for r in records} == {"wellness.lab_trends.page", "wellness.lab_trends.data"}
    assert {r.artifact_kind for r in records} == {"HTML_REPORT", "JSON_PAYLOAD"} and all(r.trust == "DECLARED_PRIVATE_ROOT" for r in records)
    assert [b for b in ae.discover_write_sites()["bypasses"] if b["file"] == "wellness/lab_trends.py"] == []


def test_the_command_reads_file_equals_lab_and_refuses_a_missing_file(tmp_path, capsys):
    p = _fhir(tmp_path, "a.json", _obs("ALT", 22, "U/L", "2025-01-10"))
    assert T.main([f"{p}=Acme Lab", "--out", str(tmp_path / "o")]) == 0
    assert "wrote" in capsys.readouterr().out and (tmp_path / "o" / "lab_trends.html").exists()
    assert T.main([str(tmp_path / "nope.json"), "--out", str(tmp_path / "o2")]) == 2
    assert "not found" in capsys.readouterr().out


def test_a_refusal_by_the_boundary_is_reported_not_raised(tmp_path, capsys, monkeypatch):
    p = _fhir(tmp_path, "a.json", _obs("ALT", 22, "U/L", "2025-01-10"))

    def refuse(*a, **k):
        raise ae.EmissionDenied(ae.DenialGround.EMPTY_DESTINATION, "no")
    monkeypatch.setattr(T, "emit_text", refuse)
    assert T.main([str(p), "--out", str(tmp_path / "o")]) == 3
    assert "not written" in capsys.readouterr().out
