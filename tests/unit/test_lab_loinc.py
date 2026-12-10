# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The LOINC mapping for lab markers (`data/lab_loinc_map.tsv`, `wellness/lab_loinc.py`, D14): the table's integrity, the license's
conditions, and what a code does and does not do at the ingest boundary. Synthetic results only."""
from __future__ import annotations

import json
import re

import pytest

from core.data_licence import ASSETS, CommercialUse, usable
from tools.research import build_lab_loinc_map as BUILD
from wellness import bloodwork as W
from wellness import lab_loinc as L
from wellness.bloodwork_ingest import ingest_bloodwork

# ── the table ────────────────────────────────────────────────────────────────

def test_every_code_is_well_formed_unique_and_names_a_catalog_marker():
    table = L.table()
    assert len(table) == 71
    for code, e in table.items():
        assert re.fullmatch(r"\d{1,5}-\d", code), code
        assert e.marker_id in W._BM_BY_ID, (code, e.marker_id)
        assert e.long_common_name and e.shortname and e.loinc_version == "2.83"


def test_every_catalog_marker_has_a_code_except_the_one_that_has_none_on_purpose():
    mapped = {e.marker_id for e in L.table().values()}
    missing = {b["id"] for b in W._BIOMARKERS} - mapped          # the measured markers; the derived ones are never a lab result
    assert missing == set(BUILD.NO_CODE) == {"omega3_index"}


def test_official_names_are_copied_unchanged():
    """The license forbids changing a LOINC field's contents, so the names are pinned to what LOINC (version 2.83, as the National
    Library of Medicine serves it) gives for a few codes across the table."""
    assert L.entry("2093-3").long_common_name == "Cholesterol [Mass/volume] in Serum or Plasma"
    assert L.entry("13457-7").long_common_name == "Cholesterol in LDL [Mass/volume] in Serum or Plasma by calculation"
    assert L.entry("3016-3").long_common_name == "Thyrotropin [Units/volume] in Serum or Plasma"
    assert L.entry("788-0").long_common_name == "Erythrocyte [DistWidth] in Blood by Automated count"
    assert L.entry("8867-4").long_common_name == "Heart rate" and L.entry("8867-4").shortname == "Heart rate"


def test_codes_that_were_looked_at_and_left_out_are_not_in_the_table():
    left_out = {code for code, _marker, _why in BUILD.LEFT_OUT}
    assert left_out == {"2339-0", "41995-2", "1988-5", "1989-3", "14635-7", "35365-6"}
    assert not left_out & set(L.table())
    assert all(why for _c, _m, why in BUILD.LEFT_OUT)


def test_a_code_the_table_does_not_hold_names_no_marker():
    assert L.marker_for("0000-0") is None and L.marker_for("") is None and L.marker_for(None) is None
    assert L.marker_for("2160-0") == "creatinine" and [e.loinc_num for e in L.codes_for("hdl")] == ["2085-9"]


def test_a_qualifier_says_where_the_code_is_silent_on_what_the_catalog_assumes():
    assert "fasting" in L.entry("2345-7").qualifier and "morning" in L.entry("2143-6").qualifier
    assert "resting" in L.entry("8867-4").qualifier and L.entry("2093-3").qualifier == ""


# ── the builder ──────────────────────────────────────────────────────────────

def _answers(code, name="Official Name", short="Short", *, listed=None):
    return {code: [1, [listed or code], {"SHORTNAME": [short]}, [[listed or code, name]]]}


def test_the_builder_copies_each_name_from_the_answer_and_refuses_a_code_it_does_not_hold(monkeypatch):
    monkeypatch.setattr(BUILD, "ASSIGNMENT", {"hdl": [("2085-9", "")]})
    rows = BUILD.build(_answers("2085-9", "Cholesterol in HDL [Mass/volume] in Serum or Plasma", "HDLc SerPl-mCnc"), "2.83")
    assert rows == [{"loinc_num": "2085-9", "marker_id": "hdl", "long_common_name":
                     "Cholesterol in HDL [Mass/volume] in Serum or Plasma", "shortname": "HDLc SerPl-mCnc",
                     "loinc_version": "2.83", "qualifier": ""}]
    with pytest.raises(KeyError, match="exact LOINC_NUM"):
        BUILD.build(_answers("2085-9", listed="2085-90"), "2.83")
    with pytest.raises(KeyError, match="no answer saved"):
        BUILD.build({}, "2.83")


def test_the_builder_refuses_a_code_assigned_twice(monkeypatch):
    monkeypatch.setattr(BUILD, "ASSIGNMENT", {"hdl": [("2085-9", "")], "ldl": [("2085-9", "")]})
    with pytest.raises(ValueError, match="assigned twice"):
        BUILD.build(_answers("2085-9"), "2.83")


def test_the_table_on_disk_is_what_the_builder_makes_from_its_own_rows():
    rows = [{c: e.__dict__[c] for c in BUILD.COLUMNS} for e in L.table().values()]
    assert BUILD.render(rows) == L.MAP_PATH.read_text(encoding="utf-8")


# ── the license ──────────────────────────────────────────────────────────────

def test_the_notice_ships_beside_the_table_verbatim():
    assert L.NOTICE_PATH.read_text(encoding="utf-8").strip() == L.NOTICE
    assert L.NOTICE.startswith("This material contains content from LOINC (http://loinc.org).")
    assert "http://loinc.org/license" in L.NOTICE and "registered United States trademark" in L.NOTICE


def test_the_registry_records_the_license_and_a_commercial_build_keeps_the_table():
    a = ASSETS["lab_loinc_map"]
    assert a.commercial_use is CommercialUse.PERMITTED_WITH_ATTRIBUTION and a.disposition == "BUNDLE"
    assert set(a.bundle_paths) == {"data/lab_loinc_map.tsv", "data/LOINC_short_license.txt"}
    assert usable("lab_loinc_map", commercial=True)[0] is True
    assert "2.83" in a.version and "loinc.org/kb/license" in a.notes


# ── at the ingest boundary ───────────────────────────────────────────────────

def _obs(text=None, value=5.0, unit="mg/dL", *, loinc=None, display=None, date="2026-01-05"):
    o = {"resourceType": "Observation", "status": "final", "effectiveDateTime": date, "code": {},
         "valueQuantity": {"value": value, "unit": unit, "system": "http://unitsofmeasure.org", "code": unit}}
    if text:
        o["code"]["text"] = text
    if loinc:
        o["code"]["coding"] = [{"system": "http://loinc.org", "code": loinc, "display": display or ""}]
    return o


def _ingest(tmp_path, *observations):
    p = tmp_path / "labs.json"
    p.write_text(json.dumps({"resourceType": "Bundle", "entry": [{"resource": o} for o in observations]}))
    return ingest_bloodwork(str(p))


def test_a_result_whose_label_names_nothing_is_read_by_its_code(tmp_path):
    ing = _ingest(tmp_path, _obs("Zzyzx assay 7", 88, loinc="2160-0"))              # a creatinine code under an odd label
    assert set(ing.markers) == {"creatinine"} and ing.markers["creatinine"].value == 88
    assert "LOINC code 2160-0" in ing.markers["creatinine"].provenance_evidence
    assert ing.diagnostics["named_by_loinc_code"] == 1 and ing.diagnostics["unresolved_rows"] == 0


def test_without_the_code_the_same_result_is_unresolved_as_before(tmp_path):
    ing = _ingest(tmp_path, _obs("Zzyzx assay 7", 88))
    assert ing.markers == {} and ing.diagnostics["unresolved_rows"] == 1
    assert "named_by_loinc_code" not in ing.diagnostics


def test_a_label_that_already_names_the_marker_is_not_overridden_and_agreement_is_silent(tmp_path):
    ing = _ingest(tmp_path, _obs("Creatinine", 0.9, loinc="2160-0"))
    assert set(ing.markers) == {"creatinine"} and "named_by_loinc_code" not in ing.diagnostics
    assert "LOINC code" not in ing.markers["creatinine"].provenance_evidence
    assert "code_label_disagreements" not in ing.diagnostics


def test_when_the_code_and_the_label_name_different_markers_the_label_stands_and_the_disagreement_is_counted(tmp_path):
    ing = _ingest(tmp_path, _obs("Creatinine", 0.9, loinc="2093-3"))               # a total cholesterol code on a creatinine label
    assert set(ing.markers) == {"creatinine"}
    assert ing.diagnostics["code_label_disagreements"] == 1 and "named_by_loinc_code" not in ing.diagnostics


def test_a_code_the_table_does_not_hold_changes_nothing(tmp_path):
    ing = _ingest(tmp_path, _obs("Zzyzx assay 7", 88, loinc="1989-3"))             # D3-only vitamin D: deliberately not mapped
    assert ing.markers == {} and ing.diagnostics["unresolved_rows"] == 1


def test_a_csv_lab_table_with_a_loinc_column_is_read_the_same_way(tmp_path):
    p = tmp_path / "labs.csv"
    p.write_text("test,value,unit,loinc\nZzyzx assay 7,88,mg/dL,2160-0\nZzyzx assay 8,5,mg/dL,\n")
    ing = ingest_bloodwork(str(p))
    assert set(ing.markers) == {"creatinine"} and ing.diagnostics["unresolved_rows"] == 1
    assert ing.diagnostics["named_by_loinc_code"] == 1
