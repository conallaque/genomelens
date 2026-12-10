# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A labs file can say, in one place, that all of it is synthetic; and a key nothing reads is named, not ignored (E-951).

THE DEFECT. A rehearsal labs file said "SYNTHETIC test labs ... every number is made up" in a top-level `_synthetic` sentence, and the program read all 63 values as measured: the JSON ingest read only
two declarations, `_synthetic_test_inputs` and `_user_supplied_inputs`, each a list of marker ids, and a key it did not know changed nothing and was not mentioned. Four rules now, each pinned here:

  1. `_synthetic_test_inputs: true` makes every marker of the file synthetic, and a `_synthetic` sentence does the same through the classifier the PDF path reads a page's declaration with, so a JSON
     and a PDF that say the same words are read the same way, through either door of `compare_bloodwork`;
  2. a file that declares itself synthetic never feeds the clinical view or a "measured" count;
  3. a top-level key that starts with an underscore and that nothing reads (or a declaration in a form not read) is listed, in the ingest, the run log and the report's provenance table, and is never a lab;
     it never stops a run;
  4. a labs file that carries none of these is read exactly as before (an oracle of the old code, below, and `pipeline`/`report` writing nothing new).

Every number here is made up; nothing is read from any person's data.
"""
from __future__ import annotations

import json
from pathlib import Path

import pytest

from core.marker_provenance import Provenance
from report.pages import provenance as prov_page
from wellness import bloodwork_ingest as BI
from wellness.bloodwork import compare_bloodwork, load_bloodwork
from wellness.hormone_markers import classify_provenance

#: the sentence a rehearsal labs file carried (written 2026-12-04, the one the audit found read as measured)
REHEARSAL_SENTENCE = ("SYNTHETIC test labs written for a software rehearsal on 2026-12-04. Every number is made up; none belongs to any person and none is a measurement. "
                      "Do not interpret, publish or use as a reference.")

PANEL = {"albumin": 4.2, "creatinine": 1.0, "fasting_glucose": 95.0, "mcv": 90.0, "rdw": 13.5, "alp": 70.0, "wbc": 6.0, "crp": 1.1, "lymphocyte_pct": 30.0,
         "ldl": 110.0, "hdl": 55.0, "hba1c": 5.2}


def _write(tmp_path: Path, body: dict, name: str = "labs.json") -> str:
    p = tmp_path / name
    p.write_text(json.dumps(body))
    return str(p)


def _view(ing):
    return {k: (m.value, m.unit, m.provenance, m.provenance_evidence, m.source_file, m.original_label) for k, m in sorted(ing.markers.items())}


# ── 4. a file with none of these keys is read exactly as before ──────────────────────────────────────────

def _old_markers(path: str, source_file: str) -> dict:
    """The provenance assignment of `_markers_from_json` as it was before E-951 (a copy of the old branch), over the values the loader reads now."""
    raw = json.loads(Path(path).read_text())
    declared_synthetic = {str(k) for k in (raw.get("_synthetic_test_inputs") or [])} if isinstance(raw, dict) else set()
    declared_user = {str(k) for k in (raw.get("_user_supplied_inputs") or [])} if isinstance(raw, dict) else set()
    out = {}
    for cid, value in load_bloodwork(path).items():
        if cid in declared_synthetic:
            prov, why = Provenance.SYNTHETIC_TEST_INPUT, "declared in _synthetic_test_inputs"
        elif cid in declared_user:
            prov, why = Provenance.DERIVED, "declared in _user_supplied_inputs (operator-typed, not a laboratory measurement)"
        else:
            prov, why = Provenance.MEASURED, ""
        out[cid] = (float(value), "", prov, why, source_file, cid)
    return dict(sorted(out.items()))


OLD_STYLE = {
    "flat": dict(PANEL, sex="M", age=41),
    "si": {"unit_system": "si", "fasting_glucose": 5.4, "total_cholesterol": 5.2, "vitamin_d": 55, "creatinine": 80, "crp": 2.0, "albumin": 42},
    "declared units": {"units": {"vitamin_d": "nmol/L", "ldl": "mmol/L"}, "vitamin_d": 60, "ldl": 3.1, "hdl": 1.4},
    "history": {"sex": "M", "age": 41, "history": [{"date": "2024-02-10", "ldl": 165, "crp": 4.0}, {"date": "2025-03-01", "ldl": 105, "crp": 0.9, "albumin": 4.1}]},
    "one marker declared synthetic": dict(PANEL, _synthetic_test_inputs=["crp", "lymphocyte_pct"]),
    "the age typed by the operator": dict(PANEL, age=30, _user_supplied_inputs=["age"]),
    "both lists": dict(PANEL, age=30, _synthetic_test_inputs=["crp"], _user_supplied_inputs=["age"]),
    "empty lists": dict(PANEL, _synthetic_test_inputs=[], _user_supplied_inputs=[]),
    "context key and unknown names": dict(PANEL, d3_dose_iu_per_day=2000, mystery_marker=3.3),
}


@pytest.mark.parametrize("case", sorted(OLD_STYLE))
def test_a_file_without_the_new_keys_is_read_exactly_as_before(tmp_path, case):
    path = _write(tmp_path, OLD_STYLE[case])
    ing = BI.ingest_bloodwork(path)
    assert _view(ing) == _old_markers(path, Path(path).name)
    # nothing is added to what the ingest records: no unread key, no whole-file declaration
    assert set(ing.diagnostics) <= {"markers", "lab_units"}, ing.diagnostics
    assert ing.state is BI.BloodworkState.PARSE_OK


@pytest.mark.parametrize("case", ["flat", "one marker declared synthetic", "history"])
def test_such_a_file_reaches_the_comparison_through_either_door_without_a_new_key(tmp_path, case):
    """The comparison's result for a file with none of the new keys carries none of the new keys, through the path and through the ingest object
    (the figures themselves were compared with the code before this change on a corpus of ten files: identical)."""
    path = _write(tmp_path, OLD_STYLE[case])
    for src in (path, BI.ingest_bloodwork(path)):
        r = compare_bloodwork(src, None, snps_df=None, meta={"sex": "M", "age": 50.0})
        assert "unread_keys" not in r and "declared_synthetic" not in r
        assert r["n_labs_supplied"] > 0


# ── 1. the whole-file declarations ───────────────────────────────────────────────────────────────────────

WHOLE_FILE = {
    "true": {"_synthetic_test_inputs": True},
    "the rehearsal sentence": {"_synthetic": REHEARSAL_SENTENCE},
    "a short sentence": {"_synthetic": "simulated values for a demo"},
}


@pytest.mark.parametrize("form", sorted(WHOLE_FILE))
def test_a_whole_file_declaration_makes_every_marker_synthetic(tmp_path, form):
    ing = BI.ingest_bloodwork(_write(tmp_path, {**PANEL, **WHOLE_FILE[form]}))
    assert ing.state is BI.BloodworkState.PARSE_OK
    assert len(ing.markers) >= len(PANEL)
    assert ing.n_measured == 0 and ing.n_synthetic == len(ing.markers)
    assert all(m.provenance is Provenance.SYNTHETIC_TEST_INPUT for m in ing.markers.values())
    assert ing.labs() == {}                                      # the clinical view holds none
    assert set(PANEL) <= set(ing.synthetic_labs())               # the synthetic channel holds every one
    assert ing.diagnostics["whole_file_declaration"]
    assert "unread_keys" not in ing.diagnostics                  # the declaration was read, so it is not "unread"


def test_the_evidence_names_the_words_the_marker_is_synthetic_on(tmp_path):
    a = BI.ingest_bloodwork(_write(tmp_path, {**PANEL, "_synthetic_test_inputs": True}))
    assert a.markers["crp"].provenance_evidence == "declared in _synthetic_test_inputs: true (every marker in the file)"
    b = BI.ingest_bloodwork(_write(tmp_path, {**PANEL, "_synthetic": REHEARSAL_SENTENCE}))
    assert "software rehearsal" in b.markers["crp"].provenance_evidence or "made up" in b.markers["crp"].provenance_evidence
    assert b.markers["crp"].provenance_evidence.startswith("declared in the file's _synthetic text: ")


def test_a_listed_marker_keeps_the_evidence_of_the_list_beside_a_sentence(tmp_path):
    ing = BI.ingest_bloodwork(_write(tmp_path, {**PANEL, "_synthetic_test_inputs": ["crp"], "_synthetic": REHEARSAL_SENTENCE}))
    assert ing.markers["crp"].provenance_evidence == "declared in _synthetic_test_inputs"
    assert ing.markers["ldl"].provenance_evidence.startswith("declared in the file's _synthetic text")


SENTENCES = ["SYNTHETIC test labs", "These are simulated values", "placeholder values only", "for software testing only", "fabricated for a demo", "example data",
             "NOT SYNTHETIC - measured at a laboratory", "MEASURED RESULTS - NOT SYNTHETIC", "Quest Diagnostics report 2026-03-01", "", "labs from my clinic"]


@pytest.mark.parametrize("sentence", SENTENCES)
def test_json_and_pdf_read_the_same_words_the_same_way(tmp_path, sentence):
    """`_synthetic` goes through the classifier the PDF path reads a page with, so the two cannot disagree about what a declaration looks like."""
    pdf_says_synthetic = classify_provenance(sentence)[0] is Provenance.SYNTHETIC_TEST_INPUT
    ing = BI.ingest_bloodwork(_write(tmp_path, {**PANEL, "_synthetic": sentence}))
    assert (ing.n_synthetic == len(ing.markers)) is pdf_says_synthetic
    assert (ing.n_measured == len(ing.markers)) is (not pdf_says_synthetic)
    assert "unread_keys" not in ing.diagnostics                  # the key is read either way


@pytest.mark.parametrize("form", sorted(WHOLE_FILE))
def test_both_doors_of_the_comparison_agree_on_a_whole_file_declaration(tmp_path, form):
    path = _write(tmp_path, {**PANEL, **WHOLE_FILE[form]})
    meta_obj, meta_path = {"sex": "M", "age": 50.0}, {"sex": "M", "age": 50.0}
    by_object = compare_bloodwork(BI.ingest_bloodwork(path), None, snps_df=None, meta=meta_obj)
    by_path = compare_bloodwork(path, None, snps_df=None, meta=meta_path)
    bio_o = by_object["clinical"]["advanced"]["biological_age"]
    bio_p = by_path["clinical"]["advanced"]["biological_age"]
    assert by_object["n_labs_supplied"] == by_path["n_labs_supplied"] == 0
    assert bio_o["provenance_status"] == bio_p["provenance_status"] == "PHENOAGE_CONDITIONAL_TEST"
    assert bio_o["synthetic_inputs"] == bio_p["synthetic_inputs"] and bio_o["synthetic_inputs"]


# ── 2. a file that declares itself synthetic never feeds the clinical view or a "measured" count ─────────

@pytest.mark.parametrize("form", sorted(WHOLE_FILE))
def test_a_synthetic_file_feeds_no_clinical_figure_and_no_measured_input(tmp_path, form):
    path = _write(tmp_path, {**PANEL, **WHOLE_FILE[form]})
    for src in (BI.ingest_bloodwork(path), path):                # the ingest object and the bare path
        r = compare_bloodwork(src, None, snps_df=None, meta={"sex": "M", "age": 50.0})
        assert r["n_labs_supplied"] == 0
        assert r["clinical"]["systems"] == [] and r["clinical"]["n_markers"] == 0
        bio = r["clinical"]["advanced"]["biological_age"]
        assert bio["provenance_status"] == "PHENOAGE_CONDITIONAL_TEST"
        assert set(bio["measured_inputs"]) <= {"age"}            # the only input not synthetic is the age the operator typed
        assert "synthetic" in bio["interp"].lower() and "not measured" in bio["interp"].lower()


def test_the_same_values_without_a_declaration_are_measured(tmp_path):
    """The control: remove the declaration and every figure comes back, so the test above is about the declaration and nothing else."""
    r = compare_bloodwork(BI.ingest_bloodwork(_write(tmp_path, PANEL)), None, snps_df=None, meta={"sex": "M", "age": 50.0})
    assert r["n_labs_supplied"] >= len(PANEL)
    assert r["clinical"]["advanced"]["biological_age"]["provenance_status"] == "PHENOAGE_MEASURED"


def test_false_or_an_empty_value_declares_nothing(tmp_path):
    for value in (False, None, [], "", 0):
        ing = BI.ingest_bloodwork(_write(tmp_path, {**PANEL, "_synthetic_test_inputs": value}))
        assert ing.n_synthetic == 0 and ing.n_measured == len(ing.markers), value
        assert "unread_keys" not in ing.diagnostics, value


# ── 3. a key that nothing reads is named, never a lab, never fatal ───────────────────────────────────────

def test_an_underscore_key_nothing_reads_is_listed_and_changes_nothing(tmp_path):
    plain = BI.ingest_bloodwork(_write(tmp_path, PANEL, "plain.json"))
    odd = BI.ingest_bloodwork(_write(tmp_path, {"_note": "typed by hand", **PANEL, "_n": 7, "_flag": True}, "odd.json"))
    assert odd.state is BI.BloodworkState.PARSE_OK
    assert odd.diagnostics["unread_keys"] == ["_note", "_n", "_flag"]            # the file's own order
    assert _view(odd) == {k: (*v[:-2], "odd.json", v[-1]) for k, v in _view(plain).items()}      # the same markers, values and provenance; only the source name differs
    assert not any(k.startswith("_") for k in odd.markers)                        # a number or `true` under an underscore is never read as a lab


def test_the_three_declaration_keys_are_read_not_unread(tmp_path):
    ing = BI.ingest_bloodwork(_write(tmp_path, {**PANEL, "_synthetic_test_inputs": ["crp"], "_user_supplied_inputs": ["age"], "_synthetic": "NOT SYNTHETIC: measured"}))
    assert "unread_keys" not in ing.diagnostics


@pytest.mark.parametrize("body,entry", [
    ({"_synthetic_test_inputs": "crp"}, "_synthetic_test_inputs (a str; a list of marker ids or true is read)"),
    ({"_synthetic_test_inputs": 3}, "_synthetic_test_inputs (a int; a list of marker ids or true is read)"),
    ({"_synthetic": True}, "_synthetic (a bool; a sentence is read, or use _synthetic_test_inputs: true)"),
    ({"_synthetic": 5}, "_synthetic (a int; a sentence is read, or use _synthetic_test_inputs: true)"),
    ({"_user_supplied_inputs": True}, "_user_supplied_inputs (a bool; a list of marker ids is read)"),
])
def test_a_declaration_in_a_form_not_read_is_listed_with_its_reason_and_does_not_stop_the_run(tmp_path, body, entry):
    ing = BI.ingest_bloodwork(_write(tmp_path, {**PANEL, **body}))
    assert ing.state is BI.BloodworkState.PARSE_OK
    assert ing.diagnostics["unread_keys"] == [entry]
    assert ing.n_measured == len(ing.markers)                    # nothing was declared, so nothing is synthetic: the warning is the whole effect


def test_the_loader_never_reads_an_underscore_key_as_a_lab(tmp_path):
    path = _write(tmp_path, {"crp": 1.2, "_synthetic_test_inputs": True, "_flag": True, "_n": 7, "history_note": "x"})
    assert load_bloodwork(path) == {"crp": 1.2}


def test_a_non_underscore_name_that_matches_no_biomarker_is_not_an_unread_key(tmp_path):
    """Those are the existing "lab names that matched no biomarker" line; this rule is only about the program's own namespace."""
    ing = BI.ingest_bloodwork(_write(tmp_path, {**PANEL, "mystery_marker": 3.3}))
    assert "unread_keys" not in ing.diagnostics


# ── the run log, the saved result and the report's provenance table ──────────────────────────────────────

def test_the_stage_says_each_unread_key_and_a_whole_file_declaration_and_nothing_else(tmp_path):
    from pipeline.stages.wellness import _bloodwork_declaration_notes, _bloodwork_declaration_result
    plain = BI.ingest_bloodwork(_write(tmp_path, PANEL, "a.json"))
    assert _bloodwork_declaration_notes(plain) == [] and _bloodwork_declaration_result(plain) == {}
    odd = BI.ingest_bloodwork(_write(tmp_path, {**PANEL, "_note": "x", "_synthetic_test_inputs": "crp"}, "b.json"))
    lines = _bloodwork_declaration_notes(odd)
    assert lines == ["  WARNING: the bloodwork file has _note, which this program does not read; it changed nothing",
                     "  WARNING: the bloodwork file has _synthetic_test_inputs (a str; a list of marker ids or true is read), which this program does not read; it changed nothing"]
    assert _bloodwork_declaration_result(odd) == {"unread_keys": ["_note", "_synthetic_test_inputs (a str; a list of marker ids or true is read)"]}
    whole = BI.ingest_bloodwork(_write(tmp_path, {**PANEL, "_synthetic": REHEARSAL_SENTENCE}, "c.json"))
    (line,) = _bloodwork_declaration_notes(whole)
    assert "declared synthetic as a whole" in line and "none of its values is read as measured" in line
    assert set(_bloodwork_declaration_result(whole)) == {"declared_synthetic"}


def test_the_provenance_table_gets_a_row_only_when_the_labs_file_has_something_to_say():
    base = dict(version_label="GenomeLens test", dna_filename="g.vcf.gz", genome_build="grch37")
    plain = prov_page.build_provenance_html({}, **base)
    assert prov_page.build_provenance_html({}, **base, bloodwork_notes=()) == plain            # byte-identical with no note
    assert "bloodwork file" not in plain.lower()
    assert prov_page.bloodwork_provenance_notes(None) == () and prov_page.bloodwork_provenance_notes({}) == ()
    notes = prov_page.bloodwork_provenance_notes({"unread_keys": ["_note", "_n"], "declared_synthetic": "_synthetic_test_inputs is true"})
    assert notes == ("declared synthetic as a whole (_synthetic_test_inputs is true): none of its values is read as measured",
                     "keys the program does not read, which changed nothing: _note, _n")
    page = prov_page.build_provenance_html({}, **base, bloodwork_notes=notes)
    assert "<th scope='row'>The bloodwork file</th>" in page and "_note, _n" in page
    assert page.index("The input") < page.index("The bloodwork file") < page.index("ClinVar")   # after the input, before the reference data
    assert "<script" not in prov_page.build_provenance_html({}, **base, bloodwork_notes=("<script>x</script>",))   # escaped


def test_the_result_contract_names_the_two_keys():
    from wellness.contracts import BloodworkResult
    assert {"unread_keys", "declared_synthetic"} <= set(BloodworkResult.__annotations__)

HISTORY = {"sex": "M", "age": 41, "history": [{"date": "2024-02-10", "ldl": 165, "hdl": 38, "hba1c": 6.0, "crp": 4.0, "albumin": 4.0, "creatinine": 1.0, "fasting_glucose": 100,
                                                "mcv": 90, "rdw": 13.5, "alp": 70, "wbc": 6.0, "lymphocyte_pct": 30.0},
                                               {"date": "2025-03-01", "ldl": 105, "hdl": 52, "hba1c": 5.3, "crp": 0.9, "albumin": 4.1, "creatinine": 1.0, "fasting_glucose": 94,
                                                "mcv": 89, "rdw": 13.1, "alp": 72, "wbc": 5.9, "lymphocyte_pct": 30.0}]}


def test_a_history_file_declared_synthetic_has_no_longitudinal_view(tmp_path):
    """The trajectory charts every dated entry as a laboratory result, so a file declared synthetic as a whole does not get one (the control: the same file without the declaration does)."""
    control = compare_bloodwork(_write(tmp_path, HISTORY, "control.json"), None, snps_df=None, meta={"sex": "M", "age": 41.0})
    assert control["clinical"].get("trajectory"), "the control must have a trajectory, or this test says nothing"
    for decl in ({"_synthetic_test_inputs": True}, {"_synthetic": REHEARSAL_SENTENCE}):
        r = compare_bloodwork(_write(tmp_path, {**HISTORY, **decl}, "declared.json"), None, snps_df=None, meta={"sex": "M", "age": 41.0})
        assert not r["clinical"].get("trajectory")
        assert r["n_labs_supplied"] == 0


def test_a_history_file_declared_synthetic_is_read_as_synthetic_by_the_ingest_too(tmp_path):
    ing = BI.ingest_bloodwork(_write(tmp_path, {**HISTORY, "_synthetic_test_inputs": True}))
    assert ing.n_measured == 0 and ing.n_synthetic == len(ing.markers) > 0 and ing.labs() == {}
