# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Routes 20 to 22, the D11 prototypes: the FHIR bundle self-check, the draft cascade letter, and the worked
cost-effectiveness example. Synthetic inputs only."""
from __future__ import annotations

import copy
import io
import json
import tarfile

import pytest

from tools.research import cascade_letter as CL
from tools.research import fhir_bundle_check as FB
from tools.research import heor_worked_example as HW

# ── route 20: the FHIR bundle self-check ─────────────────────────────────────

GOOD_ID = "0f8fad5b-d9cb-469f-a165-70867728950e"
OBS_ID = "7c9e6679-7425-40de-944b-e07fc1f90ae7"


def _bundle() -> dict:
    return {"resourceType": "Bundle", "type": "collection", "entry": [
        {"fullUrl": f"urn:uuid:{GOOD_ID}", "resource": {"resourceType": "Patient", "id": GOOD_ID, "gender": "unknown"}},
        {"fullUrl": f"urn:uuid:{OBS_ID}", "resource": {
            "resourceType": "Observation", "id": OBS_ID, "status": "final", "code": {"text": "genotype"},
            "subject": {"reference": f"urn:uuid:{GOOD_ID}"}}}]}


def test_a_well_formed_bundle_has_no_failure():
    assert [f for f in FB.check(_bundle()) if f["level"] == "fail"] == []


@pytest.mark.parametrize("break_it, expect", [
    (lambda b: b["entry"][0].update(fullUrl="urn:uuid:patient-1"), "not a hyphenated UUID"),
    (lambda b: b["entry"][1]["resource"].update(subject={"reference": "Patient/nobody"}), "names no resource"),
    (lambda b: b["entry"][1]["resource"].pop("status"), "status is required"),
    (lambda b: b.update(meta={"profile": ["http://example.org/StructureDefinition/diagnosticreport-x"]}),
     "named for DiagnosticReport"),
    (lambda b: b["entry"][0]["resource"].pop("id"), "no resource with a resourceType and an id"),
])
def test_each_fhir_r4_defect_is_a_failure(break_it, expect):
    b = copy.deepcopy(_bundle())
    break_it(b)
    fails = [f["what"] for f in FB.check(b) if f["level"] == "fail"]
    assert any(expect in w for w in fails), fails


def test_each_reference_is_counted_and_reported_once():
    b = copy.deepcopy(_bundle())
    b["entry"][1]["resource"]["subject"] = {"reference": f"Patient/{GOOD_ID}"}
    b["entry"][1]["resource"]["performer"] = [{"reference": "Practitioner/nobody"}]
    found = FB.check(b)
    assert sum("names no resource" in f["what"] for f in found) == 1
    assert any(f["what"].startswith("2 relative reference(s)") for f in found)


def test_what_could_identify_someone_is_reported():
    b = copy.deepcopy(_bundle())
    b["entry"][0]["resource"]["name"] = [{"text": "Someone"}]
    b["entry"][1]["resource"]["note"] = [{"text": "from file my-genome-file.vcf"}]
    notes = [f["what"] for f in FB.check(b, file_label="my-genome-file") if f["level"] == "note"]
    assert any("can identify a person" in n for n in notes) and any("file's label" in n for n in notes)


def test_the_engines_own_export_can_be_checked_and_has_nothing_to_report():
    """Runs on a bundle `core.fhir_export` builds from a synthetic APOE genotype. The earlier export failed five of these checks
    (malformed `urn:uuid` addresses, a DiagnosticReport profile on the Bundle) and noted the input's label inside the bundle and a
    Provenance that called every input a consumer chip on GRCh37; D26 (ledger E-259) fixed each, and a bundle that clears the checker
    is still not conformance (`tests/unit/test_fhir_export_claims.py` holds the export to what can be checked)."""
    from core.fhir_export import build_fhir_bundle
    bundle = build_fhir_bundle(apoe_genotype="e3/e4", inferred_sex="male", file_label="synthetic-label")["bundle"]
    assert FB.check(bundle, file_label="synthetic-label", input_build="grch38") == []


# ── route 21: the draft cascade letter ───────────────────────────────────────

FINDING = {"gene": "BRCA1", "condition": "Hereditary breast and ovarian cancer syndrome",
           "significance": "Pathogenic", "stars": 3, "zygosity": "heterozygous",
           "chrom": "17", "pos": 43094464, "ref": "AG", "alt": "A", "sample": "SUBJ-ZK77", "file": "family-file-x9.vcf"}


def test_a_letter_is_drafted_only_from_a_confirmed_pathogenic_finding():
    with pytest.raises(CL.NotReady, match="clinical laboratory"):
        CL.draft(FINDING, confirmed_by_clinical_lab=False)
    for sig in ("Uncertain significance", "Conflicting classifications of pathogenicity", "Likely benign", ""):
        with pytest.raises(CL.NotReady):
            CL.draft({**FINDING, "significance": sig}, confirmed_by_clinical_lab=True)


def test_the_letter_names_what_a_relative_needs_and_nothing_else():
    d = CL.draft(FINDING, confirmed_by_clinical_lab=True)
    letter, summary = d["letter"], d["summary"]
    assert letter.startswith(CL.STAMP) and summary.startswith(CL.STAMP)
    assert "BRCA1" in letter and "Hereditary breast and ovarian cancer syndrome" in letter
    assert "1 in 2" in letter, "BRCA1 is dominant in the engine's curated map"
    for value in ("SUBJ-ZK77", "family-file-x9", "$"):
        assert value not in letter and value not in summary
    assert "first-degree" in summary and "engine's curated map" in summary


def test_an_unknown_inheritance_is_not_guessed():
    d = CL.draft({**FINDING, "gene": "GENEZZ1"}, confirmed_by_clinical_lab=True)
    assert "1 in 2" not in d["letter"] and "genetic counselor can explain how" in d["letter"]
    assert "not determined" in d["summary"]


def test_a_carrier_letter_says_carrier():
    d = CL.draft({**FINDING, "gene": "GENEZZ2", "inheritance": "AR"}, confirmed_by_clinical_lab=True)
    assert "carrier" in d["letter"] and "1 in 2" not in d["letter"]


def test_two_copies_of_a_dominant_variant_get_no_1_in_2():
    d = CL.draft({**FINDING, "zygosity": "homozygous"}, confirmed_by_clinical_lab=True)
    assert "1 in 2" not in d["letter"] and "genetic counselor can explain how" in d["letter"]


def test_several_conditions_leave_the_inheritance_to_the_counselor_and_are_all_listed():
    joined = "Hereditary_breast_ovarian_cancer_syndrome|Fanconi_anemia,_complementation_group_D1|not_provided"
    d = CL.draft({**FINDING, "gene": "BRCA2", "condition": joined}, confirmed_by_clinical_lab=True)
    assert "1 in 2" not in d["letter"] and "more than one condition" in d["letter"]
    assert "Hereditary breast ovarian cancer syndrome; Fanconi anemia, complementation group D1" in d["summary"]
    assert "not provided" not in d["summary"]
    with pytest.raises(CL.NotReady, match="no gene or condition"):
        CL.draft({**FINDING, "condition": "not_provided|Inborn_genetic_diseases"}, confirmed_by_clinical_lab=True)


def test_a_value_that_would_leak_refuses_the_draft():
    with pytest.raises(CL.NotReady, match="must not"):
        CL.draft({**FINDING, "sample": "BRCA1 gene"}, confirmed_by_clinical_lab=True)


# ── route 22: the worked cost-effectiveness example ──────────────────────────

def test_the_worked_example_shows_each_idea_once():
    w = HW.worked(wtp=118_891.36)
    assert w["status"]["Test B"] == "dominated" and w["status"]["Test X"] == "extended-dominated"
    assert w["frontier"] == ["No test", "Test C", "Test D", "Test E"]
    assert [s["icer"] for s in w["steps"]] == [50_000.0, 116_666.67, 600_000.0]
    assert w["optimal"] == "Test D" == w["best_nmb"]


@pytest.mark.parametrize("wtp", [40_000, 100_000, 118_891.36, 1_000_000])
def test_the_frontier_choice_and_the_net_benefit_choice_agree_at_any_threshold(wtp):
    w = HW.worked(wtp=wtp)
    assert w["optimal"] == w["best_nmb"]


def test_the_walkthrough_uses_the_engines_threshold_and_says_the_numbers_are_invented():
    from econ.parameters.params import value
    text = HW.render(HW.worked())
    assert "Invented numbers" in text and f"${float(value('wtp_per_qaly')):,.2f}" in text


# ── route 20: the check against an implementation guide's package ────────────

IG = "http://example.org/ig"
CATEGORY = "http://terminology.hl7.org/CodeSystem/observation-category"


def _profile(pid: str, rtype: str, elements: list[dict], *, kind: str = "resource", snapshot: bool = True) -> dict:
    body = {"element": elements}
    return {"resourceType": "StructureDefinition", "id": pid, "url": f"{IG}/StructureDefinition/{pid}", "type": rtype,
            "kind": kind, "derivation": "constraint", **({"snapshot": body} if snapshot else {"differential": body})}


GENO = _profile("geno", "Observation", [
    {"id": "Observation", "path": "Observation", "min": 0},
    {"id": "Observation.status", "path": "Observation.status", "min": 1},
    {"id": "Observation.category", "path": "Observation.category", "min": 1, "max": "*"},
    {"id": "Observation.category:lab", "path": "Observation.category", "sliceName": "lab", "min": 1, "max": "1"},
    {"id": "Observation.category:lab.coding", "path": "Observation.category.coding", "min": 1, "max": "*",
     "patternCoding": {"system": CATEGORY, "code": "laboratory"}},
    {"id": "Observation.code", "path": "Observation.code", "min": 1,
     "patternCodeableConcept": {"coding": [{"system": "http://loinc.org", "code": "84413-4"}]}},
    {"id": "Observation.value[x]", "path": "Observation.value[x]", "min": 1},
    {"id": "Observation.component", "path": "Observation.component", "min": 0},
    {"id": "Observation.component.code", "path": "Observation.component.code", "min": 1}])
EXT = _profile("ext", "Extension", [{"id": "Extension", "path": "Extension", "min": 0}], kind="complex-type")
CODES = {"resourceType": "CodeSystem", "id": "cs1", "url": f"{IG}/CodeSystem/cs1", "content": "complete",
         "concept": [{"code": "A"}, {"code": "B", "concept": [{"code": "C"}]}]}


def _sub(tmp_path, name: str):
    folder = tmp_path / name
    folder.mkdir()
    return folder


def _package(tmp_path, profiles=(GENO, EXT), systems=(CODES,), extra: dict | None = None):
    path = tmp_path / "package.tgz"
    with tarfile.open(path, "w:gz") as tf:
        def add(name: str, doc: dict) -> None:
            data = json.dumps(doc).encode()
            info = tarfile.TarInfo(name)
            info.size = len(data)
            tf.addfile(info, io.BytesIO(data))
        add("package/package.json", {"name": "example.ig", "version": "1.0.0"})
        for sd in profiles:
            add(f"package/StructureDefinition-{sd['id']}.json", sd)
        for cs in systems:
            add(f"package/CodeSystem-{cs['id']}.json", cs)
        for name, doc in (extra or {}).items():
            add(name, doc)
    return FB.load_package(path)


def _conformant(**over) -> dict:
    res = {"resourceType": "Observation", "id": "o1", "meta": {"profile": [f"{IG}/StructureDefinition/geno"]},
           "status": "final", "category": [{"coding": [{"system": CATEGORY, "code": "laboratory"}]}],
           "code": {"coding": [{"system": "http://loinc.org", "code": "84413-4"},
                               {"system": "http://loinc.org", "code": "99999-9"}]},
           "valueCodeableConcept": {"text": "x"}}
    res.update(over)
    return res


def _in_bundle(res: dict) -> dict:
    return {"resourceType": "Bundle", "type": "collection", "entry": [{"fullUrl": "urn:uuid:" + GOOD_ID, "resource": res}]}


def _fails(res: dict, pkg: dict) -> list[str]:
    return [f["what"] for f in FB.check_profiles(_in_bundle(res), [pkg]) if f["level"] == "fail"]


def test_a_package_is_read_as_data_and_nothing_is_extracted(tmp_path, monkeypatch):
    pkg = _package(tmp_path, extra={"package/../escape.json": {"url": "x"}, "package/other/StructureDefinition-x.json":
                                    {"url": "y"}, "package/example/Observation-o.json": {"resourceType": "Observation"}})
    assert (pkg["name"], pkg["version"]) == ("example.ig", "1.0.0")
    assert set(pkg["profiles"]) == {GENO["url"], EXT["url"]} and set(pkg["code_systems"]) == {CODES["url"]}
    assert [p.name for p in tmp_path.iterdir()] == ["package.tgz"], "nothing was written beside the archive"
    monkeypatch.setattr(FB, "MAX_MEMBER_BYTES", 100)
    assert _package(_sub(tmp_path, "again"))["skipped"] == 3, "a member over the cap is skipped and counted"


def test_a_conformant_resource_has_no_profile_failure():
    pkg = {"name": "n", "version": "1.0.0", "profiles": {GENO["url"]: GENO}, "code_systems": {}, "skipped": 0}
    assert _fails(_conformant(), pkg) == []
    found = FB.check_profiles(_in_bundle(_conformant()), [pkg])
    assert [f["level"] for f in found] == ["note"] and "2 elements below the top level" in found[0]["what"]


@pytest.mark.parametrize("change, expect", [
    ({"status": None}, "status has a minimum of 1"),
    ({"category": None}, "category has a minimum of 1"),
    ({"category": [{"coding": [{"system": CATEGORY, "code": "imaging"}]}]}, "needs 1 item(s) for the slice lab"),
    ({"code": {"coding": [{"system": "http://loinc.org", "code": "00000-0"}]}}, "does not carry what the profile geno"),
    ({"valueCodeableConcept": None}, "value[x] has a minimum of 1"),
    ({"meta": {"profile": [f"{IG}/StructureDefinition/nope"]}}, "which no loaded package defines; the packages "
                                                                   "define these profiles of Observation: geno"),
    ({"meta": {"profile": [f"{IG}/StructureDefinition/ext"]}}, "defines as an Extension profile, not a profile of "
                                                                 "Observation"),
    ({"meta": {"profile": [f"{IG}/StructureDefinition/geno|9.9.9"]}}, "at version 9.9.9"),
])
def test_each_profile_defect_is_a_failure(change, expect, tmp_path):
    pkg = _package(tmp_path)
    res = _conformant()
    for key, value in change.items():
        if value is None:
            res.pop(key)
        else:
            res[key] = value
    assert any(expect in w for w in _fails(res, pkg)), _fails(res, pkg)


def test_a_choice_element_is_found_under_whichever_type_is_present(tmp_path):
    pkg = _package(tmp_path)
    res = _conformant()
    del res["valueCodeableConcept"]
    res["valueString"] = "hom"
    assert _fails(res, pkg) == []


def test_a_code_must_be_in_a_complete_code_system_and_only_a_complete_one(tmp_path):
    pkg = _package(tmp_path)
    ok = _conformant(note=[{"text": "x"}], interpretation=[{"coding": [{"system": CODES["url"], "code": "C"}]}])
    assert _fails(ok, pkg) == [], "a nested concept counts"
    bad = _conformant(interpretation=[{"coding": [{"system": CODES["url"], "code": "Z"}]}])
    assert any("code 'Z' is not defined by" in w and "complete code system of 3 codes" in w for w in _fails(bad, pkg))
    fragment = _package(_sub(tmp_path, "f"), systems=({**CODES, "content": "fragment"},))
    assert not any("code 'Z'" in w for w in _fails(bad, fragment)), "a fragment lists only some of the codes"


def test_a_code_failure_is_reported_once_not_again_for_the_bundle(tmp_path):
    pkg = _package(tmp_path)
    bad = _conformant(interpretation=[{"coding": [{"system": CODES["url"], "code": "Z"}]}])
    assert sum("code 'Z'" in w for w in _fails(bad, pkg)) == 1


def test_a_profile_without_a_snapshot_is_reported_and_not_guessed_at(tmp_path):
    pkg = _package(tmp_path, profiles=(_profile("geno", "Observation", [], snapshot=False),))
    found = FB.check_profiles(_in_bundle(_conformant()), [pkg])
    assert [f["level"] for f in found] == ["note"] and "no snapshot" in found[0]["what"]


def test_pattern_semantics_follow_fhir():
    assert FB._matches({"coding": [{"code": "a"}]}, {"coding": [{"code": "b"}, {"code": "a", "display": "A"}]})
    assert not FB._matches({"coding": [{"code": "a"}]}, {"coding": [{"code": "b"}]})
    assert FB._matches({"coding": {"code": "a"}}, {"coding": [{"code": "b"}, {"code": "a"}]}), "a repeating element"
    assert FB._matches([{"code": "a"}, {"code": "b"}], [{"code": "b"}, {"code": "a"}]), "any order"
    assert not FB._matches([{"code": "a"}, {"code": "b"}], [{"code": "a"}])


def test_the_command_names_the_package_and_what_it_does_not_check(tmp_path, capsys):
    _package(tmp_path)                                   # writes package.tgz
    bad = tmp_path / "bundle.json"
    bad.write_text(json.dumps(_in_bundle(_conformant(status=None))))
    assert FB.main([str(bad), "--package", str(tmp_path / "package.tgz")]) == 1
    out = capsys.readouterr().out
    assert "status has a minimum of 1" in out and "Checked against example.ig 1.0.0" in out
    assert "A pass is not conformance" in out
    good = tmp_path / "good.json"
    good.write_text(json.dumps(_in_bundle(_conformant())))
    assert FB.main([str(good)]) == 0
    assert "was not checked (no --package given)" in capsys.readouterr().out
