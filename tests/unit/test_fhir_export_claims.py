# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The FHIR export says only what it can support (D26, 2026-11-26, ledger E-259, route 20's first milestone).

The earlier export, checked against the HL7 Clinical Genomics guide's package by `tools/research/fhir_bundle_check.py --package`, failed 15 checks: seven profile or code claims the guide does not support,
malformed `urn:uuid` addresses, a DiagnosticReport profile on the Bundle, a Provenance that called every input a consumer chip on GRCh37, and the input file's name inside the bundle. LOINC's own server then
showed three more wrong codes (APOE 48006-2 and the activity score 82120-4 do not exist; HLA 81244-6 is a document section) and "Homozygous" written for every variant call whatever its dosage.

These tests hold the corrected export to what can be checked here: no profile is claimed, every address and reference resolves, no code is written that `data/fhir_export_loinc.tsv` (LOINC 2.83, each code looked up) does not
hold with its official name, an allelic state follows the dosage, the input's name and assay are not in the bundle, and no FHIR element is empty. The checker's pass is not conformance, and the export does not claim it.
"""
from __future__ import annotations

import html
import inspect
import json
import re

import pytest

from core import data_licence
from core import fhir_export as fx
from tools.research import fhir_bundle_check as FB

PGX = {
    "per_gene": {
        "CYP2D6": {"phenotype": "Intermediate Metabolizer", "phenotype_code": "IM", "activity_score": 1.25, "callable_variants": 3, "cpic_guideline": "CPIC v2024.1", "is_binary": False,
                   "variant_calls": [{"rsid": "rs1065852", "called": True, "dosage": 1, "genotype": "GA"},
                                     {"rsid": "rs3892097", "called": True, "dosage": 0, "genotype": "CC"},
                                     {"rsid": "rs5030655", "called": True, "dosage": 2, "genotype": "TT"},
                                     {"rsid": "rs16947", "called": False, "dosage": 0, "genotype": "--"}]},
        "TPMT": {"phenotype": "Normal Metabolizer", "activity_score": 2.0, "callable_variants": 1, "is_binary": False,
                 "variant_calls": [{"rsid": "rs1800462", "called": True, "dosage": 0, "genotype": "CC"}]},
        "SLCO1B1": {"phenotype": "Normal function", "callable_variants": 1, "is_binary": True, "variant_calls": []},
    },
    "actionable_findings": [{"gene": "CYP2D6", "phenotype": "Intermediate Metabolizer", "drug": "codeine", "recommendation": "Use alternative analgesic", "guideline": "CPIC v2024.1"}],
}
CARRIER = {"affected": [{"rsid": "rs113993960", "gene": "CFTR", "variant": "F508del", "disease": "Cystic fibrosis", "dosage": 2, "genotype": "DD", "affected_implication": "Two copies."}],
           "carriers": [{"rsid": "rs6025", "gene": "F5", "variant": "Factor V Leiden (R506Q)", "disease": "VTE", "dosage": 1, "genotype": "GA", "carrier_implication": "One copy."}]}
HLA = {"alleles": [{"allele": "HLA-B*57:01", "status": "carrier (heterozygous)", "confidence": "high"},
                   {"allele": "HLA-DQ2.5 (DQA1*05:01 / DQB1*02:01)", "status": "homozygous", "confidence": "moderate"},
                   {"allele": "HLA-C*06:02", "status": "carrier (heterozygous)", "confidence": "low"}]}
LABEL = "Jane_Doe_23andMe_v5.vcf.gz"


@pytest.fixture(scope="module")
def built():
    return fx.build_fhir_bundle(pgx_result=PGX, carrier_result=CARRIER, hla_result=HLA, apoe_genotype="ε3/ε4", inferred_sex="female", file_label=LABEL)


@pytest.fixture(scope="module")
def bundle(built):
    return built["bundle"]


def _resources(bundle):
    return [e["resource"] for e in bundle["entry"]]


def _walk(node):
    """Every dict and list in a JSON tree, the node first."""
    yield node
    for child in (node.values() if isinstance(node, dict) else node if isinstance(node, list) else ()):
        yield from _walk(child)


def _codings(bundle, system="http://loinc.org"):
    return [c for n in _walk(bundle) if isinstance(n, dict) for c in (n.get("coding") or []) if c.get("system") == system]


# ── what the bundle does not claim ───────────────────────────────────────────

def test_no_resource_and_not_the_bundle_declares_a_profile_and_the_bundle_carries_no_tag(bundle):
    assert set(bundle["meta"]) == {"lastUpdated"}
    for r in _resources(bundle):
        assert "profile" not in r.get("meta", {}), r["resourceType"]
    assert "profile" not in json.dumps(bundle).lower().replace("provenance", ""), "no profile url is written anywhere"
    assert "genomics-reporting/StructureDefinition" not in json.dumps(bundle)


def test_the_bundle_does_not_name_the_input_file_and_does_not_describe_the_input(built, bundle):
    text = json.dumps(bundle).lower()
    for part in ("jane", "doe", "23andme", ".vcf", "v5"):
        assert part not in text, part
    for claim in ("consumer", "chip", "grch37", "hg19", "snp array"):
        assert claim not in text, claim
    assert built["summary"]["file_label"] == LABEL, "the caller still gets its own label back for its log"
    assert built["summary"]["profile_conformance"] == "not claimed"


def test_the_checker_finds_nothing_to_report_in_the_bundle(bundle):
    assert FB.check(bundle, file_label=LABEL, input_build="grch38") == []


# ── addresses and references ─────────────────────────────────────────────────

def test_every_full_url_is_a_hyphenated_uuid_and_every_reference_names_an_entry(bundle):
    urls = [e["fullUrl"] for e in bundle["entry"]]
    assert len(set(urls)) == len(urls)
    for url in urls:
        assert re.fullmatch(r"urn:uuid:[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}", url), url
    for e in bundle["entry"]:
        if e["resource"]["resourceType"] != "Patient":
            assert e["fullUrl"] == f"urn:uuid:{e['resource']['id']}"
    refs = [n["reference"] for n in _walk(bundle) if isinstance(n, dict) and "reference" in n]
    assert refs and all(r in urls for r in refs), [r for r in refs if r not in urls]


def test_the_report_lists_every_observation_once_and_the_provenance_every_other_entry(bundle):
    by_url = {e["fullUrl"]: e["resource"] for e in bundle["entry"]}
    report = next(r for r in by_url.values() if r["resourceType"] == "DiagnosticReport")
    observations = [u for u, r in by_url.items() if r["resourceType"] == "Observation"]
    assert sorted(x["reference"] for x in report["result"]) == sorted(observations)
    prov = next(r for r in by_url.values() if r["resourceType"] == "Provenance")
    assert sorted(x["reference"] for x in prov["target"]) == sorted(u for u, r in by_url.items() if r["resourceType"] != "Provenance")


# ── codes ────────────────────────────────────────────────────────────────────

def test_every_loinc_coding_is_in_the_table_with_loinc_names_unchanged(bundle):
    table = fx.loinc_table()
    codings = _codings(bundle)
    assert len(codings) > 20
    for c in codings:
        assert c["code"] in table, c
        assert c["display"] == table[c["code"]]["long_common_name"], c


def test_every_code_the_module_can_write_is_in_the_table_and_active_or_the_guides_own_trial_code():
    table = fx.loinc_table()
    written = set(re.findall(r'_loinc\("([^"]+)"\)', inspect.getsource(fx)))
    written |= set(fx._ACTIVITY_SCORE_CODE.values()) | set(fx._ZYGOSITY_ANSWER.values()) | set(fx._HLA_PRESENCE.values()) | set(fx._APOE_ANSWER.values())
    assert written <= set(table), sorted(written - set(table))
    assert set(table) == written, "the table holds exactly the codes the module writes: " + str(sorted(set(table) - written))
    status = {c: r["status"] for c, r in table.items() if r["kind"] == "test"}
    assert {c for c, s in status.items() if s == "TRIAL"} == {"84413-4", "81247-9", "81252-9"}, "the three the HL7 guide itself uses"
    assert all(s in ("ACTIVE", "TRIAL") for s in status.values()) and {r["loinc_version"] for r in table.values()} == {"2.83"}


def test_the_codes_the_earlier_export_wrote_wrongly_are_not_in_the_table_and_a_missing_code_cannot_be_written(bundle):
    for wrong in ("48006-2", "82120-4", "81244-6", "LA6704-6"):
        assert wrong not in fx.loinc_table() and wrong not in json.dumps(bundle), wrong
        with pytest.raises(KeyError):
            fx._loinc(wrong)


def test_the_category_carries_the_genetics_section_of_the_right_code_system(bundle):
    observations = [r for r in _resources(bundle) if r["resourceType"] == "Observation"]
    for r in observations:
        systems = {c["system"] for cat in r["category"] for c in cat["coding"]}
        assert "http://terminology.hl7.org/CodeSystem/observation-category" in systems
        if r["code"].get("coding", [{}])[0].get("code") != "51963-7":           # the drug recommendation is a laboratory result, not a genetics section
            assert ("http://terminology.hl7.org/CodeSystem/v2-0074", "GE") in {(c["system"], c["code"]) for cat in r["category"] for c in cat["coding"]}
    assert "tbd-codes-cs" not in json.dumps(bundle)


# ── what each Observation says ───────────────────────────────────────────────

def _allelic_states(bundle):
    """(rsID or variant, value coding codes, value text) of every allelic-state component of the pharmacogenomic and carrier Observations."""
    out = []
    for r in _resources(bundle):
        for comp in r.get("component", []):
            if comp["code"].get("coding", [{}])[0].get("code") == "53034-5":
                value = comp["valueCodeableConcept"]
                out.append((comp["code"].get("text", ""), [c["code"] for c in value.get("coding", [])], value["text"]))
    return out


def test_an_allelic_state_follows_the_number_of_copies_of_the_variant_allele(bundle):
    states = {text.split()[0]: (codes, value) for text, codes, value in _allelic_states(bundle) if text}
    assert states["rs1065852"][0] == ["LA6706-1"], "one copy is Heterozygous; the earlier export wrote Homozygous for it"
    assert states["rs5030655"][0] == ["LA6705-3"]
    assert states["rs3892097"][0] == [] and "no copy of the variant allele" in states["rs3892097"][1], "no copy has no LOINC answer, so it is text and never LA6705-3"
    assert all("LA6704-6" not in codes for _t, codes, _v in _allelic_states(bundle))
    carrier_codes = sorted(codes[0] for t, codes, _v in _allelic_states(bundle) if not t)
    assert carrier_codes == ["LA6705-3", "LA6706-1"], "the carrier Observations: two copies and one copy"


def test_a_fraction_of_a_copy_or_a_missing_count_is_text_only():
    for dosage in (0.5, None, "two", float("nan")):
        state = fx._allelic_state(dosage, "GA")
        assert "coding" not in state and state["text"], dosage
    assert fx._allelic_state(1.0, "GA")["coding"][0]["code"] == "LA6706-1", "a whole number held as a float is read as the number"


@pytest.mark.parametrize("written,code", [("ε3/ε4", "LA21359-7"), ("e3/e4", "LA21359-7"), ("E4/E3", "LA21359-7"), ("3/4", "LA21359-7"), ("ε2/ε2", "LA21356-3"),
                                          ("ε2/ε3", "LA21357-1"), ("ε2/ε4", "LA21361-3"), ("ε3/ε3", "LA21358-9"), ("ε4/ε4", "LA21360-5"), ("ε1/ε2", None), ("unknown", None), ("", None)])
def test_an_apoe_genotype_is_a_loinc_answer_when_it_is_one_of_the_six_and_text_only_otherwise(written, code):
    obs = fx._apoe_observation("urn:uuid:x", written)
    value = obs["valueCodeableConcept"]
    assert obs["code"]["coding"][0]["code"] == "21619-2"
    assert [c["code"] for c in value.get("coding", [])] == ([code] if code else [])
    assert value["text"] == (written or "not reported")


def test_an_hla_allele_has_its_own_loinc_code_or_text_and_never_a_neighbors(bundle):
    from pgx.hla import HLA_TAGS
    engine = {t["allele"] for t in HLA_TAGS}
    assert engine == set(fx._HLA_PRESENCE) | set(fx._HLA_WITHOUT_CODE), "every allele the HLA module reports is decided: a code, or text on purpose"
    assert not set(fx._HLA_PRESENCE) & set(fx._HLA_WITHOUT_CODE)
    hla = {r["code"]["text"]: r for r in _resources(bundle) if r["resourceType"] == "Observation" and "HLA" in r["code"].get("text", "")}
    assert [c["code"] for c in hla["HLA-B*57:01 (tag-SNP imputed)"]["code"]["coding"]] == ["50956-2"]
    for allele in ("HLA-DQ2.5 (DQA1*05:01 / DQB1*02:01)", "HLA-C*06:02"):
        assert "coding" not in hla[f"{allele} (tag-SNP imputed)"]["code"]
    assert not any("HLA HLA" in r["code"].get("text", "") for r in hla.values()), "the allele's own name already says HLA"


def test_the_activity_score_has_a_gene_specific_loinc_code_or_text_only(bundle):
    scores = {}
    for r in _resources(bundle):
        for comp in r.get("component", []):
            if "valueQuantity" in comp:
                scores[comp["code"]["text"]] = [c["code"] for c in comp["code"].get("coding", [])]
    assert scores == {"CYP2D6 CPIC activity score": ["104669-7"], "TPMT CPIC activity score": []}, "SLCO1B1 is binary and has no score; TPMT has no LOINC code"


def test_the_phenotype_is_text_and_not_a_code_of_a_system_nobody_publishes(bundle):
    cyp = next(r for r in _resources(bundle) if r["resourceType"] == "Observation" and r["code"].get("text", "").startswith("CYP2D6 phenotype"))
    assert cyp["valueCodeableConcept"] == {"text": "Intermediate Metabolizer"}
    assert "cpicpgx.org/lookup" not in json.dumps(bundle)
    assert "http://www.ncbi.nlm.nih.gov/snp" not in json.dumps(bundle) and "http://www.ncbi.nlm.nih.gov/projects/SNP" in json.dumps(bundle), "the dbSNP system the HL7 guide itself uses"


# ── the words ────────────────────────────────────────────────────────────────

def test_the_scope_statement_and_the_loinc_notice_are_in_the_reports_narrative_and_the_provenance_has_no_free_text_policy(bundle):
    report = next(r for r in _resources(bundle) if r["resourceType"] == "DiagnosticReport")
    div = html.unescape(report["text"]["div"])
    assert report["text"]["status"] == "generated" and div.startswith('<div xmlns="http://www.w3.org/1999/xhtml">')
    assert fx.SCOPE_STATEMENT in div and "clinically actionable" in fx.SCOPE_STATEMENT and "excluded" in fx.SCOPE_STATEMENT
    assert fx.loinc_notice() in div and fx.loinc_notice().startswith("This material contains content from LOINC")
    prov = next(r for r in _resources(bundle) if r["resourceType"] == "Provenance")
    assert "policy" not in prov, "Provenance.policy is a URI in FHIR R4, not a sentence"


def test_no_element_of_the_bundle_is_empty(bundle):
    for node in _walk(bundle):
        if isinstance(node, dict):
            for k, v in node.items():
                assert v not in ("", [], {}, None), (k, v)
        elif isinstance(node, list):
            assert node, "an empty array"


def test_a_gene_with_a_call_but_no_components_or_phenotype_still_gives_a_valid_observation():
    out = fx.build_fhir_bundle(pgx_result={"per_gene": {"CYP2C9": {"callable_variants": 1, "is_binary": True, "variant_calls": []}}})["bundle"]
    obs = next(r for r in _resources(out) if r["resourceType"] == "Observation")
    assert "component" not in obs and obs["valueCodeableConcept"] == {"text": "not reported"}
    assert FB.check(out) == []


# ── the table and its license ────────────────────────────────────────────────

def test_the_table_is_registered_with_the_license_conditions_and_the_files_it_names_exist():
    asset = data_licence.ASSETS["fhir_export_loinc"]
    assert asset.commercial_use is data_licence.CommercialUse.PERMITTED_WITH_ATTRIBUTION and asset.runtime_loaded and asset.version.startswith("LOINC 2.83")
    assert set(asset.bundle_paths) == {"data/fhir_export_loinc.tsv", "data/LOINC_short_license.txt"}
    assert fx.LOINC_TABLE.exists() and fx.LOINC_NOTICE_PATH.exists()
    assert "loinc_notice" in asset.attribution and "loinc.org/kb/license" in asset.licence
    assert data_licence.usable("fhir_export_loinc", commercial=True)[0] is True


def test_the_tables_rows_are_whole_and_unique():
    rows = list(fx.loinc_table().values())
    assert len(rows) == 33 and len({r["loinc_num"] for r in rows}) == 33
    for r in rows:
        assert r["long_common_name"] and r["kind"] in ("test", "answer") and r["used_for"], r["loinc_num"]
        assert (r["kind"] == "test") == bool(r["status"]), r["loinc_num"]
