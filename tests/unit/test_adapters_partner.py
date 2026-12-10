# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The partner records of one run (Phase 9, batch B5): `econ/adapters/partner.py`, through `econ/audit/cohort_pilot.py`.

Owner, Phase 9: every run writes `partner_export.json` (the `genomelens_partner_v1` contract) and `partner_summary.html` beside its
reports, never inside them, and GRCh37 must work: the pilot is widened to take the run's own build-aware PGx result (`per_gene=`)
instead of re-calling a GRCh37 genome on GRCh38 positions, which gives wrong calls with no error. What is pinned here:

- GRCh37: on the committed synthetic chip (a GRCh37 array, `data/test_genome.txt`, not a person) the per-gene result
  `partner.build` hands the pilot is the run's own `pgx_result` (checked in memory: it never reaches the file), the export's
  callability and decisions follow from it, `analyze_pgx` never runs again, and stage 21 to stage 26 writes the files;
- GRCh38: each GRCh38 genome of the synthetic cohort gives the same record through its own result as through the old path, and the
  old path still refuses a GRCh37 genome;
- the export: it validates, holds no genotype, rsID, file name or per-gene call (no phenotype code, label or diplotype), carries a
  generic study id and the run's own caller, keeps each decision's expected value and conditional payoff apart, and is in 2026
  dollars;
- CYP2D6's structure: read from the run's own result, so a read-based call is reported resolved (2026-11-22);
- the contract (2026-11-22): one name and version (`genomelens_partner_v1`; records say `genomelens_partner_v1.1`, which
  requires `price_basis` (project: "Keep price_basis"), and version 1.0, either spelling, still reads), and each version's JSON
  Schema, which gives the same answer as `partner_export.validate` on every kind of record the engine writes and on each edit
  of one;
- the summary: gated to the genes this run read, a PGx gene only where this run's own call puts a decision in play, so it never
  books a value the export does not list; every zero says what kind of zero it is;
- isolation, the stage-26 writer, and the privacy rules (`.gitignore`, `tools/dev/privacy_guard.py`) for both files.

Synthetic inputs only.
"""
from __future__ import annotations

import contextlib
import copy
import io
import json
import re
import subprocess
from pathlib import Path
from types import SimpleNamespace

import pandas as pd
import pytest

from econ.adapters import partner
from econ.adapters import registry as R
from econ.adapters.facts import callable_genes, facts_from_run
from econ.adapters.rows import COMPUTED, NOT_COMPUTED, PartnerArtifacts, price_year
from econ.audit import cohort_pilot as cp
from econ.partner import partner_export as px
from pgx.core import GENES, analyze_pgx

ROOT = Path(__file__).resolve().parents[2]
_RSID = re.compile(r"\brs\d{3,}\b")


def _call(code: str, label: str, typed: int = 2, total: int = 2) -> dict:
    return {"phenotype_code": code, "phenotype": label, "callable_variants": typed, "total_variants": total}


IM = _call("IM", "Intermediate Metabolizer (IM)")
NM = _call("NM", "Normal Metabolizer (NM)")
PM = _call("PM", "Poor Metabolizer (PM)")
UNTYPED = _call("IND", "Indeterminate — no defining variants typed", typed=0)


@pytest.fixture(scope="module")
def chip():
    """The committed synthetic chip and the production PGx result on it (GRCh37; an existing fixture, not a person)."""
    with contextlib.redirect_stdout(io.StringIO()):
        from analyze import parse_dna_file
        df = parse_dna_file(str(ROOT / "data" / "test_genome.txt"))
        pgx = analyze_pgx(df)
    return df, pgx


def _chip_facts(df, pgx, **kw):
    base = dict(build=df.attrs.get("build"), input_type="chip", pgx_per_gene=pgx["per_gene"], sex="female",
                available_genes=callable_genes(pgx["per_gene"], ()), snps_df=df)
    return facts_from_run(**{**base, **kw})


def _facts(per_gene, **kw):
    base = dict(build="grch38", input_type="chip", pgx_per_gene=per_gene, sex="female", available_genes=set(per_gene))
    return facts_from_run(**{**base, **kw})


def _no_rerun(monkeypatch):
    def boom(*_a, **_k):
        raise AssertionError("analyze_pgx ran again inside the partner records")
    monkeypatch.setattr("pgx.core.analyze_pgx", boom)


def _spy_pilot(monkeypatch) -> list:
    """The per-gene result each `partner.build` hands `cohort_pilot.analyze_genome`, recorded in memory (it is never written)."""
    seen: list = []
    real = cp.analyze_genome

    def spy(spec, snps_df, **kw):
        seen.append(kw.get("per_gene"))
        return real(spec, snps_df, **kw)
    monkeypatch.setattr(cp, "analyze_genome", spy)
    return seen


def _strings_and_keys(o, keys: set, values: list) -> None:
    if isinstance(o, dict):
        keys.update(o)
        for v in o.values():
            _strings_and_keys(v, keys, values)
    elif isinstance(o, list):
        for v in o:
            _strings_and_keys(v, keys, values)
    elif isinstance(o, str):
        values.append(o)


#: every phenotype code the PGx stage can emit
_CODES = {b[2] for g in GENES.values() for b in g.get("phenotype_bins", ())} | {"IND", "POS", "NEG"}


# ── GRCh37: the run's own result, never a re-call ─────────────────────────────────────────────────────────────────────────

def test_the_synthetic_chip_is_grch37_and_the_old_path_would_refuse_it(chip):
    df, _ = chip
    assert df.attrs["build"] == "grch37"                                    # anti-vacuity: the fixture is the GRCh37 case
    spec = partner.RunSpec(study_id=partner.STUDY_ID, source_type="array", genome_build="GRCh37")
    old = cp.analyze_genome(spec, df)
    assert old.status == cp.FAILED and "unsupported genome build GRCh37" in old.reason


def test_a_grch37_export_is_built_from_the_runs_own_calls_and_analyze_pgx_never_runs_again(chip, monkeypatch):
    df, pgx = chip
    _no_rerun(monkeypatch)
    seen = _spy_pilot(monkeypatch)
    pa = partner.build(_chip_facts(df, pgx))
    assert pa.status == COMPUTED and pa.reason == "" and set(pa.modules_used) == set(partner.MODULES)
    assert seen == [pgx["per_gene"]]                       # the run's own result, gene for gene, handed over in memory
    rec = px.validate(json.loads(pa.export_json))
    assert rec["analysis"]["genome_build"] == "GRCh37" and rec["analysis"]["status"] in ("success", "partial")
    assert "pgx_calls" not in rec
    assert {g: v["snp_callable_fraction"] for g, v in rec["callability"]["by_module"].items()} == cp._pgx_callability(pgx["per_gene"])
    from econ.pathways.pgx.pgx_pathways import PATHWAYS_BY_GENE, is_actionable_phenotype
    in_play = {g for g, ps in PATHWAYS_BY_GENE.items() if g in pgx["per_gene"]
               for p in ps if is_actionable_phenotype(p, pgx["per_gene"][g]["phenotype_code"])}
    assert in_play == {"CYP2C19"}                                            # anti-vacuity: the chip is a CYP2C19 IM
    assert {p["decision"].split(" / ")[0] for p in rec["pathways"]} == in_play


def test_stage_21_to_stage_26_writes_the_runs_own_grch37_record(chip, tmp_path, monkeypatch):
    """The stages' own path: stage 21 builds the facts from the run's values and stage 26 writes the files."""
    import argparse

    from pipeline.context import RunContext
    from pipeline.stages import economic_outputs, research_economics
    df, pgx = chip
    args = argparse.Namespace(dna_file=str(ROOT / "data" / "test_genome.txt"), age=None, age_source=None, current_drugs=None,
                              planned_drugs=None, seed=None)
    ctx = RunContext(args)
    ctx.pgx_result, ctx.detected_build, ctx.snps_df, ctx.qc_result = pgx, df.attrs["build"], df, {"inferred_sex": "female"}
    _no_rerun(monkeypatch)
    seen = _spy_pilot(monkeypatch)
    research_economics.run(ctx)
    assert seen == [ctx.pgx_result["per_gene"]]           # what the stage handed the pilot is the run's own result
    logs: list[str] = []
    monkeypatch.setattr(economic_outputs, "log", logs.append)
    economic_outputs._write_partner_files(ctx.partner_artifacts, tmp_path)
    rec = px.validate(json.loads((tmp_path / "partner_export.json").read_text()))
    assert rec["analysis"]["genome_build"] == "GRCh37" and "pgx_calls" not in rec
    assert {g: v["snp_callable_fraction"] for g, v in rec["callability"]["by_module"].items()} == cp._pgx_callability(pgx["per_gene"])
    assert [p["decision"] for p in rec["pathways"]] == ["CYP2C19 / clopidogrel"]
    assert "INTERNAL RENDER" in (tmp_path / "partner_summary.html").read_text()
    assert sorted(p.name for p in tmp_path.iterdir()) == ["partner_export.json", "partner_export_v2.json", "partner_summary.html"]
    assert any("Partner export:" in x for x in logs) and any("Partner summary:" in x for x in logs)


# ── GRCh38: unchanged, through either path ────────────────────────────────────────────────────────────────────────────────

def test_each_grch38_genome_gives_the_same_record_through_its_own_result(monkeypatch):
    from tools.synthetic_cohort import build_cohort
    cohort = [(s, d) for s, d in build_cohort() if s.genome_build == "GRCh38"]
    assert len(cohort) >= 20 and any(s.unsupported_reason for s, _ in build_cohort())
    real = analyze_pgx
    for spec, df in cohort:
        old = cp.analyze_genome(spec, df)
        per_gene = real(df)["per_gene"]
        _no_rerun(monkeypatch)
        new = cp.analyze_genome(spec, df, per_gene=per_gene)
        monkeypatch.undo()
        assert new.per_gene is per_gene and new.status == old.status, spec.study_id
        assert cp.summarize_genome(new) == cp.summarize_genome(old), spec.study_id
        assert px.genome_export(new) == px.genome_export(old), spec.study_id


def test_the_old_path_still_refuses_grch37_and_fails_an_empty_file():
    from tools.synthetic_cohort import build_cohort
    spec, df = next((s, d) for s, d in build_cohort() if s.genome_build == "GRCh37")
    run = cp.analyze_genome(spec, df)
    assert run.status == cp.FAILED and run.reason == spec.unsupported_reason
    empty = cp.analyze_genome(partner.RunSpec("x", "array", "GRCh38"), df.iloc[0:0])
    assert empty.status == cp.FAILED and "no interpretable loci" in empty.reason


def test_a_grch38_run_and_an_unknown_build_are_named_as_they_are():
    assert json.loads(partner.build(_facts({"CYP2C19": IM}, build="grch38")).export_json)["analysis"]["genome_build"] == "GRCh38"
    assert partner.genome_build("hg19") == "GRCh37" and partner.genome_build("mixed") == "unknown" and partner.genome_build(None) == "unknown"
    rec = json.loads(partner.build(_facts({"CYP2C19": IM}, build="mixed")).export_json)
    assert rec["analysis"]["genome_build"] == "unknown" and rec["pathways"]             # the run's own calls still stand


def test_a_run_with_no_pgx_result_is_a_failed_record_with_its_reason():
    pa = partner.build(facts_from_run())
    rec = px.validate(json.loads(pa.export_json))
    assert rec["analysis"]["status"] == "failed" and "no pharmacogenomic result" in rec["analysis"]["status_reason"]
    assert rec["pathways"] == [] and "pgx_calls" not in rec
    assert pa.status == COMPUTED and pa.summary.provenance["run"]["status"] == "failed"


# ── the caller and the study id ───────────────────────────────────────────────────────────────────────────────────────────

def test_the_caller_is_the_runs_own_never_synthetic(monkeypatch):
    import pgx.state as st
    seen: list[str] = []
    real = st.resolve_pgx_state

    def spy(gene, **kw):
        seen.append(kw.get("caller"))
        return real(gene, **kw)
    monkeypatch.setattr(st, "resolve_pgx_state", spy)
    vcf = pd.DataFrame({"genotype": []})
    vcf.attrs["caller_name"] = "a-test-caller"
    partner.build(_facts({"CYP2C19": IM}, input_type="wgs", snps_df=vcf))
    assert seen and set(seen) == {"a-test-caller"}
    seen.clear()
    vcf.attrs["caller_name"] = "unknown"
    partner.build(_facts({"CYP2C19": IM}, input_type="wgs", snps_df=vcf))
    partner.build(_facts({"CYP2C19": IM}, input_type="chip"))
    assert set(seen) == {"wgs", "array"} and "synthetic" not in seen


def test_the_study_id_is_a_generic_constant():
    rec = json.loads(partner.build(_facts({"CYP2C19": IM})).export_json)
    assert rec["analysis"]["study_id"] == partner.STUDY_ID == "local-run"


# ── the export: what it holds, what it never holds ────────────────────────────────────────────────────────────────────────

def test_the_export_holds_no_genotype_rsid_or_file_name(chip):
    from tools.audit import partner_disclosure_scan as scan
    df, pgx = chip
    text = partner.build(_chip_facts(df, pgx)).export_json
    assert not _RSID.search(text) and "test_genome" not in text and ".txt" not in text
    found = scan.scan_raw_genotypes(text) + scan.scan_personal_data(text) + scan.scan_trade_secrets(text)
    assert not found, "\n".join(str(f) for f in found)
    keys: set[str] = set()
    _strings_and_keys(json.loads(text), keys, [])
    assert not keys & {"genotype", "genotypes", "variant_calls", "rsid", "diplotype", "filename", "path"}


#: one call of each kind, with their labels: a positive tag test and a diplotype in a label among them (synthetic)
_PROFILE = {
    "CYP2C19": IM,
    "HLA-B*57:01": _call("POS", "POSITIVE for HLA-B*57:01 tag", typed=1, total=1),
    "UGT1A1": _call("PM", "Poor Metabolizer (PM, *28/*28 — Gilbert syndrome phenotype)"),
    "CYP2D6": _call("IND", "Indeterminate — the possible diplotypes (*1/*4; *4/*41) give different phenotypes"),
    "SLCO1B1": _call("IM", "Intermediate Function (IM-like)"),
    "TPMT": NM,
}


def test_the_written_export_carries_no_per_gene_call_label_or_diplotype(tmp_path, monkeypatch):
    """The contract carries decisions, beneficiaries, values and callability; the person's pharmacogenomic profile stays out."""
    from pipeline.stages import economic_outputs
    monkeypatch.setattr(economic_outputs, "log", lambda *_a: None)
    economic_outputs._write_partner_files(partner.build(_facts(_PROFILE)), tmp_path)
    text = (tmp_path / "partner_export.json").read_text()
    rec = json.loads(text)
    assert rec["pathways"] and set(rec["callability"]["by_module"]) == set(_PROFILE)       # anti-vacuity: it was written
    assert set(rec) == {"schema_version", "analysis", "pathways", "callability", "price_basis"}
    keys: set[str] = set()
    values: list[str] = []
    _strings_and_keys(rec, keys, values)
    assert not keys & {"pgx_calls", "by_gene", "phenotype", "phenotype_code", "phenotypes", "calls", "diplotype"}
    assert not [v for v in values if v in _CODES], "a phenotype code was written"
    for r in _PROFILE.values():
        assert r["phenotype"] not in text
    for fragment in ("*28/*28", "*1/*4", "*4/*41", "POSITIVE", "Metabolizer", "Intermediate Function", "Gilbert"):
        assert fragment not in text, fragment


def test_each_decision_keeps_its_expected_value_and_conditional_payoff_apart():
    rec = json.loads(partner.build(_facts({"CYP2C19": IM, "TPMT": PM, "NUDT15": NM, "DPYD": IM})).export_json)
    assert len(rec["pathways"]) >= 3
    for p in rec["pathways"]:
        assert p["economic_state"] in px.ECONOMIC_STATES and p["beneficiary"] in px.BENEFICIARIES
        assert {"expected_present_value", "conditional_payoff", "identity_status"} <= set(p)
        if p["economic_state"] in ("evidence_qualified", "expected_future"):
            assert p["conditional_payoff"] is None
        else:
            assert p["expected_present_value"] is None
    assert set(rec["callability"]["by_module"]) == {"CYP2C19", "TPMT", "NUDT15", "DPYD"}


def test_the_dollars_are_2026_dollars_restated_from_their_sources():
    from econ.pathways.pgx.pgx_pathways import clopidogrel_lifetime_scenarios
    rec = json.loads(partner.build(_facts({"CYP2C19": IM})).export_json)
    assert rec["price_basis"] == {"currency": "USD", "price_year": price_year(), "basis": rec["price_basis"]["basis"]}
    assert price_year() == 2026
    (p,) = rec["pathways"]
    # the CYP2C19 base payoff as decision D-038 restated it ($139.36 in 2019 dollars -> $698.56 in 2026 dollars)
    assert round(p["conditional_payoff"], 2) == clopidogrel_lifetime_scenarios()["base_first_event_hr_0_66"] == 698.56


def test_the_export_text_is_the_contracts_own_format_and_no_raw_write():
    """Formatted as `partner_export.to_json` formats it, without a call the emission audit would read as a file write."""
    from core import artifact_emission as ae
    text = partner.build(_facts({"CYP2C19": IM})).export_json
    assert text == px.to_json(json.loads(text))
    sites = ae.discover_write_sites(ROOT)
    assert not [s for s in sites["bypasses"] + sites["governed"] + sites["excluded"] if s["file"] == "econ/adapters/partner.py"]


def test_a_malformed_export_is_refused_and_the_summary_still_built(monkeypatch):
    def refuse(_record):
        raise px.PartnerExportError("a planted malformed record")
    monkeypatch.setattr(px, "validate", refuse)
    pa = partner.build(_facts({"CYP2C19": IM}))
    assert pa.export_json is None and pa.summary is not None and pa.status == NOT_COMPUTED
    assert "partner export not built" in pa.reason and "PartnerExportError" in pa.reason
    assert "econ.partner.partner_summary" in pa.modules_used


def test_a_summary_that_fails_leaves_the_export_standing(monkeypatch):
    import econ.audit.report_payload as rp

    def boom(*_a, **_k):
        raise RuntimeError("the payload builder broke")
    monkeypatch.setattr(rp, "build_payload", boom)
    pa = partner.build(_facts({"CYP2C19": IM}))
    assert pa.summary is None and px.validate(json.loads(pa.export_json)) and "partner summary not built" in pa.reason
    assert "econ.audit.report_payload" not in pa.modules_used


def test_a_run_record_that_cannot_be_read_gives_no_record_and_says_why(monkeypatch):
    def boom(*_a, **_k):
        raise ValueError("planted at /Users/someone/file.py")
    monkeypatch.setattr(cp, "analyze_genome", boom)
    pa = partner.build(_facts({"CYP2C19": IM}))
    assert pa.export_json is None and pa.summary is None and pa.status == NOT_COMPUTED
    assert "was not read" in pa.reason and "/Users/" not in pa.reason
    logs: list[str] = []
    assert R.run_partner(_facts({"CYP2C19": IM}), log=logs.append).reason == pa.reason and not logs


# ── CYP2D6 structure: the run's own result, not the fixed declaration ─────────────────────────────────────────────────────

def _read_call(diplotype: str, flt: str = "PASS"):
    """A read-based CYP2D6 call of the kind `core/cyp2d6_cyrius.py` returns. Synthetic: no tool ran, and the provenance is
    planted to show it never reaches the export."""
    from core.cyp2d6_cyrius import Cyp2d6Call
    return Cyp2d6Call("called", diplotype=diplotype, filter=flt,
                      provenance={"tool": "planted-tool-name", "path": "/planted/tool/path"})


def _cyp2d6_export(chip, call):
    """(the export text, CYP2D6's callability entry, the PGx result): the chip's PGx result with `call` applied by the PGx
    stage itself (`analyze_pgx(..., cyp2d6_read_call=)`), then the partner records built from it."""
    df, _ = chip
    with contextlib.redirect_stdout(io.StringIO()):
        pgx = analyze_pgx(df, cyp2d6_read_call=call)
    text = partner.build(_chip_facts(df, pgx)).export_json
    return text, json.loads(text)["callability"]["by_module"]["CYP2D6"], pgx


def test_a_cyp2d6_call_read_from_the_alignment_is_reported_structurally_resolved(chip):
    """A usable read-based call measures copy number and the CYP2D7 hybrids. The export said "unresolved" for every run, read
    call or not, because it read the fixed declaration (`pgx.state.PGX_CAPABILITY`); it now reads the run's own result."""
    text, entry, pgx = _cyp2d6_export(chip, _read_call("*1x2/*2"))
    assert pgx["per_gene"]["CYP2D6"]["phenotype_code"] == "UM"      # anti-vacuity: a duplication only the reads can see
    assert entry["structurally_resolved"] is True
    assert entry["structural_basis"] == px.STRUCTURE_FROM_READS
    assert "structural_limitation" not in entry and "untested_alleles" not in entry
    assert px.validate(json.loads(text))
    for fragment in ("*1x2", "planted", "Cyrius", "RESOLVED_FROM_READS", "read-based CYP2D6 call"):
        assert fragment not in text, fragment


def test_an_indeterminate_call_from_the_reads_is_resolved_in_structure_and_lists_no_decision(chip):
    """Possible diplotypes that give different phenotypes: the copy number was still measured, so the structure is resolved,
    but the phenotype is indeterminate, so no CYP2D6 decision is listed and neither diplotype is written."""
    text, entry, pgx = _cyp2d6_export(chip, _read_call("*1/*2;*4/*41", "More_than_one_possible_genotype"))
    assert pgx["per_gene"]["CYP2D6"]["phenotype_code"] == "IND"
    assert entry["structurally_resolved"] is True and "structural_limitation" not in entry
    assert not [p for p in json.loads(text)["pathways"] if p["decision"].startswith("CYP2D6")]
    for fragment in ("*1/*2", "*4/*41", "More_than_one"):
        assert fragment not in text, fragment


def test_a_cyp2d6_no_call_keeps_the_declared_limitation_and_its_untested_alleles(chip):
    """No usable read-based call: the SNV-based result stands, and so does the declared structural limit."""
    from core.cyp2d6_cyrius import Cyp2d6Call
    from pgx.state import PGX_CAPABILITY
    _text, entry, pgx = _cyp2d6_export(chip, Cyp2d6Call("no_call", filter="None"))
    assert pgx["per_gene"]["CYP2D6"]["structural_status"] == "CNV_UNRESOLVED"
    assert entry["structurally_resolved"] is False and entry["structural_limitation"]
    assert entry["untested_alleles"] == list(PGX_CAPABILITY["CYP2D6"].untested_significant_alleles)
    assert "structural_basis" not in entry


# ── the contract: one name and version, and its JSON Schema ───────────────────────────────────────────────────────────────

@pytest.fixture(scope="module")
def schema_validators():
    """Each published schema this build reads, by version, checked against the Draft 2020-12 metaschema. `jsonschema` is a
    dev requirement (`requirements-dev.txt`): without it these tests fail, never skip."""
    from jsonschema import Draft202012Validator
    out = {}
    for version in (px.SCHEMA_VERSION, px.PREVIOUS_VERSION):
        schema = px.json_schema(version)
        Draft202012Validator.check_schema(schema)
        out[version] = Draft202012Validator(schema)
    return out


@pytest.fixture(scope="module")
def schema_validator(schema_validators):
    """The schema of the version this build writes."""
    return schema_validators[px.SCHEMA_VERSION]


def _no_constant(name):
    raise AssertionError(f"the export text holds {name}, which JSON does not allow")


def test_the_contract_has_one_name_and_each_record_names_its_version():
    assert px.CONTRACT_NAME == "genomelens_partner_v1"
    assert (px.SCHEMA_VERSION, px.PREVIOUS_VERSION) == ("genomelens_partner_v1.1", "genomelens_partner_v1.0")
    rec = json.loads(partner.build(_facts({"CYP2C19": IM})).export_json)
    assert rec["schema_version"] == px.SCHEMA_VERSION
    assert px.LEGACY_VERSIONS == {"partner-1.0": px.PREVIOUS_VERSION}
    assert set(px.SUPPORTED_VERSIONS) == {px.SCHEMA_VERSION, px.PREVIOUS_VERSION, px.V2_VERSION, "partner-1.0"}
    assert px.SCHEMA_PATH == px.schema_path() == ROOT / "econ" / "partner" / f"{px.SCHEMA_VERSION}.schema.json"
    assert px.schema_path("partner-1.0") == px.schema_path(px.PREVIOUS_VERSION) == px.SCHEMA_PATH.with_name(
        f"{px.PREVIOUS_VERSION}.schema.json")
    with pytest.raises(px.PartnerExportError):
        px.schema_path("genomelens_partner_v9.9")


def test_the_price_basis_is_required_since_1_1_and_optional_before(schema_validators):
    """Owner, 2026-11-22: "Keep price_basis". Version 1.1 requires it of every record; a 1.0 record (either spelling),
    written before, still reads with or without it."""
    rec = json.loads(partner.build(_facts({"CYP2C19": IM})).export_json)
    assert rec["price_basis"] == px.price_basis() == {"currency": "USD", "price_year": price_year(),
                                                       "basis": px.PRICE_BASIS_TEXT}
    bare = {k: v for k, v in rec.items() if k != "price_basis"}
    with pytest.raises(px.PartnerExportError, match="price_basis"):
        px.validate(bare)
    assert list(schema_validators[px.SCHEMA_VERSION].iter_errors(bare))
    for old in (px.PREVIOUS_VERSION, "partner-1.0"):
        for r in ({**bare, "schema_version": old}, {**rec, "schema_version": old}):
            assert px.validate(r) and not list(schema_validators[px.PREVIOUS_VERSION].iter_errors(r)), old


def test_the_old_spelling_appears_only_where_it_is_read_or_explained():
    done = subprocess.run(["git", "grep", "-l", "-F", "partner-1.0", "--", ":!tests"], cwd=ROOT, capture_output=True,
                          text=True, check=False)
    assert set(done.stdout.split()) <= {"econ/partner/partner_export.py",
                                        f"econ/partner/{px.schema_path(px.PREVIOUS_VERSION).name}",
                                        "docs/PARTNER-PILOT-ARCHITECTURE.md",
                                        "tools/research/cohort_aggregate.py",   # D10's cohort report reads the records already on disk
                                        "docs/reference/program/tools-research.md",   # the program index lists that reader's constant
                                        "docs/decisions/DECISION_LOG.md",       # D-046 explains the rename
                                        "validation/error_ledger.md"}           # the ledger's rows name the spelling when they record that rename (a copy of the working ledger)


def test_the_schema_is_draft_2020_12_and_lists_exactly_the_contracts_fields_and_vocabularies(schema_validator):
    from core.variant_identity import IdentityStatus
    from econ.qualification.value_mechanism import ValueMechanism
    schema = schema_validator.schema
    assert schema["$schema"] == "https://json-schema.org/draft/2020-12/schema" and schema["title"] == px.SCHEMA_VERSION
    assert set(schema["properties"]["schema_version"]["enum"]) == {px.SCHEMA_VERSION}
    d = schema["$defs"]
    pathway = d["pathway"]["properties"]
    assert set(pathway["economic_state"]["enum"]) == px.ECONOMIC_STATES
    assert set(pathway["beneficiary"]["enum"]) == px.BENEFICIARIES
    # the contract's own lists, held equal to the engine's: a value added upstream fails here before it fails a run
    assert set(pathway["mechanism"]["enum"]) == px.MECHANISMS == {m.value for m in ValueMechanism}
    assert set(pathway["identity_status"]["enum"]) == px.IDENTITY_STATUSES == {s.value for s in IdentityStatus}
    assert set(d["analysis"]["properties"]["status"]["enum"]) == px.ANALYSIS_STATUSES
    assert d["price_basis"]["properties"]["currency"]["const"] == px.CURRENCY
    # every field the validator lists, required where it requires it, and the schema closed wherever the code is
    assert set(schema["properties"]) == set(px._TOP_REQUIRED + px._TOP_OPTIONAL)
    assert set(schema["required"]) == set(px._TOP_REQUIRED + px._REQUIRED_BY_VERSION[px.SCHEMA_VERSION])
    for name, fields in (("analysis", px._ANALYSIS_FIELDS), ("pathway", px._PATHWAY_FIELDS),
                         ("callability", px._CALLABILITY_FIELDS), ("price_basis", px._PRICE_BASIS_FIELDS)):
        assert set(d[name]["properties"]) == set(d[name]["required"]) == set(fields), name
    assert set(d["module"]["properties"]) == set(px._MODULE_REQUIRED + px._MODULE_OPTIONAL)
    assert set(d["module"]["required"]) == set(px._MODULE_REQUIRED)
    for obj in (schema, *(d[n] for n in ("analysis", "pathway", "callability", "module", "price_basis"))):
        assert obj["additionalProperties"] is False


def _without_version_wording(schema: dict) -> dict:
    """A schema with what differs between versions taken out: its identity, the version it names, what it requires at
    the top, and the free-text descriptions."""
    def strip(o):
        if isinstance(o, dict):
            return {k: strip(v) for k, v in o.items() if k not in ("description", "$id", "title")}
        if isinstance(o, list):
            return [strip(v) for v in o]
        return o
    out = strip(schema)
    out["properties"]["schema_version"] = "<version>"
    out["required"] = "<required>"
    return out


def test_version_1_1_differs_from_1_0_only_in_its_name_and_the_required_price_basis(schema_validators):
    new, old = (schema_validators[v].schema for v in (px.SCHEMA_VERSION, px.PREVIOUS_VERSION))
    assert _without_version_wording(new) == _without_version_wording(old)
    assert set(new["required"]) - set(old["required"]) == {"price_basis"} and set(old["required"]) <= set(new["required"])
    assert set(old["properties"]["schema_version"]["enum"]) == {px.PREVIOUS_VERSION, *px.LEGACY_VERSIONS}
    assert old["title"] == px.PREVIOUS_VERSION and new["title"] == px.SCHEMA_VERSION


def _written_records(chip) -> list[dict]:
    """Every kind of record the engine writes, each read back from its text as strict JSON: the synthetic chip with no read
    call, a resolved read call and a no-call; a run with no PGx result (failed); several decisions at once; and each synthetic
    cohort genome (success, partial and failed)."""
    from core.cyp2d6_cyrius import Cyp2d6Call
    from tools.synthetic_cohort import build_cohort
    df, pgx = chip
    texts = [partner.build(_chip_facts(df, pgx)).export_json,
             _cyp2d6_export(chip, _read_call("*1x2/*2"))[0],
             _cyp2d6_export(chip, Cyp2d6Call("no_call"))[0],
             partner.build(facts_from_run()).export_json,
             partner.build(_facts({"CYP2C19": IM, "TPMT": PM, "NUDT15": NM, "DPYD": IM})).export_json]
    with contextlib.redirect_stdout(io.StringIO()):
        texts += [px.to_json(px.genome_export(cp.analyze_genome(s, d))) for s, d in build_cohort()]
    return [json.loads(t, parse_constant=_no_constant) for t in texts]


def test_every_record_the_engine_writes_meets_the_schema_and_the_validator(chip, schema_validator):
    recs = _written_records(chip)
    modules = [m for r in recs for m in r["callability"].get("by_module", {}).values()]
    assert {r["analysis"]["status"] for r in recs} == {"success", "partial", "failed"}       # anti-vacuity: every shape
    assert any(p["economic_state"] == px.STATE_CONDITIONAL and p["conditional_payoff"] is not None
               for r in recs for p in r["pathways"])
    assert all(r["schema_version"] == px.SCHEMA_VERSION and r["price_basis"] == px.price_basis() for r in recs)
    assert any("structural_basis" in m for m in modules) and any("structural_limitation" in m for m in modules)
    for r in recs:
        assert not [e.message for e in schema_validator.iter_errors(r)], r["analysis"]
        assert px.validate(r) is r


def _pathway0(r):
    return r["pathways"][0]


def _cyp2d6(r):
    return r["callability"]["by_module"]["CYP2D6"]


def _as_expected_state(r):
    p = _pathway0(r)
    assert p["conditional_payoff"] is not None                         # anti-vacuity: the edit adds a payoff to an expected state
    p["economic_state"] = px.STATE_EVIDENCE_QUALIFIED


def _mislabel(r):
    p = _pathway0(r)
    assert p["conditional_payoff"] is not None and p["economic_state"] == px.STATE_CONDITIONAL
    p["expected_present_value"] = p["conditional_payoff"]


#: (what is done to the chip's written record, whether the contract accepts the result). The record lists a conditional decision
#: (CYP2C19 / clopidogrel), CYP2D6 unresolved with its limitation, and a price basis.
_EDITS = [
    ("as written", lambda r: None, True),
    ("the old spelling of the version", lambda r: r.update(schema_version="partner-1.0"), True),
    ("version 1.0 without a price basis", lambda r: (r.update(schema_version=px.PREVIOUS_VERSION), r.pop("price_basis")),
     True),
    ("no price basis, required since 1.1", lambda r: r.pop("price_basis"), False),
    ("a null status reason", lambda r: r["analysis"].update(status_reason=None), True),
    ("a whole price year written as a float", lambda r: r["price_basis"].update(price_year=2026.0), True),
    ("an unknown version", lambda r: r.update(schema_version="genomelens_partner_v9.9"), False),
    ("no version", lambda r: r.pop("schema_version"), False),
    ("a version that is not a string", lambda r: r.update(schema_version=1.0), False),
    ("no callability", lambda r: r.pop("callability"), False),
    ("a field the version does not list", lambda r: r.update(calls={}), False),
    ("no study id", lambda r: r["analysis"].pop("study_id"), False),
    ("an empty study id", lambda r: r["analysis"].update(study_id=""), False),
    ("an unknown status", lambda r: r["analysis"].update(status="maybe"), False),
    ("no status reason", lambda r: r["analysis"].pop("status_reason"), False),
    ("a field the analysis does not list", lambda r: r["analysis"].update(filename="x"), False),
    ("pathways that are not a list", lambda r: r.update(pathways={}), False),
    ("a decision without a mechanism", lambda r: _pathway0(r).pop("mechanism"), False),
    ("an unknown mechanism", lambda r: _pathway0(r).update(mechanism="goodwill"), False),
    ("a mechanism that is not a string", lambda r: _pathway0(r).update(mechanism=["pharmacogenomic"]), False),
    ("an unknown beneficiary", lambda r: _pathway0(r).update(beneficiary="sequencing_company"), False),
    ("an unknown identity status", lambda r: _pathway0(r).update(identity_status="identity_assumed"), False),
    ("an unknown economic state", lambda r: _pathway0(r).update(economic_state="maybe"), False),
    ("an empty decision", lambda r: _pathway0(r).update(decision=""), False),
    ("a field the decision does not list", lambda r: _pathway0(r).update(rsid="x"), False),
    ("a figure written as text", lambda r: _pathway0(r).update(conditional_payoff="698.56"), False),
    ("a figure written as a boolean", lambda r: _pathway0(r).update(conditional_payoff=True), False),
    ("an attribution that is not a boolean", lambda r: _pathway0(r).update(genomic_attribution_resolved=0), False),
    ("a conditional payoff under an expected-value label", _mislabel, False),
    ("an expected state that also reports a conditional payoff", _as_expected_state, False),
    ("a callability fraction above one", lambda r: _cyp2d6(r).update(snp_callable_fraction=1.5), False),
    ("an unresolved structure that does not say why", lambda r: _cyp2d6(r).pop("structural_limitation"), False),
    ("an unresolved structure with a basis", lambda r: _cyp2d6(r).update(structural_basis="x"), False),
    ("a resolved structure that keeps its limitation", lambda r: _cyp2d6(r).update(structurally_resolved=True), False),
    ("a field the module does not list", lambda r: _cyp2d6(r).update(phenotype="x"), False),
    ("callability that does not disclaim diplotypes",
     lambda r: r["callability"].update(snp_callability_is_not_diplotype_resolution=False), False),
    ("a price basis in another currency", lambda r: r["price_basis"].update(currency="EUR"), False),
    ("a price year that is not whole", lambda r: r["price_basis"].update(price_year=2026.5), False),
    ("a field the price basis does not list", lambda r: r["price_basis"].update(index="x"), False),
    ("a decision on a failed analysis", lambda r: r["analysis"].update(status="failed", status_reason="x"), False),
]


@pytest.fixture(scope="module")
def chip_record(chip):
    df, pgx = chip
    return json.loads(partner.build(_chip_facts(df, pgx)).export_json)


def _answers(rec, schema_validators) -> tuple[bool, bool]:
    """(the schema of the record's own version accepts it, the validator accepts it). A version this build does not read
    is judged by the current schema. The validator refuses only by `PartnerExportError`."""
    version = rec.get("schema_version")
    version = px.LEGACY_VERSIONS.get(version, version) if isinstance(version, str) else None
    by_schema = not list(schema_validators.get(version, schema_validators[px.SCHEMA_VERSION]).iter_errors(rec))
    try:
        px.validate(rec)
        by_code = True
    except px.PartnerExportError:
        by_code = False
    return by_schema, by_code


@pytest.mark.parametrize("label,edit,accepted", _EDITS, ids=[e[0] for e in _EDITS])
def test_the_schema_and_the_validator_give_the_same_answer(chip_record, schema_validators, label, edit, accepted):
    rec = copy.deepcopy(chip_record)
    edit(rec)
    assert _answers(rec, schema_validators) == (accepted, accepted), label


def test_a_failed_record_carries_no_decision_and_an_empty_callability(chip_record, schema_validators):
    failed = json.loads(partner.build(facts_from_run()).export_json)
    assert failed["analysis"]["status"] == "failed" and failed["pathways"] == [] and failed["callability"] == {}
    assert failed["price_basis"] == px.price_basis()                    # required on every record, a failed one too
    assert _answers(failed, schema_validators) == (True, True)
    with_callability = {**failed, "callability": copy.deepcopy(chip_record["callability"])}
    with_decision = {**failed, "pathways": copy.deepcopy(chip_record["pathways"])}
    assert _answers(with_callability, schema_validators) == (False, False)
    assert _answers(with_decision, schema_validators) == (False, False)


def test_a_figure_that_is_not_finite_is_refused_and_never_written():
    """JSON has no NaN or infinity: such a figure is refused by the validator and by the strict writer."""
    rec = json.loads(partner.build(_facts({"CYP2C19": IM})).export_json)
    for bad in (float("nan"), float("inf"), -float("inf")):
        rec["pathways"][0]["conditional_payoff"] = bad
        with pytest.raises(px.PartnerExportError, match="finite"):
            px.validate(rec)
        with pytest.raises(px.PartnerExportError):
            px.to_json(rec)


# ── the summary: gated to the genes this run read, PGx genes only in play ─────────────────────────────────────────────────

def test_a_normal_metabolizer_books_no_clopidogrel_value_on_either_record():
    from econ.audit.report_payload import build_payload
    from econ.partner.partner_summary import build_partner_summary
    pa = partner.build(_facts({"CYP2C19": NM}))
    assert json.loads(pa.export_json)["pathways"] == []
    p = pa.summary.provenance
    assert p["pgx_in_play"] == [] and p["genes_gated"] == []
    assert pa.summary.metric("expected_individual").value == 0
    assert p["zero_words"]["expected_individual"]["kind"] == partner.NONE
    # the ledger gated on typing alone would book it: the in-play rule is what keeps the two records in step
    assert build_partner_summary(build_payload(["CYP2C19"])).metric("expected_individual").value > 0


def test_an_intermediate_metabolizer_is_in_play_on_both_records():
    pa = partner.build(_facts({"CYP2C19": IM, "CYP2D6": UNTYPED}, available_genes={"CYP2C19", "HFE"}))
    assert [p["decision"] for p in json.loads(pa.export_json)["pathways"]] == ["CYP2C19 / clopidogrel"]
    p = pa.summary.provenance
    assert p["pgx_in_play"] == ["CYP2C19"] and p["genes_gated"] == ["CYP2C19", "HFE"]   # a non-PGx gene read stays
    assert pa.summary.metric("expected_individual").value > 0 and "expected_individual" not in p["zero_words"]


def test_both_genes_of_a_two_gene_decision_are_kept_when_one_puts_it_in_play():
    pa = partner.build(_facts({"TPMT": PM, "NUDT15": NM}))
    assert pa.summary.provenance["pgx_in_play"] == ["NUDT15", "TPMT"]
    pgx_row = next(m for m in pa.summary.mechanisms if m["mechanism"] == "pharmacogenomic")
    assert pgx_row["n_pathways"] == 1 and pa.summary.metric("conditional_payoff").value > 0
    # an untyped partner gene does not count: the ledger needs both genes typed
    pa2 = partner.build(_facts({"TPMT": PM, "NUDT15": UNTYPED}))
    assert pa2.summary.provenance["pgx_in_play"] == ["TPMT"]


def test_a_mechanism_resolved_to_an_expected_value_counts_as_priced():
    """The partner summary's fix (Phase 9): "Expected value" is a defensible number as much as "Conditional" is. A ledger gated to
    one genome shows it (CYP2C19 alone books its health increment and its avoided assay); the reference case is unchanged."""
    from econ.audit.report_payload import build_payload
    from econ.partner.partner_summary import build_partner_summary
    gated = build_partner_summary(build_payload(["CYP2C19"]))
    priced = [m for m in gated.mechanisms if m["priced"]]
    assert gated.metric("mechanisms_priced").value == len(priced) == 2
    assert {m["status"] for m in priced} == {"Expected value"} and all(m["value"] for m in priced)
    reference = build_partner_summary(build_payload())
    # the reference case prices two conditional mechanisms and, since the averting price was sourced (B11, 2026-11-24), the reproductive one as an expected value
    assert reference.metric("mechanisms_priced").value == 3
    by = {m["mechanism"]: m["status"] for m in reference.mechanisms if m["priced"]}
    assert by == {"pharmacogenomic": "Conditional", "replacement_testing": "Conditional", "reproductive": "Expected value"}


def test_the_run_record_is_counts_and_states_only():
    r = partner.build(_facts({"CYP2C19": IM, "TPMT": PM})).summary.provenance["run"]
    assert r["n_decisions"] == 2 and r["n_findings"] == 2 and r["status"] == "success"
    assert sum(r["by_state"].values()) == r["n_decisions"] and set(r["by_state"]) <= px.ECONOMIC_STATES
    assert all(isinstance(v, int | str) or v is None for k, v in r.items() if k != "by_state")


def test_the_summary_figures_are_2026_dollars_and_say_so():
    s = partner.build(_facts({"CYP2C19": IM})).summary
    assert s.provenance["price_year"] == price_year() == 2026
    from econ.audit.attribution_model import ATTRIBUTIONS
    assert s.flagship["conditional_payoff"] == ATTRIBUTIONS["cyp2c19_clopidogrel"].payoff_if_triggered


def test_the_scope_names_the_genes_when_few_and_says_when_none_qualifies():
    assert "restricted to 1 gene (CYP2C19):" in partner.scope_sentence({"CYP2C19"})
    assert "restricted to 2 genes (CYP2C19, HFE):" in partner.scope_sentence({"HFE", "CYP2C19"})
    many = partner.scope_sentence({f"G{i}" for i in range(9)})
    assert "restricted to 9 genes:" in many and "G0" not in many
    assert "evaluates no pathway for this run" in partner.scope_sentence(set())


# ── zeros: never a bare $0 ────────────────────────────────────────────────────────────────────────────────────────────────

def test_a_run_with_nothing_evaluated_says_none_for_each_figure_and_a_modeled_zero_for_realized():
    z = partner.build(facts_from_run()).summary.provenance["zero_words"]
    assert {k: v["kind"] for k, v in z.items()} == {
        "conditional_payoff": partner.NONE, "expected_individual": partner.NONE, "expected_payer": partner.NONE,
        "management_total": partner.NONE, "realized_to_date": partner.MODELED_ZERO}
    assert all(v["why"].endswith(".") and v["why"][0].isupper() for v in z.values())


def _metric(value):
    return SimpleNamespace(value=value)


@pytest.mark.parametrize("payload,want", [
    (dict(headline={"n_contributing": 2}, quantities=[], ledger_rows=[]), {"conditional_payoff": partner.MODELED_ZERO}),
    (dict(headline={}, quantities=[{"label": "Expected future genomic health value", "value": 0.0}], ledger_rows=[]),
     {"expected_individual": partner.MODELED_ZERO}),
    (dict(headline={}, quantities=[{"label": "Future testing potentially avoided", "value": 0.0, "modeled": True,
                                    "note": "a modeled zero: at the booked uptake no test is avoided"}], ledger_rows=[]),
     {"expected_payer": partner.MODELED_ZERO}),
    (dict(headline={}, quantities=[], ledger_rows=[{"total_management_value": 0.0}]), {"management_total": partner.MODELED_ZERO}),
])
def test_a_computed_zero_is_a_modeled_zero_with_its_reason(payload, want):
    (key, kind), = want.items()
    summary = SimpleNamespace(metrics={key: _metric(0.0), "realized_to_date": _metric(0.0), "other": _metric(5.0)})
    z = partner.zero_words(summary, SimpleNamespace(**payload))
    assert z[key]["kind"] == kind and z[key]["why"] and "other" not in z
    if key == "expected_payer":
        assert z[key]["why"] == "At the booked uptake no test is avoided."


# ── the stage-26 writer ───────────────────────────────────────────────────────────────────────────────────────────────────

def _writer(monkeypatch):
    from pipeline.stages import economic_outputs
    logs: list[str] = []
    monkeypatch.setattr(economic_outputs, "log", logs.append)
    return economic_outputs._write_partner_files, logs


def test_the_writer_writes_both_files_and_nothing_else(tmp_path, monkeypatch):
    write, logs = _writer(monkeypatch)
    pa = partner.build(_facts({"CYP2C19": IM}))
    write(pa, tmp_path)
    assert (tmp_path / "partner_export.json").read_text() == pa.export_json
    html = (tmp_path / "partner_summary.html").read_text()
    assert "INTERNAL RENDER" in html and "SYNTHETIC DEMONSTRATION" not in html and "GENOMELENS-BUILD" in html
    assert sorted(p.name for p in tmp_path.iterdir()) == ["partner_export.json", "partner_export_v2.json", "partner_summary.html"]
    assert not [x for x in logs if "WARNING" in x]


def test_the_writer_refuses_a_malformed_export_and_logs_each_missing_record(tmp_path, monkeypatch):
    write, logs = _writer(monkeypatch)
    good = partner.build(_facts({"CYP2C19": IM}))
    bad = json.loads(good.export_json)
    bad["pathways"][0]["economic_state"] = "maybe"
    write(PartnerArtifacts(status=COMPUTED, reason="", export_json=json.dumps(bad), summary=None), tmp_path)
    assert not list(tmp_path.iterdir())
    assert any("partner export not written (PartnerExportError" in x for x in logs)
    assert any("partner summary not written (not built)" in x for x in logs)
    logs.clear()
    write(PartnerArtifacts(status=NOT_COMPUTED, reason="a stated reason"), tmp_path)
    assert [x for x in logs if "a stated reason" in x] and not list(tmp_path.iterdir())
    logs.clear()
    write(None, tmp_path)
    assert logs == ["  Partner records: none (the research-model stage did not build them)"]


def test_the_writer_logs_a_summary_that_cannot_be_rendered(tmp_path, monkeypatch):
    write, logs = _writer(monkeypatch)
    write(PartnerArtifacts(status=COMPUTED, reason="", summary=object()), tmp_path)
    assert not (tmp_path / "partner_summary.html").exists()
    assert any("partner summary not written (AttributeError" in x for x in logs)


# ── privacy: never committed ──────────────────────────────────────────────────────────────────────────────────────────────

_NAMES = ("partner_export.json", "partner_summary.html", "partner_summary.pdf")


def test_git_ignores_both_partner_files_wherever_a_run_writes_them():
    paths = [p for n in _NAMES for p in (n, f"out/{n}", f"runs/a/{n}")]
    done = subprocess.run(["git", "check-ignore", "--stdin"], cwd=ROOT, input="\n".join(paths), capture_output=True, text=True)
    assert set(done.stdout.split()) == set(paths)


def test_the_privacy_guard_refuses_both_partner_files_if_forced_in():
    from tools.dev import privacy_guard
    paths = [p for n in _NAMES for p in (n, f"out/{n}", f"docs/samples/{n}")]
    refused = {p for p, _ in privacy_guard.check(paths)}
    assert refused == set(paths)
    assert not privacy_guard.check(["docs/partner_notes.md", "econ/partner/partner_export.py"])     # names, not the code


def test_the_stage_names_the_partner_files_as_literals():
    """`tests/structure/test_run_outputs_stay_private.py` reads the quoted output names in the stages."""
    text = (ROOT / "pipeline" / "stages" / "economic_outputs.py").read_text()
    assert '"partner_export.json"' in text and '"partner_summary.html"' in text
