# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The PharmCAT second opinion (core/pharmcat_calls.py, report/pages/pharmcat.py): present, missing, disagreeing, and never a false flag.

Fixture: PharmCAT v3.4.0's gene calls for the PUBLIC sample NA12878 (tests/fixtures/pharmcat). GenomeLens's side is built per test, so each case says exactly what it
compares. The table is display only: the PGx section's drug text with the table is the same text as without it."""
from __future__ import annotations

import copy
import json
import socket
from pathlib import Path

import pytest

from core import pharmcat_calls as PC
from report.pages.pgx import build_pgx_html
from report.pages.pharmcat import build_pharmcat_html

FX = Path(__file__).resolve().parents[1] / "fixtures" / "pharmcat" / "na12878_pharmcat_genes.json"


def _run(**over) -> dict:
    d = json.loads(FX.read_text())
    return {"status": PC.RAN, "reason": "", "genes": d["genes"], "pharmcat_version": d["pharmcat_version"], "data_version": d["data_version"],
            "absent_to_ref": True, "gvcf": True, "provenance": {"tool": "PharmCAT", "tag": "v3.4.0"}, **over}


def _gene(code, phenotype, **kw):
    return {"phenotype": phenotype, "phenotype_code": code, "indeterminate": False, "variant_calls": [], **kw}


def _pgx(**per_gene) -> dict:
    base = {"CYP2C19": _gene("IM", "Intermediate Metabolizer (IM)"), "CYP2C9": _gene("IM", "Intermediate Metabolizer (IM)"),
            "CYP3A5": _gene("PM", "Non-expressor (PM)"), "SLCO1B1": _gene("IM", "Decreased Function"),
            "TPMT": _gene("NM", "Normal Metabolizer (NM)"), "CYP2D6": _gene("IM", "Intermediate Metabolizer (IM)"),
            "HLA-B*57:01": {"phenotype": "Negative for HLA-B*57:01 tag", "is_binary": True, "variant_calls": []},
            "VKORC1": _gene("IM", "Intermediate Warfarin Sensitivity", variant_calls=[{"rsid": "rs9923231", "called": True, "dosage": 1}])}
    base.update(per_gene)
    return {"per_gene": base, "drug_phenotypes": {"G6PD": {"phenotype": "Normal", "phenotype_code": "N"}}}


def _rows(pgx=None, run=None):
    return {r["gene"]: r for r in PC.compare(pgx or _pgx(), run or _run())}


def test_present_every_gene_of_either_tool_has_a_row_and_the_matches_agree():
    rows = _rows()
    assert set(_run()["genes"]) <= set(rows) | {"HLA-B"}
    for g in ("CYP2C19", "CYP2C9", "CYP3A5", "SLCO1B1", "TPMT", "G6PD", "VKORC1"):
        assert rows[g]["flag"] == PC.AGREES, (g, rows[g])
    assert rows["CACNA1S"]["flag"] == PC.NOT_COMPARED and "GenomeLens does not call this gene" in rows["CACNA1S"]["reason"]
    html = build_pharmcat_html(_pgx(), _run())
    assert html.count("<tr data-pcat-gene=") == len(rows)
    assert "Second opinion: PharmCAT" in html and PC.CITATION in html and 'data-prov="derived"' in html
    assert "--absent-to-ref" in html, "the reading of absent sites as reference is said beside the table"


def test_known_pharmcat_limits_are_labeled_never_a_disagreement():
    rows = _rows()
    assert rows["CYP2D6"]["flag"] == PC.NOT_COMPARED and "does not call CYP2D6 from a VCF" in rows["CYP2D6"]["reason"]
    assert rows["HLA-B*57:01"]["flag"] == PC.NOT_COMPARED and "HLA" in rows["HLA-B*57:01"]["reason"]
    assert rows["HLA-A"]["flag"] == PC.NOT_COMPARED
    assert any("rs9923231" in n for n in rows["VKORC1"]["notes"])
    assert not [g for g, r in rows.items() if r["flag"] == PC.DISAGREES]
    run = _run()
    run["genes"]["CYP2C19"] = {"diplotypes": [{"label": "*38/*2", "phenotypes": ["Intermediate Metabolizer"], "activity": None}], "phased": False}
    r = _rows(run=run)["CYP2C19"]
    assert r["flag"] == PC.AGREES and any("*38" in n and "*1" in n for n in r["notes"])


def test_disagree_shows_both_calls_and_changes_no_drug_text():
    pgx = _pgx(CYP2C19=_gene("NM", "Normal Metabolizer (NM)", drug_recs=[]))
    r = _rows(pgx)["CYP2C19"]
    assert r["flag"] == PC.DISAGREES and "Normal Metabolizer" in r["gl_call"] and "Intermediate Metabolizer" in r["pc_call"]
    html = build_pharmcat_html(pgx, _run())
    assert 'data-pcat-gene="CYP2C19" data-pcat-flag="disagrees"' in html and "1 disagree" in html


def test_the_pgx_section_is_byte_identical_apart_from_the_table():
    import pandas as pd

    from pgx.core import analyze_pgx
    pgx = analyze_pgx(pd.DataFrame({"rsid": ["rs4244285"], "chromosome": ["10"], "position": [94781859], "genotype": ["GA"]}))
    table = build_pharmcat_html(pgx, _run())
    with_t, without = build_pgx_html(pgx, second_opinion_html=table), build_pgx_html(pgx)
    assert with_t.replace(table, "") == without
    assert build_pgx_html(pgx, compact=True, second_opinion_html=table).replace(table, "") == build_pgx_html(pgx, compact=True)


def test_missing_tool_or_failed_run_is_one_line_and_never_a_table():
    for run in (None, {"status": PC.NOT_RUN, "reason": PC.NOT_INSTALLED}, {"status": PC.FAILED, "reason": "failed: PharmCAT timed out"}):
        html = build_pharmcat_html(_pgx(), run)
        assert "<table" not in html and "Second opinion: PharmCAT" in html
    assert "not run: PharmCAT/Java 17 not installed" in build_pharmcat_html(_pgx(), None)
    assert build_pharmcat_html(None, _run()) == "", "no PGx section, no block"


def test_not_installed_and_wrong_input_say_why(tmp_path):
    vcf = tmp_path / "x.vcf"
    vcf.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    r = PC.run_pharmcat(str(vcf), "grch38", tmp_path, tools_root=tmp_path / "no-tools")
    assert r.status == PC.NOT_RUN and r.reason == PC.NOT_INSTALLED
    assert "GRCh38" in PC.run_pharmcat(str(vcf), "ncbi36", tmp_path).reason, "a build neither read nor lifted says so"
    chip = tmp_path / "chip.txt"
    chip.write_text("# rsid\tchromosome\tposition\tgenotype\nrs1\t1\t1\tAA\n")
    assert "not one" in PC.run_pharmcat(str(chip), "grch38", tmp_path).reason


def test_an_unknown_or_ambiguous_phenotype_fails_closed():
    run = _run()
    run["genes"]["TPMT"] = {"diplotypes": [{"label": "*1/*3A", "phenotypes": ["Likely Intermediate Metabolizer"], "activity": None}], "phased": False}
    run["genes"]["CYP2C9"] = {"diplotypes": [{"label": "*1/*2", "phenotypes": ["Intermediate Metabolizer"], "activity": None},
                                             {"label": "*1/*1", "phenotypes": ["Normal Metabolizer"], "activity": None}], "phased": False}
    rows = _rows(run=run)
    assert rows["TPMT"]["flag"] == PC.NOT_COMPARED and "no counterpart" in rows["TPMT"]["reason"]
    assert rows["CYP2C9"]["flag"] == PC.NOT_COMPARED and "unphased" in rows["CYP2C9"]["reason"]


def test_genomelens_no_call_is_not_compared_and_vkorc1_counts_copies():
    pgx = _pgx(TPMT={"phenotype": "Indeterminate — no defining variants typed", "indeterminate": True, "variant_calls": []},
               VKORC1=_gene("PM", "High Warfarin Sensitivity", variant_calls=[{"rsid": "rs9923231", "called": True, "dosage": 2}]))
    rows = _rows(pgx)
    assert rows["TPMT"]["flag"] == PC.NOT_COMPARED and "GenomeLens made no call" in rows["TPMT"]["reason"]
    assert rows["VKORC1"]["flag"] == PC.DISAGREES and "2 variant copies" in rows["VKORC1"]["reason"]


def test_the_run_record_keeps_no_path_and_no_drug_section():
    run = PC.PharmcatRun(PC.RAN, genes=copy.deepcopy(_run()["genes"]), pharmcat_version="3.4.0")
    blob = json.dumps(run.as_dict())
    assert "/Users/" not in blob and "/home/" not in blob
    assert PC.parse_report({"genes": {"TPMT": {"sourceDiplotypes": [{"label": "*1/*1", "phenotypes": ["Normal Metabolizer"]}], "phased": False}},
                            "drugs": {"x": 1}}) == {"TPMT": {"diplotypes": [{"label": "*1/*1", "phenotypes": ["Normal Metabolizer"], "activity": None}], "phased": False}}


def _installed() -> bool:
    try:
        from core.external_callers import java_home, resolve_tool
        resolve_tool(PC.TOOL_KEY, allow_copyleft=True)
        from core.paths import reference_dir
        return java_home() is not None and (reference_dir() / "genome" / "GRCh38.fa.fai").is_file()
    except Exception:
        return False


@pytest.mark.skipif(not _installed(), reason="PharmCAT, Java 17 or the GRCh38 reference is not on this machine")
def test_a_real_run_uses_no_network(tmp_path, monkeypatch):
    """A one-site VCF (CYP2C9*3, heterozygous) through the installed tool. The socket guard covers this process; the preprocessor and the jar are kept
    off the network by being handed the positions file and the reference, the two files they would otherwise download."""
    vcf = tmp_path / "one.vcf"
    vcf.write_text("##fileformat=VCFv4.2\n##contig=<ID=chr10,length=133797422>\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
                   "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\nchr10\t94981296\trs1057910\tA\tC\t50\tPASS\t.\tGT\t0/1\n")

    def _no_net(*a, **k):
        raise AssertionError("network use")
    monkeypatch.setattr(socket.socket, "connect", _no_net)
    r = PC.run_pharmcat(str(vcf), "grch38", tmp_path)
    assert r.status == PC.RAN, r.reason
    assert [d["label"] for d in r.genes["CYP2C9"]["diplotypes"]] == ["*1/*3"]


def test_the_result_travels_from_the_pipeline_stage_to_the_report():
    """The whole path: the PGx stage saves `pharmcat_result`, the render stage hands it to `build_html_report` by name, and the report's context
    carries it. A result computed and never handed on rendered as "not installed" on a run where PharmCAT had called 23 genes (2026-12-04)."""
    import inspect
    import re

    from report.assemble import build_html_report
    root = Path(__file__).resolve().parents[2]
    stage = (root / "pipeline" / "stages" / "core_analyses.py").read_text()
    render = (root / "pipeline" / "stages" / "render.py").read_text()
    assert re.search(r'ctx\.save\(locals\(\), \([^)]*"pharmcat_result"', stage)
    assert 'pharmcat_result=ctx.pharmcat_result if "pharmcat_result" in ctx else None' in render
    assert "pharmcat_result" in inspect.signature(build_html_report).parameters


def test_g6pd_is_compared_by_its_word_and_a_diplotype_without_a_phenotype_is_a_call():
    """Found on a render of public HG002 (12-06): G6PD read "Disagrees" for Normal against Normal, because pgx/drug_phenotypes.py codes Normal as NM;
    and CYP4F2's *4/*5 (PharmCAT gives it no phenotype) read "PharmCAT made no call"."""
    run = _run()
    run["genes"]["CYP4F2"] = {"diplotypes": [{"label": "*4/*5", "phenotypes": [], "activity": None}], "phased": False}
    pgx = _pgx(CYP4F2=_gene("NM", "Normal Metabolizer (NM)"))
    pgx["drug_phenotypes"] = {"G6PD": {"phenotype": "Normal", "phenotype_code": "NM"}}
    rows = _rows(pgx, run)
    assert rows["G6PD"]["flag"] == PC.AGREES
    assert rows["CYP4F2"]["flag"] == PC.NOT_COMPARED and "no phenotype" in rows["CYP4F2"]["reason"]
    pgx["drug_phenotypes"] = {"G6PD": {"phenotype": "Deficient with CNSHA", "phenotype_code": "PM"}}
    run["genes"]["G6PD"] = {"diplotypes": [{"label": "Mediterranean/Mediterranean", "phenotypes": ["Deficient"], "activity": None}], "phased": True}
    assert _rows(pgx, run)["G6PD"]["flag"] == PC.DISAGREES, "CNSHA and plain Deficient are told apart"
