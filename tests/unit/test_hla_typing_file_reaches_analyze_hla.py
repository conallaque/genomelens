# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A `--hla-typing` file that says "direct" reaches the HLA analysis, not only the allergy section (lane B, phase 3; follow-up 4 of B13).

THE GAP. The flag's file was read by the allergy section alone (stage 20). `analyze_hla` (stage 10) took a direct typing only from T1K on the reads, so a person's clinical result, such as HLA-B*58:01 positive, reached the
allergy page and never the HLA section, the emergency card or the HLA economics row. For B*58:01 that is the only way the row is ever reached: no SNP is a valid tag outside East Asian ancestry. Stage 3 even skipped
T1K whenever a file was given, so the file was the one source and went nowhere.

NOW: stage 10 passes a `"method": "direct"` file to `analyze_hla` as its direct typing, where it answers each allele it lists both copies of, present or absent, and outranks a typing computed from the reads. An `imputed`
file is not direct and stays with the allergy section, which labels it; a file that cannot be used is dropped there without a word (stage 20 reports why). SYNTHETIC files only; no genome is read.
"""
from __future__ import annotations

import json

import pandas as pd
import pytest

import cli
from core.person_attribute import observed
from econ.totals import health_economics as he
from pipeline.context import RunContext
from pipeline.stages import wellness as W

#: the stage's other analyzers are not under test and several need a whole pipeline's context
_OTHER_ANALYZERS = ("analyze_wellness", "analyze_local_ancestry", "analyze_mr", "analyze_nutrition", "analyze_phewas", "analyze_reproductive", "analyze_exercise",
                    "analyze_genetic_age", "detect_roh", "simulate_pgx", "compare_bloodwork")
B5801 = "HLA-B*58:01"
PERSON = {"age": 55.0, "sex": "male"}


def typing(alleles, method="direct", **extra):
    return {"alleles": alleles, "method": method, "resolution": "two_field", "source": "a laboratory, accession 1", **extra}


@pytest.fixture
def stage(monkeypatch, tmp_path):
    for name in _OTHER_ANALYZERS:
        monkeypatch.setattr(W, name, None)
    monkeypatch.setattr(W, "emit_json", lambda *a, **k: None)             # artifact emission needs a whole run's privacy classification

    def run(content=None, *, raw=None, **extra):
        path = tmp_path / "typing.json"
        if raw is not None:
            path.write_text(raw)
        elif content is not None:
            path.write_text(json.dumps(content))
        args = cli.build_parser().parse_args([str(tmp_path / "x.vcf")])
        args.hla_typing = str(path) if (raw is not None or content is not None) else None
        ctx = RunContext(args)
        df = pd.DataFrame({"chrom": ["1"], "pos": [100], "genotype": ["AA"]}, index=["rs1"])
        df.index.name = "rsid"
        ctx.snps_df = df
        for k in ("ancestry_result", "apoe_genotype", "carrier_result", "pgx_result", "prs_result", "wellness_result"):
            setattr(ctx, k, None)
        for k in ("qc_result", "mt_result", "y_result", "tier1_results"):
            setattr(ctx, k, {})
        ctx.output_path = tmp_path / "report.html"
        for k, v in extra.items():
            setattr(ctx, k, v)
        W.run(ctx)
        return ctx.hla_result

    return run


def row(result, allele=B5801):
    return next(a for a in result["alleles"] if a["allele"] == allele)


# ── the file answers the alleles it covers ──────────────────────────────────────────────────────

def test_a_direct_typing_positive_for_b5801_reaches_the_hla_result_as_a_direct_carrier(stage):
    r = row(res := stage(typing(["B*58:01", "B*07:02"])))
    assert (r["status"], r["dosage"], r["confidence"], r["typing_method"]) == ("carrier (heterozygous)", 1, "direct typing", "direct")
    assert r["typing_source"] == "a laboratory, accession 1" and r["typed_alleles"] == ["B*58:01", "B*07:02"]
    assert B5801 in res["carrier_alleles"] and res["direct_typing"]["source"] == "a laboratory, accession 1"


def test_a_direct_typing_that_lacks_the_allele_says_negative_which_no_tag_can(stage):
    res = stage(typing(["B*07:02", "B*40:01"]))
    r = row(res)
    assert (r["status"], r["dosage"], r["typing_method"]) == ("negative", 0, "direct") and B5801 not in res["carrier_alleles"]


def test_the_allele_may_be_written_with_or_without_the_hla_prefix(stage):
    assert row(stage(typing(["HLA-B*58:01", "HLA-B*07:02"])))["status"] == "carrier (heterozygous)"


def test_both_copies_of_a_locus_are_needed_or_the_allele_is_not_answered(stage):
    """One allele listed at B could be a homozygote or an incomplete result: the file does not answer, and the tag-based row stands (as it does for T1K)."""
    res = stage(typing(["B*58:01"]))
    assert row(res).get("typing_method") is None and res["direct_typing"]["n_answered"] == 0 and B5801 not in res["carrier_alleles"]


def test_no_file_gives_no_direct_typing_and_the_tag_based_result_as_before(stage):
    res = stage()
    assert res["direct_typing"] is None and row(res).get("typing_method") is None and res["carrier_alleles"] == []


# ── what is not accepted ────────────────────────────────────────────────────────────────────────

def test_an_imputed_typing_is_not_a_direct_one_and_is_left_to_the_allergy_section(stage):
    res = stage(typing(["B*58:01", "B*07:02"], method="imputed"))
    assert res["direct_typing"] is None and B5801 not in res["carrier_alleles"]


@pytest.mark.parametrize("raw", ["not json", "[]", '{"alleles": []}', '{"alleles": ["B*58:01"]}', '{"alleles": ["B58:01"], "method": "direct"}'])
def test_a_file_that_cannot_be_used_is_dropped_without_stopping_the_stage(stage, raw):
    res = stage(raw=raw)
    assert res is not None and res["direct_typing"] is None


def test_a_missing_file_path_is_dropped_without_stopping_the_stage():
    assert W._supplied_direct_hla_typing(None) is None and W._supplied_direct_hla_typing("") is None
    assert W._supplied_direct_hla_typing("/nonexistent/typing.json") is None


# ── precedence ──────────────────────────────────────────────────────────────────────────────────

def test_a_typing_the_person_supplied_outranks_one_computed_from_the_reads(stage):
    from_reads = typing(["B*58:01", "B*07:02"], source="T1K on this alignment: computational, not a laboratory result")
    res = stage(typing(["B*07:02", "B*40:01"]), hla_from_reads=from_reads)
    r = row(res)
    assert r["status"] == "negative" and r["typing_source"] == "a laboratory, accession 1" and B5801 not in res["carrier_alleles"]
    assert row(stage(None, hla_from_reads=from_reads))["status"] == "carrier (heterozygous)", "with no file the reads' typing still answers"


# ── what the typed allele now reaches ───────────────────────────────────────────────────────────

def test_a_typed_b5801_reaches_the_hla_economics_row_and_without_the_file_it_cannot(stage):
    """B*58:01 has no valid tag outside East Asian ancestry, so the row exists only through a direct typing."""
    ancestry = observed("ancestry", "East Asian", "matched in the ancestry result")
    typed = he._hla_findings(stage(typing(["B*58:01", "B*07:02"])), ancestry=ancestry, person=PERSON)
    assert [r["gene"] for r in typed] == [B5801] and typed[0]["outcome_value"] is not None, "valued inside the published stratum, as B13 built it"
    assert he._hla_findings(stage(), ancestry=ancestry, person=PERSON) == []


def test_the_flag_says_what_it_now_does():
    help_text = cli.build_parser().format_help()
    assert "direct" in help_text and "emergency card" in help_text and "imputed" in help_text
    from core.capability_matrix import matrix
    assert any("takes the place of T1K" in str(row["limitation"]) for row in matrix())


@pytest.mark.parametrize("raw", ["[]", '"B*58:01"', "7", "null", '[{"alleles": ["B*58:01"], "method": "direct"}]'])
def test_valid_json_that_is_not_an_object_is_reported_and_dropped_not_raised(tmp_path, raw):
    """Found by this wiring's first test: `load_typing_inputs` caught only OSError and ValueError, so a list raised AttributeError out of stage 20's allergy block and, once stage 10 also
    read the file, out of the HLA analysis too. The function promises that a file that cannot be used is reported and dropped."""
    from risk.allergy_genetics import load_typing_inputs
    path = tmp_path / "t.json"
    path.write_text(raw)
    hla, cn, problems = load_typing_inputs(str(path), None)
    assert hla is None and cn is None and len(problems) == 1 and "--hla-typing" in problems[0]
    assert W._supplied_direct_hla_typing(str(path)) is None
