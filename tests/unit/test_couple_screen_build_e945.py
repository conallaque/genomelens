# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The couple screen reads each file's own build (2026-12-06, ledger E-945).

`tools/demo/couple_screen.py` loaded the ClinVar table of whatever `--build` said and looked the variants up in it; it never looked at the files. A GRCh37 couple passed with `--build grch38`
matched nothing and printed '0 pathogenic variants in each partner, no shared gene' with exit 0: a clean screen of two carriers. It now reads each file's build from its header, refuses a
mismatch (naming the file), refuses two files on different builds, refuses a header that does not say (unless the caller vouches), refuses to run with no ClinVar table, and says in its result
when only the committed sample subset of ClinVar answered. Nothing here needs the real reference store: the ClinVar loader is replaced by a two-build stand-in.
"""
from __future__ import annotations

import json
import sys

import pytest

from tools import couple_screen as cs

LENGTHS = {"grch37": {"1": 249250621, "7": 159138663}, "grch38": {"1": 248956422, "7": 159345973}}
POS = {"grch37": 117199644, "grch38": 117559590}                      # a CFTR position of each build (the same variant at its own coordinate)


def _vcf(tmp_path, name, build, *, contigs=True, reference=None, header_build=None):
    """A one-record callset, heterozygous for the CFTR variant at `build`'s own coordinate; the header names `header_build` (default: `build`)."""
    hb = header_build or build
    lines = ["##fileformat=VCFv4.2"]
    if reference:
        lines.append(f"##reference={reference}")
    if contigs:
        lines += [f"##contig=<ID={c},length={n}>" for c, n in LENGTHS[hb].items()]
    lines += ["#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1", f"7\t{POS[build]}\t.\tG\tA\t50\tPASS\t.\tGT\t0/1"]
    p = tmp_path / name
    p.write_text("\n".join(lines) + "\n")
    return str(p)


def _rec(pos):
    return {("7", pos, "G", "A"): {"sig": "Pathogenic", "stars": 2, "gene": "CFTR", "condition": "cystic fibrosis", "vc": "single nucleotide variant", "is_vus": 0, "mc": ""}}


@pytest.fixture
def clinvar(monkeypatch):
    """A ClinVar stand-in: one pathogenic CFTR variant at each build's own coordinate; records which builds were loaded."""
    loaded: list[str] = []
    tables = {"grch37": _rec(POS["grch37"]), "grch38": _rec(POS["grch38"])}

    def fake(build):
        loaded.append(build)
        return tables.get(build)
    monkeypatch.setattr(cs, "load_clinvar_table", fake)
    monkeypatch.setattr(cs, "subset_in_use", lambda: False)
    return loaded


@pytest.mark.parametrize("build", ["grch37", "grch38"])
def test_a_pair_on_the_build_it_is_screened_as_is_screened_as_before(tmp_path, clinvar, build):
    a, b = _vcf(tmp_path, "a.vcf", build), _vcf(tmp_path, "b.vcf", build)
    r = cs.screen(a, b, build=build)
    assert [s["gene"] for s in r["shared_recessive"]] == ["CFTR"] and r["n_plp_partner_a"] == r["n_plp_partner_b"] == 1
    assert r["build"] == build and r["build_check"] == {"partner A": build, "partner B": build}
    assert r["clinvar_table"] == {"build": build, "records": 1, "sample_subset_only": False}
    assert clinvar == [build]


@pytest.mark.parametrize("own,asked", [("grch37", "grch38"), ("grch38", "grch37")])
def test_a_pair_passed_as_the_other_build_is_refused_and_never_reads_as_clean(tmp_path, clinvar, own, asked):
    a, b = _vcf(tmp_path, "a.vcf", own), _vcf(tmp_path, "b.vcf", own)
    with pytest.raises(cs.ScreenRefused) as e:
        cs.screen(a, b, build=asked)
    msg = str(e.value)
    assert f"is on {own}" in msg and f"as {asked}" in msg and "a.vcf" in msg and "E-945" in msg and f"--build {own}" in msg
    assert clinvar == [], "refused before any ClinVar table was read or any variant looked up"


@pytest.mark.parametrize("asked", ["grch37", "grch38"])
def test_two_files_on_different_builds_are_refused_whichever_build_is_named(tmp_path, clinvar, asked):
    a, b = _vcf(tmp_path, "a.vcf", "grch37"), _vcf(tmp_path, "b.vcf", "grch38")
    with pytest.raises(cs.ScreenRefused, match="different builds"):
        cs.screen(a, b, build=asked)
    assert clinvar == []


def test_the_child_file_is_checked_as_well(tmp_path, clinvar):
    a, b = _vcf(tmp_path, "a.vcf", "grch38"), _vcf(tmp_path, "b.vcf", "grch38")
    c = _vcf(tmp_path, "child.vcf", "grch37")
    with pytest.raises(cs.ScreenRefused, match="different builds|child"):
        cs.screen(a, b, build="grch38", child=c)
    assert clinvar == []


def test_a_header_that_does_not_say_its_build_is_refused_unless_the_caller_vouches(tmp_path, clinvar):
    a, b = _vcf(tmp_path, "a.vcf", "grch38", contigs=False), _vcf(tmp_path, "b.vcf", "grch38", contigs=False)
    with pytest.raises(cs.ScreenRefused, match="does not say its build"):
        cs.screen(a, b, build="grch38")
    assert clinvar == []
    r = cs.screen(a, b, build="grch38", trust_build=True)
    assert r["build_check"] == {"partner A": "unverified (grch38 trusted)", "partner B": "unverified (grch38 trusted)"} and len(r["shared_recessive"]) == 1


def test_vouching_does_not_excuse_a_file_whose_header_names_the_other_build(tmp_path, clinvar):
    a, b = _vcf(tmp_path, "a.vcf", "grch37"), _vcf(tmp_path, "b.vcf", "grch37")
    with pytest.raises(cs.ScreenRefused, match="is on grch37"):
        cs.screen(a, b, build="grch38", trust_build=True)


def test_the_reference_line_is_read_when_the_header_has_no_contig_lengths(tmp_path, clinvar):
    a = _vcf(tmp_path, "a.vcf", "grch38", contigs=False, reference="file:///refs/GRCh38.fa")
    b = _vcf(tmp_path, "b.vcf", "grch38", contigs=False, reference="file:///refs/hg38.fa")
    assert cs.screen(a, b, build="grch38")["build_check"] == {"partner A": "grch38", "partner B": "grch38"}
    with pytest.raises(cs.ScreenRefused):
        cs.screen(a, b, build="grch37")


@pytest.mark.parametrize("spelling,expected", [("grch37", "grch37"), ("hg19", "grch37"), ("b37", "grch37"), ("GRCh37", "grch37"), ("HG19", "grch37"),
                                               ("grch38", "grch38"), ("hg38", "grch38"), ("GRCh38", "grch38")])
def test_every_usual_spelling_of_a_build_is_accepted(spelling, expected):
    assert cs.canonical_build(spelling) == expected


@pytest.mark.parametrize("bad", ["", "hg39", "grch36", "build38", None])
def test_anything_else_is_refused_not_guessed(bad):
    with pytest.raises(cs.ScreenRefused, match="--build must name"):
        cs.canonical_build(bad)


def test_the_old_spelling_of_the_build_now_finds_its_table(tmp_path, clinvar):
    a, b = _vcf(tmp_path, "a.vcf", "grch37"), _vcf(tmp_path, "b.vcf", "grch37")
    r = cs.screen(a, b, build="hg19")
    assert r["build"] == "grch37" and clinvar == ["grch37"] and len(r["shared_recessive"]) == 1       # `--build hg19` used to look for clinvar_plp_hg19, find nothing and read as clean


def test_no_clinvar_table_is_a_refusal_and_not_a_clean_screen(tmp_path, monkeypatch):
    monkeypatch.setattr(cs, "load_clinvar_table", lambda build: None)
    monkeypatch.setattr(cs, "subset_in_use", lambda: False)
    a, b = _vcf(tmp_path, "a.vcf", "grch38"), _vcf(tmp_path, "b.vcf", "grch38")
    with pytest.raises(cs.ScreenRefused, match="no ClinVar table for grch38"):
        cs.screen(a, b, build="grch38")


def test_a_run_on_the_committed_sample_subset_says_so_in_its_result_and_on_stderr(tmp_path, clinvar, monkeypatch, capsys):
    monkeypatch.setattr(cs, "subset_in_use", lambda: True)
    a, b = _vcf(tmp_path, "a.vcf", "grch38"), _vcf(tmp_path, "b.vcf", "grch38")
    r = cs.screen(a, b, build="grch38")
    assert r["clinvar_table"]["sample_subset_only"] is True
    assert r["limitations"][0].startswith("THIS RAN AGAINST THE COMMITTED SAMPLE SUBSET OF CLINVAR (1 records), NOT THE FULL grch38 TABLE")
    monkeypatch.setattr(sys, "argv", ["couple_screen", a, b, "--build", "grch38"])
    assert cs.main() == 0
    assert "WARNING: THIS RAN AGAINST THE COMMITTED SAMPLE SUBSET" in capsys.readouterr().err


def test_the_command_line_refuses_with_exit_2_prints_nothing_and_writes_nothing(tmp_path, clinvar, monkeypatch, capsys):
    a, b = _vcf(tmp_path, "a.vcf", "grch37"), _vcf(tmp_path, "b.vcf", "grch37")
    out = tmp_path / "out"
    monkeypatch.setattr(sys, "argv", ["couple_screen", a, b, "--build", "grch38", "--out", str(out)])
    assert cs.main() == 2
    cap = capsys.readouterr()
    assert cap.out == "" and cap.err.startswith("REFUSED:") and "is on grch37" in cap.err
    assert not out.exists(), "a refused screen writes no couple_screen.json"


def test_the_command_line_with_the_right_build_still_writes_its_result(tmp_path, clinvar, monkeypatch, capsys):
    a, b = _vcf(tmp_path, "a.vcf", "grch37"), _vcf(tmp_path, "b.vcf", "grch37")
    out = tmp_path / "out"
    monkeypatch.setattr(sys, "argv", ["couple_screen", a, b, "--build", "hg19", "--out", str(out)])
    assert cs.main() == 0
    r = json.loads((out / "couple_screen.json").read_text())
    assert r["build"] == "grch37" and [s["gene"] for s in r["shared_recessive"]] == ["CFTR"] and r["build_check"]["partner A"] == "grch37"
    assert '"shared_recessive"' in capsys.readouterr().out


def test_trust_build_is_a_command_line_flag(tmp_path, clinvar, monkeypatch, capsys):
    a, b = _vcf(tmp_path, "a.vcf", "grch38", contigs=False), _vcf(tmp_path, "b.vcf", "grch38", contigs=False)
    monkeypatch.setattr(sys, "argv", ["couple_screen", a, b, "--build", "grch38"])
    assert cs.main() == 2 and "does not say its build" in capsys.readouterr().err
    monkeypatch.setattr(sys, "argv", ["couple_screen", a, b, "--build", "grch38", "--trust-build"])
    assert cs.main() == 0


def test_the_old_module_name_is_the_same_module():
    from tools.demo import couple_screen as moved
    assert cs is moved and cs.ScreenRefused is moved.ScreenRefused
