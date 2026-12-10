# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E13 (ledger E-313, found while preparing the reference-data reviewer's brief on 2026-11-25): a count in the report header was typed by hand.

The header of every report said "a curated variant database (400 SNPs)" while `data/snp_database.json` held 609 rows. The sentence now counts the table it describes, and
no reader-facing source of the report may type a count of SNPs again. Each test fails on the code at the E12 tip. Synthetic inputs only; nothing here reads a genome.

E44 (ledger E-332, review round R8-11) carries the rule from SNPs to markers, genes and variants and from the report's own files to the ancestry, risk and wellness packages: the local-ancestry
limitation said "~14 markers" while the panel has 12, and the header called 609 rows "SNPs" when 12 of them are not single-nucleotide variants (it says "variants" now). The scan reads the string
literals of the code (not its comments or docstrings), so it finds what a reader can see and nothing else."""
from __future__ import annotations

import ast
import contextlib
import importlib.util
import io
import json
import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]


@pytest.fixture(scope="module")
def assemble():
    with contextlib.redirect_stdout(io.StringIO()):
        from report import assemble as module
    return module


def _header(assemble) -> str:
    return assemble._page_header(ai_tier_note="", dna_filename="t", qc_chip="", report_date="d")


def test_the_header_states_the_size_of_the_curated_table_it_integrates(assemble):
    rows = len(json.loads((ROOT / "data" / "snp_database.json").read_text(encoding="utf-8")))
    header = _header(assemble)
    assert f"curated variant database ({rows} variants)" in header
    assert "(400 SNPs)" not in header


def test_the_count_follows_the_table_not_a_number_in_the_sentence(assemble, tmp_path, monkeypatch):
    small = tmp_path / "snp_database.json"
    small.write_text(json.dumps({"rs1": {}, "rs2": {}, "rs3": {}}), encoding="utf-8")
    monkeypatch.setattr("core.tier1.DB_PATH", small)
    assert "curated variant database (3 variants)" in _header(assemble)


def test_no_reader_facing_source_types_a_count_of_snps_by_hand():
    typed = []
    for path in [*(ROOT / "report").rglob("*.py"), ROOT / "core" / "pdf_export.py"]:
        for number, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
            if re.search(r"\b\d{2,4} (?:curated )?SNPs\b", line):
                typed.append(f"{path.relative_to(ROOT)}:{number}: {line.strip()[:90]}")
    assert not typed, "a count of SNPs a reader sees must come from the table:\n" + "\n".join(typed)


#: a number of two to four digits typed before the noun it counts: "14 markers", "38 genes", "609 variants"
_TYPED_COUNT = re.compile(r"(?<![\w.,])(\d{2,4}) (?:curated |panel |common |rare |pathogenic |known |named |AIM )?(?:SNPs|SNP|variants|markers|genes)\b")
_READER_FACING = ("report", "ancestry", "risk", "wellness", "core/pdf_export.py")
#: A count that a cited paper itself printed, quoted with the paper, is not a count of this program's tables: (file, the text that types it) -> the paper that prints it.
#: Dale 2017's abstract (PubMed 28500271, doi 10.1161/CIRCULATIONAHA.116.026560) says "Ninety-seven independent single-nucleotide polymorphisms for BMI" were the instrument of the analysis the two lines quote.
_QUOTED_FROM_A_SOURCE = {("risk/mendelian_randomization.py", "97 variants for body mass index"): "Dale 2017, Circulation, PMID 28500271"}


def typed_counts(source: str) -> list[tuple[int, str]]:
    """The string literals of `source`, docstrings left out, that type a count of markers, genes, variants or SNPs: (line, text around it)."""
    tree = ast.parse(source)
    docstrings = {id(n.body[0].value) for n in ast.walk(tree)
                  if isinstance(n, ast.Module | ast.ClassDef | ast.FunctionDef | ast.AsyncFunctionDef) and n.body
                  and isinstance(n.body[0], ast.Expr) and isinstance(n.body[0].value, ast.Constant) and isinstance(n.body[0].value.value, str)}
    found = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, str) and id(node) not in docstrings and (m := _TYPED_COUNT.search(node.value)):
            found.append((node.lineno, node.value[max(0, m.start() - 30): m.end() + 20].replace("\n", " ")))
    return found


def test_the_scan_sees_a_typed_count_in_a_string_and_not_in_a_docstring_or_a_computed_one():
    source = ('"""A module that names 14 markers in its docstring."""\n'
              'def f(n):\n    """38 genes here too."""\n    a = "Based on a small panel (14 markers)."\n    b = f"a database of {n} variants"\n    c = "609 variants, said in a string"\n    return a, b, c\n')
    assert [text for _line, text in typed_counts(source)] == ["Based on a small panel (14 markers).", "609 variants, said in a string"]


def test_no_reader_facing_string_types_a_count_of_markers_genes_variants_or_snps():
    typed, scanned = [], 0
    for entry in _READER_FACING:
        path = ROOT / entry
        assert path.exists(), f"{entry} is named as reader-facing and is not there"
        for file in [path] if path.is_file() else sorted(path.rglob("*.py")):
            scanned += 1
            typed += [f"{file.relative_to(ROOT)}:{line}: {text}" for line, text in typed_counts(file.read_text(encoding="utf-8"))]
    assert set(_READER_FACING) == {"report", "ancestry", "risk", "wellness", "core/pdf_export.py"} and scanned > 150, f"the scan must keep its reach ({scanned} files)"
    typed = [t for t in typed if not any(t.startswith(file + ":") and phrase in t for file, phrase in _QUOTED_FROM_A_SOURCE)]
    assert not typed, "a count a reader sees must come from the table it counts:\n" + "\n".join(typed)


def test_a_count_quoted_from_a_source_is_still_in_the_file_that_quotes_it_and_names_the_paper():
    for (file, phrase), paper in _QUOTED_FROM_A_SOURCE.items():
        assert phrase in (ROOT / file).read_text(encoding="utf-8") and "PMID" in paper, f"{file}: the exemption for {phrase!r} is stale or names no paper"


def _aim_test_helpers():
    spec = importlib.util.spec_from_file_location("test_ancestry_aim_evidence", ROOT / "tests" / "unit" / "test_ancestry_aim_evidence.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_the_local_ancestry_limitation_counts_the_panel_it_describes(monkeypatch):
    from ancestry import local as la
    helper = _aim_test_helpers()
    full = la.analyze_local_ancestry(helper._frame([(r, None, "wgs_refblock", 0) for r in helper.AIMS], variant_only=False))
    assert f"small AIM panel ({len(helper.AIMS)} markers)" in full["limitations"] and "~14" not in full["limitations"]
    three = {k: la.AIMS_PRIORS[k] for k in helper.AIMS[:3]}
    monkeypatch.setattr(la, "AIMS_PRIORS", three)
    small = la.analyze_local_ancestry(helper._frame([(r, None, "wgs_refblock", 0) for r in three], variant_only=False))
    assert "small AIM panel (3 markers)" in small["limitations"], "the sentence follows the panel, not a number in the code"
