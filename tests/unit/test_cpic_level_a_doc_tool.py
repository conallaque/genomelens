# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The CPIC coverage document is written by a developer tool, not by the product module (lane B, B17; found by `test_artifact_emission_boundary`, 2026-11-25).

THE DEFECT. `econ/pathways/pgx/cpic_level_a.py` ended in an `if __name__ == "__main__":` block that wrote `docs/CPIC_LEVEL_A_COVERAGE.md` with `Path.write_text`. The artifact emission audit counts a raw
write in a production module as a bypass of the emission policy, so two tests of that audit failed on the commit that added the module (the batch-2 snapshot's B17 and its copy in the HLA identity
branch); B17's own focused test run did not include them. NOW: the writer is `tools/dev/cpic_level_a_doc.py` (a developer tool is not production), and the module writes nothing. SYNTHETIC: no genome is read.
"""
from __future__ import annotations

import ast
from pathlib import Path

from econ.pathways.pgx import cpic_level_a as C
from tools.dev import cpic_level_a_doc as tool

ROOT = Path(__file__).resolve().parents[2]


def test_the_product_module_calls_no_file_writer():
    """The cause, pinned by name: no write call and no writable open in the module."""
    tree = ast.parse((ROOT / "econ" / "pathways" / "pgx" / "cpic_level_a.py").read_text(encoding="utf-8"))
    names = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Call):
            fn = node.func
            names.add(fn.attr if isinstance(fn, ast.Attribute) else getattr(fn, "id", ""))
    assert not names & {"write_text", "write_bytes", "write", "dump", "open"}, names & {"write_text", "write_bytes", "write", "dump", "open"}
    assert not [n for n in ast.walk(tree) if isinstance(n, ast.If) and "__main__" in ast.unparse(n.test)], "no script block: a product module is imported, not run"


def test_the_emission_audit_finds_no_raw_write_in_the_module():
    from core import artifact_emission as ae
    sites = ae.discover_write_sites(ROOT)
    assert [s for s in sites["bypasses"] if s["file"] == "econ/pathways/pgx/cpic_level_a.py"] == []


def test_the_tool_checks_the_committed_document():
    assert tool.main(["--check"]) == 0


def test_the_tool_writes_exactly_the_modules_text_and_check_notices_a_stale_copy(tmp_path, capsys):
    out = tmp_path / "doc.md"
    assert tool.main(["--check", "--out", str(out)]) == 1, "a missing document is stale"
    assert tool.main(["--out", str(out)]) == 0 and out.read_text(encoding="utf-8") == C.markdown()
    assert tool.main(["--check", "--out", str(out)]) == 0
    out.write_text(out.read_text(encoding="utf-8") + "x", encoding="utf-8")
    assert tool.main(["--check", "--out", str(out)]) == 1
    printed = capsys.readouterr().out
    assert printed.count("stale") == 2 and "fresh" in printed and "wrote" in printed


def test_the_tool_is_not_a_product_file():
    from core import artifact_emission as ae
    assert not ae._is_production_file("tools/dev/cpic_level_a_doc.py") and ae._is_production_file("econ/pathways/pgx/cpic_level_a.py")
