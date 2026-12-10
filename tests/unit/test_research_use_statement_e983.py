# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E-983: every user-facing output carries "For Research Use Only — Not for Clinical Decision-Making" (the license's Section 18; the author, "Before release").

The help of each command, every HTML page (put on at the one write boundary, `core/artifact_emission.py::emit_text`) and the two main JSON outputs."""
from __future__ import annotations

import ast
from pathlib import Path

from core import artifact_emission as ae
from core import use_statement as U

ROOT = Path(__file__).resolve().parents[2]
S = "For Research Use Only — Not for Clinical Decision-Making"


def test_the_statement_is_exact():
    assert U.USE_STATEMENT == S and "—" in S


def test_help_of_every_command_carries_it():
    from cli import build_parser
    assert S in build_parser().format_help(), "analyze.py and dna-analyze print this parser's help"
    doc = ast.get_docstring(ast.parse((ROOT / "genomelens.py").read_text()))
    assert S in doc, "genomelens.py --help prints its docstring"


def test_a_page_gets_it_once_inside_its_main_landmark_and_keeps_its_disclaimer():
    page = '<html><body><header>h</header><main class="wrap"><div class="disc">not medical advice</div></main></body></html>'
    out = U.add_to_html(page)
    assert out.count(S) == 1 and out.index("<main") < out.index(S) < out.index("not medical advice")
    assert "not medical advice" in out and U.add_to_html(out) == out
    assert U.add_to_html("<html><body><p>x</p></body></html>").index(S) > 0
    assert U.add_to_html("a fragment, not a page") == "a fragment, not a page"


def test_a_fixed_page_document_gets_it_in_every_page_footer_not_as_a_new_block():
    sheets = ''.join(f'<section class="sheet"><p>page {i}</p><div class="foot"><div>Illustrative model &middot; not clinical or financial advice'
                     f'<div class="state">s</div></div><div>{i} / 2</div></div></section>' for i in (1, 2))
    out = U.add_to_html(f"<html><body><main>{sheets}</main></body></html>")
    assert out.count(S) == 2 and 'role="note"' not in out
    assert out.count("not clinical or financial advice") == 2


def test_the_write_boundary_puts_it_on_every_html_file_and_on_no_other(tmp_path):
    ae.reset()
    ae.establish(established_by="e983", classification=ae.DataClassification.PRIVATE_PERSONAL, private_roots=[tmp_path])
    try:
        page = ae.emit_text(tmp_path / "report.html", "<html><body><main><h1>Report</h1></main></body></html>",
                            writer_id="e983", artifact_kind=ae.ArtifactKind.HTML_REPORT)
        text = ae.emit_text(tmp_path / "notes.txt", "plain", writer_id="e983", artifact_kind=ae.ArtifactKind.HTML_REPORT)
    finally:
        ae.reset()
    assert S in page.read_text() and text.read_text() == "plain"


def test_the_main_json_outputs_carry_it_as_a_field_of_their_own():
    d = {"metadata": {"genome": "x"}, "a": 1}
    U.add_to_json(d["metadata"])
    U.add_to_json(d)
    D = U.DISCLAIMER                     # E-986: the disclaimer field beside it
    assert d == {"metadata": {"genome": "x", "use_statement": S, "disclaimer": D}, "a": 1, "use_statement": S, "disclaimer": D}
    econ = (ROOT / "pipeline" / "stages" / "economic_outputs.py").read_text()
    tier1 = (ROOT / "pipeline" / "stages" / "wellness.py").read_text()
    assert '_ruo(_pdoc["metadata"])' in econ and "_ruo(_pdoc)" in econ, "the economics payload: its metadata and its top level"
    assert "_ruo(tier1_summary)" in tier1, "tier1_results.json, the main results file"
