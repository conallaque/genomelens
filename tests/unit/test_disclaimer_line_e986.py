# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E-986: wherever the research-use statement (E-983) is, the disclaimer line sits directly below it (the author, 12-09: "never medical advice",
"not clinically validated. research grade", "use at your own risk, im not liable"): in `--help`, in every page's note and fixed-page footer,
and in the JSON as the field `disclaimer` beside `use_statement`."""
from __future__ import annotations

import ast
from pathlib import Path

from core import artifact_emission as ae
from core import use_statement as U

ROOT = Path(__file__).resolve().parents[2]
S = "For Research Use Only — Not for Clinical Decision-Making"
D = ("Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a "
     "certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts "
     "no liability for decisions made from these results (see LICENSE Sections 18–19).")


def _flat(text: str) -> str:
    return " ".join(text.split())


def test_the_disclaimer_is_exact():
    assert U.DISCLAIMER == D and U.DISCLAIMER_FIELD == "disclaimer"


def test_the_help_of_every_command_has_it_directly_below_the_statement():
    from cli import build_parser
    h = _flat(build_parser().format_help())
    assert f"{S} {D}" in h
    doc = _flat(ast.get_docstring(ast.parse((ROOT / "genomelens.py").read_text())))
    assert f"{S} {D}" in doc


def test_a_page_note_has_it_directly_below_the_statement_and_keeps_its_disclaimer():
    out = U.add_to_html('<html><body><main><div class="disc">not medical advice</div></main></body></html>')
    assert out.count(S) == 1 and out.count(D) == 1
    assert out.index(S) < out.index(D) < out.index("not medical advice")
    assert out[out.index(S) + len(S):].startswith('<span class="ruo-disclaimer"')
    assert U.add_to_html(out) == out


def test_every_fixed_page_footer_has_it_directly_below_the_statement():
    sheets = ''.join(f'<section class="sheet"><div class="foot"><div>Illustrative model &middot; not clinical or financial advice</div>'
                     f'<div>{i} / 2</div></div></section>' for i in (1, 2))
    out = U.add_to_html(f"<html><body><main>{sheets}</main></body></html>")
    assert out.count(S) == 2 and out.count(D) == 2 and out.count("not clinical or financial advice") == 2
    for part in out.split(S)[1:]:
        assert part.startswith('</span><span class="ruo-disclaimer"') and part.index(D) < part.index("not clinical or financial advice")


def test_the_write_boundary_puts_it_on_a_page(tmp_path):
    ae.reset()
    ae.establish(established_by="e986", classification=ae.DataClassification.PRIVATE_PERSONAL, private_roots=[tmp_path])
    try:
        page = ae.emit_text(tmp_path / "r.html", "<html><body><main><h1>R</h1></main></body></html>", writer_id="e986",
                            artifact_kind=ae.ArtifactKind.HTML_REPORT).read_text()
    finally:
        ae.reset()
    assert page.index(S) < page.index(D)


def test_the_json_outputs_carry_it_beside_the_use_statement():
    d = {"metadata": {"genome": "x"}, "a": 1}
    U.add_to_json(d["metadata"])
    U.add_to_json(d)
    assert d["metadata"] == {"genome": "x", "use_statement": S, "disclaimer": D}
    assert d == {"metadata": d["metadata"], "a": 1, "use_statement": S, "disclaimer": D}
    assert list(d)[-2:] == ["use_statement", "disclaimer"]
