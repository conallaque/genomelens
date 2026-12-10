# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A research value never renders without its model-grade line, on any surface (project, 2026-11-02).

SYNTHETIC TEST FIXTURE -- NOT A REAL PERSON. Each genome is one hand-made ClinVar row for a gene the pediatric registry names (the
helpers are those of test_payer_cost_every_surface.py); no real genome is involved.

THE RATCHET, BY ENTITY, NOT BY SURFACE NAME. Every figure a renderer prints is anchored to its canonical entity (report/econ_anchor.py).
For a row that carries a model-grade line, every place its value is anchored, in every artifact rendered from the payload, must sit in
a row whose text holds that line. A new surface that prints the value without the line fails here without anyone having to list it.
Three rows stand for the three kinds of label: a graded developmental model, a graded research-grade model, and an analyst scenario.
The payload carries the line in the row's context and the appendix entry for the run; the HEOR dossier prints that appendix.
"""
from __future__ import annotations

import contextlib
import html as _html
import io

import pytest

from econ import modeled_total as MT
from econ.qualification import grade_labels as GL
from report import economic_editions as ED
from report import model_grade_line as MGL
from tests.unit import test_payer_cost_every_surface as T
from tools import econ_parity as ep

#: a developmental model, a research-grade model not externally validated, an analyst scenario
SAMPLES = ("carrier_ped_ped048", "carrier_ped_ped005", "carrier_ped_ped001")


@pytest.fixture(scope="module", params=SAMPLES)
def rendered(request):
    key = request.param
    cv = next(c for c in MT.CARRIER_VALUES if c.key == key)
    with contextlib.redirect_stdout(io.StringIO()):
        econ, r, p = T._run(*T._genome(cv))
        arts = T._artifacts(econ, p)
    return key, GL.label(key), r, p, arts


def _has_line(rec: dict, text: str) -> bool:
    """The full line, or the short form that a narrow table cell prints (the full line is on the same genome's cards and tiles)."""
    return rec["line"] in text or rec["short"] in text


def _anchored_values(html: str, key: str):
    """(doc, anchor node) for each anchored primary value of the row `key` (not one of its components)."""
    doc = ep._Doc(html)
    return doc, [a for a in doc.nodes
                 if a.attrs.get("data-econ-id", "").endswith(f":{key}") and a.attrs.get("data-econ-key") and not a.attrs.get("data-econ-c")]


def test_every_anchored_value_of_a_labeled_row_has_its_line_in_its_row(rendered):
    key, rec, _r, _p, arts = rendered
    n, bad = 0, []
    for name, html in arts.items():
        doc, nodes = _anchored_values(html, key)
        for a in nodes:
            k = a.attrs["data-econ-key"]
            row = a
            while row is not None and k not in row.attrs.get("data-econ-row", "").split():
                row = row.parent
            n += 1
            if row is None or not _has_line(rec, _html.unescape(doc.text[row.start:row.end])):
                bad.append((name, doc.text[a.start:a.end]))
    assert not bad, f"a value printed without its model-grade line: {bad}"
    assert n >= 1 or key != SAMPLES[0], f"anti-vacuity: {key} is anchored somewhere"


def test_every_artifact_that_prints_the_row_prints_its_line(rendered):
    """A row not classed as an opportunity item prints only in the modeled-total section and the canonical summary, and not anchored in
    every place; where the condition's name appears, the line must too."""
    key, rec, _r, _p, arts = rendered
    names = _html.unescape(rec["condition"])[:24]
    printed = [n for n, html in arts.items() if names in _html.unescape(html)]
    assert {"modeled_total", "canonical_summary"} <= set(printed), f"anti-vacuity: {key} prints in the modeled-total section ({printed})"
    for n in printed:
        assert _has_line(rec, _html.unescape(arts[n])), (key, n)


def test_the_line_is_in_the_page_body_color_and_smaller_than_the_text_around_it(rendered):
    _k, rec, _r, _p, arts = rendered
    n = 0
    for name, html in arts.items():
        for part in html.split('class="model-grade"')[1:]:
            tag = part[:part.index(">")]
            n += 1
            assert "color:" not in tag, f"{name}: a faint gray line under a bold figure is easy to miss on a laptop"
            assert "font-size:" in tag and f'data-model-grade="{rec["level"]}"' in tag, name
    assert n >= 2, "anti-vacuity: the line is printed on more than one surface"


def test_the_payload_carries_the_line_in_the_rows_context_and_the_appendix_entry(rendered):
    key, rec, r, p, _arts = rendered
    ctxs = [x.get("context") or {} for x in p.qualified_economics["results"]]
    assert any(c.get("model_grade") == rec["line"] and c.get("model_grade_level") == rec["level"] for c in ctxs)
    entry = next(g for g in p.model_grades if g["registry_id"] == rec["registry_id"])
    assert entry["line"] == rec["line"] and entry["level"] == rec["level"]
    row = next(d for d in list(r["modeled_total"].get("decisions") or ()) + list(r["modeled_total"].get("conditional") or ())
               if d["decision"] == key)
    assert row["model_grade"] == rec


def _appendix_checks(rec, entry, text):
    assert rec["line"] in text
    for x in entry.get("unsourced_drivers", []) + entry.get("sign_crossing", []):
        assert x["name"] in text and x["key"] in text, "the plain name and the raw key are both in the appendix"
    if rec["level"] == GL.SCENARIO:
        assert f'{entry["assumed_inputs"]} of its {entry["inputs"]} inputs are assumptions' in text
        assert "not searched" in text
    else:
        c = entry["comparator"]
        assert c["comparator"] in text and c["why_not_a_validation"] in text, "the comparator the search found is in the appendix"
        assert entry["formulas"] in text and entry["review_text"] in text, "the formulas and the sign-off status are in the appendix"


def test_the_modeled_total_section_prints_the_appendix_with_every_input_behind_each_line(rendered):
    _k, rec, _r, p, arts = rendered
    text = _html.unescape(arts["modeled_total"])
    assert "Model grades: what each research value above rests on" in text
    _appendix_checks(rec, next(g for g in p.model_grades if g["registry_id"] == rec["registry_id"]), text)


def test_the_dossier_prints_the_appendix_when_it_prints_any_model(rendered):
    _k, rec, _r, p, _arts = rendered
    html = ED.render_heor_dossier(p, "F1")
    if not html:
        pytest.skip("a row that is not an opportunity item has no dossier; its appendix is in the modeled-total section")
    assert "The grade of each research value in this genome" in html
    _appendix_checks(rec, next(g for g in p.model_grades if g["registry_id"] == rec["registry_id"]), _html.unescape(html))


def test_a_narrow_table_cell_prints_the_short_form_and_a_card_prints_the_full_line(rendered):
    """Tables put the line in a cell a few words wide, so they print the level and the validation status; the card, the tile and the list
    print everything the line says. Both come from the same record."""
    _k, rec, _r, _p, arts = rendered
    assert rec["short"] != rec["line"] or rec["level"] in (GL.SCENARIO,) or len(rec["line"]) <= len(rec["short"]) + 1
    in_card = [n for n in ("categories", "findings_first_categories") if rec["line"] in _html.unescape(arts[n])]
    cells = [n for n in arts if f'>{_html.escape(rec["short"])}<' in arts[n]]
    assert in_card or cells, "the line is printed in full on a card or in short in a table cell"


def test_a_row_with_no_label_prints_no_line_and_an_empty_context_prints_none():
    assert MGL.html_for_result({}) == "" and MGL.html_for_result({"context": {"model_grade": None}}) == ""
    assert MGL.html_for_row({}) == "" and MGL.html_for_row({"model_grade": {}}) == ""
    out = MGL.html_for_row({"model_grade": {"line": "a <b> & c", "short": "s", "level": "L"}})
    assert "a &lt;b&gt; &amp; c" in out and 'data-model-grade="L"' in out
    assert ">s<" in MGL.html_for_row({"model_grade": {"line": "a", "short": "s", "level": "L"}}, short=True)
    assert ">s<" in MGL.html_for_result({"context": {"model_grade": "a", "model_grade_short": "s", "model_grade_level": "L"}}, short=True)
