# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E-326 leftovers: no two landmarks on a page share a name, and no table header cell is empty (axe `landmark-unique`, `empty-table-header`).

`supplements.html` named its retest section and the scroll region of its table both "Retest plan"; `validation.html` named its misses section and
the region of its table both "Every recorded miss". The figure table of the cost-effectiveness plane (HEOR dossier, economic report) had an empty
corner `<th>` over the point numbers."""
from __future__ import annotations

import ast
import gzip
import json
import re
from pathlib import Path

from report import economic_opportunity as eo
from report import economic_views as V
from report import validation_page as VP
from report.public_export import payload_from_json
from wellness import supplement_dashboard as SD

ROOT = Path(__file__).resolve().parents[2]
FX = ROOT / "tests" / "fixtures" / "presentation"


def _literal_calls(module_path: Path, func: str, arg: int) -> list[str]:
    """The literal string passed as argument `arg` to every call of `func` in a module."""
    out = []
    for node in ast.walk(ast.parse(module_path.read_text())):
        if isinstance(node, ast.Call) and getattr(node.func, "id", None) == func and len(node.args) > arg:
            a = node.args[arg]
            if isinstance(a, ast.Constant) and isinstance(a.value, str):
                out.append(a.value)
    return out


def test_supplement_table_regions_are_not_named_like_a_section():
    titles = {t for t in re.findall(r'\("sx-[a-z-]+", "([^"]+)"', (ROOT / "wellness" / "supplement_dashboard.py").read_text())}
    assert "Retest plan" in titles
    labels = _literal_calls(ROOT / "wellness" / "supplement_dashboard.py", "_table", 2)
    assert "Retest plan, test by test" in labels
    assert not titles & set(labels), titles & set(labels)
    _, body = SD._sec_retest({"retest_plan": [{"test": "Ferritin", "when": "after 12 weeks"}]}, [{"name": "Iron"}])
    assert 'aria-label="Retest plan"' not in body


def test_validation_table_regions_are_not_named_like_a_section():
    titles = set(_literal_calls(ROOT / "report" / "validation_page.py", "_section", 1))
    labels = _literal_calls(ROOT / "report" / "validation_page.py", "_table", 3)
    assert "Every recorded miss" in titles and "Recorded misses, by section" in labels
    assert not titles & set(labels), titles & set(labels)
    assert VP._table("c", [("A", False)], [["x"]], "Recorded misses, by section").count('aria-label="Recorded misses, by section"') == 1


def test_the_plane_table_has_no_empty_header_cell():
    with gzip.open(FX / "hu4AE0F2.json.gz") as f:
        h, _ = V.ce_plane_html(eo.opportunity_items(payload_from_json(json.load(f))), fig_no=1, table_no=1)
    heads = re.findall(r"<th(?:\s[^>]*)?>(.*?)</th>", h, re.S)
    assert heads and all(re.sub(r"<[^>]+>", "", x).strip() for x in heads), heads
    assert heads[0] == "No."
