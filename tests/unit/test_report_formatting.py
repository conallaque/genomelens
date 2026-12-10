# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Shared formatting, and the temporary duplication it creates.

`report/formatting.py` exists so the three live reports stop importing from
`report/econ_report.py`, whose renderer has no production caller. Until that
dead renderer is deleted both modules define the same helpers, and two copies
of anything is how they drift.
"""

import inspect

import pytest

from report import formatting as fmt

_HELPERS = ("_e", "_prose", "_clip", "_money", "_money2", "_num", "_pct")


def test_the_live_reports_no_longer_import_the_dead_renderer():
    """The point of the extraction. If any of these reaches back into
    `econ_report`, deleting that module breaks a live report."""
    import pathlib

    root = pathlib.Path(__file__).resolve().parents[2]
    for name in ("cohort_report", "partner_report", "pilot_onepager"):
        text = (root / "report" / f"{name}.py").read_text()
        assert "econ_report" not in text, (
            f"report/{name}.py still depends on the dead renderer")


@pytest.mark.parametrize("name", _HELPERS)
def test_the_duplicated_helpers_have_not_drifted(name):
    """Byte-identical while both copies exist. When `econ_report` goes, this
    parametrization skips itself rather than failing."""
    econ_report = pytest.importorskip("report.econ_report")
    if not hasattr(econ_report, name):
        pytest.skip("the dead renderer has been retired; duplication is over")
    assert inspect.getsource(getattr(fmt, name)) == \
        inspect.getsource(getattr(econ_report, name))


def test_the_duplicated_css_has_not_drifted():
    econ_report = pytest.importorskip("report.econ_report")
    if not hasattr(econ_report, "CSS"):
        pytest.skip("the dead renderer has been retired; duplication is over")
    assert fmt.CSS == econ_report.CSS


def test_the_module_holds_formatting_and_nothing_else():
    """Anything may depend on this, so it must stay free of report logic.

    Checked structurally rather than by scanning text: the docstring names the
    dead renderer in order to explain the extraction, and a substring scan
    would flag that explanation as the thing it warns against.
    """
    import ast

    tree = ast.parse(inspect.getsource(fmt))
    defined = {n.name for n in ast.walk(tree)
               if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef))}
    assert not [d for d in defined
                if d.startswith(("render_", "_page", "build_"))], defined

    imported = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            imported.update(a.name.split(".")[0] for a in node.names)
        elif isinstance(node, ast.ImportFrom):
            imported.add((node.module or "").split(".")[0])
    assert imported <= {"__future__", "html", "re"}, (
        f"formatting should depend on the standard library only, got {imported}")


@pytest.mark.parametrize("value,expected", [
    (1234.5, "$1,234"), (None, "—"), ("nonsense", "—"), (0, "$0"),
    (-216, "-$216"), (-12.5, "-$12.50"), (-1234.6, "-$1,235"),
])
def test_money_rendering_is_unchanged_by_the_move(value, expected):
    assert fmt._money(value) == expected


def test_escaping_and_prose_normalisation_survive_the_move():
    assert fmt._e("<b>&") == "&lt;b&gt;&amp;"
    assert "--" not in fmt._prose("a -- b")
