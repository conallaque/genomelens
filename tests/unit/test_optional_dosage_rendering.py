# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Unresolved dosage must survive the renderer as unresolved.

The crash this file exists for:

    report/renderers.py:6766
      for s in sorted(snps, key=lambda x: (-x["risk_copies"], x["gene"])):
    TypeError: bad operand type for unary -: 'NoneType'

`risk_copies` is None where the locus is an insertion or deletion, which
cannot be counted from a two-character allele string. The producer sets
it deliberately (analyze.py:723) and an existing test forbids removing
it (tests/unit/test_indel_safety_consumers.py). So the renderer is the
thing that was wrong.

The obvious repair -- `x["risk_copies"] or 0` -- is the more dangerous
bug, because it does not crash. The curated database holds twelve
INS/DEL rows, five of them high-significance including CFTR F508del and
BRCA2 6174delT, so coercing to zero asserts NON-CARRIAGE of the
commonest cystic-fibrosis allele at a locus that was never read. Three
sites in this renderer were already doing exactly that, silently, beside
the one that crashed.
"""
from __future__ import annotations

import pytest

from report.dosage import (carries_risk_copies, dosage_sort_key,
                           unresolved_dosage_count)
from report.renderers import risk_indicator

ROWS = [
    {"gene": "GENE1", "risk_copies": 2},
    {"gene": "GENE2", "risk_copies": None},
    {"gene": "GENE3", "risk_copies": 1},
    {"gene": "GENE4", "risk_copies": 0},
]


# ── the crash ────────────────────────────────────────────────────────────
def test_sorting_does_not_raise_on_an_unresolved_dosage():
    sorted(ROWS, key=dosage_sort_key)          # must not raise


def test_the_ordering_is_dosage_descending_then_unresolved_last():
    assert [r["gene"] for r in sorted(ROWS, key=dosage_sort_key)] == [
        "GENE1", "GENE3", "GENE4", "GENE2"]


def test_the_ordering_is_total_and_stable_regardless_of_input_order():
    """A sort key that is only sometimes total produces a report whose row
    order depends on dict insertion order."""
    import itertools
    expected = ["GENE1", "GENE3", "GENE4", "GENE2"]
    for perm in itertools.permutations(ROWS):
        assert [r["gene"] for r in sorted(perm, key=dosage_sort_key)] == expected


def test_unresolved_rows_sort_alphabetically_among_themselves():
    rows = [{"gene": "ZZZ", "risk_copies": None},
            {"gene": "AAA", "risk_copies": None},
            {"gene": "MID", "risk_copies": 1}]
    assert [r["gene"] for r in sorted(rows, key=dosage_sort_key)] == [
        "MID", "AAA", "ZZZ"]


# ── None is not zero ─────────────────────────────────────────────────────
def test_unresolved_is_not_counted_as_carrying():
    assert carries_risk_copies({"risk_copies": None}) is False
    assert carries_risk_copies({"risk_copies": 0}) is False
    assert carries_risk_copies({"risk_copies": 1}) is True
    assert carries_risk_copies({"risk_copies": 2}) is True


def test_unresolved_is_counted_separately_from_measured_zero():
    """Both are excluded from the risk count; only one is a measurement.

    If these two were interchangeable the count would be correct and the
    report would still be wrong, because it would present an unread
    locus as a locus found clear.
    """
    assert unresolved_dosage_count(ROWS) == 1
    measured_zero = [r for r in ROWS if r["risk_copies"] == 0]
    assert len(measured_zero) == 1
    assert unresolved_dosage_count(measured_zero) == 0


def test_the_rendered_output_distinguishes_unresolved_from_zero():
    """THE SEMANTIC ASSERTION. None and 0 must not render alike."""
    unresolved = risk_indicator(None)
    zero = risk_indicator(0)
    assert unresolved != zero
    assert "not assessable" in unresolved
    assert "not assessable" not in zero
    # and neither may render as a number of copies
    assert "0 copies" not in unresolved
    assert "copies" not in unresolved
    assert "1 copy" not in unresolved and "2 copies" not in unresolved


def test_an_unresolved_row_never_renders_the_string_none_or_a_zero():
    out = risk_indicator(None)
    assert "None" not in out
    assert ">0<" not in out


# ── illegal values must not pass silently ────────────────────────────────
@pytest.mark.parametrize("bad", ["2", "", [], {}, object()])
def test_a_non_numeric_dosage_is_refused_rather_than_ordered(bad):
    """A string sorts, and sorts wrongly. Passing it through would give a
    deterministic-looking order built on a contract violation."""
    with pytest.raises(TypeError):
        dosage_sort_key({"gene": "G", "risk_copies": bad})


def test_nan_is_refused():
    """NaN compares false against everything, so it makes the sort order
    depend on the comparison sequence. It is not a missing value."""
    with pytest.raises(TypeError):
        dosage_sort_key({"gene": "G", "risk_copies": float("nan")})


@pytest.mark.parametrize("bad", ["2", float("nan"), True, [], object()])
def test_the_carry_test_refuses_an_illegal_dosage_too(bad):
    """The carry test must not be softer than the sort key.

    `(row.get("risk_copies") or 0) > 0` gives the same answer as this
    helper for every LEGAL value, so no behavioral test on None or 0
    can tell the two apart. What separates them is the illegal values:
    `True or 0` is `True > 0` -- a bool silently becomes one copy -- and
    a NaN compares false against everything. This is the assertion that
    makes the helper load-bearing rather than decorative.
    """
    with pytest.raises(TypeError):
        carries_risk_copies({"gene": "G", "risk_copies": bad})


def test_a_bool_is_refused():
    """`True` is an int in Python and would silently mean one copy."""
    with pytest.raises(TypeError):
        dosage_sort_key({"gene": "G", "risk_copies": True})


# ── the failure class must not return elsewhere ──────────────────────────
def test_no_report_module_coerces_risk_copies_to_zero():
    """`or 0` is the repair that does not crash and is therefore worse.

    Checked on the AST rather than the text, because the first version
    of this test matched the sentence in `report/dosage.py` that
    describes the anti-pattern. A check that a comment can satisfy --
    or, here, break -- is not a check.
    """
    import ast
    import pathlib

    root = pathlib.Path(__file__).resolve().parents[2]
    offenders = []
    for path in sorted((root / "report").rglob("*.py")):
        tree = ast.parse(path.read_text(encoding="utf-8"))
        for node in ast.walk(tree):
            if not _touches_risk_copies(node):
                continue
            # `<risk_copies expr> or <literal>` -- a null-guard that
            # asserts non-carriage.
            if isinstance(node, ast.BoolOp) and isinstance(node.op, ast.Or):
                if any(isinstance(v, ast.Constant)
                       and isinstance(v.value, (int, float))
                       for v in node.values):
                    offenders.append(f"{path.name}:{node.lineno} (or-default)")
            # unary minus straight onto the value -- the original crash
            if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.USub):
                offenders.append(f"{path.name}:{node.lineno} (unary minus)")
    assert not offenders, f"risk_copies coerced or negated directly: {offenders}"


def _touches_risk_copies(node) -> bool:
    """Does this expression read `risk_copies` directly?"""
    import ast
    for sub in ast.walk(node):
        if (isinstance(sub, ast.Subscript) and isinstance(sub.slice, ast.Constant)
                and sub.slice.value == "risk_copies"):
            return True
        if (isinstance(sub, ast.Call)
                and isinstance(sub.func, ast.Attribute)
                and sub.func.attr == "get"
                and sub.args and isinstance(sub.args[0], ast.Constant)
                and sub.args[0].value == "risk_copies"):
            return True
    return False


# ── end to end, through the real renderer ────────────────────────────────
def _row(gene, rsid, copies, **over):
    """One curated tier-1 row. Synthetic throughout: no personal genome."""
    r = {
        "rsid": rsid, "gene": gene, "variant_name": f"{gene} test variant",
        "category": "Synthetic Test Category", "my_genotype": "AG",
        "risk_allele": "A", "risk_copies": copies, "significance": "moderate",
        "summary": f"A curated summary for {gene}.",
        "recommendation": None, "cross_references": [],
        "chip_coverage_note": None, "source": "chip", "evidence": "",
        "unresolved": copies is None,
        "unresolved_reason": (
            "this locus is an insertion/deletion and cannot be counted from "
            "an allele string; it is not evidence of non-carriage"
            if copies is None else ""),
        "r2": None,
    }
    r.update(over)
    return r


def _render(rows):
    from report.renderers import build_html_report
    return build_html_report(
        tier1_results=rows, apoe_genotype=None, ai_results={},
        exec_summary=None, dna_filepath="synthetic.txt", no_ai=True,
        model="none")


def test_the_report_builds_with_an_unresolved_dosage_row():
    """THE ORIGINAL CRASH, end to end."""
    html = _render([_row("GENE1", "rs1", 2), _row("GENE2", "rs2", None),
                    _row("GENE3", "rs3", 1), _row("GENE4", "rs4", 0)])
    assert html and "<html" in html.lower()


def test_the_unresolved_row_is_present_and_labelled_in_the_html():
    html = _render([_row("GENE1", "rs1", 2), _row("GENE2", "rs2", None)])
    assert "rs2" in html and "GENE2" in html
    # read and not counted: "not interpreted" (only a position with no genotype is "not assessable", the project's rule of 2026-11-29)
    assert "not interpreted" in html


def test_the_html_states_why_the_locus_could_not_be_assessed():
    """The producer carries a typed reason; rendering the decline without
    it leaves a reader to guess whether the locus was checked."""
    html = _render([_row("GENE2", "rs2", None)])
    assert "insertion/deletion" in html
    assert "not evidence of non-carriage" in html


def test_the_unresolved_row_is_not_counted_as_a_risk_allele():
    """NO NUMERIC FABRICATION. One carrier, one unresolved, one measured
    zero -- the unresolved one must be visible rather than absorbed."""
    html = _render([_row("GENE1", "rs1", 1), _row("GENE2", "rs2", None),
                    _row("GENE4", "rs4", 0)])
    assert "Not Interpreted" in html, (
        "an unassessable locus must be surfaced, not silently dropped "
        "from both the risk count and the report")


def test_no_unresolved_stat_appears_when_every_locus_was_assessed():
    """Anti-vacuity: the label must be driven by the data, not always on."""
    html = _render([_row("GENE1", "rs1", 1), _row("GENE4", "rs4", 0)])
    assert "Not Assessable" not in html and "Not Interpreted" not in html


def test_html_row_order_places_the_unresolved_row_last():
    html = _render([_row("GENE2", "rs2", None), _row("GENE1", "rs1", 2),
                    _row("GENE3", "rs3", 1)])
    assert html.index("rs1") < html.index("rs3") < html.index("rs2")
