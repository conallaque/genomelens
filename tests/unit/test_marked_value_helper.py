# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""`marked_html`: a calculated value under its provenance label and the audit's illustration mark (project, 2026-11-29).

A value the program calculates (a transferred net benefit, a computed sum, a value at a default age) is shown, never hidden and never in a
total. The parity audit reads such a container as a separate illustration, and only when BOTH the mark and a label that names a calculated
value are in it: the mark alone buys nothing, the label alone buys nothing, and a figure planted beside the container is still unmatched.
"""
from __future__ import annotations

import pytest

from core import provenance_labels as pl
from report import econ_anchor as ea
from report.components.provenance_label import marked_html
from tools.audit import econ_parity as ep


def _illustrative(html: str, figure: str) -> bool:
    art = ep._Artifact("t.html", html, whole_scope=True)
    i = art.doc.text.index(figure)
    return art.is_illustrative(i, i + len(figure))


def test_the_container_opens_with_the_label_and_carries_the_mark():
    out = marked_html(pl.CALCULATED_FROM_PUBLISHED, "TOPIC, PMID 26072396", "If the effect held, $1,234 per carrier.")
    assert out.startswith(f"<div{ea.ILLUSTRATIVE}>") and out.endswith("</div>")
    assert out.index(pl.CALCULATED_FROM_PUBLISHED) < out.index("$1,234")
    assert "title=" not in out and "<details" not in out and "TOPIC, PMID 26072396" in out


def test_a_text_that_is_not_a_label_is_refused():
    with pytest.raises(ValueError):
        marked_html("Hypothetical", None, "body")


def test_the_style_is_escaped_and_the_tag_is_chosen():
    out = marked_html(pl.DERIVED_FROM_PUBLISHED, None, "x", tag="li", style='margin:0;"><script>')
    assert out.startswith("<li") and "<script>" not in out and "&quot;&gt;&lt;script&gt;" in out


@pytest.mark.parametrize("label", [pl.CALCULATED_FROM_PUBLISHED, pl.DERIVED_FROM_PUBLISHED])
def test_the_audit_reads_a_marked_container_with_a_calculation_label_as_an_illustration(label):
    html = "<p>" + marked_html(label, "a basis", "The model gives $1,234.") + "</p>"
    assert _illustrative(html, "$1,234")


def test_the_mark_alone_or_the_label_alone_buys_nothing_and_a_neighbor_is_not_exempt():
    marked_only = f"<p><div{ea.ILLUSTRATIVE}>The model gives $1,234.</div></p>"
    label_only = f"<p><div>{pl.CALCULATED_FROM_PUBLISHED} The model gives $1,234.</div></p>"
    assert not _illustrative(marked_only, "$1,234")
    assert not _illustrative(label_only, "$1,234")
    both = marked_html(pl.CALCULATED_FROM_PUBLISHED, None, "The model gives $1,234.")
    beside = f"<p>{both}</p><p>A planted figure of $9,876 beside it.</p>"
    assert _illustrative(beside, "$1,234") and not _illustrative(beside, "$9,876")


def test_the_labels_that_say_published_or_estimated_do_not_exempt_a_dollar_figure():
    """A figure printed in its source needs an anchor or an input mark, and an estimate is not a dollar illustration: only the two labels that
    name a calculation are accepted as badge words."""
    for label in (pl.PUBLISHED, pl.ESTIMATED):
        assert label not in ea.ILLUSTRATIVE_BADGES, label
    assert pl.CALCULATED_FROM_PUBLISHED in ea.ILLUSTRATIVE_BADGES and pl.DERIVED_FROM_PUBLISHED in ea.ILLUSTRATIVE_BADGES


def _kinds(html: str, nums: set) -> dict:
    art = ep._Artifact("t.html", html, whole_scope=True)
    got = ep._audit_artifact(art, {}, {}, detail=False, ratio_scan=False, estimate_numbers=nums)
    return {r["value"]: r["kind"] for r in got["rows"]}


def test_an_estimated_figure_is_checked_against_the_payload_not_exempted_by_its_label():
    """E-03/E-09 (batch 31): a figure on a placeholder is labeled Estimated and the audit still checks it. It stands only when the payload's own
    projected values or modeled total carry the number; any other figure in the same container is UNMATCHED, as is one beside it."""
    html = "<p>" + marked_html(pl.ESTIMATED, "a placeholder", "About $1,234 and $5,555.") + "</p><p>Beside: $7,777.</p>"
    assert f"<div{ea.ESTIMATE}>" in html and ea.ILLUSTRATIVE not in html
    assert not _illustrative(html, "$1,234")                        # the label is not an exemption
    kinds = _kinds(html, {1234})
    assert kinds[1234.0] == "ESTIMATE"
    assert kinds[5555.0] == "UNMATCHED" and kinds[7777.0] == "UNMATCHED"
    assert _kinds(html, set())[1234.0] == "UNMATCHED"               # a payload that does not state it leaves it unmatched


def test_the_payload_numbers_an_estimate_may_print_are_the_projected_values_and_the_modeled_total_only():
    nums = ep._estimate_numbers({"projected_values": {"total": {"value": 1234.4}}, "modeled_total": {"x": [5555]}, "other": {"y": 9999}})
    assert nums == {1234, 5555}


def test_a_dataclass_payload_and_a_share_of_the_total_are_read_too():
    """The report's payload is a dataclass, and a tile's "88% rests on assumptions" is the payload's 0.88: both stand, a share the payload lacks does not."""
    import dataclasses

    @dataclasses.dataclass
    class _P:
        projected_values: dict

    nums = ep._estimate_numbers(_P({"total": {"value": 104.2, "share_on_assumptions": 0.88}}))
    assert {104, 88} <= nums
    html = "<p>" + marked_html(pl.ESTIMATED, "basis", "Total $104; 88% rests on assumptions, 71% on none.") + "</p>"
    art = ep._Artifact("t.html", html, whole_scope=True)
    got = ep._audit_artifact(art, {}, {}, detail=False, ratio_scan=True, estimate_numbers=nums)
    kinds = {r["text"].strip() if r.get("text") else r["value"]: r["kind"] for r in got["rows"]}
    assert "ESTIMATE" in kinds.values() and "UNMATCHED" in kinds.values()
