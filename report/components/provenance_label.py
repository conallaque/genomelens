# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A provenance label with its basis, as one piece of HTML: the label, then the source or basis in small text.

Layer: L3 presentation. The words are `core.provenance_labels`; this renders them, readable without hover (no `title`), never inside a closed fold,
with no color that carries meaning alone (the label is words), and inheriting the page's own text color so the contrast rules of every edition hold.
"""
from __future__ import annotations

import html as _html

from core import provenance_labels as _pl


def label_html(label: str, basis: str | None = None, *, tag: str = "span") -> str:
    """`label` (one of the four) followed by `basis` in small text.

    `basis` is plain text and is escaped here; it names the citation (author, journal, year, PMID) for a published figure, the inputs and the step
    for a derived one, and the assumption for a computed one. A label with no basis is allowed only where the row already cites its source.
    """
    slug = _pl.slug(label)   # raises for a text that is not a label
    out = (f'<{tag} class="prov-label" data-prov="{slug}" style="font-weight:600;white-space:nowrap">'
           f'{_html.escape(label)}</{tag}>')
    if basis:
        out += f' <small class="prov-basis" style="font-size:.82em">{_html.escape(basis)}</small>'
    return out


def marked_html(label: str, basis: str | None, body_html: str, *, tag: str = "div", style: str = "") -> str:
    """`body_html` (a calculated value, in words and figures) inside a container that opens with the provenance label and carries the
    parity audit's illustration mark.

    The figures in it are model outputs that sit in no total, so the audit reads the container as a separate illustration, and only because
    its own visible text carries the label (`report.econ_anchor.ILLUSTRATIVE_BADGES` holds the labels that name a calculated value). The mark
    alone, or the label alone, buys nothing. An `Estimated` value takes the `ESTIMATE` mark instead: not exempt, each figure checked against the payload.
    `body_html` is already escaped by the caller.
    """
    # a lazy import: the anchor module renders labels through this one
    from report import econ_anchor as _ea
    st = f' style="{_html.escape(style, quote=True)}"' if style else ""
    if label == _pl.ESTIMATED:      # an estimate is never exempted by its label: the audit checks each figure against the payload (`ESTIMATE`)
        return f"<{tag}{_ea.ESTIMATE}{st}>{label_html(label, basis)} {body_html}</{tag}>"
    return f"<{tag}{_ea.ILLUSTRATIVE}{st}>{label_html(label, basis)} {body_html}</{tag}>"


def shown_values_html(values, *, tag: str = "div") -> str:
    """Every value a finding's exclusion carries (`shown_values`: a list of {label, basis, text}), each under its provenance label.

    A finding left out of the totals still shows what the program computed or what its source printed (project, 2026-11-29: "fix ALL hidden
    values that are calculated"; inventory HV-41, HV-64). A `Published` text is a source's own printed result, so it sits in an input span;
    any other label is a calculation, so it sits in the illustration container (`marked_html`) that holds figures in no total. `text` is plain
    and is escaped here. An exclusion with no `shown_values` renders as nothing.

    Each value is a line of its own. A `span` (the projected list's rows) is set to `display:block`, as the HYPOTHETICAL line above it is,
    so a second value never runs into the end of the first (E-213: "...1.8)Calculated from published data").
    """
    from report import econ_anchor as _ea
    style = "display:block;margin:4px 0" if tag == "span" else "margin:4px 0"
    out = ""
    for v in values or ():
        label, basis, text = v["label"], v.get("basis"), _html.escape(str(v["text"]))
        if label == _pl.PUBLISHED:
            out += (f'<{tag} class="shown-value" style="{style}">{label_html(label, basis)} '
                    f'<span{_ea.INPUT}>{text}</span></{tag}>')
        else:
            out += marked_html(label, basis, text, tag=tag, style=style)
    return out


def label_text(label: str, basis: str | None = None) -> str:
    """The same words as plain text, for a table cell that is text, a payload sentence or a test."""
    _pl.slug(label)
    return f"{label}: {basis}" if basis else label
