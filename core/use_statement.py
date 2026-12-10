# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The research-use statement every user-facing output carries (the license's Section 18; ledger E-983; the author, 12-08: "Before release").

Layer: L0 foundation. One constant and the one place it is put on a page. `core/artifact_emission.py::emit_text` calls `add_to_html` for every `.html`
file it writes, so no page can be written without it and no page module types the words. `cli.py` and `genomelens.py` print it in `--help`; the
economics payload's metadata and `tier1_results.json` carry it as the field `use_statement`.

The disclaimer line (`DISCLAIMER`, E-986) goes directly below the statement in each of those places, and as the JSON field `disclaimer`.

It is added beside the existing disclaimers ("not medical advice", "not clinical or financial advice"), never in their place.
"""
from __future__ import annotations

import re

#: The exact statement (with the em dash).
USE_STATEMENT = "For Research Use Only — Not for Clinical Decision-Making"

#: The JSON field that carries it.
JSON_FIELD = "use_statement"

#: The line directly below it (ledger E-986; the author, 12-09: "never medical advice", "not clinically validated", "use at your own risk").
DISCLAIMER = ("Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing "
              "physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your "
              "own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19).")

#: The JSON field that carries the disclaimer, beside `use_statement`.
DISCLAIMER_FIELD = "disclaimer"

_NOTE = ('<p class="ruo-note" role="note" style="margin:0 0 12px;padding:6px 10px;border:1px solid;border-radius:6px;'
         f'font-size:12.5px;font-weight:600;line-height:1.4">{USE_STATEMENT}'
         f'<span class="ruo-disclaimer" style="display:block;font-weight:400;margin-top:2px">{DISCLAIMER}</span></p>')
_FOOT = '<div class="foot"><div>'
_MAIN = re.compile(r"<main\b[^>]*>", re.I)
_BODY = re.compile(r"<body\b[^>]*>", re.I)


def add_to_html(html: str) -> str:
    """The page with the statement on it, once.

    A fixed-page document (its pages share the `<div class="foot">` page footer: the findings-first report and the economic editions) gets it at the
    front of each page's footer note, so no page grows a block that could push it onto a second sheet. Any other page gets one note as the first thing
    inside its `<main>` landmark, or after `<body>` when it has none. A page that already carries the statement, and text that is not a page, are returned unchanged."""
    if not html or USE_STATEMENT in html:
        return html
    if _FOOT in html:
        return html.replace(_FOOT, f'{_FOOT}<span class="ruo-note">{USE_STATEMENT}</span>'
                                   f'<span class="ruo-disclaimer" style="display:block">{DISCLAIMER}</span>')
    m = _MAIN.search(html) or _BODY.search(html)
    if m:
        return html[:m.end()] + _NOTE + html[m.end():]
    return html                      # not a page (no <main>, no <body>): a fragment is written as it was given


def add_to_json(doc: dict) -> dict:
    """`doc` with the statement and the disclaimer as fields of their own; no existing key is changed."""
    doc.setdefault(JSON_FIELD, USE_STATEMENT)
    doc.setdefault(DISCLAIMER_FIELD, DISCLAIMER)
    return doc
