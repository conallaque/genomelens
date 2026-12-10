# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The analysis frame: the choices every dollar figure of the report rests on, in one box (external review, 2026-11-24, P2).

Layer: L3 presentation. The perspective, the time horizon, the discount rate and the value of a QALY were stated in different places (a
methods list, the uncertainty notes, the reporting-standards table of the dossier), so a reader had to assemble the frame the numbers
sit in. This box states them together at the head of the economics, with the price year. It reads the SAME facts as the reporting-standards
table of the dossier and the payer brief (`report.economic_cheers.alignment`, this report's own column), so the two cannot disagree, and it
decides nothing: a choice the payload does not state reads "Not stated in this payload", as there."""
from __future__ import annotations

from html import escape as _esc

#: (element in the reporting-standards table, label in this box)
_ROWS = (("Perspective", "Perspective"), ("Time horizon", "Time horizon"), ("Discount rate", "Discount rate"),
         ("Threshold", "Value of a QALY (willingness to pay)"), ("Inflation index", "Price year and index"))


def frame_rows(payload) -> list[tuple[str, str]]:
    """(label, this report's statement) for each choice, as the reporting-standards table's own column words it."""
    from report.economic_cheers import alignment
    stated = {r["element"]: str(r.get("genomelens") or "") for r in alignment(payload)}
    return [(label, stated[element]) for element, label in _ROWS if stated.get(element)]


def build_analysis_frame_html(payload) -> str:
    """The box, or "" when there is no payload or none of the choices can be read from it."""
    if payload is None:
        return ""
    rows = frame_rows(payload)
    if not rows:
        return ""
    body = "".join(f"<tr><th scope='row'>{_esc(label)}</th><td>{_esc(text)}</td></tr>" for label, text in rows)
    return ('<section class="fr-box" id="analysis-frame"><h3>How this analysis is framed</h3>'
            f'<div class="tbl-wrap"><table class="fr-tbl"><tbody>{body}</tbody></table></div>'
            '<p class="fr-note">Every dollar figure in the economics uses these choices unless its own line says otherwise. How they '
            "compare with the reference cases of ICER, NICE and the Second Panel is set out in the health-economics dossier and the "
            "payer brief.</p></section>\n")
