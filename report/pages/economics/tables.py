# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The economics tables: finding routing, qualified economics and the per-finding economics section.

Layer: L3 presentation. Moved verbatim from `report/renderers.py` (restructure Phase 4a).
"""

from __future__ import annotations

import contextlib
import contextvars
import logging
from typing import TYPE_CHECKING

from report.components.html import (
    _esc,
)
from report.components.provenance_label import shown_values_html as _shown_values_html
from report.econ_names import plain_id
from report.pages.economics.categories import (
    economic_category_badge,
)
from report.reader_text import cut_at_word as _cut_at_word

if TYPE_CHECKING:
    from collections.abc import Callable

    from econ.contracts import EconomicsResult

logger = logging.getLogger(__name__)

#: The calculated values that stand beside a "not valued" row of the qualified ledger (`report.calculated_total.CalculatedBeside`). A context
#: variable and not a parameter because the signature of `build_qualified_economics_html` (the canonical set only) is pinned by
#: `test_report_qualification_bypass`: this carries no evidence-qualified figure, only what the report prints beside one.
_CALCULATED_BESIDE: contextvars.ContextVar = contextvars.ContextVar("calculated_beside", default=None)


@contextlib.contextmanager
def calculated_beside(lookup):
    """Within this block the qualified ledger prints the calculated value of each finding beside its "not valued" cells."""
    token = _CALCULATED_BESIDE.set(lookup)
    try:
        yield
    finally:
        _CALCULATED_BESIDE.reset(token)


def _qualification_cell(f: dict, conf: str) -> str:
    """The qualification badge, looked up — never inferred.

    This cell used to render `confidence` alone: a bespoke "high"/"moderate"
    string the economics module assigns. The live call-graph audit found a
    row shipping `confidence: "high"` beside `provenance_tier: "unresolved"`
    and the words "carries no citation", with nothing combining them. A
    reader saw "high".

    So the derived result-level qualification leads, and `confidence` is
    kept beneath it as the module's own ROI-strength signal rather than
    being deleted — the two say different things, and conflating them was
    the defect. The phrase comes from `DISPLAY_LABEL`; this function does
    not infer a status from a field name or from the presence of a value.
    """
    from econ.qualification.economic_result import DISPLAY_LABEL
    from econ.qualification.result_qualification import ResultQualification

    status = f.get("result_qualification")
    if not status:
        # An unqualified row must not silently render as a confident one.
        return (f'<span class="econ-conf econ-qual-unstated" '
                f'title="this row carries no result-level qualification">'
                f'UNQUALIFIED</span>'
                f'<div class="econ-sub econ-why">why: this row carries no result-level qualification</div>'
                f'<div class="econ-sub">{_esc(conf)}</div>')
    try:
        label = DISPLAY_LABEL[ResultQualification(status)]
    except (ValueError, KeyError):
        label = "UNQUALIFIED"
    reason = f.get("result_qualification_reason") or ""   # whole, and printed (HV-57): it was a tooltip cut at 220 characters
    cls = f"econ-qual-{_esc(status)}"
    # A RESEARCH GAP SAYS SO ON ITS OWN ROW. A retained figure whose effect was
    # never measured for this gene -- NUDT15 priced on TPMT's trial, SLCO1B1 on
    # no trial -- read "UNRESOLVED" like any other, with the reason only in a
    # tooltip; the summary beneath the table counted such rows without naming
    # them. The audit's own first sentence names the gap.
    gap = ""
    if f.get("cea_review_status") == "RESEARCH_GAP":
        why = str(f.get("cea_reason") or "").split(". ")[0]
        gap = (f'<div class="econ-sub econ-gap">research gap: '
               f'{_esc(why or "the effect is not measured for this gene")}'
               f'</div>')
    if f.get("cost_offset_state") == "LABELLED_DEFAULT":
        gap += (f'<div class="econ-sub econ-gap">cost: '
                f'{_esc(str(f.get("cost_offset_reason") or "a labeled default"))}'
                f'</div>')
    why_line = f'<div class="econ-sub econ-why">why: {_esc(reason)}</div>' if reason else ""
    return (f'<span class="econ-conf {cls}" title="{_esc(reason)}">'
            f'{_esc(label)}</span>{why_line}{gap}'
            f'<div class="econ-sub">ROI confidence: {_esc(conf)}</div>')



#: The exposure basis of a routed finding (`econ.qualification.finding_routing`, §20) in words a reader can use, not the code's key.
_EXPOSURE_WORDS = {"realized": "Taken now, so the value is current", "plausible_future": "Expected, with the chance of exposure", "hypothetical": "A conditional payoff only"}


def build_finding_routing_html() -> str:
    """Where every surfaced finding goes economically, and why.

    §18/§28. The report names findings it never prices, and an absence looks
    the same whether a finding was weighed and deliberately left unpriced or
    simply forgotten. This table makes the difference legible: an
    intentionally-unpriced row states the decision, and a conditional row
    names the single input that would promote it.
    """
    try:
        from econ.qualification.finding_routing import ROUTES, Route, summary
    except ImportError:
        return ""
    if not ROUTES:
        return ""
    data = summary()

    titles = {
        "quantifiable_now": ("Evidence-qualified value",
                             "Every input established. Carries a figure."),
        "quantifiable_conditionally": (
            "Conditional — one input missing",
            "A real decision pathway waiting on a named parameter. Shown as a "
            "scenario, never as expected present value."),
        "separate_arm": (
            "Separate beneficiary arm",
            "Real value that accrues to someone other than the person tested. "
            "Excluded from the personal headline because of who benefits, not "
            "because it is worth nothing."),
        "intentionally_unpriced": (
            "Intentionally unpriced",
            "Weighed and deliberately kept out of the evidence total: where the report prints a figure for one of these (a model held as not "
            "clinically supported), it is labeled and never summed. A decision, not an oversight."),
    }
    order = ["quantifiable_now", "quantifiable_conditionally",
             "separate_arm", "intentionally_unpriced"]

    from report.calculated_total import _REPORT_LOOKUP, fresh_reason, routed_calc_cell
    lookup = _CALCULATED_BESIDE.get() or _REPORT_LOOKUP.get()

    def _why(e) -> str:      # beside a calculated value, "no figure exists" sentences are made exact (E-32)
        return fresh_reason(e["reason"]) if lookup is not None and lookup.has_value(e["label"]) else e["reason"]
    blocks = []
    for key in order:
        entries = data["routes"].get(key) or []
        if not entries:
            continue
        heading, blurb = titles[key]
        rows = "".join(
            "<tr><td>" + _esc(e["label"]) + "</td>"
            "<td class='econ-sub'>" + _esc(e["section"]) + "</td>"
            "<td class='econ-sub'>" + _esc(_EXPOSURE_WORDS.get(e["exposure_basis"], e["exposure_basis"]) or "—") + "</td>"
            "<td class='econ-sub'>" + _esc(_why(e)) + "</td>"
            + ("<td>" + routed_calc_cell(e["label"], lookup) + "</td>" if lookup is not None else "") + "</tr>"
            for e in entries)
        blocks.append(
            "<h4 class='econ-route-h'>" + _esc(heading) +
            " <span class='econ-sub'>(" + str(len(entries)) + ")</span></h4>"
            "<p class='econ-model'>" + _esc(blurb) + "</p>"
            "<table class='econ-table'><thead><tr><th>Finding</th>"
            "<th>Rule</th><th>Exposure</th><th>Why it is here</th>"
            + ("<th>In this report</th>" if lookup is not None else "") + "</tr></thead>"
            "<tbody>" + rows + "</tbody></table>")

    return ("\n<div class=\"econ-panel\" data-econ-scope=\"scope\">\n"
            "  <h3>Economic routing — what was priced, and what was not</h3>\n"
            "  <p class=\"econ-model\">" + _esc(data["interpretation_rule"]) +
            "</p>\n" + ("<p class=\"econ-model\">Each heading is the design-time class of a finding, fixed before this genome was read. "
                         "The last column is what this report calculated for the same finding, read from the same entries as the "
                         "qualified ledger, so the two cannot disagree.</p>" if lookup is not None else "")
            + "".join(blocks) + "\n</div>\n")

def _separate_arm_html(head: dict) -> str:
    """The rows held out of the personal medical headline because they accrue to a different beneficiary."""
    if not head["separate_arm_excluded"]:
        return ""
    items = "".join(
        f'<li>{_esc(x["benefit_id"])} — arm <code>{_esc(x["arm"])}</code>,'
        f' beneficiary <code>{_esc(x["beneficiary"])}</code></li>'
        for x in head["separate_arm_excluded"])
    return (f'<p class="econ-model">Excluded from the personal medical '
            f'headline because they accrue to a different beneficiary — '
            f'not because they are worth nothing:</p><ul>{items}</ul>')


def _held_out_other_perspective_html(head: dict) -> str:
    """The rows held out of every total for stating another perspective than the totals', each with whose money it is (A17)."""
    held_out = head.get("other_perspective_excluded") or []
    if not held_out:
        return ""
    items = "".join(
        f'<li>{_esc(x["benefit_id"] or x["quantity"])} — <code>{_esc(x["perspective"])}</code> money, '
        f'{_esc(x["qualification"].replace("_", " "))}</li>'
        for x in held_out)
    return (f'<p class="econ-model">Held out of every total because they state another perspective than the totals\' '
            f'(the health-care sector\'s): a societal figure contains the health-care-sector one, and a person\'s own costs '
            f'are a transfer from the payer\'s side, so adding either would count something twice or count a transfer as a '
            f'cost. Not because they are worth nothing:</p><ul>{items}</ul>')


def _state_cell(r, label: str, state: str) -> str:
    """The ledger's state cell: the qualification badge, then the row's economic state when it says something else (E-05: one badge, never twice)."""
    same = " ".join(str(state).lower().split()) == " ".join(str(label).lower().split())
    return (f'<td><span class="econ-conf econ-qual-{_esc(r.qualification.status.value)}">{_esc(label)}</span> '
            + ("" if same else f'<div class="econ-sub">{_esc(state)}</div>') + "</td>")


def _ledger_card(r, row, comp, label, value, entity, reason: str | None = None) -> str:
    """The print form of one ledger row (project, 2026-12-01: "nothing hidden").

    Fifteen columns cannot fit a page, so on paper each cell broke anywhere and the ledger printed one letter per line (pages 26-33 of a
    755-page report). On paper each row is one short card; the full table stays on screen. The same figure and badge, anchored the same way.
    """
    from report import econ_anchor as _ea
    return (
        f'<li class="econ-ledger-card"{_ea.row(entity)}><strong>{_esc(row.get("source_finding") or r.benefit_id or "—")}</strong>'
        f'<div>{_esc(r.quantity)}: {value}{" " + _esc(r.unit) if r.value is not None else ""} &middot; '
        f'<span class="econ-conf econ-qual-{_esc(r.qualification.status.value)}">{_esc(label)}</span> '
        f'<span class="econ-badge">{_esc(economic_category_badge(entity))}</span></div>'
        f'<div class="econ-sub">{_esc(r.arm or "—")} &middot; {_esc(r.beneficiary or "—")} &middot; '
        f'booked: {"yes" if r.bookable else "no"} &middot; headline: {"yes" if r.headline_eligible else "no"} &middot; '
        f'comparator: {"established" if comp is not None and comp.established else "not established"}</div>'
        f'<div class="econ-sub"{_ea.INPUT}>{_esc(_cut_at_word(r.reason or "" if reason is None else reason, 300))}</div></li>\n')


def build_qualified_economics_html(qualified) -> str:
    """Render economics from the CANONICAL result set and nothing else.

    The inversion this function represents is the point of the tranche.
    Measured by `sys.settrace` on `build_html_report`: nine renderer
    functions emit money or QALYs, five fire on a realistic input, and one
    consulted a qualification. The other four built their numbers
    independently — so attaching a label to them afterwards would have
    decorated a figure nobody had qualified.

    This function receives `econ.qualified_surface.QualifiedEconomics` and
    computes NOTHING. It has no access to a producer, cannot sum a raw row,
    and cannot infer a status from a field name: every value, unit,
    qualification and headline-eligibility flag is read off the object.
    """
    from econ.qualification.economic_result import DISPLAY_LABEL

    if qualified is None or not qualified.results:
        return ""

    from core.format import money as _money  # was a local copy that printed "$-56" for a negative
    d = qualified.as_dict()
    head = d["headline"]
    # P6: every figure below is anchored to its canonical entity, and each
    # row declares the entities it presents.
    from report import econ_anchor as _ea
    _ent = {id(r): _ea.result_entity(r) for r in qualified.results}
    _hp = _ea.headline_parts({"qualified_economics": d})

    excluded = _separate_arm_html(head) + _held_out_other_perspective_html(head)

    # §30. A ZERO QUALIFIED TOTAL MUST BE STATED, NOT JUST DISPLAYED.
    # "$0" in a card beside four other numbers reads as a rounding artifact.
    # It is the actual finding: no pathway on the individual-health arm
    # derives to evidence-qualified end to end. An illustrative scenario may
    # sit beside that sentence but may never stand in for it.
    zero_statement = ""
    # `is None`, NOT falsiness. `if not total` put a measured 0.0 down
    # the same branch as an absent total, and the page then rendered
    # BOTH at once: a "$0" card above prose asserting the total is not
    # available and "none is rounded to zero". A measured zero is
    # reachable -- one +5,000 and one -5,000 credit in one construct --
    # and the whole point of returning None was that these two states
    # stay distinguishable.
    # THE REASON THE TOTAL IS ABSENT, when decision-model rows exist
    # (2026-09-27): each is priced, and each rests on an input still to
    # validate -- not "no pathway may contribute"
    _mrows = [r for r in qualified.results if r.mechanism == "modeled_total"
              and r.value is not None and r.arm in ("", "individual_health")]
    _modeled_reason = (
        "Every priced decision-model result rests on at least one input "
        "still to validate, named beside it (B below); none is "
        "evidence-qualified, so none may be presented as this total."
        if _mrows else "")
    if head.get("evidence_qualified_total") is None:
        others = [
            ("partially supported", head["partially_supported_total"]),
            ("assumption-driven", head["assumption_driven_total"]),
            ("scenario or synthetic", head["scenario_or_synthetic_total"]),
        ]
        _bk = {"partially supported": "BUCKET_PARTIALLY_SUPPORTED",
               "assumption-driven": "BUCKET_ASSUMPTION_DRIVEN",
               "scenario or synthetic": "BUCKET_SCENARIO_OR_SYNTHETIC"}
        shown = ", ".join(f"{_ea.anchor(_hp.get(_bk[label]), _money(v))} "
                          f"{label}"
                          for label, v in others if v is not None)
        elsewhere = (f" Value does appear in other categories ({shown}), but "
                     f"none of it is evidence-qualified and none of it may be "
                     f"presented as this total." if shown else "")
        # NOT "$0", AND THE DIFFERENCE IS THE WHOLE FINDING. "$0"
        # asserts a measured portfolio value of zero dollars. What is
        # true is that no pathway produced a creditable figure at all,
        # which is a statement about the evidence and not about the
        # money. A reader cannot tell those apart from "$0", and the
        # machine-readable side now carries `null` for the same reason.
        zero_statement = (
            '<p class="econ-model econ-qual-zero"'
            + _ea.row(*(_hp.get(_bk[label]) for label, v in others
                        if v is not None)) + '><strong>The '
            'evidence-qualified individual-health total for this run is '
            'NOT AVAILABLE.</strong> '
            + (_modeled_reason if _modeled_reason else
               'No pathway currently carries an '
               'economic role that permits it to contribute to a total: each '
               'is a refused pathway, a benchmark alternate, or a decision no '
               'adjudication has yet found creditable.') + ' No figure is withheld '
            'and none is rounded to zero: there is no qualified figure to '
            'report. That is a statement about what has been adjudicated, '
            'not a statement that no risk was '
            f'found.{elsewhere}</p>')

    suppressed = ""
    if d["surfaces_suppressed"]:
        # THE SURFACES IN WORDS (E-452): the values of `Surface` are engine keys ("pooled_economics"), and the closed table of reader words
        # (`report/reader_text.py`) names them, so no key reaches a reader in a code span
        from report.reader_text import IDENTIFIER_WORDS
        from report.reader_text import words as _words
        names = ", ".join(_esc(IDENTIFIER_WORDS.get(x) or _words(x))
                          for x in d["surfaces_suppressed"])
        # SUPPRESSION IS RETIRED; QUALIFICATION DECIDES BOOKING, NOT
        # VISIBILITY (§33). What personal mode still withholds is the
        # independent RENDERERS of these surfaces, which build figures
        # outside the qualification gate. Their canonical results are shown
        # below, each with its state.
        suppressed = (
            f'<p class="econ-model"><strong>In personal mode</strong> the '
            f'independent renderers for {names} are replaced by their '
            f'canonical results, shown in sections C to F with their states: '
            f'the figures stay visible, and none is booked unless it '
            f'qualifies.</p>')

    # ── SECTIONS A-G (§34). Every entry is read off the canonical object:
    # its value, state, arm and eligibility. Nothing here decides anything.
    rec = d["reconciliation"]
    pairs = list(zip(qualified.results, d["results"]))

    _beside = _CALCULATED_BESIDE.get()
    _beside_notes = ({id(r): _beside.note(row.get("source_finding") or "", r.benefit_id) for r, row in pairs if r.value is None}
                     if _beside is not None else {})
    _beside_has = ({id(r): _beside.has_value(row.get("source_finding") or "") for r, row in pairs if r.value is None}
                   if _beside is not None else {})

    def _val(r) -> str:
        if r.value is None:
            # NEVER A BARE "not valued" (project, 2026-12-02): the finding's calculated value, or the one line saying why it has none,
            # stands beside it, labeled and in no total. The evidence verdict beside it is unchanged.
            return "not valued" + _beside_notes.get(id(r), "")
        if r.unit == "USD":
            return _ea.anchor(_ent[id(r)], _money(r.value))
        return (_ea.anchor(_ent[id(r)], f"{r.value:,.4f}", fmt="num")
                + f" {_esc(r.unit)}")

    def _reason(r) -> str:
        """The row's evidence-side reason; beside a calculated value, the sentences that say no figure exists are made exact."""
        from report.calculated_total import fresh_reason
        return fresh_reason(r.reason or "") if _beside_has.get(id(r)) else (r.reason or "")

    def _entry(r, row) -> str:
        what = ((row.get("context") or {}).get("label")
                or row.get("source_finding") or r.benefit_id or "—")
        # THE SAME BADGE AS EVERY OTHER PAGE (2026-09-27): the state and,
        # where the state does not say it, the qualification
        return (f'<li{_ea.row(_ent[id(r)])}><strong>{_esc(what)}</strong> '
                f'&middot; '
                f'{_esc(r.quantity)}: {_val(r)} &middot; '
                f'<span class="econ-badge">'
                f'{_esc(economic_category_badge(_ent[id(r)]))}</span>'
                f'<div class="econ-sub"{_ea.INPUT}>'
                f'{_esc(_cut_at_word(_reason(r), 220))}</div>'
                f'</li>')

    def _section(title, picked, empty) -> str:
        body = ("".join(_entry(r, row) for r, row in picked)
                if picked else f'<li class="econ-sub">{empty}</li>')
        return (f'<h4 style="margin:14px 0 4px">{title}</h4>'
                f'<ul style="margin:0;padding-left:18px">{body}</ul>')

    _other_arms = ("replacement_testing", "reproductive", "family_cascade")
    _he, _hr = _hp.get("HEADLINE"), _hp.get("RESIDUAL")
    # NO DONOR TOTAL WHILE A PRICED DECISION WAITS ON UNOBSERVED CONTEXT
    # (project, 2026-09-27): the ledger's sum is stated as what it is -- the
    # results eligible under the available context -- and never as the
    # donor's value
    _dv = d.get("donor_value") or {}
    _blocked = _dv.get("state") == "NOT_ESTABLISHED_CONTEXT"
    # THE CREDITED RESULTS ARE LISTED IN A, WHERE THEY ARE COUNTED
    # (2026-09-27); B is what is NOT credited
    _credited_pairs = [(r, row) for r, row in pairs if row["additive"]]
    sec_a = (
        f'<div{_ea.row(_he, _hr)}>'
        '<h4 style="margin:14px 0 4px">A. Qualified personal medical value'
        '</h4>' + (
            (f'<p class="econ-model"><strong>{_esc(_dv.get("label") or "")}'
             f'</strong> &mdash; {_esc(_dv.get("reason") or "")}. Ledger sum of '
             'the credited results eligible under available donor context, '
             'each with its age restriction (EVIDENCE-QUALIFIED'
             + (' &middot; TRUE ZERO' if rec["headline_value"] == 0 else '')
             + '): ' if _blocked else '<p class="econ-model"><strong>')
            + f'{_ea.anchor(_he, _money(rec["headline_value"]), role=None if _blocked else "headline")}'
            + ('' if _blocked else '</strong>')
            + f' from {len(rec["contributions"])} reconciled '
            f'contribution(s); residual '
            f'{_ea.anchor(_hr, _money(rec["residual"]))}.'
            + (' Every credited result is a measured null (a trial found no '
               'effect): a measured zero, not an absence; the priced '
               'decision models are in B.'
               if rec["headline_value"] == 0 and _mrows and all(
                   not c.get("value") for c in rec["contributions"])
               else '') + '</p>'
            if rec["headline_value"] is not None else
            '<p class="econ-model">NOT AVAILABLE &mdash; no quantity '
            'qualifies. That is not a figure of zero.</p>') + '</div>'
        + ('<ul style="margin:0;padding-left:18px">'
           + "".join(_entry(r, row) for r, row in _credited_pairs) + '</ul>'
           if _credited_pairs else ''))
    sections = (
        sec_a
        + _section("B. Additional individual-health model outputs",
                   [(r, row) for r, row in pairs
                    if r.arm not in _other_arms
                    and r.quantity not in ("ΔLY", "ΔQALY", "VOI")
                    and row["economic_state"] != "QUALIFIED"
                    and not row["additive"]],
                   "none")
        + _section("C. Potential life-years and QALYs",
                   [(r, row) for r, row in pairs
                    if r.quantity in ("ΔLY", "ΔQALY")
                    and r.arm not in _other_arms], "none modeled")
        + _section("D. Future testing and replacement (payer)",
                   [(r, row) for r, row in pairs
                    if r.arm == "replacement_testing"], "none")
        + _section("E. Reproductive and family planning",
                   [(r, row) for r, row in pairs
                    if r.arm in ("reproductive", "family_cascade")], "none")
        + _section("F. Value of information",
                   [(r, row) for r, row in pairs if r.quantity == "VOI"],
                   "none"))

    ledger = ""
    ledger_cards = ""
    for r, row in pairs:
        ident = getattr(r, "economic_identity", None)
        label = DISPLAY_LABEL[r.qualification.status]
        dims = {x.dimension.value: x for x in r.qualification.dimensions}
        comp = dims.get("comparator")
        ledger += (
            f'<tr{_ea.row(_ent[id(r)])}><td>{_esc(r.quantity)}</td>'
            f'<td data-econ-raw-id="{_esc(r.benefit_id or "")}">{_esc(plain_id(r.benefit_id))}</td>'
            f'<td data-econ-raw-id="{_esc(ident.economic_pathway_id if ident else "")}">{_esc(plain_id(ident.economic_pathway_id if ident else ""))}</td>'
            f'<td>{_esc(row.get("source_finding") or "—")}</td>'
            f'<td>{_esc(r.arm or "—")}</td>'
            f'<td>{_esc(r.beneficiary or "—")}</td>'
            f'<td>{_val(r)}</td><td>{_esc(r.unit) if r.value is not None else ""}</td>'
            + _state_cell(r, label, row["economic_state"])
            + f'<td>yes</td>'
            f'<td>{"yes" if r.bookable else "no"}</td>'
            f'<td>{"yes" if r.headline_eligible else "no"}</td>'
            f'<td>{"yes" if row["additive"] else "no"}</td>'
            f'<td>{"established" if comp is not None and comp.established else "not established"}</td>'
            f'<td class="econ-sub"{_ea.INPUT}>'
            f'{_esc(_cut_at_word(_reason(r), 300))}</td></tr>\n')
        ledger_cards += _ledger_card(r, row, comp, label, _val(r), _ent[id(r)], _reason(r))
    sec_g = (
        '<h4 style="margin:14px 0 4px">G. Qualification ledger</h4>'
        '<div class="tbl-wrap econ-ledger-table"><table class="econ-table"><thead><tr>'
        '<th>Quantity</th><th>Benefit identity</th><th>Pathway</th>'
        '<th>Finding</th><th>Arm</th><th>Beneficiary</th><th>Value</th>'
        '<th>Unit</th><th>Qualification</th><th>Visible</th>'
        '<th>Bookable</th><th>Headline eligible</th><th>Additive</th>'
        '<th>Comparator</th><th>Reason</th></tr></thead><tbody>'
        + ledger + '</tbody></table></div>'
        '<ul class="econ-ledger-cards">' + ledger_cards + '</ul>'
        '<p class="econ-model">No total is stated across these sections: '
        'they answer different questions, for different beneficiaries.</p>')

    _hps = _hp.get("BUCKET_PARTIALLY_SUPPORTED")

    def _tile_calc(status: str, tile: str) -> str:
        """The calculated total of the findings behind the rows a count tile counts, labeled and in no total, under the tiles ('' outside a
        report). It sits after the interpretation rule, not between a tile's figure and the words that say what kind of zero it is."""
        if _beside is None:
            return ""
        note = _beside.summary(row.get("source_finding") or "" for r, row in pairs if r.qualification.status.value == status)
        return note.replace("Calculated for these rows:", f"Calculated for the rows behind \u201c{tile}\u201d:", 1)

    return f"""
<div class="econ-panel"{_ea.SCOPE}>
  <h3>Economic results — qualified</h3>
  <p class="econ-model">Every figure below carries a derived qualification.
  The authoritative total admits only <strong>evidence-qualified</strong>
  results on the individual-health arm.</p>
  <div class="econ-cards"{_ea.BLOCK}>
    {(f"""<div class="econ-card"><div class="econ-card-v">Not established</div>
      <div class="econ-card-l">Donor-specific value: {_esc(_dv.get("label") or "")}</div></div>"""
      if _blocked else f"""<div class="econ-card"{_ea.row(_he)}><div class="econ-card-v">
      {_ea.anchor(_he, _money(head['evidence_qualified_total']),
                  role="headline")}</div>
      <div class="econ-card-l">Evidence-qualified total</div></div>""")}
    <div class="econ-card"{_ea.row(_hps)}><div class="econ-card-v">
      {_ea.anchor(_hps, _money(head['partially_supported_total']))}</div>
      <div class="econ-card-l">Partially supported</div></div>
    <div class="econ-card"><div class="econ-card-v">
      {head['unresolved_count']}</div>
      <div class="econ-card-l">Unresolved results</div></div>
    <div class="econ-card"><div class="econ-card-v">
      {head['refused_count']}</div>
      <div class="econ-card-l">Refused on policy</div></div>
  </div>
  {zero_statement}
  <p class="econ-model">{_esc(d['interpretation_rule'])}</p>
  {_tile_calc("unresolved", "Unresolved results")}{_tile_calc("refused", "Refused on policy")}
  {suppressed}
  {sections}
  {sec_g}
  {excluded}
</div>
"""


def _econ_disposition_cell(f: dict) -> str:
    """The economic DISPOSITION already computed for this finding.

    WHY THIS EXISTS. `EconEligibility.resolve` produces a typed `EconStatus`
    that says exactly why a row carries no money -- not actionable at this
    genotype, no pathway of its own, reproductive rather than personal,
    duplicate of another pathway, one named parameter missing. It is stamped
    onto every record as `econ_status`, and the renderer referenced it zero
    times. What the reader saw instead was a result-QUALITY badge answering a
    different question, beside a coerced `$0`.

    So a carrier row read "$0 ... UNRESOLVED", which states the opposite of
    what the engine had already concluded: that a heterozygous carrier has no
    personal-health pathway to price at all.
    """
    status = (f.get("econ_status") or "").strip()
    if not status:
        return ""
    # Producers store the enum's lowercase `.value`; the comparison below was
    # written against the uppercase name, so a modeled row never matched and
    # every label kept its "econ" prefix.
    status = status.upper()
    label = status.removeprefix("ECON_").replace("_", " ").lower()
    reason = (f.get("econ_exclusion_reason") or "").strip()
    cls = "econ-disp-priced" if status == "ECON_MODELED" else "econ-disp-unpriced"
    out = ""
    if f.get("valuation_state") == "actionable_but_unvalued":
        # A TEXTUAL BADGE, not a color: the state must survive print and PDF.
        out += ('<span class="econ-badge">ACTIONABLE BUT UNVALUED</span> ')
    out += f'<span class="{cls}">{_esc(label)}</span>'
    if reason:
        out += f'<div class="econ-sub">{_esc(reason)}</div>'
    return out


def economic_entity_key(finding: dict) -> str:
    """The stable per-row identity the production HTML is anchored on.

    ONE IMPLEMENTATION, shared with the parity checker, because two
    derivations of one key is how a checker comes to agree with itself
    while disagreeing with the document.

    Preference order, and none of it is positional or monetary:

      * `canonical_benefit_id` where the row declares one -- unique across
        every row that has it on the fixtures measured;
      * else `economic_pathway_id` plus the finding text. The pathway id
        alone is NOT enough: five rows share one on a real profile, which
        is legitimate (two findings acting on one pathway) and would emit
        duplicate anchors. The finding text is a disambiguator here, never
        the identity on its own.
      * else "" -- NO ANCHOR. A synthesized identity for a row that
        declares none would be display-title-alone, which is exactly what
        cannot be trusted to be stable. An unanchored row is reported as
        unanchored by the checker rather than silently matched.
    """
    bid = str(finding.get("canonical_benefit_id") or "").strip()
    if bid:
        return f"benefit:{bid}"
    pid = str(finding.get("economic_pathway_id") or "").strip()
    if pid:
        return f"pathway:{pid}|{str(finding.get('finding') or '').strip()}"
    return ""


def _pgx_qualification_html(economics_result: dict | None) -> str:
    """PGx value withheld on demonstrated defects, and what qualifies the rest.

    TWO DIFFERENT STATEMENTS, KEPT APART. A pathway whose effect was measured
    and found null has lost its value here and the amount is named. A pathway
    whose provenance simply is not wired into the canonical CEA registry keeps
    its value -- so the counts below say how much of the retained figure is
    fully sourced and how much is pending review, without implying the
    pending part is worth nothing.
    """
    res = economics_result or {}
    withheld = res.get("pgx_value_withheld") or []
    rows = res.get("findings_with_economics") or []
    qualified = [r for r in rows if r.get("cea_review_status")]
    if not withheld and not qualified:
        return ""

    removed_html = ""
    if withheld:
        from core import provenance_labels as _pl
        from econ.pathways.pgx.pgx_value_qualification import printed_result
        from report import econ_anchor as _ea
        from report.components.provenance_label import label_html as _label_html

        def _source_value(e: dict) -> str:
            """The source's own printed result beside the withheld value (project, 2026-11-29; inventory HV-13): labeled Published, cited, in
            words, never a tooltip. The program's own curated amount is NOT shown: `value_note` says why."""
            gene = str(e.get("finding", "")).split()[0] if e.get("finding") else ""
            pr = printed_result(gene)
            if pr is None:
                return ""
            return (f'<div class="pgx-source-value" style="margin:4px 0 2px">'
                    f'{_label_html(_pl.PUBLISHED, pr.citation)} '
                    f'<span{_ea.INPUT}>{_esc(pr.statement)}</span> <small>{_esc(pr.scope)}</small>'
                    f'<div><small>{_esc(pr.value_note)}</small></div></div>')
        # the reason restates the trial result the value was withheld on: its
        # basis, an input, never a result
        items = "".join(
            f'<li data-pgx-withheld="{_esc(str(e.get("finding", "")))}">'
            f'<strong>{_esc(str(e.get("finding", "")))}</strong> &mdash; '
            f'value withheld. '
            f'<span{_ea.INPUT}>{_esc(str(e.get("reason", "")))}</span>'
            f'{_source_value(e)}</li>'
            for e in withheld)
        # THE PROGRAM'S OWN AMOUNT STAYS UNSHOWN, THE SOURCE'S RESULT IS SHOWN. "NO AMOUNT FOR A WITHHELD VALUE" (2026-09-26): printing "$162
        # and 0.0027 QALY withheld" put a figure on the page for an effect the evidence refuted -- a number the model declines to stand behind,
        # with no canonical result behind it (the parity audit flagged it UNANCHORED once a corrected synthetic genome reached CYP2D6 IM).
        # That stands for the program's own amount, which stays in the economics result for audit. The author (2026-11-29, "fix ALL hidden
        # values that are calculated"; inventory HV-13) reversed the rest: what the source itself printed is shown beside the withheld
        # value, labeled Published and cited, so the reader sees what the evidence says instead of a bare "withheld".
        removed_html = (
            f'<strong>Value withheld on demonstrated evidence defects: '
            f'{len(withheld)} pathway(s).</strong> '
            f'Each failed on a defect the audit DEMONSTRATED &mdash; an '
            f'effect measured and not found, or a registered quantity that '
            f'does not denote one estimable thing &mdash; not merely on '
            f'absence from a registry. The '
            f'finding itself is still reported, with its genotype and dosing '
            f'guidance: the arithmetic ran and the number is withheld, which '
            f'is not the same as a finding that was never produced.'
            f'<ul style="margin:6px 0 0;padding-left:18px">{items}</ul>')

    counts: dict[str, int] = {}
    named: dict[str, list[str]] = {}
    for r in qualified:
        k = str(r.get("cea_review_status"))
        counts[k] = counts.get(k, 0) + 1
        named.setdefault(k, []).append(str(r.get("finding") or r.get("gene") or "").strip())
    retained_html = ""
    if counts:
        pretty = {
            "DEFENSIBLE_PRODUCTION_VALUE":
                "evidence and provenance both support the figure",
            "DEFENSIBLE_PROVENANCE_NOT_CANONICALLY_WIRED":
                "sourced evidence exists, but it is not yet connected to "
                "the model's cost-effectiveness inputs",
            "RESEARCH_GAP":
                "cannot yet be confirmed or rejected; retained and flagged",
            "ACTUALLY_UNSUPPORTED":
                "the evidence measured no effect, or the registered quantity does not denote one estimable thing; the program's own figure is not "
                "shown, and the source's printed result is",
        }
        bits = "".join(
            f'<li><strong>{v}</strong> &mdash; {_esc(pretty.get(k) or str(k).replace("_", " ").lower())}: '
            f'{_esc("; ".join(dict.fromkeys(n for n in named.get(k, ()) if n)))}</li>'
            for k, v in sorted(counts.items(), key=lambda kv: -kv[1]))
        retained_html = (
            f'<div style="margin-top:8px">What qualifies the pharmacogenomic '
            f'figures that remain:'
            f'<ul style="margin:6px 0 0;padding-left:18px">{bits}</ul></div>')

    return f"""
  <div class="econ-pgx-qualification" style="border:1px solid #d8dee8;
       background:#f7f9fc;border-radius:10px;padding:11px 13px;margin-top:10px;
       font-size:.87em;color:#4a5466">
    {removed_html}{retained_html}
  </div>"""


def _projected_value_box_rows(economics_result: EconomicsResult,
                              modeled_total: dict | None) -> Callable[[dict], str]:
    """Build the projected values once; return a function giving an unvalued row its projected-value box row."""
    # THE SOUND VALUE BESIDE WHAT GENOMELENS PROJECTS (project, 2026-10-21): each row this table does not value carries the same
    # two-sided box the value chart prints, from the same function the payload stores (econ/projected_value.py)
    _pv_by_name: dict = {}
    try:
        from econ.totals.projected_value import entry_for as _pv_entry
        from econ.totals.projected_value import projected_values as _pvf
        from report.economic_opportunity import projected_chip as _pvbox
        _pv_mt = dict(modeled_total or {})
        _pv_by_name = {str(e.get("finding") or "").strip().lower(): e
                       for e in _pvf(economics_result, _pv_mt)["entries"]}
    except Exception as exc:     # the projected-value computation is a large subsystem: logged, not narrowed
        logger.warning("building the projected values for the economics table failed (%s: %s); each row not valued "
                       "looks its box up on its own", type(exc).__name__, exc)
        _pv_by_name = {}

    def _entry_of(f: dict):
        """The projected entry of one row this table does not value, or None."""
        _pve = _pv_by_name.get(str(f.get("finding") or "").strip().lower())
        if _pve is None and _pv_by_name is not None:
            try:
                _pve = _pv_entry(f, _pv_mt)
            # Broad on purpose: when the table-wide build above failed, `_pv_entry` may be unbound (a NameError);
            # that failure is logged once there, so this one, per row, is logged at debug.
            except Exception as exc:
                logger.debug("building the projected-value box for %r failed (%s: %s); the row has none",
                             f.get("finding"), type(exc).__name__, exc)
                _pve = None
        return _pve

    def _box_row(f: dict) -> str:
        """The projected-value box row under one row this table does not value, or "" when it has none."""
        _pve = _entry_of(f)
        return f'<tr><td colspan="7" style="padding:0 6px 8px">{_pvbox(_pve)}</td></tr>\n' if _pve is not None else ""

    _box_row.entry = _entry_of          # the same entry fills the row's own figure columns (`_refused_row_html`)
    return _box_row


def _row_ents(f):
    """The canonical cost-offset, NPV and ROI entities one row's figures are anchored to."""
    # P6: each row's figures are anchored to the canonical results the one
    # converter builds from that row -- never re-derived here.
    from report import econ_anchor as _ea
    e = _ea.pgx_row_entities(f)
    off = e.get("EXPECTED_COST_OFFSET")
    return off, e.get("NPV_BENEFIT_MINUS_SPEND"), _ea.roi_entity(off)


def _top_interventions_html(economics_result: EconomicsResult, findings: list) -> str:
    """The top three bookable high-confidence interventions by ROI, each with its state; "" when none qualify."""
    from core.format import money as _money  # the shared formatter: sign first, never a false zero
    from econ.pathways.pathway import is_economically_eligible
    from report import econ_anchor as _ea

    # ── Main summary: high-confidence findings only (per the report's
    # confidence-tiering convention). The detailed table below keeps every
    # finding with its confidence badge.
    #
    # A withheld row is excluded here too. It may still carry `confidence:
    # high` -- that grade describes how well the GENE was read, not whether
    # the effect exists -- so without this filter a pathway with no published
    # effect could be ranked among the top interventions.
    #
    # And so is every row the canonical predicate refuses. Filtering only
    # `cea-refuted` let an actionable-but-unvalued HLA row rank here as
    # "ROI None:1, value — for —": a list of interventions ranked by value
    # may only hold rows that have one.
    high_conf = [f for f in (economics_result.get("high_confidence") or [
        f for f in findings if f.get("confidence") == "high"])
        if f.get("registry_basis") != "cea-refuted"
        and is_economically_eligible(f)
        # A ranked list of "top interventions" states a value judgment, so
        # it holds only rows the qualification would book. An UNRESOLVED
        # figure ranked here by ROI was printed with no state beside it.
        and f.get("result_bookable")]

    def _top_item(f):
        off, _npv, roi = _row_ents(f)
        roi_txt = _ea.ratio(roi, f"{f.get('roi')}:1", fmt="ratio_to_one")
        cost_txt = _ea.anchor(off, _money(f.get("intervention_cost")),
                              component="INTERVENTION_COST")
        # A ranked value carries its state in its own item: this list sat
        # beside the table's badges, not beside its own.
        return (
            f'<li{_ea.row(off, roi)}><strong>{_esc(f.get("finding",""))}'
            f'</strong> — '
            f'ROI <span class="econ-roi">{roi_txt}</span>, '
            f'value {_ea.anchor(off, _money(f.get("outcome_value")))} for '
            f'{cost_txt} '
            f'({_esc(f.get("cost_basis",""))}) '
            f'{_qualification_cell(f, f.get("confidence", "n/a"))}</li>')

    headline_html = ""
    if high_conf:
        top = sorted(high_conf, key=lambda f: (f.get("roi") or 0), reverse=True)[:3]
        items = "".join(_top_item(f) for f in top)
        headline_html = (
            '<div class="econ-headline"><h3>Top high-confidence interventions</h3>'
            f'<ul class="econ-headline-list">{items}</ul></div>'
        )
    return headline_html


def _findings_rows_html(findings: list, box_row: Callable[[dict], str]) -> str:
    """The findings table body in the module's ROI order: a refused row says why, a valued row is anchored."""
    from core.format import money as _money  # sign first, never a false zero
    from econ.pathways.pathway import economic_refusal
    from report import econ_anchor as _ea

    # ── Findings table (already ROI-ranked by the module) ──
    rows = ""
    for f in findings:
        conf = f.get("confidence", "n/a")
        roi = f.get("roi")
        roi_txt = f"{roi}:1" if roi is not None else "—"
        # NO PAYBACK COLUMN (review Q10, 2026-11-22). The benefit is booked
        # once at the horizon midpoint, so every repaid row printed the same
        # month (18): a constant of the convention, not a measurement.
        # QALY gain + cost-per-QALY are computed per finding but were dropped in
        # favor of the payer aggregate. Cost/QALY is the standard cost-
        # effectiveness metric (≈ <$50k/QALY is conventionally "cost-effective").
        qaly = f.get("qaly_gain")
        qaly_txt = f"{qaly:.3f}".rstrip("0").rstrip(".") if isinstance(qaly, int | float) else "—"
        if f.get("qaly_per_case") and qaly_txt != "—":
            # the loss per case avoided, not an expected gain (round 8, L)
            qaly_txt += '<div class="econ-sub">per case avoided</div>'
        cpq = f.get("cost_per_qaly")
        cpq_sub = (
            f'<div class="econ-sub">{_money(cpq)}/QALY</div>'
            if isinstance(cpq, int | float)
            else ""
        )
        # THE PER-ROW ANCHOR. Without it a parity check can only search the
        # whole document, and a document-wide search passes when entity A
        # holds the wrong number while entity B elsewhere happens to hold
        # A's expected one. Escaped because an id carrying a quote would
        # otherwise break the tag rather than fail a test.
        _key = economic_entity_key(f)
        # THE ANCHOR LEADS THE TAG. The checker slices a block from the
        # anchor to the next one, so anything written before the anchor
        # falls outside the entity -- which put `class="conf-high"` out of
        # reach and made the confidence field unverifiable.
        _anchor = f'data-benefit-id="{_esc(_key)}" ' if _key else ""
        # REFUSED IS NOT ZERO. The registry loop writes 0 over a refused
        # value, and this row printed it as "$0" beside the cost of an
        # action the report declines to recommend. A refused row shows no
        # figure, and says why.
        _refused = economic_refusal(f)
        if _refused:
            rows += _refused_row_html(f, conf, _anchor, _refused, box_row)
            continue
        _off, _npv, _roi = _row_ents(f)
        rows += (
            f'<tr {_anchor}class="conf-{_esc(conf)}"'
            f'{_ea.row(_off, _npv, _roi)}>'
            f'<td><strong>{_esc(f.get("finding",""))}</strong>'
            f'<div class="econ-benefit">{_esc(f.get("clinical_benefit",""))}</div></td>'
            f'<td>{_ea.anchor(_off, _money(f.get("intervention_cost")), component="INTERVENTION_COST")}'
            f'<div class="econ-sub">{_esc(f.get("cost_basis",""))}</div></td>'
            f'<td>{_ea.anchor(_off, _money(f.get("outcome_value")))}</td>'
            f'<td>{qaly_txt}{cpq_sub}</td>'
            f'<td class="econ-roi"><strong>{_ea.ratio(_roi, roi_txt, fmt="ratio_to_one")}</strong></td>'
            f'<td>{_ea.anchor(_npv, _money(f.get("npv_personal_horizon")))}</td>'
            f'<td>{_econ_disposition_cell(f) or _qualification_cell(f, conf)}</td>'
            f'</tr>\n'
        )
    return rows


def _refused_row_html(f: dict, conf: str, _anchor: str, _refused: str, box_row: Callable[[dict], str]) -> str:
    """A row the economics refuses: its state and reason in place of a figure, then its projected-value box."""
    rows = ""
    # the badge says the verdict, not "refused", when the row carries
    # the modeled total's verdict (econ.per_finding_reconcile)
    _badge = {"COUNTED_ELSEWHERE": "VALUED BY ITS DECISION MODEL",
              "ZERO_DECISION_DELTA": "NO CHANGE IN CARE",
              "PRICED_CONTEXT_CONDITIONAL": "CONDITIONAL VALUE",
              "REPRODUCTIVE_INFORMATION_VALUE": "REPRODUCTIVE LEDGER",
              "NOT_ASSESSABLE": "NOT ASSESSABLE",
              "ACTIONABLE_FINDING_NO_ECONOMIC_ANCHOR": "UNQUANTIFIED",
              "EVIDENCE_INSUFFICIENT": "UNQUANTIFIED",
              "MODIFIER_ONLY": "MODIFIER ONLY"}.get(
        str(f.get("per_finding_state") or ""), "REFUSED")
    _state = (_econ_disposition_cell(f)
              or f'<span class="econ-badge">{_badge}</span>'
                 f'<div class="econ-sub">{_esc(_refused)}</div>')
    # THE FIGURE COLUMNS ARE FILLED FROM THE FINDING'S OWN CALCULATED VALUE (project, 2026-12-02): "— | not valued | — | — | —" sat above a box that
    # printed "about $738 if prescribed". Each figure is tagged with what it is; a true zero prints $0 with its kind; the evidence verdict
    # in the last cell is unchanged, and the figures are in no total.
    from report.calculated_total import numeric_cells
    _cost, _outcome, _qaly, _roi, _npv = numeric_cells(getattr(box_row, "entry", lambda _f: None)(f))
    _note = ('<div class="econ-sub">Evidence-qualified value: not valued. The figures in this row are calculated, labeled, and in no total.'
             '</div>')
    rows += (
        f'<tr {_anchor}class="conf-{_esc(conf)}">'
        f'<td><strong>{_esc(f.get("finding",""))}</strong>'
        f'<div class="econ-benefit">{_esc(f.get("clinical_benefit",""))}</div></td>'
        f'<td>{_cost}</td><td>{_outcome}</td><td>{_qaly}</td><td>{_roi}</td><td>{_npv}</td>'
        f'<td>{_state}{_note}</td></tr>\n')
    rows += box_row(f)
    return rows


def _clinic_dashboard_html(economics_result: EconomicsResult) -> str:
    """The clinic cohort panel, with the business model reported apart; "" when the cohort has no findings."""
    from core.format import money as _money  # the shared formatter: sign first, never a false zero
    # ── Clinic dashboard ──
    clinic = economics_result.get("clinic_dashboard") or {}
    clinic_html = ""
    if clinic.get("n_findings"):
        clinic_html = f"""
<div class="econ-panel">
  <h3>Clinic Cohort <span class="econ-pop">{clinic.get('patient_count')} patients</span></h3>
  <div class="econ-cards">
    <div class="econ-card"><div class="econ-card-v">{_money(clinic.get('avg_cost_per_patient'))}</div><div class="econ-card-l">Avg cost / patient</div></div>
    <div class="econ-card"><div class="econ-card-v">{_money(clinic.get('avg_benefit_per_patient'))}</div><div class="econ-card-l">Avg benefit / patient</div></div>
    <div class="econ-card"><div class="econ-card-v">{clinic.get('value_to_cost_ratio')}:1</div><div class="econ-card-l">Health value per $ spent</div></div>
    <div class="econ-card"><div class="econ-card-v">{clinic.get('total_qalys')}</div><div class="econ-card-l">QALYs across cohort</div></div>
  </div>
  <p class="econ-model">Across {clinic.get('patient_count')} patients — intervention cost
  {_money(clinic.get('total_cost'))}, cost averted {_money(clinic.get('total_benefit'))}.</p>
  <p class="econ-model" style="color:#8a94a3">
  <strong>Business model, reported separately:</strong>
  {_money(clinic.get('revenue_model_monthly'))}/patient/month at
  {int(float(clinic.get('gross_margin', 0)) * 100)}% gross margin
  ({clinic.get('payback_period_months')} months to recover the intervention cost
  from that margin). This is a commercial assumption, not a health-economic
  result &mdash; it has a different numerator from the figures above, and the
  earlier version combined the two into one &ldquo;ROI&rdquo;.</p>
</div>"""
    return clinic_html


def _cohort_corrections_html(payer: dict) -> str:
    """The cohort-corrections note when the benefit fell, then the ledger of findings that declined a value."""
    from core.format import money as _money  # the shared formatter: sign first, never a false zero
    _lg = payer.get("legacy") or {}
    _corr = payer.get("correction") or {}
    _red = payer.get("benefit_reduction") or 0
    corr_html = ""
    if _red > 0:
        corr_html = f"""
  <div class="econ-correction" style="border:1px solid #f0dcc0;background:#fffaf2;
       border-radius:10px;padding:11px 13px;margin-top:10px;font-size:.87em;
       color:#6b5330">
    <strong style="color:#8a5a00">Cohort corrections applied</strong><br>
    This block used to report the raw curated per-finding figures: every finding
    counted separately, no pooling of findings that act on one condition, no
    real-world adherence, no discounting, and average rather than marginal cost
    of illness. It claimed <strong>{_money(_lg.get('total_benefit'))}</strong>
    of savings and <strong>{_lg.get('total_qalys')}</strong> QALYs. Applying the
    same corrections the individual sheet already applies &mdash; marginal cost
    fraction {_corr.get('marginal_cost_fraction')}, midpoint discount
    {_corr.get('midpoint_discount')}, mean adherence
    {_corr.get('mean_adherence') if _corr.get('mean_adherence') is not None else 'none (no findings in the basis)'}, and correlated-target pooling &mdash; gives
    <strong>{_money(payer.get('total_cost_averted'))}</strong>, removing
    <strong>{_money(_red)}</strong> ({payer.get('benefit_reduction_pct')}%).<br>
    The old &ldquo;cost per QALY&rdquo; of {_money(_lg.get('cost_per_qaly'))} was
    gross intervention spend divided by QALYs &mdash; no cost offsets and no
    comparator, so not an ICER despite the label. It sat beside a claim of
    multi-billion savings, which cannot both be true.
  </div>"""

    # THE EXCLUSION LEDGER, RENDERED. A count of refusals with no list of
    # what was refused is a number a reader cannot check. It is also what
    # let the previous defect hide: the cohort booked -$4,865,000 from
    # five findings it had declined to price, and the only trace in the
    # payload was an exclusion count that did not include them. Naming
    # them is what makes the count falsifiable.
    _excl = _corr.get("excluded_not_valued") or []
    excl_html = ""
    if _excl:
        # EVERY DECLINED FINDING, WITH WHAT THE CURATED MODEL GIVES ONE PERSON (HV-65): the list stopped at 40 names, and no name carried
        # its figure; the figure is per person, labeled, never scaled to the cohort or summed
        _rows = "".join(
            f"<li><strong>{_esc(str(e.get('finding', '')))}</strong>"
            f"{(' &middot; ' + _esc(str(e.get('category')))) if e.get('category') else ''}"
            f" &mdash; {_esc(str(e.get('reason', '')))}{_shown_values_html(e.get('shown_values'))}</li>"
            for e in _excl)
        excl_html = f"""
  <div class="econ-excluded" style="border:1px solid #d8dee8;background:#f7f9fc;
       border-radius:10px;padding:11px 13px;margin-top:10px;font-size:.87em;
       color:#4a5466">
    <strong>Declined a value: {len(_excl)} finding(s)</strong><br>
    These findings are reported elsewhere and contribute nothing to the
    figures above &mdash; no saving, no QALY, and no intervention cost. A
    refusal to price a pathway is not a reason to charge the plan for acting
    on it, so both sides are withheld, not just the benefit.
    <ul style="margin:6px 0 0;padding-left:18px">{_rows}</ul>
  </div>"""
    corr_html += excl_html
    return corr_html


def _payer_projection_panel_html(payer: dict) -> str:
    """The cohort projection panel: members, cost, savings, value per dollar, cost per QALY, net cash, events."""
    from core.format import money as _money  # the shared formatter: sign first, never a false zero
    cpq = payer.get("cost_per_qaly")
    cpq_txt = (_money(cpq) if cpq is not None
               else "withheld &mdash; dominant")
    corr_html = _cohort_corrections_html(payer)

    payer_html = f"""
<div class="econ-panel">
  <h3>Cohort Projection <span class="econ-pop">{_esc(payer.get('scope', ''))}</span></h3>
  <p class="econ-model" style="color:#8a94a3;margin-top:2px">
    {_esc(payer.get('scope_note', ''))}</p>
  <div class="econ-cards">
    <div class="econ-card"><div class="econ-card-v">{payer.get('affected_members'):,}</div><div class="econ-card-l">Members affected</div></div>
    <div class="econ-card"><div class="econ-card-v">{_money(payer.get('total_cost'))}</div><div class="econ-card-l">Total intervention cost</div></div>
    <div class="econ-card"><div class="econ-card-v">{_money(payer.get('total_benefit'))}</div><div class="econ-card-l">Modeled savings</div></div>
    <div class="econ-card"><div class="econ-card-v">{payer.get('roi')}:1</div><div class="econ-card-l">Health value per $ spent</div></div>
    <div class="econ-card"><div class="econ-card-v">{cpq_txt}</div><div class="econ-card-l">Cost per QALY</div></div>
    <div class="econ-card"><div class="econ-card-v">{_money(payer.get('net_savings'))}</div><div class="econ-card-l">Net cash</div></div>
    <div class="econ-card"><div class="econ-card-v">{payer.get('intervention_events', 0):,}</div><div class="econ-card-l">Intervention-events</div></div>
  </div>
  <p class="econ-model" style="color:#8a94a3">{_esc(payer.get('intervention_events_note', ''))}</p>
  {corr_html}
</div>"""
    return payer_html


def _payer_with_declined_figures(economics_result: EconomicsResult, modeled_total: dict | None) -> dict:
    """The cohort view with each declined row's per-person figure from the projected table, decided with this report's decision models (E-133)."""
    from econ.totals.projected_value import projected_values, with_declined_figures
    payer = economics_result.get("payer_impact") or {}
    return with_declined_figures(payer, projected_values(economics_result, dict(modeled_total or {}))["entries"]) if payer else payer


def _cohort_projection_html(economics_result: EconomicsResult, modeled_total: dict | None = None) -> str:
    """The payer cohort projection, or the ledger of findings that declined a value when none carried one."""
    # ── Payer impact ──
    payer = _payer_with_declined_figures(economics_result, modeled_total)
    payer_html = ""
    # Declined a value, or carry one that is not qualified: the projection
    # admits neither, and both are named.
    _declined_all = ((payer.get("correction") or {}).get(
        "excluded_not_valued") or []) + (payer.get("not_projected") or [])
    if not payer.get("affected_members") and _declined_all:
        # NOTHING TO PROJECT IS NOT A PROJECTION OF ZERO. Every finding
        # declined a value, so the cohort figures would all be $0 -- a
        # modeled zero this engine never computed. The panel states that and
        # keeps the ledger, which previously vanished with it.
        _rows = "".join(
            f"<li><strong>{_esc(str(e.get('finding', '')))}</strong>"
            f" &mdash; {_esc(str(e.get('reason', '')))}{_shown_values_html(e.get('shown_values'))}</li>"
            for e in _declined_all)
        payer_html = f"""
<div class="econ-panel">
  <h3>Cohort Projection <span class="econ-pop">not valued</span></h3>
  <p class="econ-model">No finding carried a value to project, so no cohort
    figure is shown. {len(_declined_all)} finding(s) declined a value:</p>
  <ul style="margin:6px 0 0;padding-left:18px">{_rows}</ul>
</div>"""
    if payer.get("affected_members"):
        payer_html = _payer_projection_panel_html(payer)
    return payer_html


def _valuation_basis_html(economics_result: EconomicsResult) -> str:
    """What each figure rests on: the registry, curated, signal-only and hypothetical counts; "" when the first three are 0."""
    _nreg = economics_result.get("n_registry_valued", 0)
    _ncur = economics_result.get("n_curated_valued", 0)
    _nsig = economics_result.get("n_signal_only", 0)
    _nhyp = economics_result.get("n_hypothetical", 0)
    basis_html = ""
    if _nreg or _ncur or _nsig:
        basis_html = f"""
<div style="border:1px solid #dfe4ea;background:#f8f9fb;border-radius:9px;
     padding:10px 13px;margin-top:12px;font-size:.85em;color:#57606a">
  <strong>What each figure rests on.</strong>
  <strong>{_nreg}</strong> {"finding here is" if _nreg == 1 else "findings here are"} valued from the parameter
  registry — probability of the event, share of it the intervention prevents,
  and cost of illness, each carrying its own source and provenance tier, and
  computed the same way as the pooled analysis above so the two agree.
  <strong>{_ncur}</strong> {"is" if _ncur == 1 else "are"} valued from the curated per-finding tables,
  which carry a literature attribution but are <em>not</em> on the registry:
  they are part of the 313 unregistered figures, and no anchor exists for their
  condition yet.
  <strong>{_nsig}</strong> {"is" if _nsig == 1 else "are"} reported with no dollar value at all — a real
  risk signal with no intervention proven to change the outcome for an
  asymptomatic carrier. Pricing those would mean inventing an effect size.
  {f"<strong>{_nhyp}</strong> more {'is' if _nhyp == 1 else 'are'} marked <em>hypothetical / awareness</em>: "
"the addiction and top-prescribed-drug panels. They are awareness rather than costed "
   "interventions — and the one genuine prescribing decision among them is "
   "already priced under pharmacogenomics — so they contribute zero." if _nhyp else ""}
</div>"""
    return basis_html


def _personal_report_cohort_blocks(clinic_html: str, payer_html: str) -> tuple[str, str]:
    """In a personal report, the clinic and payer blocks are SHOWN, labeled (E-34, 2026-12-02: "nothing hidden").

    They project this genome onto a screening program: a payer's question, built from per-finding figures the canonical set classifies as
    unresolved, with no canonical representation of its own. A personal report used to omit them with one line. It now prints them inside an
    illustration container that says so first: not this person's value, in no total, never the evidence headline. The parity audit reads the
    container as an illustration only because its own text carries the badge (`report.econ_anchor.ILLUSTRATIVE_BADGES`).
    """
    from core.privacy_mode import ExecutionMode as _EMx
    from core.privacy_mode import active_mode as _amx
    if _amx() is _EMx.PERSONAL_LOCAL and (clinic_html or payer_html):
        from report import econ_anchor as _ea
        note = ('<p class="econ-model"><strong>ILLUSTRATION:</strong> the cohort and payer projections below describe a payer\'s screening '
                'program applied to this genome, not this person: they are built from per-finding figures that are not qualified, are in no '
                'total and are never the evidence headline.</p>')
        return "", f'<div{_ea.ILLUSTRATIVE}>{note}{clinic_html}{payer_html}</div>'
    return clinic_html, payer_html


def build_economics_html(economics_result: EconomicsResult | None, modeled_total: dict | None = None) -> str:
    """Render the per-finding health-economics section of the main HTML report.

    Stage: report assembly; the `_step_personal_mode` step of `report.assemble.build_html_report` calls it once
    per report, personal or not.
    Inputs: `economics_result`, the economics module's result (`findings_with_economics`, already ranked by ROI,
    `high_confidence`, `clinic_dashboard`, `payer_impact`, the valuation-basis counts and `disclaimer`), and
    `modeled_total`, the value-of-information modeled total, which gives each row this table does not value its
    projected-value box.

    Output: the section's HTML, in order: the top high-confidence interventions, what each figure rests on, the
    PGx qualification, the findings table, the clinic and payer cohort blocks (one line saying why they are
    omitted in a personal report) and the disclaimer. A `cea-refuted` row is left out of the table and the
    ranking rather than shown as $0. Returns "" when there is nothing to show (no module / no findings),
    matching every sibling renderer.
    """
    if not economics_result:
        return ""
    findings = economics_result.get("findings_with_economics") or []
    if not findings:
        return ""
    box_row = _projected_value_box_rows(economics_result, modeled_total)

    # ── WITHHELD IS NOT ZERO, AND THE PRICED TABLE IS FOR BOOKED VALUE ──
    #
    # A pathway whose effect was measured and not found has no economic
    # estimate. Rendering it as "$0" in the priced table would state that the
    # estimate IS zero, which is a different and much stronger claim than
    # declining to publish one -- and it is the claim a reader would carry
    # away. These rows keep their economic record internally, so provenance
    # and qualification stay traceable, and they are routed to the
    # qualification ledger below instead of the table.
    #
    # The clinical finding is unaffected: the phenotype, the genotype and the
    # dosing recommendation are rendered by `build_pgx_html` from the PGx
    # result, which this gate never touches.
    withheld_rows = [f for f in findings
                     if f.get("registry_basis") == "cea-refuted"]
    findings = [f for f in findings
                if f.get("registry_basis") != "cea-refuted"]
    if not findings and not withheld_rows:
        return ""

    headline_html = _top_interventions_html(economics_result, findings)
    rows = _findings_rows_html(findings, box_row)
    # THE NPV'S OWN HORIZON AND RATE, NOT TYPED (review Q10, 2026-11-22): the header said "3y" and the intro "3%"
    # whatever the NPV was computed over. The horizon is the records'; the rate is the registry's, read now.
    from econ.parameters.params import value as _param_value
    _npv_h = next((f.get("npv_horizon_years") for f in findings if f.get("npv_horizon_years")), None)
    _npv_head = f"NPV ({float(_npv_h):g}y)" if _npv_h else "NPV"
    _npv_intro = (f"its {float(_npv_h):g}-year NPV (discounted at {_param_value('discount_rate') * 100:g}%)" if _npv_h
                  else f"its NPV (discounted at {_param_value('discount_rate') * 100:g}%)")
    clinic_html = _clinic_dashboard_html(economics_result)
    payer_html = _cohort_projection_html(economics_result, modeled_total)
    basis_html = _valuation_basis_html(economics_result)
    clinic_html, payer_html = _personal_report_cohort_blocks(clinic_html, payer_html)
    from report import econ_anchor as _ea  # the section's scope and input markers

    disclaimer = _esc(economics_result.get("disclaimer", ""))

    return f"""
<section class="econ-section" id="health-economics"{_ea.SCOPE}>
<h2>Health Economics <span class="pro-pill">per finding</span></h2>
<p class="econ-intro"{_ea.INPUT}>
Per-finding economics, and the same figures scaled to a cohort. Health value and cash are reported separately rather than combined into a single return-on-investment number.
Each intervention's cost is weighed against the modeled value of the adverse
outcome it averts, with {_npv_intro}. The
outcome value is credited <em>once</em>, at the horizon midpoint: it is the value
of preventing one event.
</p>
{headline_html}
{basis_html}
{_pgx_qualification_html(economics_result)}
<div class="tbl-wrap">
<table class="econ-tbl"><thead><tr>
<th>Finding &amp; intervention</th><th>Cost</th><th>Outcome value</th>
<th>QALY gain</th><th>ROI</th><th>{_npv_head}</th><th>Confidence</th>
</tr></thead><tbody>{rows}</tbody></table>
</div>
{clinic_html}
{payer_html}
<p class="econ-disclaimer"><strong>Estimates only.</strong> {disclaimer}</p>
</section>
"""
