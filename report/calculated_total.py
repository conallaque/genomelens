# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The calculated total beside the evidence-qualified one, at the top of the report and of Part 2.

Layer: L3 presentation.

WHY THIS EXISTS (project, 2026-12-01: "the economic values are hidden. even if we calculate it it should be front and center in the section").
The program computes a projected personal total (`econ.totals.projected_value`: the evidence-supported value, the decision models' research
rows, and each projected finding once) and stored it on the economics payload, but a report printed it only inside the hypothetical
table of Part 2. The page-one tile and the head of Part 2 read "$0", with nothing beside it. His standing rules of 2026-09-24 and 2026-11-29
say a calculated value is shown, labeled, beside its caveat. So: two figures at equal size, side by side, never added.

NOTHING HERE CHANGES A TOTAL. The figure is the one `projected_values()` already returns, drawn once from it; it is marked as an illustration
under the program's own provenance label (`marked_html`), so the parity audit reads it as a separate calculation that sits in no total.
Measured nulls and guideline no-change findings stay zero in it (his 2026-09-24 rule), and a population average or a value whose call is not
established is shown on its row, not summed.
"""
from __future__ import annotations

import contextlib
import contextvars
import html as _html
import logging

from core import provenance_labels as _pl
from core.format import money
from report.components.provenance_label import marked_html

logger = logging.getLogger(__name__)

#: entries this report adds to the projected list beyond the curated table (the ROH-adjusted family-planning value, owner 2026-12-13), set by `report_lookup`; empty outside a build
_EXTRA_ENTRIES: contextvars.ContextVar = contextvars.ContextVar("report_calculated_extra_entries", default=())


def _projected(economics_result, modeled_total) -> dict:
    """`projected_values` with the report's extra entries (none unless `report_lookup` was given some, so every page is unchanged without them)."""
    from econ.totals.projected_value import projected_values
    extra = list(_EXTRA_ENTRIES.get())
    return projected_values(economics_result, dict(modeled_total or {}), extra_entries=extra or None)


LABEL = "Calculated for this genome"


def calculated_total(economics_result, modeled_total) -> dict | None:
    """The projected total (`value`, `n_projected_findings`, `share_on_assumptions`, ...) or None when it cannot be built.

    A failure is logged, never swallowed silently, and the caller prints nothing: the evidence-qualified figure beside it is unaffected.
    """
    try:
        return dict(_projected(economics_result, modeled_total).get("total") or {}) or None
    except Exception as exc:  # a large subsystem; the page must still build without this tile
        logger.warning("the calculated total could not be built (%s: %s); no calculated tile is shown", type(exc).__name__, exc)
        return None


def basis_sentence(total: dict) -> str:
    """One plain sentence: what is in the figure and what is not, and what it rests on."""
    n = int(total.get("n_projected_findings") or 0)
    share = total.get("share_on_assumptions")
    parts = [f"{n} projected finding{'s' if n != 1 else ''}"]
    if share is not None:
        parts.append(f"{round(float(share) * 100)}% of it rests on assumptions")
    out = ("Projected on stated assumptions, not clinically supported and not from published data for this genome; "
           + "; ".join(parts) + ". Never added to the evidence-qualified figure.")
    # THE LABELS OF WHAT IS ADDED (S-04: a headline summing figures of different kinds shows the split): the evidence-supported value, the research
    # models' rows and the projected scenarios are three kinds with three labels
    kinds = [(total.get("evidence_supported"), "evidence-supported"), (total.get("research_rows"), "from research models"),
             (total.get("projected_findings"), "projected scenarios (Estimated)")]
    if sum(1 for v, _ in kinds if v) > 1:
        out += " It adds " + ", ".join(f"{money(v)} {name}" for v, name in kinds if v) + "."
    if total.get("roh_family_planning") is not None:
        out += (f" It includes the ROH-adjusted family-planning value ({money(total['roh_family_planning'])}), hypothetical and conditional on a couple's own kinship "
                "equaling this genome's long-run F_ROH; it is in this total only, never in the evidence-supported one.")
    if total.get("civic_drug_action") is not None:
        out += (f" It includes {money(total['civic_drug_action'])} expected from acting on a drug-response finding in CIViC (a conditional value times a cited chance of the cancer); "
                "it is in this total only, never in the evidence-supported one.")
    split = total.get("of_which") or {}
    prev, nov = split.get("population_prevalence") or {}, split.get("no_value_verdict") or {}
    bits = []
    if prev.get("n"):
        bits.append(f"{money(prev['value'])} rests on population prevalence, not your genotype")
    if nov.get("n"):
        bits.append(f"{money(nov['value'])} on rows whose evidence verdict is no value")
    return out + (" Of the calculated figure, " + "; ".join(bits) + "." if bits else "")


def tile_html(economics_result, modeled_total, *, style: str = "") -> str:
    """The calculated tile, or "" when there is no projected total to show."""
    total = calculated_total(economics_result, modeled_total)
    if not total or total.get("value") is None:
        return ""
    value = float(total["value"])
    # NEVER A BARE ZERO (the zero-kinds rule): a total of nothing is "None calculated", not "$0"; the evidence side names its own kind of zero
    shown = money(value) if round(value) != 0 else "None calculated"
    body = (f'<div style="font-size:1.4em;font-weight:800;color:#0b4f9c">{_html.escape(shown)}</div>'
            f'<div style="font-size:.76em;color:#5b6673">{_html.escape(basis_sentence(total))}</div>')
    box = ('flex:1;min-width:230px;background:#f2f7fd;border:1.5px solid #0b4f9c;border-radius:10px;padding:13px 15px'
           + (";" + style if style else ""))
    return (f'<div style="{box}"><div style="font-size:.76em;color:#0b4f9c;text-transform:uppercase;letter-spacing:.04em">'
            f'{_html.escape(LABEL)}</div>'
            + marked_html(_pl.ESTIMATED if (total.get("share_on_assumptions") or 0) >= 0.5 else _pl.CALCULATED_FROM_PUBLISHED,
                          "published inputs combined by the program's own model and stated assumptions" + (
                              ", mostly assumptions" if (total.get("share_on_assumptions") or 0) >= 0.5 else ""), body, tag="div")
            + '</div>')


# ── a value on every row ─────────────────────────────────────────────────────────────────────────────────────────────────────────

#: how each projected state reads in the "Calculated" cell when it has no figure of its own to print
_NO_FIGURE = {
    "computed_zero": "zero: the evidence measures no effect or no change in care",
    "valued_by_decision": "valued once, by a decision model of this report (its row carries the figure)",
    "counted_elsewhere": "counted under another row; not repeated",
    "reproductive": "costed in the reproductive table, for a prospective child",
    "no_model_yet": "No model yet: being built, no number invented",
    "call_not_established": "No figure: the genotype call this value depends on is not established",
    "assumption_based": "No figure: the inputs it needs are not available",
    "population_average": "No figure: no population value is registered",
    "conditional": "No figure: the clinical context it depends on is not registered",
    "held_not_supported": "No figure: the model is held as not clinically supported",
}
#: A figure on a curated placeholder or an unconfirmed call is an ESTIMATE, not a calculation from published data (E-03/E-09, owner 2026-12-02: the
#: label said "Calculated from published data" beside the words "Placeholder estimate (assumption)")
_MARK = {"person_estimate": _pl.ESTIMATED, "conditional": _pl.ESTIMATED, "assumption_based": _pl.ESTIMATED, "call_not_established": _pl.ESTIMATED, "held_not_supported": _pl.ESTIMATED}


_CONTRADICTED = "contradicted by a measured null; never summed"


def contradicted_figure(e: dict) -> str:
    """The curated figure a measured null or a guideline's no-change contradicts, shown beside the zero under its label ('' when it has none).

    PROJECT DECISION, 2026-12-02 ("Show it, labeled"): this reverses the 2026-09-24/10-24 rule that kept the contradicted figure off the page.
    The evidence verdict (zero) and every total are unchanged: the figure is on its row as an illustration, said to be contradicted, and
    it is never a term of any sum (`computed_zero` is not in `_SUMMED`).
    """
    from report.economic_opportunity import _mz
    if str(e.get("state") or "") != "computed_zero" or e.get("projected_value") is None:
        return ""
    return marked_html(_pl.CALCULATED_FROM_PUBLISHED, None, f"{_mz(e['projected_value'])} <small>{_html.escape(_CONTRADICTED)}</small>", tag="span")


def _calc_cell(e: dict) -> str:
    """The Calculated cell of one finding: its projected figure under its provenance label, then every labeled value the finding carries
    (`shown_values`: a row's calculated estimate or the printed result of a measured null), or the state in words when it has neither.

    A finding that carries an estimate never reads "No model yet" (project, 2026-11-29: estimate, don't refuse). The estimate sits on its own
    line under its own label and flag, and is summed into nothing.
    """
    from econ.totals.projected_value import input_quality
    from report.components.provenance_label import shown_values_html
    from report.economic_opportunity import _mz
    st = str(e.get("state") or "")
    note = input_quality(e)[1]
    val = e.get("projected_value")
    shown = shown_values_html(e.get("shown_values"))
    if st == "computed_zero":
        return _html.escape(_NO_FIGURE[st]) + " " + contradicted_figure(e) + shown
    if st == "valued_by_decision" and e.get("decision_value") is not None:
        val, note = e["decision_value"], "its decision model's row"
    if val is None:
        if shown:
            return shown
        if st == "conditional" and e.get("conditional_value") is not None:
            ctx = str(e.get("context") or "a stated clinical context")
            return marked_html(_pl.ESTIMATED, None, f"{_mz(e['conditional_value'])} <small>if {_html.escape(ctx)}; no sourced chance that it "
                               "arises, so not weighted</small>", tag="span") + shown
        words = _html.escape(_NO_FIGURE.get(st) or "No model yet")
        pointer = str(e.get("pointer") or "")
        return words + (f" <small>({_html.escape(pointer)})</small>" if st == "valued_by_decision" and pointer else "")
    text = _mz(val) + (f" <small>({_html.escape(note)})</small>" if note else "")
    if st == "held_not_supported":
        text += " <small>not clinically supported; never summed</small>"
    return marked_html(_MARK.get(st, _pl.CALCULATED_FROM_PUBLISHED), None, text, tag="span") + shown


# ── the calculated value beside every "not valued" row of the qualified ledger ───────────────────────────────────────────────

#: a ledger row with no finding of its own, by the kind of its benefit identity: why no per-finding figure stands beside it
_BY_KIND = {
    "pooled": "A pooled quantity of the cohort model: shown once in the longer-run model views when the model ran, not per finding.",
    "meta": "The value of information of the whole report: shown once in the longer-run model views, not per finding.",
    "reproductive": "A reproductive row: costed per risk in the reproductive table, for a prospective child.",
    "prevent": "A prevention program: no per-finding calculated value is registered for it, and none is invented.",
}
_NO_VALUE = "No calculated value is registered for this row: no model covers it, and none is invented."
#: the states whose figure the projected total sums; a figure in any other state is shown on its row and added to nothing
_SUMMED = ("assumption_based", "conditional")


def _norm(text) -> str:
    import re
    return re.sub(r"\s+", " ", str(text or "")).strip().lower()


#: sentences of an evidence-side reason that stop being true to read once a labeled calculated value stands beside the row (project, 2026-12-02)
_STALE = (
    ("Reported without a figure, which is not a figure of zero.", ""),
    ("Reported without a dollar figure.", "No evidence-qualified figure."),
    ("no disease model of its own yet", "no evidence-qualified disease model (a labeled calculated value is shown beside this row)"),
    ("no GenomeLens model of this finding yet; research pending, no number invented", "no evidence-qualified model of this finding"),
)


def fresh_reason(text: str) -> str:
    """An evidence-side reason read beside a calculated value: the sentences that say no figure exists are made exact, or dropped."""
    for old, new in _STALE:
        text = text.replace(old, new)
    return " ".join(text.split())


class CalculatedBeside:
    """The calculated values of one report, found for a row of the qualified ledger by the finding the row is about.

    The same source as the side-by-side table (`econ.totals.projected_value`: each entry's projected figure, `shown_values` and the
    RC2 row estimates), so the two never disagree. It only reads: no evidence-qualified figure, verdict, count or total passes through
    it, and what it prints is labeled and in no total (project, 2026-12-02: the calculated value sits beside "not valued", never hidden).
    """

    def __init__(self, economics_result, modeled_total):
        self.entries: list[dict] = []
        try:
            mt = dict(modeled_total or {})
            self.entries = _with_row_estimates(list(_projected(economics_result, mt).get("entries") or ()), mt)
        except Exception as exc:
            logger.warning("the calculated values beside the ledger could not be built (%s: %s)", type(exc).__name__, exc)

    def entry(self, finding_text) -> dict | None:
        """The projected entry of a finding named as the ledger row names it (the same words, or one the other begins with)."""
        want = _norm(finding_text)
        if not want:
            return None
        for e in self.entries:
            if _norm(e.get("finding")) == want:
                return e
        for e in self.entries:
            have = _norm(e.get("finding"))
            if have and (have.startswith(want[:60]) or want.startswith(have[:60])):
                return e
        return None

    def for_gene(self, gene) -> list[dict]:
        """The entries that carry a calculated figure or labeled value and name this gene (its symbol as a word of the finding or its gene)."""
        import re
        g = str(gene or "").strip()
        if not g:
            return []
        pat = re.compile(rf"(?<![A-Za-z0-9]){re.escape(g)}(?![A-Za-z0-9])", re.I)
        return [e for e in self.entries
                if (pat.search(str(e.get("gene") or "")) or pat.search(str(e.get("finding") or ""))) and (_row_figure(e) or e.get("shown_values"))]

    def has_value(self, finding_text) -> bool:
        """True when the finding carries a calculated figure, a labeled value or a measured zero's terms on its entry."""
        e = self.entry(finding_text)
        return bool(e and (_row_figure(e) or e.get("shown_values") or e.get("projected_terms")))

    def note(self, finding_text, benefit_id="") -> str:
        """The block that stands beside one "not valued" row: its calculated value, or one line saying why it has none."""
        e = self.entry(finding_text)
        if e is not None:
            body = _calc_cell(e)
        else:
            kind = str(benefit_id or "").split(":")[1] if str(benefit_id or "").count(":") >= 2 else ""
            body = _html.escape(_BY_KIND.get(kind, _NO_VALUE))
        return ('<span class="econ-calc-beside" style="display:block;margin:3px 0"><small>Calculated for this genome, in no total:</small> '
                + body + '</span>')

    def summary(self, finding_texts) -> str:
        """The calculated total of the findings behind some rows (each finding once), beside a count tile; '' when nothing was asked."""
        seen: dict[int, dict] = {}
        for t in finding_texts:
            e = self.entry(t)
            if e is not None:
                seen[id(e)] = e
        if not seen:
            return ""
        summed = [e for e in seen.values() if e.get("state") in _SUMMED and e.get("projected_value") is not None]
        other = [e for e in seen.values() if e not in summed and (e.get("shown_values") or e.get("projected_value") is not None)]
        total = round(sum(float(e["projected_value"]) for e in summed), 2)
        parts = []
        if summed:
            parts.append(marked_html(_pl.CALCULATED_FROM_PUBLISHED, None, f"{money(total)} across {len(summed)} finding"
                                     f"{'s' if len(summed) != 1 else ''}", tag="span"))
        if other:
            parts.append(f"{len(other)} more with a labeled value shown on its row, not added")
        if not parts:
            parts.append("no calculated value is registered for these rows")
        return ('<div class="econ-sub" style="font-size:.78em">Calculated for these rows: ' + "; ".join(parts) + '. In no total.</div>')


def _with_row_estimates(entries: list[dict], modeled_total) -> list[dict]:
    """An entry with no labeled value of its own takes the row estimate that belongs to it (`econ.totals.row_estimates`), by the row's text.

    The projected list already does this where it builds an entry; this repeats it for an entry that reached the table another way, so the
    rule "a finding with an estimate prints it" does not depend on the path. Nothing is added to a finding that already has a value.
    """
    mt = dict(modeled_total or {})
    estimates = mt.get("row_estimates")
    if not estimates:
        return entries
    try:
        from econ.totals.row_estimates import shown_for
        wtp = mt.get("wtp")
        out = []
        for e in entries:
            if not e.get("shown_values") and e.get("projected_value") is None and e.get("state") in ("no_model_yet", "computed_zero", "held_not_supported"):
                est = shown_for(e, estimates, float(wtp) if wtp else None)
                if est:
                    e = {**e, "shown_values": est}
            out.append(e)
        return out
    except Exception as exc:
        logger.warning("row estimates could not be matched to the by-finding table (%s: %s)", type(exc).__name__, exc)
        return entries


_VERDICT_PREFIX = ("one verdict per finding:", "no earlier figure;", "the decision models' verdict:")


def evidence_reason(e: dict) -> str:
    """The Evidence-qualified cell of one finding: the sound value's own words, or the finding's specific verdict in plain words.

    Never the generic "Not able to be computed soundly" (project, 2026-12-02: on the prescribing rows it said nothing about WHY). The reason is
    the finding's own verdict (`why`, the text its ledger rows carry), cleaned of the engine's routing words and cut at a sentence, so the
    two columns of the side-by-side table and the ledger beneath it say the same thing.
    """
    from econ.qualification.per_finding_reconcile import MARK
    from econ.totals.projected_value import NOT_COMPUTED
    from report.reader_text import reader_text
    sound = str(e.get("sound_text") or "")
    if sound and sound != NOT_COMPUTED:
        return sound
    text = str(e.get("why") or "").replace(MARK, "").strip()
    if not text or text.lower().startswith("reported without a dollar figure"):
        text = str(e.get("pointer") or text or "").replace(MARK, "").strip()
    low = text.lower()
    for pre in _VERDICT_PREFIX:
        while low.startswith(pre):
            text, low = text[len(pre):].lstrip(), text[len(pre):].lstrip().lower()
    text = reader_text(text)
    if len(text) > 230:
        cut = max(text.rfind(". ", 0, 230), text.rfind("; ", 0, 230))
        text = text[:cut if cut > 80 else 230].rstrip(" ;.,") + "..."
    text = text[:1].lower() + text[1:] if text[:2].islower() or not text[1:2].isupper() else text
    return "Not evidence-qualified: " + (text.rstrip(".") + "." if text else "no model of this finding supports a value yet.")


# ── the headline block's unquantified counts, each with the calculated value of its rows ────────────────────────────────────────

def _row_figure(e: dict | None):
    """(value, label) of one finding's calculated figure: its projected value, else its first labeled estimate; None for none or a measured zero."""
    if not e or e.get("state") == "computed_zero":
        return None
    if e.get("projected_value") is not None:
        return float(e["projected_value"]), (_MARK.get(str(e.get("state") or ""), _pl.CALCULATED_FROM_PUBLISHED))
    for i in e.get("shown_values") or ():
        if i.get("value_usd") is not None:
            return float(i["value_usd"]), i.get("label") or _pl.CALCULATED_FROM_PUBLISHED
    return None


def _rider(lookup, labels) -> str:
    """"(calculated: $X over n of m rows, labeled; in no total)" for the rows behind one count, or the plain statement that none has a value."""
    labels = list(labels)
    entries = [lookup.entry(lab) for lab in labels]
    figs = [f for f in (_row_figure(e) for e in entries) if f]
    shown_only = [e for e in entries if e and not _row_figure(e) and e.get("shown_values")]
    parts = []
    if figs:
        est = any(lab == _pl.ESTIMATED for _, lab in figs)
        text = f"{money(sum(v for v, _ in figs))} over {len(figs)} of {len(labels)} row{'s' if len(labels) != 1 else ''}"
        whole = marked_html(_pl.ESTIMATED if est else _pl.CALCULATED_FROM_PUBLISHED, None, text, tag="span")
        # A SUBTOTAL OF MIXED LABELS SHOWS ITS SPLIT (RC7 S-04, 2026-12-04): the whole is tagged with the weakest label, and each label's own
        # share follows, so "Estimated" is never read as covering rows that are "Calculated from published data" (or the reverse).
        by_label: dict[str, list[float]] = {}
        for v, lab in figs:
            by_label.setdefault(lab, []).append(v)
        if len(by_label) > 1:
            split = "; ".join(marked_html(lab, None, f"{money(sum(vs))} over {len(vs)} row{'s' if len(vs) != 1 else ''}", tag="span")
                              for lab, vs in sorted(by_label.items(), key=lambda kv: (kv[0] != _pl.ESTIMATED, kv[0])))
            whole += f" (split by label: {split})"
        parts.append(whole)
    if shown_only:
        parts.append(f"{len(shown_only)} more with a labeled value on {'its' if len(shown_only) == 1 else 'their'} row, not added")
    if not parts:
        return " (no calculated value is registered for these rows)"
    return f" (calculated: {'; '.join(parts)}; labeled, in no total)"


#: the report being built: its calculated values, found once (`report_lookup`); `None` outside a build
_REPORT_LOOKUP: contextvars.ContextVar = contextvars.ContextVar("report_calculated_lookup", default=None)


@contextlib.contextmanager
def report_lookup(economics_result, voi_result, extra_entries=()):
    """Within this block every page of one report reads the same calculated values (`CalculatedBeside`), found once. `extra_entries` are projected entries the report adds to the calculated
    total (the ROH-adjusted family-planning value); the default adds none."""
    extra_token = _EXTRA_ENTRIES.set(tuple(extra_entries or ()))
    token = _REPORT_LOOKUP.set(CalculatedBeside(economics_result, (voi_result or {}).get("modeled_total")))
    try:
        yield _REPORT_LOOKUP.get()
    finally:
        _REPORT_LOOKUP.reset(token)
        _EXTRA_ENTRIES.reset(extra_token)


def assessment_html(mt) -> str:
    """The incomplete-assessment sentence with the calculated value of each unquantified count beside it ('' when the assessment is complete).

    The counts and their words are the engine's (`econ.qualification.monetization_state.assessment`); this adds, beside each, what the program
    calculates for those rows (project, 2026-12-02: "beside each count, the calculated value"). Nothing is added to a total.
    """
    a = (mt or {}).get("assessment") or {}
    if a.get("state") != "INCOMPLETE_ASSESSMENT":
        return ""
    try:
        from econ.qualification.monetization_state import INCOMPLETE_REASONS, REASON_PLAIN
        reasons = dict(a.get("reasons") or {})
        lookup = _REPORT_LOOKUP.get()
        if lookup is None:
            return _html.escape(str(a.get("sentence") or ""))
        parts = [f"{len(v)} {_html.escape(REASON_PLAIN[k])}" + _rider(lookup, v) for k, v in sorted(reasons.items()) if k in INCOMPLETE_REASONS]
        if not parts:
            raise ValueError("no incomplete reason")
        return ("INCOMPLETE ASSESSMENT: " + "; ".join(parts) + ". The quantified subtotal is not a conclusion that the genome has no further "
                "economic value.")
    except Exception as exc:
        logger.warning("the assessment sentence could not carry its calculated values (%s: %s)", type(exc).__name__, exc)
        return _html.escape(str(a.get("sentence") or ""))


# ── the numeric columns of a row the table does not value ─────────────────────────────────────────────────────────────────────────

#: the words tagged to a figure, by the state of the entry it comes from
_TAG = {"assumption_based": "Calculated", "conditional": "Conditional", "held_not_supported": "Held: not clinically supported",
        "population_average": "Published population average", "person_estimate": "Estimated for this genotype", "call_not_established": "Calculated, call not established",
        "valued_by_decision": "its decision model's figure"}


def _tagged(entry: dict, text: str) -> str:
    st = str(entry.get("state") or "")
    return marked_html(_MARK.get(st, _pl.CALCULATED_FROM_PUBLISHED), None, f"{text} <small>{_html.escape(_TAG.get(st, 'Calculated'))}</small>",
                       tag="span")


def numeric_cells(e: dict | None) -> tuple[str, str, str, str, str]:
    """Cost, Outcome value, QALY gain, ROI and NPV (10 years) for a finding whose table row has no figure of its own, read off its entry.

    The figures are the entry's own projected terms (`econ.totals.projected_value`), each tagged with what it is. A measured zero prints $0 with
    its kind, never "not valued"; a finding with no terms prints its labeled value or the state in words in the Outcome column; a finding
    with no entry says no calculated value is registered. Nothing here is a total, and none of it is booked.
    """
    from econ.totals.health_economics import calculate_roi
    from report.economic_opportunity import _mz
    why = lambda w: f"<small>{_html.escape(w)}</small>"          # noqa: E731
    none = why("no value registered")
    if e is None:
        return none, _html.escape(_NO_VALUE), none, none, none
    st = str(e.get("state") or "")
    if st == "computed_zero":
        sound = str(e.get("sound_text") or "")
        kind_key = ("no_change_in_care" if "no change in care" in sound else "measured_null" if "measured null" in sound else "")
        kind = "no change in care" if kind_key == "no_change_in_care" else "a measured zero: the evidence finds no effect"
        # "$0" WITH ITS KIND (project, 2026-12-02): the audit gate UNVALUED_RENDERED_AS_ZERO exempts only a zero carrying one of these two kinds
        # (`data-econ-zero-kind`); a "$0" on any other unvalued row still fails it. A zero of no known kind prints as the word.
        shown = f'<span data-econ-zero-kind="{kind_key}">$0</span>' if kind_key else "Zero"
        zero = marked_html(_pl.CALCULATED_FROM_PUBLISHED, None, f"{shown} <small>({_html.escape(kind)})</small>", tag="span")
        figure = contradicted_figure(e)
        return why("no action is costed for a zero"), zero + (" " + figure if figure else "") + _shown(e), "0", why("no ratio for a zero"), zero + (" " + figure if figure else "")
    terms = e.get("projected_terms") or {}
    if st in ("assumption_based", "conditional", "held_not_supported", "call_not_established") and terms.get("net") is not None:
        out = float(terms.get("avoided") or 0) + float(terms.get("qaly_value") or 0)
        cost = float(terms.get("intervention") or 0)
        roi = calculate_roi(cost, out) if cost else None
        return (_tagged(e, _mz(cost)), _tagged(e, _mz(out)), _html.escape(f"{float(terms.get('qaly') or 0):g}"),
                _html.escape(f"{roi}:1") if roi is not None else why("no program cost to divide by"), _tagged(e, _mz(e.get("projected_value") if e.get("projected_value") is not None
                                                                                    else terms["net"])))
    # NO BARE DASH (E-31): a column the entry cannot fill says why, and a labeled estimate that carries a QALY gain or a net value fills its own column
    sv = [v for v in e.get("shown_values") or () if isinstance(v, dict)]
    q = next((v for v in sv if v.get("qaly") is not None), None)
    net = next((v for v in sv if v.get("value_usd") is not None), None)
    return (why("no program cost is registered for this row"), _calc_cell(e),
            marked_html(q["label"], None, _html.escape(f"{float(q['qaly']):g}"), tag="span") if q else why("no QALY input"),
            why("needs a cost and an outcome"),
            marked_html(net["label"], None, _html.escape(_mz(net["value_usd"])), tag="span") if net else why("no net value computed"))


def _shown(e: dict) -> str:
    from report.components.provenance_label import shown_values_html
    return shown_values_html(e.get("shown_values"))


def gene_values_html(gene) -> str:
    """The labeled calculated values the report carries for one gene, under one line saying they are in no total ('' when it has none or outside a report)."""
    lookup = _REPORT_LOOKUP.get()
    if lookup is None:
        return ""
    es = lookup.for_gene(gene)
    if not es:
        return ""
    cells = "".join(f'<div style="margin:3px 0">{_html.escape(str(e.get("finding") or ""))}: {_calc_cell(e)}</div>' for e in es[:3])
    return ('<div class="econ-calc-beside" style="margin:4px 0"><small>Calculated for this genome, in no total:</small>' + cells + '</div>')


def routed_calc_cell(label, lookup=None) -> str:
    """The calculated cell of the entry a routing-table row names, as the ledger prints it ('—' outside a report or when none is registered).

    E-10 (RC7 G1): the routing table stated a class ("no dollar figure", "scenario only") for rows the ledger beside it valued. The row is found
    by its label, or by its leading gene symbol when the labels differ; the cell is the ledger's own `_calc_cell`, so there is one source.
    """
    lookup = lookup or _REPORT_LOOKUP.get()
    if lookup is None:
        return "—"
    e = lookup.entry(label)
    if e is None:
        import re
        for g in re.findall(r"[A-Z][A-Z0-9]{2,}(?:\*\d+:\d+)?", str(label).split(" — ")[0]):
            es = lookup.for_gene(g)
            if es:
                e = es[0]
                break
    if e is None or not (_row_figure(e) or e.get("shown_values") or e.get("conditional_value") is not None or e.get("projected_terms")):
        return "—"
    return _calc_cell(e) + " <small>In no evidence-qualified total.</small>"


def entry_items(states, lead: str) -> list[str]:
    """List items for the category sections, one per projected entry in `states` that carries a figure or a labeled value ([] in a public edition).

    E-14 (RC7 G1, owner 2026-12-02): "C. Values that hold only in a stated clinical context ... none for this genome" and "D. Alternatives and
    scenarios ... none for this genome" printed beside a table that carried conditional, population-average and held figures for the same
    findings. The category sections read the canonical results only; the projected entries are what the ledger-side tables read. This adds the
    entries, labeled and in no evidence-qualified total, so a section header and the table agree on the rows.
    """
    from report.public_export import is_public
    lookup = _REPORT_LOOKUP.get()
    if lookup is None or is_public():
        return []
    out = []
    for e in lookup.entries:
        if e.get("state") in states and (_row_figure(e) or e.get("shown_values") or e.get("conditional_value") is not None):
            out.append(f'<li><strong>{_html.escape(str(e.get("finding") or ""))}</strong> &middot; <em>{_html.escape(lead)}</em>: '
                       f'{_calc_cell(e)} <small>In no evidence-qualified total.</small></li>')
    return out


def by_finding_html(economics_result, modeled_total) -> str:
    """One row per finding, a Calculated cell beside an Evidence-qualified cell, for the head of Part 2 ('' when there are no entries).

    Both columns are read off the projected entries (`econ.totals.projected_value`): the evidence side is each entry's own sound value or the
    words saying why none can be computed soundly. Nothing is summed here, and nothing is booked.
    """
    try:
        entries = list(_projected(economics_result, modeled_total).get("entries") or ())
    except Exception as exc:
        logger.warning("the by-finding table could not be built (%s: %s)", type(exc).__name__, exc)
        return ""
    if not entries:
        return ""
    entries = _with_row_estimates(entries, modeled_total)
    rows = "".join(
        f'<tr><td>{_html.escape(str(e.get("finding") or ""))}</td><td>{_calc_cell(e)}</td>'
        f'<td>{_html.escape(evidence_reason(e))}</td></tr>'
        for e in entries)
    from report import econ_anchor as _ea
    return ('<div class="econ-panel" style="margin:14px 0"' + _ea.SCOPE + '><h4 style="margin:0 0 4px">Every finding, valued side by side</h4>'
            '<p class="econ-model">Each finding once. The Calculated column is what the program computes on published inputs and stated '
            'assumptions, under its label and in no total; the Evidence-qualified column is what a trial or guideline supports. The two are '
            'never added.</p><div class="tbl-wrap"><table class="econ-table"><thead><tr><th>Finding</th><th>Calculated for this genome</th>'
            '<th>Evidence-qualified</th></tr></thead><tbody>' + rows + '</tbody></table></div></div>')


# ── the longer-run model views ───────────────────────────────────────────────────────────────────────────────────────────────

def _voi_using_estimates(economics_result, modeled_total) -> tuple[str, str] | None:
    """(figure, basis) of the value of information computed with the calculated total in place of the missing priced values, or None when there is
    none to show (L11). The evidence rule's "not established" is unchanged; this row is labeled Estimated, never a total, never a headline."""
    if economics_result is None:
        return None
    try:
        t = (_projected(economics_result, modeled_total).get("total") or {}).get("voi_using_estimates")
    except Exception as exc:
        logger.warning("the estimated value of information could not be built (%s: %s)", type(exc).__name__, exc)
        return None
    if not t or t.get("calculated_total") in (None, 0, 0.0):
        return None
    price = (f"the test price this analysis charges ({money(t['test_price_charged'])})" if t["test_price_charged"]
             else "no test price (the file already exists, so the sequencing is sunk and not charged)")
    return (money(t["value"]),
            f"The calculated total of the findings' scenario values (the figure of the calculated tile above) less {price}. Estimated and not established: the "
            "scenarios rest on stated assumptions, so this is not the evidence-qualified value of information, which stays as stated above.")


def model_views_html(voi_result, economics_result=None) -> str:
    """The longer-run model outputs of the value-of-information analysis, as figures with their own state and no verdict ('' when none).

    WHY (project, 2026-12-01: nothing hidden). In a personal report the value-of-information renderer is replaced by the qualified set, so the
    health-capital, timing and behavioral figures the engine computes printed nowhere. That renderer cannot simply be switched back on: it
    also states a verdict ("worth doing") that a headline-class rule keeps out of a personal report (`test_hero_banner_is_qualified`). So
    this prints only the figures, each under the provenance label, with the engine's own statement of whether the model is established,
    and no recommendation. When the engine says no finding carries a priced value, the figures are the test cost set against nothing, and
    the line says exactly that.
    """
    v = dict(voi_result or {})
    rows: list[tuple[str, str, str]] = []
    est = _voi_using_estimates(economics_result, v.get("modeled_total"))
    if est is not None:
        rows.append(("Value of information using estimated values (not established)", est[0], est[1]))
    hc = v.get("health_capital") or {}
    if hc.get("available") and hc.get("monetized_gain") is not None:
        rows.append(("Health capital: monetized gain from information", money(hc["monetized_gain"]),
                     f"{hc.get('src') or ''}. An illustrative stock-and-flow model: it shows the direction and shape of the effect, not a "
                     "prediction of your health."))
    ro = v.get("real_option") or {}
    # THE TIMING ROWS ARE DEGENERATE WHEN NO FINDING CARRIES A PRICED VALUE (D-A-116): the model is run with no benefit, so its value of testing
    # now is exactly minus the test price. It is said on the row, not in a header that also covers rows built on positive inputs.
    degenerate = ("Degenerate: no finding carries a priced value, so this equals minus the test price (the test is "
                  "sequenced already: its price is sunk and not charged). ") if (ro.get("voi_state") or {}).get("established") is False else ""
    if ro.get("available") and ro.get("value_test_now") is not None:
        rows.append(("Timing: value of testing now", money(ro["value_test_now"]),
                     f"{degenerate}{ro.get('src') or ''}. At the assumed price decline and knowledge growth stated in the model."))
        if ro.get("option_value_of_waiting") is not None:
            rows.append(("Timing: option value of waiting", money(ro["option_value_of_waiting"]), f"{degenerate}The same model."))
    bh = v.get("behavioral") or {}
    if bh.get("available") and bh.get("prospect_theory_value") is not None:
        rows.append(("Behavioral: prospect-theory value of the test", money(bh["prospect_theory_value"]), f"{bh.get('src') or ''}."))
        if bh.get("adoption_gap") is not None:
            rows.append(("Behavioral: adoption gap", money(bh["adoption_gap"]),
                         "Why a test with a positive expected value can still go unbought."))
    mk = v.get("markov") or {}
    if mk.get("available") and mk.get("nmb_at_wtp") is not None:
        # AN ILLUSTRATION, SAID SO (the value-of-information renderer's own words, `report/pages/economics/voi.py`): the cohort model's
        # intervention arm applies a management effect and contains no genomic mechanism, so its figure is not this genome's value
        rows.append(("Cohort model (Markov): net monetary benefit", money(mk["nmb_at_wtp"]),
                     "A generic state-transition cohort model whose intervention arm is a management effect with no genomic mechanism; "
                     "not this genome's value."))
        if mk.get("incremental_cost") is not None:
            rows.append(("Cohort model (Markov): incremental cost", money(mk["incremental_cost"]), "The same model."))
    if not rows:
        return ""
    reason = ""
    for k in ("health_capital", "real_option", "behavioral"):
        st = (v.get(k) or {}).get("voi_state") or {}
        if st.get("established") is False and st.get("reason"):
            reason = str(st["reason"])
            break
    from report import econ_anchor as _ea
    body = "".join(
        f'<tr><td>{_html.escape(name)}</td><td>' + marked_html(_pl.ESTIMATED if name.startswith("Value of information using estimated") else
                                                              _pl.CALCULATED_FROM_PUBLISHED, None, fig, tag="span")
        + f'</td><td class="econ-sub">{_html.escape(basis)}</td></tr>' for name, fig, basis in rows)
    note = ("Model state: " + _html.escape(reason[:1].upper() + reason[1:]) + ". The timing rows marked degenerate are the test price set against "
            "no priced benefit; the other views are illustrative model outputs, not a value of your findings." if reason else "")
    return ('<div class="econ-panel" style="margin:14px 0"' + _ea.SCOPE + '><h4 style="margin:0 0 4px">Longer-run model views</h4>'
            '<p class="econ-model">Figures the value-of-information analysis calculates. They are shown, labeled, in no total and with no '
            'recommendation. ' + note + '</p><div class="tbl-wrap"><table class="econ-table"><thead><tr><th>View</th><th>Figure</th><th>What it is'
            '</th></tr></thead><tbody>' + body + '</tbody></table></div></div>')
