# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The research-model rows on the reports (project, Phase 9): the economics report's research section and the main report's block.

Layer: L3 presentation. Renders, computes nothing: every figure is a row's own display text, built by the adapter that made the
row (`econ/adapters/rows.py`) and carried in the payload (`research_models`). Two surfaces:

- `render_research_models_section`: "Research models (not clinically supported)" in `economic_analysis.html` (and so
  `economics.html`) and in the public demonstration report. Four parts: the values for this genome; the models that do not apply
  to it, each with its reason; those not computed in this run, each with its reason; the model notes, which describe the models,
  not the person.
- `render_other_modeled_values_main`: the main report's "Other modeled values" block. Only rows marked for it (an economic value
  of this person; never a population figure, a probability or an alternative re-pricing, which this renderer refuses), rows the
  engine never headlines last, then the counts of the models that do not apply or were not computed, with a pointer to the
  complete model record. It always renders, with a line saying so when nothing applies, so it comes before "no headline value"
  on every run (decision D-042).

PARITY. Every row sits in one container that is both an economic scope and a research illustration
(`report/econ_anchor.py::SCOPE` and `RESEARCH`), with the badge "RESEARCH MODEL, NOT CLINICALLY SUPPORTED:" visibly inside it,
so `tools/audit/econ_parity` accepts its dollars, percentages and intervals as labeled research figures; no `econ-*` class is
used. `section_problems` checks that every figure the section prints is a row's figure (`econ.lifecourse.claims.extract_figures`)
and lints the section's own prose (`lint_language`); tests enforce both, and the run only logs them.
"""
from __future__ import annotations

import html as _html
import logging
import re
from collections.abc import Mapping, Sequence
from typing import Any

from report import econ_anchor as _ea
from report.model_grade_line import html_for_row
from report.reader_text import ACRONYM_NEEDS_COMPANY, ACRONYMS, words
from report.reader_text import cut_at_word as _cut_at_word

logger = logging.getLogger(__name__)

BADGE = "RESEARCH MODEL, NOT CLINICALLY SUPPORTED:"
SECTION_TITLE = "Research models (not clinically supported)"
MAIN_TITLE = "Other modeled values"
MAIN_EMPTY = "No research-model value applies to this genome."
#: the main block's line when research results exist but none may appear in it
MAIN_NONE_HERE = "No research-model value for this person qualifies for this report."
_MONEY_OR_QALY = ("NMB_PERSON", "NMB_FULL_COST", "NMB", "COST", "QALY")


def result_kinds(rows: Sequence[Mapping[str, Any]]) -> dict[str, int]:
    """How many research results are alternative models, population figures, other measures (a probability, a frequency, a count
    or a state) and values for this person. Each row counts once, in that order of precedence."""
    kinds = {"alternative": 0, "population": 0, "measure": 0, "value": 0}
    for r in rows:
        if r.get("alternative_to") or r.get("kind") == "alternative":
            kinds["alternative"] += 1
        elif r.get("population"):
            kinds["population"] += 1
        elif r.get("quantity") not in _MONEY_OR_QALY:
            kinds["measure"] += 1
        else:
            kinds["value"] += 1
    return kinds


def result_breakdown(rows: Sequence[Mapping[str, Any]]) -> str:
    """The research results by kind, in words: "3 alternative models of decisions the engine already prices and 5 probabilities
    or other measures". "" when there are none."""
    k = result_kinds(rows)
    words = {"value": ("value for this person", "values for this person"),
             "alternative": ("alternative model of a decision the engine already prices",
                             "alternative models of decisions the engine already prices"),
             "population": ("population average", "population averages"),
             "measure": ("probability or other measure", "probabilities or other measures")}
    parts = [f"{k[key]} {words[key][0] if k[key] == 1 else words[key][1]}" for key in ("value", "alternative", "population", "measure")
             if k[key]]
    if len(parts) < 2:
        return "".join(parts)
    return ", ".join(parts[:-1]) + (" and " if len(parts) == 2 else ", and ") + parts[-1]
SECTION_ID = "research-models"
MAIN_ID = "other-modeled-values"
#: details a public render leaves out (report/public_export.py: nothing from which the engine could be rebuilt): the drivers name
#: the model's inputs, their tiers, ranges and break-evens, which the public hypothetical sheet withholds as well
PUBLIC_WITHHELD_DETAILS = frozenset({"Driver"})

CSS = """
.rm-section{margin:22px 0}.rm-section h2{font-size:1.25em;margin:0 0 4px}.rm-section h3{font-size:1.02em;margin:16px 0 4px}
.rm-intro,.omv-intro,.omv-counts{color:#48545f;font-size:.88em;margin:4px 0 8px}
.rm-row{border:1px solid #d8dee6;border-left:4px solid #8a6100;border-radius:8px;padding:10px 13px;margin:8px 0;background:#fffdf7}
.rm-badge{font-size:.72em;font-weight:800;letter-spacing:.06em;color:#8a6100}
.rm-label{font-weight:700;color:#1a1f26;margin-top:2px}.rm-fig{font-size:1.05em;font-weight:700;color:#5a4200;margin:3px 0}
.rm-s{color:#5b6673;font-size:.82em;margin:2px 0}.rm-refused{color:#9a3b12;font-size:.82em;font-weight:600;margin:2px 0}
.rm-list{border:1px solid #e3e7ec;border-radius:8px;padding:8px 12px;margin:8px 0;background:#fafbfc}
.rm-list ul,.rm-row ul{margin:4px 0 0;padding-left:18px}.rm-list li,.rm-row li{font-size:.84em;color:#33404d;margin:2px 0}
"""


def _e(x: Any) -> str:
    return _html.escape(str(x if x is not None else ""))


def sort_key(r: Mapping[str, Any]) -> tuple:
    """Rows the engine never headlines come last; otherwise the adapters' order."""
    return (1 if r.get("headline_refused") else 0,)


def _grade(r: Mapping[str, Any]) -> str:
    return html_for_row({"model_grade": {"line": r.get("model_grade") or "", "level": r.get("model_grade_level") or ""}})


_FILE = re.compile(r"\b[\w./-]+\.(?:py|json|html|tsv|csv|txt|gz)\b")
#: a parenthesized model-input spec, "(qaly_per_sds 0.3, range 0 to 1, break-even 0.06)": a parameter's name, value and range
_PARAM_SPEC = re.compile(r"\s*\((?:[a-z][a-z0-9]*_[a-z0-9_]+)\b[^()]*\)")


#: THE PUBLIC FORM HOLDS NO ENGINE NAMES (full public run, 2026-11-17): the public page printed comparison-arm ids such as
#: "clopidogrel_vha", field names such as "risk_model", a result key "benefit:reproductive:cftr_partner_screening", a constant
#: "NOT_FOUND", and the engine's "ledger" and "bloodwork" vocabulary, none of which the public release scan allows. Each is put in
#: words: a result key by its last part, an identifier or a constant with spaces for its underscores (a constant in lower case).
_RESULT_KEY = re.compile(r"\b(?:benefit|modeled|legacy|pgx|monogenic|reproductive):[a-z0-9_:]+")
_CONSTANT = re.compile(r"\b[A-Z][A-Z0-9]*(?:_[A-Z0-9]+)+\b")
_IDENTIFIER = re.compile(r"(?<![\w/.:=-])[a-z][a-z0-9]*(?:_[a-z0-9]+)+(?![\w/.-])")
#: the engine's bookkeeping word and the personal report's word for laboratory results, as a public reader gets them; the first
#: letter keeps its case ("Ledger" -> "Record"). A pointer to the private economics report's section B, where the engine's own row
#: for a finding sits, leads in the public form to this report's findings pages, which carry those rows; a pointer to the private
#: report's lab-results page, which has no public counterpart, is dropped. Longest first.
_FINDINGS_PAGES = "this report's findings pages"
#: whole words only: "section B" is never the start of a gene symbol ("section BCHE")
_SECTION_B = tuple((re.compile(rx), rep) for rx, rep in (
    (r"\bis in section B of the economics \('What the findings are worth, by category'\)", f"is on {_FINDINGS_PAGES}"),
    (r"\bin section B of the economics \('What the findings are worth, by category'\)", f"on {_FINDINGS_PAGES}"),
    (r"\bis in section B of the economics\b", f"is on {_FINDINGS_PAGES}"),
    (r"\bin section B of the economics\b", f"on {_FINDINGS_PAGES}"),
    (r"\(section B\)", f"(on {_FINDINGS_PAGES})"),
    (r"\bis in section B\b", f"is on {_FINDINGS_PAGES}"),
    (r"\bin section B\b", f"on {_FINDINGS_PAGES}")))
_PUBLIC_PHRASES = (("the PREVENT equation is shown on the bloodwork page and is not registered here",
                    "the PREVENT equation is not registered here"),
                   ("bloodwork ladder", "lab-test ladder"), ("Bloodwork ladder", "Lab-test ladder"))
_PUBLIC_WORDS = ((re.compile(r"\b([Ll])edgers\b"), "r", "ecords"), (re.compile(r"\b([Ll])edger\b"), "r", "ecord"),
                 (re.compile(r"\b([Bb])lood[- ]?work\b"), "l", "ab results"), (re.compile(r"\b([Bb])lood[- ]test(s?)\b"), "l", "ab test"))
#: AN IDENTIFIER IN WORDS KEEPS ITS ACRONYMS AND GENE SYMBOLS IN CAPITALS ("long_qt" -> "long QT", not "long qt"). The table and the function live in
#: `report/reader_text.py` (E26, ledger E-366), where the write boundary uses them too; the names here are kept for this module's own use.
_ACRONYMS = ACRONYMS
_ACRONYM_NEEDS_COMPANY = ACRONYM_NEEDS_COMPANY
_words = words


def _arm_labels() -> dict[str, str]:
    """A published cost-effectiveness analysis the engine keys by a short name ("abacavir_schackman"), by its citation as the
    registry holds it (`econ/parameters/external_cea.py`: the source up to its volume and pages, and the PMID):
    "Schackman BR et al., AIDS 2008 (PMID 18784465)"."""
    global _ARM_LABELS
    if _ARM_LABELS is None:
        from econ.parameters.external_cea import EXTERNAL_CEAS
        _ARM_LABELS = {k: f"{str(e.source).split(';')[0].strip()} (PMID {e.pmid})" for k, e in EXTERNAL_CEAS.items()}
    return _ARM_LABELS


_ARM_LABELS: dict[str, str] | None = None


def _cased(m: re.Match, first: str, rest: str) -> str:
    plural = m.group(2) if (m.re.groups or 0) > 1 else ""
    return (first.upper() if m.group(1).isupper() else first) + rest + plural


def public_text(text: Any) -> str:
    """`text` as the public report may print it (report/public_export.py: nothing from which the engine could be rebuilt): no
    project file names, no model-input specs (a parameter's name with its value, range or break-even), and no engine names: a
    published analysis's short name is its citation, a result key, an identifier or a constant is put in words (acronyms and
    gene symbols in capitals), the engine's "ledger" and "bloodwork" read "record" and "lab results", and no pointer leads to a
    page the public form does not carry. The engine phrases `report/reader_text.py` rewrites are put in its reader words first, so
    a constant it knows gets its sentence ("searched for and not found") rather than the generic rule's word."""
    from report.reader_text import reader_text
    t = _FILE.sub("a project file", _PARAM_SPEC.sub("", str(text if text is not None else "")))
    # A RESULT KEY FIRST: the reader-text boundary puts "benefit:reproductive:cftr_partner_screening" in words as "reproductive: cftr partner screening"
    # (a kind and the lower-case name, right for a page with a private reader); the public form names no kind and keeps a gene symbol in capitals.
    t = _RESULT_KEY.sub(lambda m: _words(m.group(0).split(":")[-1]), t)
    t = reader_text(t)
    arms = _arm_labels()
    t = _CONSTANT.sub(lambda m: _words(m.group(0)), t)
    t = _IDENTIFIER.sub(lambda m: arms.get(m.group(0)) or _words(m.group(0)), t)
    for rx, rep in _SECTION_B:
        t = rx.sub(rep, t)
    for a, b in _PUBLIC_PHRASES:
        t = t.replace(a, b)
    for rx, first, rest in _PUBLIC_WORDS:
        t = rx.sub(lambda m, first=first, rest=rest: _cased(m, first, rest), t)
    return t


def _sources(r: Mapping[str, Any], public: bool) -> str:
    src = "; ".join(_cut_at_word(str(s), 160) for s in list(r.get("sources") or ())[:4])
    if public:
        from report.public_export import public_sources
        src = public_sources(src)
    return src


def row_html(r: Mapping[str, Any], *, public: bool = False) -> str:
    """One research value, in its own scope-and-research container with the badge inside it."""
    d = r.get("display") or {}
    value = d.get("value") or ""
    interval = d.get("interval") or ""
    def q(x: Any) -> str:
        """Text as this render may print it: in the public form, through `public_text`."""
        return public_text(x) if public else ("" if x is None else str(x))

    fig = " ".join(x for x in (_e(value), (f"{_e(interval)}" if interval else "")) if x)
    if d.get("caption"):
        fig = f'<span class="rm-s">{_e(q(d["caption"]))}:</span> {fig}'

    kind = f'<div class="rm-s">Interval: {_e(q(r.get("interval_kind")))}</div>' if r.get("interval_kind") else ""
    person = ""
    if d.get("payer_cost") or d.get("nmb_full_cost"):
        where = "as in the engine's own row in section B"
        where = _e(q(where)) if public else where            # the public form points to its own findings pages
        person = (f'<div class="rm-s">Perspective: {_e(q(r.get("perspective") or ""))}. Beside it, {where}: '
                  f'the insurer\'s cost {_e(d.get("payer_cost"))}, and the net benefit at full cost '
                  f'{_e(d.get("nmb_full_cost"))}.</div>')
    refused = (f'<div class="rm-refused">Never a headline: {_e(q(r.get("headline_refused")))}.</div>'
               if r.get("headline_refused") else "")
    details = "".join(f'<li><b>{_e(q(x.get("label")))}:</b> <span class="rm-q">{_e(q(x.get("text")))}</span></li>'
                      for x in r.get("details") or () if not (public and x.get("label") in PUBLIC_WITHHELD_DETAILS))
    meta = [f"price year {r['price_year']}" if r.get("price_year") else "",
            "" if public else f"model: {_e(r.get('source_module'))}",
            f"sources: {_e(_sources(r, public))}" if _sources(r, public) else ""]
    genes = ", ".join(str(g) for g in r.get("genes") or () if str(g) not in str(r.get("label") or ""))
    gene_txt = f' <span class="rm-s">({_e(genes)})</span>' if genes else ""
    key = "" if public else f' data-research-key="{_e(r.get("model_key"))}"'
    basis = f'<div class="rm-s rm-q">Basis: {_e(q(r.get("basis")))}</div>' if r.get("basis") else ""
    return (f'<div class="rm-row"{_ea.SCOPE}{_ea.RESEARCH}{key}>'
            f'<div class="rm-badge">{BADGE}</div>'
            f'<div class="rm-label">{_e(q(r.get("label")))}{gene_txt}</div>'
            f'<div class="rm-fig">{fig}</div>{kind}{person}'
            f'<div class="rm-s rm-q">{_e(q(r.get("research_caveat") or ""))} {_e(q(r.get("caveat")))}</div>'
            f'{basis}{refused}{_grade(r)}'
            + (f'<ul>{details}</ul>' if details else "")
            + f'<div class="rm-s">{" &middot; ".join(x for x in meta if x)}</div></div>')


def list_html(rows: Sequence[Mapping[str, Any]], heading: str, empty: str, *, public: bool, modules: bool = False) -> str:
    """A list of rows without a value (not applicable, not computed, model notes), each with its reason, in one research
    container. `modules` also names each row's modules (for the not-computed list of a private report)."""
    if not rows:
        return f'<p class="rm-s">{_e(empty)}</p>'
    items = "".join(
        f'<li><b>{_e(public_text(r.get("label")) if public else r.get("label"))}</b>: '
        f'<span class="rm-q">{_e(public_text(r.get("reason")) if public else r.get("reason"))}</span>'
        + (f' <span class="rm-s">(modules: {_e(", ".join(r["modules"]))})</span>'
           if modules and not public and r.get("modules") else "")
        + '</li>' for r in rows)
    return (f'<div class="rm-list"{_ea.SCOPE}{_ea.RESEARCH}><div class="rm-badge">{BADGE} {_e(heading)}</div>'
            f'<ul>{items}</ul></div>')


def render_research_models_section(research_models: Mapping[str, Any] | None, *, public: bool = False) -> str:
    """The economics report's "Research models (not clinically supported)" section, from the payload's `research_models`. ""
    when the run carries none (a payload written before Phase 9)."""
    rm = research_models or {}
    if not rm:
        return ""
    rows = sorted(rm.get("rows") or (), key=sort_key)
    values = "".join(row_html(r, public=public) for r in rows) or f'<p class="rm-s">{_e(MAIN_EMPTY)}</p>'
    html_text = _section_html(rm, values, public)
    every = [r for k in ("rows", "not_applicable", "not_computed", "model_notes") for r in rm.get(k) or ()]
    for problem in section_problems(html_text, every):
        logger.warning("research-models section: %s", problem)
    return html_text


_NONE_IN_TOTAL = "none is added to any total or headline"
_ONE_IN_CALCULATED = ("none is added to the engine total or to any headline; a row marked as in the calculated total is added to that total only")


def in_calculated_total(rows: Sequence[Mapping[str, Any]]) -> bool:
    """True when a row here is a term of the calculated total (the ROH-adjusted family-planning value, owner 2026-12-13); the intro then says which row, as it is no longer true that none is added."""
    return any(r.get("in_calculated_total") for r in rows or ())


def _section_html(rm: Mapping[str, Any], values: str, public: bool) -> str:
    return (f'<style>{CSS}</style><section class="rm-section" id="{SECTION_ID}">'
            f'<h2>{SECTION_TITLE}</h2>'
            '<p class="rm-intro">What the research, life-course and lifetime models add for this genome. Each result is shown '
            f'beside its own reason and its model-grade line, and {_ONE_IN_CALCULATED if in_calculated_total(rm.get("rows")) else _NONE_IN_TOTAL}. The engine\'s own '
            'modeled values are in the categories above.</p>'
            '<h3>1. Results for this genome</h3>' + values
            + '<h3>2. Models that do not apply to this genome</h3>'
            + list_html(rm.get("not_applicable") or (), "each with the reason it does not apply",
                         "Every model applies to this genome.", public=public)
            + '<h3>3. Not computed in this run</h3>'
            + list_html(rm.get("not_computed") or (), "each with the reason no value was computed",
                         "Every applicable model was computed.", public=public, modules=True)
            + '<h3>4. Model notes: these describe the models, not you</h3>'
            + list_html(rm.get("model_notes") or (), "each describes a model, not this genome", "No model notes.",
                         public=public)
            + '</section>')


def main_rows(research_econ_result: Mapping[str, Any] | None) -> list[Mapping[str, Any]]:
    """The rows the main report may show: marked for it, with a value, and never an alternative re-pricing, a population figure
    or a non-monetary quantity (each refused with a logged warning, even if marked)."""
    out = []
    for r in (research_econ_result or {}).get("rows") or ():
        if not r.get("main_report"):
            continue
        if (r.get("alternative_to") or r.get("population") or r.get("kind") == "alternative"
                or r.get("quantity") not in ("NMB_PERSON", "NMB_FULL_COST", "NMB", "COST", "QALY")):
            logger.warning("research row %s refused on the main report (alternative, population or non-monetary)",
                           r.get("model_key"))
            continue
        out.append(r)
    return sorted(out, key=sort_key)


def every_row_for_main(research_econ_result: Mapping[str, Any] | None) -> list[Mapping[str, Any]]:
    """EVERY research row of the genome, in the main report's order (E-27, owner 2026-12-02: "nothing hidden"). `main_rows` is the adapters' own
    policy for which rows may stand as the person's value (no alternative re-pricing, population figure or non-monetary quantity); a row that
    fails it is still SHOWN here, under its own caption (POPULATION AVERAGE, alternative re-pricing, probability) and the research badge, beside
    its reason, in no total. Before this the main report printed only the policy's rows and sent the rest to a side file."""
    return sorted(((research_econ_result or {}).get("rows") or ()), key=sort_key)


def render_other_modeled_values_main(research_econ_result: Mapping[str, Any] | None) -> str:
    """The main report's "Other modeled values" block: every research value of the genome (`every_row_for_main`), the counts of the models
    that do not apply or were not computed, and a pointer to the complete model record. Always rendered, so it precedes any "no headline value" statement (D-042)."""
    r = research_econ_result or {}
    rows = every_row_for_main(r)
    na, nc = len(r.get("not_applicable") or ()), len(r.get("not_computed") or ())
    notes = len(r.get("model_notes") or ())
    shown = {id(x) for x in rows}
    others = [x for x in r.get("rows") or () if id(x) not in shown]
    elsewhere = (f'{len(others)} {"other " if rows else ""}research result{"s" if len(others) != 1 else ""} for this genome '
                 f'({result_breakdown(others)}) {"are" if len(others) != 1 else "is"} listed in the complete model record '
                 '(economic_analysis.html). ') if others else ""
    body = ("".join(row_html(x) for x in rows)
            or f'<p class="omv-intro">{_e(MAIN_NONE_HERE if others else MAIN_EMPTY)}</p>')
    return (f'<style>{CSS}</style><section class="omv-section" id="{MAIN_ID}"><h2>{MAIN_TITLE}</h2>'
            + '<p class="omv-intro">Values from research models for this genome, each beside its reason. '
            + ("The ROH-adjusted family-planning row is added to the calculated total only, never to the engine total or a headline; no other row is added to any total or headline."
               if in_calculated_total(rows) else "None is added to any total or headline.")
            + ' The engine\'s own modeled values are in <a href="#economic-categories">What the findings are '
            'worth, by category</a> (sections B to D).</p>'
            + body
            + f'<p class="omv-counts">{_e(elsewhere)}{na} research model{"s" if na != 1 else ""} {"do" if na != 1 else "does"} not apply to '
              f'this genome, {nc} {"were" if nc != 1 else "was"} not computed in this run and {notes} model '
              f'note{"s" if notes != 1 else ""} describe{"" if notes != 1 else "s"} the models; each is listed with its reason '
              'in the complete model record (economic_analysis.html).</p></section>')


def _prose(html_text: str) -> str:
    """The section's own words: quoted model text (caveats, reasons, details) and model-grade lines removed."""
    t = re.sub(r"<style.*?</style>", " ", html_text, flags=re.S)
    t = re.sub(r'<(span|div) class="[^"]*\brm-q\b[^"]*">.*?</\1>', " ", t, flags=re.S)
    t = re.sub(r'<div class="model-grade".*?</div>', " ", t, flags=re.S)
    return _html.unescape(re.sub(r"<[^>]+>", "\n", t))


def section_problems(html_text: str, rows: Sequence[Mapping[str, Any]]) -> list[str]:
    """Figures the section prints that no row records, and wording the claim linter flags in its own prose."""
    from econ.lifecourse.claims import extract_figures, lint_language
    have = [abs(float(x)) for r in rows for x in r.get("figures") or ()]
    text = _html.unescape(re.sub(r"<[^>]+>", "\n", re.sub(r"<style.*?</style>", " ", html_text, flags=re.S)))
    out = []
    for f in extract_figures(text):
        digits = "".join(ch for ch in f["text"] if ch.isdigit() or ch == ".").strip(".")
        if digits and not any(abs(float(digits) - h) <= max(1.0, 1e-6 * h) for h in have):
            out.append(f"untraced {f['kind']} figure {f['text']!r}")
    out += [f"wording: {x['match']!r} ({x['why']})" for x in lint_language(_prose(html_text))]
    return out
