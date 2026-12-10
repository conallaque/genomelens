# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Economic categories and headline parts: how each finding's economic result is labeled and grouped.

Layer: L3 presentation. Moved verbatim from `report/renderers.py` (restructure Phase 4a).
"""

from __future__ import annotations

import functools

from report.components.shared import (
    re,
)
from report.components.html import (
    _draw_band, _esc, _never_false_zero,
)
from report.components.provenance_label import shown_values_html as _shown_values_html
from report.model_grade_line import html_for_result as _grade_line
from econ.parameters.params import wtp_text as _wtp_text, price_year as _price_year, price_year_label as _py_label


CANONICAL_ECON_SLOT = "<!--GENOMELENS:CANONICAL-ECON-SLOT-->"
"""Explicit injection boundary. The canonical block is placed here by
the pipeline after `econ_payload` exists. A named slot rather than a
regex over generated HTML: pattern-matching `<body>` or a section tag
would silently relocate or duplicate the primary economic result the
first time the template changed."""


def qualified_headline_parts(payload) -> dict:
    """The qualified headline, the pooled state and the personal items.

    ONE implementation, shared by the main report (and so the PDF) and the
    economic sheet. Two renderings of the headline is how the main report
    came to say "not totaled" while the sheet printed the total.
    """
    from core.format import money as _core_money
    _money = functools.partial(_core_money, missing="not available")

    # THE HEADLINE IS THE QUALIFIED ONE, READ FROM THE RECONCILIATION. This
    # block used to lead with the pooled reference-case NMB, a figure the
    # canonical set classifies as unresolved. The number printed first is now
    # `reconciliation.headline_value`, taken as published; nothing here sums
    # anything, so a residual cannot hide in presentation.
    qe = getattr(payload, "qualified_economics", None) or {}
    rec = qe.get("reconciliation") or {}
    head_v = rec.get("headline_value")
    canon_rows = qe.get("results") or []
    # P6: every figure below is anchored to its canonical entity.
    from report import econ_anchor as _ea
    _hp = _ea.headline_parts(payload)
    _he, _hr = _hp.get("HEADLINE"), _hp.get("RESIDUAL")

    def _canon(bid):
        return next((r for r in canon_rows if r.get("benefit_id") == bid), None)

    def _badge(r):
        """A textual state, so it survives print and PDF."""
        if r is None:
            return ("NOT QUALIFIED",
                    "no canonical qualification exists for this figure")
        st = str(r.get("qualification") or "unresolved")
        return (st.replace("_", " ").upper(),
                str((r.get("reasons") or [""])[0] or ""))

    if head_v is None:
        head_html = (
            '<div style="font-size:1.25em;font-weight:800;color:#26313d">'
            'NOT AVAILABLE &mdash; no quantity qualifies</div>'
            '<div style="font-size:.82em;color:#5b6673">Nothing below is '
            'evidence-qualified on the individual-health arm, so there is no '
            'headline figure &mdash; which is not a figure of zero.</div>')
    else:
        head_html = (
            f'<div style="font-size:1.9em;font-weight:800;color:#1a4f8f">'
            f'{_ea.anchor(_he, _money(head_v), role="headline")}</div>'
            f'<div style="font-size:.82em;'
            f'color:#5b6673">{len(rec.get("contributions") or [])} '
            f'reconciled contribution(s); residual '
            f'{_ea.anchor(_hr, _money(rec.get("residual")))}</div>')
    head_block = (
        f'<div style="margin:0 0 12px"{_ea.row(_he, _hr)}><div '
        'style="font-size:.8em;'
        'color:#5b6673;text-transform:uppercase;letter-spacing:.04em">'
        'A. Qualified personal medical value</div>' + head_html + '</div>')

    _items = [r for r in canon_rows
              if str(r.get("benefit_id", "")).startswith("legacy:personal:")]
    items_block = ""
    if _items:
        _li = "".join(
            f'<li{_ea.row(_ea.result_entity(r))}>'
            f'{_esc(r["benefit_id"].split(":")[-1].replace("_", " "))}: '
            f'{_ea.anchor(_ea.result_entity(r), _money(r.get("value")))} '
            f'&middot; '
            f'<span class="econ-badge">{_esc(_badge(r)[0])}</span></li>'
            for r in _items)
        items_block = (
            '<div style="margin-top:12px;padding-top:10px;border-top:1px '
            'solid #e3e9ef"><div style="font-size:.8em;color:#5b6673;'
            'text-transform:uppercase;letter-spacing:.04em">Additional '
            'individual-health model outputs</div><ul style="margin:6px 0 0;'
            'padding-left:18px;font-size:.88em">' + _li + '</ul><div '
            'style="font-size:.8em;color:#5b6673">Each is shown with its own '
            'state. None is headline-eligible, and they are not totaled.'
            '</div></div>')

    _pooled_state, _pooled_why = _badge(
        _canon("benefit:pooled:net_monetary_benefit"))
    pooled_state = (
        f'<div style="font-size:.82em;color:#42505f;margin-top:8px">'
        f'<span class="econ-badge">{_esc(_pooled_state)}</span> '
        f'B. The pooled reference case is a model output shown with its state, '
        f'not a headline: {_esc(_pooled_why)}</div>')
    return {"head_block": head_block, "items_block": items_block,
            "pooled_state": pooled_state}


def _cat_get(obj, name, default=None):
    if obj is None:
        return default
    if isinstance(obj, dict):
        return obj.get(name, default)
    return getattr(obj, name, default)


def economic_category_badge(ent) -> str:
    """The badge a category row prints for its figure: the entity's own state
    and, where the state alone does not say it, its qualification."""
    from econ.qualification.economic_result import DISPLAY_LABEL
    from econ.qualification.result_qualification import ResultQualification as _Q
    if ent is None:
        return ""
    try:
        q = DISPLAY_LABEL[_Q(ent.qualification)] if ent.qualification else ""
    except (ValueError, KeyError):
        q = ""
    if ent.state == "QUALIFIED":
        return "EVIDENCE-QUALIFIED"
    if ent.state == "TRUE_ZERO":
        return "EVIDENCE-QUALIFIED · TRUE ZERO"
    if ent.state == "UNRESOLVED":
        return q or "UNRESOLVED"
    label = ent.state.replace("_", " ")
    # the qualification only where the state does not already say it: a refused result is "REFUSED", not "REFUSED · REFUSED"
    return label + (f" · {q}" if q and q != label else "")


def render_economic_categories(payload, *, compact: bool = False) -> str:
    """The five categories as one section (see `economic_category_parts`)."""
    parts = economic_category_parts(payload, compact=compact)
    if not parts:
        return ""
    from report import econ_anchor as _ea
    body = "".join(
        f'<h3 style="margin:14px 0 2px">{title}</h3>{lead}'
        '<ul style="margin:4px 0 0;padding-left:18px">'
        + ("".join(items) or f'<li class="econ-sub">{_esc(empty)}</li>')
        + '</ul>' for title, lead, items, empty in parts["sections"])
    return f"""
<section class="econ-section" id="economic-categories"{_ea.SCOPE}>
<h2>What the findings are worth, by category</h2>
{parts["intro"]}
{body}
</section>"""


#: What a person-perspective figure is, wherever it is printed (review 2026-10-09, F1)
PERSON_VALUE_TEXT = ("value to the person, with full insurance coverage assumed: QALYs at "
                     f"{_wtp_text()} each less the household's own costs; the insurer's cost is "
                     "not netted, so this is not a cost-effectiveness result")
PERSON_NMB_NOTE = ("A row valued from the person's side (a child's registry row) is the "
                   "exception: with full insurance coverage assumed its figure counts QALYs "
                   "and the household's own costs only, not the insurer's cost; that cost "
                   "and the row's NMB at full cost are printed beside it.")


def person_perspective_sum_note(mt) -> str:
    """The research value's disclosure of the person-perspective rows it holds
    (F1): named, with the insurer's cost each leaves out stated on its row."""
    pp = (mt or {}).get("research_value_person_perspective") or {}
    if not pp.get("labels"):
        return ""
    names = "; ".join(str(x).split(":")[0] for x in pp["labels"])
    return (f" It includes the value to the person of {len(pp['labels'])} child "
            f"registry row{'s' if len(pp['labels']) != 1 else ''} ({_esc(names)}), with full "
            "insurance coverage assumed: QALYs only, the insurer's cost not netted. That "
            "cost and each row's NMB at full cost are stated on the row.")


def has_payer_cost(r) -> bool:
    """A canonical result (payload row) valued from the person's side, with the
    insurer's cost carried beside it as a component."""
    return any(c.get("quantity") == "PAYER_COST_2019_USD"
               for c in (r.get("components") or ()) if isinstance(c, dict))


def person_cost_terms(ent, comps: dict, money) -> str:
    """The cost terms of a person-perspective row, anchored to its own entity:
    the person's cost, the insurer's cost it leaves out, and the row's NMB at
    full cost. "" for any other row. One wording for every surface (F1)."""
    from report import econ_anchor as _ea
    pc, full = comps.get("PAYER_COST_2019_USD"), comps.get("NMB_FULL_COST")
    if not isinstance(pc, (int, float)):
        return ""
    dc = comps.get("DELTA_COST_2019_USD")
    return "; ".join(x for x in (
        (f"ΔCost to the person {_ea.anchor(ent, money(dc), component='DELTA_COST_2019_USD')} "
         "(full insurance coverage assumed)") if isinstance(dc, (int, float)) else "",
        (f"insurer's cost, not charged to the person "
         f"{_ea.anchor(ent, money(pc), component='PAYER_COST_2019_USD')} "
         f"({_py_label()}; positive is more spending)"),
        (f"NMB at full cost, the insurer's cost netted "
         f"{_ea.anchor(ent, money(full), component='NMB_FULL_COST')}")
        if isinstance(full, (int, float)) else "") if x)



def strict_test_label(sc: dict) -> str:
    """THE STRICT TEST, NAMED AS ONE (reviewer, 2026-10-22: "page 1 reports $40,160 while page 10 says no value is supported at the
    assumed age"). The engine labels this quantity "Modeled net monetary benefit at assumed age N" (scenario_at_stated_age.label),
    which reads as a second NMB contradicting the modeled headline; it is the stricter evidence-supported test. Display only: the
    engine's label is unchanged."""
    age = (sc or {}).get("age")
    return (f"Supported calculation at assumed age {float(age):g}" if age is not None
            else "Supported calculation at the assumed age")


def _plain_status(st) -> str:
    """A decision model's status constant in the report's own words ('DERIVED — VERIFIED INPUTS' -> 'derived from sourced inputs'): a raw
    constant beside the qualification badge named one thing in two vocabularies (final correction, 2026-10-23, defect 8)."""
    from econ.totals.modeled_total import _PLAIN_STATUS
    s = str(st or "")
    return _PLAIN_STATUS.get(s, s.lower())


def _null_evidence(r: dict, mt: dict) -> str:
    """What the measured null rests on, in the decision's own words (its note, first sentence, without the exposure remark), or the generic
    "a trial found no effect" when the decision carries none (final correction, 2026-10-23: the public page said only "a trial found no
    effect", so a reader could not check it)."""
    key = str((r.get("context") or {}).get("decision") or "")
    d = next((x for x in mt.get("decisions") or () if str(x.get("decision")) == key), None) or {}
    note = " ".join(str(d.get("note") or "").split())
    note = re.sub(r"^randomized:\s*", "", note)
    note = re.sub(r";\s*exposure not sourced.*$", "", note).rstrip(" .;")
    if len(note) > 640:
        # a cut at a clause boundary keeps the whole clause; only a cut inside a clause drops its partial last word (R4 L4, 2026-10-24)
        _cut = note[:640]
        note = (_cut.rsplit(";", 1)[0] if ";" in _cut else _cut.rsplit(" ", 1)[0]).rstrip(" ,;:")
    return note or "a trial found no effect"


def _null_health(r: dict, mt: dict) -> str:
    """The measured null's sentence. A guideline clause in the decision's note (CPIC advises a dose on a drug-level rationale) is not part of the
    evidence the zero follows from, so it is moved behind the conclusion instead of standing before "so no health gain ..." (second reading,
    2026-10-23: the sentence read as if the guideline's advice were the reason no gain is credited)."""
    ev = _null_evidence(r, mt)
    aside = ""
    m = re.search(r";\s*(CPIC[^;]*)$", ev)
    if m:
        aside, ev = m.group(1).strip(), ev[:m.start()].rstrip(" ,;")
    # THE POPULATION THE NULL WAS MEASURED IN (final review R9 M3, 2026-10-24): the README named it and the page did not
    pop = " ".join(str((r.get("context") or {}).get("population") or "").split())
    t = "measured null" + (f" in {pop}" if pop else "") + ": " + ev + ", so no health gain and no cost of acting is credited"
    return t + (". " + aside[:1].upper() + aside[1:] if aside else "")


def _pooled_horizon_note(payload) -> str:
    """The pooled disease model's horizon, stated only when that model ran (final correction, 2026-10-23): with no finding in it there is
    no pooled horizon to describe."""
    if not bool(getattr(getattr(payload, "reference_case", None), "available", False)):
        return "no pooled disease model ran for this genome"
    h = getattr(getattr(payload, "metadata", None), "analysis_horizon_years", None)
    return f"the pooled disease model over {float(h):g} years" if h else "the pooled disease model over its stated horizon"


def economic_category_parts(payload, *, compact: bool = False) -> dict:
    """Every economic result this run computed, by category (2026-09-27).

    WHY THIS EXISTS. The carrier and decision models (`econ.modeled_total`)
    valued the findings, and three of the four economic pages said nothing
    had been monetized: `economics.html` and `economic_analysis.html` lifted
    sections that never saw the modeled total, and the findings-first page
    read only the pooled model. This block is the one rendering of the
    canonical set's modeled results, shared by the report (and so the PDF),
    the economic sheet (and so `economics.html`) and the findings-first
    page, so no page can omit a result another page shows.

    FIVE CATEGORIES, NEVER ADDED TO EACH OTHER:
      A. evidence-qualified expected value -- the reconciled headline and the
         results it credits;
      B. other modeled expected value, each with the inputs that limit it;
      C. values that hold only in a stated clinical context;
      D. alternatives and scenarios, shown separately, never counted;
      E. actionable pathways not yet quantified, with the reason.

    Presentation only. Every figure is the canonical result's own value,
    anchored to its entity; the state printed beside it is the entity's.

    The economic-categories presentation stage (L3). Input: the run payload (an object or a dict) carrying
    `qualified_economics` and `modeled_total`; `compact` (the fixed-size findings-first sheets) prints only each row's
    provenance. Output: {} when no result was priced and the modeled total states nothing else (an assumed-age
    scenario, an exclusion, a no-change finding or an assessment reason); otherwise a dict of "intro" (HTML),
    "sections" (one (title, lead HTML, item HTMLs, text when empty) per category: S, the supported calculation at the
    assumed age, first when the run states an age, then A to F) and "groups" (the same row groups, for the public
    pages that lead the sheet). Each part is built by a helper below (all pure string building).
    """
    from report import econ_anchor as _ea
    qe = _cat_get(payload, "qualified_economics") or {}
    mt = _cat_get(payload, "modeled_total") or {}
    res = [r for r in qe.get("results") or ()
           if r.get("mechanism") == "modeled_total"]
    # A GENOME WITH NOTHING PRICED STILL GETS THE SECTION (2026-09-27): four
    # public genomes whose findings are all guideline zeros or unquantified
    # lost the assumed-age framing and section E on three of four pages
    if not res and not (mt and mt.get("available", True) and (
            mt.get("scenario_at_stated_age") or mt.get("excluded")
            or mt.get("no_change_in_care") or (mt.get("assessment") or {}).get("reasons"))):
        return {}
    hp = _ea.headline_parts(payload)
    ments = {e.key: e for e in _ea.modeled_total_entities(payload)}
    _dec_idx = {str(d.get("decision") or ""): i
                for i, d in enumerate(mt.get("decisions") or ())}
    # the payload's own record of rows with no registered range (by label)
    _unranged = set((mt.get("uncertainty") or {}).get("unranged_rows") or ())
    _item = functools.partial(_category_item, mt=mt, ments=ments, _dec_idx=_dec_idx, _unranged=_unranged,
                              compact=compact)
    sc = mt.get("scenario_at_stated_age") or {}
    a_rows, s_rows, b_rows, c_rows, d_rows, e_rows = _category_rows(res, sc)
    sec_s = _supported_at_age_section(mt, sc, ments, a_rows, s_rows, _unranged, _item)
    sec_a = _qualified_value_section(qe, hp, a_rows, b_rows, _item)
    sec_b = _other_modeled_section(sc, ments, hp, b_rows, _item)
    from report.calculated_total import entry_items as _entry_items
    sec_c = ("C. Values that hold only in a stated clinical context", "",
             [_item(r) for r in c_rows] + _entry_items(("conditional",), "holds only in this clinical context"), "none for this genome")
    sec_d, _alt_model_why = _alternatives_section(mt, ments, d_rows, _item)
    # the findings valued on stated assumptions or held, shown here as scenarios, so this header reads the rows the tables beside it read
    sec_d = (*sec_d[:2], list(sec_d[2]) + _entry_items(("assumption_based", "held_not_supported", "population_average", "person_estimate", "call_not_established"),
                                                       "a scenario on stated assumptions, not counted"), sec_d[3])
    reasons = ((mt.get("assessment") or {}).get("reasons") or {})
    sec_e, _e_reasons = _unquantified_section(mt, e_rows, reasons, _item)
    sec_f, _f_pairs = _zero_value_section(mt, reasons)
    intro = _category_intro(payload, mt, sc, res)
    return {"intro": intro,
            "sections": ([sec_s] if sec_s else []) + [sec_a, sec_b, sec_c,
                                                        sec_d, sec_e, sec_f],
            # the same row groups, for the public pages that lead the sheet
            # (report/economic_opportunity.py): one classification, two views
            "groups": {"s": s_rows, "a": a_rows, "b": b_rows, "c": c_rows,
                       "d": d_rows, "e": e_rows, "f_items": _f_pairs,
                       "e_reasons": _e_reasons, "alt_why": _alt_model_why,
                       "ments": ments, "mt": mt, "sc": sc}}


def _m(v):
    """A dollar figure: cents below $10, and never a false $0."""
    v = float(v)
    z = _never_false_zero(v, 2)
    if z:
        return z
    f = ",.2f" if 0 < abs(v) < 10 else ",.0f"
    return f"-${abs(v):{f}}" if v < 0 else f"${v:{f}}"


def _role(r):
    """A result's aggregation role, read from its identity ("" when it has none)."""
    return str((r.get("identity") or {}).get("aggregation_role") or "")


def _label(r):
    """The name a result is listed under: its context label, else its finding, else its benefit id."""
    ctx = r.get("context") or {}
    return str(ctx.get("label") or r.get("source_finding")
               or r.get("benefit_id") or "")


# A PRICED POLYGENIC DECISION HAS NO AUTHORED IDENTITY (econ/modeled_identity.py: no pair, no synthetic key), so its aggregation
# role is empty and it never reached a category: the ledger and report.html showed it, the three economic formats dropped it
# (final audit: 6 cross-format parity failures on the parent genomes). It is listed in B, which is never added to anything.
def _polygenic_unkeyed(r):
    """A priced polygenic decision with no authored identity, so no aggregation role."""
    return (_role(r) == "" and str(r.get("benefit_id") or "").startswith("benefit:modeled:prs_"))


def _category_rows(res, sc):
    """The result rows of sections A, S, B, C, D and E, classified once (the groups the public pages reuse)."""
    person = [r for r in res if r.get("arm") in ("", "individual_health")]
    a_rows = [r for r in person if r.get("additive")]
    # THE STANDARDIZED SCENARIO AT A STATED AGE (project, 2026-09-27): the rows
    # every model input of which is sourced at the assumed age lead; B keeps
    # what an input other than the age still limits
    from econ.totals.modeled_total import EVIDENCE_SUPPORTED as _ES
    s_rows = [r for r in person if sc and _role(r) == "PRIMARY"
              and r.get("value") is not None and not r.get("additive")
              and (r.get("context") or {}).get(
                  "hypothetical_status_if_age_observed") in _ES]
    b_rows = [r for r in person if not r.get("additive")
              and (_role(r) == "PRIMARY" or _polygenic_unkeyed(r)) and r.get("value") is not None
              and r not in s_rows]
    c_rows = [r for r in res if r.get("arm") == "context_conditional"]
    d_rows = [r for r in res if _role(r) == "BENCHMARK_ALTERNATE"
              or r.get("arm") == "family_cascade"]
    e_rows = [r for r in person if r.get("value") is None
              and _role(r) == "PRIMARY"]
    return a_rows, s_rows, b_rows, c_rows, d_rows, e_rows


def _category_item(r, *, mt, ments, _dec_idx, _unranged, compact, lead="", ages=False):
    """One result as a list item: its figure, badge and state, then the lines that qualify it."""
    from report import econ_anchor as _ea
    ent = _ea.result_entity(r)
    ctx = r.get("context") or {}
    v = r.get("value")
    comps = {c.get("quantity"): c.get("value")
             for c in r.get("components") or ()}
    fig = (_ea.anchor(ent, _m(v)) if v is not None
           else "not calculated")
    sub = 'style="font-size:.84em;color:#3b4551;margin:2px 0 0"'
    health = _health_line(r, mt, ent, ctx, v, comps)
    ifx = _if_exposed_line(ctx, ments, _dec_idx, sub)
    psa = _psa_range(ent, ctx, comps, _unranged)
    limits = [str(d.get("detail") or "") for d in
              (r.get("qualification_detail") or {}).get("dimensions") or ()
              if d.get("status") != "evidence_qualified" and d.get("detail")]
    cond = [str(c) for c in r.get("conditions") or ()]
    frame, short = _decision_frame(r, ctx)
    # MODEL EVIDENCE APART FROM THE DONOR'S CONTEXT (project, 2026-09-27)
    _me, _dc = ctx.get("model_evidence"), ctx.get("donor_context")
    ctxline = (f'<div {sub}><strong>Model evidence:</strong> '
               f'{_esc(_me or "as its inputs state")}; <strong>donor '
               f'context:</strong> {_esc(_dc)}.</div>'
               if _dc and _dc != "established" else "")
    return (f'<li{_ea.row(ent)} style="margin:0 0 8px">'
            f'{lead}<strong>{_esc(_label(r))}</strong>: {fig} '
            f'<span class="econ-badge">{_esc(economic_category_badge(ent))}'
            f'</span>'
            + (f' <span style="font-size:.84em">({_esc(PERSON_VALUE_TEXT)})</span>'
               if has_payer_cost(r) else "")
            + _grade_line(r)
            + f'<div {sub}>{health}{psa}.</div>'
            + ifx
            + ctxline
            + (f'<div {sub}><strong>Age restriction:</strong> '
               f'{_esc(str(ctx.get("age_restriction")))}.</div>'
               if ages and ctx.get("age_restriction") else "")
            + (f'<div {sub}>Holds {_esc("; ".join(cond))}.</div>'
               if cond else "")
            + (f'<div {sub}><strong>Limited by:</strong> '
               f'{_esc("; ".join(limits))}.</div>' if limits else "")
            + (f'<div {sub}{_ea.INPUT}>{_esc(frame if not compact else short)}.</div>'
               if (frame if not compact else short) else "")
            + '</li>')


def _health_line(r, mt, ent, ctx, v, comps):
    """A result's health terms: its measured null or guideline zero, else its ΔQALY, ΔCost and ΔLY."""
    from report import econ_anchor as _ea
    dq, dc = comps.get("DELTA_QALY"), comps.get("DELTA_COST_2019_USD")
    dl = comps.get("DELTA_LY")
    _hdet = next((str(d.get("detail") or "") for d in
                  (r.get("qualification_detail") or {}).get("dimensions") or ()
                  if d.get("dimension") == "health_effect"), "")
    _counted = ctx.get("dcost_counted", True)
    _exp = ("expected " if ctx.get("value_if_exposed") is not None
            and ctx.get("exposure") not in (None, 1, 1.0) else "")
    health = (f'<span{_ea.INPUT}>{_esc(_null_health(r, mt))}</span>' if
              _hdet.startswith("measured null") and not v else
              "guideline: no change in care, so nothing changes" if
              _hdet.startswith("guideline") and not v else
              # NOT CALCULATED TODAY IS NOT "NOT REPORTED" (release review
              # round 2): its terms once it arises follow on this row
              ("expected ΔQALY and ΔCost not calculated: the chance that the "
               "decision arises is not sourced; its terms once it arises follow")
              if v is None and ctx.get("value_if_exposed") is not None else "; ".join((
        f"{_exp}ΔQALY {dq:+.4g}" if dq is not None else
        "ΔQALY not reported separately by the source",
        # a person-perspective row: never "ΔCost $0" alone (F1, 2026-10-09)
        person_cost_terms(ent, comps, _m) or
        ((f"{_exp}ΔCost {_ea.anchor(ent, _m(dc), component='DELTA_COST_2019_USD')}"
         + (" (USD at an assumed exchange rate; the source's price year is not "
            "printed, so it is not restated; positive is more spending)"
            if ctx.get("cost_price_year") == "unknown" else
            f" ({int(ctx.get('cost_price_year') or 2019)} USD; positive is more spending)"))
        if dc is not None and _counted else
        "ΔCost not counted in this estimate (see its note)"
        if dc is not None else
        "ΔCost inside the source's estimate, not reported separately"),
        f"ΔLY {dl:+.4g}, undiscounted" if dl is not None else
        "ΔLY not reported by the source")))
    return health


def _if_exposed_line(ctx, ments, _dec_idx, sub):
    """The value if the decision arises, beside the expected value, with the chance it arises ("" for none)."""
    from report import econ_anchor as _ea
    # DRUG- OR PROCEDURE-DEPENDENT (project, 2026-09-27): the value when
    # the decision arises, per exposed person, beside the expected value,
    # with the chance it arises; its own entity and state
    ifx = ""
    _xi = _dec_idx.get(str(ctx.get("decision") or "")) \
        if ctx.get("list") == "decisions" else None
    _xe = (ments.get(_ea.modeled_row_key("IFEXPOSED", _xi))
           if _xi is not None else None)
    if _xe is not None:
        hx = ctx.get("health_if_exposed") or {}
        _p = ctx.get("exposure")
        ifx = (f'<div {sub}{_ea.row(_xe)}><strong>If the decision '
               f'arises</strong> ({_esc(str(ctx.get("if_exposed_label") or "per person for whom it arises"))}): '
               f'{_ea.anchor(_xe, _m(ctx["value_if_exposed"]))} '
               f'<span class="econ-badge">{_esc(economic_category_badge(_xe))}</span>'
               + (f"; ΔQALY {float(hx['dqaly']):+.4g}"
                  if isinstance(hx.get("dqaly"), (int, float)) else "")
               + (f"; ΔCost {_ea.anchor(_xe, _m(hx['dcost_2019']), component='DELTA_COST_2019_USD')}"
                  if isinstance(hx.get("dcost_2019"), (int, float))
                  and hx.get("dcost_counted", True) else
                  "; ΔCost not counted in this estimate"
                  if isinstance(hx.get("dcost_2019"), (int, float)) else "")
               + (f"; its own inputs: {_esc(_plain_status(ctx.get('if_exposed_status')))}"
                  if ctx.get("if_exposed_status") else "")
               + (f". Chance it arises: {float(_p):.4g}"
                  + (f" {_esc(str(ctx['exposure_label']))}"
                     if ctx.get("exposure_label") else "")
                  + (f", {_esc(str(ctx['window']))}" if ctx.get("window") else "")
                  + "; the expected value above is that chance times this "
                    "value, discounted to when it arises"
                  if isinstance(_p, (int, float)) else "")
               + ".</div>")
    return ifx


def _psa_range(ent, ctx, comps, _unranged):
    """The 5th to 95th percentile of the draws, or why the draws hold the row at its point ("" for none)."""
    from report import econ_anchor as _ea
    psa = ""
    if "PSA_P05" in comps and "PSA_P95" in comps:
        _p5, _p95 = float(comps["PSA_P05"]), float(comps["PSA_P95"])
        if _m(_p5) != _m(_p95):
            psa = (f"; 5th to 95th percentile of the draws "
                   f"{_ea.anchor(ent, _m(_p5), component='PSA_P05')}"
                   f" to {_ea.anchor(ent, _m(_p95), component='PSA_P95')} (parameter uncertainty only)")
        elif str(ctx.get("label") or "") in _unranged:
            psa = ("; no uncertainty range is registered for this row at this "
                   "age, so the draws hold it at its point: the 5th and 95th "
                   "percentiles are both "
                   f"{_ea.anchor(ent, _m(_p5), component='PSA_P05')}")
        else:
            _c2 = lambda v: (f"-${abs(v):,.2f}" if v < 0 else f"${v:,.2f}")
            psa = ((f"; the 5th and 95th percentiles of the draws are both "
                    f"{_ea.anchor(ent, _c2(_p5), component='PSA_P05')} "
                    "(a registered range, narrower than a cent here)")
                   if _c2(_p5) == _c2(_p95) else
                   (f"; 5th to 95th percentile of the draws "
                    f"{_ea.anchor(ent, _c2(_p5), component='PSA_P05')}"
                    f" to {_ea.anchor(ent, _c2(_p95), component='PSA_P95')} "
                    "(a registered range narrower than the rounding)"))
    return psa


def _decision_frame(r, ctx):
    """A result's full decision frame, and the compact form the findings-first sheets print (provenance only)."""
    frame = "; ".join(x for x in (
        f"population: {ctx['population']}" if ctx.get("population") else "",
        f"intervention: {ctx['intervention']}" if ctx.get("intervention") else "",
        f"comparator: {ctx['comparator']}" if ctx.get("comparator") else "",
        f"setting: {re.sub(r';\s*engine lifetime model from published inputs', '', str(ctx['setting'])).strip(' ,;')}" if ctx.get("setting") else "",
        # the window a lifetime decision is split into is not the source
        # model's horizon (release review round 2, D16)
        (("window in which the decision may arise: " if str(r.get("time_horizon"))
          .startswith(("the next 10 years", "after the first 10 years")) else "horizon: ")
         + str(r["time_horizon"])) if r.get("time_horizon") else "",
        f"decision stage: {ctx['stage']}" if ctx.get("stage") else "",
        str(ctx["other_estimand"]) if ctx.get("other_estimand") else "",
        (("source prices " + " ".join(str(x) for x in (
            ctx.get("source_currency"), ctx.get("source_price_year")) if x)
          + f", restated to {_py_label()}") if ctx.get("source_price_year") else
         ("source prices " + str(ctx.get("source_currency"))
          + ", price year not printed: converted at an assumed exchange rate, "
            "not restated"))
        if ctx.get("source_currency") or ctx.get("source_price_year") else "",
        "sources: " + ", ".join(str(s) for s in ctx.get("sources") or ())
        if ctx.get("sources") else "") if x)
    # compact (the fixed-size findings-first sheets): the provenance only
    short = "; ".join(x for x in (
        f"comparator: {ctx['comparator']}" if ctx.get("comparator") else "",
        (("window in which the decision may arise: " if str(r.get("time_horizon"))
          .startswith(("the next 10 years", "after the first 10 years")) else "horizon: ")
         + str(r["time_horizon"])) if r.get("time_horizon") else "",
        "sources: " + ", ".join(str(s) for s in ctx.get("sources") or ())
        if ctx.get("sources") else "") if x)
    return frame, short


def _supported_at_age_section(mt, sc, ments, a_rows, s_rows, _unranged, _item):
    """S. The supported calculation at the assumed age; None when the run states no age."""
    from report import econ_anchor as _ea
    # S. the modeled NMB at the assumed age, when the age is stated
    _lab_of = {str(d.get("decision") or ""): str(d.get("label") or "")
               for d in mt.get("decisions") or ()}
    sec_s = None
    if sc and sc.get("value") is None:
        _age = f'{float(sc.get("age") or 0):g}'
        sec_s = (strict_test_label(sc),
                 f'<p style="margin:4px 0"><strong>None supported</strong> '
                 f'<span class="econ-badge">AGE {_esc(_age)} ASSUMED</span> '
                 + _esc(str(sc.get("none_supported_reason") or "")).capitalize()
                 + '. The values limited by inputs besides the age are in B, '
                   'never added here. This is the stricter test: the modeled values, which rest on stated assumptions, '
                   'are shown with their own class and are not contradicted by it.</p>', [],
                 "no decision is supported at the assumed age")
    elif sc:
        se = ments.get("d:SCENARIO_AT_STATED_AGE")
        lo, hi = ments.get("d:SCENARIO_UNC_LOW"), ments.get("d:SCENARIO_UNC_HIGH")
        _v = float(sc.get("value") or 0)
        _age = f'{float(sc.get("age") or 0):g}'
        _nulls = [r for r in a_rows if not r.get("value")]
        s_lead = (
            f'<p style="margin:4px 0"{_ea.row(*(x for x in (se, lo, hi) if x))}>'
            f'<span style="font-size:1.35em;font-weight:800;color:#1a4f8f">'
            f'{_ea.anchor(se, _m(_v))}</span> '
            f'<span class="econ-badge">{_esc(economic_category_badge(se))} '
            f'&middot; AGE {_esc(_age)} ASSUMED</span> '
            + (f'the supported calculation: every model input sourced, for a '
               f'person of the assumed age'
               if s_rows else
               'every decision supported at the assumed age is a measured '
               'null, so the supported calculation is a measured zero')
            + ('; the draws put it ' + _draw_band(lo, hi, lo.value, hi.value, _m,
                                                  [_lab_of.get(n, n) for n in sc.get("rows") or ()],
                                                  _unranged)
               if lo is not None and hi is not None else '')
            + ('. Measured nulls eligible under the available donor context, '
               'each with its age restriction, are listed in A.'
               if _nulls else '.')
            + ' Whether it applies to this person is not established: the '
              "donor's age is not observed.</p>")
        sec_s = (strict_test_label(sc), s_lead,
                 [_item(r, ages=True) for r in sorted(
                     s_rows, key=lambda r: -abs(float(r.get("value") or 0)))],
                 "no decision is supported at the assumed age beyond its "
                 "measured nulls")
    return sec_s


def _qualified_value_section(qe, hp, a_rows, b_rows, _item):
    """A. The reconciled headline, or why there is none, and every result it credits."""
    from report import econ_anchor as _ea
    # A. the reconciled headline, and every result it credits
    rec = qe.get("reconciliation") or {}
    head_v = rec.get("headline_value")
    he, hr = hp.get("HEADLINE"), hp.get("RESIDUAL")
    dv = qe.get("donor_value") or {}
    blocked = dv.get("state") == "NOT_ESTABLISHED_CONTEXT"
    nonzero = [r for r in a_rows if r.get("value")]
    if blocked:
        # NO DONOR TOTAL, AND NOT $0 (project, 2026-09-27): the ledger's sum of
        # the results eligible under the available context must not stand in
        # for the donor's
        # value while the others wait on a context the run does not observe
        a_head = (f'<p style="margin:4px 0"><strong>{_esc(dv.get("label") or "")}'
                  f'</strong> &mdash; {_esc(dv.get("reason") or "")}; no total is '
                  'stated for this person, which is not $0.'
                  + (' Results eligible under available donor context, each '
                     'with its age restriction: genuine calculated values, '
                     "not the donor's total." if a_rows else '')
                  + '</p>')
    elif head_v is None:
        a_head = ('<p style="margin:4px 0"><strong>Not available</strong> '
                  '&mdash; no result qualifies; not $0.'
                  + (' Every priced decision below rests on at least one '
                     'input still to validate.' if b_rows else '') + '</p>')
    else:
        _zero = (head_v == 0 and not nonzero)
        a_head = (
            f'<p style="margin:4px 0"{_ea.row(he, hr)}>'
            f'<span style="font-size:1.35em;font-weight:800;color:#1a4f8f">'
            f'{_ea.anchor(he, _m(head_v), role="headline")}</span> '
            f'<span class="econ-badge">EVIDENCE-QUALIFIED'
            f'{" · TRUE ZERO" if head_v == 0 else ""}</span> '
            + (f'every evidence-qualified result is a measured null (a trial '
               f'found no effect) or no change in care, so this is a measured '
               f'zero, not an absence; the modeled values are in B.'
               if _zero else
               f'from {len(rec.get("contributions") or [])} credited '
               f'result(s); residual {_ea.anchor(hr, _m(rec.get("residual") or 0))}.')
            + '</p>')
    a_list = sorted(a_rows, key=lambda r: -abs(float(r.get("value") or 0)))
    sec_a = ("A. Donor-specific economic value" if blocked else
             "A. Evidence-qualified expected value", a_head,
             [_item(r, ages=blocked) for r in a_list], "none")
    return sec_a


def _other_modeled_section(sc, ments, hp, b_rows, _item):
    """B. The rest of the modeled expected value: its subtotals, and what limits each row."""
    from report import econ_anchor as _ea
    # B. the rest of the modeled expected value, with what limits each
    _bk = ([(ments.get("d:SCENARIO_FURTHER_LIMITED"), "further-limited")]
           if sc and ments.get("d:SCENARIO_FURTHER_LIMITED") is not None else
           [] if sc else
           [(hp.get(k), lab) for k, lab in (
               ("BUCKET_ASSUMPTION_DRIVEN", "assumption-driven"),
               ("BUCKET_PARTIALLY_SUPPORTED", "partially supported"))
            if hp.get(k) is not None])
    b_sum = "".join(
        f'<p style="margin:4px 0"{_ea.row(e)}><strong>{_esc(lab.capitalize())} '
        f'subtotal</strong> {_ea.anchor(e, _m(e.value))} '
        f'<span class="econ-badge">{_esc(economic_category_badge(e))}</span> '
        + ('&mdash; limited by inputs besides the age; never added to the '
           'supported calculation above.</p>' if sc else
           '&mdash; shown beside A, never added to it.</p>')
        for e, lab in _bk if e.value is not None)
    b_list = sorted(b_rows, key=lambda r: -abs(float(r.get("value") or 0)))
    sec_b = ("B. Other modeled expected value, with further limitations"
             if sc else
             "B. Other modeled expected value, with its limitations", b_sum,
             [_item(r) for r in b_list], "none")
    return sec_b


def _alternatives_section(mt, ments, d_rows, _item):
    """D. Alternatives and scenarios, never counted; and the reason each alternative model was not selected."""
    from report import econ_anchor as _ea
    # D. alternatives, the cascade to relatives, and the scenario uplift
    d_items = []
    # AN ALTERNATIVE MODEL IS A SENSITIVITY SCENARIO, labeled with the reason
    # it was not selected, beside its value (release review round 2)
    # A VALIDITY-DEMOTED MODEL RANKS LAST among the alternatives a page picks from, as the scenario uplift already skips it:
    # once decision D-045 ranked the age-conditional Lynch model as a default, Bennette 2015 (its penetrance from high-risk
    # families) came first and led page one's alternative tile. The order is otherwise the selection record's (stable sort).
    _considered = [c for rec in mt.get("selection") or () for c in rec.get("considered") or ()
                   if c.get("role") == "alternative model"]
    _alt_model_why = {str(c.get("label") or ""): str(c.get("reason") or "")
                      .replace("another model of the same strategy; ", "")
                      for c in sorted(_considered, key=lambda c: bool(c.get("validity_demoted")))}
    for r in d_rows:
        _lab = str(r.get("source_finding") or r.get("label") or "")
        if _role(r) == "BENCHMARK_ALTERNATE" and _lab in _alt_model_why:
            why = ("Alternative modeled scenario, not counted: "
                   + _alt_model_why[_lab])
        elif _role(r) == "BENCHMARK_ALTERNATE":
            why = "an alternative strategy for the same decision, not counted"
        else:
            why = "accrues to relatives, not to the person; in no personal total"
        d_items.append(_item(r, lead=f'<em>{_esc(why)}</em>: '))
    sh = mt.get("scenario_high") or {}
    she = ments.get("d:MODELED_SCENARIO_UPLIFT")
    if she is not None and sh.get("components"):
        d_items.append(
            f'<li{_ea.row(she)}><strong>Alternative-scenario uplift (over '
            f'the expected rows)</strong>: '
            f'{_ea.anchor(she, _m(sh["uplift"]))} '
            f'<span class="econ-badge">{_esc(economic_category_badge(she))}'
            '</span> &mdash; what each decision\'s best defensible alternative '
            'would add to its expected row if its stated assumption held; '
            'never the expected result, never added to any total.</li>')
    elif sh.get("components") and sh.get("uplift") is None:
        d_items.append(
            '<li><strong>Alternative-scenario uplift (over the expected rows)</strong>: '
            'not summed. ' + _esc(str(sh.get("uplift_not_summed") or "")) + '</li>')
    sec_d = ("D. Alternatives and scenarios, shown separately", "", d_items,
             "none for this genome")
    return sec_d, _alt_model_why


def _has_estimate(row: dict, mt: dict) -> bool:
    """Whether a labeled row estimate belongs to this finding (E-894): it is then headed "estimated (not in totals)", never by its reason for having no counted value."""
    from econ.qualification.monetization_state import has_estimate
    return has_estimate(row, mt)


def _unquantified_section(mt, e_rows, reasons, _item):
    """E. Actionable pathways not yet quantified, each with its reason; and the (why, label, note) triples."""
    # E. actionable, not yet quantified
    e_items = [_item(r) for r in e_rows]
    _e_why = {str(e.get("label") or ""): str(e.get("reason") or "")
              for e in mt.get("excluded") or ()}
    # what an excluded pathway still shows: the source's printed result or the model's own calculation, each under its provenance label
    _e_vals = {str(e.get("label") or ""): e["shown_values"] for e in mt.get("excluded") or () if e.get("shown_values")}
    # a value section C quantifies in its context is not "not yet quantified"
    _in_c = {str(c.get("label") or "") for c in mt.get("conditional") or ()}
    _e_reasons = []
    for why, labels in sorted(reasons.items()):
        if why == "SUPPORTED_ZERO_OR_NEGATIVE":
            continue
        for lab in labels:
            if str(lab) in _in_c:
                continue
            _rs = " ".join(str(_e_why.get(str(lab), "")).split())
            _rs = re.sub(r"^actionable finding(?:, person-level value not quantified| with no economic anchor(?: yet| for this gene)?)\s*:\s*", "", _rs, flags=re.I)
            if len(_rs) > 760:                      # whole sentences, never a clause cut mid-way
                _rs = _rs[:760].rsplit(". ", 1)[0].rstrip(" .;,") + "."
            _rs = (_rs.rstrip(" .;,") + ".") if _rs else _rs
            _status = "estimated (not in totals)" if _has_estimate({"label": str(lab)}, mt) else why.replace("_", " ").lower()
            e_items.append(f'<li>{_esc(str(lab))} &mdash; '
                           f'{_esc(_status)}'
                           + (f': {_esc(_rs)}' if _rs else '') + _shown_values_html(_e_vals.get(str(lab))) + '</li>')
            _e_reasons.append((why, str(lab), _e_why.get(str(lab), "")))
    sec_e = ("E. Actionable pathways not yet quantified", "", e_items,
             "none for this genome")
    return sec_e, _e_reasons


def _zero_value_section(mt, reasons):
    """F. Findings valued at zero because care does not change, with each reason; and the (label, reason) pairs."""
    # F. GENUINE ZEROS, EACH WITH ITS REASON (2026-09-27): a finding valued at
    # zero because care does not change (a guideline, a benign variant) is
    # a result, not a gap; it was stated on the per-finding pages only.
    # Decisions already shown above with their figure (measured nulls) are
    # not repeated; no dollar figure is printed here.
    # (the assessment lists a measured-null decision by its KEY: matched by
    # key too, so "opioid_analgesia" is never printed as a row label -- the
    # release review, 2026-09-28, found three decision keys printed here)
    _shown = ({str(d.get("label") or "") for d in mt.get("decisions") or ()}
              | {str(d.get("decision") or "") for d in mt.get("decisions") or ()})
    _nc = {str(z.get("gene") or ""): str(z.get("reason") or "")
           + (" (" + "; ".join(str(x) for x in z.get("sources") or ()) + ")"
              if z.get("sources") and not any(str(x) in str(z.get("reason") or "")
                                              for x in z.get("sources") or ()) else "")
           for z in mt.get("no_change_in_care") or ()}
    _ex = {str(e.get("label") or ""): str(e.get("reason") or "")
           for e in mt.get("excluded") or ()}
    f_items, _f_pairs = [], []
    for lab in reasons.get("SUPPORTED_ZERO_OR_NEGATIVE") or ():
        lab = str(lab)
        if lab in _shown:
            continue
        why = _nc.get(lab) or _ex.get(lab) or ""
        if why.lower().startswith("valued at zero"):
            why = why.split(":", 1)[1].strip() if ":" in why else ""
        f_items.append(f'<li><strong>{_esc(lab)}</strong> &mdash; valued at zero'
                       + (f': {_esc(why)}' if why else '') + '</li>')
        _f_pairs.append((lab, why))
    sec_f = ("F. Valued at zero: care does not change (a result, not a gap)", "",
             f_items, "none for this genome")
    return sec_f, _f_pairs


def _category_intro(payload, mt, sc, res):
    """The section's opening: what NMB is, the age the values assume, and the sex context."""
    from report import econ_anchor as _ea
    ab = mt.get("age_basis") or {}
    age_line = ""
    if ab.get("stated_assumption"):
        age_line = (f'<p{_ea.INPUT} style="margin:4px 0"><strong>'
                    f'{_esc(str(sc.get("title") or ""))}.</strong> '
                    + (f'{_esc(str(sc.get("calls_disclaimer")))} '
                       if sc.get("calls_disclaimer") else '')
                    + f'Age {float(ab.get("value") or 0):g} is stated for this run, '
                    f'not observed ({_esc(str(ab.get("note") or ""))}). A value '
                    'whose model depends on age is modeled at that age; a value '
                    'its source gives for one age only is held at that age, and '
                    'its row says so. Model evidence is stated apart from whether '
                    'its context matches the donor, and the qualification stays '
                    'assumption-driven; an age-dependent value would be evidence-qualified only at an '
                    'observed or self-reported age.</p>')
    elif mt and not mt.get("age_observed", True):
        age_line = (f'<p{_ea.INPUT} style="margin:4px 0">No age was supplied, '
                    'so every age-specific value is modeled (B).</p>')
    sex = (mt.get("sex_context") or {}).get("state")
    sex_line = (f'<p{_ea.INPUT} style="margin:4px 0">Sex: '
                f'{_esc(str(sex).replace("SEX_", "").replace("_", " ").lower())}'
                '.</p>' if sex else "")
    intro = (f'<p{_ea.INPUT} style="margin:4px 0">Net monetary benefit (NMB) '
             f'is the QALYs gained valued at {_wtp_text()} each, less the change in '
             f'healthcare cost, in {_price_year()} US dollars. It is a health-economic '
             'value, not cash saved: a positive NMB can come with higher '
             'spending. Each clinical decision is valued once; the '
             "categories are never added to each other. Each figure's horizon "
             "is its own model's (the carrier models run over a lifetime; "
             + _pooled_horizon_note(payload) + ")."
             + (" " + PERSON_NMB_NOTE if any(has_payer_cost(r) for r in res) else "")
             + '</p>' + age_line + sex_line)
    return intro
