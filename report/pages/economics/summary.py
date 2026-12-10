# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The canonical economic summary and the modeled-total section.

Layer: L3 presentation. Moved verbatim from `report/renderers.py` (restructure Phase 4a).
"""

from __future__ import annotations

from report.components.html import (
    _completeness, _draw_band, _esc, evidence_zero, zero_note,
)
from report.pages.economics.categories import (
    PERSON_VALUE_TEXT, _plain_status, economic_category_badge, person_cost_terms, person_perspective_sum_note,
    qualified_headline_parts, render_economic_categories, strict_test_label,
)
from report.components.provenance_label import shown_values_html as _shown_values_html
from report.econ_names import plain_id
from report.model_grade_line import INTRO as _grade_intro, html_for_row as _grade, table_html as _grade_table
from econ.parameters.params import wtp_text as _wtp_text
from core.format import money as _money  # the shared formatter: whole dollars, sign first, never a false zero


def render_modeled_total_section(payload) -> str:
    """Every finding, priced where the evidence allows, combined once.

    PROJECT EVIDENCE BRIEF, 2026-09-25. Two figures, never summed in a
    headline: the EVIDENCE-SUPPORTED value (every material input sourced;
    measured nulls and fully sourced losses included; the test charged once)
    and the RESEARCH value (modeled, shown, excluded). Each row states its
    evidence status, its value if the decision comes up, the chance it does,
    and its expected value today -- or "not calculated" where that chance is
    not sourced, never $0. Presentation only: every value is read from
    `payload.modeled_total` as econ.modeled_total built it, and every figure
    is anchored to its own UNRESOLVED entity so the parity audit checks it.

    The modeled-total presentation stage (L3). Input: the run payload (an object or a dict) carrying
    `modeled_total` and, optionally, `projected_values` and `model_grades`. Output: the section's HTML, or "" when
    the payload has no modeled-total block. Each part is built by a helper below (all pure string building), and
    `_section_html` assembles them.
    """
    mt = getattr(payload, "modeled_total", None)
    if isinstance(payload, dict):
        mt = payload.get("modeled_total")
    mt = mt or {}
    from report import econ_anchor as _ea
    # NOTHING COMPUTED, NOTHING SAID: a payload without the block (an older
    # run, a unit test's bare payload) renders no section rather than a
    # refusal that would read as the primary result's.
    if not mt:
        return ""
    if not mt.get("available"):
        _why = _esc(str(mt.get("error") or "no finding could be priced"))
        return f"""
<section class="econ-section" id="modeled-total"{_ea.SCOPE}>
<h2>Modeled value of all findings</h2>
<div class="anc-caveat"><strong>The modeled value of all findings was not
produced here &mdash; which is not a figure of $0:</strong> {_why}.</div>
</section>"""
    ents = {e.key: e for e in _ea.modeled_total_entities(payload)}
    _pool_table, _pgx_table = _disease_and_drug_tables(mt, ents)
    dec_rows, zero_items = _decision_rows(mt, ents)
    excl = _excluded_items(payload, mt)
    others = _other_beneficiary_items(mt, ents)
    cond_items = _conditional_items(mt, ents)
    scen_items = _scenario_uplift_items(mt, ents)
    sel_items = _selection_items(mt, ents)
    repro_items = _reproductive_items(mt, ents)
    prepare = _prepare_paragraph(mt, ents)
    cov = mt.get("coverage") or {}
    # A TOTAL THE ADDITIVITY GUARD REFUSED (2026-10-08, `econ.additivity`) is
    # printed as words, never as a dollar figure and never as $0
    _ns = mt.get("not_summed") or {}
    _sc = mt.get("scenario_at_stated_age") or {}
    _se, _sf = ents.get("d:SCENARIO_AT_STATED_AGE"), ents.get("d:SCENARIO_FURTHER_LIMITED")
    head = _headline_boxes(mt, ents, _ns, _sc, _se, _sf)
    unc_line = _uncertainty_line(mt, ents, _sc, _se)
    _cov_ev, _cov_res, _ev_sentence, _person = _coverage_sentences(mt, cov, _ns)
    # THE MODEL GRADES BEHIND THE ONE-LINE LABELS (project, 2026-11-02): the appendix for the rows above, in the section that prints them
    _mg = (payload.get("model_grades") if isinstance(payload, dict) else getattr(payload, "model_grades", None)) or []
    _grades = (f'<details open><summary>Model grades: what each research value above rests on</summary><p>{_esc(_grade_intro)}</p>'
               + _grade_table(_mg, "econ-table") + '</details>') if _mg else ""
    return _section_html(
        mt=mt, cov=cov, head=head, unc_line=unc_line, _cov_ev=_cov_ev, _cov_res=_cov_res, _person=_person,
        _pool_table=_pool_table, _pgx_table=_pgx_table, dec_rows=dec_rows, _ev_sentence=_ev_sentence,
        prepare=prepare, zero_items=zero_items, others=others, cond_items=cond_items, sel_items=sel_items,
        scen_items=scen_items, repro_items=repro_items, _grades=_grades, excl=excl)


def _bdg(e):
    """The figure's own state, as the ledger derived it (2026-09-27)."""
    return _esc(economic_category_badge(e)) if e is not None else "UNRESOLVED"


def _pill(e):
    """The figure's state as a small rounded pill."""
    # .85em of the .8em line (was .72em: 5.1 pt in the printed report, under the visual gate's 5.5 pt floor; final audit)
    return ('<span style="font-size:.85em;font-weight:700;letter-spacing:'
            '.04em;border:1px solid #cfd6de;border-radius:99px;padding:1px '
            f'8px;color:#3b4551;background:#f4f6f8">{_bdg(e)}</span>')


def _num(i):
    """An input's value in its own unit."""
    v, u = float(i.get("value") or 0.0), i.get("unit")
    if u in ("usd", "cad", "eur"):
        pre = {"cad": "CA$", "eur": "EUR "}.get(u, "$")
        return (f"{pre}{v:,.0f}" if v == round(v) else f"{pre}{v:,.2f}")
    return f"{v:g}"


# EVERY NUMBER A ROW RESTS ON, printed beside its citation; an input
# still to validate says so by name. Inputs, never results (INPUT).
def _inputs(ins):
    """The inputs a row rests on, each beside its citation."""
    from report import econ_anchor as _ea
    items = "".join(
        f"<li>{_esc(str(i.get('name') or ''))} {_esc(_num(i))} &mdash; "
        + (f"{_esc(str(i['citation']))}"
           + (" (derived)" if i.get("tier") == "derived" else "")
           if i.get("citation") else
           f"<strong>to validate</strong> ({_esc(plain_id(i.get('ref')) if i.get('ref') else '')})")
        + "</li>" for i in ins or ())
    return (f'<ul{_ea.INPUT} style="margin:.25em 0 0 1.1em;padding:0;'
            f'font-size:.82em;color:#3b4551">{items}</ul>' if items else "")


def _pst(st):
    """A status constant in the report's plain words."""
    # THE STATUS IN THE REPORT'S OWN WORDS (final correction, 2026-10-23): the raw constant ('EXPECTED / MODELED') beside the
    # qualification badge ('ASSUMPTION-DRIVEN SCENARIO') named one thing in two vocabularies
    from econ.totals.modeled_total import _PLAIN_STATUS
    s = str(st or '')
    return _esc(_PLAIN_STATUS.get(s, s.lower() if s else ''))


def _status(st):
    """A status in plain words, in bold."""
    return f"<strong>{_pst(st)}</strong>"


def _payer_note(x, e=None):
    """The insurer's cost beside a person-perspective figure, not part of it."""
    from report import econ_anchor as _ea
    # PEDIATRIC REGISTRY (2026-10-05): the person's figure assumes full insurance
    # coverage; the insurer's cost is stated beside it and is not part of it.
    # The row's NMB at full cost is stated too, both anchored to the row's own
    # figure (review 2026-10-09, F1)
    if x.get("payer_cost") is None:
        return ""
    cites = "; ".join(f"<a href=\"{_esc(c['url'])}\">{_esc(c['id'])}</a>" for c in (x.get("citations") or ())[:6])
    _c = dict(e.components) if e is not None else {}
    terms = (person_cost_terms(e, _c, _money) if "PAYER_COST_2019_USD" in _c else
             f"Insurer's cost, not charged: <span{_ea.INPUT}>"
             f"{_esc(_money(float(x['payer_cost'])))}</span>")
    return (f"<br><small>The figure is the {_esc(PERSON_VALUE_TEXT)}. {terms[:1].upper() + terms[1:]}"
            + (f" &middot; sources: {cites}" if cites else "") + "</small>")


def _plain(x):
    """The plain label of an excluded finding's monetization state."""
    from econ.qualification import monetization_state as _ms
    try:
        return _ms.PLAIN[_ms.State(x.get("method"))]
    except (ValueError, KeyError):
        return ""


def _condition_evidence(ce):
    """Where the carrier table and the literature disagree, and the condition's labeled cost."""
    from report import econ_anchor as _ea
    # WHERE THE CARRIER TABLE AND THE LITERATURE DISAGREE (2026-09-30):
    # both are shown, neither replaces the other. The cost of the
    # condition is a labeled default (project, 2026-10-30): a prospective
    # child's cost, shown with its parts and never added to a total.
    if not ce:
        return ""
    n = float(ce["table_implied_incidence_one_in"])
    implied = f"{n / 1e6:.1f} million" if n >= 1e6 else f"{n:,.0f}"
    pub = ", ".join(
        f"1 in {int(e['one_in']):,} ({_esc(str(e['population']))}; "
        f"{_esc(str(e['citation']))}, {_esc(str(e['status']))})"
        for e in ce.get("published_incidence") or ())
    cc = ce.get("cost_of_condition") or {}
    if cc.get("usd") is None:
        cost = f"not established ({_esc(str(cc.get('note') or ''))})."
    else:
        how = " + ".join(
            f"{float(x['share']):.0%} x {_esc(str(x['what']))} "
            f"(${float(x['usd_target_year']):,.0f})" for x in cc.get("parts") or ())
        cost = (f"about ${float(cc['usd']):,.0f} {_esc(str(cc.get('meaning') or ''))} "
                f"({int(cc['price_year'])} USD), "
                f"{_esc(str(cc.get('label') or ''))}: {how}; "
                f"{_esc(str(cc.get('note') or ''))}. Assumptions: "
                + "; ".join(_esc(str(a)) for a in cc.get("assumptions") or ()) + ".")
    # RC7 D-A-312: an entry with no published incidence (the Fanconi anemia and A-T floors) states the table's figure alone
    published = (f"; published estimates are far higher: {pub}. {_esc(str(ce.get('disagreement') or ''))}" if pub else ".")
    # The cost of a prospective child's condition is not this genome's value and sits in no total: an illustration to the parity audit, with
    # its badge in its own visible text (report/econ_anchor.py ILLUSTRATIVE; RC7 D-A-312 put it on the page of every BRCA2 carrier)
    return (f" <span{_ea.INPUT}>That frequency implies about 1 affected "
            f"person in {implied}{published}</span> <span{_ea.ILLUSTRATIVE}>HYPOTHETICAL: cost of the "
            f"condition: {cost}</span>")


def _box(ents_, label, fig, note):
    """One headline figure in its bordered box."""
    from report import econ_anchor as _ea
    return (f'<div style="flex:1;min-width:230px;border:1.5px solid #11305c;'
            f'border-radius:8px;padding:10px 12px"{_ea.row(*ents_)}>'
            '<div style="font-size:.8em;color:#11305c;text-transform:'
            f'uppercase;letter-spacing:.04em">{label}</div>'
            '<div style="font-size:1.3em;font-weight:800;color:#11305c">'
            f'{fig}</div><div style="font-size:.8em;color:#3b4551">'
            f'{_pill(ents_[0] if ents_ else None)} {note}</div></div>')


def _disease_and_drug_tables(mt, ents):
    """The disease-pool and drug-response tables (each empty without rows)."""
    from report import econ_anchor as _ea
    pool_rows = ""
    for i, c in enumerate(mt.get("conditions") or ()):
        e = ents.get(_ea.modeled_row_key("POOL", i))
        finds = "<br>".join(_esc(f.get("label", "")) for f in c.get("findings") or ())
        pool_rows += (f"<tr{_ea.row(e)}><td>{_esc(str(c.get('condition') or ''))}"
                      f" <small>{_bdg(e)}</small></td><td>{_status(c.get('status'))}"
                      f"<br>{finds}{_inputs(c.get('inputs'))}</td>"
                      f"<td style=\"text-align:right\">"
                      f"{_ea.anchor(e, _money(float(c.get('nmb') or 0)))}</td></tr>")
    pgx_rows = ""
    for i, r in enumerate(mt.get("drug_response") or ()):
        e = ents.get(_ea.modeled_row_key("PGX", i))
        pgx_rows += (f"<tr{_ea.row(e)}><td>{_esc(str(r.get('label') or ''))}"
                     f" <small>{_bdg(e)}</small></td>"
                     f"<td>{_status(r.get('status'))}{_inputs(r.get('inputs'))}</td>"
                     f"<td style=\"text-align:right\">"
                     f"{_ea.anchor(e, _money(float(r.get('nmb') or 0)))}</td></tr>")
    _pgx_table = (f'<table class="econ-table"><thead><tr><th>Drug response</th>'
                  f'<th>Evidence and sources</th><th>Modeled NMB</th></tr></thead>'
                  f'<tbody>{pgx_rows}</tbody></table>') if pgx_rows else ""
    _pool_table = (f'<table class="econ-table"><thead><tr><th>Disease model</th>'
                   f'<th>Evidence and sources</th><th>Modeled NMB</th></tr></thead>'
                   f'<tbody>{pool_rows}</tbody></table>') if pool_rows else ""
    return _pool_table, _pgx_table


def _decision_rows(mt, ents):
    """The clinical-decision rows, and the items priced at zero."""
    from report import econ_anchor as _ea
    dec_rows, zero_items = "", ""
    for i, d in enumerate(mt.get("decisions") or ()):
        srcs = ", ".join(d.get("sources") or ())
        if not d.get("nmb") and not d.get("today_missing"):
            zero_items += (f"<li><strong>{_esc(str(d.get('label') or ''))}</strong>{_payer_note(d)}"
                           f" &mdash; {_pst(d.get('status'))}: "
                           f"<span{_ea.INPUT}>{_esc(str(d.get('note') or ''))}</span>"
                           f"{' (' + _esc(srcs) + ')' if srcs else ''}</li>")
            continue
        e = ents.get(_ea.modeled_row_key("DECISION", i))
        f = ents.get(_ea.modeled_row_key("IFEXPOSED", i))
        sc = ents.get(_ea.modeled_row_key("SCENARIO", i))
        # its own row: a conditional figure beside the expected one, with its
        # own state; absent where it IS the expected value (exposure 1)
        _if = (f"<div{_ea.row(f)}>{_ea.anchor(f, _money(float(d['value_if_exposed'])))}"
               f"<br><small>{_esc(str(d.get('if_exposed_label') or 'per exposed person'))}"
               "; conditional on the decision arising, not a guaranteed benefit"
               f"<br>{_status(d.get('if_exposed_status'))} &middot; {_bdg(f)}</small></div>"
               if f is not None else
               (f"<small>{_esc(str(d.get('if_exposed_label') or ''))}: the "
                "decision is certain to arise, so this is the expected value"
                "</small>" if d.get("value_if_exposed") else "&mdash;"))
        _p = d.get("exposure")
        _chance = (f"<span{_ea.INPUT}>{_esc(format(float(_p), '.4g'))}</span>"
                   + (f"<br><small>{_esc(str(d['exposure_label']))}</small>"
                      if d.get("exposure_label") else "")
                   + (f"<br><small>{_esc(str(d['exposure_source']))}</small>"
                      if d.get("exposure_source") else "")
                   + (f"<br><small{_ea.INPUT}>{_esc(str(d['horizon']))}"
                      + (f"; 10-year check {_esc(format(float(d['exposure_10y']), '.4g'))}"
                         if d.get("exposure_10y") is not None else "")
                      + "</small>" if d.get("horizon") else "")
                   if isinstance(_p, (int, float)) and not d.get("today_missing")
                   else "&mdash;")
        _today = (f"{_ea.anchor(e, _money(float(d.get('nmb') or 0)))}"
                  f"<br><small>{_status(d.get('status'))} &middot; {_bdg(e)}</small>"
                  if e is not None else
                  f"<small>{_status(d.get('status'))}: "
                  + _esc(str(d.get("today_reason") or
                             "no defensible US probability of this coming up "
                             "is sourced"))
                  + ", so nothing enters either total</small>")
        if sc is not None:
            _today += (f"<div{_ea.row(sc)}><small>Scenario: "
                       f"{_ea.anchor(sc, _money(float(d['scenario']['value'])))} "
                       f"({_esc(str(d['scenario']['label']))}) &middot; "
                       f"{_bdg(sc)}</small></div>")
        dec_rows += (f"<tr{_ea.row(e) if e is not None else ''}>"
                     f"<td>{_esc(str(d.get('label') or ''))}"
                     f" <small>{_bdg(e) if e is not None else _pst(d.get('status'))}</small>"
                     + _grade(d, short=True) + _payer_note(d, e) + "</td>"
                     f"<td>{_inputs(d.get('inputs'))}</td>"
                     f"<td style=\"text-align:right\">{_if}</td>"
                     f"<td style=\"text-align:right\">{_chance}</td>"
                     f"<td style=\"text-align:right\">{_today}</td></tr>")
    for z in mt.get("no_change_in_care") or ():
        srcs = ", ".join(z.get("sources") or ())
        zero_items += (f"<li><strong>{_esc(str(z.get('gene') or ''))}</strong>"
                       f" &mdash; {_pst(z.get('status'))}: "
                       f"{_esc(str(z.get('reason') or ''))}"
                       f"{' (' + _esc(srcs) + ')' if srcs else ''}</li>")
    return dec_rows, zero_items


def _excluded_items(payload, mt):
    """The findings left out of the total, each with its projected side."""
    # THE PROJECTED SIDE BESIDE EACH (project, 2026-10-21), from the payload's projected values
    _pvs = (getattr(payload, "projected_values", None) if not isinstance(payload, dict)
            else payload.get("projected_values")) or {}
    from report.economic_opportunity import NO_MATCH_CHIP as _NO_MATCH, match_entries as _me, projected_chip as _pchip
    from econ.totals.modeled_total import EXCL_HELD_MODEL as _HELD
    excl = "".join(f"<li>{_esc(str(x.get('label') or ''))} &mdash; "
                   f"{_esc(str(x.get('reason') or ''))}"
                   # a held model is not "no economic model yet": its reason says so, and the state's generic label would contradict it
                   + (f" <small>[{_esc(_plain(x))}]</small>" if _plain(x) and x.get('reason') != _HELD else "")
                   # a finding that carries values of its own shows them as its projected side; a chip that says "no model yet" would
                   # contradict them
                   + (_shown_values_html(x.get("shown_values"))
                      or "".join(_pchip(e) for e in _me(_pvs, name=str(x.get('label') or ''), genes=x.get('genes') or ())[:1])
                      or _NO_MATCH)
                   + "</li>"
                   for x in mt.get("excluded") or ())
    return excl


def _other_beneficiary_items(mt, ents):
    """Value to other people, anchored and in neither total."""
    from report import econ_anchor as _ea
    others = ""
    for i, o in enumerate(mt.get("other_beneficiaries") or ()):
        e = ents.get(_ea.modeled_row_key("OTHER", i))
        if e is None:
            continue
        others += (f"<li{_ea.row(e)}>{_esc(str(o.get('label') or ''))} "
                   f"<small>{_bdg(e)}</small>: "
                   f"{_ea.anchor(e, _money(float(o['value'])))} to "
                   f"{_esc(str(o.get('beneficiary') or 'others'))} "
                   f"({_pst(o.get('status'))}; "
                   f"{_esc(', '.join(o.get('sources') or ()))}). Not the "
                   "person's value; in neither total.</li>")
    return others


def _conditional_items(mt, ents):
    """Sex branches and values that hold once a context is met."""
    from report import econ_anchor as _ea
    # VALUES ONCE A CONTEXT IS MET, and REPRODUCTIVE DECISION INFORMATION
    # (2026-09-26): each figure anchored, none in either total.
    cond_items = ""
    # SEX_UNRESOLVED (2026-09-26): both branches, anchored, in neither total
    for i, (st, br) in enumerate(sorted((mt.get("sex_branches") or {}).items())):
        e = ents.get(_ea.modeled_row_key("SEXBR", i))
        if e is None:
            continue
        _anchorless = br.get("actionable_without_anchor") or ()
        # a branch whose evidence-supported value is the sum of no row has no value to state (external review, 2026-11-24)
        _none = (br.get("evidence_zero_kind") == "INSUFFICIENT_EVIDENCE"
                 and not float(br.get("evidence_supported_value") or 0))
        _mz = br.get("evidence_zero_kind") in ("TRUE_MODELED_ZERO", "NO_CHANGE_IN_CARE")
        cond_items += (
            f"<li{'' if _none else _ea.row(e)}><strong>If {'female' if st.endswith('FEMALE') else 'male'}"
            f"</strong> <small>{_bdg(e)}</small>: evidence-supported value "
            + ("none supported (no finding has every input sourced; this is not $0)" if _none else
               f"{_ea.anchor(e, _money(float(br['evidence_supported_value'])))}" + (" (a measured zero)" if _mz else ""))
            + (f"; actionable without an economic anchor: "
               f"{_esc(', '.join(sorted(set(_anchorless))))}" if _anchorless else "")
            + ". Sex is not resolved from this input (SEX_UNRESOLVED), so this "
              "branch is shown, not counted.</li>")
    for i, c in enumerate(mt.get("conditional") or ()):
        e = ents.get(_ea.modeled_row_key("COND", i))
        if e is None:
            continue
        us = c.get("us_reconstructed") or {}
        eu = ents.get(_ea.modeled_row_key("CONDUS", i))
        es = ents.get(_ea.modeled_row_key("CONDUSSC", i))
        _rows = [x for x in (e, eu, es) if x is not None]
        cond_items += (
            f"<li{_ea.row(*_rows)}><strong>{_esc(str(c.get('label') or ''))}</strong>{_payer_note(c, e)} "
            f"<small>{_bdg(e)}</small>: {_ea.anchor(e, _money(float(c['value_if_context'])))} "
            f"if {_esc(str(c.get('context') or 'the context holds'))}"
            + (f"; comparator: {_esc(str(c['comparator']))}" if c.get("comparator") else "")
            + (f"; the engine's own comparator: {_esc(str(c['engine_comparator']))}"
               if c.get("engine_comparator") else "")
            + (f". Rebuilt on US costs: {_ea.anchor(eu, _money(float(us['inmb_us'])))}"
               + (f" ({_ea.anchor(es, _money(float(us['inmb_us_scaled'])))} with the "
                  "lower published penetrance)" if es is not None else "")
               if eu is not None else "")
            + (f". Missing to evaluate it here: {_esc(str(c['missing']))}"
               if c.get("missing") else "")
            + (f". <span{_ea.INPUT}>{_esc(str(c['transfer']))}</span>"
               if c.get("transfer") else "")
            + f" ({_esc(', '.join(c.get('sources') or ()))}). In neither total." + _grade(c) + "</li>")
    return cond_items


def _scenario_uplift_items(mt, ents):
    """The alternative-scenario uplift and its components."""
    from report import econ_anchor as _ea
    # THE HIGHEST DEFENSIBLE SCENARIO (2026-09-26): what each decision's best
    # alternative would add to its expected row; anchored; in neither total
    scen_items = ""
    _sh = mt.get("scenario_high") or {}
    _she = ents.get("d:MODELED_SCENARIO_UPLIFT")
    if _sh.get("components") and _sh.get("uplift") is None:
        scen_items = ("<li><strong>Alternative-scenario uplift (over the expected "
                      "rows)</strong>: not summed. "
                      + _esc(str(_sh.get("uplift_not_summed") or "")) + "</li>")
    if _she is not None and _sh.get("components"):
        for i, c in enumerate(_sh.get("components") or ()):
            e = ents.get(_ea.modeled_row_key("SCEN", i))
            eu = ents.get(_ea.modeled_row_key("SCENU", i))
            if e is None or eu is None:
                continue
            scen_items += (
                f"<li{_ea.row(e, eu)}><strong>{_esc(str(c.get('label') or ''))}</strong> "
                f"<small>{_bdg(e)}</small>: {_ea.anchor(e, _money(float(c['value'])))} "
                f"({_esc(str(c.get('kind') or ''))}; {_esc(str(c.get('tier') or ''))}), "
                f"adding {_ea.anchor(eu, _money(float(c['uplift'])))} to the "
                f"decision's expected row. "
                f"<span{_ea.INPUT}>{_esc(str(c.get('assumption') or ''))}</span></li>")
        scen_items = (
            f"<li{_ea.row(_she)}><strong>Alternative-scenario uplift (over "
            f"the expected rows)</strong> "
            f"<small>{_bdg(_she)}</small>: the alternatives below would add "
            f"{_ea.anchor(_she, _money(float(_sh['uplift'])))} to the expected rows "
            "if each stated assumption held. Each decision once, at the best of "
            "its defensible alternatives, with not acting always available; "
            "never the expected result, never added to either total.</li>"
            + scen_items)
    return scen_items


def _selection_items(mt, ents):
    """How each decision was valued: every candidate considered."""
    from report import econ_anchor as _ea
    # HOW EACH DECISION WAS VALUED (2026-09-26): every candidate considered,
    # the one selected, and why each other one was not -- so a valid
    # alternative is never hidden by the one counted
    sel_items = ""
    _alts = _ea.selection_alternatives(mt)
    _dec_idx = {d.get("decision"): i for i, d in enumerate(mt.get("decisions") or ())}
    _n = 0
    for rec in mt.get("selection") or ():
        cons = rec.get("considered") or ()
        if len(cons) < 2 and not any(c.get("role") != "selected" for c in cons):
            continue
        parts = []
        for c in cons:
            role = str(c.get("role") or "")
            if role == "selected":
                i = _dec_idx.get(c.get("decision"))
                e = ents.get(_ea.modeled_row_key("DECISION", i)) if i is not None else None
                fig = (_ea.anchor(e, _money(float(c["nmb"]))) if e is not None
                       else "no priced value (its row states why)")
                parts.append(f"<li{_ea.row(e) if e is not None else ''}><strong>Selected"
                             f"</strong> <small>{_bdg(e) if e is not None else _pst(c.get('status'))}</small>: "
                             f"{_esc(str(c.get('label') or ''))}, {fig} "
                             f"({_pst(c.get('status'))}; counted). "
                             f"<span{_ea.INPUT}>{_esc(str(c.get('reason') or ''))}</span></li>")
                continue
            v = c.get("nmb") if c.get("nmb") is not None else c.get("value")
            e = None
            if v:
                e = ents.get(_ea.modeled_row_key("SEL", _n))
                _n += 1
            fig = _ea.anchor(e, _money(float(v))) if e is not None else "no figure"
            parts.append(f"<li{_ea.row(e) if e is not None else ''}><strong>"
                         f"{_esc(role[:1].upper() + role[1:])}</strong> "
                         f"<small>{_bdg(e) if e is not None else _pst(c.get('status'))}</small>: {_esc(str(c.get('label') or ''))}, "
                         f"{fig} ({_pst(c.get('status'))}; not counted). "
                         f"<span{_ea.INPUT}>{_esc(str(c.get('reason') or ''))}</span></li>")
        sel_items += (f"<li><strong>{_esc(str(rec.get('decision_key') or ''))}</strong> "
                      f"({_esc(str(rec.get('relationship') or ''))})<ul>"
                      + "".join(parts) + "</ul></li>")
    return sel_items


def _reproductive_items(mt, ents):
    """Reproductive decision information, outside every total."""
    from report import econ_anchor as _ea
    from report.components.provenance_label import label_html as _label_html
    repro_items = ""
    for i, r in enumerate(mt.get("reproductive_information") or ()):
        ec = ents.get(_ea.modeled_row_key("REPROCOST", i))
        ep = ents.get(_ea.modeled_row_key("REPROPRICE", i))
        ek = ents.get(_ea.modeled_row_key("REPROCHILD", i))
        et = ents.get(_ea.modeled_row_key("REPROTWO", i))
        _cr = r.get("child_risk") or {}
        _rr = r.get("residual_risk_per_pregnancy_after_negative") or {}
        repro_items += (
            f"<li{_ea.row(*(x for x in (ec, ep, ek, et) if x is not None))}>"
            f"<strong>{_esc(str(r.get('gene') or ''))}</strong> <small>{_bdg(ec or ep)}</small>: "
            f"<span{_ea.INPUT}>a partner carries "
            f"a pathogenic variant with probability {float(r['p_at_risk_couple']):.2%} "
            f"(about 1 in {round(1 / float(r['p_at_risk_couple'])):,}; "
            + (f"{float(r['partner_carrier_range_by_ancestry'][0]):.2%} to "
               f"{float(r['partner_carrier_range_by_ancestry'][1]):.2%} across "
               "ancestry groups; " if r.get("partner_carrier_range_by_ancestry") else "")
            + (f"{_label_html(str(r['partner_frequency_label']))}: " if r.get("partner_frequency_label") else "")
            + f"{_esc(str(r.get('partner_frequency_source') or 'gnomAD v4'))}); "
            + f"{float(r['partner_tests_per_at_risk_couple']):,.0f} partner tests per "
            "at-risk couple found</span>"
            + (f"; at {_ea.anchor(ep, _money(float(r['partner_test_price']['usd'])))} "
               f"a test ({_esc(r['partner_test_price']['source'])}), "
               f"{_ea.anchor(ec, _money(float(r['cost_per_at_risk_couple_identified'])))} "
               "per at-risk couple found" if ec is not None and ep is not None else
               "; no sourced partner-test price for this gene")
            + (f"; <span{_ea.INPUT}>after a negative partner test the risk per "
               f"pregnancy is {float(_rr.get('detection_90', 0)):.4%} to "
               f"{float(_rr.get('detection_99', 0)):.5%} (test detection "
               "90-99%)</span>" if _rr else "")
            + (f"; <span>{_label_html(str(_cr.get('label') or ''))}: the child's risk, about "
               f"{_ea.anchor(ek, _money(float(_cr['expected_value_per_pregnancy'])))} per pregnancy "
               f"({float(_cr['p_affected_per_pregnancy']):.4%} chance of an affected child x "
               f"{_ea.anchor(et, _money(float(_cr['two_copy_value'])))} for two pathogenic copies; "
               f"<span{_ea.INPUT}>{_esc(str(_cr.get('basis') or ''))}</span>)</span>"
               if ek is not None and et is not None else "")
            + "." + _condition_evidence(r.get("condition_evidence")) + "</li>")
    return repro_items


def _prepare_paragraph(mt, ents):
    """The PREPARE-scenario paragraph beside the per-drug rows."""
    from report import econ_anchor as _ea
    ps = mt.get("prepare_scenario") or {}
    pe_t, pe_i, pe_s = (ents.get("d:MODELED_PREPARE_TODAY"),
                        ents.get("d:MODELED_PREPARE_IF"),
                        ents.get("d:MODELED_PREPARE_SUM"))
    prepare = ""
    if pe_t is not None:
        prepare = (
            f'<p{_ea.row(*(x for x in (pe_t, pe_i, pe_s) if x is not None))}>'
            f'<strong>{_esc(str(ps.get("label") or ""))}</strong> '
            f'<small>{_bdg(pe_t)}</small>: '
            f'{_ea.anchor(pe_t, _money(float(ps["value_today"])))} expected today'
            + (f' ({_ea.anchor(pe_i, _money(float(ps["value_if_initiating"])))} '
               'per person who starts an index drug)' if pe_i is not None else '')
            + (', against ' + f'{_ea.anchor(pe_s, _money(float(ps["per_drug_rows_sum"])))}' + ' from the per-drug rows above. '
               if pe_s is not None else ', with no per-drug rows to compare it against. ')
            + f'{_esc(_plain_status(ps.get("status")))}; '
            f'{_esc(", ".join(ps.get("sources") or ()))}. '
            f'{_esc(str(ps.get("role") or ""))}.</p>')
    return prepare


def _sunk_sentence(mt, net):
    """How the test price is treated: charged once, or sunk."""
    from report import econ_anchor as _ea
    _test = float(mt.get("test_cost") or 0.0)
    # NOTHING PRICED, NO NET FIGURE (2026-09-26): with no quantified row the
    # "net of the test" figure is the test's price with a minus sign, which
    # would print the price as the pooled result
    _any_priced = bool((mt.get("monetization") or {}).get("n_priced"))
    # THE SUNK-COST FRAMING (corrected 2026-10-08). The genome already exists,
    # so the test price is sunk: it does not change whether acting on a finding
    # is worth it and is not charged. The figure net of it is RETROSPECTIVE
    # (`AnalysisBasis.OBSERVED_FINDINGS`): this genome's findings less the price
    # paid. It is not the expected value for someone deciding whether to be
    # sequenced (`PROSPECTIVE_EXPECTED_YIELD`), which averages over findings not
    # yet known and says nothing about any one genome; the two are never mixed.
    if not mt.get("sequencing_sunk"):
        _sunk = (f'Net of the ${_test:,.0f} test, charged once.' if _any_priced
                 else f'The ${_test:,.0f} test is charged once.')
    elif net is not None and _any_priced:
        _sunk = (f'The sequencing already happened, so the ${_test:,.0f} test is '
                 'sunk and not charged: it does not change whether acting on '
                 'these findings is worth it. Less the price paid, the findings '
                 'this genome contains come to '
                 f'{_ea.anchor(net, _money(float(mt["value_net_of_test"])))}. '
                 'That is a retrospective figure, not the expected value for '
                 'someone deciding whether to be sequenced.')
    else:
        _sunk = (f'The sequencing already happened, so the ${_test:,.0f} test is '
                 'sunk and not charged.')
    return _sunk


def _headline_boxes(mt, ents, _ns, _sc, _se, _sf):
    """The headline figures side by side, never summed."""
    from report import econ_anchor as _ea
    src = ents.get("d:MODELED_ON_SOURCED")
    dflt = ents.get("d:MODELED_ON_DEFAULTS")
    # THE TWO FIGURES AT EQUAL SIZE, SIDE BY SIDE, NEVER SUMMED (project,
    # 2026-09-25). Each box is its own row and states its own state.
    net = ents.get("d:MODELED_NET_OF_TEST")
    _sunk = _sunk_sentence(mt, net)
    _NS = "not summed"

    def _ns_note(key):
        return (_esc(str(_ns[key])) + ' The rows below keep their own values; '
                'no sum of them is published.' if key in _ns else '')
    _unv = (((mt.get("additivity") or {}).get("research") or {})
            .get("disclosed") or {}).get("unverifiable_rows") or ()
    _unv_note = (f' {len(_unv)} of its rows have no authored benefit identity, so '
                 'overlap with the others cannot be checked: '
                 + _esc("; ".join(str(x) for x in _unv)) + '.' if _unv else '')

    src_alt = ents.get("d:MODELED_ON_SOURCED_ALT")
    dflt_alt = ents.get("d:MODELED_ON_DEFAULTS_ALT")
    _alt = mt.get("at_alt_wtp") or {}

    def _at_alt(e, key):
        held = (f' Polygenic research rows are held at {_wtp_text()} per QALY '
                '(their QALY and cost terms are not stored).'
                if key == "research_value" and _alt.get("held_at_base_wtp") else '')
        return (f' At ${float(_alt["wtp"]):,.0f} per QALY, a threshold choice: '
                f'{_ea.anchor(e, _money(float(_alt[key])))}.' + held
                if e is not None else '')
    # THE MODELED VALUE LEADS (brief 2026-10-22): where nothing passes the strict test but a modeled value exists, the modeled box comes
    # first and the strict box is labeled as the strict test, so an empty strict set never reads as the result. Same boxes, same figures.
    _mod_first = _se is None and _sf is not None
    _strict_box = (_box([], _esc(strict_test_label(_sc)),
                    _NS if _sc.get("not_summed") else "none supported",
                    _esc(str(_sc.get("none_supported_reason") or "")).capitalize()
                    + '. A standardized scenario, not the donor\'s value.'
                    + _completeness(mt)) if _se is None else
               _box([_se], _esc(strict_test_label(_sc)),
                   _ea.anchor(_se, _money(float(_sc.get("value") or 0))),
                   'The supported calculation at the assumed age: every model '
                   'input sourced. A standardized scenario, not the donor\'s '
                   'value; the rows below keep their own assumption-driven '
                   'qualification.' + _completeness(mt))) if _sc else ''
    _mod_box = (_box([_sf], "Other modeled value, further limitations",
                     _ea.anchor(_sf, _money(float(_sc["further_limited_value"]))),
                     'Limited by inputs besides the age; never added to the '
                     'value beside it.') if _sf is not None else '')
    head = ('<div style="display:flex;gap:10px;flex-wrap:wrap;margin:6px 0 10px">'
            + ((_mod_box + _strict_box) if _mod_first else (_strict_box + _mod_box))
            + '</div>') if (_sc and (_se is not None or _sc.get("value") is None)) else (
            '<div style="display:flex;gap:10px;flex-wrap:wrap;margin:6px 0 10px">'
            + (_box([], "Evidence-supported value", "none supported", zero_note(mt) + _completeness(mt))
               # THE SUM OF NO ROW IS NOT $0 (external review, 2026-11-24): no row has every input sourced, so no figure, no net of the
               # test and no figure at another threshold is printed
               if evidence_zero(mt) == "not_established" and src is not None else
               _box([x for x in (src, net, src_alt) if x is not None],
                    "Evidence-supported value",
                    (_ea.anchor(src, _money(float(mt["evidence_supported_value"])))
                     if src is not None else _NS),
                    ((zero_note(mt) + ' ' if evidence_zero(mt) else '')
                     + 'Rows whose every material input is sourced, measured nulls '
                     'and fully sourced losses included. ' + _sunk
                     + _at_alt(src_alt, "evidence_supported_value")
                     + _completeness(mt)) if src is not None else
                    _ns_note("evidence_supported_value") + _completeness(mt)))
            + _box([x for x in (dflt, dflt_alt) if x is not None],
                   "Research value",
                   (_ea.anchor(dflt, _money(float(mt["research_value"])))
                    if dflt is not None else
                    (_NS if "research_value" in _ns else "none")),
                   ('Modeled; at least one input still to validate, so it is '
                    'shown beside the evidence-supported value and never '
                    'added to it.' + _at_alt(dflt_alt, "research_value")
                    + _unv_note + person_perspective_sum_note(mt))
                   if "research_value" not in _ns else
                   _ns_note("research_value"))
            + '</div>')
    return head


def _uncertainty_line(mt, ents, _sc, _se):
    """The uncertainty interval from source-printed ranges."""
    from report import econ_anchor as _ea
    # UNCERTAINTY from source-printed ranges (overnight brief, 2026-09-26)
    _u = mt.get("uncertainty") or {}
    _ue = [ents.get(f"d:MODELED_UNC_EV_{q}") for q in ("LOW", "HIGH")]
    _ur = [ents.get(f"d:MODELED_UNC_RES_{q}") for q in ("LOW", "HIGH")]
    unc_line = ""
    from econ.totals.modeled_total import EVIDENCE_SUPPORTED as _EVS, RESEARCH as _RES
    _sl, _sh_ = ents.get("d:SCENARIO_UNC_LOW"), ents.get("d:SCENARIO_UNC_HIGH")
    if _sc and _se is not None:
        # the stated-age scenario's own interval: the evidence-supported
        # interval of such a run is its measured nulls, and printing "$0 to
        # $0" there would be the misleading zero (project, 2026-09-27)
        if _sl is not None and _sh_ is not None:
            _me, _mh = _mean_and_held(_u, [(_sc.get("uncertainty"), ents.get("d:SCENARIO_UNC_MEAN"),
                                            "modeled net monetary benefit at the assumed age")])
            unc_line = (
                f'<p{_ea.row(_sl, _sh_, *_me)}><strong>Uncertainty</strong> '
                f'<small>{_bdg(_sl)}</small>: from ranges the sources print '
                f'({int(_u.get("draws") or 0):,} draws, parameter uncertainty '
                'only), the modeled net monetary benefit at the assumed age lies '
                + _draw_band(_sl, _sh_, _sl.value, _sh_.value, _money,
                             [next((str(d.get("label")) for d in mt.get("decisions") or ()
                                    if d.get("decision") == n), n) for n in _sc.get("rows") or ()],
                             _u.get("unranged_rows")) + '.' + _mh + '</p>')
    elif _u.get("not_summed") and not all(e is not None for e in _ue):
        unc_line = (f'<p{_ea.INPUT}><strong>Uncertainty</strong>: no interval is '
                    'reported for a total that is not summed ('
                    + _esc(", ".join(_u["not_summed"])) + ').</p>')
    elif all(e is not None for e in _ue):
        _me, _mh = _mean_and_held(_u, [(_u.get("evidence"), ents.get("d:MODELED_UNC_EV_MEAN"), "evidence-supported value")]
                                  + ([(_u.get("research"), ents.get("d:MODELED_UNC_RES_MEAN"), "research value")]
                                     if all(e is not None for e in _ur) else []), lead="They carry")
        # A ZERO HAS NO INTERVAL (external review, 2026-11-24): an evidence-supported value of exactly zero is a measured zero or the
        # sum of no row, and printing "lies at $0.00: the draws' percentiles agree to the cent" made both read as an estimate
        _zk = evidence_zero(mt)
        _cov = mt.get("coverage") or {}
        _rz = (not float(mt.get("research_value") or 0)) and not _cov.get("n_research")      # no research row: the same empty sum
        _shown = (([] if _zk else _ue) + ([] if _rz else _ur) + _me)
        unc_line = (
            f'<p{_ea.row(*(e for e in _shown if e is not None))}>'
            f'<strong>Uncertainty</strong> <small>{_bdg(_ue[0])}</small>: from '
            'ranges the sources print or that their printed inputs imply '
            f'(graded in the notes; {int(_u.get("draws") or 0):,} draws, '
            'parameter uncertainty only), '
            + ('there is no evidence-supported value, so it has no interval' if _zk == "not_established" else
               'the evidence-supported value is $0, a measured zero, so it has no interval' if _zk else
               'the evidence-supported value lies '
               + _draw_band(_ue[0], _ue[1], _u["evidence"]["p05"], _u["evidence"]["p95"],
                            _money, [d.get("label") for d in mt.get("decisions") or ()
                                     if d.get("status") in _EVS and d.get("nmb")],
                            _u.get("unranged_rows")))
            + (('; there is no research value, so it has no interval' if _rz else
                '; the research value lies '
                + _draw_band(_ur[0], _ur[1], _u["research"]["p05"], _u["research"]["p95"],
                             _money, [d.get("label") for d in mt.get("decisions") or ()
                                      if d.get("status") in _RES and d.get("nmb")],
                             _u.get("unranged_rows")))
               if all(e is not None for e in _ur) else '')
            + '. Rows with no printed range are held at their point'
            + (': ' + _esc(", ".join(_u.get("unranged_rows") or ()))
               if _u.get("unranged_rows") else '')
            + '.' + _mh + '</p>')
    return unc_line


def _mean_and_held(u, items, *, lead="Rows with no printed range, held at their point, carry"):
    """WHAT IS HELD AND THE PROBABILISTIC MEAN (L1-01, 2026-11-19), from the payload, for each value whose interval prints: the share
    of it carried by rows held at their point and what every ranged row holds, then its probabilistic mean beside the point where the
    two differ by more than 5% (HEMA 6.6 item 2), naming the asymmetric printed ranges that move it.
    `items`: (the value's uncertainty record, its mean entity, its name). Returns (the mean entities printed, the HTML)."""
    from core.format import probability as _share
    from report import econ_anchor as _ea
    _term = {"QALY": "QALY range", "cost": "cost range", "model inputs": "sampled model inputs"}
    shown, means, held, kinds = [], "", [], []
    for rec, ent, name in items:
        rec = rec or {}
        mv = rec.get("mean_vs_point") or {}
        if mv.get("material") and ent is not None:
            shown.append(ent)
            why = [f'the {_term.get(a.get("term"), "range")} of {_esc(str(a.get("label") or a.get("decision") or ""))}'
                   for a in mv.get("asymmetric_ranges") or ()]
            means += (f' The probabilistic mean of the {name} is {_ea.anchor(ent, _money(rec["mean"]))} against the point '
                      f'{_ea.anchor(ent, _money(rec["point"]), component="DETERMINISTIC_POINT")}'
                      + (f': {"; ".join(why)} {"is" if len(why) == 1 else "are"} asymmetric about the point' if why else '')
                      + '.')
        if rec.get("share_held") is not None:
            held.append(f'{_share(rec["share_held"])} of the {name}')
    for r in (u.get("rows") or {}).values():
        if "sampled" not in r:          # a Lynch row samples its own model and lists what that model holds
            kinds += [k for k in dict.fromkeys(h.split(" (")[0] for h in r.get("held") or ()) if k not in kinds]
    out = ""
    if held:
        out = (f' <span{_ea.INPUT}>{lead} {" and ".join(held)}'
               + ('; every ranged row holds its ' + (", ".join(kinds[:-1]) + " and " + kinds[-1] if len(kinds) > 1
                                                    else kinds[0]) + ' at the point, where it uses them' if kinds else '')
               + '.</span>')
    return shown, out + means


def _coverage_sentences(mt, cov, _ns):
    """The coverage figures, the evidence sentence, and what is known of the person."""
    def _usd_or_not_summed(v):
        return "not summed" if v is None else f"{_esc(format(float(v), ',.0f'))} US dollars"
    _pos_ev = cov.get("positive_value_fully_sourced")
    _pos_res = cov.get("positive_value_research")
    if _pos_res is None and cov.get("positive_value_considered") is not None \
            and _pos_ev is not None and "positive_value_research" not in cov:
        # a payload from before the guard stored only the two totals
        _pos_res = float(cov["positive_value_considered"]) - float(_pos_ev)
    _cov_ev, _cov_res = _usd_or_not_summed(_pos_ev), _usd_or_not_summed(_pos_res)
    _ev_sentence = (
        "The evidence-supported rows are not summed. " + _esc(str(_ns["evidence_supported_value"]))
        + " Each row keeps its own value."
        if "evidence_supported_value" in _ns else
        "Evidence-supported rows sum to the evidence-supported value above; the "
        "test price is sunk and not charged."
        if mt.get("sequencing_sunk") else
        "Evidence-supported rows less the test, once, give the evidence-supported value above.")
    _person = ""
    _ab = mt.get("age_basis") or {}
    if _ab.get("stated_assumption"):
        _person += (f"Age {float(_ab.get('value') or 0):g} was stated for this "
                    "run, not observed, so every age-dependent value is "
                    "research, not evidence-supported; it is evidence-"
                    "supported only at an observed or self-reported age. ")
    elif not mt.get("age_observed", True):
        _person += ("No age was observed, so every age-specific value is "
                    "modeled rather than evidence-supported; run with --age "
                    "to evaluate them for this person. ")
    if not mt.get("sex_observed", True):
        _person += "Sex was not resolved from this input. "
    return _cov_ev, _cov_res, _ev_sentence, _person


def _section_html(*, mt, cov, head, unc_line, _cov_ev, _cov_res, _person, _pool_table, _pgx_table, dec_rows,
                  _ev_sentence, prepare, zero_items, others, cond_items, sel_items, scen_items, repro_items,
                  _grades, excl) -> str:
    """The modeled-total section's HTML, from its built parts."""
    from report import econ_anchor as _ea
    _unc = mt.get("uncited_inputs") or ()
    _cites = "".join(f"<li>{_esc(str(c))}</li>" for c in mt.get("citations") or ())
    return f"""
<section class="econ-section" id="modeled-total"{_ea.SCOPE}>
<h2>Modeled value of all findings</h2>
{head}
{unc_line}
<p{_ea.INPUT}>Positive value in evidence-supported rows: {_cov_ev};
in research rows: {_cov_res} (two figures, never added).
Pathways fully sourced: {int(cov.get("n_positive_fully_sourced") or 0)};
research only: {int(cov.get("n_research") or 0)};
not computed: {int(cov.get("n_not_calculated") or 0)};
measured null or no change in care: {int(cov.get("n_null") or 0)};
negative: {int(cov.get("n_negative") or 0)};
material inputs still to validate: {int(cov.get("n_material_unsourced_inputs") or 0)}.
{_esc(_person)}</p>
<p{_ea.INPUT}>The evidence-supported value is the sum of the rows whose every material input is
sourced, measured nulls and fully sourced losses included; the research value is the sum of the
rest, each only where its rows may be added to one another (no two crediting the same
consequence, none on a basis another contradicts; otherwise it is shown as not summed, with the reason).
The two are shown at the same size and never added. Costs are in {int(mt.get("price_year") or 2019)} US dollars
(BLS medical-care index), valued at ${float(mt.get("wtp") or 0):,.0f} per QALY
over {int(mt.get("horizon_years") or 0)} years; a drug decision with sourced age-specific start rates is valued
over the remaining lifetime, its 10-year chance shown beside. The qualified total above is a separate, stricter
ledger, and the figures here are never added to it.</p>
{_pool_table}
{_pgx_table}
<table class="econ-table"><thead><tr><th>Clinical decision</th><th>Evidence and sources</th>
<th>Worth if it comes up</th><th>Chance it comes up</th><th>Expected value today</th></tr></thead>
<tbody>{dec_rows}</tbody></table>
<p>{_ev_sentence}</p>
{prepare}
<details open><summary>Priced at zero, and why</summary><ul{_ea.INPUT}>{zero_items}</ul></details>
{'<details open><summary>Value to other people (not counted)</summary><ul>' + others + '</ul></details>' if others else ''}
{'<details open><summary>Values that hold only once a condition is met (not counted)</summary><ul>' + cond_items + '</ul></details>' if cond_items else ''}
{'<details open><summary>How each decision was valued: every candidate considered, the one counted, and why the others were not</summary><ul>' + sel_items + '</ul></details>' if sel_items else ''}
{'<details open><summary>Alternative-scenario uplift (not counted)</summary><ul>' + scen_items + '</ul></details>' if scen_items else ''}
{'<details open><summary>Reproductive decision information (outside every total; no outcome is valued)</summary><ul>' + repro_items + '</ul></details>' if repro_items else ''}
<p{_ea.INPUT}><strong>Model structure</strong> for the disease pools and the 10-year decision rows (carrier values
and lifetime rows use their sources' horizons and discount rates, stated on each row):
{"; ".join(_esc(str(i.get("name") or "")) + " " + _esc(_num(i)) + " ("
           + (_esc(str(i["citation"])) if i.get("citation")
              else "a stated model choice, not a sourced estimate") + ")"
           for i in mt.get("structure") or ())}.</p>
<p{_ea.INPUT}><strong>Still to validate</strong> ({len(_unc)}):
{"; ".join(_esc(str(u.get("name") or "")) + " (" + _esc(str(u.get("ref") or "")) + ")" for u in _unc) or "none"}.</p>
{_grades}
<details open class="print-open"><summary>Not in the total, and why</summary><ul>{excl}</ul></details>
<details><summary>Every source behind these values</summary><ul>{_cites}</ul></details>
</section>"""


def render_canonical_economic_summary(payload) -> str:
    """The genome-specific economic headline, for the MAIN report and the PDF.

    WHY THIS IS SEPARATE FROM THE SHEET. `report.pdf` is rendered from
    `report.html`, not from `economic_analysis.html`, so the canonical block
    added to the sheet never reached the PDF. That was survivable while the PDF
    was one artifact among many, but the PDF is the standalone public proof:
    somebody opens it alone, and "the PDF does not contradict the sheets" is
    not the same as "the PDF states the primary result". It has to carry the
    headline itself.

    DELIBERATELY COMPACT. Nine values and their assumptions. No pathway
    equations, no parameter registry, no per-parameter citations -- the sheet
    and the payload carry the detail, and this section exists so a reader who
    has only the PDF still sees which number is primary and what it rests on.

    FAIL-CLOSED. No reference case renders as an explicit refusal, never $0.
    """
    if payload is None:
        return ""

    # Presentation only. Every value below is read from the payload as the
    # economic engine produced it -- nothing here recomputes NMB, the ICER,
    # QALYs or the contributor count, because a second implementation of any
    # of those is a second answer waiting to disagree with the first.
    from functools import partial

    from core.format import money as _core_money
    _money = partial(_core_money, missing="not available")

    rc = getattr(payload, "reference_case", None)
    pv = getattr(payload, "personal_view", None)
    un = getattr(payload, "uncertainty", None)
    md = getattr(payload, "metadata", None)

    def _g(o, n, d=None):
        return getattr(o, n, d) if o is not None else d

    nmb = _g(rc, "nmb")
    # THE ENGINE'S FLAG, NOT THE NUMBERS. "Any nonzero field" treated an
    # empty pool's CEA -- a $599 test cost against nothing -- as live, and
    # would have treated a genuine zero result as absent.
    live = rc is not None and bool(_g(rc, "available"))
    _why = _esc(str(_g(rc, "unavailable_reason", "") or
                    "no pooled model was produced"))

    _parts = qualified_headline_parts(payload)
    head_block = _parts["head_block"]
    items_block = _parts["items_block"]
    # THE CATEGORIES LEAD (2026-09-27): every modeled result by category,
    # the qualified headline first among them; the separate headline line
    # would state it twice
    cats = render_economic_categories(payload)
    if cats:
        head_block = ""

    from report import econ_anchor as _ea
    if not live:
        _pool_h = ("Pooled ten-year reference case" if cats else
                   'Genome-specific economics <span class="pro-pill">primary</span>')
        _pool_note = (" The findings are valued by their own decision models "
                      "instead, by category above." if cats else "")
        return cats + f"""
<section class="econ-section" id="canonical-economics"{_ea.SCOPE}>
<h2>{_pool_h}</h2>
{head_block}
<div class="anc-caveat"><strong>Not available for this input &mdash; not $0.</strong>
The pooled ten-year reference case did not produce a result here: {_why}. That is a
refusal, not a valuation: it does not mean acting on this genome is worth
nothing.{_pool_note}</div>
{items_block}
</section>""" + render_modeled_total_section(payload)

    icer = _g(rc, "icer")
    dom = str(_g(rc, "dominance_status", "") or "")
    # P6: the pooled results and the ratios that restate them, each anchored
    # to its canonical entity; the section is their row and carries their
    # state.
    _pn, _pc, _pq = (_ea.pooled(payload, "NMB"), _ea.pooled(payload, "ΔCost"),
                     _ea.pooled(payload, "ΔQALY"))
    _dr = {e.quantity: e for e in _ea.derived_entities(payload)}
    if icer is None:
        icer_txt = ("<strong>DOMINANT</strong>" if "domin" in dom.lower()
                    else "not defined")
    else:
        icer_txt = _ea.ratio(_dr.get("ICER"), f"{_money(icer)}/QALY",
                             fmt="usd", payload=payload)

    p_ce = _g(un, "probability_cost_effective")
    # ON A POOLED RESULT THAT IS NOT EVIDENCE-QUALIFIED the share is shown with the provenance label beside it (project, 2026-11-29);
    # a simulation that varied nothing says so in words instead
    _p_lab = _ea.probability_label_html(payload)
    p_ce_txt = (((_ea.ratio(_dr.get("P_COST_EFFECTIVE"), f"{p_ce * 100:.1f}%",
                            fmt="pct", payload=payload)
                  + (" " + _p_lab if _p_lab else ""))
                 if not _ea.probability_claims_degenerate(payload)
                 else _ea.PROBABILITY_INABILITY)
                if isinstance(p_ce, (int, float))
                else "not characterized")
    psa_n = _g(un, "psa_iterations") or 0
    n_std = _g(pv, "n_findings_standardized")

    # EVIDENCE BASIS OF THE PATHWAYS BEHIND THE CANONICAL SUM.
    #
    # Every standardized record already states its own basis -- the engine
    # writes `effect_size_basis = "model_default_no_measured_effect"` and
    # `intervention_cost_basis = "registry_default_no_gene_specific_cost"`
    # where those apply. That honesty existed only inside the payload: no
    # rendered surface said it, so a reader saw a canonical figure with no way
    # to tell a measured effect from a generic one.
    #
    # The distinction that matters is magnitude vs attribution. Cost-of-illness
    # and QALY-loss anchors set how large the avoidable burden is and are
    # largely registry-derived. Event probability and effect size set how much
    # of it acting on the genome averts, and where those are model defaults the
    # pathway is default-dependent however well-anchored its magnitude. A
    # pathway is therefore NOT called evidence-backed on a defaulted effect.
    _std_f = [f for f in (getattr(payload, "findings", None) or [])
              if getattr(f, "canonical_expected_nmb", None) is not None]
    _defaulted = [f for f in _std_f
                  if "model_default" in str(
                      getattr(f, "effect_size_basis", "") or "")]
    # A GENE-ANCHOR EFFECT IS NOT A MEASURED ONE (audit round 8, E). The
    # anchors' risk reductions (BRCA 0.45, PALB2 0.40, Lynch 0.45-0.50) are
    # curated figures no source in the ledger verifies -- the modeled total
    # tiers every one as an assumption -- so they are counted apart from
    # the trial-registered condition effects.
    _curated = [f for f in _std_f
                if str(getattr(f, "effect_size_basis", "") or "")
                == "gene_specific"]
    n_defaulted = len(_defaulted)
    n_curated = len(_curated)
    n_measured = len(_std_f) - n_defaulted - n_curated

    # COUNTS ONLY, NO VALUE SHARE. This block also printed the share of the
    # "positive canonical value" the measured pathways carry -- a ratio of two
    # sums of per-pathway values that are each UNRESOLVED, and so a ratio of
    # two quantities that do not exist (§33). The counts are statements about
    # the evidence behind each pathway and stay.
    basis_note = ""
    if _std_f:
        if n_defaulted == len(_std_f):
            basis_note = (
                f"All {len(_std_f)} contributing pathway(s) use a "
                "<strong>model-default effect size</strong> — no measured "
                "effect is available for these findings — so this is "
                "<strong>default-dependent scenario economics</strong>, not an "
                "evidence-backed estimate. Cost-of-illness magnitudes are "
                "registry parameters; the share of that burden acting on the "
                "genome averts is an explicit assumption, varied in the "
                "probabilistic analysis.")
        elif n_measured == len(_std_f):
            basis_note = (
                f"All {len(_std_f)} contributing pathway(s) use a measured "
                "effect size.")
        else:
            _basis_bits = []
            if n_measured:
                _basis_bits.append(f"{n_measured} use a measured (trial-registered) "
                              "effect size")
            if n_curated:
                _basis_bits.append(f"{n_curated} use a curated gene-anchor effect "
                              "size that no cited source verifies")
            if n_defaulted:
                _basis_bits.append(f"{n_defaulted} use a model default")
            basis_note = (
                f"Of {len(_std_f)} contributing pathway(s), "
                + "; ".join(_basis_bits)
                + ". Only the first are evidence-backed. Their values are not "
                  "totaled, so no share of a total is stated.")

    # TWO DIFFERENT QUANTITIES, NEVER ONE.
    #
    # `ReferenceCase.nmb` pools overlapping findings and charges each condition
    # one cost of illness. `PersonalView.canonical_total_expected_nmb` is the
    # per-finding canonical sum, before pooling. Both are genome-specific and
    # both are correct; they answer different questions and must not be added,
    # differenced, or presented as one "NMB". Labeling the pooled figure
    # simply "Net monetary benefit" beside a standardized-pathway count invited
    # a reader to assume the pathway sum WAS that number. The pathway sum is
    # now withheld from the payload altogether.
    n_std_txt = str(n_std if n_std is not None else "n/a")
    cells = [
        ("Reference-case NMB (pooled)", _ea.anchor(_pn, _money(nmb)), False),
        ("Incremental cost", _ea.anchor(
            _pc, _money(_g(rc, "incremental_cost"))), False),
        ("Incremental QALYs", _ea.anchor(
            _pq, f"{_g(rc, 'incremental_qalys') or 0:g}", fmt="num"), False),
        ("ICER", icer_txt, False),
        # §33: not a total. The standardized pathways are each UNRESOLVED
        # and listed with their states; their sum is not a quantity.
        ("Standardized pathways", f"{n_std_txt}, each UNRESOLVED, not totaled",
         False),
        (f"P(cost-effective), {psa_n:,} simulations" if psa_n
         else "P(cost-effective)", p_ce_txt, False),
    ]
    grid = "".join(
        f'<div style="min-width:150px"><div style="font-size:.76em;'
        f'color:#8a94a3">{_esc(k)}</div><div style="font-size:'
        f'{"1.9em" if big else "1.25em"};font-weight:{800 if big else 700};'
        f'color:{"#1a4f8f" if big else "#26313d"}">{v}</div></div>'
        for k, v, big in cells)

    pooled_state = _parts["pooled_state"]

    return cats + f"""
<section class="econ-section" id="canonical-economics"{_ea.SCOPE}{_ea.row(
    _pn, _pc, _pq, _dr.get("ICER"), _dr.get("P_COST_EFFECTIVE"))}>
<h2>Genome-specific economics <span class="pro-pill">primary</span></h2>
{head_block}
<p style="color:#667;font-size:.88em;margin:0 0 10px">The reference-case result
for this genome. Modeled consequences under the assumptions stated below &mdash;
not observed savings, not a reimbursement determination, and not a claim of
clinical utility.</p>
<div style="display:flex;gap:22px;flex-wrap:wrap;align-items:flex-end;
     background:linear-gradient(135deg,#eef4fb,#f2f9f4);border:1px solid #d7e3ef;
     border-radius:12px;padding:16px 20px"{_ea.BLOCK}>{grid}</div>
{__import__("report.uncertainty_report", fromlist=["x"]).pointer_html()}
<div style="font-size:.82em;color:#8a5a00;margin-top:8px;
     background:#fff8e6;border:1px solid #e8d9a8;border-radius:8px;
     padding:8px 10px">{basis_note}</div>
{pooled_state}
<div style="font-size:.82em;color:#42505f;margin-top:8px">
  <strong>These are two different quantities.</strong> The reference-case NMB
  pools overlapping findings and charges each condition one cost of illness;
  the canonical pathway sum adds the standardized pathways individually, before
  pooling. Both are genome-specific and both are correct. They are never summed
  or differenced.</div>
<div style="font-size:.82em;color:#5b6673;margin-top:6px"{_ea.INPUT}>
  Perspective {_esc(str(_g(md, 'perspective', '') or 'n/a'))} &middot;
  threshold {_money(_g(rc, 'wtp'))}/QALY &middot;
  horizon {_g(rc, 'horizon_years') or 0:g} yr &middot;
  discount {(_g(rc, 'discount_rate') or 0) * 100:g}%</div>
{items_block}
</section>""" + render_modeled_total_section(payload)
