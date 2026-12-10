# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""AUDIENCE EDITIONS of the economic report (project, 2026-10-22): one engine, one set of validated figures, a lead page for each
reader. The payer brief, the HEOR technical dossier and the genomics partner summary are rendered from the payload by the same
classifier as every other economic surface; the cohort view summarizes the benchmark genomes from their own lead results.

Presentation only: every figure is the ledger's own, anchored, or a value the payload stores. No ICER is shown (the engine stores none,
and a ratio computed here would be a new number), no budget-impact model (the payload's is a generic illustration, identical for every
genome), and no cost of a child's condition (project decisions #6 and #7 are open). Nothing is added across classes, beneficiaries,
decisions or genomes."""
from __future__ import annotations

import html
import logging
import math
import re

from report import model_grade_line as MGL
from report.model_grade_line import html_for_result as _gl
from report import econ_anchor as _ea
from report import economic_opportunity as eo
from report import economic_report as er
from report import economic_views as V
from report import economic_charts as CH
from report import economic_cheers as CK
from econ.parameters.params import wtp_text as _wtp_text

logger = logging.getLogger(__name__)
_E = eo._esc

PAYER_SECTIONS = ("Payer brief", "Payer brief: population evidence", "Payer brief: budget impact",
                  "Payer brief: reference-case alignment")
HEOR_SECTIONS = ("HEOR technical dossier", "Action versus inaction", "Model cards", "CHEERS 2022 reporting checklist",
                 "Reference-case alignment", "Validation record", "Verification and limitations")
GENOMICS_SECTIONS = ("Genomics partner summary", "Carrier, cascade and population information", "Gene coverage")

CSS = """
.ed-lead{margin-top:12px;border:1px solid var(--mint-line);background:linear-gradient(180deg,#f4faf8 0%,#fff 100%);border-radius:18px;
 padding:20px 26px 18px 32px;position:relative}
.ed-lead:before{content:"";position:absolute;left:-1px;top:-1px;bottom:-1px;width:8px;background:var(--teal-600);border-radius:18px 0 0 18px}
.ed-big{font-size:52px;line-height:1;font-weight:800;letter-spacing:-.04em;color:var(--teal-900);margin:6px 0 3px}
.ed-big.neg{color:var(--red)}
.ed-two{display:grid;grid-template-columns:1fr 1fr;gap:12px;margin-top:10px}
.ed-box{border:1px solid var(--line);border-radius:14px;padding:10px 16px}
.ed-box h3{margin:0 0 5px;font-size:14px;font-weight:750;color:var(--teal-900)}
.ed-box ul{margin:0;padding-left:17px;font-size:11.5px;line-height:1.5;color:var(--ink)}
.ed-box ul li{margin:0 0 3px}
.ed-obj{font-size:13px;color:var(--ink);line-height:1.6;margin:10px 0 0;max-width:62em}
.cv-title{font-size:48px;line-height:1.14;font-weight:800;letter-spacing:-.035em;color:var(--teal-900);margin:64px 0 0}
.cv-sub{font-size:16px;line-height:1.5;color:var(--ink-2);margin:10px 0 0;max-width:34em}
.cv-lead{margin-top:40px;border:1px solid var(--mint-line);background:linear-gradient(180deg,#f4faf8 0%,#fff 100%);border-radius:20px;
 padding:22px 30px 20px 36px;position:relative}
.cv-lead:before{content:"";position:absolute;left:-1px;top:-1px;bottom:-1px;width:9px;background:var(--teal-600);border-radius:20px 0 0 20px}
.cv-lead .big{font-size:66px;line-height:1;font-weight:800;letter-spacing:-.045em;color:var(--teal-900);margin:8px 0 4px}
.cv-lead .big.none{font-size:40px}
.cv-lead .f{font-size:19px;font-weight:700;color:var(--ink)}
.cv-notice{margin-top:auto;margin-bottom:38px;border:1px dashed var(--line);border-radius:14px;padding:14px 18px;font-size:11px;line-height:1.55;color:var(--ink-2)}
.cv-contact{margin-top:12px;font-size:11px;color:var(--ink-3)}
.cv-contact span{display:inline-block;width:320px;border-bottom:1px solid var(--ink-3);vertical-align:bottom;margin-left:6px}
.cv-inside{margin:0;padding-left:20px;font-size:12.5px;line-height:1.75;color:var(--ink)}
.cv-inside li span{color:var(--ink-2)}
.cv-dots{margin-top:8px}
.cv-row{display:grid;grid-template-columns:230px 1fr 90px;gap:12px;align-items:center;padding:5px 0;border-bottom:1px solid var(--line);font-size:12px}
.cv-row .f{display:block;font-size:10.5px;color:var(--ink-2);font-weight:500;margin-top:1px}
.cv-row .t{position:relative;height:14px;background:#eef2f2;border-radius:8px}
.cv-row .t i{position:absolute;top:-2px;width:18px;height:18px;border-radius:50%;background:var(--teal-700);margin-left:-9px}
.cv-row .v{text-align:right;font-weight:800;color:var(--teal-900)}
table.cv-t{width:100%;border-collapse:separate;border-spacing:2px 1.5px;table-layout:fixed;margin-top:8px;font-size:10.8px}
table.cv-t th{font-size:9.6px;letter-spacing:0;color:var(--ink-3);font-weight:750;line-height:1.2;vertical-align:bottom;
 padding:2px 2px 4px;hyphens:auto}
table.cv-t th.g{text-align:center;color:var(--teal-700);font-size:8.6px;letter-spacing:.08em;text-transform:uppercase;font-weight:800;
 border-bottom:1.5px solid var(--teal-900);padding-bottom:3px}
table.cv-t th.c,table.cv-t td.c{text-align:center}
table.cv-t th.s,table.cv-t td.s{text-align:left}
table.cv-t th.v,table.cv-t td.v{text-align:right}
table.cv-t td{padding:2px 4px;border-radius:4px;font-variant-numeric:tabular-nums;color:var(--ink);line-height:1.35}
table.cv-t td.s{font-weight:800}
table.cv-t td.v{font-weight:750;color:var(--teal-900);padding-right:8px}
table.cv-t td.z{color:#c3cbcf}
table.cv-t td.t{font-weight:800;color:var(--ink-2)}
table.cv-t tbody tr:nth-child(even) td.s,table.cv-t tbody tr:nth-child(even) td.v{background:#f6f9f9}
.cv-key{display:flex;flex-wrap:wrap;gap:12px;align-items:center;font-size:10.5px;color:var(--ink-2);margin-top:8px}
.cv-key .k{font-weight:800;color:var(--ink-3);letter-spacing:.08em;text-transform:uppercase;font-size:9px}
.cv-key span{display:inline-flex;align-items:center;gap:5px}
.cv-key i{display:inline-block;width:14px;height:11px;border-radius:3px}
"""


def _doc(payload, label: str, sheets: list, title: str) -> str:
    from report.findings_first import CSS as FF_CSS, _renumber_footers
    pages = V.scrub_impl(_renumber_footers("\n".join(sheets)))
    return (f'<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><title>GenomeLens {_E(title)} &mdash; '
            f'{_E(er._genome_id(label))}</title><style>{FF_CSS}{er.CSS}{V.CSS}{CSS}</style></head><body>'
            f'<section class="econ-section"{_ea.SCOPE}>{pages}</section></body></html>')


def _id(kind: str, label: str) -> str:
    return f'<div class="er-id">{_E(kind)} &middot; {_E(er._genome_id(label))}</div>'


def _other_values_card(m: dict, cap: int, where: str = "") -> str:
    """The "Other modeled values" card that leads a sheet with no headline value (project, 2026-11-08: "Other modeled values" must always
    come before "no headline value" in the program's results for every run); it says so when the genome has none."""
    rows, more = er._scenario_rows(m, cap=cap)
    return ('<div class="er-card"><h3>Other modeled values<small>each in its own class, never added</small></h3>'
            + (rows or f'<div class="er-note" style="border:none;margin-top:0;padding-top:0">{_E(eo.NO_OTHER_VALUES)}</div>')
            + (f'<div class="er-note" style="border:none;margin-top:4px;padding-top:0">{more} further value{"s are" if more > 1 else " is"} '
               f'{_E(where or "in the six-page report, page 2")}, each with its class.</div>' if more else "")
            + '</div>')


def _lead_card(m: dict, kind: str) -> str:
    """The lead value, sized for a cover, with its counterfactual and terms; the no-headline statement otherwise."""
    h, sc = m["headline"], m.get("sc") or {}
    age = eo.standardized_age(sc)
    if not h:
        why = sorted({eo.no_lead_reason(i) for i in er._valued(m)})
        lead = ("No modeled value in this genome is eligible to lead: " + "; ".join(why) + ". Each is shown above in its own class."
                if why else "No finding in this genome carries a modeled value; each is classed with its reason, and none is zero by default.")
        return (f'<div class="ed-lead"><div class="er-lbl">Primary modeled net monetary benefit'
                + (f' <small>&middot; standardized age-{_E(age)} scenario</small>' if age else "") + '</div>'
                f'<div class="er-nohead">No headline value</div><div class="er-cf">{_E(lead)}</div></div>')
    c = V.ctx(h)
    interv, comp = c.get("intervention") or h.get("decision") or "", h.get("comparator") or ""
    persp = str(h.get("setting") or "not stated")
    tiles = "".join(f'<div class="er-tile"><span class="v{" sm" if len(re.sub("<[^>]+>", "", v)) > 12 else ""}">{v}</span>'
                    f'<span class="k">{_E(k)}</span></div>' for v, k in (
        (_E(eo._dq_txt(h["dq"]).replace(" QALYs", "")), "QALYs gained"),
        (eo._dc_html(h), f"Incremental cost ({'the payer' if 'payer' in persp.lower() else 'perspective: ' + eo.persp_label(persp)})"),
        (_E(V.cap(h.get("horizon") or "not stated")) if re.match(r"lifetime,\s*to\s*\d+", str(h.get("horizon") or "").lower())
         else "Lifetime" if str(h.get("horizon") or "").lower().startswith("lifetime") else _E(V.cap(h.get("horizon") or "not stated")), "Model horizon"),
        (_wtp_text(), "Per QALY threshold")))
    rng = (f'<div class="er-range">5th to 95th percentile of the model draws (parameter uncertainty only): <b>{_ea.anchor(h["ent"], eo._m(h["p5"]), component="PSA_P05")}</b>'
           f' to <b>{_ea.anchor(h["ent"], eo._m(h["p95"]), component="PSA_P95")}</b></div>'
           if h.get("p5") is not None and h.get("p95") is not None and eo._m(h["p5"]) != eo._m(h["p95"]) else "")
    wins = h.get("windows") or ()
    return (f'<div class="ed-lead"{_ea.row(h["ent"], *(w[2] for w in wins))}><div class="er-lbl">Primary modeled net monetary benefit'
            + (f' <small>&middot; under the standardized age-{_E(age)} scenario</small>' if age else "")
            + f' <span class="er-badge">{_E(h["badge"])}</span></div>'
            f'<div class="ed-big{V.money_cls(h["value"])}">{_ea.anchor(h["ent"], eo._m(h["value"]))}</div>'
            f'<div class="er-find" style="font-size:20px">{_E(h["finding"])}'
            + (f' ({_E(h["genes"])})' if h.get("genes") and h["genes"] not in h["finding"] else "") + '</div>'
            + (f'<div class="er-cf">' + ('<b>Primary decision-relevant comparison.</b> ' if V.secondary_comparison(m, h) else '')
               + f'<b>With the finding:</b> {_E(V.cap(interv))}. <b>Without:</b> {_E(V.cap(comp))}.</div>' if interv else "")
            # THE BASIS, THE COMPARATOR CAVEAT AND THE SOURCE'S OWN VERDICT stand on the lead of every edition (second reading, 2026-10-23: the
            # payer brief and the genomics summary printed the badge and "Without: No surveillance" and nothing of what kind of model it is)
            + (f'<div class="er-cf" style="font-size:12px;color:var(--ink-2)">'
               + _E(V.basis_short(m, h) + ("; its comparator is assumed" if V.comparator_assumption(m, h) else "") + ".") + '</div>'
               if V.basis_short(m, h) else "")

            + ((f'<div class="er-cf" style="font-size:12px;color:var(--ink-2)">Lifetime value = ' + " + ".join(
                f'{_ea.anchor(w[2], eo._m(w[1]))} ({_E(w[0])})' for w in wins) + ', each counted once.</div>') if wins else "")
            + f'<div class="er-tiles">{tiles}</div>{rng}</div>')


def _evidence_block(m: dict, rows_max: int = 6) -> str:
    """What the primary value rests on: its inputs and their evidence tiers, compact (each source is in the HEOR technical dossier)."""
    h = m["headline"]
    d0 = V.decision_record(m, h) if h else {}
    ins = list(d0.get("inputs") or ())
    if not ins:
        return ""
    body = "".join(f'<tr><td>{_E(V.clip(V.cap(V.cite_money(x.get("name"))), 84))}</td><td class="n">{V.input_value(x)}</td>'
                   f'<td><span class="ev-tier {_E(x.get("tier"))}">{_E(x.get("tier"))}</span></td></tr>' for x in ins[:rows_max])
    more = len(ins) - rows_max
    return ('<div class="er-h3">What the primary value rests on</div>' + V.tier_bar_html(d0)
            + '<table class="ev-t"><colgroup><col style="width:66%"><col style="width:16%"><col style="width:18%"></colgroup><thead><tr>'
            f'<th>Input</th><th style="text-align:right">Value</th><th>Evidence tier</th></tr></thead><tbody>{body}</tbody></table>'
            '<p class="ev-cap">' + (f'and {more} more; ' if more > 0 else "") + 'every input, with its source, is in the HEOR technical '
            'dossier\'s model card.</p>')


# ── the cover of each edition (project, 2026-10-23, pre-freeze item 8) ──────────────────────────────────────────────────────────────
COVER = "Cover"
#: The cover notice of each edition. Replaced at the public release (2026-12-09) to match LICENSE (GL-NCREL 1.0); the document itself holds a
#: person's results, so the confidentiality label stays, scoped to the document.
COVER_NOTICE = ("GenomeLens is © 2026 Conall R. Aque under GL-NCREL 1.0; commercial use requires a separate license. This document is "
                "confidential to its recipient and is not to be redistributed; it is not a description sufficient to reproduce the method.")


def _cover(payload, m: dict, kind: str, subtitle: str, tiles: list, inside: list, label: str) -> str:
    """The first sheet of an edition: the lead value (or its absence), three numbers, the main caveat, what is inside, the notice and
    a contact line left blank. Every figure on it is anchored or a count; nothing here is computed."""
    h, sc = m["headline"], m.get("sc") or {}
    age = eo.standardized_age(sc)
    stats = "".join(f'<div class="ev-stat"><span class="v">{v}</span><span class="k">{k}</span></div>' for v, k in tiles)
    stats_html = f'<div class="ev-stats" style="grid-template-columns:repeat(3,1fr);margin-top:16px">{stats}</div>'
    if h:
        wins = h.get("windows") or ()
        lead = (f'<div class="cv-lead"{_ea.row(h["ent"], *(w[2] for w in wins))}><div class="er-lbl">Primary modeled net monetary benefit'
                + (f' <small>&middot; under the standardized age-{_E(age)} scenario</small>' if age else "")
                + f' <span class="er-badge">{_E(h["badge"])}</span></div>'
                f'<div class="big{V.money_cls(h["value"])}">{_ea.anchor(h["ent"], eo._m(h["value"]))}</div>'
                f'<div class="f">{_E(h["finding"])}</div>{stats_html}</div>')       # the three numbers share the lead's row (and its badge)
    else:
        why = sorted({eo.no_lead_reason(i) for i in er._valued(m)})
        lead = (_other_values_card(m, cap=2)          # the values first, then the no-headline statement (project, 2026-11-08)
                + '<div class="cv-lead"><div class="er-lbl">Primary modeled net monetary benefit</div><div class="big none">No headline value</div>'
                f'<div class="f" style="font-size:14px;font-weight:500;color:var(--ink-2)">'
                + _E(("No modeled value in this genome is eligible to lead: " + "; ".join(why) + ". Each is shown above in its own class.")
                     if why else "No finding in this genome carries a modeled value; each is classed with its reason, and none is zero by default.")
                + '</div></div>' + stats_html)
    cav = ("Research-genome calls, not confirmed by a clinical laboratory: not diagnostic results."
           + (f" The standardized age {age} is stated for this run, not observed: the donor-specific economic value is not established."
              if age else ""))
    ins = "".join(f'<li><b>{_E(t)}</b> <span>&mdash; {_E(d)}</span></li>' for t, d in inside)
    return (f'<div class="er-id">{_E(kind)} &middot; {_E(er._genome_id(label))}</div>'
            f'<h1 class="cv-title">{_E(kind)}</h1><p class="cv-sub">{_E(subtitle)}</p>{lead}'
            f'<div class="ed-two" style="margin-top:30px"><div class="ed-box"><h3>The main caveat</h3><ul><li>{_E(cav)}</li></ul></div>'
            f'<div class="ed-box"><h3>Inside</h3><ol class="cv-inside">{ins}</ol></div></div>'
            f'<div class="cv-notice">{_E(COVER_NOTICE)}<div class="cv-contact">Contact:<span></span></div></div>')


# ── the payer brief ────────────────────────────────────────────────────────────────────────────────────────────────────────────
def render_payer_brief(payload, file_label: str = "") -> str:
    m = eo.opportunity_items(payload)
    if not m or not m.get("items"):
        return ""
    label = file_label or payload.metadata.input_label or "genome"
    flag = er._flag(payload)
    h, sc = m["headline"], m.get("sc") or {}
    age = eo.standardized_age(sc)
    thr = V.threshold_html(m)
    ab = (V.decision_record(m, h).get("age_basis") or {}) if h else {}
    cautions = [("Research-genome calls, not confirmed by a clinical laboratory: not diagnostic, and not a basis for coverage"
                 + (f"; the standardized age {age} is stated for this run, not observed" + (
                     f", and the primary value carries the source's result for identification at {float(ab['source_age']):g}, not "
                     f"recalculated for {age}" if ab.get("class") == "TRANSFERRED" and ab.get("source_age") is not None else
                     "") if age else "") + "."),
                f"Net monetary benefit is health valued at {_wtp_text()} per QALY less the change in cost: not cash saved, not a budget figure; "
                "program budget impact is not modeled per genome.",
                ("html", V.cost_per_qaly_html(m) + _E(" A source's printed ratio is quoted as the source's.")),
                # THE SOURCE'S OWN VERDICT ON BUYING THE TEST, where the lead carries one (second reading, 2026-10-24: it was in no short edition)
                *([f"The test cost is sunk; the source finds a Lynch-only test not cost-effective (ICER {_mm.group(1)} USD per QALY)."]
                  if h and (_mm := re.search(r"ICER ([\d,]+) USD per QALY", str(V.ctx(h).get("other_estimand") or ""))) else [])]
    s1 = (_id("Payer brief", label)
          + ('<h1 class="head" style="font-size:27px">What this genome\'s lead result means for a health plan</h1>' if h else
             '<h1 class="head" style="font-size:27px">What this genome\'s results mean for a health plan</h1>')
          + ("" if h else _other_values_card(m, cap=3))      # no headline: the values lead the sheet (project, 2026-11-08)
          + _lead_card(m, "payer")
          + (f'<div class="er-h3">At the higher threshold</div>{thr}<p class="ev-cap">The same model at the only alternate threshold the '
             f'engine reports; a sensitivity case, not a second value.</p>' if thr else "")
          + er._strict_line(m)
          + '<div class="ed-two"><div class="ed-box"><h3>What a plan should not read into it</h3><ul>'
          + "".join(f'<li>{x[1] if isinstance(x, tuple) else _E(x)}</li>' for x in cautions if x) + '</ul></div>'
          '<div class="ed-box"><h3>Before a program decision</h3><ul>'
          '<li>Confirm the finding in a clinical laboratory.</li>'
          '<li>Use the member\'s observed age, sex and history in place of the standardized scenario.</li>'
          '<li>Price the decision with the plan\'s own costs and its members\' uptake of the recommended care.</li>'
          '<li>Measure in a pilot what the source models assume: uptake, events avoided, cascade testing.</li>'
          '</ul></div></div>')
    ev = _evidence_block(m)
    rest, more = er._scenario_rows(m, exclude=h, cap=2 if ev else 4) if h else ("", 0)      # the evidence behind the lead value outranks a third
    # alternative; with no headline the values already led the first sheet
    s2 = (_id("Payer brief", label)
          + '<h1 class="head" style="font-size:27px">Who each value accrues to, and the population evidence</h1>'
          + V.stakeholder_html(m, where="in the six-page report, page 2")
          + (f'<div class="er-card"><h3>Other modeled values<small>each in its own class, never added</small></h3>{rest}'
             + (f'<div class="er-note" style="border:none;margin-top:4px;padding-top:0">{more} further value{"s are" if more > 1 else " is"} in the six-page report, page 2, each with its class.</div>' if more else "")
             + '</div>' if rest else "")
          + '<div class="er-h3">Population evidence (published; not this genome\'s value)</div>'
          + (V.population_html(m, cap_n=1, n_chars=None) or '<p class="er-p">No population testing result is stored for this genome.</p>')
          + ev)
    if h:
        r, why = V.icer_of(h)
        tiles = [(_E(eo._dq_txt(h["dq"]).replace(" QALYs", "")), "QALYs gained per carrier"),
                 (eo._dc_html(h), f"incremental cost ({'the payer' if 'payer' in str(h.get('setting') or '').lower() else 'perspective: ' + eo.persp_label(h.get('setting'))})"),
                 ((f'{_ea.derived_ratio(h["ent"], _E(f"${r:,.0f}"))}' if r is not None else "none"),
                  ("per QALY gained, " + ("below" if r < V.WTP else "above") + f" the {_wtp_text()} threshold") if r is not None
                  else "cost per QALY gained: " + _E(why))]
    else:
        valued = er._valued(m)
        tiles = [(len(m["items"]), "economic results assessed"), (len(valued), "with a modeled value"),
                 (sum(1 for i in m["items"] if i["cls"] in (eo.UNQUANTIFIED, eo.UNRESOLVED)), "unquantified or unresolved")]
    cover = _cover(payload, m, "Payer brief", "What a health plan should, and should not, take from this genome's economic results", tiles,
                   [("The lead result", "its counterfactual, terms and test of its evidence"),
                    ("Who each value accrues to", "and the population evidence behind it")], label)
    bud = CH.budget_html(m)
    s3 = (_id("Payer brief", label) + '<h1 class="head" style="font-size:27px">What the lead result could mean for a plan\'s budget</h1>'
          + (bud or '<p class="er-p">No modeled value leads this genome with a stored health and cost term, so no budget-impact sketch is shown.</p>')
          + '<div class="er-note"><b>Read it as a scale, not a forecast.</b> The sketch multiplies the lead value\'s own stored terms by 1,000 '
          'members; it applies no carrier rate, uptake, adherence or time-to-budget, because none is stored for this genome. A plan\'s own '
          'population, prices and uptake replace every assumption in it.</div>')
    s4 = _alignment_sheet("Payer brief", label, payload)
    sheets = [er._sheet(payload, COVER, cover, flag), er._sheet(payload, PAYER_SECTIONS[0], s1, flag),
              er._sheet(payload, PAYER_SECTIONS[1], s2, flag), er._sheet(payload, PAYER_SECTIONS[2], s3, flag),
              er._sheet(payload, PAYER_SECTIONS[3], s4, flag)]
    return _doc(payload, label, sheets, "payer brief")


def _alignment_sheet(edition: str, label: str, payload) -> str:
    """The reference-case alignment table on a sheet of its own (A4, 2026-11-22; review Q7)."""
    return (_id(edition, label) + '<h1 class="head" style="font-size:25px">This report beside the reference cases of ICER, NICE and the '
            'Second Panel</h1><p class="intro">Each element of this report\'s method, set beside the reference case each body asks for. The '
            'external cells are read from the texts listed beneath the table; this report\'s column is read from its payload; each deviation '
            'says what it rests on, and "reason not recorded" where no reason is.</p>' + CK.alignment_html(payload))


# ── the HEOR technical dossier ─────────────────────────────────────────────────────────────────────────────────────────────────
def _cards(m: dict) -> list:
    """(html, est px) for every modeled value: the plotted entries, then the values off the plane, each its own card."""
    entries, off = V.plane_entries(m)
    out = []
    for e in entries:
        out.extend(V.model_card_parts(m, e["it"], e["n"], group=e["group"], kind=V._kind(e)))
    n = len(entries)
    for it in off:
        n += 1
        out.extend(V.model_card_parts(m, it, n))
    return out


def _reading(m: dict) -> str:
    """How to read a model card: the evidence tiers, and the qualification statuses and dimensions this genome's cards use."""
    dims, sts = [], set()
    for it in er._valued(m):
        for d in ((it.get("row") or {}).get("qualification_detail") or {}).get("dimensions") or ():
            k = str(d.get("dimension") or "").replace("_", " ")
            if k and k not in dims:
                dims.append(k)
            sts.add(str(d.get("status") or ""))
    other = sorted(x.replace("_", " ") for x in sts - {"evidence_qualified", "assumption_driven", ""})
    return ('<div class="ed-two"><div class="ed-box"><h3>Reading a model card: evidence tiers</h3><ul>'
            '<li><span class="ev-tier published">published</span> taken from the cited source as printed.</li>'
            '<li><span class="ev-tier derived">derived</span> computed from published figures, for example a price restated with the '
            'medical-care price index.</li>'
            '<li><span class="ev-tier assumption">assumption</span> a stated modeling assumption, named in the card.</li></ul></div>'
            '<div class="ed-box"><h3>Reading a model card: qualification</h3><ul>'
            '<li><span class="ev-dim ok">evidence qualified</span> the dimension rests on the cited evidence.</li>'
            '<li><span class="ev-dim as">assumption driven</span> it rests on a stated assumption.</li>'
            + "".join(f'<li><span class="ev-dim un">{_E(x)}</span> as the card states.</li>' for x in other)
            + (f'<li>Dimensions checked for every value: {_E(", ".join(dims))}.</li>' if dims else "")
            + '</ul></div></div>')


def _validation_tile(payload) -> tuple:
    """(value, label): the engine's checks against published sources, from the payload's validation record; none is an external validation."""
    c = (getattr(payload, "external_checks", None) or {}).get("counts") or {}
    n = c.get("printed_arithmetic_recomputed", 0) + c.get("reproduced_against_source_outputs", 0) + c.get(
        "cross_checked_against_a_model_by_others", 0)
    return (n, "checks against sources; none is external validation")


def _grade_sheets(payload, label: str, flag) -> list:
    """The appendix behind each research value's one-line label: for every model this genome used, its grade, every input it rests on and
    every input whose range changes the sign of the result, so the line printed under a figure can be checked against it. Empty when no
    value in this genome carries a label."""
    grades = (payload.get("model_grades") if isinstance(payload, dict) else getattr(payload, "model_grades", None)) or []
    out = []
    for k in range(0, len(grades), 6):
        title = ('<h1 class="head" style="font-size:25px">The grade of each research value in this genome</h1>'
                 f'<p class="intro">{_E(MGL.INTRO)}</p>' if k == 0 else
                 '<h1 class="head" style="font-size:25px">The grade of each research value, continued</h1>')
        out.append(er._sheet(payload, HEOR_SECTIONS[5], _id("HEOR technical dossier", label) + title + MGL.table_html(grades[k:k + 6]), flag))
    return out


def render_heor_dossier(payload, file_label: str = "") -> str:
    m = eo.opportunity_items(payload)
    if not m or not m.get("items"):
        return ""
    label = file_label or payload.metadata.input_label or "genome"
    flag = er._flag(payload)
    cc = CK.counts(payload)      # answered from this payload (A4), not typed
    plane, plane_px = V.ce_plane_html(m, fig_no=1, table_no=1, cap_rows=6, height=240,
                                      more_where="on its model card", off_where="each on its model card")
    obj = ("Objective: to value, for one genome, each clinical decision its findings change, as net monetary benefit at " + _wtp_text() + " per "
           "QALY against the decision's own comparator, from published cost-effectiveness evidence, under a standardized age, with "
           "every assumption named and every figure traceable to the engine's record. Each modeled value below has a model card: its "
           "decision and comparator, population, perspective, horizon, discounting, price year, method, inputs with their evidence "
           "tier, and its qualification on seven dimensions.")
    s1 = (_id("HEOR technical dossier", label) + '<h1 class="head" style="font-size:27px">Every modeled value, its model and its evidence</h1>'
          + f'<p class="ed-obj">{_E(obj)}</p>'
          + (plane or '<p class="intro">No modeled value in this genome can be placed on the cost-effectiveness plane; each result is '
                      'classed with its reason in the six-page report.</p>')
          + '<div class="ev-stats" style="grid-template-columns:repeat(4,1fr)">'
          + "".join(f'<div class="ev-stat"><span class="v">{v}</span><span class="k">{_E(k)}</span></div>' for v, k in (
              (len(m["items"]), "economic results assessed" if len(m["items"]) != 1 else "economic result assessed"),
              (len(er._valued(m)), "modeled values, each with a model card" if len(er._valued(m)) != 1 else "modeled value, with its model card"),
              (cc[CK.ADDRESSED], "of 28 CHEERS 2022 items addressed (more in part)"), _validation_tile(payload)))
          + '</div>' + (_reading(m) if plane_px + 180 <= 640 else ""))
    tiles = [(len(er._valued(m)), "modeled values, each with a model card"), (cc[CK.ADDRESSED], "of 28 CHEERS 2022 items addressed (more in part)"),
             _validation_tile(payload)]
    cover = _cover(payload, m, "HEOR technical dossier", "Every modeled value, its model, its inputs and the evidence behind them", tiles,
                   [("Objective and cost-effectiveness plane", "each decision against its own comparator"),
                    ("Model cards", "decision, population, perspective, horizon, inputs by evidence tier"),
                    ("CHEERS 2022 checklist", "each item answered from this payload"),
                    ("Reference-case alignment", "beside ICER, NICE and the Second Panel"),
                    ("What was verified, and what was not", "limitations and measured nulls")], label)
    ai, by = CH.action_inaction_html(m, fig_no=2), CH.value_by_age_html(m, fig_no=3)
    s_ai = (_id("HEOR technical dossier", label) + '<h1 class="head" style="font-size:25px">Acting on the lead finding against not acting</h1>'
            + (ai + by if ai else '<p class="er-p">No modeled value leads this genome with a stored health and cost term, so no chart of '
                                  'acting against not acting is drawn.</p>'))
    sheets = [er._sheet(payload, COVER, cover, flag), er._sheet(payload, HEOR_SECTIONS[0], s1, flag),
              er._sheet(payload, HEOR_SECTIONS[1], s_ai, flag)]
    cap_px, cur, used = 990, [], 0
    for h_, px in _cards(m):
        if cur and used + px > cap_px:
            sheets.append(er._sheet(payload, HEOR_SECTIONS[2], _id("HEOR technical dossier", label) + "".join(cur), flag))
            cur, used = [], 0
        cur.append(h_)
        used += px
    if cur:
        sheets.append(er._sheet(payload, HEOR_SECTIONS[2], _id("HEOR technical dossier", label) + "".join(cur), flag))
    else:
        # no modeled value, so no model card: the results and the reason each carries no figure, in the classifier's own words
        rows = "".join(f'<tr><td><b>{_E(i["finding"])}</b><span class="s">{_E(V.clip(er._clean(V.cap(i.get("why") or "")), 150))}</span></td>'
                       f'<td>{_E(V.short_cls(i))}</td></tr>' for i in m["items"][:18])
        sheets.append(er._sheet(payload, HEOR_SECTIONS[2], _id("HEOR technical dossier", label)
                                + '<h1 class="head" style="font-size:25px">No model card: no finding carries a modeled value</h1>'
                                '<p class="intro">A model card documents a modeled value. This genome has none; each result is listed with its '
                                'class and the reason it carries no modeled figure, and none is zero by default.</p>'
                                '<table class="ev-t"><colgroup><col style="width:74%"><col style="width:26%"></colgroup><thead><tr>'
                                f'<th>Result and its reason</th><th>Class</th></tr></thead><tbody>{rows}</tbody></table>'
                                + (f'<p class="ev-cap">and {len(m["items"]) - 18} more, each in the six-page report.</p>'
                                   if len(m["items"]) > 18 else ""), flag))
    # ONE CHECKLIST, ANSWERED FROM THIS PAYLOAD (A4, 2026-11-22; review Q7), over two sheets: items 1-14, then 15-28
    s3 = (_id("HEOR technical dossier", label) + '<h1 class="head" style="font-size:25px">CHEERS 2022, item by item, from this report\'s '
          'payload</h1><p class="intro">CHEERS 2022 (Husereau et al., 2022) is a reporting standard for health economic evaluations. Each of '
          'its 28 items is answered here from this report\'s payload; an item is addressed only when the field its answer reads exists for '
          'this run. This is not a claim of compliance. Items 4, 21, 25, 27 and 28 are the author\'s statements, which the owner may '
          'revise.</p>'
          + CK.checklist_html(payload, range(1, 15)))
    s3b = (_id("HEOR technical dossier", label) + '<h1 class="head" style="font-size:25px">CHEERS 2022, continued</h1>'
           + CK.checklist_html(payload, range(15, 29)))
    s_align = _alignment_sheet("HEOR technical dossier", label, payload)
    age = eo.standardized_age(m.get("sc") or {})
    zeros = [i for i in m["items"] if i["cls"] == eo.TRUE_ZERO and i.get("ent") is not None and i.get("value") is not None]
    def ztable(rows):
        body = "".join(f'<tr{_ea.row(i["ent"])}><td><b>{_E(i["finding"])}</b><span class="s">{_E(V.clip(er._clean(V.cap(i.get("why") or "")), 110))}'
                       f' &middot; <span class="er-badge">{_E(i["badge"])}</span></span></td><td class="n">{_ea.anchor(i["ent"], eo._m(i["value"]))}</td></tr>'
                       for i in rows)
        # WHAT A MEASURED NULL RESTS ON, in the decision's own words (second reading, 2026-10-24: the dossier named the null and nothing the reader
        # could check; the trial result, the interval and the guideline's drug-level advice stand in the payload's decision note)
        ev = ""
        for i in rows:
            if i.get("measured_null") and i.get("row"):
                try:
                    from report import renderers as _R
                    t = _R._null_evidence(i["row"], m.get("mt") or {})
                except Exception as exc:
                    logger.warning("reading the evidence behind the measured null for %s failed (%s: %s); "
                                   "its caption is left out", i.get("finding"), type(exc).__name__, exc)
                    t = ""
                if t and t != "a trial found no effect":
                    # the population the null was measured in, as the page's own sentence states it (final review R9 M3, 2026-10-24)
                    _pop = " ".join(str((i["row"].get("context") or {}).get("population") or "").split())
                    ev += (f'<p class="ev-cap"><b>{_E(i["finding"])}</b>' + (f' (measured in {_E(_pop)})' if _pop else '')
                           + f': {_E(V.clip(t, 640))}.</p>')
        return ('<div class="er-h3">Valued at zero: the evidence supports no incremental benefit</div><table class="ev-t"><colgroup>'
                '<col style="width:84%"><col style="width:16%"></colgroup><thead><tr><th>Result and its evidence</th>'
                f'<th style="text-align:right">NMB</th></tr></thead><tbody>{body}</tbody></table>{ev}<p class="ev-cap">A true zero is a measured '
                'null, not a missing value; it is part of the record, not a modeled benefit.</p>')
    s4 = (_id("HEOR technical dossier", label) + '<h1 class="head" style="font-size:25px">What was verified, and what was not</h1>'
          '<div class="ed-two"><div class="ed-box"><h3>Technically verified for this genome\'s reports</h3><ul class="er-list er-check" style="padding-left:0">'
          '<li>Every modeled value is tied to one canonical result in the engine\'s record and checked to read the same in every report '
          'format; every other dollar figure is a value the engine stored, or is calculated in the document from stored terms and printed with '
          'them (a cost per QALY gained, the budget sketch\'s multiples).</li>'
          '<li>Where the net-monetary-benefit identity is printed, its printed terms reproduce the printed value.</li>'
          '<li>A figure calculated in a document is calculated from the engine\'s stored terms and printed with them; source-quoted amounts are '
          'written as quotations.</li>'
          '<li>Every page is checked for overflow, clipping and collisions.</li></ul></div>'
          '<div class="ed-box"><h3>Not established</h3><ul>'
          '<li>External validation: none of the decision models has been validated against observed outcomes in a population.</li>'
          '<li>Clinical validity of the calls: research-genome calls, not confirmed by a clinical laboratory.</li>'
          + (f'<li>Donor applicability: the age {_E(age)} is stated for this run, not observed: a standardized assumption, not the '
             'donor\'s.</li>' if age else '<li>Donor applicability: the age is a standardized assumption, not the donor\'s.</li>')
          + '<li>Per-decision probabilistic analysis: draws, an interval and an acceptability curve are stored for a decision that has parameter '
            'ranges (printed by its source, or registered for a model built here); a decision with none shows none, and an interval printed is '
            'parameter uncertainty only.</li>'
          '</ul></div></div>'
          + '<div class="er-h3">Limitations</div><ul class="er-list">' + "".join(f'<li>{_E(x)}</li>' for x in (
              "Each decision is valued from a published model transferred to this finding, or from a model built here from published "
              "components and labeled hypothetical; the assumptions are the model card's, and its source population may differ from a "
              "genome-first finding.",
              "Values in different classes, to different beneficiaries, are never added; no total across this dossier is meaningful.",
              "Exploratory assumption scenarios are kept, labeled, in the complete model record and are not part of this dossier's results.")) + '</ul>'
          + (ztable(zeros) if 0 < len(zeros) <= 5 else ""))
    v1, v2 = CH.validation_html(payload)
    s_val = (_id("HEOR technical dossier", label) + '<h1 class="head" style="font-size:25px">What the engine\'s models have been checked against</h1>'
             '<p class="intro">Three different things are kept apart: reproducing a source\'s own printed outputs, cross-checking against a '
             'model developed by others, and validating against observed outcomes. The last has not been done for any model here.</p>'
             + (v1 or '<p class="er-p">No validation record is stored with this payload.</p>'))
    s_val2 = (_id("HEOR technical dossier", label) + '<h1 class="head" style="font-size:25px">The validation record, continued</h1>' + v2) if v2 else ""
    sheets += [er._sheet(payload, HEOR_SECTIONS[3], s3, flag), er._sheet(payload, HEOR_SECTIONS[3] + " (continued)", s3b, flag),
               er._sheet(payload, HEOR_SECTIONS[4], s_align, flag), er._sheet(payload, HEOR_SECTIONS[5], s_val, flag)]
    if s_val2:
        sheets.append(er._sheet(payload, HEOR_SECTIONS[5], s_val2, flag))
    sheets += _grade_sheets(payload, label, flag)
    sheets.append(er._sheet(payload, HEOR_SECTIONS[6], s4, flag))
    if len(zeros) > 5:          # a long list of measured nulls takes sheets of its own, 16 to a sheet
        for k in range(0, len(zeros), 16):
            sheets.append(er._sheet(payload, HEOR_SECTIONS[6] + " (continued)", _id("HEOR technical dossier", label)
                                    + ztable(zeros[k:k + 16]), flag))
    return _doc(payload, label, sheets, "HEOR technical dossier")


# ── the genomics partner summary ───────────────────────────────────────────────────────────────────────────────────────────────
def render_genomics_summary(payload, file_label: str = "") -> str:
    m = eo.opportunity_items(payload)
    if not m or not m.get("items"):
        return ""
    label = file_label or payload.metadata.input_label or "genome"
    flag = er._flag(payload)
    items = m["items"]
    def n(*classes):
        return sum(1 for i in items if i["cls"] in classes)
    valued = er._valued(m)
    stats = "".join(f'<div class="ev-stat"><span class="v">{v}</span><span class="k">{_E(k)}</span></div>' for v, k in (
        (len(items), "economic results from this genome's findings"), (len(valued), "with a modeled value"),
        (n(eo.TRUE_ZERO), "valued at zero: the evidence supports no incremental benefit"),
        (n(eo.UNQUANTIFIED, eo.UNRESOLVED), "unquantified or technically unresolved, each with its reason")))
    rows = "".join(
        f'<tr{_ea.row(i["ent"])}><td><b>{_E(V.short_cls(i))}</b>: {_E(i["finding"])}<span class="s">'
        f'{_E(V.clip(V.cap(V.ctx(i).get("intervention") or i.get("decision") or ""), 80))} &middot; <span class="er-badge">{_E(i["badge"])}</span>'
        + (f' &middot; {_E(V.basis_tag(m, i))}' if V.basis_tag(m, i) else "")
        + (f' &middot; {_E(V.not_counted_why(i))}' if V.not_counted_why(i) else "")
        + f'</span>{_gl(i.get("row"), short=True)}</td><td class="n{V.money_cls(i["value"])}">{_ea.anchor(i["ent"], eo._m(i["value"]))}</td></tr>' for i in valued[:4])
    unres = [i for i in items if i["cls"] == eo.UNRESOLVED]
    s1 = (_id("Genomics partner summary", label) + '<h1 class="head" style="font-size:27px">What this genome yielded, from finding to value</h1>'
          + f'<div class="ev-stats">{stats}</div>'
          + f'<div class="ev-fig"><div class="ev-figh"><h3>Findings to evidence class to outcome</h3><span class="no">Figure 1</span></div>'
          f'<div class="ev-flow">{V.flow_svg(m)}</div><p class="ev-cap">Band widths are counts of economic results, not money. Every result '
          'lands in exactly one evidence class.</p></div>'
          + ('<div class="er-h3">The modeled values</div><table class="ev-t"><colgroup><col style="width:80%"><col style="width:20%"></colgroup>'
             f'<thead><tr><th>Value, its decision and its class</th><th style="text-align:right">NMB</th></tr></thead><tbody>{rows}</tbody></table>'
             + (f'<p class="ev-cap">and {len(valued) - 4} more, each in the six-page report.</p>' if len(valued) > 4 else "") if valued else "")
          + ('<div class="er-h3">What better calling would resolve</div><ul class="er-list">' + "".join(
              f'<li><b>{_E(i["finding"])}</b> <span class="s">&mdash; {_E(V.clip(er._clean(V.cap(i["why"])), 150))}</span></li>'
              for i in unres[:3]) + '</ul>' if unres else ""))
    fam = [i for i in items if i["cls"] == eo.FAMILY and i.get("ent") is not None and i.get("value") is not None]
    famh = "".join(f'<div class="er-srow"{_ea.row(i["ent"])}><div class="l"><b>{_E(i["finding"])}</b>'
                   f'<span class="s">{_E(V.clip(V.cap(V.ctx(i).get("intervention") or i.get("decision") or ""), 90))} &middot; '
                   f'<span class="er-badge">{_E(i["badge"])}</span></span></div><div class="r"><span class="v">'
                   f'{_ea.anchor(i["ent"], eo._m(i["value"]))}</span></div></div>' for i in fam)
    s2 = (_id("Genomics partner summary", label) + '<h1 class="head" style="font-size:27px">Carrier, cascade and population information</h1>'
          + '<div class="er-h3">Cascade testing of relatives</div>'
          + (f'<div class="er-card" style="margin-top:4px">{famh}<p class="ev-cap">Accrues to relatives, a different beneficiary; never added '
             'to the person\'s value.</p></div>' if famh else '<p class="er-p">No cascade-testing value is modeled for this genome.</p>')
          + '<div class="er-h3">Carrier findings, for reproductive planning</div>' + V.carrier_html(payload)
          + '<div class="er-h3">Population evidence (published; not this genome\'s value)</div>'
          + (V.population_html(m, cap_n=2, n_chars=None) or '<p class="er-p">No population testing result is stored for this genome.</p>')
          + '<div class="er-note"><b>Research-genome calls.</b> ' + _E(str((m.get("sc") or {}).get("calls_disclaimer") or
              "Genomic calls in this analysis have not been independently confirmed by a clinical laboratory and are not diagnostic results."))
          + ' Every finding would need confirmation by a clinical laboratory before any clinical or reproductive decision.'
          + (f' The standardized age {_E(eo.standardized_age(m.get("sc") or {}))} is stated for this run, not observed.'
             if eo.standardized_age(m.get("sc") or {}) else "") + '</div>')
    tiles = [(len(items), "economic results from this genome's findings"), (len(valued), "with a modeled value"),
             (n(eo.UNQUANTIFIED, eo.UNRESOLVED), "unquantified or technically unresolved, each with its reason")]
    cover = _cover(payload, m, "Genomics partner summary", "What this genome's findings are worth, and what better calling would resolve", tiles,
                   [("From finding to value", "findings to evidence class to outcome, and the modeled values"),
                    ("Carrier, cascade and population information", "relatives, reproductive planning and the published evidence")], label)
    s3 = (_id("Genomics partner summary", label) + '<h1 class="head" style="font-size:27px">What this callset reads, gene by gene</h1>'
          + CH.coverage_html(payload))
    sheets = [er._sheet(payload, COVER, cover, flag), er._sheet(payload, GENOMICS_SECTIONS[0], s1, flag),
              er._sheet(payload, GENOMICS_SECTIONS[1], s2, flag), er._sheet(payload, GENOMICS_SECTIONS[2], s3, flag)]
    return _doc(payload, label, sheets, "genomics partner summary")


# ── the cohort view ────────────────────────────────────────────────────────────────────────────────────────────────────────────
#: the classes in the report's own order, as the count table's columns: (class, column heading, group)
COHORT_COLS = ((eo.PRIMARY, "Primary modeled", "m"), (eo.STANDARDIZED, "Once the decision arises", "m"), (eo.ALTERNATIVE, "Alternative", "m"),
               (eo.FAMILY, "Cascade", "m"), (eo.CONDITIONAL, "Conditional", "m"), (eo.NEGATIVE, "Negative", "m"),
               (eo.TESTING, "Testing strategy", "t"), (eo.TRUE_ZERO, "True zero", "z"), (eo.ESTIMATED, "Estimated", "z"), (eo.UNQUANTIFIED, "Unquantified", "z"),
               (eo.UNRESOLVED, "Technically unresolved", "z"))
#: one hue, light to dark, for counts (a sequential ramp: the darkest step still carries dark ink)
COHORT_RAMP = ((1, "#e3f3ec"), (2, "#c6e7d8"), (4, "#9fd5bd"), (7, "#6dbc9b"), (13, "#3f9f7c"))


def cohort_row(sample: str, payload, research_set: str = "") -> dict:
    """One genome's lead result and class counts, for the cohort view: computed by the same classifier as its own reports."""
    m = eo.opportunity_items(payload) or {"items": [], "headline": None}
    h, sc = m.get("headline"), m.get("sc") or {}
    cls = {}
    for i in m["items"]:
        cls[i["cls"]] = cls.get(i["cls"], 0) + 1
    return {"sample": sample, "set": research_set, "classes": cls, "n_results": len(m["items"]),
            "lead_value": round(float(h["value"]), 2) if h else None, "lead_finding": h["finding"] if h else None,
            "lead_price_year": str(h.get("price_year")) if h else None, "strict_value": sc.get("value"),
            "age": eo.standardized_age(sc),
            "n_modeled_valued": len(er._valued(m)),
            "n_negative": sum(1 for i in m["items"] if (i.get("value") or 0) < 0),
            "primary_not_leading": sorted({eo.no_lead_reason(i) for i in m["items"] if i["cls"] == eo.PRIMARY and i is not h
                                           and i.get("value") is not None and not i.get("headline_ok")}) if not h else []}


def _cohort_sheet(section: str, body: str, n: int, total: int, age) -> str:
    return (f'<section class="sheet"><div class="topbar"></div><div class="mast"><div><div class="eyebrow">GenomeLens economics</div>'
            f'<div class="seclabel">{_E(section)}</div></div><div class="er-flag">Research genomes</div></div>{body}'
            f'<div class="foot"><div>Illustrative model &middot; not clinical or financial advice<div class="state">Values are per genome '
            f'and are never added across genomes. Public research genomes'
            + (f' at a standardized age of {_E(age)}' if age else "") + '; not a representative sample.'
            f'</div></div><div>{n} / {total}</div></div></section>')


def _plural(n: int, one: str, many: str) -> str:
    return f"{n} {one if n == 1 else many}"


def render_cohort_view(rows: list, sources: str = "Harvard Personal Genome Project, Genome in a Bottle, Illumina Platinum") -> str:
    """The research genomes' lead results, never summed: how many lead with a primary modeled value, the spread of those values,
    and each genome's count of results in each evidence class. rows: cohort_row() per genome (rows marked kg are left out)."""
    rows = [r for r in rows if not r.get("kg")]
    N = len(rows)
    ages = sorted({str(r.get("age")) for r in rows if r.get("age")})
    age = ages[0] if len(ages) == 1 else None
    lead = sorted([r for r in rows if r.get("lead_value")], key=lambda r: (-float(r["lead_value"]), r["sample"]))
    mod = [r for r in rows if not r.get("lead_value") and r.get("n_modeled_valued")]
    none = [r for r in rows if not r.get("lead_value") and not r.get("n_modeled_valued")]
    sv = [r for r in rows if r.get("strict_value") is not None and float(r["strict_value"]) > 0]
    sz = [r for r in rows if r.get("strict_value") is not None and float(r["strict_value"]) == 0]
    neg = [r for r in rows if r.get("n_negative")]
    stats = "".join(f'<div class="ev-stat"><span class="v">{v}</span><span class="k">{_E(k)}</span></div>' for v, k in (
        (f"{len(lead)} of {N}", "lead with a primary modeled value"), (f"{len(mod)}", "show modeled values, none eligible to lead"),
        (f"{len(none)}", "carry no modeled value; every finding classed with its reason"),
        (f"{len(neg)}", "include a negative modeled value, shown in its class")))
    # FIGURE 1: each lead value on a log scale, its finding named
    lo, hi = (min(float(r["lead_value"]) for r in lead), max(float(r["lead_value"]) for r in lead)) if lead else (1.0, 10.0)
    a, b = math.log10(max(lo, 1.0)) - 0.15, math.log10(max(hi, 1.0)) + 0.15
    pos = lambda v: (math.log10(max(float(v), 1.0)) - a) / (b - a) * 100
    dots = "".join(f'<div class="cv-row"><div><b>{_E(r["sample"])}</b><span class="f">{_E(V.clip(r.get("lead_finding") or "", 44))}</span></div>'
                   f'<div class="t"><i style="left:{pos(r["lead_value"]):.1f}%"></i></div>'
                   f'<div class="v">{eo._m(r["lead_value"])}</div></div>' for r in lead)
    ticks = [10 ** k for k in range(int(math.floor(a)), int(math.ceil(b)) + 1)]
    axis = ('<div class="cv-row" style="border:none"><div></div><div class="t" style="background:none;height:12px">'
            + "".join(f'<span style="position:absolute;left:{(math.log10(t) - a) / (b - a) * 100:.1f}%;transform:translateX(-50%);'
                      f'font-size:9.5px;color:var(--ink-3)">{V._tick_cost(t)}</span>' for t in ticks if a <= math.log10(t) <= b)
            + '</div><div></div></div>')
    pys = sorted({str(r.get("lead_price_year")) for r in lead if r.get("lead_price_year")})
    unit = f"US dollars, {pys[0]}" if len(pys) == 1 else "US dollars, each model's stated price year"
    # the genomes whose primary modeled results do not lead, and why (the headline rule's own reasons)
    pnl = [r for r in rows if r.get("primary_not_leading")]
    reasons = {}
    for r in pnl:
        for w in r["primary_not_leading"]:
            reasons[w] = reasons.get(w, 0) + 1
    pnl_txt = (f'{_plural(len(pnl), "genome has", "genomes have")} primary modeled results that do not lead: '
               + "; ".join(f'in {_plural(k, "genome", "genomes")} {w}' for w, k in sorted(reasons.items(), key=lambda x: -x[1]))
               + '. They are shown in their class, never headlined.') if pnl else ""
    s1 = (f'<div class="er-id">Cohort view &middot; {N} public research genomes</div>'
          f'<h1 class="head" style="font-size:27px">What {N} public research genomes yield</h1>'
          f'<div class="ev-stats">{stats}</div>'
          '<div class="ev-fig"><div class="ev-figh"><h3>The lead value of each genome that has one</h3><span class="no">Figure 1</span></div>'
          f'<div class="cv-dots">{dots}{axis}</div><p class="ev-cap">Primary modeled net monetary benefit'
          + (f' under the standardized age-{_E(age)} scenario' if age else "")
          + f', per genome, on a logarithmic scale (axis in {_E(unit)}), with the finding it values. Assumption-driven scenario values; '
          'never added across genomes.' + (f' {_E(pnl_txt)}' if pnl_txt else "") + '</p></div>'
          f'<div class="er-strict"><span class="k">The supported calculation at the assumed age'
          + (f' at assumed age {_E(age)}' if age else "") + f'</span>{_plural(len(sv), "genome has", "genomes have")} a supported value '
          f'above zero, {len(sz)} a supported zero (a measured null) and {N - len(sv) - len(sz)} none supported (an empty set, not a '
          'measured zero).</div>'
          f'<div class="er-callout"><b>Not a prevalence estimate.</b> These are {N} public research genomes ({_E(sources)}), analyzed at '
          'one standardized age, from research-grade calls. They are not a sample of any population, so no share here estimates how '
          'often a finding occurs in a plan\'s members or a laboratory\'s patients.</div>')
    # TABLE 1: the count of results in each class, per genome
    present = [(c, lab, g) for c, lab, g in COHORT_COLS if any((r.get("classes") or {}).get(c) for r in rows)]
    shade = lambda k: next((col for lo_, col in reversed(COHORT_RAMP) if k >= lo_), "")
    groups = [("m", "Modeled for this genome"), ("t", "Population"), ("z", "Zero, or no figure")]
    gh = "".join(f'<th colspan="{sum(1 for *_, g in present if g == key)}" class="g">{_E(name)}</th>'
                 for key, name in groups if any(g == key for *_, g in present))
    hh = "".join(f'<th class="c">{_E(lab)}</th>' for _, lab, _g in present)
    body = []
    for r in sorted(rows, key=lambda r: (-(float(r.get("lead_value") or 0)), -(r.get("n_modeled_valued") or 0), r["sample"])):
        cls = r.get("classes") or {}
        cells = "".join(f'<td class="c" style="background:{shade(cls[c])}">{cls[c]}</td>' if cls.get(c) else '<td class="c z">&middot;</td>'
                        for c, _l, _g in present)
        body.append(f'<tr><td class="s">{_E(r["sample"])}</td><td class="v">{eo._m(r["lead_value"]) if r.get("lead_value") else "&mdash;"}</td>'
                    f'{cells}<td class="c t">{sum(cls.values())}</td></tr>')
    key = "".join(f'<span><i style="background:{col}"></i>{lo_}{"+" if j == len(COHORT_RAMP) - 1 else ("" if COHORT_RAMP[j + 1][0] - lo_ == 1 else "–" + str(COHORT_RAMP[j + 1][0] - 1))}</span>'
                  for j, (lo_, col) in enumerate(COHORT_RAMP))
    s2 = (f'<div class="er-id">Cohort view &middot; {N} public research genomes</div>'
          '<h1 class="head" style="font-size:25px">Each genome\'s results, by evidence class</h1>'
          f'<table class="cv-t"><colgroup><col style="width:96px"><col style="width:66px">{"<col>" * len(present)}<col style="width:40px"></colgroup>'
          f'<thead><tr><th rowspan="2" class="s">Genome</th><th rowspan="2" class="v">Lead value</th>{gh}<th rowspan="2" class="c t">All</th></tr>'
          f'<tr>{hh}</tr></thead><tbody>{"".join(body)}</tbody></table>'
          f'<div class="cv-key"><span class="k">Results in the class</span>{key}<span>&middot; none</span></div>'
          '<p class="ev-cap">Table 1. Each row is one genome: how many of its economic results fall in each evidence class (counts, not '
          'money), and its lead value where one leads. Ordered by lead value, then by the number of modeled values. A negative modeled '
          'value is counted in its own class.</p>')
    from report.findings_first import CSS as FF_CSS
    sheets = [_cohort_sheet("Cohort view", s1, 1, 2, age), _cohort_sheet("Cohort view: evidence classes", s2, 2, 2, age)]
    return (f'<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><title>GenomeLens cohort view &mdash; {N} public research '
            f'genomes</title><style>{FF_CSS}{er.CSS}{V.CSS}{CSS}</style></head><body>{"".join(sheets)}</body></html>')
