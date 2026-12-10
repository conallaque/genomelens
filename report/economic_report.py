# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""THE SIX-PAGE ECONOMIC REPORT (project, 2026-10-22: "a six-page presentation-ready report, with the complete model record retained
separately").

    1  Executive economic summary
    2  All genomic findings and classifications
    3  Economic calculations and counterfactuals
    4  Sensitivity analysis and uncertainty
    5  Clinical validity, assumptions and limitations
    6  Evidence provenance and reproducibility

Presentation only, built from the payload by the same classifier as every other economic surface (report.economic_opportunity), so
no format defines a class differently. Every figure is the ledger's, anchored through report.econ_anchor; nothing is computed here
except two display checks: the NMB identity is printed only where its printed terms reproduce the printed value, and the higher
threshold's figure only where the stored total is exactly the headline row. Six is a target, not a cap: a genome with more results
than one sheet holds continues its findings table on a further sheet rather than hiding a row.

The complete model record (economic_analysis.html) keeps everything this report leaves out: the detailed record by category, the
appraisal of the exploratory assumption scenarios with its assumptions log, and the reproductive-risk costs. No figure of an
exploratory scenario appears here."""
from __future__ import annotations

import html
import re

from econ.parameters.params import price_year as _price_year
from econ.parameters.params import price_year_label as _py_label
from econ.parameters.params import value as _param_value
from econ.parameters.params import wtp_text as _wtp_text
from report import econ_anchor as _ea
from report import economic_opportunity as eo
from report.model_grade_line import html_for_result as _gl

_E = eo._esc

SECTIONS = ("Executive economic summary", "All genomic findings and classifications", "Economic calculations and counterfactuals",
            "Sensitivity analysis and uncertainty", "Clinical validity, assumptions and limitations",
            "Evidence provenance and reproducibility")

CSS = """
.er-id{font-size:10px;letter-spacing:.16em;text-transform:uppercase;font-weight:700;color:var(--ink-3);margin:14px 0 0}
.er-flag{font-size:10px;font-weight:800;letter-spacing:.08em;color:#9a3b12;background:#fbe9df;border:1px solid #f1cdb8;
 border-radius:20px;padding:5px 13px;white-space:nowrap;margin-top:4px}
.er-h2{font-size:21px;font-weight:750;color:var(--teal-900);letter-spacing:-.015em;margin:22px 0 0}
.er-h3{font-size:11px;letter-spacing:.13em;text-transform:uppercase;font-weight:800;color:var(--teal-700);margin:15px 0 5px}
.er-p{font-size:12.5px;color:var(--ink-2);line-height:1.6;margin:6px 0 0}
.er-badge{display:inline-block;font-size:8.6px;font-weight:800;letter-spacing:.07em;color:#7a5a0c;background:var(--amber-bg);
 border:1px solid var(--amber-line);border-radius:4px;padding:1px 6px;vertical-align:2px;white-space:normal}
.er-hero{margin-top:12px;border:1px solid var(--mint-line);background:linear-gradient(180deg,#f4faf8 0%,#ffffff 100%);
 border-radius:18px;padding:24px 28px 20px 34px;position:relative}
.er-hero:before{content:"";position:absolute;left:-1px;top:-1px;bottom:-1px;width:8px;background:var(--teal-600);
 border-radius:18px 0 0 18px}
.er-lbl{font-size:12px;letter-spacing:.12em;text-transform:uppercase;font-weight:800;color:var(--ink-2)}
.er-lbl small{font-size:10.5px;letter-spacing:.04em;text-transform:none;font-weight:600;color:var(--ink-3)}
.er-big{font-size:78px;line-height:1;font-weight:800;letter-spacing:-.045em;color:var(--teal-900);margin:10px 0 6px}
.er-big.neg{color:var(--red)}
.er-nohead{font-size:44px;line-height:1.05;font-weight:800;letter-spacing:-.025em;color:var(--teal-900);margin:12px 0 6px}
.er-find{font-size:23px;font-weight:750;color:var(--ink);letter-spacing:-.01em;margin:6px 0 0}
.er-cf{font-size:15.5px;color:var(--ink);line-height:1.5;margin:6px 0 0;max-width:46em}
.er-tiles{display:grid;grid-template-columns:repeat(4,1fr);gap:11px;margin-top:16px}
.er-tile{background:#f1f5f4;border-radius:12px;padding:12px 14px}
.er-tile .v{display:block;font-size:24px;font-weight:800;letter-spacing:-.03em;color:var(--teal-900);line-height:1.15}
.er-tile .k{display:block;font-size:11px;color:var(--ink-2);margin-top:3px}
.er-tile .v.sm{font-size:15px;letter-spacing:-.01em;line-height:1.3}
.er-range{margin-top:13px;font-size:12px;color:var(--ink-2)}
.er-range b{color:var(--ink)}
.er-dims{display:grid;grid-template-columns:1fr 1fr;gap:11px;margin-top:13px}
.er-dims>div{border:1px solid var(--line);border-radius:10px;padding:9px 12px;font-size:12px;color:var(--ink);line-height:1.45;background:#fff}
.er-dims .k{display:block;font-size:9.5px;letter-spacing:.12em;text-transform:uppercase;font-weight:800;color:var(--ink-3);margin-bottom:2px}
.er-card{margin-top:14px;border:1px solid var(--line);border-radius:16px;padding:16px 22px}
.er-card h3{margin:0 0 6px;font-size:17px;font-weight:750;color:var(--teal-900)}
.er-card h3 small{font-size:11.5px;font-weight:600;color:var(--ink-3);margin-left:6px}
.er-srow{display:flex;justify-content:space-between;align-items:baseline;gap:18px;padding:9px 0;border-bottom:1px solid var(--line)}
.er-srow:last-child{border-bottom:none}
.er-srow .l{font-size:14px;color:var(--ink-2);line-height:1.4}
.er-srow .l b{color:var(--ink);font-weight:700}
.er-srow .l .s{display:block;font-size:11px;color:var(--ink-3);margin-top:2px}
.er-srow .r{text-align:right;white-space:nowrap}
.er-srow .r .v{font-size:23px;font-weight:800;letter-spacing:-.025em;color:var(--ink)}
.er-srow .r .v.neg{color:var(--red)}
.er-strict{margin-top:14px;border:1px dashed #9aa9b0;border-radius:12px;padding:11px 16px;font-size:12px;color:var(--ink);line-height:1.55}
.er-strict .k{display:block;font-size:9.5px;letter-spacing:.12em;text-transform:uppercase;font-weight:800;color:var(--ink-3);margin-bottom:2px}
.er-chips{display:flex;flex-wrap:wrap;gap:7px;margin-top:12px}
.er-chip{font-size:11.5px;background:#fff;border:1px solid var(--mint-line);border-radius:20px;padding:4px 11px;color:var(--ink-2)}
.er-chip b{color:var(--teal-900);font-weight:800;margin-right:3px}
.er-chip.zero{border-style:dashed}
.er-note{margin-top:14px;font-size:11.5px;color:var(--ink-2);line-height:1.6;border-top:1px solid var(--line);padding-top:10px}
table.er-t{width:100%;border-collapse:collapse;table-layout:fixed;margin-top:8px;font-size:12px}
table.er-t th{font-size:9.5px;letter-spacing:.1em;text-transform:uppercase;color:var(--ink-3);text-align:left;font-weight:800;
 padding:0 8px 6px;border-bottom:1.5px solid var(--teal-900)}
table.er-t td{padding:7px 8px;border-bottom:1px solid var(--line);vertical-align:top;line-height:1.4;overflow-wrap:break-word}
table.er-t tr.cls td{background:#f1f5f4;padding:6px 8px 5px;border-bottom:none}
table.er-t tr.cls td b{font-size:10.5px;letter-spacing:.1em;text-transform:uppercase;color:var(--teal-700)}
table.er-t tr.cls td span{font-size:11px;color:var(--ink-3);margin-left:6px}
table.er-t td.n{text-align:right;font-weight:800;color:var(--ink);font-variant-numeric:tabular-nums}
table.er-t td.n .u{display:block;font-weight:500;font-size:10px;color:var(--ink-3)}
table.er-t td.n.na{font-weight:600;color:var(--ink-3);font-style:italic}
table.er-t td.n.neg{color:var(--red)}
table.er-t .dec{display:block;font-size:11px;color:var(--ink-2);margin-top:2px}
table.er-t .why{display:block;font-size:11px;color:var(--ink-2);margin-top:3px}
.er-cfgrid{display:grid;grid-template-columns:1fr 1fr;gap:12px;margin-top:10px}
.er-cfbox{border-radius:12px;padding:12px 15px;font-size:13.5px;line-height:1.5}
.er-cfbox .k{display:block;font-size:9.5px;letter-spacing:.12em;text-transform:uppercase;font-weight:800;margin-bottom:3px}
.er-cfbox.without{background:#f4f5f6;color:var(--ink)}
.er-cfbox.without .k{color:var(--ink-3)}
.er-cfbox.with{background:#eaf6f2;color:var(--ink)}
.er-cfbox.with .k{color:var(--teal-700)}
.er-eq{display:flex;align-items:stretch;gap:8px;margin-top:14px}
.er-eq .t{flex:1;border:1px solid var(--mint-line);border-radius:12px;padding:10px 12px;text-align:center;background:#fff}
.er-eq .t .v{display:block;font-size:22px;font-weight:800;letter-spacing:-.025em;color:var(--teal-900)}
.er-eq .t .k{display:block;font-size:10.5px;color:var(--ink-2);margin-top:2px}
.er-eq .t.res{background:var(--teal-900);border-color:var(--teal-900)}
.er-eq .t.res .v,.er-eq .t.res .k{color:#fff}
.er-eq .op{flex:0 0 auto;align-self:center;font-size:24px;font-weight:300;color:var(--ink-3)}
.er-kv{display:grid;grid-template-columns:148px 1fr;gap:5px 14px;margin-top:12px;font-size:12px;line-height:1.5}
.er-kv .k{color:var(--ink-3);font-weight:700;font-size:10px;letter-spacing:.09em;text-transform:uppercase;padding-top:2px}
.er-kv .v{color:var(--ink)}
.er-mini{border:1px solid var(--line);border-radius:12px;padding:10px 14px;margin-top:9px}
.er-mini .t{font-size:13px;font-weight:750;color:var(--ink)}
.er-mini .t .v{float:right;font-size:17px;font-weight:800;letter-spacing:-.02em}
.er-mini .t .v.neg{color:var(--red)}
.er-mini .s{font-size:11.5px;color:var(--ink-2);margin-top:3px;line-height:1.5}
.er-dist{margin-top:12px;border:1px solid var(--line);border-radius:16px;padding:18px 26px 16px}
.er-dist h3{margin:0;font-size:17px;font-weight:750;color:var(--teal-900)}
.er-axis{position:relative;height:108px;margin:10px 4px 0}
.er-axis .line{position:absolute;left:0;right:0;top:54px;height:3px;background:#b9c2c6;border-radius:2px}
.er-axis .band{position:absolute;top:42px;height:27px;background:#cfe7e2;border-radius:7px}
.er-axis .tick{position:absolute;top:36px;width:3px;height:39px;background:var(--teal-600);margin-left:-1.5px}
.er-axis .pt{position:absolute;top:28px;width:4px;height:55px;background:var(--teal-700);margin-left:-2px}
.er-axis .dot{position:absolute;top:47px;width:17px;height:17px;border-radius:50%;background:var(--teal-700);margin-left:-8.5px}
.er-axis .lab{position:absolute;transform:translateX(-50%);white-space:nowrap;font-size:13px;color:var(--ink)}
.er-axis .lab.top{top:6px}
.er-axis .lab.val{top:82px;font-weight:800;font-size:15px}
.er-axis .lab.bot{top:82px;font-size:11px;color:var(--ink-2)}
.er-cap{font-size:11.5px;color:var(--ink-2);line-height:1.55;margin:12px 0 0}
.er-bars{margin-top:10px}
.er-bar{display:grid;grid-template-columns:31% 1fr 120px;gap:12px;align-items:center;padding:6px 0}
.er-bar .l{font-size:12px;color:var(--ink);line-height:1.35}
.er-bar .l .s{display:block;font-size:10.5px;color:var(--ink-3)}
.er-bar .track{height:15px;background:#eef2f2;border-radius:8px;position:relative;overflow:hidden}
.er-bar .fill{position:absolute;left:0;top:0;bottom:0;background:#9fc9bf;border-radius:8px}
.er-bar .fill.p{background:var(--teal-700)}
.er-bar .v{text-align:right;font-size:15px;font-weight:800;color:var(--ink);white-space:nowrap}
.er-list{margin:6px 0 0;padding-left:18px;font-size:12px;line-height:1.55;color:var(--ink)}
.er-list li{margin:0 0 4px}
.er-list li .s{color:var(--ink-2)}
.er-check{list-style:none;padding-left:0}
.er-check li{padding-left:24px;position:relative}
.er-check li:before{content:"\\2713";position:absolute;left:2px;top:0;color:var(--teal-600);font-weight:800}
.er-two{display:grid;grid-template-columns:1fr 1fr;gap:16px}
.er-callout{margin-top:12px;border-radius:12px;background:#fdf6e9;border:1px solid var(--amber-line);padding:11px 15px;font-size:12px;
 color:var(--ink);line-height:1.55}
.er-callout b{color:#7a5a0c}
.er-nftitle{font-size:15px;font-weight:750;color:var(--teal-900);margin:20px 0 4px}
.er-nfh{background:#f1f5f4;padding:6px 8px 5px;margin-top:8px}
.er-nfh b{font-size:10.5px;letter-spacing:.1em;text-transform:uppercase;color:var(--teal-700)}
.er-nfh span{font-size:11px;color:var(--ink-3);margin-left:6px}
.er-nfg{display:grid;grid-template-columns:1fr 1fr;gap:0 18px}
.er-nfi{font-size:11.5px;line-height:1.45;padding:4px 2px 3px;border-bottom:1px solid var(--line);color:var(--ink)}
.er-nfi span{color:var(--ink-2)}
"""


# ── small helpers ───────────────────────────────────────────────────────────────────────────────────────────────────────────────
def _cap(s) -> str:
    s = str(s or "").strip()
    return s[:1].upper() + s[1:]


def _num(money: str):
    """The value a printed money string shows, or None for anything else ("$40,160" -> 40160.0)."""
    m = re.fullmatch(r"(-?)\$(\d[\d,]*(?:\.\d+)?)", html.unescape(re.sub(r"<[^>]+>", "", str(money or ""))).strip())
    return None if not m else (-1 if m.group(1) else 1) * float(m.group(2).replace(",", ""))


def _identity(h: dict):
    """The QALY change printed at the precision that makes "QALYs x $100,000 - cost" reproduce the printed value, or None: the
    identity is printed only where its printed terms reproduce the printed figure (never for a person-perspective value, whose
    insurer cost is not netted, nor for an uncounted or unreported cost)."""
    if not h or eo._person(h) or h.get("dq") is None or h.get("dc") is None or not h.get("dc_counted", True) or h.get("value") is None:
        return None
    pv, pc = _num(eo._m(h["value"])), _num(eo._m(h["dc"]))
    if pv is None or pc is None:
        return None
    tol = 0.005 if abs(pv) < 10 else 0.5
    for k in range(4, 9):
        q = round(float(h["dq"]), k)
        if abs(q * _param_value("wtp_per_qaly") - pc - pv) <= tol + 1e-9:
            return f"{q:+.{k}f}"
    return None


def _genome_id(label: str) -> str:
    return re.split(r"[._]", str(label or ""))[0] or "genome"


def _sources_text(it: dict) -> str:
    return ", ".join(it.get("sources") or ())


def _study(m: dict, it: dict) -> str:
    """The model's study, "Guzauskas 2022 (PMID 35227606)", from its decision record's own note; the citation alone otherwise."""
    note = str(_decision_record(m, it).get("note") or "")
    mm = re.match(r"\s*([A-Z][A-Za-z'\-]+(?: (?:et al\.?|and [A-Z][A-Za-z'\-]+))? (?:19|20)\d\d)\b", note)
    src = _sources_text(it)
    if not mm and str(_decision_record(m, it).get("model_basis") or "") == "HYPOTHETICAL":
        # a model built here is named as one (second reading, 2026-10-23: its sources, printed alone, read as the sources' own result)
        from report import economic_views as _V
        return f"GenomeLens model, built here from {_V.named_sources(src)}" if src else "GenomeLens model, built here"
    return (f"{mm.group(1)} ({src})" if src else mm.group(1)) if mm else (src or it.get("finding") or "")


def _decision_record(m: dict, it: dict) -> dict:
    """The modeled-total decision (or alternative) record a ledger row was built from; {} when none."""
    return eo.decision_record(m, it)


def _ctx(it: dict) -> dict:
    return ((it.get("row") or {}).get("context") or {}) if isinstance(it.get("row"), dict) else {}


def _valued(m: dict) -> list:
    """Every result with a figure, in the classifier's order: the modeled values a reader can compare (true zeros and testing-strategy
    averages are listed on page 2 with their class)."""
    return [i for i in m["items"] if i.get("ent") is not None and i.get("value") is not None and i["cls"] != eo.TRUE_ZERO]


def _short_cls(it: dict) -> str:
    return {eo.PRIMARY: "Primary modeled", eo.STANDARDIZED: "Once the decision arises", eo.ALTERNATIVE: "Alternative model",
            eo.FAMILY: "Cascade testing (relatives)", eo.CONDITIONAL: "Conditional", eo.NEGATIVE: "Negative",
            eo.TESTING: "Testing strategy (population)", eo.TRUE_ZERO: "True zero"}.get(it["cls"], _cap(it["cls"].lower()))


_PAGE_REFS = ((" (page 4)", ""), ("; its figures are on page 4", ""), ("; its figures are under Population testing strategy", ""),
              (" on pages 2 and 4", " on page 2"),
              (" Its assumptions are listed under Economic methodology.", " Its assumptions are under Clinical validity, assumptions and limitations."),
              (" Its assumptions are listed on page 3.", " Its assumptions are under Clinical validity, assumptions and limitations."))


def _clean(t: str) -> str:
    """The economic analysis's own page references, which point elsewhere in this report."""
    for a, b in _PAGE_REFS:
        t = t.replace(a, b)
    return t


def _money_cls(v) -> str:
    return " neg" if v is not None and float(v) < 0 else ""


def _sheet(p, section: str, body: str, flag: str) -> str:
    from report.findings_first import _foot
    return (f'<section class="sheet"><div class="topbar"></div>'
            f'<div class="mast"><div><div class="eyebrow">GenomeLens economics</div><div class="seclabel">{_E(section)}</div></div>'
            f'{flag}</div>{body}{_foot(p, 0, 0)}</section>')


def _flag(p) -> str:
    if p.metadata.is_synthetic:
        return '<div class="er-flag">Synthetic input</div>'
    return '<div class="er-flag">Research scenario</div>'


def _counts_line(m: dict) -> str:
    """What the genome's results contain, counted by class; the negatives and the unquantified and unresolved stated even when there
    are none (project, 2026-10-22: nothing concealed)."""
    items = m["items"]
    def n(*classes) -> int:
        return sum(1 for i in items if i["cls"] in classes)
    neg = sum(1 for i in items if (i.get("value") or 0) < 0)
    chips = [(len(items), "economic result assessed", "economic results assessed"),
             (len(_valued(m)), "modeled value", "modeled values"),
             (n(eo.TESTING), "population testing average", "population testing averages"),
             (n(eo.TRUE_ZERO), "true zero", "true zeros"),
             (neg, "negative", "negative"),
             (n(eo.ESTIMATED), "estimated, in no total", "estimated, in no total"),
             (n(eo.UNQUANTIFIED), "unquantified", "unquantified"),
             (n(eo.UNRESOLVED), "technically unresolved", "technically unresolved")]
    return ('<div class="er-chips">' + "".join(
        f'<span class="er-chip{" zero" if not v else ""}"><b>{v}</b>{_E(one if v == 1 else many)}</span>'
        for v, one, many in chips) + '</div>')


def _strict_line(m: dict) -> str:
    """THE STRICT TEST, RECONCILED WITH THE HEADLINE (reviewer, 2026-10-22: "page 1 reports $40,160 while page 10 says no value is
    supported at the assumed age"): one value is modeled on stated assumptions, the other is the stricter evidence-supported test."""
    sc = m.get("sc") or {}
    if not sc:
        return ""
    age = eo.standardized_age(sc)
    at = f" at assumed age {age}" if age else ""
    h = m["headline"]
    if sc.get("value") is None:
        why = str(sc.get("none_supported_reason") or "no decision has every model input sourced").strip().rstrip(".")
        body = (f'<b>None supported</b> &mdash; {_E(_cap(why))}'
                + ('.' if "empty set" in why else ': an empty set, not a measured zero.'))
    else:
        ent = (m.get("ments") or {}).get("d:SCENARIO_AT_STATED_AGE")
        if ent is None:
            return ""
        from report.renderers import economic_category_badge
        v = float(sc.get("value") or 0)
        # NOT THE ENGINE'S LABEL (reviewer, 2026-10-22): sc.label reads "Modeled net monetary benefit at assumed age", the phrase a
        # reader took for a second NMB contradicting the headline; this is the fully sourced calculation, a standardized scenario
        body = (f'<span{_ea.row(ent)}>The fully sourced calculation: <b>{_ea.anchor(ent, eo._m(v))}</b> '
                f'<span class="er-badge">{_E(economic_category_badge(ent))}</span></span>'
                + (' (a measured null: the fully sourced decisions show no measured effect on health, and no cost of acting is charged)' if not v else '')
                + ('; a standardized scenario, because its inputs are sourced but its age is assumed.' if v else
                   '; a measured null does not depend on the assumed age.'))
    tie = (" It is a stricter test than the modeled value above, which rests on stated assumptions; the two are never added."
           if h else " It is a stricter test than any modeled value in this genome; the two are never added.")
    # the criterion is stated once: a "none supported" box already says that no decision has every input sourced (third review, 2026-10-24)
    crit = "" if sc.get("value") is None else f" Only decisions whose every model input is sourced{_E(at)} qualify."
    # THE SAME VALUE AS THE HEADLINE IS NOT A STRICTER TEST OF ANOTHER VALUE (third review, 2026-10-24: at the source's age the published value is both
    # the headline and the supported calculation, and "a stricter test than the modeled value above" read as a second, different number)
    if (h and sc.get("value") is not None and float(sc.get("value") or 0) and h.get("value") is not None
            and abs(float(sc["value"]) - float(h["value"])) < 0.5):
        return (f'<div class="er-strict"><span class="k">Supported calculation{_E(at)}</span>{body.split("; a standardized scenario")[0]}'
                f' &mdash; the same value as the headline: every model input of its decision is sourced except the stated age, so it is not a '
                f'second value and nothing is added to it.</div>')
    return (f'<div class="er-strict"><span class="k">Supported calculation{_E(at)}</span>{body}'
            f'{crit}{_E(tie)}</div>')


def _scenario_rows(m: dict, exclude=None, cap: int = 3) -> tuple[str, int]:
    rows = []
    vals = [i for i in _valued(m) if i is not exclude and i["cls"] != eo.TESTING]
    for i in vals[:cap]:
        sub = " · ".join(x for x in (_cap(i.get("decision") or ""), _E(i.get("unit") or "")) if x)
        from report import economic_views as _V
        rows.append(f'<div class="er-srow"{_ea.row(i["ent"])}><div class="l"><b>{_E(_short_cls(i))}</b>: {_E(i["finding"])}'
                    f'<span class="s">{_E(sub)}{" · " if sub else ""}<span class="er-badge">{_E(i["badge"])}</span>'
                    + (f' &middot; {_E(_V.not_counted_why(i))}' if _V.not_counted_why(i) else "")
                    + (f' {_E(eo.ROLE_ABSENT_NOTE)}' if i.get("role_absent") else '')
                    + f'</span></div><div class="r"><span class="v{_money_cls(i["value"])}">{_ea.anchor(i["ent"], eo._m(i["value"]))}'
                    f'</span></div></div>')
    return "".join(rows), max(0, len(vals) - cap)


# ── page 1 ─────────────────────────────────────────────────────────────────────────────────────────────────────────────────────
def _page1(p, m: dict, label: str) -> str:
    h, sc = m["headline"], m.get("sc") or {}
    age = eo.standardized_age(sc)
    idline = f'<div class="er-id">Individual genomic economic analysis &middot; {_E(_genome_id(label))}</div>'
    if h:
        lbl = ("Primary modeled net monetary benefit" if h["cls"] == eo.PRIMARY else
               "Modeled net monetary benefit once the decision arises")
        if eo._person(h):
            lbl = "Primary modeled value to the person (the insurer's cost not netted)"
        ctx = _ctx(h)
        interv = ctx.get("intervention") or h.get("decision") or ""
        comp = h.get("comparator") or ""
        cf = (f'{_E(_cap(interv))} versus {_E(comp)}.' if interv and comp else _E(_cap(interv)) + "." if interv else "")
        from report import economic_views as _V
        sec = _V.secondary_comparison(m, h)
        if sec and cf:
            cf = '<b>Primary decision-relevant comparison:</b> ' + cf
        dq = eo._dq_txt(h["dq"]).replace(" QALYs", "")
        hz = str(h.get("horizon") or "not stated")
        # "lifetime, to 80" is a horizon cut at 80 and says so; a windowed "lifetime (the next 10 years and ...)" stays "Lifetime" (its windows are on the card)
        hz_v = _cap(hz) if re.match(r"lifetime,\s*to\s*\d+", hz.lower()) else "Lifetime" if hz.lower().startswith("lifetime") else _cap(hz)
        tiles = ("".join(f'<div class="er-tile"><span class="v{" sm" if len(re.sub("<[^>]+>", "", v)) > 12 else ""}">{v}</span>'
                         f'<span class="k">{_E(k)}</span></div>' for v, k in (
            (_E(dq), "QALYs gained"), (eo._dc_html(h), "Incremental cost" if not eo._person(h) else "Cost terms"),
            (_wtp_text(), "Per QALY threshold"), (_E(hz_v), "Model horizon"))))
        rng = ""
        if h.get("p5") is not None and h.get("p95") is not None and eo._m(h["p5"]) != eo._m(h["p95"]):
            rng = (f'<div class="er-range">5th to 95th percentile of the model draws (parameter uncertainty only): <b>'
                   f'{_ea.anchor(h["ent"], eo._m(h["p5"]), component="PSA_P05")}</b> to <b>'
                   f'{_ea.anchor(h["ent"], eo._m(h["p95"]), component="PSA_P95")}</b> (see Sensitivity analysis)</div>')
        model, donor = eo.evidence_dimensions(h, sc)
        hero = (f'<div class="er-hero"{_ea.row(h["ent"])}>'
                f'<div class="er-lbl">{_E(lbl)}' + (f' <small>&middot; under the standardized age-{_E(age)} scenario</small>' if age else "")
                + f' <span class="er-badge">{_E(h["badge"])}</span></div>'
                f'<div class="er-big{_money_cls(h["value"])}">{_ea.anchor(h["ent"], eo._m(h["value"]))}</div>'
                f'<div class="er-find">{_E(h["finding"])}'
                + (f' ({_E(h["genes"])})' if h.get("genes") and h["genes"] not in h["finding"] else "") + '</div>'
                + (f'<div class="er-cf">{cf}</div>' if cf else "")
                + (f'<div class="er-cf" style="font-size:12.5px;color:var(--ink-2)">'
                   f'{_E(_V.basis_short(m, h) + ("; its comparator is assumed" if _V.comparator_assumption(m, h) else "") + ".")}</div>'
                   if _V.basis_short(m, h) else "")
                + (f'<div class="er-cf" style="font-size:12.5px;color:var(--ink-2)">{_E(_cap(h["unit"]))}.</div>'
                   if h["cls"] == eo.STANDARDIZED and h.get("unit") else "")
                # THE WINDOWS OF ONE DECISION: a lifetime value is its two windows, each its own ledger row, shown as its parts
                + ((f'<div class="er-cf" style="font-size:12.5px;color:var(--ink-2)">Lifetime value = '
                    + " + ".join(f'<span{_ea.row(w[2])}>{_ea.anchor(w[2], eo._m(w[1]))} ({_E(w[0])}) '
                                 f'<span class="er-badge">{_E(w[3])}</span></span>' for w in h["windows"])
                    + ': the two windows of one decision, each counted once.</div>') if h.get("windows") else "")
                + (f'<div class="er-cf" style="font-size:12.5px;color:#8a4b00;font-weight:700">{_E(eo.LOW_CONF_TEXT)}</div>'
                   if h.get("low_conf") else "")
                + f'<div class="er-tiles">{tiles}</div>{rng}'
                f'<div class="er-dims"><div><span class="k">Model evidence</span>{_E(_cap(model))}</div>'
                f'<div><span class="k">Donor applicability</span>{_E(_cap(donor))}</div></div></div>')
        rows, more = _scenario_rows(m, exclude=h, cap=2 if h.get("windows") else 3)
        others = (f'<div class="er-card"><h3>Other economic scenarios<small>shown separately, never added</small></h3>{rows}'
                  + (f'<div class="er-note" style="border:none;margin-top:4px;padding-top:0">{more} further modeled '
                     f'value{"s are" if more > 1 else " is"} on page 2, each with its class.</div>' if more else "")
                  + '</div>') if rows else ""
    else:
        vals = _valued(m)
        why = sorted({eo.no_lead_reason(i) for i in vals})
        lead = ("No modeled value is eligible to lead this report: " + "; ".join(why) + ". Each is shown above in its own class."
                if vals else
                "GenomeLens assessed every finding with an economic pathway. None carries a modeled value; each is classed with its "
                "reason on page 2, and none is zero by default.")
        hero = (f'<div class="er-hero"><div class="er-lbl">Primary modeled net monetary benefit'
                + (f' <small>&middot; standardized age-{_E(age)} scenario</small>' if age else "") + '</div>'
                f'<div class="er-nohead">No headline value</div>'
                f'<div class="er-cf">{_E(lead)}</div></div>')
        rows, more = _scenario_rows(m)
        # OTHER MODELED VALUES COME FIRST (project, 2026-11-08: "Other modeled values" must always come before "no headline value" in the
        # program's results for every run): the card leads the page, above the no-headline statement, and says so when it is empty
        others = ('<div class="er-card"><h3>Other modeled values<small>shown separately, never added</small></h3>'
                  + (rows or f'<div class="er-note" style="border:none;margin-top:0;padding-top:0">{_E(eo.NO_OTHER_VALUES)}</div>')
                  + (f'<div class="er-note" style="border:none;margin-top:4px;padding-top:0">{more} further modeled '
                     f'value{"s are" if more > 1 else " is"} on page 2.</div>' if more else "") + '</div>')
    ab = (_decision_record(m, h).get("age_basis") or {}) if h else {}
    age_note = ""
    if h and ab.get("class") == "TRANSFERRED" and ab.get("source_age") is not None:
        age_note = (f" The primary estimate carries the source's result for identification at {float(ab['source_age']):g}, "
                    f"unchanged: it is not recalculated for {_E(age or ab.get('assumed_age'))}.")
    foot = (f'<div class="er-note"><b>Values are not additive.</b>'
            + (f" Assumed age {_E(age)}, not observed." if age else "") + age_note
            + (" A published schedule comparison among known carriers is the secondary comparison, on page 3." if h and sec else "")
            + ' Research-genome calls, not clinically confirmed or diagnostic. Exploratory assumption scenarios are in the complete '
            'model record, not in this report.</div>')
    body = (idline + (hero + others if h else others + hero) + _strict_line(m) + _counts_line(m) + foot)   # no headline: the values first
    return body


# ── page 2 ─────────────────────────────────────────────────────────────────────────────────────────────────────────────────────
_COLS = (44, 15, 41)          # finding & decision | modeled NMB | classification & key limitation (percent of 836px)
_COL_PX = tuple(int(c / 100 * 836) - 16 for c in _COLS)


def _row_html(it: dict) -> str:
    cell = _clean(eo._value_cell(it))
    na = it.get("value") is None or it.get("ent") is None
    wins = it.get("windows") or ()
    rowattr = _ea.row(it["ent"], *(w[2] for w in wins)) if it.get("ent") is not None else ""
    cls = (_E(_short_cls(it)) + (f' <span class="er-badge">{_E(it["badge"])}</span>' if it.get("badge") else "")
           + (f' <i>{_E(eo.ROLE_ABSENT_NOTE)}</i>' if it.get("role_absent") else ""))
    return (f'<tr{rowattr}><td><b>{_E(it["finding"])}</b>'
            + (f'<span class="dec">{_E(_cap(it.get("decision") or ""))}</span>' if it.get("decision") else "")
            + _gl(it.get("row"), short=True)
            # A LIFETIME VALUE SHOWS ITS PARTS: each window is its own ledger row and is printed here, each counted once
            + (('<span class="dec">Its two windows: ' + " + ".join(
                f'{_ea.anchor(w[2], eo._m(w[1]))} ({_E(w[0])})' for w in wins) + ', each counted once.</span>') if wins else "")
            + f'</td><td class="n{" na" if na else _money_cls(it.get("value"))}">{cell}</td>'
            f'<td>{cls}<span class="why">{_E(_clean(_cap(it["why"])))}</span></td></tr>')


def _est_h(it: dict) -> int:
    """Rendered height of a row (12px text on ~16.8px lines, 11px sub-lines on ~15.4px), ~6.3px a character (capitals 8px)."""
    a = _lines(it["finding"], _COL_PX[0], 6.6) * 16.8 + _lines(_cap(it.get("decision") or ""), _COL_PX[0], 5.8) * 15.4
    if it.get("windows"):
        a += _lines("Its two windows: " + " + ".join(f"$00,000 ({w[0]})" for w in it["windows"]) + ", each counted once.",
                    _COL_PX[0], 5.8) * 15.4
    a += _lines(str(((it.get("row") or {}).get("context") or {}).get("model_grade_short") or ""), _COL_PX[0], 5.8) * 15.4
    b = 16.8 + (15.4 if it.get("unit") else 0)
    c = (_lines(_short_cls(it), _COL_PX[2], 6.6) + _lines(it.get("badge") or "", _COL_PX[2], 7.0)) * 16.8 \
        + _lines(_clean(_cap(it["why"])), _COL_PX[2], 5.8) * 15.4
    return int(max(a, b, c)) + 16


def _display_rows(its: list) -> list:
    """(html, estimated px) for one class's results, two kinds of repetition grouped so the table stays a one-sheet summary while
    naming every finding: (1) more than three alternative strategies for one decision become one row with the stored range, lowest
    to highest; (2) findings without a figure that share one reason become one row naming each. Everything is in the record."""
    out, used = [], set()
    by_dec = {}
    for it in its:
        if it["cls"] == eo.ALTERNATIVE and it.get("ent") is not None and it.get("value") is not None and it.get("decision_key"):
            by_dec.setdefault(it["decision_key"], []).append(it)
    by_why = {}
    for it in its:
        if it.get("ent") is None or it.get("value") is None:
            by_why.setdefault((it["cls"], _clean(_cap(it["why"]))), []).append(it)
    for it in its:
        if id(it) in used:
            continue
        grp = by_dec.get(it.get("decision_key")) if it["cls"] == eo.ALTERNATIVE else None
        if grp and len(grp) > 3:
            lo = min(grp, key=lambda x: float(x["value"]))
            hi = max(grp, key=lambda x: float(x["value"]))
            badges = sorted({lo["badge"], hi["badge"]} - {""})
            h_ = (f'<tr{_ea.row(lo["ent"], hi["ent"])} data-er-h="0"><td><b>{_E(it["finding"])}</b><span class="dec">{len(grp)} '
                  f'alternative strategies for one decision</span></td><td class="n{_money_cls(hi["value"])}">'
                  f'{_ea.anchor(lo["ent"], eo._m(lo["value"]))}'
                  f'<span class="u">to</span>{_ea.anchor(hi["ent"], eo._m(hi["value"]))}</td><td>Alternative model '
                  + " ".join(f'<span class="er-badge">{_E(b)}</span>' for b in badges)
                  + '<span class="why">Competing strategies for the same decision, lowest to highest; never added to the primary '
                    'value. Each is listed with its terms in the complete model record.</span></td></tr>')
            used.update(id(x) for x in grp)
            out.append((h_, 92))
            continue
        same = by_why.get((it["cls"], _clean(_cap(it["why"])))) if (it.get("ent") is None or it.get("value") is None) else None
        if same and len(same) > 1:
            names = "; ".join(f'<b>{_E(x["finding"])}</b>' for x in same)
            decs = sorted({_cap(x.get("decision") or "") for x in same} - {""})
            h_ = (f'<tr data-er-h="0"><td>{names}'
                  + (f'<span class="dec">{_E("; ".join(decs))}</span>' if decs else "")
                  + f'</td><td class="n na">{_clean(eo._value_cell(it))}</td><td>{_E(_short_cls(it))}'
                  f'<span class="why">{_E(_clean(_cap(it["why"])))}</span></td></tr>')
            used.update(id(x) for x in same)
            out.append((h_, _est_group(same, it)))
            continue
        used.add(id(it))
        out.append((_row_html(it), _est_h(it)))
    return out


def _lines(t, w, px=6.3) -> int:
    t = html.unescape(re.sub(r"<[^>]+>", "", str(t or ""))).strip()
    return -(-int(sum(8.0 if c.isupper() else px for c in t)) // w) if t else 0


def _est_group(same: list, it: dict) -> int:
    names = "; ".join(x["finding"] for x in same)
    decs = "; ".join(sorted({_cap(x.get("decision") or "") for x in same} - {""}))
    a = _lines(names, _COL_PX[0], 6.6) * 16.8 + _lines(decs, _COL_PX[0], 5.8) * 15.4
    c = _lines(_short_cls(it), _COL_PX[2], 6.6) * 16.8 + _lines(_clean(_cap(it["why"])), _COL_PX[2], 5.8) * 15.4
    return int(max(a, c, 16.8)) + 16


_HMAP = {eo.PRIMARY: "Primary modeled", eo.STANDARDIZED: "Once the decision arises", eo.ALTERNATIVE: "Alternative modeled",
         eo.FAMILY: "Family / cascade-testing", eo.TESTING: "Population / testing strategy", eo.CONDITIONAL: "Conditional",
         eo.NEGATIVE: "Negative", eo.TRUE_ZERO: "True zero", eo.ESTIMATED: "Estimated, in no total", eo.UNQUANTIFIED: "Unquantified", eo.UNRESOLVED: "Technically unresolved"}
_NF_W = 409                    # px of one column of the two-column list of results without a figure


def _nofig_groups(m: dict) -> list:
    """(class, [(html, est px)]) for the results that carry no figure, two per row: each names its finding(s) and its reason in one
    line; findings sharing one reason are one entry. Their full reasons are in the complete model record."""
    out = []
    for c in eo.CLASS_ORDER:
        its = [i for i in m["items"] if i["cls"] == c and (i.get("ent") is None or i.get("value") is None)]
        if not its:
            continue
        seen, entries = {}, []
        for it in its:
            k = _clean(_cap(it["why"]))
            seen.setdefault(k, []).append(it)
        for why, grp in seen.items():
            names = "; ".join(x["finding"] for x in grp)
            reason = eo._short(why, 96)
            t = f"{names} \u2014 {reason}"
            h = max(1, _lines(t, _NF_W, 6.0)) * 16.7 + 8
            entries.append((f'<div class="er-nfi"><b>{_E(names)}</b> <span>&mdash; {_E(reason)}</span></div>', h))
        out.append((c, entries))
    return out


def _page2_sheets(p, m: dict, flag: str) -> list:
    meaning = dict(eo.HIERARCHY)
    head = ('<table class="er-t"><colgroup>' + "".join(f'<col style="width:{w}%">' for w in _COLS) + '</colgroup>'
            '<thead><tr><th>Finding (research-genome call) and decision</th><th style="text-align:right">Modeled NMB</th>'
            '<th>Evidence classification and key limitation</th></tr></thead><tbody>')
    intro = ('<h1 class="head" style="font-size:26px">Every result, in its evidence class</h1>'
             '<p class="intro">Every economic result of this genome, grouped by class and ranked within it. Values in different classes '
             'are never added. Unknown, unquantified and technically unresolved are never $0. Every finding is a research-genome call, '
             'not clinically confirmed.</p>')
    # blocks in reading order: ("row", html, px) for the table of results with a figure, ("nf", html, px) for the list without one
    blocks = []
    for c in eo.CLASS_ORDER:
        its = [i for i in m["items"] if i["cls"] == c and i.get("ent") is not None and i.get("value") is not None]
        if not its:
            continue
        blocks.append(("row", f'<tr class="cls" data-er-h="30"><td colspan="3"><b>{_E(_HMAP.get(c, c))}</b><span>{len(its)} &middot; '
                              f'{_E(meaning.get(_HMAP.get(c, ""), ""))}</span></td></tr>', 30, c))
        for rh_html, rh in _display_rows(its):
            rh_html = (rh_html.replace(' data-er-h="0"', f' data-er-h="{rh}"', 1) if ' data-er-h="0"' in rh_html
                       else rh_html.replace("<tr", f'<tr data-er-h="{rh}"', 1))
            blocks.append(("row", rh_html, rh, c))
    groups = _nofig_groups(m)
    if groups:
        blocks.append(("nfhead", '<div class="er-nftitle">Results without a figure, each with its reason</div>', 40, None))
    for c, entries in groups:
        n = sum(1 for i in m["items"] if i["cls"] == c and (i.get("ent") is None or i.get("value") is None))
        blocks.append(("nfh", f'<div class="er-nfh"><b>{_E(_HMAP.get(c, c))}</b><span>{n} &middot; '
                              f'{_E(meaning.get(_HMAP.get(c, ""), ""))}</span></div>', 30, c))
        for k in range(0, len(entries), 2):
            pair = entries[k:k + 2]
            blocks.append(("nf", "".join(h for h, _ in pair) + ("" if len(pair) == 2 else '<div></div>'),
                           int(max(px for _, px in pair)), c))
    sheets, cur, used, first = [], [], 0, True
    last_hdr = {}                    # (table or list, class) -> the header block now in force
    for kind, h_, px, c in blocks:
        part = "nf" if kind in ("nf", "nfh") else "row"
        is_hdr = kind == "nfh" or (kind == "row" and 'class="cls"' in h_)
        cap = CAP_FIRST if first else CAP_NEXT
        if cur and used + px > cap:
            sheets.append(cur)
            cur, used, first = [], 0, False
            hdr = last_hdr.get((part, c))
            if hdr is not None and not is_hdr:                # the class carries over: its header repeats, marked continued
                cur.append((hdr[0], hdr[1].replace("</b>", " (continued)</b>", 1), hdr[2], c))
                used += hdr[2]
        if is_hdr:
            last_hdr[(part, c)] = (kind, h_, px, c)
        cur.append((kind, h_, px, c))
        used += px
    if cur:
        sheets.append(cur)
    out = []
    for n, blks in enumerate(sheets):
        body, intable, nfopen = [intro if n == 0 else
                                 '<h1 class="head" style="font-size:22px">Every result, in its evidence class (continued)</h1>'], False, False
        for kind, h_, px, c in blks:
            if kind == "row":
                if nfopen:
                    body.append("</div>"); nfopen = False
                if not intable:
                    body.append(head); intable = True
                body.append(h_)
            else:
                if intable:
                    body.append("</tbody></table>"); intable = False
                if kind == "nf":
                    if not nfopen:
                        body.append('<div class="er-nfg">'); nfopen = True
                    body.append(h_)
                else:
                    if nfopen:
                        body.append("</div>"); nfopen = False
                    body.append(h_)
        if intable:
            body.append("</tbody></table>")
        if nfopen:
            body.append("</div>")
        out.append(_sheet(p, SECTIONS[1] + (" (continued)" if n else ""), "".join(body), flag))
    return out


#: px of table rows a sheet holds below its heading and table head (calibrated against measured rows; pdf_check measures)
CAP_FIRST, CAP_NEXT = 900, 960


# ── page 3 ─────────────────────────────────────────────────────────────────────────────────────────────────────────────────────
def _icer_sentence(h: dict) -> str:
    """Cost per QALY gained, calculated from the two terms printed above it (anchored for the audit), or why there is none."""
    from report import economic_views as V
    r, why = V.icer_of(h)
    if r is None:
        return _E("Cost per QALY gained: this value " + why + ".")
    return "Cost per QALY gained, calculated from the two terms above: " + V.icer_cell_html(h) + "."


def _page3(p, m: dict) -> str:
    """The calculation and its counterfactual; who each value accrues to; where every modeled decision falls (Figure 1)."""
    from report import economic_views as V
    h = m["headline"]
    out = ['<h1 class="head" style="font-size:26px">What changes because of the genetic finding</h1>']
    if h:
        ctx = _ctx(h)
        interv = ctx.get("intervention") or h.get("decision") or "the decision the finding changes"
        comp = h.get("comparator") or "not stated by the source"
        sec = V.secondary_comparison(m, h)
        if sec:
            out.append('<div class="er-h3">Primary decision-relevant comparison</div>')
        _ca = V.comparator_assumption(m, h)
        out.append(f'<div class="er-cfgrid"><div class="er-cfbox without"><span class="k">Without the genomic finding</span>{_E(_cap(comp))}'
                   + (f'<span style="display:block;font-size:10.5px;font-weight:500;color:var(--ink-3);margin-top:3px">Assumed comparator: '
                      f'{_E(V.clip(_ca, 150))}</span>' if _ca else '')
                   + f'</div><div class="er-cfbox with"><span class="k">With the genomic finding</span>{_E(_cap(interv))}</div></div>')
        q = _identity(h)
        if q:
            # ONE ROW: the identity and the line stating its figures' state (the audit requires the state inside the row)
            out.append(f'<div{_ea.row(h["ent"])}><div class="er-eq"><div class="t"><span class="v">{_E(q)}</span><span class="k">QALYs gained</span></div>'
                       f'<div class="op">&times;</div><div class="t"><span class="v">{_wtp_text()}</span><span class="k">per QALY</span></div>'
                       f'<div class="op">&minus;</div><div class="t"><span class="v">'
                       f'{_ea.anchor(h["dc_ent"], eo._m(h["dc"]), component="DELTA_COST_2019_USD")}</span><span class="k">incremental cost</span></div>'
                       f'<div class="op">=</div><div class="t res"><span class="v">{_ea.anchor(h["ent"], eo._m(h["value"]))}</span>'
                       f'<span class="k">net monetary benefit</span></div></div>'
                       f'<p class="er-p"><span class="er-badge">{_E(h["badge"])}</span> The identity reproduces the printed value from '
                       f'its printed terms (costs in {_price_year()} US dollars; positive is more spending). {_icer_sentence(h)}</p></div>')
        else:
            out.append(f'<div class="er-mini"{_ea.row(h["ent"])}><div class="t">{_E(_short_cls(h))}: {_E(h["finding"])}'
                       f'<span class="v{_money_cls(h["value"])}">{_ea.anchor(h["ent"], eo._m(h["value"]))}</span></div>'
                       f'<div class="s"><span class="er-badge">{_E(h["badge"])}</span> {_E(eo._dq_txt(h["dq"]))}; cost: {eo._dc_html(h)}. '
                       f'The value is the source model\'s own figure; its printed terms are rounded, so no identity is printed.</div></div>')
        facts = [("Population", V.clip(V.cite_money(ctx.get("population")), 120)), ("Valued per", V.clip(ctx.get("per") or h.get("unit"), 90)),
                 ("Horizon", h.get("horizon")), ("Perspective", eo.persp_stated(h.get("setting"), bare=True) if h.get("setting") else None),
                 ("Discounting", f"{float(ctx['source_discount_rate']) * 100:g}% a year" if ctx.get("source_discount_rate") is not None else None),
                 ("Price year", f"source {ctx.get('source_price_year')}, restated to {_py_label()}" if ctx.get("source_price_year") else eo._price_note(h))]
        out.append('<p class="er-p" style="font-size:11px">' + " &middot; ".join(
            f'<b style="color:var(--ink)">{_E(k)}:</b> {_E(v)}' for k, v in facts if v)
            + f' &middot; <b style="color:var(--ink)">Source:</b> {V.link_citations(_E(V.study(m, h)))}</p>')
        if sec:
            out.append(f'<div class="er-note"><b>Secondary published-strategy comparison.</b> {_E(V.secondary_comparison_text(sec, short=True))}</div>')
    else:
        out.append('<p class="intro">No primary modeled value leads this genome, so there is no headline calculation to show. '
                   'Every result is classed with its reason on page 2; no figure is produced to fill this page.</p>')
        # WHAT THE GENOME BEARS ON, NOT YET VALUED: the decisions its findings would change, each with the reason it carries no
        # figure (words only; no number is produced)
        pend = [i for i in m["items"] if i["cls"] in (eo.UNQUANTIFIED, eo.UNRESOLVED) and (i.get("decision") or i.get("why"))]
        if pend:
            out.append('<div class="er-h3">Decisions this genome bears on, not yet valued</div><ul class="er-list">' + "".join(
                f'<li><b>{_E(i["finding"])}</b>' + (f' &rarr; {_E(i["decision"])}' if i.get("decision") else "")
                + f' <span class="s">&mdash; {_E(_short_cls(i).lower())}: {_E(V.clip(_clean(_cap(i["why"])), 140))}</span></li>'
                for i in pend[:6]) + '</ul>')
    out.append('<div class="er-h3">Who each value accrues to</div>' + V.stakeholder_html(m))
    plane, _ = V.ce_plane_html(m, fig_no=1, table_no=1, cap_rows=(2 if h and V.secondary_comparison(m, h) else 3) if h else 5,
                               height=96 if h and V.secondary_comparison(m, h) else 180)
    if plane:
        out.append(plane)
    return "".join(out)


# ── page 4 ─────────────────────────────────────────────────────────────────────────────────────────────────────────────────────
def _dist(h: dict) -> str:
    lo, hi, v = float(h["p5"]), float(h["p95"]), float(h["value"])
    span = (hi - lo) or 1.0
    a, b = lo - 0.32 * span, hi + 0.32 * span
    pos = lambda x: max(2.0, min(98.0, (x - a) / (b - a) * 100))
    pl, ph, pv = pos(lo), pos(hi), pos(v)
    unc = str((h.get("row") or {}).get("uncertainty") or "").strip()
    method = re.sub(r"^p05 .*? to p95 [^ ]+ ", "", unc).strip(" ()") if unc else ""
    return (f'<div class="er-dist"{_ea.row(h["ent"])}><div class="ev-figh"><h3>Primary modeled NMB distribution</h3>'
            f'<span class="no">Figure 2</span></div>'
            f'<div class="er-axis"><div class="line"></div><div class="band" style="left:{pl:.1f}%;width:{ph - pl:.1f}%"></div>'
            f'<div class="tick" style="left:{pl:.1f}%"></div><div class="tick" style="left:{ph:.1f}%"></div>'
            f'<div class="pt" style="left:{pv:.1f}%"></div><div class="dot" style="left:{pv:.1f}%"></div>'
            f'<div class="lab top" style="left:{pl:.1f}%">{_ea.anchor(h["ent"], eo._m(lo), component="PSA_P05")}</div>'
            f'<div class="lab top" style="left:{ph:.1f}%">{_ea.anchor(h["ent"], eo._m(hi), component="PSA_P95")}</div>'
            f'<div class="lab val" style="left:{pv:.1f}%">{_ea.anchor(h["ent"], eo._m(v))}</div>'
            f'<div class="lab bot" style="left:{max(7.0, pl - 2):.1f}%">5th percentile</div>'
            f'<div class="lab bot" style="left:{min(93.0, ph + 2):.1f}%">95th percentile</div></div>'
            f'<p class="er-cap"><span class="er-badge">{_E(h["badge"])}</span> Reported model draws'
            + (f' ({_E(method)})' if method else '') + '; the interval is not necessarily a confidence interval for real-world '
            'effectiveness.</p></div>')


def _bars(rows: list) -> str:
    mx = max(abs(float(i["value"])) for i, _, _ in rows) or 1.0
    out = []
    for it, title, primary in rows:
        w = max(1.5, abs(float(it["value"])) / mx * 100)
        out.append(f'<div class="er-bar"{_ea.row(it["ent"])}><div class="l">{_E(title)}<span class="s">'
                   f'<span class="er-badge">{_E(it["badge"])}</span></span></div>'
                   f'<div class="track"><div class="fill{" p" if primary else ""}" style="width:{w:.1f}%"></div></div>'
                   f'<div class="v{_money_cls(it["value"])}">{_ea.anchor(it["ent"], eo._m(it["value"]))}</div></div>')
    return '<div class="er-bars">' + "".join(out) + '</div>'


def _page4(p, m: dict) -> str:
    h, sc, mt = m["headline"], m.get("sc") or {}, m.get("mt") or {}
    out = ['<h1 class="head" style="font-size:26px">How robust the modeled value is</h1>']
    if not h:
        out.append('<p class="intro">No primary modeled value leads this genome, so there is no headline figure to test. The '
                   'sensitivity of each modeled value that exists is stated with it in the complete model record; nothing is '
                   'estimated here to fill this page.</p>')
        rng = [i for i in _valued(m) if i.get("p5") is not None and i.get("p95") is not None]
        if rng:
            out.append('<div class="er-h3">Stored uncertainty ranges</div><ul class="er-list">' + "".join(
                f'<li{_ea.row(i["ent"])}>{_E(_short_cls(i))}: {_E(i["finding"])}: {_ea.anchor(i["ent"], eo._m(i["value"]))} '
                f'<span class="er-badge">{_E(i["badge"])}</span>, 5th to 95th percentile '
                f'{_ea.anchor(i["ent"], eo._m(i["p5"]), component="PSA_P05")} to '
                f'{_ea.anchor(i["ent"], eo._m(i["p95"]), component="PSA_P95")}{_gl(i.get("row"))}</li>' for i in rng) + '</ul>')
        from report import economic_views as V
        pop = V.population_html(m, cap_n=2)
        if pop:
            out.append('<div class="er-h3">Population evidence (published; not this genome\'s value)</div>' + pop)
        return "".join(out)
    out.append('<p class="intro">Three questions: how wide the parameter uncertainty is, whether another published model would change the '
               'value, and how much it depends on the willingness-to-pay threshold. Each answer is a stored model output; nothing is '
               're-estimated here.</p>')
    out.append('<div class="er-h3">1 &middot; Parameter uncertainty</div>')
    if h.get("p5") is not None and h.get("p95") is not None and eo._m(h["p5"]) != eo._m(h["p95"]):
        out.append(_dist(h))
    else:
        out.append('<p class="er-p">No parameter-uncertainty draws are stored for this value, so no interval is shown.</p>')
    from report.economic_views import not_counted_why as _ncw
    out.append('<div class="er-h3">2 &middot; Model choice (structural uncertainty) &middot; Figure 3</div>')
    alts = [i for i in m["items"] if i["cls"] == eo.ALTERNATIVE and i.get("ent") is not None and i.get("value") is not None
            and i.get("decision_key") == h.get("decision_key")]
    if alts:
        rows = [(h, f"Selected model: {_study(m, h)}", True)] + [
            (a, f"Alternative model: {_study(m, a)}", False) for a in alts[:4]]
        out.append(_bars(rows))
        out.append('<p class="er-cap">Why each was not selected: ' + "; ".join(
            f'{_E(_study(m, a))}: {_E(re.sub(r"^not counted: ", "", _ncw(a, 110) or a["why"]))}' for a in alts[:2])
            + '. Alternatives are never added.</p>')
    else:
        out.append('<p class="er-p">No alternative published model is registered for this decision.</p>')
    out.append('<div class="er-h3">3 &middot; Willingness-to-pay threshold &middot; Figure 4</div>')
    alt = mt.get("at_alt_wtp") or {}
    ments = m.get("ments") or {}
    aent = ments.get("d:MODELED_ON_DEFAULTS_ALT")
    rows_fl = [str(x) for x in (sc.get("further_limited_rows") or ())]
    hdec = str(_ctx(h).get("decision") or "")
    attributable = (aent is not None and alt.get("research_value") is not None and rows_fl in ([hdec], [])
                    and abs(float(mt.get("research_value") or 0) - float(h["value"])) < 1.0)
    if attributable:
        from report.renderers import economic_category_badge
        out.append(f'<div class="er-bars"><div class="er-bar"{_ea.row(h["ent"])}><div class="l">{_wtp_text()} per QALY (the base case)'
                   f'<span class="s"><span class="er-badge">{_E(h["badge"])}</span></span></div><div class="track"><div class="fill p" '
                   f'style="width:{abs(float(h["value"])) / max(abs(float(alt["research_value"])), abs(float(h["value"]))) * 100:.1f}%">'
                   f'</div></div><div class="v">{_ea.anchor(h["ent"], eo._m(h["value"]))}</div></div>'
                   f'<div class="er-bar"{_ea.row(aent)}><div class="l">$150,000 per QALY: research value at the higher threshold'
                   f'<span class="s"><span class="er-badge">{_E(economic_category_badge(aent))}</span></span></div><div class="track">'
                   f'<div class="fill" style="width:{abs(float(alt["research_value"])) / max(abs(float(alt["research_value"])), abs(float(h["value"]))) * 100:.1f}%">'
                   f'</div></div><div class="v">{_ea.anchor(aent, eo._m(alt["research_value"]))}</div></div></div>'
                   '<p class="er-cap">The same model\'s value at the only alternate threshold the engine reports; it is a sensitivity '
                   'case, not a second value, and the two are never added.</p>')
    else:
        out.append('<p class="er-p">The engine reports the higher threshold only for its modeled total, which here is not this value '
                   'alone; no threshold sensitivity is shown for the headline.</p>')
    out.append('<div class="er-h3">4 &middot; The age assumption</div>')
    ab = _decision_record(m, h).get("age_basis") or {}
    if ab.get("note"):
        _ac = {"TRANSFERRED": "Age transferred, not recalculated"}.get(str(ab.get("class") or ""),
                                                                       _cap(str(ab.get("class") or "").lower().replace("_", " ")))
        # the sentence about a value not calculated at the age belongs to a transferred value only: a recomputed one was calculated there
        _tail = (f' An age-specific value at {_E(eo.standardized_age(sc) or ab.get("assumed_age") or "the assumed age")} has not been '
                 'calculated; recalculating it is a model change, not a presentation one.' if str(ab.get("class") or "") == "TRANSFERRED" else "")
        out.append(f'<div class="er-callout"><b>{_E(_ac)}.</b> {_E(_cap(ab["note"]))}.{_tail}</div>')
    else:
        out.append('<p class="er-p">' + _E("; ".join(h.get("conditions") or ()) or "No age assumption is recorded for this value.") + '</p>')
    from report import economic_views as V
    pop = V.population_html(m, cap_n=1, n_chars=90, with_figure=False)
    if pop:
        out.append('<div class="er-h3">5 &middot; Population evidence (published; not this genome\'s value)</div>' + pop)
    return "".join(out)


# ── page 5 ─────────────────────────────────────────────────────────────────────────────────────────────────────────────────────
def _research_line(p) -> str:
    """Page 5's one line on the research models (project, Phase 9, Option A): how many research-model results this genome has, by kind, and
    where they are listed; no figure of a research model appears in this report. "" for a payload without research rows."""
    rm = getattr(p, "research_models", None) or {}
    if not rm:
        return ""
    n = int((rm.get("counts") or {}).get("rows") or 0)
    if not n:
        return ("No research-model value applies to this genome; the research models considered are listed, each with its reason, "
                "in the complete model record (economic_analysis.html), and none is a figure in this report.")
    from report.pages.economics.research_models import result_breakdown
    kinds = result_breakdown(rm.get("rows") or ())
    return (f"{n} research-model result{'s' if n != 1 else ''} for this genome{f' ({kinds})' if kinds else ''} "
            f"{'are' if n != 1 else 'is'} listed in the complete model record (economic_analysis.html), with the models that do "
            "not apply and why; none is a figure in this report.")


def _page5(p, m: dict) -> str:
    from report import economic_views as V
    h, sc = m["headline"], m.get("sc") or {}
    items = m["items"]
    out = ['<h1 class="head" style="font-size:26px">What the value rests on, and what it cannot claim</h1>']
    calls = str(sc.get("calls_disclaimer") or "Genomic calls in this analysis have not been independently confirmed by a clinical "
                                              "laboratory and are not diagnostic results.")
    low = [i for i in items if i.get("low_conf")]
    unres = [i for i in items if i["cls"] == eo.UNRESOLVED]
    out.append('<div class="er-h3">Clinical validity of the genomic calls</div>'
               f'<div class="er-callout"><b>Research-genome calls.</b> {_E(calls)} Before any clinical use, each finding would need '
               'confirmation by a clinical laboratory. The modeled values assume the call is correct.</div>')
    if low or unres:
        out.append('<ul class="er-list">' + "".join(
            f'<li><b>{_E(i["finding"])}</b> <span class="s">&mdash; low-confidence call: {_E(eo.LOW_CONF_TEXT)}</span></li>' for i in low)
            + "".join(f'<li><b>{_E(i["finding"])}</b> <span class="s">&mdash; technically unresolved: {_E(V.clip(_clean(_cap(i["why"])), 160))}</span></li>'
                      for i in unres[:4]) + '</ul>')
    seen, pen = set(), []
    for i in ([h] if h else []) + _valued(m):
        d = _decision_record(m, i)
        key = str(d.get("decision") or "")
        if not d or key in seen or not (d.get("penetrance_basis") or d.get("penetrance_ref")):
            continue
        seen.add(key)
        pen.append(f'<li><b>{_E(i["finding"])}</b> <span class="s">&mdash; penetrance: {_E(d.get("penetrance_basis") or "not stated")}'
                   + (f'; {_E(V.clip(V.cite_money(d.get("penetrance_ref")), 170))}' if d.get("penetrance_ref") else "") + '</span></li>')
    if pen:
        out.append('<div class="er-h3">Clinical validity of the genotype&ndash;outcome link</div><ul class="er-list">' + "".join(pen[:2]) + '</ul>')
    age = eo.standardized_age(sc)
    glob = [f"Standardized age {age}, stated for this run (one assumed age for every demonstration genome), not observed" if age else "",
            f"Willingness to pay {_wtp_text()} per QALY; costs and QALYs discounted at 3% a year unless a source states its own rate",
            f"Costs restated to {_price_year()} US dollars with the medical-care consumer price index",
            "Each decision is valued once; values in different classes are never added"]
    own = list(h.get("conditions") or ()) + list(h.get("limits") or ()) if h else []
    out.append('<div class="er-h3">Assumptions</div><div class="er-two"><ul class="er-list">' + "".join(
        f'<li>{_E(x)}</li>' for x in glob if x) + '</ul><ul class="er-list">' + ("".join(
            f'<li>{_E(_cap(x))}</li>' for x in own[:3]) if own else '<li>No primary value, so no value-specific assumption.</li>')
        + '</ul></div>')
    d0 = _decision_record(m, h) if h else {}
    if d0.get("inputs"):
        out.append(f'<div class="er-h3">Table 2 &middot; The inputs behind the primary value</div>{V.tier_bar_html(d0)}'
                   + V.inputs_table_html(d0, max_rows=3 if pen else 5, ref_chars=44, name_chars=70))
    n = lambda c: sum(1 for i in items if i["cls"] == c)
    hyp = len(m.get("hypothetical") or ())
    nq = n(eo.UNQUANTIFIED) + n(eo.UNRESOLVED)
    lim = [f"The assessment is incomplete: {n(eo.UNQUANTIFIED)} unquantified and {n(eo.UNRESOLVED)} technically unresolved "
           f"result{'s carry' if nq != 1 else ' carries'} no figure; that is not a conclusion that the genome has no further value.",
           ("The supported calculation at the assumed age is " + ("none supported" if sc.get("value") is None else
            "stated on page 1") + "; the modeled values rest on stated assumptions.") if sc else "",
           f"Population testing averages ({n(eo.TESTING)}) are values per person tested, not this genome's value.",
           (f"{hyp} exploratory assumption scenario{'s are' if hyp != 1 else ' is'} kept, labeled, in the complete model record, "
            f"not in this report.") if hyp else "",
           _research_line(p),
           ]
    out.append('<div class="er-h3">Limitations</div><ul class="er-list">' + "".join(f'<li>{_E(x)}</li>' for x in lim if x) + '</ul>')
    return "".join(out)


# ── page 6 ─────────────────────────────────────────────────────────────────────────────────────────────────────────────────────
def _tiers(d: dict) -> str:
    from collections import Counter
    c = Counter(str(x.get("tier") or "unstated") for x in d.get("inputs") or ())
    return ", ".join(f"{v} {k}" for k, v in sorted(c.items(), key=lambda kv: -kv[1])) if c else ""


def _page6(p, m: dict, public: bool) -> str:
    from report import economic_views as V
    h = m["headline"]
    out = ['<h1 class="head" style="font-size:26px">Where every figure comes from</h1>']
    rows = []
    rest = [x for x in _valued(m) if x is not h]
    shown = ([h] if h else []) + rest[:2 if h else 3]
    for i in shown:
        d = _decision_record(m, i)
        ctx = _ctx(i)
        src = V.study(m, i) or "not stated"
        note = V.clip(V.cite_money(str(d.get("note") or "").split(". ")[0]), 80)
        rows.append(f'<tr{_ea.row(i["ent"])}><td><b>{_E(_short_cls(i))}</b><span class="dec">{_E(i["finding"])}</span>{_gl(i.get("row"), short=True)}</td>'
                    f'<td class="n">{_ea.anchor(i["ent"], eo._m(i["value"]))}<span class="u"><span class="er-badge">{_E(i["badge"])}'
                    f'</span></span></td><td>{V.link_citations(_E(src))}<span class="why">{_E(note)}</span></td>'
                    f'<td>{_E(_tiers(d) or "not itemized")}<span class="why">'
                    + (_E(f"source {ctx.get('source_price_year')} prices, restated to {_price_year()} US dollars") if ctx.get("source_price_year") else "")
                    + '</span></td></tr>')
    if rows:
        out.append('<div class="er-h3">Sources behind every modeled value</div><table class="er-t"><colgroup><col style="width:27%">'
                   '<col style="width:20%"><col style="width:29%"><col style="width:24%"></colgroup><thead><tr><th>Value</th>'
                   '<th style="text-align:right">Figure</th><th>Source of the inputs</th><th>Model inputs, by evidence tier</th></tr></thead>'
                   '<tbody>' + "".join(rows) + '</tbody></table>'
                   + (f'<p class="er-p">and {len(_valued(m)) - len(shown)} more modeled '
                      f'value{"s" if len(_valued(m)) - len(shown) != 1 else ""}, each cited with its inputs in the '
                      'complete model record.</p>' if len(_valued(m)) > len(shown) else ""))
    else:
        out.append('<p class="intro">No modeled value in this genome, so no model source is cited here; each finding\'s reason is on '
                   'page 2.</p>')
    from core.input_provenance import current
    prov = current()
    src_note = re.sub(r"\s*https?://\S+", "", str(prov.source_note or "")).strip()
    facts = [("Input", (src_note or "a declared public research genome") if not p.metadata.is_synthetic else "a synthetic genome"),
             ("Calls", "research-genome calls, not confirmed by a clinical laboratory"),
             ("Economic settings", f"net monetary benefit at {_wtp_text()} per QALY; 3% discounting; {_price_year()} US dollars; US perspective"),
             ("Generated", str(p.metadata.generated_at or "not recorded"))]
    if not public and p.metadata.build_id:
        facts.append(("Build", str(p.metadata.build_id).replace("GENOMELENS-BUILD:", "").strip()))
    out.append('<div class="er-h3">Data provenance</div><div class="er-kv">' + "".join(
        f'<div class="k">{_E(k)}</div><div class="v">{_E(v)}</div>' for k, v in facts) + '</div>')
    # the provenance line passes the overclaim gate on the inputs it speaks for first (A3, 2026-11-22)
    from econ.qualification.finding_provenance import gated_claim
    out.append('<div class="er-h3">Why the result is reproducible</div><ul class="er-list er-check">' + "".join(f'<li>{_E(x)}</li>' for x in (
        "Every figure in this report is tied to one canonical result in the engine's record, and the same result is checked to read "
        "the same in every report format.",
        "Every modeled value keeps its terms (the QALY change, the cost change and the threshold), so its arithmetic can be "
        "recomputed independently.",
        gated_claim(eo.shown_inputs(m), "Each input carries its source and evidence tier; each assumption is named.",
                    noun="inputs", require_sources=True),
        "Alternative models, values to relatives and values that hold only in a stated clinical context are kept apart and never added.",
        "A result that cannot be priced is classed with its reason: unknown is not $0.") if x) + '</ul>')
    # ONE CHECKLIST, ANSWERED FROM THIS PAYLOAD (A4, 2026-11-22): the counts were typed by hand in a static map
    from report import economic_cheers as CH
    out.append('<div class="er-h3">Reporting standard</div><p class="er-p">' + _E(CH.counts_sentence(p))
               + ' Items 4, 21, 25, 27 and 28 (an analysis plan, engagement, funding and conflicts) are the author\'s statements. '
               'The HEOR technical dossier answers every item from this report\'s payload, beside a reference-case alignment table. '
               'Technical verification of the figures (above) is not validation of the models, which have not been externally '
               'validated.</p>')
    out.append('<div class="er-h3">The complete model record</div><p class="er-p">Retained separately, unabridged: every result by '
               'category with its inputs, conditions and sources; the appraisal of the exploratory assumption scenarios, beside the '
               'published base case, with its numbered assumptions log; and the reproductive-risk costs. This report summarizes it '
               'and adds no figure of its own.</p>')
    return "".join(out)


# ── the document ───────────────────────────────────────────────────────────────────────────────────────────────────────────────
def render_economic_report(payload, file_label: str = "", *, public: bool = False) -> str:
    """The six-page presentation report, or "" when the genome has no economic results."""
    from report import economic_views as V
    from report.findings_first import CSS as FF_CSS
    from report.findings_first import _renumber_footers
    m = eo.opportunity_items(payload)
    if not m or not m.get("items"):
        return ""
    label = file_label or payload.metadata.input_label or "genome"
    flag = _flag(payload)
    sheets = [_sheet(payload, SECTIONS[0], _page1(payload, m, label), flag)]
    sheets += _page2_sheets(payload, m, flag)
    sheets += [_sheet(payload, SECTIONS[2], _page3(payload, m), flag),
               _sheet(payload, SECTIONS[3], _page4(payload, m), flag),
               _sheet(payload, SECTIONS[4], _page5(payload, m), flag),
               _sheet(payload, SECTIONS[5], _page6(payload, m, public), flag)]
    pages = V.scrub_impl(_renumber_footers("\n".join(sheets)))
    return (f'<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><title>GenomeLens economic report &mdash; '
            f'{_E(_genome_id(label))}</title><style>{FF_CSS}{CSS}{V.CSS}</style></head><body>'
            f'<section class="econ-section" id="economic-report"{_ea.SCOPE}>{pages}</section></body></html>')
