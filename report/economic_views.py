# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""SHARED VIEW COMPONENTS of the six-page economic report and its audience editions (project, 2026-10-22: the report upgraded for HEOR
firms, payers and genomics organizations; "make it look very nice").

Presentation only. Every figure is the ledger's own, anchored through report.econ_anchor, or a value the payload stores (a model input,
a partner-test price, a population testing result), so the parity audit traces it. Chart geometry (axes, ticks, positions) is the only
thing computed here; tick labels carry no currency sign, because a dollar sign is reserved for money the engine computed. Nothing is
added across classes, beneficiaries or decisions."""
from __future__ import annotations

import html
import math
import re

from econ.parameters.params import price_year as _price_year
from econ.parameters.params import price_year_label as _py_label
from econ.parameters.params import value as _param_value
from econ.parameters.params import wtp_text as _wtp_text
from econ.pathways.cancer import lynch_surveillance as _ls
from report import econ_anchor as _ea
from report import economic_opportunity as eo
from report.model_grade_line import html_for_result as _gl

_E = eo._esc
WTP = _param_value("wtp_per_qaly")

CSS = """
.sheet h1.head{text-wrap:balance}
.ev-fig{margin-top:12px;border:1px solid var(--line);border-radius:16px;padding:14px 18px 12px}
.ev-figh{display:flex;justify-content:space-between;align-items:baseline;gap:14px}
.ev-figh h3{margin:0;font-size:15px;font-weight:750;color:var(--teal-900)}
.ev-figh .no{font-size:10px;letter-spacing:.12em;text-transform:uppercase;font-weight:800;color:var(--teal-700);white-space:nowrap}
.ev-cap{font-size:11px;color:var(--ink-2);line-height:1.5;margin:8px 0 0}
.ev-legend{display:flex;flex-wrap:wrap;gap:12px;font-size:10.5px;color:var(--ink-2);margin-top:6px}
.ev-legend span{display:inline-flex;align-items:center;gap:5px}
.ev-legend i{display:inline-block;width:11px;height:11px;border-radius:50%;border:2px solid currentColor}
.ev-legend i.f{background:currentColor}
table.ev-t{width:100%;border-collapse:collapse;table-layout:fixed;font-size:11.5px;margin-top:8px}
table.ev-t th{font-size:9px;letter-spacing:.1em;text-transform:uppercase;color:var(--ink-3);text-align:left;font-weight:800;
 padding:0 7px 5px;border-bottom:1.5px solid var(--teal-900)}
table.ev-t td{padding:6px 7px;border-bottom:1px solid var(--line);vertical-align:top;line-height:1.4;overflow-wrap:break-word}
table.ev-t td.n{text-align:right;font-variant-numeric:tabular-nums;font-weight:750;color:var(--ink);white-space:nowrap}
table.ev-t td.n.neg{color:var(--red)}
table.ev-t td .s{display:block;font-size:10.5px;color:var(--ink-2);margin-top:1px}
table.ev-t td.k{font-weight:800;color:var(--teal-700)}
.ev-num{display:inline-flex;align-items:center;justify-content:center;width:19px;height:19px;border-radius:50%;font-size:10px;
 font-weight:800;color:#fff;background:#108061;vertical-align:1px}
.ev-num.o{background:#fff;color:var(--ink-2);border:1.6px solid #a3afb5}
.ev-num.alt{background:#fff;color:#1f5fae;border:1.6px solid #2a78d6}
.ev-num.fam{background:#fff;color:#b2471b;border:1.6px solid #eb6834}
.ev-num.neg{background:#fff;color:#8a2846;border:1.6px solid #8a2846}
.ev-tier{display:inline-block;font-size:8.6px;font-weight:800;letter-spacing:.07em;text-transform:uppercase;border-radius:4px;
 padding:1px 6px;white-space:nowrap}
.ev-tier.published{color:#0f6b52;background:#e5f4ee;border:1px solid #bfe2d3}
.ev-tier.derived{color:#1d4f7a;background:#e8f0f8;border:1px solid #c7d8ea}
.ev-tier.assumption{color:#7a5a0c;background:var(--amber-bg);border:1px solid var(--amber-line)}
.ev-tierbar{display:flex;gap:2px;height:10px;margin:6px 0 2px}
.ev-tierbar span{border-radius:3px}
.ev-tierbar .published{background:#108061}.ev-tierbar .derived{background:#2a78d6}.ev-tierbar .assumption{background:#d99400}
.ev-who{display:grid;grid-template-columns:repeat(4,1fr);gap:10px;margin-top:10px}
.ev-who>div{border:1px solid var(--line);border-radius:12px;padding:8px 12px;background:#fff}
.ev-who .k{display:block;font-size:9.5px;letter-spacing:.11em;text-transform:uppercase;font-weight:800;color:var(--ink-3)}
.ev-who .v{display:block;font-size:17px;font-weight:800;letter-spacing:-.02em;color:var(--teal-900);margin-top:2px;line-height:1.15}
.ev-who .v.na{font-size:13px;font-weight:650;color:var(--ink-3)}
.ev-who .s{display:block;font-size:10.5px;color:var(--ink-2);margin-top:3px;line-height:1.4}
.ev-who .er-badge{font-size:7.6px;letter-spacing:.04em;padding:1px 5px}
.ev-pop{border:1px solid #cfe2ea;background:#f4fafc;border-radius:12px;padding:10px 14px;margin-top:9px;font-size:11.5px;line-height:1.5}
.ev-pop b{color:var(--teal-900)}
.ev-card{border:1px solid var(--line);border-radius:16px;padding:14px 18px;margin-top:12px}
.ev-card .hd{display:flex;justify-content:space-between;align-items:baseline;gap:16px}
.ev-card .hd .t{font-size:15px;font-weight:750;color:var(--teal-900)}
.ev-card .hd .t small{display:block;font-size:11.5px;font-weight:500;color:var(--ink-2);margin-top:2px}
.ev-card .hd .v{font-size:24px;font-weight:800;letter-spacing:-.03em;color:var(--teal-900);white-space:nowrap}
.ev-card .hd .v.neg{color:var(--red)}
.ev-grid{display:grid;grid-template-columns:repeat(4,1fr);gap:6px 14px;margin-top:9px;font-size:11px;line-height:1.4}
.ev-grid .k{display:block;font-size:8.8px;letter-spacing:.1em;text-transform:uppercase;font-weight:800;color:var(--ink-3)}
.ev-grid .w2{grid-column:span 2}
.ev-dims{display:flex;flex-wrap:wrap;gap:5px;margin-top:8px}
.ev-dim{font-size:9.5px;border-radius:12px;padding:2px 8px;border:1px solid var(--line);color:var(--ink-2)}
.ev-dim.ok{border-color:#bfe2d3;background:#eef8f3;color:#0f6b52}
.ev-dim.as{border-color:var(--amber-line);background:var(--amber-bg);color:#7a5a0c}
.ev-dim.un{border-color:#e7c4cb;background:#fcf1f3;color:#8a3346}
a.ev-ref{color:var(--teal-700);text-decoration:none;border-bottom:1px dotted var(--teal-600)}
.ev-flow{margin-top:8px}
.ev-chk td.st{white-space:nowrap}
table.ev-chk td{padding:4px 7px;line-height:1.32}
.ev-st{display:inline-block;font-size:8.8px;font-weight:800;letter-spacing:.07em;text-transform:uppercase;border-radius:4px;padding:1px 6px}
.ev-st.a{color:#0f6b52;background:#e5f4ee;border:1px solid #bfe2d3}
.ev-st.p{color:#1d4f7a;background:#e8f0f8;border:1px solid #c7d8ea}
.ev-st.n{color:#8a3346;background:#fcf1f3;border:1px solid #e7c4cb}
.ev-st.o{color:#7a5a0c;background:var(--amber-bg);border:1px solid var(--amber-line)}
.ev-stats{display:grid;grid-template-columns:repeat(4,1fr);gap:11px;margin-top:12px}
.ev-stat{border:1px solid var(--mint-line);background:#f4faf8;border-radius:14px;padding:12px 14px}
.ev-stat .v{display:block;font-size:30px;font-weight:800;letter-spacing:-.03em;color:var(--teal-900);line-height:1.05}
.ev-stat .k{display:block;font-size:11px;color:var(--ink-2);margin-top:4px;line-height:1.35}
"""


# ── text helpers ─────────────────────────────────────────────────────────────────────────────────────────────────────────────────
def cap(s) -> str:
    s = str(s or "").strip()
    return s[:1].upper() + s[1:]


def fmt_num(v) -> str:
    """A model input as a reader reads it: whole numbers plain, small values to four significant figures."""
    try:
        v = float(v)
    except (TypeError, ValueError):
        return str(v or "")
    if v == int(v) and abs(v) < 1e7:
        return f"{int(v):,}"
    a = abs(v)
    if a >= 100:
        return f"{v:,.0f}"
    return f"{v:.4g}" if a >= 1e-4 else f"{v:.3g}"


_MONEY_IN_TEXT = re.compile(r"(?<![A-Za-z])(-?)(?:US)?\$(\d[\d,]*(?<!,)(?:\.\d+)?)(\s?(?:M\b|million\b|bn\b|billion\b|k\b|thousand\b))?")
#: a prefixed dollar is another currency ("CA$4,926" is Canadian dollars; written "4,926 USD" it would be wrong, and "CA4,926 USD" was (second reading, 2026-10-24))
_FOREIGN_MONEY = re.compile(r"\b(CA|C|AU|A|NZ|HK|S)\$(\d[\d,]*(?<!,)(?:\.\d+)?)")
_FOREIGN_CODE = {"CA": "CAD", "C": "CAD", "AU": "AUD", "A": "AUD", "NZ": "NZD", "HK": "HKD", "S": "SGD"}


def cite_money(t) -> str:
    """A dollar amount quoted from a source, written "N USD" ("$33.9M" -> "33.9 million USD"): a dollar sign is reserved for money the
    engine computed and put in the payload."""
    def sub(m):
        unit = (m.group(3) or "").strip().lower()
        word = {"m": " million", "million": " million", "bn": " billion", "billion": " billion", "k": " thousand",
                "thousand": " thousand"}.get(unit, "")
        return f"{m.group(1)}{m.group(2)}{word} USD"
    t = _FOREIGN_MONEY.sub(lambda m: f"{m.group(2)} {_FOREIGN_CODE[m.group(1)]}", str(t or ""))
    return _MONEY_IN_TEXT.sub(sub, t)


def link_citations(escaped: str) -> str:
    """PMIDs and DOIs in (already escaped) text, as links to PubMed and doi.org."""
    escaped = re.sub(r"\bPMID[: ]\s?(\d{6,9})\b",
                     lambda m: f'<a class="ev-ref" href="https://pubmed.ncbi.nlm.nih.gov/{m.group(1)}/">PMID {m.group(1)}</a>', escaped)
    return re.sub(r"\b(10\.\d{4,9}/[^\s;,)<]+)", lambda m: f'<a class="ev-ref" href="https://doi.org/{m.group(1)}">{m.group(1)}</a>',
                  escaped)


def clip(t, n: int) -> str:
    """Cut on a word boundary with an ellipsis; never mid-clause surgery, never an unclosed parenthesis left dangling."""
    t = re.sub(r"\s+", " ", str(t or "")).strip()
    if len(t) <= n:
        return t
    t = t[:n].rsplit(" ", 1)[0].rstrip(" ,;:-\u2014(")
    if t.count("(") > t.count(")"):
        t = t[:t.rfind("(")].rstrip(" ,;:-\u2014")
    return t + "\u2026"


def money_cls(v) -> str:
    return " neg" if v is not None and float(v) < 0 else ""


def ctx(it: dict) -> dict:
    return ((it.get("row") or {}).get("context") or {}) if isinstance(it.get("row"), dict) else {}


def decision_record(m: dict, it: dict) -> dict:
    """The modeled-total decision (or alternative) record a ledger row was built from; {} when none."""
    key = str(ctx(it).get("decision") or "")
    if not key:
        return {}
    mt = m.get("mt") or {}
    for d in list(mt.get("decisions") or ()) + list(mt.get("alternatives") or ()):
        if str(d.get("decision") or "") == key:
            return d
    base = re.sub(r"_after_10y$", "", key)
    for d in mt.get("decisions") or ():
        if str(d.get("decision") or "") == base:
            return d
    return {}


def secondary_comparison(m: dict, it: dict) -> dict | None:
    """The labeled SECONDARY PUBLISHED-STRATEGY COMPARISON carried on the item's decision record (a published model of a different question
    from the decision's own, in no total), or None. Where it is present the decision's own value is the PRIMARY DECISION-RELEVANT
    COMPARISON, and the two are labeled as such wherever both appear."""
    c = (decision_record(m, it) or {}).get("published_strategy_comparison")
    return c if c and c.get("comparisons") else None


def comparator_assumption(m: dict, it: dict) -> str:
    """The decision's own statement that its comparator is an assumption (an input named 'comparator: ...' of the assumption tier), in its
    words with the first letter capitalized and no closing period; '' when it states none. A comparator that is not what a person without
    the finding would receive (the engine's Lynch model compares surveillance with none) is printed beside the comparison it belongs to,
    so the label 'primary decision-relevant comparison' never stands without it."""
    d = decision_record(m, it) or {}
    for x in d.get("inputs") or ():
        if str(x.get("name") or "").lower().startswith("comparator:") and str(x.get("tier")) == "assumption" and x.get("ref"):
            t = str(x["ref"]).strip().rstrip(".")
            return t[:1].upper() + t[1:]
    return ""


def basis_text(m: dict, it: dict) -> str:
    """"Model basis: ..." for the lead card of an edition, from the decision's own model basis (the findings-first pages carry it already; second
    reading, 2026-10-23: the six-page report, the payer brief and the genomics summary printed the same badge on a published value and on a
    hypothetical one, with nothing to tell them apart); '' when the decision carries none."""
    d = decision_record(m, it) or {}
    ph = eo.BASIS_PHRASE.get(d.get("model_basis"))
    return f"Model basis: {ph}." if ph else ""


def basis_short(m: dict, it: dict) -> str:
    """The basis in a few words for a lead card with little room: 'Model basis: hypothetical (built here from published components)'."""
    mb = str((decision_record(m, it) or {}).get("model_basis") or "")
    return {"PUBLISHED": "Model basis: published (the source's printed outputs, restated)",
            "HYPOTHETICAL": "Model basis: hypothetical, built here from published components"}.get(mb, "")


def basis_tag(m: dict, it: dict) -> str:
    """Two or three words for a table row: 'published model' or 'hypothetical (built here)'; '' when the decision carries no model basis."""
    mb = str((decision_record(m, it) or {}).get("model_basis") or "")
    return {"PUBLISHED": "published model", "HYPOTHETICAL": "hypothetical (built here)"}.get(mb, "")


def comparator_caveat(m: dict, it: dict) -> str:
    """The sentence that says a lead's comparator is an assumption, for the lead card of an edition; '' when the comparator is the source's."""
    t = comparator_assumption(m, it)
    return f"The comparator is an assumption: {t[:1].lower() + t[1:]}." if t else ""


def estimand_note(m: dict, it: dict) -> str:
    """The other question the same source answers, never netted and never added (the model context's own statement), as a sentence; ''."""
    t = str(((decision_record(m, it) or {}).get("model_context") or {}).get("other_estimand") or "").strip()
    return (t[:1].upper() + t[1:].rstrip(".") + ".") if t else ""


def _q_usd(x: float, signed: bool = False) -> str:
    return (f"{x:+,.0f} USD" if signed else f"{x:,.0f} USD").replace("-", "\u2212")


def secondary_comparison_text(c: dict, short: bool = False) -> str:
    """The secondary comparison in plain words (plain text; callers escape it): what the source compares, that it is not this decision's
    value, and the optimal schedule's net monetary benefit against each of its two comparators: QALYs and costs as the source prints them
    (2019 USD), the net monetary benefit at the registered threshold with the cost restated to the price year (D-038).
    `short` is the form for a sheet with little room: the same two figures and their comparators, in fewer words."""
    nx, lt = c["comparisons"]
    if short:
        t = (f"{c['source'].split(',')[0]} compares colonoscopy schedules among carriers already known (identified at 25, perfect adherence); "
             "it has no 'not identified' arm, so it is not this decision's value and is in no total. Its optimal schedule for "
             f"{c['gene']} ({c['optimal_strategy']}) has a net monetary benefit of ")
        if nx.get("nmb_at_wtp") is not None:
            t += f"{_q_usd(nx['nmb_at_wtp'])} against the next efficient schedule ({nx['comparator']}) and "
        else:
            t += "none against a cheaper efficient schedule (it is the source's reference) and "
        t += (f"{_q_usd(lt['nmb_at_wtp'])} against the least intensive schedule ({lt['comparator']}: family-history care, rated dominated by "
              "the source). One schedule, two comparators. " + _ls.KASTRINOS_DISCOUNT_NOTE_SHORT)
        return t
    nm = lambda x: str(x).replace("colonoscopy ", "")          # "colonoscopy schedules" is said once; the strategy names then drop the word
    t = (f"{c['source'].split(' (')[0]} compares colonoscopy schedules among carriers who are already known, identified at 25, with perfect "
         "adherence, in 2019 US dollars. It has no 'not identified' arm, so it is not this decision's value and is in no total. ")
    if nx.get("nmb_at_wtp") is not None:
        t += (f"The source's optimal schedule for {c['gene']} ({nm(c['optimal_strategy'])}) against the next efficient schedule "
              f"({nm(nx['comparator'])}): {nx['dqaly']:+.3f} QALYs, {_q_usd(nx['dcost_2019'], True)}, a net monetary benefit of "
              f"{_q_usd(nx['nmb_at_wtp'])} at {_wtp_text()} per QALY in {_py_label()}, the cost restated. ")
    else:
        t += (f"The source's optimal schedule for {c['gene']} ({nm(c['optimal_strategy'])}) is its reference, so no cheaper efficient "
              "schedule exists to compare it with. ")
    t += (f"Against the least intensive schedule it lists ({nm(lt['comparator'])}, current management for a family history, which the source "
          f"rates dominated): {lt['dqaly']:+.3f} QALYs, {_q_usd(lt['dcost_2019'], True)}, a net monetary benefit of "
          f"{_q_usd(lt['nmb_at_wtp'])}. One schedule against two comparators: the figures are not interchangeable. " + _ls.KASTRINOS_DISCOUNT_NOTE_SHORT)
    return t


def not_counted_why(it: dict, n: int = 96) -> str:
    """Why an alternative model is shown beside the counted value and not counted, in a line (second reading, 2026-10-24: the payer brief and the
    genomics summary listed Bennette's $90,492 and the age-30 row's $40,160 with the class label and no reason)."""
    if it.get("cls") != eo.ALTERNATIVE:
        return ""
    w = re.sub(r"^not counted:\s*", "", str(it.get("why") or ""), flags=re.I).strip()
    if not w:
        return ""
    if "overstates the value" in w:
        w = "likely overstates the value (penetrance not corrected for ascertainment)"
    return "not counted: " + clip(w, n)


def short_cls(it: dict) -> str:
    return {eo.PRIMARY: "Primary modeled", eo.STANDARDIZED: "Once the decision arises", eo.ALTERNATIVE: "Alternative model",
            eo.FAMILY: "Cascade testing (relatives)", eo.CONDITIONAL: "Conditional", eo.NEGATIVE: "Negative",
            eo.TESTING: "Testing strategy (population)", eo.TRUE_ZERO: "True zero"}.get(it["cls"], cap(it["cls"].lower()))


#: the short names of the sources an engine-built model is made from, so that a card names them instead of printing bare PMIDs (second reading, 2026-10-24)
_SOURCE_NAMES = {"35809086": "Kang 2022", "33839100": "Kastrinos 2021", "29442300": "de Graaff 2017"}


def named_sources(src: str) -> str:
    """"PMID 35809086, PMID 33839100" as "Kang 2022 (PMID 35809086), Kastrinos 2021 (PMID 33839100)" for the sources this module knows by name."""
    return re.sub(r"PMID[: ]\s?(\d{6,9})", lambda m: (f"{_SOURCE_NAMES[m.group(1)]} (PMID {m.group(1)})" if m.group(1) in _SOURCE_NAMES
                                                         else m.group(0)), str(src or ""))


def study(m: dict, it: dict) -> str:
    """The model's study ("Guzauskas 2022 (PMID 35227606)") from its decision record's own note; the citation alone otherwise."""
    note = str(decision_record(m, it).get("note") or "")
    mm = re.match(r"\s*([A-Z][A-Za-z'\-]+(?: (?:et al\.?|and [A-Z][A-Za-z'\-]+))? (?:19|20)\d\d)\b", note)
    src = ", ".join(it.get("sources") or ())
    if not mm and str(decision_record(m, it).get("model_basis") or "") == "HYPOTHETICAL":
        return f"GenomeLens model, built here from {named_sources(src)}" if src else "GenomeLens model, built here"
    return (f"{mm.group(1)} ({src})" if src else mm.group(1)) if mm else (src or it.get("finding") or "")


METHOD_WORDS = {"PRICED_DIRECT_CEA": "a published cost-effectiveness result, transferred to this finding",
                "PRICED_OPTION_VALUE": "a published model, valued as an option on a decision that may arise",
                "DEMONSTRATED_NULL": "a measured null: a trial or guideline found no change in care",
                None: "a decision model built from published inputs", "None": "a decision model built from published inputs"}
#: the model basis of a value (econ.modeled_total.model_basis), stated on its card where it overrides the generic method wording
BASIS_WORDS = {"HYPOTHETICAL": "hypothetical, assumption-based: built here from published components, not a published model's result",
               "PUBLISHED": "published model: the source's printed outputs (restated where it prints another unit)"}
AGE_WORDS = {"AGE_SPECIFIC": "the source reports this age", "TRANSFERRED": "transferred from the source's age, not recalculated",
             "RECOMPUTED": "recomputed at this age", "HELD_NO_AGE_DEPENDENCE": "no age dependence in the model"}


#: CLASS COLORS, one set for every chart. Validated with the dataviz palette validator on the white sheet: the plane's four marker
#: colors pass all pairs (normal-vision >= 15, CVD >= 6 with the markers' numbers and keyed table as the second channel); the flow's
#: seven hues pass adjacent pairs in CLASS_ORDER. Classes without a figure are neutral grays, always named beside their band.
CLASS_COL = {eo.PRIMARY: "#108061", eo.STANDARDIZED: "#5cc59a", eo.ALTERNATIVE: "#2a78d6", eo.FAMILY: "#eb6834",
             eo.TESTING: "#6250d6", eo.CONDITIONAL: "#d99400", eo.NEGATIVE: "#8a2846", eo.TRUE_ZERO: "#a3afb5",
             eo.UNQUANTIFIED: "#c9bfa6", eo.UNRESOLVED: "#c79aa6", eo.ESTIMATED: "#d8c27a"}
KIND_COL = {"p": CLASS_COL[eo.PRIMARY], "alt": CLASS_COL[eo.ALTERNATIVE], "fam": CLASS_COL[eo.FAMILY], "neg": CLASS_COL[eo.NEGATIVE]}


def num_cls(kind: str | None) -> str:
    """The numbered badge of a plotted entry, in its marker's color; a value off the plane is neutral."""
    return {"p": "", "alt": " alt", "fam": " fam", "neg": " neg"}.get(kind or "", " o")


_IMPL_PATH = re.compile(r"\s*\((?:econ|core|risk|report|wellness|tools|data|validation)/[a-z0-9_/]+(?:\.py)?\)")


_FILE_PROV = re.compile(r"\s*\((?:[\w-]+/)+[\w.-]+\.(?:xlsx|xls|csv|tsv|json|txt|pdf)(?:,\s*SHA-256\s+[0-9a-f]{6,})?\)|,?\s*SHA-256\s+[0-9a-f]{6,}")
_BARE_KEY = re.compile(r"[a-z][a-z0-9]*(?:_[a-z0-9]+)+")


def scrub_impl(t: str) -> str:
    """An engine module named in a row's text ("... from published inputs (econ/lynch_surveillance)") is implementation, not a
    result, and a stored file's path and checksum are provenance, not the reference: neither is printed in a presentation document
    (the public findings-first applies the same rule)."""
    return _FILE_PROV.sub("", _IMPL_PATH.sub("", t))


_REPO_PATH = re.compile(r"\b(?:econ|report|core|tests|tools|research|validation|pipeline|risk|wellness|pgx|data|sources|gap_sources|"
                        r"reference)/[\w./-]+\.(?:py|md|json|csv|tsv|txt|R|xlsx|xls|pdf)\b")


def _tidy_src(t: str) -> str:
    """A source's words without the repository file it was read from ("data/LifeTable_USA_Mx_2015.csv (via DARTH)" -> "via DARTH")."""
    t = re.sub(r"\s{2,}", " ", _REPO_PATH.sub("", scrub_impl(t))).strip(" ,;\u00b7")
    m = re.fullmatch(r"\(([^()]*)\)", t)
    return m.group(1) if m else t


def source_text(x: dict, ref_chars: int) -> str:
    """An input's source as a reader cites it: its citation and the source's own words, without a bare parameter key in place of a
    source ("coi_colorectal"), the stored file behind it, or the repository path it was read from."""
    ref = str(x.get("ref") or "").strip()
    if _BARE_KEY.fullmatch(ref):
        ref = ""
    parts = (_tidy_src(str(x.get("citation") or "")), clip(_tidy_src(cite_money(ref)), ref_chars))
    return " · ".join(p_ for p_ in parts if p_)


# ── the cost-effectiveness plane ─────────────────────────────────────────────────────────────────────────────────────────────────
PLANE_CLASSES = (eo.PRIMARY, eo.ALTERNATIVE, eo.FAMILY, eo.NEGATIVE)


def plane_entries(m: dict) -> tuple[list, list]:
    """(entries, off-plane items). An entry is one numbered marker: a single result, or a group of more than three alternative
    strategies for one decision (plotted as dots, keyed once). Only like-for-like quantities are plotted: expected values per person
    with both increments stored and the cost counted (a lifetime value is its combined point, never its windows). Values once a
    decision arises, conditional values, per-patient-tested averages and person-perspective values are a different estimand: listed,
    not plotted."""
    on, off = [], []
    for it in m["items"]:
        if it.get("ent") is None or it.get("value") is None or it["cls"] == eo.TRUE_ZERO:
            continue
        if (it["cls"] in PLANE_CLASSES and not eo._person(it) and it.get("dq") is not None and it.get("dc") is not None
                and it.get("dc_counted", True)):
            on.append(it)
        else:
            off.append(it)
    by_dec = {}
    for it in on:
        if it["cls"] == eo.ALTERNATIVE and it.get("decision_key"):
            by_dec.setdefault(it["decision_key"], []).append(it)
    entries, used = [], set()
    rank = {eo.PRIMARY: 0, eo.FAMILY: 1, eo.ALTERNATIVE: 2, eo.NEGATIVE: 3}
    for it in sorted(on, key=lambda i: (rank[i["cls"]], -abs(float(i["value"])))):
        if id(it) in used:
            continue
        grp = by_dec.get(it.get("decision_key")) if it["cls"] == eo.ALTERNATIVE else None
        if grp and len(grp) > 3:
            used.update(id(x) for x in grp)
            entries.append({"group": sorted(grp, key=lambda x: float(x["value"])), "it": grp[0]})
        else:
            used.add(id(it))
            entries.append({"group": None, "it": it})
    for n, e in enumerate(entries, 1):
        e["n"] = n
    return entries, off


def _nice(span: float) -> float:
    if span <= 0:
        return 1.0
    raw = span / 4.0
    p = 10 ** math.floor(math.log10(raw))
    for k in (1, 2, 2.5, 5, 10):
        if raw <= k * p:
            return k * p
    return 10 * p


def _tick_cost(v: float) -> str:
    """A cost axis label without a currency sign ("10k", "-2.5k", "250")."""
    a = abs(v)
    s = "-" if v < 0 else ""
    if a >= 1e6:
        return f"{s}{a / 1e6:g}M"
    if a >= 1e3:
        return f"{s}{a / 1e3:g}k"
    return f"{s}{a:g}"


def _tick_q(v: float) -> str:
    return f"{v:g}" if abs(v) >= 1e-3 or v == 0 else f"{v:.1e}"


def _panel_svg(pts: list, w: int, h: int, title: str = "") -> str:
    """One plane: pts = [(n, dq, dc, kind)]; axes through the origin; the $100,000-per-QALY line; quadrants named."""
    if not pts:
        return ""
    xs = [p[1] for p in pts] + [0.0]
    ys = [p[2] for p in pts] + [0.0]
    x0, x1 = min(xs), max(xs)
    y0, y1 = min(ys), max(ys)
    if x1 - x0 == 0:
        x1 += 1e-3
    if y1 - y0 == 0:
        y1 += 1.0
    px, py = (x1 - x0) * 0.16, (y1 - y0) * 0.18
    x0, x1, y0, y1 = x0 - px, x1 + px, y0 - py, y1 + py
    L, R, T, B = 54, 12, 14 + (16 if title else 0), 30
    X = lambda v: L + (v - x0) / (x1 - x0) * (w - L - R)
    Y = lambda v: h - B - (v - y0) / (y1 - y0) * (h - T - B)
    out = [f'<svg viewBox="0 0 {w} {h}" width="{w}" height="{h}" xmlns="http://www.w3.org/2000/svg" role="img" '
           f'aria-label="Cost-effectiveness plane">']
    if title:
        out.append(f'<text x="{L}" y="13" font-size="10.5" font-weight="700" fill="#5a6b74">{_E(title)}</text>')
    # the region the threshold accepts: below the line, right of the vertical axis
    xa = max(0.0, x0)
    ex = min(x1, y1 / WTP)                       # where the threshold line leaves the panel (top edge, or right edge)
    poly = [(X(xa), Y(max(y0, WTP * xa))), (X(ex), Y(WTP * ex))]
    if ex < x1:
        poly.append((X(x1), Y(y1)))              # past its exit, everything right of the line is below it
    poly += [(X(x1), Y(y0)), (X(xa), Y(y0))]
    out.append('<polygon points="' + " ".join(f"{a:.1f},{b:.1f}" for a, b in poly) + '" fill="#eef7f3"/>')
    # grid and ticks
    sx, sy = _nice(x1 - x0), _nice(y1 - y0)
    t = math.ceil(x0 / sx) * sx
    while t <= x1 + 1e-12:
        out.append(f'<line x1="{X(t):.1f}" y1="{T}" x2="{X(t):.1f}" y2="{h - B}" stroke="#eef1f2"/>'
                   f'<text x="{X(t):.1f}" y="{h - B + 13}" font-size="9.5" fill="#93a1aa" text-anchor="middle">{_tick_q(round(t, 10))}</text>')
        t += sx
    t = math.ceil(y0 / sy) * sy
    while t <= y1 + 1e-9:
        out.append(f'<line x1="{L}" y1="{Y(t):.1f}" x2="{w - R}" y2="{Y(t):.1f}" stroke="#eef1f2"/>'
                   f'<text x="{L - 6}" y="{Y(t) + 3:.1f}" font-size="9.5" fill="#93a1aa" text-anchor="end">{_tick_cost(round(t, 6))}</text>')
        t += sy
    # axes through the origin
    out.append(f'<line x1="{X(0):.1f}" y1="{T}" x2="{X(0):.1f}" y2="{h - B}" stroke="#7d8b92" stroke-width="1.2"/>'
               f'<line x1="{L}" y1="{Y(0):.1f}" x2="{w - R}" y2="{Y(0):.1f}" stroke="#7d8b92" stroke-width="1.2"/>')
    # the threshold line, clipped to the panel
    segs = []
    for xv in (x0, x1):
        segs.append((xv, WTP * xv))
    (ax, ay), (bx, by) = segs
    if ay < y0:
        ax, ay = y0 / WTP, y0
    if ay > y1:
        ax, ay = y1 / WTP, y1
    if by > y1:
        bx, by = y1 / WTP, y1
    if by < y0:
        bx, by = y0 / WTP, y0
    if x0 <= ax <= x1 and x0 <= bx <= x1:
        out.append(f'<line x1="{X(ax):.1f}" y1="{Y(ay):.1f}" x2="{X(bx):.1f}" y2="{Y(by):.1f}" stroke="#41505c" '
                   f'stroke-width="1.4" stroke-dasharray="6 4"/>')
    # QUADRANT NAMES, only where the quadrant has room and no marker sits on the label
    left_w, right_w = X(0) - L, (w - R) - X(0)
    top_h, bot_h = Y(0) - T, (h - B) - Y(0)
    q = [("More health, more cost", w - R - 4, T + 11, "end", right_w, top_h),
         ("More health, lower cost", w - R - 4, h - B - 6, "end", right_w, bot_h),
         ("Less health, more cost", L + 4, T + 11, "start", left_w, top_h),
         ("Less health, lower cost", L + 4, h - B - 6, "start", left_w, bot_h)]
    for txt, qx, qy, anc, room_w, room_h in q:
        tw = len(txt) * 4.9
        if room_w < tw + 16 or room_h < 18:
            continue
        bx0, bx1 = (qx - tw, qx) if anc == "end" else (qx, qx + tw)
        if any(bx0 - 12 <= X(pq) <= bx1 + 12 and qy - 20 <= Y(pc) <= qy + 20 for _, pq, pc, _k in pts):
            continue
        out.append(f'<text x="{qx}" y="{qy}" font-size="9" fill="#a7b3b9" text-anchor="{anc}" letter-spacing=".4">{txt}</text>')
    # markers
    col = {"p": (KIND_COL["p"], KIND_COL["p"], "#fff"), "fam": ("#fff", KIND_COL["fam"], "#b2471b"),
           "alt": ("#fff", KIND_COL["alt"], "#1f5fae"), "neg": ("#fff", KIND_COL["neg"], KIND_COL["neg"]),
           "dot": ("#9cc0e8", "#9cc0e8", "#fff")}
    placed = []
    for n, dq, dc, kind in pts:
        f, s, tc = col[kind]
        cx, cy = X(dq), Y(dc)
        if kind == "dot":
            out.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="3.4" fill="{f}" stroke="{s}"/>')
            continue
        # A MARKER ON TOP OF ANOTHER (two decisions with nearly the same increments) moves aside, by a marker's width at a time,
        # with a leader back to its true point, so every number stays readable
        mx, my, step = cx, cy, 0
        while any((mx - px_) ** 2 + (my - py_) ** 2 < 19.5 ** 2 for px_, py_ in placed) and step < 12:
            step += 1
            k = (step + 1) // 2
            mx = cx + (21 * k if step % 2 else -21 * k)
            if mx > w - R - 10 or mx < L + 10:
                mx, my = cx, cy - 21 * k
        if (mx, my) != (cx, cy):
            out.append(f'<line x1="{cx:.1f}" y1="{cy:.1f}" x2="{mx:.1f}" y2="{my:.1f}" stroke="{s}" stroke-width="1"/>'
                       f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="2.6" fill="{s}"/>')
        placed.append((mx, my))
        out.append(f'<circle cx="{mx:.1f}" cy="{my:.1f}" r="9.5" fill="{f}" stroke="{s}" stroke-width="1.8"/>'
                   f'<text x="{mx:.1f}" y="{my + 3.4:.1f}" font-size="10" font-weight="800" fill="{tc}" text-anchor="middle">{n}</text>')
    # THE AXIS LABEL FITS THE AXIS (second reading, 2026-10-24: on the short plane of the six-page report the rotated label was longer than the
    # axis and its first letters were clipped)
    _av = h - T - B
    _ylab = f"Incremental cost, {_py_label()}" if _av >= 142 else f"Cost, {_py_label()}" if _av >= 84 else "Cost, USD"
    out.append(f'<text x="{w - R}" y="{h - 2}" font-size="9.5" fill="#5a6b74" text-anchor="end">Incremental QALYs per person</text>'
               f'<text x="10" y="{T + (h - T - B) / 2:.0f}" font-size="9.5" fill="#5a6b74" text-anchor="middle" '
               f'transform="rotate(-90 10 {T + (h - T - B) / 2:.0f})">{_ylab}</text>')
    out.append("</svg>")
    return "".join(out)


def _kind(e) -> str:
    """The marker of an entry: primary (filled), cascade, alternative, negative."""
    it = e["it"]
    if e["group"]:
        return "alt"
    if float(it["value"]) < 0:
        return "neg"
    return {eo.PRIMARY: "p", eo.FAMILY: "fam"}.get(it["cls"], "alt")


def ce_plane_html(m: dict, fig_no: int, table_no: int, cap_rows: int = 6, height: int = 268, *,
                  more_where: str = "plotted in the HEOR technical dossier", off_where: str = "listed on page 2") -> tuple[str, int]:
    """(Figure: the plane, plus its keyed table; estimated px height). "" when nothing can be plotted."""
    entries, off = plane_entries(m)
    if not entries:
        return "", 0
    entries = entries[:cap_rows]
    pts = []
    for e in entries:
        if e["group"]:
            pts += [(e["n"], float(x["dq"]), float(x["dc"]), "dot") for x in e["group"]]
            hi = max(e["group"], key=lambda x: float(x["value"]))
            pts.append((e["n"], float(hi["dq"]), float(hi["dc"]), "alt"))
        else:
            it = e["it"]
            pts.append((e["n"], float(it["dq"]), float(it["dc"]), _kind(e)))
    # CROWDING: a value hundreds of times smaller than the largest collapses onto the origin; it gets its own zoomed panel
    big = max(abs(p[1]) for p in pts) or 1.0
    small = [p for p in pts if abs(p[1]) < big / 40 and abs(p[2]) < max(abs(q[2]) for q in pts) / 15]
    if small and len(small) < len(pts):
        main = _panel_svg(pts, 500, height)
        inset = _panel_svg(small, 318, height, title="Zoomed near the origin")
        svg = f'<div style="display:flex;gap:10px;margin-top:6px">{main}{inset}</div>'
    else:
        svg = f'<div style="margin-top:6px">{_panel_svg(pts, 826, height)}</div>'
    rows = []
    for e in entries:
        it = e["it"]
        cls_kind = _kind(e)
        badge = f'<span class="ev-num{num_cls(cls_kind)}">{e["n"]}</span>'
        if e["group"]:
            lo, hi = e["group"][0], e["group"][-1]
            badges = sorted({lo["badge"], hi["badge"]} - {""})
            rows.append(f'<tr{_ea.row(lo["ent"], hi["ent"])}><td class="k">{badge}</td><td><b>{_E(short_cls(it))}</b>: {_E(it["finding"])}'
                        f'<span class="s">{len(e["group"])} strategies for one decision · '
                        + " ".join(f'<span class="er-badge">{_E(b)}</span>' for b in badges) + '</span></td>'
                        f'<td class="n" colspan="2">each its own point</td>'
                        f'<td class="n{money_cls(hi["value"])}">{_ea.anchor(lo["ent"], eo._m(lo["value"]))}<span class="s">to '
                        f'{_ea.anchor(hi["ent"], eo._m(hi["value"]))}</span></td></tr>')
            continue
        rows.append(f'<tr{_ea.row(it["ent"])}><td class="k">{badge}</td><td><b>{_E(short_cls(it))}</b>: {_E(it["finding"])}'
                    f'<span class="s">{_E(clip(cap(ctx(it).get("intervention") or it.get("decision") or ""), 70))}'
                    + f' · <span class="er-badge">{_E(it["badge"])}</span></span>{_gl(it.get("row"), short=True)}</td>'
                    f'<td class="n">{float(it["dq"]):+.4g}</td>'
                    f'<td class="n">{eo._dc_html(it)}</td>'
                    f'<td class="n{money_cls(it["value"])}">{_ea.anchor(it["ent"], eo._m(it["value"]))}</td></tr>')
    more = len(plane_entries(m)[0]) - len(entries)
    offn = len(off)
    body = (f'<div class="ev-fig"><div class="ev-figh"><h3>Where each modeled decision falls</h3>'
            f'<span class="no">Figure {fig_no}</span></div>{svg}'
            '<div class="ev-legend">' + "".join(
                f'<span><i class="{"f" if k == "p" else ""}" style="color:{KIND_COL[k]}"></i>{lab}</span>' for k, lab in (
                    ("p", "primary modeled"), ("fam", "cascade testing (relatives)"), ("alt", "alternative model"), ("neg", "negative"))
                if any(_kind(e) == k for e in entries))
            + f'<span>- - - {_wtp_text()} per QALY: below the line and right of the axis is cost-effective at that threshold</span></div>'
            f'<table class="ev-t"><colgroup><col style="width:5%"><col style="width:53%"><col style="width:12%"><col style="width:14%">'
            f'<col style="width:16%"></colgroup><thead><tr><th>No.</th><th>Table {table_no}. The plotted values</th>'
            '<th style="text-align:right">ΔQALY</th><th style="text-align:right">ΔCost</th><th style="text-align:right">NMB</th></tr>'
            f'</thead><tbody>{"".join(rows)}</tbody></table>'
            f'<p class="ev-cap">Each point is a different decision (own comparator, population, horizon); no two are added.'
            + (f' {more} further value{"s are" if more > 1 else " is"} {more_where}.' if more > 0 else "")
            + (f' Not plotted ({offn}): values once a decision arises, conditional values and per-person-tested averages are a different '
               f'estimand, {off_where}.' if offn else "") + '</p></div>')
    est = height + 32 + 30 + 34 + sum(40 for _ in entries) + 60
    return body, est


# ── cost per QALY gained, calculated beside the engine's own statement ──────────────────────────────────────────────────────────
def icer_of(it: dict) -> tuple:
    """(ratio, why not): cost per QALY gained calculated from the value's own incremental cost and QALYs, the two components of its
    entity (so the audit can check it). A ratio exists only for a gain in health at a higher counted cost; every other case says why not
    in the words of the case, never a placeholder. `why` is a verb phrase that follows its subject ("this value ...")."""
    ent = it.get("ent")
    dq, dc = it.get("dq"), it.get("dc")
    if ent is None or not {"DELTA_COST_2019_USD", "DELTA_QALY"} <= set(dict(ent.components)):
        return None, "does not store both its cost and QALY terms"
    if dq is None or dc is None or not it.get("dc_counted", True) or eo._person(it):
        return None, "states no counted cost change to calculate one from"
    dq, dc = float(dq), float(dc)
    if dq <= 0:
        return None, "gains no QALY, so no ratio applies"
    if dc <= 0:
        return None, "gains health at lower or equal cost (it dominates its comparator), so none is needed"
    return dc / dq, ""


def icer_cell_html(it: dict) -> str:
    """The cost-per-QALY cell of a model card: the calculated ratio, anchored for the audit, or why there is none."""
    r, why = icer_of(it)
    if r is None:
        return _E("This value " + why)
    side = "below" if r < WTP else "above"
    return f'<b>{_ea.derived_ratio(it["ent"], _E(f"${r:,.0f}"))}</b> per QALY gained, {side} the {_wtp_text()} threshold'


def cost_per_qaly_html(m: dict) -> str:
    """The engine stores no cost-per-QALY ratio; beside that statement, the ratio calculated from the lead value's own incremental
    cost and QALYs (its entity's components, so the audit checks it), or why there is none. (project, 2026-10-23: "keep the 'no cost
    per QALY' but then right next to it I want to see the calculated value")."""
    h = m.get("headline")
    lead = "Cost per QALY gained: the engine stores none"
    if not h:
        return _E(lead + ", and no modeled value leads this genome to calculate one from.")
    icer, why = icer_of(h)
    if icer is None:
        return _E(lead + "; the lead value " + why + ".")
    side = "below" if icer < WTP else "above"
    return (_E(lead + "; from the lead value's own incremental cost and QALYs it is ")
            + f'<b>{_ea.derived_ratio(h["ent"], _E(f"${icer:,.0f}"))}</b>'
            + _E(f" per QALY gained, {side} the {_wtp_text()} threshold."))


# ── who each value accrues to ────────────────────────────────────────────────────────────────────────────────────────────────────
def stakeholder_html(m: dict, where: str = "on page 2") -> str:
    """Four tiles, each from the ledger's own beneficiary and arm fields: the person, the change in health-care cost in the model's
    own perspective, relatives, the population. Never added."""
    h = m["headline"]
    prim = h or next((i for i in m["items"] if i["cls"] == eo.PRIMARY and i.get("ent") is not None and i.get("value") is not None), None)
    tiles = []
    if prim is not None and prim.get("dq") is not None:
        tiles.append(f'<div{_ea.row(prim["ent"])}><span class="k">To the person</span><span class="v">{float(prim["dq"]):+.4g} QALYs</span>'
                     f'<span class="s">NMB {_ea.anchor(prim["ent"], eo._m(prim["value"]))} '
                     f'<span class="er-badge">{_E(prim["badge"])}</span></span></div>')
    elif prim is not None:
        tiles.append('<div><span class="k">To the person</span><span class="v na">No health effect stated</span>'
                     '<span class="s">The primary modeled value\'s model states no QALY change.</span></div>')
    else:
        tiles.append('<div><span class="k">To the person</span><span class="v na">No primary modeled value</span>'
                     f'<span class="s">Each finding is classed with its reason {_E(where)}.</span></div>')
    if prim is not None and prim.get("dc") is not None and prim.get("dc_counted", True) and not eo._person(prim):
        persp = str(prim.get("setting") or "not stated")
        who = "the payer" if "payer" in persp.lower() else "health care"
        tiles.append(f'<div{_ea.row(prim["ent"])}><span class="k">Cost to {who}</span><span class="v">{eo._dc_html(prim)}</span>'
                     f'<span class="s">In the source model (perspective: {_E(eo.persp_label(persp))}), {_py_label()} '
                     f'<span class="er-badge">{_E(prim["badge"])}</span></span></div>')
    else:
        tiles.append('<div><span class="k">Cost to health care</span><span class="v na">Not stated</span>'
                     '<span class="s">No counted cost change is stored for a lead value.</span></div>')
    fam = next((i for i in m["items"] if i["cls"] == eo.FAMILY and i.get("ent") is not None and i.get("value") is not None), None)
    if fam is not None:
        tiles.append(f'<div{_ea.row(fam["ent"])}><span class="k">To relatives</span><span class="v">{_ea.anchor(fam["ent"], eo._m(fam["value"]))}</span>'
                     f'<span class="s">Cascade testing, NMB <span class="er-badge">{_E(fam["badge"])}</span></span></div>')
    else:
        tiles.append('<div><span class="k">To relatives</span><span class="v na">None modeled</span>'
                     '<span class="s">No cascade-testing value is modeled for this genome.</span></div>')
    ts = next((i["ts"] for i in m["items"] if i["cls"] == eo.TESTING and i.get("ts") and
               i["ts"].get("nmb_per_patient_tested") is not None), None)
    if ts is not None:
        # a value computed for one age is labeled with it, and the verdict at the person's age goes beside it (L4-02)
        per = f"per {ts['value_age']:g}-year-old screened" if ts.get("value_age") is not None else "per person tested"
        at = ("" if ts.get("sign_at_wtp") is None or ts.get("age") is None or float(ts["age"]) == float(ts.get("value_age") or -1) else
              f"; at {float(ts['age']):g}, " + ("cost-effective" if ts["sign_at_wtp"] > 0 else "not cost-effective")
              + " by the source's own results")
        tiles.append(f'<div{_ea.ILLUSTRATIVE}><span class="k">To the population</span><span class="v">{eo._m(ts["nmb_per_patient_tested"])}</span>'
                     f'<span class="s">POPULATION TESTING STRATEGY: NMB {per}; not this genome\'s value{at}</span></div>')
    else:
        tiles.append('<div><span class="k">To the population</span><span class="v na">Not modeled</span>'
                     '<span class="s">No population testing result with a per-person value is stored.</span></div>')
    return ('<div class="ev-who">' + "".join(tiles) + '</div><p class="ev-cap">Each tile accrues to a different beneficiary, as the '
            'engine\'s record assigns it; the four are never added.</p>')


# ── population evidence ──────────────────────────────────────────────────────────────────────────────────────────────────────────
def _population_block(it: dict, n_chars: int | None, with_figure: bool, label_chars: int | None) -> str:
    t = it["ts"]
    per = f"Per {t['value_age']:g}-year-old screened" if t.get("value_age") is not None else "Per person tested"
    fig = (f' {per}: {float(t["dqaly"]):+.4g} QALYs, {("+" if float(t["dcost_2019"]) > 0 else "")}'
           f'{eo._m(t["dcost_2019"])} ({t.get("dcost_price_year") or _price_year()} USD), net monetary benefit '
           f'{eo._m(t["nmb_per_patient_tested"])}.' + (f' {t["age_verdict"]}' if t.get("age_verdict") else "")
           if t.get("nmb_per_patient_tested") is not None and t.get("dqaly") is not None and t.get("dcost_2019") is not None else "")
    fig = fig if with_figure else ""
    txt = (clip(t.get("printed") or "", n_chars) if n_chars else str(t.get("printed") or "")).rstrip()
    if txt and txt[-1] not in ".!?\u2026":
        txt += "."
    lab = str(t.get("label") or it["finding"])
    lab = clip(lab, label_chars) if label_chars else lab
    return (f'<div class="ev-pop"{_ea.ILLUSTRATIVE}><b>POPULATION TESTING STRATEGY: {_E(lab)}.</b> '
            f'{link_citations(_E(cite_money(txt)))}{_E(fig)} A population average, not this '
            f'genome\'s value; never added to any total.</div>')


def population_html(m: dict, cap_n: int = 2, n_chars: int | None = 330, with_figure: bool = True, label_chars: int | None = None) -> str:
    """Every population testing strategy that applies to the genome (project rule: nothing hidden). The first cap_n lead, in the stored
    ranking, in the page's own compact form; the rest follow under "Other strategies that apply" with their full text, figures and
    labels, so a strategy never drops off a page because another one ranks above it."""
    items = [i for i in m["items"] if i["cls"] == eo.TESTING and i.get("ts")]
    out = [_population_block(i, n_chars, with_figure, label_chars) for i in items[:cap_n]]
    rest = items[cap_n:]
    if rest:
        out.append('<div class="er-h3">Other strategies that apply</div>')
        out += [_population_block(i, None, True, None) for i in rest]
    return "".join(out)


# ── the inputs behind a value ────────────────────────────────────────────────────────────────────────────────────────────────────
def _is_flag(x: dict) -> bool:
    if str(x.get("name") or "").lower().startswith("comparator:") and str(x.get("tier")) == "assumption":
        return True                     # a stated comparator is text, not a number (second reading, 2026-10-23: "Comparator: no surveillance 0")
    try:
        v = float(x.get("value"))
    except (TypeError, ValueError):
        return True
    return v == 1.0 and not x.get("unit") and str(x.get("tier")) == "assumption" and len(str(x.get("name") or "")) > 36


def input_value(x: dict) -> str:
    if _is_flag(x):
        return "&mdash;"
    try:
        v = float(x.get("value"))
    except (TypeError, ValueError):
        v = None
    if v is not None and v == int(v) and 1900 <= v <= 2100 and (str(int(v)) in str(x.get("name") or "")
                                                               or "year" in str(x.get("name") or "").lower()):
        return _E(str(int(v)))                    # a year (a life table's, a price index's), not a count
    if str(x.get("unit") or "").lower() == "usd":
        return _E(f"{fmt_num(x.get('value'))} USD")
    return _E(fmt_num(x.get("value")))


def tier_bar_html(d: dict) -> str:
    from collections import Counter
    c = Counter(str(x.get("tier") or "") for x in d.get("inputs") or ())
    n = sum(c.values())
    if not n:
        return ""
    seg = "".join(f'<span class="{t}" style="width:{c[t] / n * 100:.1f}%"></span>' for t in ("published", "derived", "assumption") if c[t])
    lab = ", ".join(f"{c[t]} {t}{'s' if t == 'assumption' and c[t] > 1 else ''}" for t in ("published", "derived", "assumption") if c[t])
    return (f'<div class="ev-tierbar">{seg}</div><div class="ev-cap" style="margin-top:2px">{n} input{"s" if n > 1 else ""} by evidence '
            f'tier: {_E(lab)}</div>')


def inputs_table_html(d: dict, table_no: int | None = None, title: str = "", max_rows: int | None = None,
                      ref_chars: int = 110, name_chars: int = 200) -> str:
    ins = list(d.get("inputs") or ())
    if not ins:
        return ""
    more = len(ins) - max_rows if max_rows and len(ins) > max_rows else 0
    ins = ins[:max_rows] if max_rows else ins
    rows = []
    for x in ins:
        src = source_text(x, ref_chars)
        rows.append(f'<tr><td>{_E(clip(cap(cite_money(x.get("name"))), name_chars))}</td><td class="n">{input_value(x)}</td>'
                    f'<td><span class="ev-tier {_E(x.get("tier"))}">{_E(x.get("tier"))}</span></td>'
                    f'<td>{link_citations(_E(src)) or "&mdash;"}</td></tr>')
    head = (f'<th>{"Table " + str(table_no) + ". " if table_no else ""}{_E(title or "Input")}</th>' if (table_no or title) else "<th>Input</th>")
    return ('<table class="ev-t"><colgroup><col style="width:38%"><col style="width:13%"><col style="width:13%"><col style="width:36%">'
            f'</colgroup><thead><tr>{head}<th style="text-align:right">Value</th><th>Evidence tier</th><th>Source</th></tr></thead>'
            f'<tbody>{"".join(rows)}</tbody></table>'
            + (f'<p class="ev-cap">and {more} more input{"s" if more != 1 else ""}, each with its tier and source in the HEOR technical '
               'dossier.</p>' if more else ""))


def inputs_est(d: dict) -> int:
    return 34 + sum(30 if len(str(x.get("ref") or "")) < 60 else 44 for x in d.get("inputs") or ())


# ── a model card (the HEOR dossier) ──────────────────────────────────────────────────────────────────────────────────────────────
def _dims_html(it: dict) -> str:
    dims = ((it.get("row") or {}).get("qualification_detail") or {}).get("dimensions") or ()
    out = []
    for d in dims:
        st = str(d.get("status") or "")
        k = "ok" if st == "evidence_qualified" else "as" if st == "assumption_driven" else "un"
        detail = str(d.get("detail") or "")
        # HV-57: the detail stays in the tooltip until it is written in reader words; it carries engine vocabulary ("ledger"), which no
        # edition may print (`tests/unit/test_economic_editions.py`). Left for the economics lane.
        out.append(f'<span class="ev-dim {k}" title="{_E(detail)}">{_E(str(d.get("dimension") or "").replace("_", " "))}: '
                   f'{_E(st.replace("_", " "))}</span>')
    return '<div class="ev-dims">' + "".join(out) + '</div>' if out else ""


CARD_NAME, CARD_REF = 104, 150        # a dossier input's name and source, nearly always whole (longest name 104 characters)


def _src(x: dict) -> str:
    return source_text(x, CARD_REF)


def _row_px(x: dict) -> int:
    """A dossier inputs row, measured: ~15.4px a line, the name at ~48 characters a line and the source at ~45."""
    name = clip(cap(cite_money(x.get("name"))), CARD_NAME)
    lines = max(1, -(-len(name) // 50), -(-len(_src(x)) // 47))
    return int(lines * 15.4) + 15


def _inputs_rows(ins: list) -> str:
    rows = []
    for x in ins:
        src = _src(x)
        rows.append(f'<tr><td>{_E(clip(cap(cite_money(x.get("name"))), CARD_NAME))}</td><td class="n">{input_value(x)}</td>'
                    f'<td><span class="ev-tier {_E(x.get("tier"))}">{_E(x.get("tier"))}</span></td>'
                    f'<td>{link_citations(_E(src)) or "&mdash;"}</td></tr>')
    return ('<table class="ev-t"><colgroup><col style="width:38%"><col style="width:13%"><col style="width:13%"><col style="width:36%">'
            '</colgroup><thead><tr><th>Input</th><th style="text-align:right">Value</th><th>Evidence tier</th><th>Source</th></tr></thead>'
            f'<tbody>{"".join(rows)}</tbody></table>')


CARD_INPUTS = 7          # inputs on the card itself at most; the rest continue on cards of their own
CARD_MAX = 960           # the tallest card a dossier sheet holds
#: a card's fixed parts, measured on the 50 public genomes' rendered dossiers (2026-10-22): padding, borders and margins 69px, the
#: qualification chips 47px; the inputs block adds the tier bar, the table's margins and its head (76px)
CARD_BASE, CARD_INPUTS_PX = 69 + 47, 54 + 22


#: the facts of a model card, three to a row: the long ones (decision, population, age, unit) span two of the grid's four columns
CARD_FACT_CHARS = {2: 240, 1: 110}


def _facts_px(facts: list) -> int:
    """The facts grid, measured: a two-column cell holds ~70 characters a line, a one-column cell ~31; each row is its tallest cell."""
    px, row, cols = 0, [], 0
    for k, v, span in facts:
        row.append(-(-len(v) // (70 if span == 2 else 31)) or 1)
        cols += span
        if cols >= 4:
            px += 13 + max(row) * 15.4 + 6
            row, cols = [], 0
    return int(px)


def _card_facts(it: dict, d: dict, c: dict) -> list:
    """A model card's facts as (label, text, span): the long ones span two of the grid's four columns; each clipped to its cell
    (CARD_FACT_CHARS, whole in practice)."""
    ab = d.get("age_basis") or {}
    # a row whose label is the decision itself (no phenotype to name) carries it as the finding: the card states it as the decision
    facts = [("Decision", cap(c.get("intervention") or it.get("decision") or it.get("finding") or "not stated"), 2),
             ("Comparator", cap(it.get("comparator") or "not stated"), 1),
             ("Perspective", cap(scrub_impl(eo.persp_stated(it.get("setting"), bare=True))), 1),
             ("Population", cap(c.get("population") or "not stated"), 2), ("Horizon", cap(it.get("horizon") or "not stated"), 1),
             ("Discounting", f"{float(c['source_discount_rate']) * 100:g}% a year" if c.get("source_discount_rate") is not None else "As the source", 1),
             ("Age", cap((AGE_WORDS.get(ab.get("class"), "") + (f": {ab['note']}" if ab.get("note") else "")) or "; ".join(it.get("conditions") or ()) or "not stated"), 2),
             ("Price year", f"Source {c.get('source_price_year')}, restated to {_py_label()}" if c.get("source_price_year") else cap(eo._price_note(it)), 1),
             ("Method", cap(BASIS_WORDS.get(d.get("model_basis")) or METHOD_WORDS.get(d.get("method"), METHOD_WORDS[None])), 1),
             ("Valued per", cap(c.get("per") or it.get("unit") or "person"), 2),
             ("Penetrance", cap(d.get("penetrance_basis") or "not stated"), 1), ("Stage", cap(c.get("stage") or "not stated"), 1)]
    if d.get("published_strategy_comparison"):
        facts.append(("Secondary comparison", "Kastrinos 2021: schedules among known carriers, in the validation section; not this "
                                              "decision's value, in no total", 2))
    return [(k, clip(cite_money(v), CARD_FACT_CHARS[sp]), sp) for k, v, sp in facts]


def model_card_parts(m: dict, it: dict, n: int, group: list | None = None, kind: str | None = None) -> list:
    """[(html, est px)] for one modeled value: the card, and an "inputs, continued" card when it has more than CARD_INPUTS inputs.
    kind: its marker on the plane (p, alt, fam, neg), so the card's number wears the marker's color; None for a value off the plane."""
    d = decision_record(m, it)
    c = ctx(it)
    if group:
        rows = "".join(f'<tr{_ea.row(x["ent"])}><td>{_E(clip(cap(ctx(x).get("intervention") or x.get("decision") or ""), 90))}'
                       f' <span class="er-badge">{_E(x["badge"])}</span>{_gl(x.get("row"), short=True)}</td><td class="n">{float(x["dq"]):+.4g}</td>'
                       f'<td class="n">{eo._dc_html(x)}</td><td class="n{money_cls(x["value"])}">{_ea.anchor(x["ent"], eo._m(x["value"]))}</td></tr>'
                       for x in group)
        h = (f'<div class="ev-card"><div class="hd"><div class="t"><span class="ev-num{num_cls(kind or "alt")}">{n}</span> {_E(short_cls(it))}: '
             f'{_E(it["finding"])}<small>{len(group)} strategies for one decision, each against {_E(it.get("comparator") or "its comparator")}'
             f'; {link_citations(_E(study(m, it)))}</small></div></div>'
             '<table class="ev-t"><colgroup><col style="width:52%"><col style="width:14%"><col style="width:17%"><col style="width:17%">'
             '</colgroup><thead><tr><th>Strategy</th><th style="text-align:right">ΔQALY</th><th style="text-align:right">ΔCost</th>'
             f'<th style="text-align:right">NMB</th></tr></thead><tbody>{rows}</tbody></table></div>')
        return [(h, 118 + 32 * len(group))]
    facts = _card_facts(it, d, c)
    grid = "".join(f'<div{" class=\"w2\"" if sp == 2 else ""}><span class="k">{_E(k)}</span>{_E(v)}</div>' for k, v, sp in facts)
    wins = it.get("windows") or ()
    res = (f'<div class="ev-grid" style="grid-template-columns:repeat(4,1fr)">'
           f'<div><span class="k">ΔQALY</span>{_E(eo._dq_txt(it.get("dq")))}</div>'
           f'<div><span class="k">ΔCost</span>{eo._dc_html(it)}</div>'
           f'<div><span class="k">Net monetary benefit</span>{_ea.anchor(it["ent"], eo._m(it["value"]))} '
           f'<span class="er-badge">{_E(it["badge"])}</span></div>'
           + (f'<div><span class="k">5th to 95th percentile</span>{_ea.anchor(it["ent"], eo._m(it["p5"]), component="PSA_P05")} to '
              f'{_ea.anchor(it["ent"], eo._m(it["p95"]), component="PSA_P95")}</div>'
              if it.get("p5") is not None and it.get("p95") is not None and eo._m(it["p5"]) != eo._m(it["p95"]) else
              '<div><span class="k">Uncertainty</span>no draws stored</div>')
           + ((f'<div style="grid-column:1/-1"><span class="k">Lifetime value, its two windows</span>' + " + ".join(
               f'{_ea.anchor(w[2], eo._m(w[1]))} ({_E(w[0])})' for w in wins) + ', each counted once</div>') if wins else "")
           + f'<div style="grid-column:1/-1"><span class="k">Cost per QALY gained</span>{icer_cell_html(it)}</div>'
           + '</div>')
    ins = list(d.get("inputs") or ())
    note = str(d.get("note") or "")
    note_h = (f'<p class="ev-cap">{link_citations(_E(cap(clip(cite_money(note), 300))))}</p>' if note else "")
    kind = kind or ("p" if it["cls"] == eo.PRIMARY else None)
    head = (f'<div class="hd"><div class="t"><span class="ev-num{num_cls(kind)}">{n}</span> '
            f'{_E(short_cls(it))}: {_E(it["finding"])}<small>{link_citations(_E(study(m, it)))}</small></div>'
            f'<div class="v{money_cls(it["value"])}">{_ea.anchor(it["ent"], eo._m(it["value"]))}</div></div>')
    title = f"{short_cls(it)}: {it['finding']}"
    hd = 30 + 24 * -(-len(title) // 70) + 19 * max(0, -(-len(study(m, it)) // 95) - 1)
    b = len(it.get("badge") or "")
    res_px = (29 if b <= 12 else 44 if b <= 26 else 56) + (34 if wins else 0) + 29       # the cost-per-QALY line
    note_px = -(-len(clip(cite_money(note), 300)) // 150) * 16.5 if note else 0
    fixed = CARD_BASE + hd + res_px + _facts_px(facts) + 12
    # the card holds the inputs that fit one sheet (at most CARD_INPUTS); the rest continue on cards of their own, each within a sheet
    first, acc = [], fixed + CARD_INPUTS_PX + 16
    for x in ins:
        if len(first) >= CARD_INPUTS or acc + _row_px(x) > CARD_MAX:
            break
        first.append(x)
        acc += _row_px(x)
    rest = ins[len(first):]

    def more(k):
        return f'<p class="ev-cap">{k} more input{"s continue" if k > 1 else " continues"} on the next card.</p>'
    card = (f'<div class="ev-card"{_ea.row(it["ent"], *(w[2] for w in wins))}>{head}{res}<div class="ev-grid">{grid}</div>{_dims_html(it)}'
            + (f'<div style="margin-top:8px">{tier_bar_html(d)}</div>' if ins else "")
            + (_inputs_rows(first) if first else "") + (more(len(rest)) if rest else note_h) + '</div>')
    parts = [(card, int(fixed + (CARD_INPUTS_PX + sum(_row_px(x) for x in first) if first else 0) + (16 if rest else note_px)))]
    cont_fixed = CARD_BASE - 47 + 30 + 24 * -(-len(title + ", inputs continued") // 70) + 30 + 12
    tail = (note_px + 8) if note else 0
    while rest:
        chunk, acc = [], cont_fixed
        for x in rest:
            if chunk and acc + _row_px(x) + 16 > CARD_MAX - tail:
                break
            chunk.append(x)
            acc += _row_px(x)
        rest = rest[len(chunk):]
        cont = (f'<div class="ev-card"><div class="hd"><div class="t"><span class="ev-num{num_cls(kind)}">{n}</span> '
                f'{_E(short_cls(it))}: {_E(it["finding"])}, inputs continued</div></div>{_inputs_rows(chunk)}'
                + (more(len(rest)) if rest else note_h) + '</div>')
        parts.append((cont, int(acc + (16 if rest else tail))))
    return parts


# ── CHEERS 2022 ──────────────────────────────────────────────────────────────────────────────────────────────────────────────────
# The checklist is answered from the payload by report/economic_cheers.py (A4, 2026-11-22). The static map that stood here typed
# its statuses by hand and disagreed with the engine's own list.


# ── the genomics flow ────────────────────────────────────────────────────────────────────────────────────────────────────────────
_FLOW_LABEL = {eo.PRIMARY: "Primary modeled", eo.STANDARDIZED: "Once the decision arises", eo.ALTERNATIVE: "Alternative model",
               eo.FAMILY: "Cascade (relatives)", eo.TESTING: "Testing strategy (population)", eo.CONDITIONAL: "Conditional",
               eo.NEGATIVE: "Negative", eo.TRUE_ZERO: "True zero", eo.ESTIMATED: "Estimated (not in totals)", eo.UNQUANTIFIED: "Unquantified",
               eo.UNRESOLVED: "Technically unresolved"}
#: the classes in the report's own order (economic_opportunity.CLASS_ORDER), each in its validated color
FLOW_ORDER = tuple((c, _FLOW_LABEL[c], CLASS_COL[c]) for c in eo.CLASS_ORDER)


def flow_svg(m: dict, w: int = 826, h: int = 330) -> str:
    """Findings flowing into their evidence classes, and the classes into "with a modeled value" or "no figure, with its reason".
    Counts only (no money), band widths proportional."""
    items = m["items"]
    n = len(items)
    if not n:
        return ""
    cls = [(c, lab, col, sum(1 for i in items if i["cls"] == c)) for c, lab, col in FLOW_ORDER]
    cls = [x for x in cls if x[3]]
    valued = {c: sum(1 for i in items if i["cls"] == c and i.get("ent") is not None and i.get("value") is not None and c != eo.TRUE_ZERO)
              for c, *_ in cls}
    top, bot = 24, h - 14
    usable = bot - top - 6 * (len(cls) - 1)
    unit = usable / n
    x0, x1, x2 = 16, 300, 560
    out = [f'<svg viewBox="0 0 {w} {h}" width="{w}" height="{h}" xmlns="http://www.w3.org/2000/svg" role="img" aria-label="Findings to value flow">',
           f'<text x="{x0}" y="14" font-size="10" font-weight="800" fill="#5a6b74" letter-spacing=".8">FINDINGS ASSESSED</text>',
           f'<text x="{x1}" y="14" font-size="10" font-weight="800" fill="#5a6b74" letter-spacing=".8">EVIDENCE CLASS</text>',
           f'<text x="{x2 + 40}" y="14" font-size="10" font-weight="800" fill="#5a6b74" letter-spacing=".8">OUTCOME</text>']
    out.append(f'<rect x="{x0}" y="{top}" width="22" height="{bot - top}" rx="5" fill="#0b3d47"/>'
               f'<text x="{x0 + 32}" y="{(top + bot) / 2 - 4:.0f}" font-size="26" font-weight="800" fill="#0b3d47">{n}</text>'
               f'<text x="{x0 + 32}" y="{(top + bot) / 2 + 14:.0f}" font-size="10.5" fill="#5a6b74">economic results</text>')
    ys, ly = top, top
    vtot = sum(valued.values())
    vy, ny = top, top + vtot * unit + (8 if vtot else 0)
    for c, lab, col, k in cls:
        hgt = k * unit
        # source band from the findings column, in order
        out.append(f'<path d="M{x0 + 22},{ly:.1f} C{(x0 + x1) / 2:.0f},{ly:.1f} {(x0 + x1) / 2:.0f},{ys:.1f} {x1},{ys:.1f} '
                   f'L{x1},{ys + hgt:.1f} C{(x0 + x1) / 2:.0f},{ys + hgt:.1f} {(x0 + x1) / 2:.0f},{ly + hgt:.1f} {x0 + 22},{ly + hgt:.1f} Z" '
                   f'fill="{col}" fill-opacity=".22"/>')
        out.append(f'<rect x="{x1}" y="{ys:.1f}" width="14" height="{max(hgt, 2):.1f}" rx="3" fill="{col}"/>'
                   f'<text x="{x1 + 20}" y="{ys + min(hgt, 26) / 2 + 4:.1f}" font-size="11" fill="#12303a"><tspan font-weight="800">{k}</tspan> '
                   f'{_E(lab)}</text>')
        v = valued[c]
        if v:
            out.append(f'<path d="M{x1 + 14},{ys:.1f} C{(x1 + x2) / 2 + 40:.0f},{ys:.1f} {(x1 + x2) / 2 + 40:.0f},{vy:.1f} {x2 + 30},{vy:.1f} '
                       f'L{x2 + 30},{vy + v * unit:.1f} C{(x1 + x2) / 2 + 40:.0f},{vy + v * unit:.1f} {(x1 + x2) / 2 + 40:.0f},{ys + v * unit:.1f} '
                       f'{x1 + 14},{ys + v * unit:.1f} Z" fill="{col}" fill-opacity=".30"/>')
            vy += v * unit
        if k - v:
            out.append(f'<path d="M{x1 + 14},{ys + v * unit:.1f} C{(x1 + x2) / 2 + 40:.0f},{ys + v * unit:.1f} {(x1 + x2) / 2 + 40:.0f},{ny:.1f} '
                       f'{x2 + 30},{ny:.1f} L{x2 + 30},{ny + (k - v) * unit:.1f} C{(x1 + x2) / 2 + 40:.0f},{ny + (k - v) * unit:.1f} '
                       f'{(x1 + x2) / 2 + 40:.0f},{ys + hgt:.1f} {x1 + 14},{ys + hgt:.1f} Z" fill="{col}" fill-opacity=".14"/>')
            ny += (k - v) * unit
        ys += hgt + 6
        ly += hgt
    if vtot:
        out.append(f'<rect x="{x2 + 30}" y="{top}" width="16" height="{vtot * unit:.1f}" rx="4" fill="{CLASS_COL[eo.PRIMARY]}"/>'
                   f'<text x="{x2 + 54}" y="{top + 16}" font-size="22" font-weight="800" fill="#0b3d47">{vtot}</text>'
                   f'<text x="{x2 + 54}" y="{top + 31}" font-size="10.5" fill="#5a6b74">with a modeled value</text>')
    nv = n - vtot
    if nv:
        y0 = top + vtot * unit + (8 if vtot else 0)
        ly = max(y0, top + 42) if vtot else y0          # a short first band: the labels keep their own lines, the bar stays put
        out.append(f'<rect x="{x2 + 30}" y="{y0:.1f}" width="16" height="{nv * unit:.1f}" rx="4" fill="#b5c0c5"/>'
                   f'<text x="{x2 + 54}" y="{ly + 16:.1f}" font-size="22" font-weight="800" fill="#5a6b74">{nv}</text>'
                   f'<text x="{x2 + 54}" y="{ly + 31:.1f}" font-size="10.5" fill="#5a6b74">valued at zero or without a figure,'
                   f'<tspan x="{x2 + 54}" dy="13">each with its reason</tspan></text>')
    out.append("</svg>")
    return "".join(out)


# ── carrier findings (the genomics edition) ──────────────────────────────────────────────────────────────────────────────────────
def _mild(r: dict) -> bool:
    t = f'{r.get("disease") or ""} {r.get("variant") or ""}'.lower()
    return "(mild" in t or "modif" in t or str(r.get("variant") or "").startswith("S allele")


def carrier_rows(payload) -> list:
    rr = dict(getattr(payload, "reproductive_risk_costs", None) or {})
    return list(rr.get("rows") or ())


def carrier_html(payload) -> str:
    """Carrier findings: the chance per pregnancy and the test that resolves it. No cost of a child's condition is shown (project
    decisions #6 and #7 are open), and no chance for a mild or modifying allele, whose risk depends on the partner's allele."""
    rows = carrier_rows(payload)
    if not rows:
        return '<p class="er-p">The carrier screen of this input identified no reproductive risk.</p>'
    out = []
    for r in rows:
        inh = str(r.get("inheritance_class") or "")
        p = r.get("p_child")
        if _mild(r):
            chance = "not stated: a mild or modifying allele, whose risk depends on the partner's allele"
        elif p is None:
            chance = "not stated"
        else:
            pv = float(p)
            inv = 1 / pv
            odds = f"1 in {inv:,.0f}" if pv < 0.2 or abs(inv - round(inv)) < 0.05 else f"1 in {inv:,.1f}"
            chance = (f"{odds} of an affected child, per pregnancy, if the partner also carries" if inh in ("recessive",) else
                      f"{odds} that a child inherits the allele (not the disease; no penetrance is registered)" if inh == "dominant" else
                      f"{odds} that a child inherits the allele (the inheritance mode is not declared, so not the chance of the "
                      f"condition)" if abs(pv - 0.5) < 1e-9 else
                      f"{odds} per pregnancy, as stored (the inheritance mode is not declared)")
        test = ("No partner test is priced: there is no risk for it to resolve" if r.get("no_risk_to_resolve") else
                f'{eo._mz(r.get("test_cost"))} &middot; {_E(r.get("test_what"))}' if r.get("test_cost") is not None else _E(r.get("test_what") or "—"))
        out.append(f'<tr><td><b>{_E(r.get("gene"))} {_E(r.get("variant"))}</b><span class="s">{_E(r.get("disease"))}</span></td>'
                   f'<td>{_E(inh if inh not in ("", "undeclared") else "not declared")}; {_E(r.get("status"))}</td><td>{_E(chance)}</td>'
                   f'<td>{test}</td></tr>')
    return ('<table class="ev-t"><colgroup><col style="width:30%"><col style="width:15%"><col style="width:33%"><col style="width:22%"></colgroup>'
            '<thead><tr><th>Carrier finding</th><th>Inheritance</th><th>Chance</th><th>The test that resolves it</th></tr></thead>'
            f'<tbody>{"".join(out)}</tbody></table>'
            '<p class="ev-cap">No cost of a child\'s condition is shown here: two costing questions are open (a mild allele priced like a '
            'severe one; two engine paths pricing one condition differently). The chances are Mendelian, and the partner\'s genotype '
            'decides them.</p>')


# ── the higher threshold, where the stored total is this value alone ─────────────────────────────────────────────────────────
def threshold_html(m: dict) -> str:
    """The headline at the registered threshold beside the engine's own figure at the higher alternative threshold, shown only where the
    stored total at the higher threshold is exactly the headline row (otherwise it is another quantity, and nothing is shown)."""
    h, sc, mt = m["headline"], m.get("sc") or {}, m.get("mt") or {}
    if not h:
        return ""
    alt = mt.get("at_alt_wtp") or {}
    aent = (m.get("ments") or {}).get("d:MODELED_ON_DEFAULTS_ALT")
    rows_fl = [str(x) for x in (sc.get("further_limited_rows") or ())]
    if not (aent is not None and alt.get("research_value") is not None and rows_fl == [str(ctx(h).get("decision") or "")]
            and abs(float(mt.get("research_value") or 0) - float(h["value"])) < 1.0):
        return ""
    from report.renderers import economic_category_badge
    hv, av = abs(float(h["value"])), abs(float(alt["research_value"]))
    top = max(hv, av) or 1.0
    return (f'<div class="er-bars"><div class="er-bar"{_ea.row(h["ent"])}><div class="l">{_wtp_text()} per QALY (the base case)'
            f'<span class="s"><span class="er-badge">{_E(h["badge"])}</span></span></div><div class="track"><div class="fill p" '
            f'style="width:{hv / top * 100:.1f}%"></div></div><div class="v">{_ea.anchor(h["ent"], eo._m(h["value"]))}</div></div>'
            f'<div class="er-bar"{_ea.row(aent)}><div class="l">$150,000 per QALY: research value at the higher threshold'
            f'<span class="s"><span class="er-badge">{_E(economic_category_badge(aent))}</span></span></div><div class="track">'
            f'<div class="fill" style="width:{av / top * 100:.1f}%"></div></div><div class="v">{_ea.anchor(aent, eo._m(alt["research_value"]))}'
            f'</div></div></div>')
