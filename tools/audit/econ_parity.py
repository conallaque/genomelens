# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Two-way parity between the canonical economic set and what is rendered.

§37/§42, hardened to ENTITY level (P6). Every economic figure in an artifact
must be either

    CANONICAL   anchored to one canonical entity (`report/econ_anchor.py`),
                and matching it on everything the anchor and the reader see,
    PRICE       an unanchored dollar figure on the allowlisted true prices,
                each with a written reason,
    INPUT       an unanchored ratio inside text that restates a model input,
    UNMATCHED   none of these -- a figure the canonical set does not stand
                behind,

and every canonical result must appear, anchored, in some artifact.

WHAT AN ANCHORED FIGURE MUST MATCH. The anchor resolves to exactly one
canonical entity by its key -- a hash of (benefit_id, quantity,
source_finding). Its declared benefit id, pathway id, quantity, component,
arm, beneficiary, economic state, qualification, headline eligibility, unit
and value must all be the canonical ones. Then what the READER sees is
checked: the rendered magnitude and, separately, its sign; for a ratio or
probability its value in the format it is printed in ("92.5%", "1,387 of
1,500", "1 in 6", "5.1:1"). The figure must sit inside a row, card or list
item that declares it, and that row's own text must carry the entity's state
badge -- not merely some state label within 400 characters. One entity may
be anchored once per table or block.

WHAT THIS REPLACED. The audit used to accept any figure whose rounded
absolute value equalled ANY canonical value when ANY state label sat within
`WINDOW` characters. Sign was ignored, a canonical value restated in an
unqualified sentence passed, "NOT AVAILABLE" and "LEGACY" were satisfied by
the headline tile and by `legacy:` ids, and no ratio was scanned at all.

    python3 -m tools.econ_parity                  # summary
    python3 -m tools.econ_parity --list           # every failing figure
    python3 -m tools.econ_parity --run-dir <dir>  # a pipeline run's own files
"""
from __future__ import annotations

import html as html_mod
# Restructure Phase 6: `tools.econ_parity` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.econ_parity"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "econ_parity", _sys.modules[__name__])

import dataclasses
import html as _html
import re
import sys
from functools import lru_cache
from html.parser import HTMLParser
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

#: A dollar figure. The sign may lead the currency symbol ("-$55") or follow
#: it ("$-55"); the ledger writes the second form, which the previous pattern
#: did not see at all, so every negative ledger figure escaped the audit.
_MONEY = re.compile(r"([-−–]?)\$\s?([-−–]?)([0-9][0-9,]*(?:\.[0-9]+)?)")
_MINUS = "-−–"

#: Phrases that state a figure's qualification in the rendered text. Kept for
#: the figure context and for callers; the audit itself now requires the
#: entity's OWN state inside its own row (see `_accepted`).
STATE_LABELS = ("UNRESOLVED", "REFUSED", "ASSUMPTION", "NOT AVAILABLE",
                "EVIDENCE-QUALIFIED", "PARTIALLY SUPPORTED", "SYNTHETIC",
                "LEGACY", "UNVERIFIED", "ACTIONABLE BUT UNVALUED",
                "NOT QUALIFIED")

#: The retired proximity rule's width: a state label within this many
#: characters of a figure used to count as that figure's state. Nothing here
#: decides with it now; it stays so the tests can show that a plant the old
#: rule accepted is rejected by the entity match.
WINDOW = 400


def _text(html: str) -> str:
    html = re.sub(r"<(script|style)[^>]*>.*?</\1>", " ", html,
                  flags=re.S | re.I)
    return _html.unescape(re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html)))


def _signed(m) -> float:
    v = float(m.group(3).replace(",", ""))
    return -v if (m.group(1) or m.group(2)) else v


def _negated_zero(t: str, m) -> bool:
    """"Not available -- not $0" denies a figure rather than stating one.
    Only the zero is exempt: "not $5,000" still names an amount."""
    return (float(m.group(3).replace(",", "")) == 0
            and not (m.group(1) or m.group(2))
            and t[max(0, m.start() - 4):m.start()].lower() == "not ")


def figures(html: str) -> list[dict]:
    """Every dollar figure in the rendered text, with its context."""
    t = _text(html)
    out = []
    for m in _MONEY.finditer(t):
        if _negated_zero(t, m):
            continue
        out.append({"value": _signed(m), "at": m.start(),
                    "context": t[max(0, m.start() - 90):m.end() + 60]})
    return out


@lru_cache(maxsize=1)
def _quoted_figures() -> tuple[tuple[float, str], ...]:
    """(amount, PMID) for each published figure a not-valued reason quotes
    beside its citation (value_of_information.NOT_VALUED) -- a cited input
    explaining why a category carries no dollar value, not a result."""
    from econ.voi.value_of_information import NOT_VALUED
    return tuple((float(m.group(2).replace(",", "")), m.group(1))
                 for why in NOT_VALUED.values()
                 for m in re.finditer(r"(PMID \d+)[^)]*?\$([\d,]+)", why))


@lru_cache(maxsize=1)
def _dossier_quoted_figures() -> tuple[tuple[float, str], ...]:
    """(amount, PMID) for each dollar amount in a literature dossier's verbatim quote (data/literature_dossiers/*.json), which the
    report prints in quotation marks with the PMID AFTER it: a cited input, not a result."""
    import json
    from pathlib import Path
    out = []
    for f in sorted((Path(__file__).resolve().parents[2] / "data" / "literature_dossiers").glob("*.json")):
        try:
            d = json.loads(f.read_text())
        except (OSError, ValueError):
            continue
        for rows in (d.get("topics") or {}).values():
            for r in rows if isinstance(rows, list) else ():
                if isinstance(r, dict) and r.get("quote") and r.get("pmid"):
                    for m in re.finditer(r"\$([\d,]+(?:\.\d+)?)", str(r["quote"])):
                        out.append((float(m.group(1).replace(",", "")), f"PMID {r['pmid']}"))
    return tuple(out)


def _quoted_beside_its_pmid(t: str, m) -> bool:
    """The allowance holds only inside the quoting sentence: the same amount
    with its PMID just before it. Any other $181 stays unmatched. A verbatim
    literature quote carries its PMID after the quotation, so for those the
    PMID is looked for just after the amount instead."""
    v = float(round(abs(_signed(m))))
    window = t[max(0, m.start() - 160):m.start()]
    if any(v == amt and pmid in window for amt, pmid in _quoted_figures()):
        return True
    after = t[m.end():m.end() + 260]
    return any(v == float(round(amt)) and pmid in after for amt, pmid in _dossier_quoted_figures())


def price_allowlist(built: dict) -> dict[float, str]:
    """True prices: amounts a payer or person would be billed, and the
    thresholds the method states. Each carries its reason."""
    voi = built.get("voi_result") or {}
    from econ.parameters.params import ICER_BENCHMARK_RANGE, wtp_grid
    _lo, _base, _hi = (float(round(x)) for x in wtp_grid((0.5, 1.0, 1.5)))
    _icer_lo, _icer_hi = (float(x) for x in ICER_BENCHMARK_RANGE)
    allow = {_base: "willingness-to-pay threshold stated by the method",
             _lo: "the lower willingness-to-pay threshold, shown beside",
             _hi: "the higher willingness-to-pay threshold, shown beside",
             _icer_lo: "the lower end of ICER's benchmark range, a nominal figure",
             _icer_hi: "the upper end of ICER's benchmark range (the alternative threshold shown beside), a nominal figure",
             500.0: "business-model subscription price, reported as such",
             557.0: ("partner carrier test price, CMS Clinical Laboratory Fee "
                     "Schedule 2025, CPT 81220 ($556.60); a price, spent only "
                     "if chosen, deducted from no figure")}
    if voi.get("test_cost"):
        allow[float(round(voi["test_cost"]))] = "price of the test itself"
    for k in ("a_la_carte_total", "consolidated"):
        v = (voi.get("price") or {}).get(k)
        if isinstance(v, (int, float)) and v:
            allow[float(round(v))] = ("market price of the panels, stated as "
                                      "a price and distinct from value")
    # THE COMMERCIAL-COST SECTION (external review, 2026-11-24, P2) lists the panels the retail total adds up and the difference between
    # the two market prices: prices, stated as prices, added to no value
    _mp = voi.get("price") or {}
    for item in _mp.get("items") or []:
        v = item.get("price") if isinstance(item, dict) else None
        if isinstance(v, int | float) and v:
            allow.setdefault(float(round(v)), "market price of one panel in the retail comparison, stated as a price and distinct from value")
    # THE SOURCED MARKET PRICES (E-927): each category's low and high, and the registry's totals, are prices stated as prices, added to no value
    for item in _mp.get("items") or []:
        for k in ("low", "high"):
            v = item.get(k) if isinstance(item, dict) else None
            if isinstance(v, int | float) and v:
                allow.setdefault(float(round(v)), "market price (low or high of the range found) of one test, stated as a price and distinct from value")
    for v in (_mp.get("totals") or {}).values():
        if isinstance(v, int | float) and v:
            allow.setdefault(float(round(v)), "total of the market-price registry (typical, overlap-removed or range sum), stated as a price and distinct from value")
    _a, _c = _mp.get("a_la_carte_total"), _mp.get("consolidated")
    if isinstance(_a, int | float) and isinstance(_c, int | float) and _a > _c > 0:
        allow.setdefault(float(round(_a - _c)), "difference between the two market prices of the retail comparison, stated as a price")
    # A model INPUT restated in an item's basis text, so a reader can check
    # the arithmetic. An input, not a result; unsourced, and blocked as such.
    from econ.totals import health_economics as he
    allow[float(he._T2D_COST)] = ("input restated in the DPP basis "
                                  "(_T2D_COST, unsourced)")
    from econ.totals.health_economics import _ANALYSIS_COST
    allow[float(_ANALYSIS_COST)] = "price of the analysis itself"
    for n in (built.get("personal_econ") or {}).get("not_monetized") or ():
        c = n.get("indicative_cost")
        if isinstance(c, (int, float)) and c:
            allow[float(round(c))] = "price of the stated action"
    # A money INPUT of the modeled total, printed beside its citation (or its
    # "uncited" label) so a reader can check it. An input, never a result.
    mt = voi.get("modeled_total") or {}
    if not mt:                     # a run directory carries it on the payload
        pl = built.get("payload")
        mt = ((pl.get("modeled_total") if isinstance(pl, dict)
               else getattr(pl, "modeled_total", None)) or {})
    rows = (list(mt.get("conditions") or ()) + list(mt.get("drug_response") or ())
            + list(mt.get("decisions") or ()))
    for i in [i for r in rows for i in r.get("inputs") or ()] + list(
            mt.get("structure") or ()):
        if i.get("unit") in ("usd", "cad") and i.get("value"):
            allow.setdefault(float(round(abs(float(i["value"])))),
                             "modeled-total input restated beside its source")
        # a source's own printed price, quoted in the input's reference
        # (Eckman 2009 "about $400") so a reader can check the input
        for q in re.findall(r"\$([\d,]+(?:\.\d+)?)", str(i.get("ref") or "")):
            allow.setdefault(float(round(float(q.replace(",", "")))),
                             "a source's printed price quoted beside an input")
    # FEE-SCHEDULE PRICES (2026-09-26): the replacement cost of the sequencing
    # is what the assays bill at on the CMS fee schedule -- prices, stated as
    # prices, carrying no epidemiology and added to no value
    pl = built.get("payload")
    arms = ((pl.get("separately_reported_arms") if isinstance(pl, dict)
             else getattr(pl, "separately_reported_arms", None)) or {})
    rc = (arms.get("replacement_cost") if isinstance(arms, dict) else None) or {}
    for v in [rc.get("total_usd"), rc.get("read_level_usd")] + [
            t.get("rate_usd") for t in rc.get("tests") or ()]:
        if isinstance(v, (int, float)) and v:
            allow.setdefault(float(round(v)), "a CMS Clinical Laboratory Fee "
                             "Schedule price (replacement cost of the sequencing)")
    # RC8 TEST PRICES (2026-12-03): each polygenic condition card quotes the CY2026 CMS price of the test that would check it (its registry
    # entry's `decision`); a price, stated as a price, in no total. The section stays in scope, so any other figure there is still audited.
    import contextlib as _cl
    import io as _io
    with _cl.redirect_stdout(_io.StringIO()):
        from risk.pgs_catalog import CONDITIONS as _PGS_CONDITIONS
    for _c in _PGS_CONDITIONS.values():
        _d = _c.get("decision") or {}
        if isinstance(_d.get("usd"), int | float):
            allow.setdefault(float(round(_d["usd"])), f"the CMS price of the test on the {_c.get('label')} card (CPT {_d.get('cpt')}), stated as a price")
    # SUPPLEMENT PRICES (2026-10-21): catalog retail estimates and the cost comparisons computed from them, stated as prices and
    # carrying no epidemiology. The payload carries every amount the section can print (wellness/supplement_economics.money_figures).
    sup = (arms.get("supplements") if isinstance(arms, dict) else None) or {}
    for v in sup.get("money_figures") or ():
        if isinstance(v, (int, float)):
            allow.setdefault(float(round(abs(v))), "a supplement catalog price, or a cost comparison computed from them, stated as a price")
    return allow


# ── the document model ─────────────────────────────────────────────────────

_VOID = {"area", "base", "br", "col", "embed", "hr", "img", "input", "link",
         "meta", "param", "source", "track", "wbr"}
#: Elements whose text a reader does not see.
_HIDDEN = {"script", "style", "head", "title", "template"}
#: Containers inside which one entity may be anchored once.
_BLOCK_TAGS = {"table", "ul", "ol", "dl"}


class _Node:
    __slots__ = ("tag", "attrs", "start", "end", "parent")

    def __init__(self, tag, attrs, start, parent):
        self.tag, self.attrs, self.start = tag, attrs, start
        self.end, self.parent = start, parent


class _Doc(HTMLParser):
    """Visible text plus the element tree, with each element's text span.

    Tags become single spaces and whitespace collapses, as in `_text`, so a
    figure split across tags ("$<b>55</b>") reads as it renders.
    """

    def __init__(self, html_text: str):
        super().__init__(convert_charrefs=True)
        self._buf: list[str] = []
        self._n = 0
        self._space = True
        self._hidden = 0
        self.root = _Node("#root", {}, 0, None)
        self._stack = [self.root]
        self.nodes: list[_Node] = []
        self.feed(html_text)
        self.close()
        while len(self._stack) > 1:
            self._pop()
        self.root.end = self._n
        self.text = "".join(self._buf)

    def _sp(self):
        if not self._space:
            self._buf.append(" ")
            self._n += 1
            self._space = True

    def handle_starttag(self, tag, attrs):
        self._sp()
        node = _Node(tag, {k: (v or "") for k, v in attrs}, self._n,
                     self._stack[-1])
        self.nodes.append(node)
        if tag in _VOID:
            return
        self._stack.append(node)
        if tag in _HIDDEN:
            self._hidden += 1

    def handle_startendtag(self, tag, attrs):
        self._sp()
        self.nodes.append(_Node(tag, {k: (v or "") for k, v in attrs},
                                self._n, self._stack[-1]))

    def _pop(self):
        node = self._stack.pop()
        node.end = self._n
        if node.tag in _HIDDEN:
            self._hidden -= 1

    def handle_endtag(self, tag):
        for i in range(len(self._stack) - 1, 0, -1):
            if self._stack[i].tag == tag:
                while len(self._stack) > i:
                    self._pop()
                self._sp()
                return

    def handle_data(self, data):
        if self._hidden:
            return
        s = re.sub(r"\s+", " ", data)
        if s.startswith(" ") and self._space:
            s = s[1:]
        if s:
            self._buf.append(s)
            self._n += len(s)
            self._space = s.endswith(" ")


def _ancestor(node, pred):
    n = node.parent
    while n is not None:
        if pred(n):
            return n
        n = n.parent
    return None


def _is_block(n) -> bool:
    return n.tag in _BLOCK_TAGS or "data-econ-block" in n.attrs


# ── ratio and probability figures ─────────────────────────────────────────

_PCT = re.compile(r"(?<![\w.])([<>]?)(\d+(?:\.\d+)?)\s?%")
_MULT = re.compile(r"(?<![\w.])(\d+(?:\.\d+)?)\s?[×x](?!\w)")
_ROI = re.compile(r"(?<![\w.:])(\d+(?:\.\d+)?):1(?![\d.])")
_NOFM = re.compile(r"\b(all )?(\d[\d,]*) (?:out )?of (every |the same )?"
                   r"(\d[\d,]*|draws)\b")
_PROB_NOUN = re.compile(r"^(?: \w+){0,2}? (?:runs?|simulations?|draws?|"
                        r"iterations?|samples?|people|persons|patients)\b")
_ONEIN = re.compile(r"\b1 (?:\w+ )?in (\d[\d,]*)\b")
_NIN100 = re.compile(r"\b(\d[\d,]*) in (100|1,000|1000)\b")


def _ratio_matches(t: str) -> list[tuple[int, int, str, float]]:
    """(start, end, kind, value) for every ratio or probability figure."""
    out = []
    for kind, pat in (("pct", _PCT), ("mult", _MULT),
                      ("ratio_to_one", _ROI)):
        for m in pat.finditer(t):
            out.append((m.start(), m.end(), kind,
                        float(m.group(2 if kind == "pct" else 1))))
    for m in _NOFM.finditer(t):
        # "4 of 6 pathways" is a count; "89 of every 100 runs" is a
        # probability. Only the second is a figure.
        if m.group(3) or m.group(4) == "draws" or _PROB_NOUN.match(
                t[m.end():m.end() + 40]):
            out.append((m.start(), m.end(), "count_of",
                        float(m.group(2).replace(",", ""))))
    for pat in (_ONEIN, _NIN100):
        for m in pat.finditer(t):
            out.append((m.start(), m.end(), "one_in",
                        float(m.group(1).replace(",", ""))))
    seen, uniq = set(), []
    for r in sorted(out):
        if (r[0], r[1]) not in seen:
            seen.add((r[0], r[1]))
            uniq.append(r)
    return uniq


# ── anchored-figure checks ────────────────────────────────────────────────

#: Every reason an anchored figure can fail, each checked separately so a
#: disabled check is observable on its own.
CODES = ("UNKNOWN_ENTITY", "AMBIGUOUS_ENTITY", "WRONG_BENEFIT_ID",
         "WRONG_PATHWAY_ID", "WRONG_QUANTITY", "WRONG_COMPONENT",
         "WRONG_ARM", "WRONG_BENEFICIARY", "WRONG_STATE",
         "WRONG_QUALIFICATION", "WRONG_HEADLINE_ELIGIBILITY", "WRONG_UNIT",
         "UNPARSEABLE", "MULTIPLE_FIGURES",
         "VALUE_MISMATCH", "SIGN_MISMATCH", "RATIO_MISMATCH", "NO_ROW",
         "OUTSIDE_OWN_ROW", "MISSING_STATE", "CONFLICTING_STATE",
         "DUPLICATE_ANCHOR", "DUPLICATE_ROW", "UNSCOPED")

_FMT_UNITS = {"usd": ("USD", "USD/QALY"), "num": ("QALY", "life-years"),
              "pct": ("probability",), "count_of": ("probability",),
              "one_in": ("count",), "ratio_to_one": ("ratio",),
              "mult": ("ratio",)}

_SHORT = {"assumption_driven": ("ASSUMPTION",),
          "partially_supported": ("PARTIALLY SUPPORTED",),
          "synthetic": ("SYNTHETIC",), "legacy_unqualified": ("LEGACY",),
          "unverified_implementation": ("UNVERIFIED",)}


def _accepted(ent) -> tuple[list[str], list[str]]:
    """(badges, phrases): upper-case badges matched exactly, and phrases a
    derived entity's row uses for its state, matched in any case."""
    st = ent.state
    if st in ("QUALIFIED", "TRUE_ZERO"):
        badges = ["EVIDENCE-QUALIFIED"] + (["TRUE ZERO"]
                                           if st == "TRUE_ZERO" else [])
    else:
        badges = [st.replace("_", " ")]
        if st == "UNRESOLVED":
            from econ.qualification.economic_result import DISPLAY_LABEL
            from econ.qualification.result_qualification import ResultQualification as Q
            try:
                badges.append(DISPLAY_LABEL[Q(ent.qualification)])
            except (ValueError, KeyError):
                pass
            badges += list(_SHORT.get(ent.qualification, ()))
    phrases = list(ent.labels)
    if st == "REFUSED":
        from report.reader_text import BADGE_WORDS
        phrases.append(BADGE_WORDS["REFUSED"])           # the write boundary says a refusal in words (E-452)
    return badges, phrases


def _has_badge(text: str, label: str) -> bool:
    return re.search(r"(?<![A-Z_-])" + re.escape(label) + r"(?![A-Z_-])",
                     text) is not None


def _state_ok(row_text: str, ent) -> bool:
    t = row_text.replace("_", " ")
    badges, phrases = _accepted(ent)
    low = row_text.lower()
    return (any(_has_badge(t, b) for b in badges)
            or any(p in low for p in phrases))


def _decimals(num: str) -> int:
    return len(num.split(".", 1)[1]) if "." in num else 0


def _tol(num: str) -> float:
    return 0.5 * 10 ** -_decimals(num) + 1e-9


def _parse(fmt: str, text: str):
    """(value, raw, span, extra) for the figure of `fmt` in anchor text, or
    None. `extra` carries the parsed denominator or bound marker."""
    if fmt == "usd":
        ms = list(_MONEY.finditer(text))
        return [(_signed(m), m.group(3), m.span(), None) for m in ms]
    if fmt == "num":
        ms = list(re.finditer(r"(?<![\w.$,])([-−–+]?)(\d[\d,]*(?:\.\d+)?)"
                              r"(?![\d%])", text))
        return [((-1 if m.group(1) and m.group(1) in _MINUS else 1)
                 * float(m.group(2).replace(",", "")), m.group(2), m.span(),
                 None) for m in ms]
    if fmt == "pct":
        return [(float(m.group(2)), m.group(2), m.span(), m.group(1))
                for m in _PCT.finditer(text)]
    if fmt == "count_of":
        return [(float(m.group(2).replace(",", "")), m.group(2), m.span(),
                 (m.group(4), bool(m.group(1)))) for m in _NOFM.finditer(text)]
    if fmt == "one_in":
        return [(float(m.group(1).replace(",", "")), m.group(1), m.span(),
                 None) for m in _ONEIN.finditer(text)]
    if fmt in ("ratio_to_one", "mult"):
        pat = _ROI if fmt == "ratio_to_one" else _MULT
        return [(float(m.group(1)), m.group(1), m.span(), None)
                for m in pat.finditer(text)]
    return []


def _ratio_value_ok(fmt, ent, parsed) -> bool:
    shown, raw, _span, extra = parsed
    v = float(ent.value)
    if fmt == "pct":
        if extra == ">":
            return 0.99 < v < 1.0
        if extra == "<":
            return 0.0 < v < 0.01
        return abs(shown - v * 100.0) <= _tol(raw)
    if fmt == "count_of":
        denom, is_all = extra
        m = (ent.iterations if denom == "draws"
             else float(str(denom).replace(",", "")))
        if not m or (ent.iterations and m not in (ent.iterations, 100)):
            return False
        if is_all and shown != m:
            return False
        return abs(shown - v * m) <= 0.5 + 1e-9
    if fmt == "one_in":
        return abs(shown - v) <= 0.5 + 1e-9
    return abs(abs(shown) - abs(v)) <= _tol(raw)


class _Artifact:
    """One parsed artifact and the anchors, rows and ranges inside it."""

    def __init__(self, name: str, html_text: str, *, whole_scope: bool):
        self.name = name
        self.doc = _Doc(html_text)
        self.whole_scope = whole_scope
        nodes = self.doc.nodes
        self.anchors = [n for n in nodes if "data-econ-key" in n.attrs]
        self.rows = [n for n in nodes if "data-econ-row" in n.attrs]
        self._a_ranges = sorted((n.start, n.end) for n in self.anchors)
        # a ratio the report calculates from one entity's own components (report.econ_anchor.derived_ratio), checked below
        self.derived = [n for n in nodes if "data-econ-derived" in n.attrs]
        self._dr_ranges = sorted((n.start, n.end) for n in self.derived)
        self._in_ranges = sorted((n.start, n.end) for n in nodes
                                 if "data-econ-input" in n.attrs)
        self._sc_ranges = sorted((n.start, n.end) for n in nodes
                                 if "data-econ-scope" in n.attrs)
        # a method illustration or scenario, accepted only with its badge
        # visibly inside the container (report/econ_anchor.ILLUSTRATIVE)
        from report.econ_anchor import ILLUSTRATIVE_BADGES as _BADGES
        self._il_ranges = sorted(
            (n.start, n.end) for n in nodes
            if "data-econ-illustrative" in n.attrs
            and any(b in self.doc.text[n.start:n.end] for b in _BADGES))
        # a value labeled Estimated (report/econ_anchor.ESTIMATE): not exempt by its label, each figure checked against the payload
        self._es_ranges = sorted((n.start, n.end) for n in nodes if n.attrs.get("data-econ-illustrative") == "estimate")
        self._own: dict = {}

    @staticmethod
    def _inside(ranges, s, e) -> bool:
        return any(a <= s and e <= b for a, b in ranges)

    def anchored(self, s, e):
        return self._inside(self._a_ranges, s, e) or self._inside(self._dr_ranges, s, e)

    def is_input(self, s, e):
        return self._inside(self._in_ranges, s, e)

    def is_illustrative(self, s, e):
        return self._inside(self._il_ranges, s, e)

    def is_estimate(self, s, e):
        return self._inside(self._es_ranges, s, e)

    def in_scope(self, s, e):
        return self.whole_scope or self._inside(self._sc_ranges, s, e)

    def own_text(self, row) -> str:
        """The row's text without the text of rows nested inside it."""
        got = self._own.get(id(row))
        if got is not None:
            return got
        t = self.doc.text
        inner = sorted((r.start, r.end) for r in self.rows
                       if r is not row and row.start <= r.start
                       and r.end <= row.end
                       and "data-econ-stateline" not in r.attrs
                       and _ancestor(r, lambda x: x is row) is not None)
        out, pos = [], row.start
        for s, e in inner:
            if s < pos:
                continue
            out.append(t[pos:s])
            pos = e
        out.append(t[pos:row.end])
        self._own[id(row)] = got = " ".join(out)
        return got

    def context(self, s, e) -> str:
        t = self.doc.text
        return t[max(0, s - 90):e + 60]


# ── the entity index ──────────────────────────────────────────────────────

def _index(built: dict):
    """(key -> [Entity], result entities, derived entities, payload)."""
    from report import econ_anchor as ea
    q = built.get("qualified")
    rows = getattr(q, "rows", None)
    src = rows if rows is not None else list(getattr(q, "results", ()) or ())
    results = [ea.result_entity(r) for r in src]
    payload = built.get("payload")
    if payload is None:
        payload = {"qualified_economics": q.as_dict()} if hasattr(
            q, "as_dict") else {}
    # The pathway ids a payload DOES carry: the headline contributions.
    if rows is not None:
        rec = ((ea._get(payload, "qualified_economics") or {})
               .get("reconciliation") or {})
        pid = {(c.get("benefit_id"), c.get("quantity")): c.get("pathway_id")
               for c in rec.get("contributions") or ()}
        import dataclasses
        results = [dataclasses.replace(e, pathway_id=pid[(e.benefit_id,
                                                          e.quantity)])
                   if (e.benefit_id, e.quantity) in pid else e
                   for e in results]
    idx: dict[str, list] = {}
    for e in results:
        idx.setdefault(e.key, []).append(e)
    derived = ea.derived_entities(payload)
    for e in derived:
        idx.setdefault(e.key, []).append(e)
    return idx, results, derived, payload


def _check_anchor(art: _Artifact, node, idx, fails: list, stats: dict):
    """Every check on one anchored figure. Appends (code, detail) to fails."""
    a = node.attrs
    key = a.get("data-econ-key", "")
    cands = idx.get(key) or []
    if not cands:
        fails.append(("UNKNOWN_ENTITY", f"no canonical entity has key {key}"))
        return None
    if len(cands) > 1:
        fails.append(("AMBIGUOUS_ENTITY",
                      f"{len(cands)} canonical entities share key {key}"))
        return None
    ent = cands[0]
    comp = a.get("data-econ-c") or None
    if a.get("data-econ-id", "") != ent.benefit_id:
        fails.append(("WRONG_BENEFIT_ID",
                      f"{a.get('data-econ-id')!r} != {ent.benefit_id!r}"))
    if "data-econ-pid" in a:
        if ent.pathway_id is None:
            stats["pid_not_verifiable"] += 1
        elif a["data-econ-pid"] != ent.pathway_id:
            fails.append(("WRONG_PATHWAY_ID",
                          f"{a['data-econ-pid']!r} != {ent.pathway_id!r}"))
        else:
            stats["pid_verified"] += 1
    else:
        stats["pid_not_declared"] += 1
    if a.get("data-econ-q", "") != ent.quantity:
        fails.append(("WRONG_QUANTITY",
                      f"{a.get('data-econ-q')!r} != {ent.quantity!r}"))
    comps = dict(ent.components)
    if comp is not None and comp not in comps:
        fails.append(("WRONG_COMPONENT",
                      f"{comp!r} is not a component of {ent.quantity}"))
        return ent
    if a.get("data-econ-arm", "") != ent.arm:
        fails.append(("WRONG_ARM", f"{a.get('data-econ-arm')!r} != "
                                   f"{ent.arm!r}"))
    if a.get("data-econ-ben", "") != ent.beneficiary:
        fails.append(("WRONG_BENEFICIARY",
                      f"{a.get('data-econ-ben')!r} != {ent.beneficiary!r}"))
    if a.get("data-econ-state", "") != ent.state:
        fails.append(("WRONG_STATE",
                      f"{a.get('data-econ-state')!r} != {ent.state!r}"))
    if a.get("data-econ-qual", "") != ent.qualification:
        fails.append(("WRONG_QUALIFICATION",
                      f"{a.get('data-econ-qual')!r} != "
                      f"{ent.qualification!r}"))
    he = "yes" if ent.headline_eligible and comp is None else "no"
    if a.get("data-econ-he", "") != he:
        fails.append(("WRONG_HEADLINE_ELIGIBILITY",
                      f"declared {a.get('data-econ-he')!r}, canonical {he!r}"))
    if a.get("data-econ-role") == "headline" and he != "yes":
        fails.append(("WRONG_HEADLINE_ELIGIBILITY",
                      "presented as the headline but not headline-eligible"))
    unit = "USD" if comp is not None else ent.unit
    fmt = a.get("data-econ-fmt", "")
    if a.get("data-econ-unit", "") != unit or unit not in _FMT_UNITS.get(
            fmt, ()):
        fails.append(("WRONG_UNIT", f"declared {a.get('data-econ-unit')!r} "
                                    f"as {fmt!r}, canonical {unit!r}"))
        return ent
    canon = comps[comp] if comp is not None else ent.value
    if canon is None:
        fails.append(("VALUE_MISMATCH", "a figure is anchored to an entity "
                                        "that carries no value"))
        return ent
    text = art.doc.text[node.start:node.end]
    parsed = _parse(fmt, text)
    if not parsed:
        fails.append(("UNPARSEABLE", f"no {fmt} figure in {text!r}"))
        return ent
    if len(parsed) > 1:
        fails.append(("MULTIPLE_FIGURES", f"{len(parsed)} figures in {text!r}"))
        return ent
    (p,) = parsed
    others = [m for m in _MONEY.finditer(text)
              if not (m.start() >= p[2][0] and m.end() <= p[2][1])]
    others += [r for r in _ratio_matches(text)
               if not (r[0] <= p[2][0] < r[1] or p[2][0] <= r[0] < p[2][1])]
    if others:
        fails.append(("MULTIPLE_FIGURES", f"the anchor also wraps {text!r}"))
    if unit in ("probability", "count", "ratio") or ent.kind == "ratio":
        if not _ratio_value_ok(fmt, ent, p):
            fails.append(("RATIO_MISMATCH", f"shows {text.strip()!r}, "
                                            f"canonical {canon!r}"))
        if fmt == "usd" and abs(float(canon)) >= 0.5 and (
                (p[0] < 0) != (float(canon) < 0)):
            fails.append(("SIGN_MISMATCH", f"shows {text.strip()!r}, "
                                           f"canonical {canon!r}"))
    else:
        if abs(abs(p[0]) - abs(float(canon))) > _tol(p[1]):
            fails.append(("VALUE_MISMATCH", f"shows {text.strip()!r}, "
                                            f"canonical {canon!r}"))
        if abs(float(canon)) >= _tol(p[1]) and (p[0] < 0) != (
                float(canon) < 0):
            fails.append(("SIGN_MISMATCH", f"shows {text.strip()!r}, "
                                           f"canonical {canon!r}"))
        if fmt == "num":
            low = text.lower()
            if ("life-year" in low and unit != "life-years") or (
                    "qaly" in low and unit != "QALY"):
                fails.append(("WRONG_UNIT", f"{text!r} names another unit"))
    return ent


def _check_row(art: _Artifact, node, ent, fails: list, *,
               whole_document_row: bool = False, claims_unqualified: bool = False):
    """The anchored figure's own row declares it and carries its state; a probability claim about a pooled result that is not
    evidence-qualified (`claims_unqualified`) also carries the provenance label in that row (project, 2026-11-29: the claim is shown, marked)."""
    row = _ancestor(node, lambda n: "data-econ-row" in n.attrs)
    if row is None:
        if not whole_document_row:
            fails.append(("NO_ROW", "the figure sits in no row, card or item "
                                    "that declares it"))
            return
        row = art.doc.root
        keys = [node.attrs.get("data-econ-key")]
        text = art.doc.text
    else:
        keys = row.attrs.get("data-econ-row", "").split()
        text = art.own_text(row)
    if node.attrs.get("data-econ-key") not in keys:
        fails.append(("OUTSIDE_OWN_ROW", "the enclosing row presents "
                                         "other entities"))
    if ent is None:
        return
    if not _state_ok(text, ent):
        fails.append(("MISSING_STATE", f"the row carries no {ent.state} "
                                       f"badge"))
    if (ent.qualification != "evidence_qualified"
            and _has_badge(text, "EVIDENCE-QUALIFIED")):
        fails.append(("CONFLICTING_STATE", "an EVIDENCE-QUALIFIED badge sits "
                                           f"beside a {ent.state} figure"))
    if claims_unqualified:
        from report import econ_anchor as _ea
        if ent.quantity in _ea.PROBABILITY_CLAIMS and _ea.PROBABILITY_LABEL not in text:
            fails.append(("UNLABELED_PROBABILITY",
                          f"a probability claim about a pooled result that is not evidence-qualified carries no "
                          f"'{_ea.PROBABILITY_LABEL}' label in its row"))


_ECON_CLASSES = ("econ-section", "econ-panel", "econ-badge")


def _estimate_numbers(payload) -> set:
    """The whole-number figures a value labeled Estimated may print: the ones the payload's own projected values, modeled total and row estimates
    carry (a share of 0.88 prints as 88%, so each fraction also stands as its percent). The label exempts nothing; a figure in an `ESTIMATE`
    container that the payload does not state is UNMATCHED like any other. The payload is a dict or the report's payload dataclass."""
    from report import econ_anchor as ea
    out: set = set()
    for k in ("projected_values", "modeled_total", "row_estimates", "gene_detection_values"):
        sub = ea._get(payload, k)
        if dataclasses.is_dataclass(sub) and not isinstance(sub, type):
            sub = dataclasses.asdict(sub)
        _payload_numbers(sub, out, fractions=True)
    return out


def _audit_artifact(art: _Artifact, idx, allow, *, detail: bool,
                    ratio_scan: bool, claims_unqualified: bool = False, estimate_numbers: frozenset | set = frozenset()) -> dict:
    stats = {"pid_verified": 0, "pid_not_declared": 0,
             "pid_not_verifiable": 0}
    out, failures, rendered = [], [], []
    seen_block: dict = {}
    for node in art.anchors:
        fails: list = []
        ent = _check_anchor(art, node, idx, fails, stats)
        _check_row(art, node, ent, fails, claims_unqualified=claims_unqualified)
        if not art.in_scope(node.start, node.end):
            fails.append(("UNSCOPED", "an anchored figure outside any "
                                      "economic scope"))
        blk = _ancestor(node, _is_block)
        dkey = (id(blk), node.attrs.get("data-econ-key"),
                node.attrs.get("data-econ-c"), node.attrs.get("data-econ-fmt"))
        if blk is not None:
            if dkey in seen_block:
                fails.append(("DUPLICATE_ANCHOR", "the same entity is "
                                                  "anchored twice in one "
                                                  "table or block"))
            seen_block[dkey] = True
        text = art.doc.text[node.start:node.end]
        ratio = ent is not None and (ent.kind == "ratio" or ent.unit in (
            "probability", "count", "ratio"))
        if ent is not None:
            rendered.append((node.attrs.get("data-econ-key"),
                             node.attrs.get("data-econ-c") or None))
        kind = "MISMATCHED" if fails else ("RATIO" if ratio else "CANONICAL")
        rec = {"value": (ent.value if ent is not None and ent.value
                         is not None else float("nan")),
               "context": art.context(node.start, node.end),
               "kind": kind, "text": text.strip(),
               "key": node.attrs.get("data-econ-key"),
               "quantity": node.attrs.get("data-econ-q"),
               "ratio": ratio, "reason": ",".join(c for c, _ in fails)}
        out.append(rec)
        for code, why in fails:
            failures.append({"artifact": art.name, "code": code,
                             "key": rec["key"], "quantity": rec["quantity"],
                             "ratio": ratio, "detail": why,
                             "context": rec["context"]})
    # DERIVED RATIOS: a figure the report calculates (cost per QALY gained) must equal its entity's own numerator component over
    # its denominator component, to the dollar; it is never matched against the payload's numbers.
    for node in art.derived:
        a_ = node.attrs
        cands = idx.get(a_.get("data-econ-dkey", "")) or []
        text = art.doc.text[node.start:node.end]
        ms = list(_MONEY.finditer(text))
        comps = dict(cands[0].components) if len(cands) == 1 else {}
        num, den = comps.get(a_.get("data-econ-num")), comps.get(a_.get("data-econ-den"))
        why = ("no single entity has its key" if len(cands) != 1 else
               "the entity lacks a component it names" if num is None or den is None or not float(den) else
               f"{len(ms)} figures in {text.strip()!r}" if len(ms) != 1 else
               f"shows {text.strip()!r}, its components give {float(num) / float(den):,.2f}"
               if abs(_signed(ms[0]) - float(num) / float(den)) > 1.0 else "")
        if why:
            failures.append({"artifact": art.name, "code": "DERIVED_RATIO_MISMATCH", "key": a_.get("data-econ-dkey", ""),
                             "quantity": "ratio", "ratio": True, "detail": why, "context": art.context(node.start, node.end)})
    # Duplicate rows: one entity set presented twice in one table or block.
    seen_rows: dict = {}
    for r in art.rows:
        blk = _ancestor(r, _is_block)
        if blk is None:
            continue
        k = (id(blk), tuple(sorted(r.attrs.get("data-econ-row", "").split())))
        if k in seen_rows:
            failures.append({"artifact": art.name, "code": "DUPLICATE_ROW",
                             "key": " ".join(k[1]), "quantity": "",
                             "ratio": False, "detail": "one entity set is "
                             "presented in two rows of one table or block",
                             "context": art.context(r.start, r.start + 60)})
        seen_rows[k] = True
    t = art.doc.text
    for m in _MONEY.finditer(t):
        if art.anchored(m.start(), m.end()) or _negated_zero(t, m):
            continue
        v = _signed(m)
        if detail:
            continue          # detail sheets: payload purity, below
        kind = "PRICE" if float(round(abs(v))) in allow else "UNMATCHED"
        if kind == "UNMATCHED" and _quoted_beside_its_pmid(t, m):
            kind = "PRICE"
        if kind == "UNMATCHED" and art.is_illustrative(m.start(), m.end()):
            kind = "ILLUSTRATIVE"
        if kind == "UNMATCHED" and art.is_estimate(m.start(), m.end()) and any(abs(round(abs(v)) - n) <= 1 for n in estimate_numbers):
            kind = "ESTIMATE"
        out.append({"value": v, "context": art.context(m.start(), m.end()),
                    "kind": kind, "ratio": False,
                    "reason": "" if kind in ("PRICE", "ILLUSTRATIVE", "ESTIMATE") else "UNANCHORED"})
    if ratio_scan and not detail:
        for s, e, kind, v in _ratio_matches(t):
            if art.anchored(s, e) or not art.in_scope(s, e):
                continue
            k = ("INPUT" if art.is_input(s, e) else
                 "ILLUSTRATIVE" if art.is_illustrative(s, e) else
                 "ESTIMATE" if art.is_estimate(s, e) and any(abs(abs(v) - n) <= 0.5 for n in estimate_numbers) else "UNMATCHED")
            out.append({"value": v, "context": art.context(s, e), "kind": k,
                        "ratio": True, "text": t[s:e],
                        "reason": "" if k in ("INPUT", "ESTIMATE") else
                        "UNANCHORED_RATIO"})
    if not art.whole_scope:
        for n in art.doc.nodes:
            cls = n.attrs.get("class", "").split()
            if any(c in cls for c in _ECON_CLASSES) and not (
                    "data-econ-scope" in n.attrs or _ancestor(
                        n, lambda x: "data-econ-scope" in x.attrs)):
                failures.append({"artifact": art.name, "code": "UNSCOPED",
                                 "key": "", "quantity": "", "ratio": False,
                                 "detail": f"<{n.tag} class="
                                           f"{n.attrs.get('class')!r}> is "
                                           "outside every economic scope",
                                 "context": art.context(n.start,
                                                        n.start + 60)})
    return {"rows": out, "failures": failures, "rendered": rendered,
            "stats": stats}


#: Ratios every run that has them must show: the econ table's per-row
#: return, and the pooled model's probability, cost-saving share and ICER.
REQUIRED_RATIOS = ("ROI", "P_COST_EFFECTIVE", "P_COST_SAVING", "ICER")
#: Derived dollar entities that must appear when they exist.
REQUIRED_DERIVED = ("HEADLINE", "RESIDUAL")

def _gates(failures, unmatched, unrendered, unrendered_ratios) -> dict:
    sign = [f for f in failures if f["code"] == "SIGN_MISMATCH"]
    ratio = ([f for f in failures if f["ratio"]
              and f["code"] != "SIGN_MISMATCH"]
             + [u for u in unmatched if u.get("ratio")
                and u["kind"] == "UNMATCHED"] + list(unrendered_ratios))
    entity = ([f for f in failures if not f["ratio"]
               and f["code"] != "SIGN_MISMATCH"]
              + [u for u in unmatched if not u.get("ratio")
                 and u["kind"] == "UNMATCHED"] + list(unrendered))
    return {"ENTITY_LEVEL_PARITY": "FAIL" if entity else "PASS",
            "SIGN_SENSITIVE_PARITY": "FAIL" if sign else "PASS",
            "RATIO_PARITY": "FAIL" if ratio else "PASS"}


def audit(built: dict, arts: dict[str, str], *,
          extra_prices: dict[float, str] | None = None,
          detail: dict[str, str] | None = None) -> dict:
    """Entity-level parity over rendered artifacts.

    `arts` are the economic artifacts proper; `detail` the findings-first
    sheets, whose unanchored figures are held to payload purity instead and
    whose anchored figures get every entity check.
    """
    from report import econ_anchor as ea
    from report.reader_text import identifiers_in_words
    idx, results, derived, payload = _index(built)
    allow = {**price_allowlist(built), **(extra_prices or {})}
    est_nums = _estimate_numbers(payload)
    per_artifact, unmatched, failures, rendered = {}, [], [], set()
    pid = {"pid_verified": 0, "pid_not_declared": 0, "pid_not_verifiable": 0}
    texts = []
    for group, is_detail in ((arts, False), (detail or {}, True)):
        for name, html in group.items():
            art = _Artifact(name, html, whole_scope=name != "report.html")
            texts.append(art.doc.text)
            got = _audit_artifact(art, idx, allow, detail=is_detail,
                                  ratio_scan=True,
                                  claims_unqualified=not ea.probability_claims_released(payload),
                                  estimate_numbers=est_nums)
            rows = got["rows"]
            per_artifact[name] = {
                k: sum(1 for r in rows if r["kind"] == k)
                for k in ("CANONICAL", "PRICE", "UNMATCHED", "RATIO",
                          "INPUT", "MISMATCHED", "ILLUSTRATIVE", "ESTIMATE")}
            unmatched += [dict(r, artifact=name) for r in rows
                          if r["kind"] in ("UNMATCHED", "MISMATCHED")]
            failures += got["failures"]
            rendered |= set(got["rendered"])
            for k in pid:
                pid[k] += got["stats"][k]
    # THE RAW ID OF A LEDGER CELL IS AN ATTRIBUTE, NOT TEXT (RC7 G7, 2026-12-03): the ledger prints a plain name and keeps the id in `data-econ-raw-id`, so a result with no value is "rendered" when its id is there
    raw_ids = [html_mod.unescape(m) for group in (arts, detail or {}) for h in group.values() for m in re.findall(r'data-econ-raw-id="([^"]*)"', h)]
    all_text = " ".join(texts + raw_ids)
    anchored_keys = {k for k, c in rendered if c is None}
    unrendered = [
        {"benefit_id": e.benefit_id, "quantity": e.quantity,
         "value": e.value}
        for e in results
        if (e.value is None and e.benefit_id
            and e.benefit_id not in all_text
            # the pipeline writes every page through the reader-text boundary, which says an identity in words
            # ("pooled analysis: net monetary benefit"): a result with no value is named by its words there
            and identifiers_in_words(e.benefit_id) not in all_text)
        or (e.value is not None and e.key not in anchored_keys)]
    unrendered += [
        {"benefit_id": e.benefit_id, "quantity": e.quantity,
         "value": e.value}
        for e in derived if e.quantity in REQUIRED_DERIVED
        and e.key not in anchored_keys]
    unrendered_ratios = [
        {"benefit_id": e.benefit_id, "quantity": e.quantity,
         "value": e.value, "key": e.key}
        for e in derived if e.quantity in REQUIRED_RATIOS
        and ea.ratio_released(payload, e) and e.key not in anchored_keys]
    return {
        "artifacts": per_artifact,
        "unmatched": unmatched,
        "unrendered_results": unrendered,
        "unrendered_ratios": unrendered_ratios,
        "failures": failures,
        "pathway_ids": pid,
        "gates": _gates(failures, unmatched, unrendered, unrendered_ratios),
    }


#: Report sections outside the economic scope, each with its reason.
NON_ECONOMIC_SECTIONS = {
    "blood-type": "a clinical test price quoted in the blood-type "
                  "interpretation, not an economic result",
}


def _economic_scope(html: str) -> str:
    """report.html without the sections listed above."""
    for sid in NON_ECONOMIC_SECTIONS:
        html = re.sub(r'<section[^>]*id="' + re.escape(sid)
                      + r'".*?</section>', " ", html, flags=re.S)
    return html


#: The economic artifacts a pipeline run writes beside its report.
RUN_ARTIFACTS = ("report.html", "economic_analysis.html", "economics.html",
                 "economics-findings-first.html", "economic_report.html",
                 # the audience editions (project, 2026-10-22)
                 "economic_payer_brief.html", "economic_heor_dossier.html", "economic_genomics_summary.html")


class _PayloadSet:
    """A canonical set read back from economics-payload.json, shaped like
    QualifiedEconomics for `audit`."""

    class _R:
        def __init__(self, d):
            self.unit, self.value = d.get("unit"), d.get("value")
            self.benefit_id, self.quantity = d.get("benefit_id"), d.get("quantity")
            self.components = tuple((c["quantity"], c["value"])
                                    for c in d.get("components") or ())

    def __init__(self, payload: dict):
        self.rows = list((payload.get("qualified_economics")
                          or {}).get("results") or ())
        self.results = [self._R(d) for d in self.rows]


def _payload_numbers(obj, out: set, *, fractions: bool = False) -> set:
    """Every number the payload carries, rounded to whole units (`fractions`: a number under 1 also as its percent)."""
    if isinstance(obj, bool):
        return out
    if isinstance(obj, (int, float)):
        out.add(round(abs(float(obj))))
        if fractions and 0 < abs(obj) <= 1:
            out.add(round(abs(float(obj)) * 100))
    elif isinstance(obj, dict):
        for v in obj.values():
            _payload_numbers(v, out, fractions=fractions)
    elif isinstance(obj, (list, tuple)):
        for v in obj:
            _payload_numbers(v, out, fractions=fractions)
    return out


#: The findings-first sheets are the decision-analytic detail of the pooled
#: model (PSA, tornado, frontier, testing decision, condition bridge). Their
#: unanchored figures are checked for PAYLOAD PURITY -- each must be a value
#: the payload carries, so the renderer computes nothing -- and every page
#: must state that its figures are unresolved model outputs. Their anchored
#: figures (the pooled result, its interval and its probabilities) are held
#: to every entity check.
DETAIL_ARTIFACTS = ("economics-findings-first.html",
                    # the six-page report and its audience editions (project, 2026-10-22): fixed sheets built from the payload,
                    # held to the same purity
                    "economic_report.html", "economic_payer_brief.html", "economic_heor_dossier.html",
                    "economic_genomics_summary.html")
STATE_STATEMENT = "State: the figures on this page are model outputs"


_DERIVED_SPAN = re.compile(r'<span data-econ-derived="ratio"[^>]*>.*?</span>', re.S)


def _strip_illustrative(html: str) -> str:
    """The text of every scale-ILLUSTRATIVE container removed (balanced on its own tag): a figure an illustration labels as one (the payer
    budget-impact sketch: stored terms times 1,000 members) is not a result and is not held to payload purity, exactly as the artifact
    audit exempts it (`Artifact.is_illustrative`)."""
    marker = 'data-econ-illustrative="scale"'
    while True:
        i = html.find(marker)
        if i < 0:
            return html
        s = html.rfind("<", 0, i)
        tag = re.match(r"<([a-zA-Z0-9]+)", html[s:]).group(1)
        depth, pos = 0, s
        rx = re.compile(r"<(/?)%s\b[^>]*>" % tag)
        end = len(html)
        for m in rx.finditer(html, s):
            depth += -1 if m.group(1) else 1
            if depth == 0:
                end = m.end()
                break
        html = html[:s] + " " + html[end:]


def purity(payload: dict, html: str) -> dict:
    # a derived ratio is checked against its entity's components by the artifact audit, not matched against the payload here
    html = _strip_illustrative(_DERIVED_SPAN.sub(" ", html))
    nums = _payload_numbers(payload, set())
    bad = [f for f in figures(html)
           if not any(abs(round(abs(f["value"])) - n) <= 1 for n in nums)]
    pages = html.count('<div class="foot">')
    return {"figures": len(figures(html)), "not_in_payload": bad,
            "pages": pages, "pages_stating_state":
                _text(html).count(STATE_STATEMENT)}


def run_dir_prices(payload: dict) -> dict[float, str]:
    """The prices of testing a run's own payload states, as the audit allows them in the pages: the strategies' costs, and the test the analysis
    charges (the testing decision's `charged_test_cost`, else the reference case's `test_cost`: the strategies are empty when the frontier
    is illustrative, and the commercial-cost section prints the charged test, so it must be allowed from the payload too)."""
    td = payload.get("testing_decision") or {}
    extra = {float(td[k]): "price of testing, stated as a price"
             for k in ("chip_cost", "wgs_cost", "incremental_chip_to_wgs_cost")
             if isinstance(td.get(k), int | float) and td[k]}
    charged = td.get("charged_test_cost") or (payload.get("reference_case") or {}).get("test_cost")
    if isinstance(charged, int | float) and charged:
        extra.setdefault(float(round(charged)), "price of the test the analysis charges, stated as a price")
    return extra


def audit_run_dir(run_dir) -> dict:
    """Parity over a real pipeline run's own payload and artifacts."""
    import json
    run = Path(run_dir)
    payload = json.loads((run / "economics-payload.json").read_text())
    arts = {n: (run / n).read_text(encoding="utf-8")
            for n in RUN_ARTIFACTS if (run / n).exists()}
    detail = {n: arts.pop(n) for n in DETAIL_ARTIFACTS if n in arts}
    if "report.html" in arts:
        arts["report.html"] = _economic_scope(arts["report.html"])
    td = payload.get("testing_decision") or {}
    voi = {"test_cost": td.get("wgs_cost"), "price": {
        "a_la_carte_total": td.get("market_price_a_la_carte"),
        "consolidated": td.get("market_price_consolidated"),
        "items": td.get("market_price_items") or [], "totals": td.get("market_price_totals") or {}}}
    built = {"qualified": _PayloadSet(payload), "payload": payload,
             "voi_result": voi,
             "personal_econ": {"not_monetized": [
                 {"indicative_cost": f.get("intervention_cost")}
                 for f in payload.get("findings") or ()
                 if f.get("reason_not_monetized")]}}
    extra = run_dir_prices(payload)
    out = audit(built, arts, extra_prices=extra, detail=detail)
    out["artifacts_checked"] = sorted(arts)
    out["detail_purity"] = {n: purity(payload, h) for n, h in detail.items()}
    # EVERY PRICED DECISION-MODEL ROW IS A CANONICAL RESULT, IN ITS OWN CLASS
    # (2026-09-27): the check that the d12a33a run would have failed -- a
    # $90,492 row the ledger never saw. Rendering is the audit above; this
    # is the ledger side, row by row, so a value cannot hide behind an empty
    # legacy aggregate.
    from econ.qualification.qualified_surface import modeled_coverage
    mt = payload.get("modeled_total") or {}
    cov = modeled_coverage(mt, (payload.get("qualified_economics") or {})
                           .get("results") or ())
    out["modeled_coverage"] = cov
    out["gates"]["MODELED_COVERAGE"] = (
        "PASS" if cov["reconciles"] or not mt.get("available") else "FAIL")
    return out


def main(argv=None) -> int:
    from tools.demo.econ_reference_scenario import artifacts, build
    argv = sys.argv[1:] if argv is None else argv
    if "--run-dir" in argv:
        a = audit_run_dir(argv[argv.index("--run-dir") + 1])
    else:
        b = build()
        a = audit(b, artifacts(b))
    for n, c in a["artifacts"].items():
        print(f"{n:24s} canonical={c['CANONICAL']:3d} price={c['PRICE']:3d} "
              f"unmatched={c['UNMATCHED']:3d} ratio={c['RATIO']:3d} "
              f"input={c['INPUT']:3d} mismatched={c['MISMATCHED']:3d}")
    print(f"canonical results not rendered anywhere: "
          f"{len(a['unrendered_results'])}")
    print(f"required ratios not rendered anywhere: "
          f"{len(a['unrendered_ratios'])}")
    for n, d in (a.get("detail_purity") or {}).items():
        print(f"{n:24s} figures={d['figures']:3d} "
              f"not_in_payload={len(d['not_in_payload']):3d} "
              f"pages={d['pages']} stating_state={d['pages_stating_state']}")
    if a.get("modeled_coverage") is not None:
        c = a["modeled_coverage"]
        _fmt = lambda v: "not summed" if v is None else f"{v:,.2f}"      # noqa: E731
        print(f"modeled coverage: missing={len(c['missing'])} "
              f"mismatched={len(c['mismatched'])} "
              f"evidence rows={_fmt(c['evidence_rows_sum'])} "
              f"research rows={_fmt(c['research_rows_sum'])}")
    p = a["pathway_ids"]
    print(f"pathway ids: verified={p['pid_verified']} "
          f"not_declared={p['pid_not_declared']} "
          f"not_verifiable={p['pid_not_verifiable']}")
    for g, v in a["gates"].items():
        print(f"{g} = {v}")
    if "--list" in argv:
        for n, d in (a.get("detail_purity") or {}).items():
            for r in d["not_in_payload"]:
                print(f"  [{n}] NOT IN PAYLOAD {r['value']:>12,.0f} | "
                      f"{r['context']}")
        for r in a["unmatched"]:
            print(f"  [{r['artifact']}] {r['kind']} {r.get('reason', '')} "
                  f"{r['value']:>12,.2f} | {r['context']}")
        for f in a["failures"]:
            print(f"  [{f['artifact']}] {f['code']} {f['quantity']} "
                  f"{f['detail']}")
        for r in a["unrendered_results"]:
            print(f"  NOT RENDERED: {r}")
        for r in a["unrendered_ratios"]:
            print(f"  RATIO NOT RENDERED: {r}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
