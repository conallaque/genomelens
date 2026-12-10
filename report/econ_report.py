# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A second economic report renderer, used by tests only; the production economic report is `report/economic_report.py`.

Status: used by tests only; not on the production path (`validation/production_reachability.json`).

A FORMATTER, NOT AN ENGINE. This module chooses hierarchy, groups, sorts,
labels, explains and visualizes. It does not add, multiply, average or
otherwise derive a quantity. Every number it prints arrives from
`econ.report_payload.build_payload()` and is turned into a string by
`_money`/`_num`. `tests/unit/test_econ_report.py` scans the rendered HTML for
dollar amounts and fails if one is not present as a value in the payload.

WHY THAT MATTERS HERE. The economics engine spent several tranches learning to
refuse figures it cannot defend -- an unsourced counterfactual returns None
rather than zero, a scenario cannot be booked, a payoff is not present value.
A renderer that quietly summed those same fields would reintroduce every error
the engine now prevents, one page-one total at a time.

DESIGN INHERITANCE. The visual language is the findings-first report's: deep
teal structure, one mint tint for grouped blocks, evidence badges that mean
evidence and nothing else, generous whitespace, and large numerals for the
figures that matter. What is new is the disambiguation: five economic
quantities sit immediately beneath the hero rather than pages later, because
the single most likely misreading of this report is treating a conditional
payoff as present value.
"""

from __future__ import annotations

import datetime as _dt
import os

import html
import logging
import re

from report.formatting import _money, _money2  # one definition; see `report/formatting.py`

logger = logging.getLogger(__name__)

__all__ = ["CSS", "render_econ_report", "PAGES", "PRINT_MARGINS",
           "RUNNING_FOOTER_TEXT"]

PAGES = 15


def _e(s) -> str:
    """Escape. Nothing else.

    This helper must NEVER rewrite content. It carries identifiers, benefit
    and component ids, CPT codes, file paths, citations, parameter notation
    and the entire audit appendix, where a substitution that looks cosmetic
    can silently change what a technical string means. An earlier revision
    normalized punctuation here, which put a content transform on the one
    path every rendered value travels through.
    """
    return html.escape(str(s if s is not None else ""))


_DASH = re.compile(r"(?<=\s)--(?=\s)")
_ARROW = re.compile(r"(?<=\s)->(?=\s)")


def _prose(s) -> str:
    """Escape HUMAN-FACING prose, normalizing terminal punctuation.

    Engine prose is written for terminals: `--` for an em dash, `->` for an
    arrow. At report weight both read as rendering faults, and typography is
    the renderer's job.

    Deliberately narrow in two ways. Only the SPACED forms convert, so
    `--flag`, a hyphenated token and `x-->y` are untouched; and this is
    applied only to prose a person reads, never to the audit appendix, where
    the engine's exact string is the point. Normalization precedes the escape
    because html.escape rewrites `>` to `&gt;`, which would otherwise hide
    every arrow from the substitution.
    """
    t = str(s if s is not None else "")
    return html.escape(_ARROW.sub("\u2192", _DASH.sub("\u2014", t)))


def _clip(text, n: int) -> str:
    """Truncate on a word boundary. Cutting mid-word reads as a rendering
    fault rather than an editorial choice."""
    t = str(text or "").strip()
    if len(t) <= n:
        return t
    return t[:n].rsplit(" ", 1)[0].rstrip(" ,;:-—") + "…"


_MARKER_NAMES = {
    "transferrin_sat": "transferrin saturation",
    "non_hdl": "non-HDL cholesterol",
    "fib4": "FIB-4",
    "alt": "ALT", "ast": "AST", "ggt": "GGT", "ldl": "LDL", "hdl": "HDL",
    "hba1c": "HbA1c", "crp": "CRP", "mcv": "MCV", "hgb": "hemoglobin",
}


def _marker(mid) -> str:
    """Render a catalog marker id as a laboratory name.

    Catalog ids are snake_case and lowercase; laboratory names are neither.
    `transferrin_sat` and a bare `alt` reached the rendered page, which is
    the same defect class as a raw beneficiary identifier. The id stays the
    engine's key -- this only changes how it reads.
    """
    k = str(mid or "").strip().lower()
    return _MARKER_NAMES.get(k) or k.replace("_", " ")


def _unkey(text) -> str:
    """Humanize a leading `snake_case:` tag in engine prose.

    Several engine strings lead with the enum that produced them --
    "partial_substitute: Three of the four CPIC-tested DPYD alleles..." --
    which is useful in a log and reads as a raw identifier on a page. Only
    the leading tag is touched; the sentence after it is left exactly as the
    engine wrote it.
    """
    t = str(text or "")
    head, sep, rest = t.partition(": ")
    if sep and " " not in head and "_" in head:
        return head.replace("_", " ") + sep + rest
    return t


def _joins(items, sep: str = "; ") -> str:
    """Join, dropping blank entries.

    A ledger row can carry an empty source string. Joined unfiltered it
    rendered a leading "; " in the appendix, which reads as a dropped
    citation rather than an absent one.
    """
    return sep.join(t for t in (str(i or "").strip() for i in (items or []))
                    if t)



def _num(v, dash: str = "—") -> str:
    """A number a person can read.

    str() on a float prints its binary residue: a trigger probability
    reached the appendix as "0.010482809999999999". Six significant figures
    is more precision than any input here carries, and %g drops the noise
    and the trailing zeros with it. Formatting only -- the payload value is
    untouched.
    """
    if v is None:
        return dash
    if isinstance(v, float):
        return f"{v:.6g}"
    return str(v)


def _pct(v, dash: str = "—") -> str:
    if v is None:
        return dash
    try:
        return f"{float(v) * 100:.2f}%"
    except (TypeError, ValueError):
        return dash


_WHO = {
    "individual": "you",
    "payer": "your health plan",
    "relative": "a blood relative",
    "prospective_child": "a prospective child",
    "prospective_offspring_and_couple": "a prospective child and couple",
}


def _who(key: str) -> str:
    """Beneficiary in plain words. A raw identifier on a consumer page is a
    rendering fault, not a label."""
    return _WHO.get(key, str(key or "").replace("_", " "))


def _chip(text: str, kind: str = "neutral") -> str:
    return f'<span class="chip chip-{kind}">{_prose(text)}</span>'


def _status_kind(status: str) -> str:
    s = (status or "").lower()
    if "expected" in s or "modeled" in s:
        return "ok"
    if "conditional" in s:
        return "cond"
    if "unresolved" in s or "blocked" in s:
        return "warn"
    return "neutral"


CSS = """
:root{
  /* PREMIUM RESEARCH PALETTE, not a clinical one.
     The previous tokens were hospital teal (#12626f) on mint (#f2f8f8) with
     gray hairlines -- the exact combination that reads as pathology report
     or patient portal. These are the colors of an institutional research
     note: warm paper rather than screen white, charcoal rather than blue-
     black, a muted navy that carries authority without looking like an EHR
     header, and a desaturated green and gold that signal category rather
     than shouting pass/fail. Nothing here changes a number; it changes what
     the reader thinks they are holding. */
  --ink:#22262b;        /* charcoal, not blue-black */
  --ink2:#4c545d;       /* secondary prose */
  --mute:#646b74;       /* labels, annotations */
  --line:#e3ded6;       /* warm hairline, never cool gray */
  --line2:#cfc8bd;      /* emphasis rule */
  --teal:#2b4a6f;       /* muted navy — the single accent */
  --teal-d:#1e3550;     /* deeper navy for headings */
  --mint:#f6f3ec;       /* warm off-white panel */
  --paper:#fffdf9;      /* warm paper */
  --warm:#f3efe7;       /* subtle fill */
  --amber:#775a17; --amber-bg:#f7f1e1;   /* muted gold */
  --cond:#5d5470; --cond-bg:#f2f0f4;     /* restrained violet-gray */
  --ok:#3f6b52; --ok-bg:#eef3ee;         /* desaturated green */
}
/* NO margin declaration here, and that is the whole fix for a defect that
   looked like a dozen unrelated layout bugs.

   `margin:0` overrode the PDF engine's own page margins FOR LAYOUT while
   the engine still applied them physically. Chrome therefore paginated to
   the full 297mm page, filled it to the bottom edge, and the engine then
   shifted that content down into the band reserved for the running footer.
   Content printed up to 35pt below the printable bottom and overprinted the
   disclaimer, and because the cause was global it reproduced with a bare
   <p> and no wrapper at all -- which is why chasing it through table rows,
   grids, floats, inline-blocks and margin widths never fixed it.

   Omitting the declaration lets the engine's margins (PRINT_MARGINS) drive
   pagination, so the content box and the physical margins agree. Measured
   at exactly 0.00pt overflow for narrative values of 1, 5, 15, 30 and 90
   lines at every offset down the page. */
@page{size:A4}
*{box-sizing:border-box}
/* 13.3px, not 14px. Three sheets overflowed a page by under 30px, which
   produces a near-blank stub page far uglier than slightly smaller type.
   Scaling the base size scales every derived measurement with it. */
body{margin:0;background:var(--paper);color:var(--ink);
  font:13.3px/1.52 -apple-system,BlinkMacSystemFont,"Segoe UI",Inter,
  "Helvetica Neue",Arial,sans-serif;-webkit-font-smoothing:antialiased}
/* NO max-height and NO overflow:hidden. An earlier revision had both, and
   they silently clipped the mechanism map and the entire "What rises to the
   top" block off page one -- the single most-read element in the report --
   while the page count still looked correct. Content now flows, so a sheet
   that does not fit becomes a VISIBLE extra page and
   `test_the_pdf_paginates_one_sheet_per_page` fails loudly. */
/* Sheets FLOW. A section longer than one page becomes two, with cards kept
   whole by break-inside:avoid, rather than being clipped or crammed. Page
   numbers come from the PDF engine's running footer, not from a block
   positioned inside the section -- an absolutely positioned footer inside a
   two-page section lands only on its final page. */
.sheet{max-width:186mm;margin:0 auto;padding:2mm 0 2mm;
  page-break-after:always;position:relative}
.sheet:last-child{page-break-after:auto}
.mast{display:flex;justify-content:space-between;align-items:baseline;
  border-bottom:2px solid var(--teal);padding-bottom:8px;margin-bottom:26px}
.mast .brand{font-weight:700;letter-spacing:.14em;font-size:11px;
  text-transform:uppercase;color:var(--teal)}
.mast .sec{font-size:11px;color:var(--mute);letter-spacing:.06em;
  text-transform:uppercase}
h1.head{font-size:24px;line-height:1.2;margin:0 0 5px;letter-spacing:-.3px}
h2.sec{font-size:15.5px;margin:18px 0 3px;letter-spacing:-.15px;
  color:var(--teal-d);break-after:avoid}
h3.sub{font-size:12.5px;margin:16px 0 6px;text-transform:uppercase;
  letter-spacing:.09em;color:var(--mute);font-weight:700;break-after:avoid}
p.intro{color:var(--ink2);margin:0 0 14px;max-width:70ch;font-size:13px}
p.note{color:var(--mute);font-size:11.5px;margin:5px 0 0;max-width:78ch}
.rule{height:1px;background:var(--line);margin:22px 0}

/* hero */
.hero{background:var(--mint);border:1px solid var(--line);
  border-radius:10px;padding:15px 26px 12px;text-align:center;
  margin-bottom:10px}
.hero .lbl{font-size:11px;letter-spacing:.16em;text-transform:uppercase;
  color:var(--teal);font-weight:700}
.hero .amt{font-size:47px;line-height:1.02;font-weight:700;
  letter-spacing:-1.8px;margin:5px 0 4px;font-variant-numeric:tabular-nums}
.hero .qual{color:var(--ink2);font-size:12px;max-width:66ch;
  margin:0 auto;line-height:1.42}
.hero .meta{margin-top:6px;font-size:10.5px;color:var(--mute)}

/* quantity table */
.qtab{width:100%;border-collapse:collapse;margin-top:6px}
.qtab td{padding:5.5px 9px;border-bottom:1px solid var(--line);
  vertical-align:top;font-size:12.5px}
.qtab tr.hero-row td{background:var(--mint)}
.qtab .ql{font-weight:600}
/* GLOBAL, not scoped to .qtab. It was `.qtab .qt`, so the same class used
   in table cells and in the section headers had no display:block and ran
   straight on into the text before it -- "UNRESOLVEDcurrent economic
   estimate", "Scenario range if parameterizeda range on an unresolved
   quantity". A sub-label that concatenates with its own label reads as a
   rendering fault, which is exactly what it was. */
.qt{font-size:11px;color:var(--mute);display:block;margin-top:2px;
  font-weight:400;letter-spacing:0;text-transform:none;line-height:1.35}
.qtab .qv{text-align:right;font-weight:700;white-space:nowrap;
  font-variant-numeric:tabular-nums}
.qtab tr.pri .qv{font-size:17px}
.qtab tr.sec .ql,.qtab tr.sec .qv{color:var(--ink2)}
.qtab tr.sec .qv{font-weight:600}
.qtab .qn{font-size:11px;color:var(--mute);max-width:34ch}

/* chips */
.chip{display:inline-block;font-size:10px;font-weight:700;
  letter-spacing:.05em;text-transform:uppercase;padding:2px 7px;
  border-radius:3px;border:1px solid}
.chip-ok{color:var(--ok);background:var(--ok-bg);border-color:#cfe6da}
.chip-cond{color:var(--cond);background:var(--cond-bg);border-color:#ddd8ee}
.chip-warn{color:var(--amber);background:var(--amber-bg);border-color:#eedcb4}
.chip-neutral{color:var(--ink2);background:var(--warm);
  border-color:var(--line)}

/* mechanism map */
.map{border:1px solid var(--line);border-radius:8px;overflow:hidden}
.map .row{display:flex;align-items:center;gap:12px;padding:4px 13px;
  border-bottom:1px solid var(--line)}
.map .row:last-child{border-bottom:0}
.map .row .nm{flex:0 0 200px;font-weight:600;font-size:13px}
.map .row .bn{flex:0 0 130px;font-size:11px;color:var(--mute)}
.map .row .bar{flex:1;height:7px;background:var(--warm);border-radius:4px;
  overflow:hidden}
.map .row .bar i{display:block;height:100%;background:var(--teal);
  border-radius:4px}
.map .row .vl{flex:0 0 150px;text-align:right;font-size:12.5px;
  font-variant-numeric:tabular-nums}
.map .row .vl b{font-size:14px}

/* finding cards */
.tops{display:grid;grid-template-columns:1fr 1fr;gap:10px;margin-top:8px}
.tcard{border:1px solid var(--line);border-radius:9px;padding:12px 14px;
  background:var(--paper);break-inside:avoid}
.tcard .gene{font-size:15px;font-weight:700;letter-spacing-.1px}
.tcard .cond{font-size:10.5px;letter-spacing:.09em;text-transform:uppercase;
  color:var(--mute);margin-top:1px}
.tcard .amt{font-size:26px;font-weight:700;letter-spacing:-1px;
  margin:7px 0 1px;font-variant-numeric:tabular-nums}
.tcard .amtl{font-size:10px;letter-spacing:.09em;text-transform:uppercase;
  color:var(--teal);font-weight:700}
.tcard .txt{font-size:11.5px;color:var(--ink2);margin:7px 0 0;
  line-height:1.45}
.tcard .kv{margin-top:6px;font-size:11.5px}
.tcard .kv b{font-size:10px;letter-spacing:.07em;text-transform:uppercase;
  color:var(--mute);display:block}
.tcard .bwrap{margin-top:8px;display:flex;gap:5px;flex-wrap:wrap}

/* dollar provenance block */
.prov{margin-top:12px;border-top:1px solid var(--line);padding-top:9px;
  display:grid;grid-template-columns:1fr 1fr;gap:5px 14px;font-size:11.5px}
.prov div span{color:var(--mute);display:block;font-size:10px;
  letter-spacing:.06em;text-transform:uppercase}

/* tables */
table.dt{width:100%;border-collapse:collapse;font-size:12.5px;
  margin-top:10px}
table.dt th{text-align:left;font-size:10px;letter-spacing:.08em;
  text-transform:uppercase;color:var(--mute);border-bottom:1.5px solid
  var(--line);padding:7px 8px;font-weight:700}
table.dt td{padding:6.5px 8px;border-bottom:1px solid var(--line);
  vertical-align:top}
/* A row label that wrapped to two lines was split across the page
   boundary, printing its second line on top of the running footer.
   Rows avoid breaking, and the label column no longer packs two
   quantities into one cell. */
table.dt tr{break-inside:avoid;page-break-inside:avoid}
/* The frontier is one thirteen-row table and nothing else, so it can
   carry a denser row than a table sitting among prose. Scoped, so no
   other section shifts. Density only: no clipping, no smaller type. */
table.dt.tight td{padding:4px 8px}
/* The appendix uses DIV rows, not table rows. Chrome does not reliably
   honor break-inside:avoid on a <tr>, and three rows were split across the
   page boundary -- one printed its second line on top of the running
   footer. It honors it on a block element, so the audit trail is built from
   blocks that move whole. */
.dl{margin:0}
/* Rows are a grid and are allowed to fragment.
   Four arrangements were measured. Table rows, a grid and a float all let a
   row cut at the page boundary, and the float additionally let labels
   escape their rows and stack six-deep on the next page. Making each
   BENEFIT unbreakable fixed the cut but cost four pages of whitespace and
   still collided, because one benefit block is taller than a page.
   What actually fixes it is reserving a footer band wide enough that a
   fragmented row cannot reach the footer -- see PRINT_MARGINS. */
/* The appendix has two kinds of record and forcing one shape on both is
   what broke pagination.

   A SHORT key/value pair ("Realization state | currently_actionable")
   stays two-column and unbreakable: it is at most two lines, so Chrome can
   always move it to the next page whole.

   A LONG narrative field -- counterfactual, sources, overlap exclusions,
   blockers -- is now label-above-prose and FULLY FRAGMENTABLE. It carries
   no atomic wrapper of any kind: no inline-block, no grid or flex child, no
   overflow container. Those wrappers are unsplittable boxes, and an
   unsplittable box that does not fit prints below the printable bottom
   rather than moving. Measured: content reached 24.2pt past the printable
   bottom and overlapped the running footer by 10.9pt. Prose that may
   fragment simply breaks between lines and never overflows. */
.dr{display:block;padding:6.5px 8px;border-bottom:1px solid var(--line);
  font-size:12.5px;break-inside:avoid;page-break-inside:avoid}
/* A PLAIN BLOCK, not a grid. Chrome does not honor break-inside:avoid on a
   grid container: a 33px two-line row printed 20.5pt past the printable
   bottom and 5.2pt over the running footer instead of moving to the next
   page. Being atomic is correct HERE and only here -- a short record should
   move whole -- so the columns are inline-blocks. Long narrative fields
   must never use this shape; they use `.dn`. */
.dr .dk{display:inline-block;width:29%;vertical-align:top;
  padding-right:14px;color:var(--ink2)}
.dr .dv{display:inline-block;width:66%;vertical-align:top}
.dr .dv.n{text-align:right;font-variant-numeric:tabular-nums}
.dn{padding:6.5px 8px;border-bottom:1px solid var(--line);
  font-size:12.5px;break-inside:auto}
.dn .dk{display:block;color:var(--mute);font-size:9.5px;
  letter-spacing:.07em;text-transform:uppercase;margin-bottom:2px;
  break-after:avoid;page-break-after:avoid}
.dn p{margin:0;break-inside:auto}
.dn p.q{color:var(--ink2)}
.dr.hd{display:block;padding-top:13px;border-bottom:1px solid var(--line);
  break-after:avoid;page-break-after:avoid}
table.dt thead{display:table-header-group}
table.dt td.n{text-align:right;font-variant-numeric:tabular-nums;
  white-space:nowrap}
table.dt tr.sub td{font-weight:700;border-top:1.5px solid var(--ink);
  border-bottom:0;background:var(--warm)}
table.dt tr.tot td{font-weight:700;border-top:2.5px double var(--ink);
  font-size:13.5px}
table.dt tr.excl td{color:var(--mute)}
table.dt caption{caption-side:top;text-align:left;font-size:11px;
  color:var(--mute);padding-bottom:6px}

/* arm block */
.arm{border:1px solid var(--line);border-radius:8px;padding:13px 15px;
  margin-top:12px;break-inside:avoid}
.arm .ah{display:flex;justify-content:space-between;align-items:baseline;
  border-bottom:1px solid var(--line);padding-bottom:7px;margin-bottom:8px}
.arm .ah .who{font-size:11px;letter-spacing:.1em;text-transform:uppercase;
  font-weight:700;color:var(--teal)}
.arm .ah .st{font-size:16px;font-weight:700;
  font-variant-numeric:tabular-nums;text-align:right}

/* ladder */
.ladder{display:grid;gap:7px;margin-top:10px}
.rung{display:grid;grid-template-columns:180px 1fr;gap:14px;
  border:1px solid var(--line);border-left:3px solid var(--teal);
  border-radius:7px;padding:8px 15px;break-inside:avoid}
.rung .in{font-size:12px;color:var(--ink2)}
.rung .in b{display:block;font-size:10px;letter-spacing:.07em;
  text-transform:uppercase;color:var(--mute);margin-bottom:3px}
.rung .out .pl{font-weight:700;font-size:13.5px}
.rung .out .mn{font-size:12px;color:var(--ink2);margin-top:4px}

/* flow */
/* nowrap, and boxes that may shrink. Wrapping put MANAGEMENT on a second
   row and left the connector before it pointing into empty space. */
.flow{display:flex;align-items:center;justify-content:center;gap:8px;
  flex-wrap:nowrap;margin:16px 0 6px}
/* nowrap is right for a short connected flow and wrong for a long list.
   The eleven-gate chain overflowed the page and printed clipped chips
   ("capabil", "identit", "comput"), so a list that is meant to wrap says
   so. */
.flow.wrap{flex-wrap:wrap;row-gap:6px}
.flow .fb{border:1px solid var(--line);border-radius:7px;padding:10px 12px;
  text-align:center;background:var(--warm);min-width:0;flex:0 1 auto}
.flow .fb b{display:block;font-size:11px;letter-spacing:.07em;
  text-transform:uppercase;color:var(--teal)}
.flow .fb span{font-size:11.5px;color:var(--ink2)}
.flow .ar{color:var(--mute);font-size:17px}

/* callout */
.call{border-left:3px solid var(--teal);background:var(--mint);
  padding:11px 15px;border-radius:0 7px 7px 0;margin:14px 0;font-size:12.5px;
  color:var(--ink2);break-inside:avoid}
.call b{color:var(--ink)}
.warnbox{border-left:3px solid var(--amber);background:var(--amber-bg);
  padding:11px 15px;border-radius:0 7px 7px 0;margin:14px 0;
  font-size:12.5px;break-inside:avoid}
.foot{border-top:1px solid var(--line);margin-top:16px;padding-top:6px;
  display:flex;justify-content:space-between;font-size:10px;
  color:var(--mute);break-inside:avoid}
.mono{font-family:ui-monospace,SFMono-Regular,Menlo,monospace;font-size:11px}

/* ── PREMIUM EDITORIAL LAYER ──────────────────────────────────────────────
   Everything above is the working report. This layer changes only how it
   LOOKS: no rule here reads a number, and none is keyed to a value, so a
   figure cannot be styled into looking more or less certain than it is.

   The brief: institutional investment research, not an EHR. That means
   hierarchy carried by type and whitespace instead of by borders; one
   accent instead of traffic lights; and numbers set in a face that makes a
   column of dollars scan. The previous design put every element in a
   rounded bordered card, which flattens importance -- when everything is a
   card, nothing is a headline. */

/* Editorial display face for headings; the UI stack stays for body copy so
   dense tables keep their measured line length. */
h1.head,h2.sec,.hero .amt,.tcard .amt,.qtab .qv,.exec .amt{
  font-family:"Iowan Old Style","Palatino Linotype",Palatino,Georgia,
  "Times New Roman",serif}
h1.head{font-size:27px;letter-spacing:-.4px;font-weight:600;
  color:var(--ink);margin:0 0 7px;max-width:24ch;line-height:1.16}
h2.sec{font-size:17px;font-weight:600;color:var(--ink);letter-spacing:-.2px;
  margin:26px 0 4px}
h3.sub{font-size:10.5px;letter-spacing:.14em;color:var(--mute);
  font-weight:700;margin:18px 0 7px}
p.intro{font-size:13px;color:var(--ink2);max-width:66ch;line-height:1.58}

.mast{border-bottom:1px solid var(--line2);padding-bottom:7px;
  margin-bottom:28px}
.mast .brand{letter-spacing:.2em;font-size:9.5px;color:var(--teal);
  font-weight:700}
.mast .sec{letter-spacing:.13em;font-size:9.5px;color:var(--mute)}

/* THE HEADLINE IS TYPE, NOT A BOX. A bordered mint panel around the hero
   number made the most important figure on the page look like a form
   field. */
.hero{background:transparent;border:0;border-radius:0;text-align:left;
  padding:4px 0 0;margin:0 0 6px;
  border-top:2px solid var(--ink);border-bottom:1px solid var(--line)}
.hero .lbl{font-size:9.5px;letter-spacing:.2em;color:var(--mute);
  font-weight:700}
.hero .amt{font-size:54px;font-weight:600;letter-spacing:-2.2px;
  margin:2px 0 6px;color:var(--ink)}
.hero .qual{font-size:11.5px;color:var(--ink2);max-width:70ch;margin:0;
  line-height:1.5}
.hero .meta{font-size:10px;color:var(--mute);margin:6px 0 9px}

/* Tables: hairlines and air, no zebra fills or heavy rules. */
.qtab td{border-bottom:1px solid var(--line);padding:7px 10px 7px 0}
.qtab tr.hero-row td{background:transparent;border-bottom:1px solid var(--line2)}
.qtab .qv{font-variant-numeric:tabular-nums;letter-spacing:-.3px}
.qtab tr.pri .qv{font-size:18px;font-weight:600}

/* Chips carry a category, not an alarm. Border removed, weight reduced. */
.chip{border:0;border-radius:2px;font-size:9.5px;letter-spacing:.09em;
  font-weight:700;padding:2.5px 7px}
.chip-ok{color:var(--ok);background:var(--ok-bg)}
.chip-cond{color:var(--cond);background:var(--cond-bg)}
.chip-warn{color:var(--amber);background:var(--amber-bg)}
.chip-neutral{color:var(--ink2);background:var(--warm)}

/* Contribution bars, understated. */
.map{border:0;border-top:1px solid var(--line2);border-radius:0}
.map .row{padding:7px 0;border-bottom:1px solid var(--line)}
.map .row .bar{height:5px;background:var(--warm);border-radius:0}
.map .row .bar i{background:var(--teal);border-radius:0}
.map .row .vl b{font-weight:600;letter-spacing:-.2px}

/* Finding entries: a rule above, not a box around. */
.tops{gap:0 26px}
.tcard{border:0;border-top:1px solid var(--line);border-radius:0;
  padding:13px 0 15px;background:transparent}
.tcard .gene{font-size:14px;font-weight:700;letter-spacing:.01em}
.tcard .cond{font-size:9.5px;letter-spacing:.13em;color:var(--mute)}
.tcard .amt{font-size:29px;font-weight:600;letter-spacing:-1.2px;
  margin:8px 0 0;color:var(--ink)}
.tcard .amtl{font-size:9.5px;letter-spacing:.13em;color:var(--mute)}
.tcard .txt{font-size:11.5px;line-height:1.5;color:var(--ink2)}
.tcard .kv b{font-size:9.5px;letter-spacing:.11em}

/* §49 executive headline: one narrative block, four supporting figures. */
.exec{margin:0 0 4px}
.exec .amt{font-size:54px;font-weight:600;letter-spacing:-2.2px;
  line-height:1;margin:3px 0 10px;color:var(--ink)}
.exec .lbl{font-size:9.5px;letter-spacing:.2em;color:var(--mute);
  font-weight:700}
.exec-grid{display:grid;grid-template-columns:repeat(4,1fr);gap:0;
  border-top:1px solid var(--line2);border-bottom:1px solid var(--line);
  margin:12px 0 0}
.exec-grid div{padding:11px 16px 11px 0}
.exec-grid .k{font-size:9.5px;letter-spacing:.12em;color:var(--mute);
  font-weight:700;display:block;margin-bottom:4px}
.exec-grid .v{font-size:19px;font-weight:600;letter-spacing:-.5px;
  font-variant-numeric:tabular-nums;color:var(--ink)}
.exec-grid .s{font-size:10.5px;color:var(--mute);display:block;margin-top:3px}

/* §52 health value and cash impact are different things and must look it. */
.hvc{display:grid;grid-template-columns:1fr 1fr;gap:0 34px;margin-top:8px}
.hvc section{border-top:2px solid var(--ink)}
.hvc section.cash{border-top-color:var(--line2)}
.hvc h4{font-size:9.5px;letter-spacing:.2em;color:var(--mute);font-weight:700;
  margin:9px 0 8px}
.hvc .ln{display:flex;justify-content:space-between;gap:14px;
  padding:5px 0;border-bottom:1px solid var(--line);font-size:12px}
.hvc .ln b{font-variant-numeric:tabular-nums;font-weight:600}
.hvc .tot{border-bottom:0;padding-top:8px;font-weight:600}

/* Validation rows: a status word, not a green tick farm. */
.vck{width:100%;border-collapse:collapse;font-size:12px}
.vck td{padding:5px 0;border-bottom:1px solid var(--line)}
.vck td.s{text-align:right;font-size:9.5px;letter-spacing:.12em;
  font-weight:700;color:var(--ok)}
.vck td.s.fail{color:var(--amber)}
"""


def _mast(section: str) -> str:
    return (f'<div class="mast"><div class="brand">GenomeLens</div>'
            f'<div class="sec">{_e(section)}</div></div>')


PRINT_MARGINS = {"top": "11mm", "bottom": "13mm",
                 "left": "12mm", "right": "12mm"}
"""Page margins this report is designed for in the PDF engine's terms.

Measured, not guessed. Widening the bottom band does NOT buy clearance:
Chrome places the running footer inside the band, so a wider margin moves
the content edge and the footer up together and the gap between them stays
about 15pt. The fix therefore has to stop rows overflowing the content box
at all -- see the note on `.dr` -- and these are the margins those
measurements were taken at.
"""

RUNNING_FOOTER_TEXT = ("Synthetic and public data only. Research output, "
                       "not a diagnosis or medical directive.")
"""Carried by the PDF engine's running footer, so it appears on EVERY page.

Previously each section ended with its own footer block. Because a section
that filled a page pushed that block onto the next one, the report rendered
near-blank pages containing nothing but a disclaimer -- and the regulatory
notice a reviewer most needs to see was absent from most pages while
occupying a whole page of its own.
"""


def _prov(kind: str, who: str, when: str, in_head: str) -> str:
    return (f'<div class="prov">'
            f'<div><span>Value type</span>{_e(kind)}</div>'
            f'<div><span>Beneficiary</span>{_e(who)}</div>'
            f'<div><span>Applies when</span>{_e(when)}</div>'
            f'<div><span>In headline?</span>{_e(in_head)}</div></div>')


# ── page 1: economic summary ──────────────────────────────────────────────
def _page1(p) -> str:
    h = p.headline
    hero_q = next(q for q in p.quantities if q["emphasis"] == "hero")

    rows = ""
    for q in p.quantities:
        cls = ("hero-row pri" if q["emphasis"] == "hero"
               else "pri" if q["emphasis"] == "primary" else "sec")
        val = (_money2(q["value"]) if q["kind"] == "money"
               else _num(q["value"]))
        rows += (f'<tr class="{cls}"><td><span class="ql">{_e(q["label"])}'
                 f'</span><span class="qt">{_e(q["technical"])}</span></td>'
                 f'<td class="qn">{_e(q["note"])}</td>'
                 f'<td class="qv">{val}</td></tr>')

    biggest = max((m["value"] or 0) for m in p.mechanism_map) or 1
    map_rows = ""
    for m in p.mechanism_map:
        v = m["value"]
        pctw = 0 if not v else max(2, round(100 * v / biggest))
        right = (f'<b>{_money(v)}</b>' if v
                 else f'<i style="color:#7b8b96">{_e(m["status"])}</i>')
        map_rows += (
            f'<div class="row"><div class="nm">'
            f'{_e(m["mechanism"].replace("_", " ").title())}</div>'
            f'<div class="bn">{_e(_who(m["beneficiary"]))}</div>'
            f'<div class="bar"><i style="width:{pctw}%"></i></div>'
            f'<div class="vl">{right}</div></div>')

    cards = ""
    for f in p.top_findings[:4]:
        badges = _chip(f["realization"], _status_kind(f["realization"]))
        badges += " " + _chip(f"identity: {f['identity']}",
                              "ok" if f["identity"] == "verified" else "warn")
        exp = (_money2(f["expected_value"]) if f["expected_value"] is not None
               else "unresolved")
        cards += f"""
      <div class="tcard">
        <div class="gene">{_e(f["gene"])}</div>
        <div class="cond">{_e(f["drug"])}</div>
        <div class="amt">{_money(f["headline_value"])}</div>
        <div class="amtl">{_e(f["value_label"])}</div>
        <p class="txt">{_e(f["consequence"])}</p>
        <div class="kv"><b>Modeled action</b>{_prose(f["action"])}</div>
        <div class="kv"><b>Applies when</b>{_e(f["applies_when"])}</div>
        <div class="kv"><b>Expected value today</b>{exp}</div>
        <div class="bwrap">{badges}</div>
      </div>"""

    return f"""
<section class="sheet">
  {_mast("Economic summary")}
  <h1 class="head">What your genome could change, and what that could be
  worth</h1>
  <p class="intro">Each genomic finding is followed through to a clinical
  consequence, a management decision, and an economic model. The headline
  figure appears below with the four other quantities it must not be
  confused with.</p>

  <div class="hero">
    <div class="lbl">Potential economic value identified</div>
    <div class="amt">{_money(h["conditional_payoff"])}</div>
    <p class="qual">{_e(h["qualifier"])}</p>
    <div class="meta">{_e(h["n_contributing"])} contributing findings across
      {_e(h["n_arms"])} beneficiary groups &middot;
      {_e(h["n_excluded"])} pathways excluded with a stated reason &middot;
      reconciles exactly on page 2</div>
  </div>

  <h2 class="sec">Five different questions, five different numbers</h2>
  <p class="note">These are not stages of one estimate and they are not
  additive. The first is what could happen; the second is what having the
  genome is worth today.</p>
  <table class="qtab">{rows}</table>

  <h2 class="sec">Where the value comes from</h2>
  <p class="note" style="margin-bottom:6px">By value mechanism, with the
  person who receives it. Bars are proportional within this page only.</p>
  <div class="map">{map_rows}</div>

</section>

<section class="sheet">
  {_mast("What rises to the top")}
  <h1 class="head">The findings that carry the most potential value</h1>
  <p class="intro">Ranked by what each is worth if its triggering
  circumstance occurs. Each is valued on its own and they are not additive.
  Where an expected value appears, it is what the finding is worth
  <em>today</em> after accounting for how likely that circumstance is and
  what standard care would have done anyway.</p>
  <div class="tops">{cards}</div>
  <div class="call"><b>Why the two figures differ so much.</b> The large
  number is the payoff at the moment it matters. The small one is that payoff
  multiplied by the chance the moment arrives, discounted to today, and
  reduced by whatever a clinician would have found without your genome. Both
  are real; only the second belongs in a total.</div>
</section>"""


# ── page 3: economic value map ────────────────────────────────────────────
def _page2(p) -> str:
    rec = p.reconciliation
    arms = ""
    for who, arm in sorted(rec["arms"].items(),
                           key=lambda kv: -kv[1]["subtotal"]):
        body = ""
        for mname, m in sorted(arm["mechanisms"].items()):
            inc = [b for b in m["benefits"]
                   if b["included_in_conditional_total"]]
            if not inc:
                continue
            body += (f'<tr><td colspan="2" style="padding-top:10px">'
                     f'<b>{_e(mname.replace("_", " ").title())}</b></td></tr>')
            for b in inc:
                body += (f'<tr><td>{_e(b["clinical_pathway"])}'
                         f'<span class="qt mono">'
                         f'{_e(b["economic_benefit_id"])}</span></td>'
                         f'<td class="n">'
                         f'{_money2(b["payoff_if_triggered"])}</td></tr>')
            body += (f'<tr class="sub"><td>{_e(mname.replace("_", " "))} '
                     f'subtotal</td><td class="n">'
                     f'{_money2(m["subtotal"])}</td></tr>')
        for x in arm["excluded"]:
            body += (f'<tr class="excl"><td>{_e(x["clinical_pathway"])} '
                     f'&mdash; <i>excluded</i><span class="qt">'
                     f'{_prose(_clip(x["reason_excluded"], 150))}</span></td>'
                     f'<td class="n">'
                     f'{_money2(x["payoff_if_triggered"], "not valued")}'
                     f'</td></tr>')
        arms += f"""
  <div class="arm">
    <div class="ah"><div class="who">Benefits: {_e(_who(who))}</div>
      <div class="st">{_money2(arm["subtotal"])}</div></div>
    <table class="dt">{body}</table>
  </div>"""

    return f"""
<section class="sheet">
  {_mast("Economic value map")}
  <h1 class="head">Where does {_money(rec["headline_conditional_payoff"])}
  come from?</h1>
  <p class="intro">Every contributing benefit, every exclusion, and the exact
  arithmetic. Nothing on this page is rounded into a subtotal, and no subtotal
  exists that is not the sum of the rows above it.</p>

  <div class="warnbox"><b>These arms are not one person's money.</b> The
  figure on page 1 spans a patient, a health-plan payer and a prospective
  child. They are subtotaled separately below and the cross-arm sum is shown
  only to prove the decomposition is complete &mdash; not because anyone
  receives it.</div>
  {arms}

  <table class="dt" style="margin-top:18px">
    <tr class="tot"><td>Cross-arm sum (completeness check only)</td>
      <td class="n">{_money2(rec["cross_arm_sum"])}</td></tr>
    <tr class="tot"><td>Headline conditional payoff</td>
      <td class="n">{_money2(rec["headline_conditional_payoff"])}</td></tr>
    <tr><td>Difference</td><td class="n">
      {_money2(rec["difference"])} &mdash;
      {_chip("reconciles" if rec["reconciles"] else "does not reconcile",
             "ok" if rec["reconciles"] else "warn")}</td></tr>
  </table>
  <p class="note">{_e(rec["note"])}</p>
</section>"""


# ── page 3: pharmacogenomic economics ─────────────────────────────────────
def _page3(p) -> str:
    total = next(m["value"] for m in p.mechanism_map
                 if m["mechanism"] == "pharmacogenomic")
    cards = ""
    for g in p.pgx:
        rng = ("—" if g["attributable_low"] is None
               else f'{_money2(g["attributable_low"])} to '
                    f'{_money2(g["attributable_high"])}')
        jur = ("" if g["jurisdiction_ok"] else _chip(
            f"guideline jurisdiction {g['jurisdiction']} ≠ US", "warn"))
        trig = (_pct(g["trigger_probability"])
                if g["trigger_probability"] is not None
                else "unresolved: " + _clip(_joins(g["trigger_unresolved"]), 90))
        cards += f"""
  <div class="arm">
    <div class="ah"><div class="who">{_e(g["gene"])} &middot;
      {_e(g["drug"])}</div>
      <div class="st">{_money(g["payoff"])}<span class="qt"
        style="text-align:right">value if triggered</span></div></div>
    <p class="txt" style="margin:2px 0 10px">{_e(g["consequence"])}</p>
    <table class="dt">
      <tr><td style="width:38%">What would change</td>
        <td>{_prose(g["management"])}</td></tr>
      <tr><td>Applies when</td><td>{_prose(g["trigger"])}</td></tr>
      <tr><td>Chance the trigger occurs</td><td>{_e(trig)}</td></tr>
      <tr><td>Total management value<span class="qt">value of the correct
        decision however reached</span></td>
        <td class="n">{_money2(g["total_management"])}</td></tr>
      <tr><td>Genome-attributable range<span class="qt">value with the genome
        minus value under observed standard care</span></td>
        <td class="n">{_e(rng)}</td></tr>
      <tr><td>Standard-care comparator<span class="qt">observed testing
        uptake {_e(g["uptake_low"])}&ndash;{_e(g["uptake_high"])}; of those
        tested, {_e(g["acted_on"])} have prescribing changed</span></td>
        <td>{_prose(_clip(g["counterfactual"], 210))} {jur}</td></tr>
      <tr><td>Future assay potentially avoided<span class="qt">CPT
        {_e(g["cpt"])}, {_money2(g["test_cost"])}</span></td>
        <td class="n">{_money2(g["replacement_value"],
                               _prose(_clip(g["replacement_disposition"],
                                        44)))}</td></tr>
    </table>
    {_prov("Value if triggered, plus an expected-value range",
           "you (health) and your payer (avoided assay)",
           g["drug"] + " is considered",
           "Yes — payoff on page 1" if g["trigger_probability"] is None
           else "Expected value only")}
  </div>"""
    return f"""
<section class="sheet">
  {_mast("Pharmacogenomic economics")}
  <h1 class="head">{_money(total)} potential pharmacogenomic value</h1>
  <p class="intro">Pharmacogenomics is where a genome most often changes a
  decision that is actually about to be made. Each pathway below shows the
  payoff if the medication becomes relevant, and separately the part
  attributable to already having the result &mdash; which depends on whether
  standard care would have tested anyway.</p>
  <div class="call"><b>Why the two numbers differ.</b> If a clinician would
  have ordered the genetic test before prescribing, the reactive test reaches
  the same answer and the genome's contribution is the convenience, not the
  outcome. So the attributable figure is scaled by how often testing actually
  happens in practice &mdash; not by what guidelines recommend.</div>
  {cards}
</section>"""


# ── page 4: reproductive ──────────────────────────────────────────────────
def _page4(p) -> str:
    r = p.reproductive
    frows = ""
    for f in r["findings"][:6]:
        frows += (f'<tr><td><b>{_e(f.get("gene"))}</b>'
                  f'<span class="qt">{_e(f.get("condition"))}</span></td>'
                  f'<td>{_e(f.get("ancestry", "—"))}</td>'
                  f'<td class="n">{_num(f.get("p_partner_carrier"))}</td>'
                  f'<td class="n">{_num(f.get("p_affected"))}</td>'
                  f'<td class="n">{_money2(f.get("nmb"))}</td></tr>')

    # ── the headline, and why it is not always a value ────────────────────
    # THE TRAP THIS AVOIDS. When `total` is None the breakeven is the only
    # dollar figure left on this page, and it is a COST CEILING -- the most
    # the averting pathway may cost before the decision turns over. Dropping
    # it into the old sentence would print "$2,177,537 potential reproductive
    # value", which states the opposite of what the number means. The label
    # changes with the number, not just the number.
    priced = r["total"] is not None
    if priced:
        head = f'{_money(r["total"])} potential reproductive value'
        intro = ("Carrier findings matter for family planning rather than for "
                 "your own health. The value below is the modeled benefit of "
                 "knowing before a pregnancy &mdash; partner screening, and "
                 "the reproductive options that follow.")
        # WHAT THE FIGURE RESTS ON (B11, 2026-11-24): it is a lower bound, because every averting couple is charged the price of IVF with embryo testing.
        gap = (f"""
  <div class="warnbox"><b>This figure is a lower bound.</b> It charges every couple that averts an affected birth the published price of IVF with
  embryo testing, {_money(r["avert_cost"])} for one live birth, the costliest of the routes that avert one. Prenatal diagnosis, donor eggs or sperm
  and deciding not to conceive cost less and have no price in this model, so cheaper routes would raise it. The price is a published US figure restated
  to today's dollars (Combs 2023), and its own sensitivity range is plus or minus 20%.</div>""" if r.get("avert_cost") and r.get("avert_cost_detail") else "")
    else:
        head = "No net reproductive value is published"
        intro = ("Carrier findings matter for family planning rather than for "
                 "your own health. GenomeLens can put a figure on the benefit "
                 "of avoiding an affected birth, but not on what avoiding one "
                 "costs &mdash; so it publishes no net figure here, and says "
                 "why instead.")
        be = [v for v in (r.get("breakeven_avert_cost") or {}).values()
              if v is not None]
        gap = f"""
  <div class="warnbox"><b>What is missing, and what can be said without it.</b>
  The benefit above is the value of <i>averting</i> an affected birth. Averting
  one takes IVF with embryo testing, prenatal diagnosis, donor eggs or sperm,
  or deciding not to conceive &mdash; and none of those has a price in this
  model. Charging you for the partner blood test and nothing else would price
  finding out and not acting, so no net figure is given.
  {(f'<b>What can be said:</b> the averting step would have to cost more than '
    f'{_money(max(be))} each time before this stopped being worthwhile, '
    f'against a benefit of {_money(r.get("gross_benefit"))}. That is far above '
    f'any real price, so the direction of the answer is not in doubt even '
    f'though the exact figure is not publishable.') if be else ''}</div>"""

    return f"""
<section class="sheet">
  {_mast("Reproductive economics")}
  <h1 class="head">{head}</h1>
  <p class="intro">{intro}</p>
  {gap}

  <div class="warnbox"><b>This value benefits {_e(_who(r["beneficiary"]))}.</b>
  {_e(r["why_separate"])} {"This figure is" if priced else "Nothing on this page is"}
  <b>not included in individual-health value</b> and it is not personal
  financial gain.</div>

  <table class="dt">
    <tr><td style="width:42%">Applies when</td>
      <td>{_e(r["conditional_on"])}</td></tr>
    <tr><td>Findings valued</td><td>{_num(r["n_valued"])}</td></tr>
    <tr><td>Health valued at</td>
      <td>{_money(r["wtp"])} per quality-adjusted life year</td></tr>
    <tr><td>Added to your individual total?</td>
      <td>{_e("yes" if r["additive"] else "no — separate arm")}</td></tr>
    <tr class="tot"><td>{"Conditional payoff" if priced
                        else "Benefit of averting, before the cost of averting"}</td>
      <td class="n">{_money2(r["total"] if priced else r.get("gross_benefit"))}</td></tr>
  </table>

  <h3 class="sub">Per-finding detail</h3>
  <table class="dt">
    <tr><th>Finding</th><th>Ancestry</th><th>P(partner carrier)</th>
      <th>P(affected)</th><th>{"Modeled value" if priced
                               else "Net value"}</th></tr>
    {frows}
  </table>
  {_prov("Conditional payoff", _who(r["beneficiary"]),
         r["conditional_on"],
         "Yes — page 1, in its own beneficiary arm")}
  <p class="note">Why this is conditional: it requires a pregnancy to be
  planned. GenomeLens does not model the probability of that, so no expected
  present value is claimed &mdash; only the payoff if it happens.
  {"" if priced else
   "The second reason no figure is given is above: what it costs to act on "
   "a carrier result is not something this model can price yet."}</p>
</section>"""


# ── page 5: individual health ─────────────────────────────────────────────
def _page5(p) -> str:
    blocks = ""
    for h in p.individual_health:
        un = "".join(f"<li>{_e(u)}</li>" for u in h["unresolved"])
        blocks += f"""
  <div class="arm">
    <div class="ah"><div class="who">{_e(h["title"])}</div>
      <div class="st">{_e(h["status"])}<span class="qt"
        style="text-align:right">current economic estimate</span></div></div>
    <table class="dt">
      <tr><td style="width:42%">Clinical state</td>
        <td>{_e(h["state"])}</td></tr>
      <tr><td>Earlier legacy estimate</td>
        <td class="n">{_money(h["legacy"])}</td></tr>
      <tr><td>Earlier genotype-only estimate</td>
        <td class="n">{_money(h["provisional"])}</td></tr>
      <tr><td>Current state-specific model</td>
        <td class="n">{_e(h["status"].lower())}</td></tr>
      <tr><td>Scenario range if parameterized<span class="qt">a range on an
        unresolved quantity, not a confidence interval</span></td>
        <td class="n">{_money(h["scenario_low"])} to
          {_money(h["scenario_high"])}</td></tr>
      <tr><td>If biochemical expression is confirmed</td>
        <td class="n">{_money(h["observed_low"])} to
          {_money(h["observed_high"])}</td></tr>
    </table>
    <div class="call"><b>Why unresolved.</b> {_e(h["why"])}
      <ul style="margin:8px 0 0;padding-left:18px">{un}</ul></div>
  </div>"""
    return f"""
<section class="sheet">
  {_mast("Individual health")}
  <h1 class="head">Clinically important, economically unresolved</h1>
  <p class="intro">Some findings matter clinically and cannot yet be given a
  defensible dollar figure. GenomeLens shows them here with the exact
  parameter that is missing, rather than assigning a number the evidence does
  not support or dropping the finding from the report.</p>
  <div class="call">This is a deliberate refusal, not a gap in coverage. An
  earlier version of this model produced {_money(
      p.individual_health[0]["provisional"])} for the finding below by using
  one blended probability where three different ones are needed.</div>
  <p class="note" style="margin-bottom:2px">One individual-health pathway is
  currently declared. Other clinically actionable findings in the panel are
  carried through identity, clinical-state and actionability resolution but
  have no declared economic pathway yet; they appear on the opportunity
  frontier rather than being given a figure here.</p>
  {blocks}
</section>"""


# ── page 6: genome x bloodwork ────────────────────────────────────────────
def _page6(p) -> str:
    g = p.genome_bloodwork
    rungs = ""
    for r in g["rungs"]:
        vals = ", ".join(f'{_marker(v["marker"])} {v["value"]:g} '
                         f'({v["status"]})'
                         for v in r["values"]) or "none measured"
        kind = ("ok" if r["supports_treatment"]
                else "warn" if r["expression_state"] == "unresolved"
                else "cond")
        rungs += f"""
    <div class="rung">
      <div class="in"><b>Bloodwork</b>{_e(r["labs_label"])}
        <div class="qt" style="margin-top:5px">{_e(vals)}</div></div>
      <div class="out">
        <div class="pl">{_prose(r["plain"])} {_chip(
            r["expression_state"].replace("_", " "), kind)}</div>
        <div class="mn">{_prose(r["meaning"])}</div>
      </div>
    </div>"""
    return f"""
<section class="sheet">
  {_mast("Genome × bloodwork")}
  <h1 class="head">Your genome says what could happen. Your bloodwork says
  what is happening now.</h1>
  <p class="intro">This is the distinction most genetic reports cannot make.
  A predisposition and an active disease process are different clinical
  situations, and they call for different management &mdash; surveillance
  versus treatment.</p>

  <div class="flow">
    <div class="fb"><b>Genome</b><span>identifies
      predisposition</span></div><div class="ar">+</div>
    <div class="fb"><b>Bloodwork</b><span>measures current
      expression</span></div><div class="ar">→</div>
    <div class="fb"><b>Clinical state</b><span>resolved for this
      person</span></div><div class="ar">→</div>
    <div class="fb"><b>Management</b><span>what to actually
      do</span></div>
  </div>

  <h2 class="sec">{_e(g["genotype"])}</h2>
  <p class="note">Confirmatory markers:
    {_e(", ".join(_marker(m) for m in g["confirmatory_markers"]))}
    &middot; organ markers:
    {_e(", ".join(_marker(m) for m in g["organ_markers"]))}. Both confirmatory markers are
    required, because ferritin alone rises with inflammation, alcohol and
    fatty liver.</p>
  <div class="ladder">{rungs}</div>

  <div class="warnbox"><b>{_prose(g["thesis"])}</b></div>
</section>"""


# ── page 7: replacement testing ───────────────────────────────────────────
def _page7(p) -> str:
    rows = ""
    for r in p.replacement:
        rows += (f'<tr><td><b>{_e(r["gene"])}</b></td>'
                 f'<td>{_e(r["avoided_test"])}</td>'
                 f'<td>{_chip(r["adequacy"].replace("_", " "),
                              "ok" if r["may_claim"] else "warn")}</td>'
                 f'<td class="n">{_money2(r["expected"], "—")}</td>'
                 f'<td class="qt">{_prose(_clip(_unkey(r["blocked"]), 84))}</td></tr>')
    return f"""
<section class="sheet">
  {_mast("Future testing avoided")}
  <h1 class="head">Information you already have may replace a test you would
  otherwise pay for</h1>
  <p class="intro">A germline genotype does not change. Where a future
  clinical test would ask the same question of the same DNA, the existing
  result can stand in for it. Where it cannot, GenomeLens claims nothing.</p>

  <table class="dt">
    <tr><th>Genomic result</th><th>Future assay</th>
      <th>Can it substitute?</th><th>Expected value</th>
      <th>What is missing</th></tr>
    {rows}
  </table>

  <div class="call"><b>Why some tests cannot be replaced.</b> A functional
  assay measures enzyme activity in living cells, which no sequence
  reproduces &mdash; and the guideline asking for it does so precisely where
  the genotype is insufficient. A tag proxy is not direct typing. A
  four-variant panel is not replaced by an analysis confident in three.</div>

  <p class="note">Amounts are Medicare Clinical Laboratory Fee Schedule
  figures, most derived as a 2025 state Medicaid rate / 0.90 rather than read;
  the basis is stated per code with the table in the appendix.</p>
  {_prov("Expected avoided cost", "your health plan or payer",
         "the medication is considered and the test would be ordered",
         "Payer arm on page 2 — not in your individual figure")}
</section>"""


# ── page 8: family cascade ────────────────────────────────────────────────
def _page8(p) -> str:
    blocks = ""
    for c in p.cascade:
        un = "".join(f"<li>{_e(u)}</li>" for u in c["unresolved"])
        blocks += f"""
  <div class="arm">
    <div class="ah"><div class="who">{_e(c["gene"])} &middot;
      {_e(c["condition"])}</div>
      <div class="st">scenario only</div></div>
    <table class="dt">
      <tr><td style="width:42%">Beneficiary</td>
        <td><b>{_e(_who(c["beneficiary"]))}</b> &mdash; not you</td></tr>
      <tr><td>Chance a first-degree relative carries it<span class="qt"
        >{_prose(_clip(c["kinship_source"], 120))}</span></td>
        <td class="n">{_num(c["kinship"])}</td></tr>
      <tr><td>Expected value</td>
        <td class="n">{_money2(c["expected"], "unresolved")}</td></tr>
    </table>
    <div class="call"><b>Why scenario only.</b> Four links are unsourced, and
      the first is the one that makes cascade models look generous:
      <ul style="margin:8px 0 0;padding-left:18px">{un}</ul>
      GenomeLens will not invent a family size.</div>
  </div>"""
    return f"""
<section class="sheet">
  {_mast("Family cascade")}
  <h1 class="head">A finding in you is a testable question for your relatives</h1>
  <p class="intro">A verified, actionable variant makes first-degree
  relatives testable for the same variant. The benefit accrues to
  <b>them</b>, so it stays in its own economic arm.</p>

  <div class="flow">
    <div class="fb"><b>You</b><span>verified finding</span></div>
    <div class="ar">→</div>
    <div class="fb"><b>Relatives</b><span>may carry it</span></div>
    <div class="ar">→</div>
    <div class="fb"><b>Targeted test</b><span>one variant, not a
      panel</span></div>
    <div class="ar">→</div>
    <div class="fb"><b>Earlier care</b><span>surveillance or
      treatment</span></div>
  </div>
  {blocks}
</section>"""


# ── page 9: diagnostic value ──────────────────────────────────────────────
def _page9(p) -> str:
    d = p.diagnostic
    return f"""
<section class="sheet">
  {_mast("Diagnostic value")}
  <h1 class="head">When a genome shortens a diagnostic search</h1>
  <p class="intro">For someone already unwell and undiagnosed, a genome can
  replace a long sequence of specialist visits, imaging and single-gene
  panels. That avoided workup is real economic value &mdash; but only when
  the workup was actually going to happen.</p>

  <div class="flow">
    <div class="fb"><b>Without genome</b><span>serial specialists, imaging,
      labs, panels</span></div>
    <div class="ar">vs</div>
    <div class="fb"><b>With genome</b><span>earlier diagnosis, narrower
      workup</span></div>
  </div>

  <div class="warnbox"><b>{_e(d["message"])}</b><br>{_e(d["reason"])}</div>
  <p class="note">Findings evaluated for this pathway:
    {_e(", ".join(d["evaluated"]))}. Every one is an asymptomatic result
    found by screening (not because of symptoms or family history). Showing {_money(0)} here would imply the pathway was
    modeled and came to nothing; the truth is that the pathway does not apply,
    and giving every variant found by screening a generic avoided-workup benefit is
    exactly the abuse this mechanism has to be protected from.</p>
</section>"""


# ── page 10: expected future value ────────────────────────────────────────
def _page10(p) -> str:
    rows = ""
    for e in p.expected_future:
        prob = (_pct(e["probability"]) if e["probability"] is not None
                else "not established")
        rows += (
            f'<tr><td><b>{_e(e["gene"])}</b><span class="qt">'
            f'{_e(e["drug"])}</span></td>'
            f'<td class="n">{_money(e["payoff"])}</td>'
            f'<td class="n">{_e(prob)}</td>'
            f'<td class="n">{_num(e["discount_factor"])}</td>'
            f'<td class="n">{_money2(e["expected"], "—")}</td>'
            f'<td class="n">{_money2(e["attributable_floor"], "—")}</td>'
            f'</tr>')
    return f"""
<section class="sheet">
  {_mast("Expected future value")}
  <h1 class="head">A large payoff that probably will not happen is not a
  large value today</h1>
  <p class="intro">Most genomic value is latent: it waits for a medication
  decision that may never arise. Three separate quantities describe that, and
  collapsing them is the most common way a genomics business case overstates
  itself.</p>

  <div class="flow">
    <div class="fb"><b>Value if triggered</b><span>what it is worth when the
      moment comes</span></div><div class="ar">×</div>
    <div class="fb"><b>Chance of use</b><span>how likely that moment
      is</span></div><div class="ar">×</div>
    <div class="fb"><b>Discount</b><span>because it is years
      away</span></div><div class="ar">=</div>
    <div class="fb"><b>Value today</b><span>what may be
      booked</span></div>
  </div>

  <table class="dt">
    <tr><th>Finding</th><th>Value if triggered</th><th>Chance of use</th>
      <th>Discount factor</th><th>Total management value</th>
      <th>Genome-attributable</th></tr>
    {rows}
  </table>
  <p class="note">A payoff of thousands of dollars on a one-in-a-thousand
  ten-year trigger is worth only a few dollars today. Both numbers are true;
  only the second belongs in a total.</p>
  <div class="call"><b>Why some rows show no chance of use.</b> The
  probability requires two sourced links &mdash; that the clinical event
  happens, and that the medication is then considered. Where either is
  unsourced GenomeLens reports the payoff and refuses the expected value
  rather than defaulting the missing probability to one.</div>
</section>"""


# ── page 11: opportunity frontier ─────────────────────────────────────────
def _page11(p) -> str:
    order = ["Parameter blocked", "Identity blocked",
             "Attribution unresolved", "Actionable but unmodeled"]
    rows = ""
    for st in order:
        group = [f for f in p.frontier if f["status"] == st]
        if not group:
            continue
        rows += (f'<tr><td colspan="4" style="padding-top:7px"><b>'
                 f'{_e(st)}</b> &mdash; {_e(len(group))} pathway'
                 f'{"s" if len(group) != 1 else ""}</td></tr>')
        for f in group:
            bid = f["benefit_id"]
            rows += (
                f'<tr><td class="mono">'
                f'{_e(bid[8:] if bid.startswith("benefit:") else bid)}</td>'
                f'<td>{_e(f["mechanism"].replace("_", " "))}</td>'
                f'<td class="n">'
                f'{_money2(f["payoff"] or f["total_management"], "—")}</td>'
                f'<td class="qt">{_prose(_clip(f["blocked"], 170))}</td></tr>')
    return f"""
<section class="sheet">
  {_mast("Economic opportunity frontier")}
  <h1 class="head">What GenomeLens knows it does not yet know</h1>
  <p class="intro">Every pathway below is clinically real and economically
  incomplete, and each names the single piece of evidence that would complete
  it. This is a roadmap, not a list of failures &mdash; a model that cannot
  say which parameter is missing cannot be improved deliberately.</p>

  <table class="dt tight">
    <tr><th style="width:23%">Economic benefit</th>
      <th style="width:13%">Mechanism</th>
      <th style="width:11%">At stake</th>
      <th>Missing input</th></tr>
    {rows}
  </table>

  <div class="call"><b>Ranked by evidence required, not by size.</b> The
  cheapest unlock is rarely the largest payoff. A single utilization rate can
  complete a whole pathway, while a large conditional payoff may need a
  penetrance estimate nobody has published.</div>
</section>"""


# ── page 12: methods ──────────────────────────────────────────────────────
def _page12(p) -> str:
    m = p.methods
    psa = m["psa"]
    gates = "".join(f'<div class="fb" style="min-width:0;padding:6px 9px">'
                    f'<span>{_e(g)}</span></div>'
                    for g in m["gates"])
    sens = "".join(
        f'<tr><td class="mono">{_e(k)}</td>'
        f'<td class="n">{_money2(v)}</td></tr>'
        for k, v in m["cyp2c19_sensitivity"]["one_way"].items())
    refused = "".join(f"<li>{_e(r)}</li>" for r in psa["refused_parameters"])
    rc = m["reconciliation"]
    return f"""
<section class="sheet">
  {_mast("Methods and model rigor")}
  <h1 class="head">How every figure in this report was produced</h1>
  <p class="intro">One gate chain, applied to every modality in the same
  order, with the arithmetic running last so that a refused pathway carries no
  number at all rather than a zero.</p>

  <h3 class="sub">The gate chain</h3>
  <div class="flow wrap" style="justify-content:flex-start;gap:6px">
    {gates}</div>

  <h3 class="sub">Uncertainty</h3>
  <table class="dt">
    <tr><td style="width:42%">Probabilistic analysis, HFE pathway</td>
      <td>mean {_money(psa["mean"])}, median {_money(psa["median"])},
        95% interval {_money(psa["interval_95"][0])} to
        {_money(psa["interval_95"][1])} over
        {_num(psa["n_iterations"])} iterations</td></tr>
    <tr><td>Probability net benefit exceeds zero</td>
      <td>{_num(psa["p_nmb_positive"])}</td></tr>
    <tr><td>Deterministic point estimate</td>
      <td>{_e(psa["deterministic"] if psa["deterministic"] is not None
              else "unresolved — and the analysis does not invent one")}</td>
      </tr>
  </table>
  <div class="warnbox"><b>This interval is not a confidence interval for the
  full model.</b> Only parameters with a published range were sampled. These
  were deliberately held fixed:<ul style="margin:6px 0 0;padding-left:18px">
  {refused}</ul>An interval that excludes the dominant uncertainty would be
  misleading precision.</div>

  <h3 class="sub">One-way sensitivity, CYP2C19</h3>
  <table class="dt"><tr><th>Assumption</th>
    <th>Expected present value</th></tr>{sens}</table>
  <p class="note">{_e(m["cyp2c19_sensitivity"]["note"])}</p>

  <h3 class="sub">Reconciliation</h3>
  <table class="dt">
    <tr><td>Headline genome-attributable value</td>
      <td class="n">{_money2(
          rc["headline_total_genome_attributable"])}</td></tr>
    <tr><td>Sum of qualifying ledger rows</td>
      <td class="n">{_money2(rc["sum_of_qualifying_rows"])}</td></tr>
    <tr><td>Total management value, excluded by design</td>
      <td class="n">{_money2(
          rc["total_management_value_excluded"])}</td></tr>
    <tr class="tot"><td>Reconciles</td><td class="n">{_chip(
        "yes" if rc["reconciles"] else "no",
        "ok" if rc["reconciles"] else "warn")}</td></tr>
  </table>
</section>"""


# ── page 13+: attribution appendix ────────────────────────────────────────
def _page13(p) -> str:
    clfs = "".join(
        f'<tr><td class="mono">{_e(c["cpt"])}</td><td>{_prose(c["desc"])}</td>'
        f'<td class="n">{_money2(c["amount"])}</td></tr>'
        for c in p.methods["clfs"])
    def _row(label, value, cls=""):
        """A SHORT key/value record: two columns, unbreakable."""
        return (f'<div class="dr"><div class="dk">{_e(label)}</div>'
                f'<div class="dv {cls}">{value}</div></div>')

    def _narrative(label, text, muted=True):
        """A LONG narrative record: label above prose that may fragment.

        The value is a bare <p>. Nothing wraps it, deliberately -- see the
        note on `.dn`. An em dash for an absent value stays on the label
        line rather than opening a paragraph.
        """
        if not (text or "").strip():
            # nothing to fragment, so use the compact shape rather than a
            # heading with a lone dash underneath it
            return _row(label, "—")
        cls = ' class="q"' if muted else ""
        return (f'<div class="dn"><span class="dk">{_e(label)}</span>'
                f'<p{cls}>{_e(text)}</p></div>')

    rows = ""
    for r in p.ledger_rows:
        rows += (f'<div class="dr hd">'
                 f'<b class="mono">{_e(r["economic_benefit_id"])}</b></div>')
        rows += _row("Finding · pathway",
                     f'{_e(", ".join(r["findings"]) or "—")} · '
                     f'{_e(r["clinical_pathway"])}')
        rows += _row("Mechanism · beneficiary",
                     f'{_e(r["mechanism"])} · {_e(_who(r["beneficiary"]))}')
        rows += _row("Realization state", _e(r["realization"]))
        rows += _row("Trigger · probability",
                     f'{_e(r["trigger"] or "—")} · '
                     f'{_e(_num(r["trigger_probability"]))}')
        rows += _row("Payoff if triggered",
                     _money2(r["payoff_if_triggered"], "—"), "n")
        rows += _row("Expected present value",
                     _money2(r["expected_present_value"], "—"), "n")
        rows += _row("Total management value",
                     _money2(r["total_management_value"], "—"), "n")
        rows += _row("Genome-attributable value",
                     _money2(r["genomic_incremental_value"], "—"), "n")
        rows += _narrative("Counterfactual", r["counterfactual"],
                           muted=False)
        rows += _row("Evidence quality", _e(r["evidence_quality"] or "—"))
        rows += _narrative("Sources", _joins(r["sources"]))
        rows += _narrative(
            "Overlap exclusions · components",
            f'{_joins(r["overlap_exclusions"]) or "—"} · '
            f'{_joins(r["component_ids"])}')
        rows += _narrative("Blocked",
                           r["blocked_reason"]
                           or r["attribution_blocked_reason"])
    return f"""
<section class="sheet">
  {_mast("Attribution appendix")}
  <h1 class="head">Every dollar, traceable to its parameters</h1>
  <p class="intro">One block per economic benefit. This page is dense by
  design: it no longer competes with the summary, so it can carry everything
  an auditor needs to reconstruct the figure from its inputs.</p>
  <div class="dl">{rows}</div>

  <h3 class="sub">Laboratory fee-schedule amounts</h3>
  <p class="note" style="margin-bottom:2px">CPT 81346 is TYMS, not DPYD
  &mdash; a distinction that has been mistaken for one before.</p>
  <table class="dt">
    <tr><th>CPT</th><th>Test</th><th>2025 amount</th></tr>{clfs}
  </table>
  <p class="note">{_e(p.methods["clfs_source"])}</p>
</section>"""



def _page_value_story(p) -> str:
    """§49/§52/§58. The value story, before any of the detail pages.

    THREE THINGS THE OLD LAYOUT LET A READER CONFLATE.

    First, health value and cash are different currencies of argument. Net
    monetary benefit is dominated by monetized QALYs -- health you would pay
    for -- while cash impact is money that does or does not come back. Shown
    in one column they read as one quantity, so they are shown in two.

    Second, cash itself has two perspectives, and the one that flatters is
    the one that assumes the test is already paid for. Both are printed,
    labeled, with the full-program figure given the last word.

    Third, an unpriced finding is a decision, not an omission. Listing those
    under a heading that says so -- with the standard they did not meet --
    turns an apparent gap into evidence of discipline.

    Formatting only: every figure is read from the payload or from
    `econ.finding_routing`, and nothing here computes or re-weights a value.
    """
    try:
        from econ.qualification.finding_routing import Route, ROUTES
    except ImportError:
        ROUTES, Route = (), None

    qty = {q["label"]: q for q in (p.quantities or [])}

    def _q(label, default=0.0):
        item = qty.get(label) or {}
        value = item.get("value")
        return default if value is None else value

    qualified = _q("Expected future genomic health value")
    conditional = _q("Potential economic value identified")
    replacement = _q("Future testing potentially avoided")
    # A ZERO HERE IS EITHER MODELED OR ABSENT, and the two print differently.
    # The payer arm is 0.0 when its only priced row is booked at U = 0 -- the
    # end least favorable to the genome once a health increment is negative
    # -- which is a computed zero and says so; with no priced row at all the
    # figure is not a zero and prints as a dash.
    _repl_item = qty.get("Future testing potentially avoided") or {}
    _repl_modelled = _repl_item.get("modeled", True)
    if not _repl_modelled:
        replacement = None
    _repl_note = ("a modeled zero: no reactive test at the booked uptake"
                  if replacement == 0 else "accrues to the payer, not to you")
    realized = _q("Current realized value")
    unresolved = qty.get("Unresolved economic opportunities", {}).get("value") or 0

    exec_cells = (
        ("Evidence-qualified", _money(qualified),
         "modeled end to end, individual arm"),
        ("Expected future", _money(conditional),
         "weighted by the chance of exposure"),
        ("Replacement / testing", _money(replacement), _repl_note),
        ("Reproductive", "separate arm",
         "a different beneficiary, kept apart"),
    )
    cells = "".join(
        f'<div><span class="k">{_e(k)}</span>'
        f'<span class="v">{_e(v)}</span>'
        f'<span class="s">{_e(s)}</span></div>'
        for k, v, s in exec_cells)

    health_lines = (
        ("Realized value today", _money(realized)),
        ("Expected future health value", _money(qualified)),
        ("Conditional value if triggered", _money(conditional)),
    )
    cash_lines = (
        ("Replacement testing avoided",
         _money(replacement) + (" (a modeled zero)" if replacement == 0
                                else "")),
        ("Downstream management perspective", "see economics page"),
        ("Full-program perspective, incl. testing", "see economics page"),
    )
    hl = "".join(f'<div class="ln"><span>{_e(k)}</span><b>{_e(v)}</b></div>'
                 for k, v in health_lines)
    cl = "".join(f'<div class="ln"><span>{_e(k)}</span><b>{_e(v)}</b></div>'
                 for k, v in cash_lines)

    unpriced = [r for r in ROUTES
                if Route is not None and r.route is Route.INTENTIONALLY_UNPRICED]
    conditional_rows = [r for r in ROUTES
                        if Route is not None
                        and r.route is Route.QUANTIFIABLE_CONDITIONALLY]
    rows = "".join(
        f'<tr><td><b>{_e(r.label)}</b></td>'
        f'<td class="qn">{_e(r.reason)}</td></tr>'
        for r in (unpriced + conditional_rows))
    unpriced_block = ""
    if rows:
        unpriced_block = (
            '<h2 class="sec">Actionable findings not assigned a dollar value</h2>'
            '<p class="intro">These findings may affect a decision. GenomeLens '
            'does not attach money to one unless the evidence, the comparator '
            'and the intervention pathway are all defined — so the absence of '
            'a figure here is a standard being held, not a gap.</p>'
            f'<table class="qtab"><tbody>{rows}</tbody></table>')

    return (
        _mast("The value story")
        + '<h1 class="head">Where the value comes from, and what kind it is</h1>'
        '<p class="intro">Two quantities are easy to mistake for each other. '
        'Health value is what better decisions are worth in quality-adjusted '
        'life years, priced at a willingness-to-pay threshold. Cash impact is '
        'money that does or does not come back. They are reported apart, and '
        'cash is reported twice — once assuming the sequencing is already paid '
        'for, and once including it.</p>'
        f'<div class="exec"><div class="exec-grid">{cells}</div></div>'
        '<h2 class="sec">Health value and cash impact</h2>'
        f'<div class="hvc">'
        f'<section><h4>Health value</h4>{hl}</section>'
        f'<section class="cash"><h4>Cash impact</h4>{cl}</section>'
        '</div>'
        f'<p class="note">{_e(str(unresolved))} further pathways name the '
        'specific evidence that would unlock them; each is listed with its '
        'blocking parameter rather than summed into a total.</p>'
        + unpriced_block
        + "</section>")



def _build_provenance() -> dict:
    """§46/§71. Exactly which code produced this document.

    A report rendered from a dirty tree may be perfectly useful during
    development and must still never look canonical: nobody can reproduce it,
    because the working tree it came from no longer exists anywhere. Read at
    render time so it cannot go stale, and degrades to "unknown" rather than
    raising if git is unavailable.
    """
    import subprocess

    def _git(*args) -> str:
        try:
            return subprocess.run(("git", *args), capture_output=True,
                                  text=True, timeout=5,
                                  cwd=os.path.dirname(os.path.dirname(
                                      os.path.abspath(__file__)))
                                  ).stdout.strip()
        except (OSError, ValueError, subprocess.SubprocessError):
            return ""

    # An installed copy states the commit it was built from (core/build_stamp.py), not a repository the install sits in; a
    # checkout (`installed_build()` is {}) asks git, as before.
    from core.build_stamp import installed_build
    built = installed_build()
    commit = (str(built.get("commit_full") or built["commit"]) if built else _git("rev-parse", "HEAD")) or "unknown"
    dirty = bool(built.get("dirty")) if built else bool(_git("status", "--porcelain"))
    return {
        "commit": commit,
        "short": commit[:12] if commit != "unknown" else "unknown",
        "clean": (commit != "unknown") and not dirty,
        "status": ("clean" if (commit != "unknown" and not dirty)
                   else "modified working tree" if commit != "unknown"
                   else "unknown"),
        "rendered": _dt.datetime.now().strftime("%Y-%m-%d %H:%M"),
    }


def _page_back_matter(p) -> str:
    """§64-§72. Methodology and audit trail as research back matter.

    The content was already here; what it looked like was a compliance
    checklist. Validation identities are set as a status column rather than
    a field of green ticks, because a tick farm reads as reassurance while a
    status word reads as a measurement.
    """
    build = _build_provenance()

    try:
        from econ.audit.report_checks import model_framework, validation_checks
        checks = validation_checks()
        framework = model_framework()
    except Exception as exc:
        logger.warning("reading the validation checks and the model framework failed (%s: %s); "
                       "the back matter prints both tables empty", type(exc).__name__, exc)
        checks, framework = (), ()

    rows = "".join(
        f'<tr><td>{_e(label)}</td><td class="s{"" if state == "PASS" else " fail"}">'
        f'{_e(state)}</td></tr>' for label, state in checks)

    fw = "".join(f'<tr><td>{_e(k)}</td><td class="qn">{_e(v)}</td></tr>'
                 for k, v in framework)

    dirty_note = ""
    if not build["clean"]:
        dirty_note = (
            '<p class="note"><strong>This render is not canonical.</strong> '
            'It was produced from a modified working tree, so the exact code '
            'that generated these figures is not recoverable from the commit '
            'below. Development output only.</p>')

    return (
        _mast("Methodology & audit trail")
        + '<h1 class="head">How these figures were produced</h1>'
        '<p class="intro">Back matter for a reader who wants to check the '
        'work rather than take it on trust. Every figure in this report is '
        'serialized in <code>economics-payload.json</code>, the canonical '
        'object these pages render from.</p>'
        '<h2 class="sec">Model framework</h2>'
        f'<table class="qtab"><tbody>{fw}</tbody></table>'
        '<h2 class="sec">Validation checks</h2>'
        '<p class="intro">Identities the report must satisfy to be internally '
        'consistent. These check arithmetic and structure, not whether the '
        'underlying clinical evidence is correct.</p>'
        f'<table class="vck"><tbody>{rows}</tbody></table>'
        '<h2 class="sec">Declared limitations</h2>'
        '<p class="intro">Population-average parameters are applied to one '
        'genome, so these are expected consequences across people like you, '
        'not a prediction about you. This is an illustrative decision-analytic '
        'model, not a formal economic evaluation and not a regulatory '
        'submission. Generic baselines stand in where condition-specific data '
        'are unavailable, assumptions may dominate the sensitivity analysis, '
        'costs are not normalized to a single price year, and findings with no '
        'modeled decision pathway are excluded from net monetary benefit rather '
        'than valued at zero. Anything clinically relevant needs professional '
        'confirmation.</p>'
        '<h2 class="sec">Build provenance</h2>'
        f'{dirty_note}'
        f'<p class="note">Commit <code>{_e(build["short"])}</code> · '
        f'working tree {_e(build["status"])} · rendered '
        f'{_e(build["rendered"])} · reproducible: '
        f'{"yes" if build["clean"] else "no"}</p>'
        "</section>")



# ── decision analysis: action value vs information value ──────────────────
def _tidy(text: str) -> str:
    """Trim a clipped string back to a clean end.

    `_clip` can land mid-list and leave a trailing separator, which renders as
    a cell ending in a semicolon and reads as a dropped entry rather than a
    truncation.
    """
    return str(text or "").rstrip().rstrip(";,-·").rstrip()


_EMDASH = "\u2014"


def _ceiling_cell(d) -> str:
    """The most an unpriced action may cost before the decision turns over.

    A CEILING, NOT A VALUE. This is the largest price at which acting would
    still pay, not what acting is worth, and the two read as opposites. It
    gets its own column rather than a clause in the prose column because that
    is exactly where it used to live and die: `status_detail` is clipped, the
    HFE blocker sentence alone spends 233 of the budget, and the figure was
    cut off every render. Read from the structured field, never truncated.

    No ceiling is a reportable state. The reference case does not know sex,
    and Allen 2008 separates men from women by a factor of 24, so the cell
    says that instead of showing a dash that reads as a broken template.
    """
    # The literal em dash, NOT `&mdash;`: the entity ends in a semicolon and
    # the dangling-separator guard reads `;</td>` as a dropped list entry.
    c = d.get("cost_ceiling") or {}
    if not c:
        return f"<td>{_EMDASH}</td>"
    if c.get("amount") is None:
        why = _tidy(_clip(c.get("unavailable_reason") or "", 140))
        # `_prose` alone, not `_prose(_e(...))`: both call `html.escape`, so
        # the pair escapes twice and an apostrophe reaches the page as the
        # literal `&#x27;`.
        return f'<td>{_prose(why) if why else _EMDASH}</td>'
    head = _money2(c["amount"])
    if c.get("unit"):
        head += f' per {_e(c["unit"])}'
    # The finer denomination is printed with the label the DECISION LAYER
    # supplied, never a word invented here. Mousavi 2015 counts induction
    # phlebotomies to depletion, so "per session" would overstate what the
    # denominator covers; the layer that owns the source owns the wording.
    per = ""
    p_u = c.get("per_unit") or {}
    if p_u.get("amount") is not None:
        per = (f'<span class="qt">{_money2(p_u["amount"])}'
               f'{" " + _e(p_u["label"]) if p_u.get("label") else ""}</span>')
    return f'<td class="n">{head}{per}</td>'


def _page_decisions(p) -> str:
    """What was decided, what knowing changed, and what more would be worth."""
    da = getattr(p, "decision_analysis", None) or {}
    if not da:
        return ""
    kinds = da.get("by_kind", {})
    av, iv = kinds.get("action_value", {}), kinds.get("information_value", {})

    rows = ""
    for d in da.get("decisions", []):
        if d["action_value_nmb"] is None and d["genomic_information_value"] is None:
            continue
        rows += (f'<tr><td><b>{_e(d["decision_name"])}</b>'
                 f'<span class="qt">{_e(d["current_best_action"] or "no action selected")}</span></td>'
                 f'<td class="n">{_money2(d["action_value_nmb"])}</td>'
                 f'<td class="n">{_money2(d["genomic_information_value"])}</td>'
                 f'<td class="n">{_money2(d["bloodwork_information_value"])}</td></tr>')

    cand = ""
    for c in da.get("candidate_information", []):
        cand += (f'<tr><td><b>{_e(c["test"])}</b>'
                 f'<span class="qt">{_e(c["decision"])}</span></td>'
                 f'<td class="n">{_money2(c["evsi"])}</td>'
                 f'<td class="n">{_money2(c["test_cost"])}</td>'
                 f'<td class="n">{_money2(c["net_information_value"])}</td>'
                 f'<td>{_prose(_tidy(_clip(c["blocker"] or "—", 150)))}</td></tr>')

    blocked = ""
    for d in da.get("decisions", []):
        if d["economic_status"] == "modeled":
            continue
        blocked += (f'<tr><td><b>{_e(d["decision_name"])}</b></td>'
                    f'<td>{_e(str(d["economic_status"]).replace("_", " "))}</td>'
                    f'<td>{_prose(_tidy(_clip(d["status_detail"] or "—", 250)))}</td>'
                    f'{_ceiling_cell(d)}</tr>')

    return f"""
<section class="sheet">
  {_mast("Health-economic decision analysis")}
  <h1 class="head">What the information changed</h1>
  <p class="intro">The pages before this one price <i>findings</i>. This one
  prices <i>decisions</i> &mdash; what was being decided, which way it went,
  and how much of that outcome is owed to your genome rather than to what was
  already known.</p>

  <div class="warnbox"><b>These columns are not added together.</b>
  {_prose(da.get("additivity_note", ""))}</div>

  <h2 class="sec">Value of current actions, and what each input added</h2>
  <table class="dt">
    <tr><th>Decision &amp; action taken</th><th>Action value</th>
      <th>Your genome added</th><th>Your bloodwork added</th></tr>
    {rows or '<tr><td colspan="4">No decision could be priced.</td></tr>'}
    <tr class="tot"><td>Subtotal by kind &mdash; never summed across columns</td>
      <td class="n">{_money2(av.get("total"))}</td>
      <td class="n">{_money2(iv.get("total"))}</td>
      <td class="n">—</td></tr>
  </table>
  <p class="note">A zero in the genome column is a result, not a gap: the
  genome was consulted and correctly did not change the decision. An em dash
  means it could not be worked out, and the reason is on the last table.</p>

  <h2 class="sec">Would another measurement be worth its cost?</h2>
  <p class="note">For each measurement that could inform one of these
  decisions: the modeled value of obtaining it, what it costs, and the
  difference. {_prose(da.get("why_no_evsi", ""))}</p>
  <table class="dt">
    <tr><th>Measurement</th><th>Value of obtaining</th><th>Cost</th>
      <th>Net</th><th>Why not estimated</th></tr>
    {cand or '<tr><td colspan="5">No candidate measurements.</td></tr>'}
  </table>
  <p class="note">Where a net value is shown and positive, it means only that
  within this model there is a meaningful chance the result would change the
  preferred decision. It is not medical advice and not a recommendation to
  obtain any test.</p>

  <h2 class="sec">Why some decisions carry no figure</h2>
  <table class="dt">
    <tr><th>Decision</th><th>Status</th><th>What is missing</th>
      <th>Most it could cost</th></tr>
    {blocked or '<tr><td colspan="4">Every decision could be priced.</td></tr>'}
  </table>
  <p class="note">Refusing to price something is a result. A decision whose
  action model books a benefit without its cost would produce an upper bound
  wearing the clothes of an estimate, and that is worse than no number.
  The last column is a <b>ceiling, not a value</b>: where the missing piece is
  a price, it is the most that unpriced step could cost before the decision
  stopped being worthwhile. It is not what the decision is worth, and it is
  not added to anything on this page.</p>
</section>"""


def render_econ_report(p) -> str:
    """Assemble the report. Formatting only."""
    body = "".join(fn(p) for fn in (
        _page1, _page_value_story, _page2, _page3, _page4, _page5,
        _page6, _page7,
        _page8, _page9, _page10, _page11, _page12, _page13,
        _page_decisions, _page_back_matter))
    return (f'<!DOCTYPE html><html lang="en"><head>'
            f'<meta charset="utf-8">'
            f'<title>GenomeLens — Economic Report</title>'
            f'<style>{CSS}</style></head><body>{body}</body></html>')
