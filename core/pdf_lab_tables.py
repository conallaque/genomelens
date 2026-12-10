# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Laboratory tables in a PDF health record, by layout rather than by OCR.

WHY A SEPARATE MODULE. `core/health_record_labs.py` reads structured XML,
where a value is a value because an element says so. A PDF has no such
statement: it has glyphs at coordinates, and a laboratory table is a
hypothesis about how those coordinates group. Keeping the hypothesis here,
behind an explicit extraction state, stops it from contaminating a parser
whose inputs are self-describing.

WHAT IS RECOGNIZED. The common clinical layout: a panel caption, a header
row containing a date/time column plus one column per analyte, then one row
per draw holding a value, an optional parenthesized reference interval, and
optional flags. Columns are assigned by x-proximity to the header token
rather than by reading order, because a blank cell is sometimes emitted as
a space, sometimes as nothing at all, and a reading-order parse silently
shifts every subsequent value by one column when that happens. A shifted
value is the worst possible failure here: it is a real number, in range,
attributed to the wrong analyte.

WHAT IS NOT DONE. No OCR. Embedded text and layout only. If a document has
no extractable text the state is LABS_PRESENT_BUT_UNPARSEABLE or
UNSUPPORTED_FORMAT, never an empty panel -- an empty panel is a claim that
the document holds no results, and that claim needs evidence.
"""
from __future__ import annotations

import re
from dataclasses import dataclass
from enum import Enum


class LabExtractionState(str, Enum):
    """Four outcomes that must never collapse into one another."""

    PARSED = "PARSED"
    #: Read successfully, and it genuinely contains no laboratory results.
    NO_LABS_PRESENT = "NO_LABS_PRESENT"
    #: Not a format this code reads at all.
    UNSUPPORTED_FORMAT = "UNSUPPORTED_FORMAT"
    #: Recognisably a lab document whose values could not be recovered --
    #: a scanned page with no text layer, a layout with no header row.
    LABS_PRESENT_BUT_UNPARSEABLE = "LABS_PRESENT_BUT_UNPARSEABLE"


class ExtractionMethod(str, Enum):
    EMBEDDED_TEXT_LAYOUT = "embedded_text_layout"
    OCR = "ocr"


@dataclass(frozen=True)
class PdfLabValue:
    label: str
    raw_value: str
    value: float | None
    operator: str = ""
    unit: str = ""
    ref_low: float | None = None
    ref_high: float | None = None
    abnormal_flag: str = ""
    date: str = ""
    panel: str = ""
    source_page: int | None = None
    extraction_method: str = ExtractionMethod.EMBEDDED_TEXT_LAYOUT.value
    parser_confidence: float = 1.0

    @property
    def is_numeric(self) -> bool:
        return self.value is not None


#: A parenthesized interval: (136-145), (0.50-1.20), (3.4 - 5.0)
#: Dash characters real PDFs use between range bounds. U+00AD is a SOFT
#: hyphen: invisible when rendered and in most terminals, and it survives
#: into the text layer, so a pattern matching only "-" silently drops
#: every interval in such a document.
_DASH = "-‐‑‒–—―­−"
_RANGE = re.compile(r"^\((?P<lo>-?\d+(?:\.\d+)?)\s*[" + _DASH + r"]\s*"
                    r"(?P<hi>-?\d+(?:\.\d+)?)\)$")
#: The same interval without parentheses, as row-oriented reports print it
#: in a dedicated "Reference Interval" column: 0.450-4.500, 4.14-5.80
_BARE_RANGE = re.compile(r"^(?P<lo>-?\d+(?:\.\d+)?)\s*[" + _DASH + r"]\s*"
                         r"(?P<hi>-?\d+(?:\.\d+)?)$")
#: Row-oriented header vocabulary. The analyte column and the result
#: column must BOTH be present, or a page of prose with the word "result"
#: in it would be read as a table.
_ROW_ANALYTE_COL = {"tests", "test", "test name", "analyte", "component",
                    "description"}
_ROW_RESULT_COL = {"result", "results", "value", "observed value"}
#: A value with optional trailing flag group(s): 131(*), 3.6(#)(2), 161(*#)
_VALUE = re.compile(r"^(?P<op>[<>]=?)?\s*(?P<num>-?\d+(?:\.\d+)?)"
                    r"(?P<flags>(?:\([^)]*\))*)$")
#: Flags that mean "abnormal" as opposed to a footnote reference.
_FLAG_CHARS = set("*#HL")
_DATE = re.compile(r"^\d{1,2}/\d{1,2}/\d{2,4}$")
_TIME = re.compile(r"^\d{1,2}:\d{2}")
#: Header tokens that start a table but are not analytes.
_NOT_AN_ANALYTE = {"date/time", "date", "time", "component", "value",
                   "ref", "range", "ref range", "units", "unit", "flag",
                   "specimen", "status"}


def _flag_of(raw_flags: str) -> str:
    """Abnormal markers only. `(1)` is a footnote, not a flag."""
    out = []
    for group in re.findall(r"\(([^)]*)\)", raw_flags or ""):
        g = group.strip()
        if g and all(c in _FLAG_CHARS for c in g):
            out.append(g)
        elif g.lower() in ("h", "l", "high", "low"):
            out.append(g.upper()[0])
    return "".join(out)


def _rows_by_band(words, tol: float = 3.0) -> list[tuple[float, list]]:
    """Group words into horizontal bands.

    A logical row is not one y value: a value and its footnote marker sit a
    few points apart. Banding on a tolerance is what keeps them together.
    """
    bands: list[tuple[float, list]] = []
    for x0, y0, x1, y1, w, *_ in sorted(words, key=lambda t: (t[1], t[0])):
        token = w.strip()
        if not token:
            continue
        for i, (y, items) in enumerate(bands):
            if abs(y - y0) <= tol:
                items.append((x0, token))
                break
        else:
            bands.append((y0, [(x0, token)]))
    return [(y, sorted(items)) for y, items in bands]


def _find_header(bands, start: int) -> tuple[int, list[tuple[float, str]]] | None:
    """The next row that looks like a column header for a lab table."""
    for i in range(start, len(bands)):
        _y, items = bands[i]
        labels = [t for _x, t in items]
        joined = " ".join(labels).lower()
        if "date/time" not in joined and "component" not in joined:
            continue
        cols = [(x, t) for x, t in items
                if t.lower() not in _NOT_AN_ANALYTE and not _DATE.match(t)]
        # ONE analyte is a table. Requiring two skipped a real
        # "Date/Time | RDW" table entirely, and RDW is a PhenoAge input --
        # so the threshold silently decided an input was unavailable. The
        # header still has to announce itself with a date/time or component
        # column, which is what keeps this from matching prose.
        if len(cols) >= 1:
            return i, cols
    return None


def extract_pdf_lab_tables(path: str) -> tuple[LabExtractionState,
                                               list[PdfLabValue], dict]:
    """(state, values, diagnostics). Never returns [] with state PARSED."""
    try:
        import fitz
    except ImportError:
        return (LabExtractionState.UNSUPPORTED_FORMAT, [],
                {"reason": "PyMuPDF not installed; no PDF backend"})

    try:
        doc = fitz.open(path)
    except Exception as exc:
        return (LabExtractionState.UNSUPPORTED_FORMAT, [],
                {"reason": f"could not open as PDF: {exc}"})

    out: list[PdfLabValue] = []
    total_chars = 0
    header_rows = 0

    for pno, page in enumerate(doc, start=1):
        words = page.get_text("words")
        total_chars += sum(len(w[4]) for w in words)
        if not words:
            continue
        bands = _rows_by_band(words)
        panel = ""
        idx = 0
        while True:
            found = _find_header(bands, idx)
            if not found:
                break
            hidx, cols = found
            header_rows += 1
            for back in range(hidx - 1, max(-1, hidx - 4), -1):
                cand = " ".join(t for _x, t in bands[back][1]).strip()
                if cand.isupper() and 3 <= len(cand) <= 40:
                    panel = cand
                    break
            idx = hidx + 1
            date = ""
            # consume rows until the next header
            nxt = _find_header(bands, idx)
            stop = nxt[0] if nxt else len(bands)
            pending: dict[str, dict] = {}
            for bi in range(idx, stop):
                _y, items = bands[bi]
                if _is_prose(items):
                    # Footnote rows sit inside the table and carry numbers:
                    # "(Abnormal if <60 mL/min/1.73m2" parsed as a value of
                    # <60 in whichever column its x-position fell under. A
                    # plausible number attributed to the wrong analyte is
                    # the worst failure this parser has, so a band holding
                    # any real word is prose and is skipped entirely.
                    continue
                for x, tok in items:
                    if _DATE.match(tok):
                        # The draw date is emitted BETWEEN the value row and
                        # its reference-interval row in this layout, so
                        # flushing here would orphan every interval. The
                        # draw ends when a column receives a SECOND value,
                        # not when a date appears.
                        date = tok
                        for slot in pending.values():
                            # setdefault is wrong here: the value branch
                            # already wrote an empty date, so the key
                            # exists and setdefault would keep the blank.
                            if not slot.get("date"):
                                slot["date"] = date
                        continue
                    if _TIME.match(tok):
                        continue
                    col = _nearest(cols, x)
                    if col is None:
                        continue
                    m = _RANGE.match(tok)
                    if m:
                        slot = pending.setdefault(col, {})
                        slot["ref_low"] = float(m.group("lo"))
                        slot["ref_high"] = float(m.group("hi"))
                        continue
                    v = _VALUE.match(tok)
                    if v:
                        slot = pending.setdefault(col, {})
                        if "raw" in slot:      # second value, new draw
                            _flush(pending, out, panel, pno)
                            slot = pending.setdefault(col, {})
                            slot["date"] = date
                        slot["raw"] = tok
                        slot["value"] = float(v.group("num"))
                        slot["operator"] = v.group("op") or ""
                        slot["flag"] = _flag_of(v.group("flags"))
                        slot["date"] = date
            _flush(pending, out, panel, pno)
            idx = stop

    if True:
        # SECOND LAYOUT. The first strategy reads analytes as COLUMN
        # headers. Consumer and reference-laboratory reports usually put
        # each analyte on its own ROW under a "Tests | Result | Flag |
        # Units | Reference Interval" header. Missing it did not merely
        # fail -- it produced NO_LABS_PRESENT, a positive claim that a
        # five-page laboratory report contained no laboratory results.
        for pno, page in enumerate(doc, start=1):
            rows = _row_oriented(page, pno)
            if rows:
                out.extend(rows)
                header_rows += 1

    if True:
        # THIRD LAYOUT. No header at all -- columns are positional, and
        # each row opens with a collection date. Both earlier strategies
        # need a header token, so a nine-page endocrine summary yielded a
        # single value. The state was not wrong here (PARSED with one
        # value is not a claim of emptiness) but the recall failure hid
        # the only sex-hormone measurement in the public cohort that is
        # attached to a whole-genome callset.
        for pno, page in enumerate(doc, start=1):
            rows = _headerless_rows(page, pno)
            if rows:
                out.extend(rows)
                header_rows += 1

    # ALL THREE STRATEGIES RUN, then duplicates are dropped. Gating each
    # on "nothing found yet" meant one value from a weak match suppressed
    # a strategy that would have found sixty: a nine-page endocrine
    # summary returned a single result because the column pass matched one
    # stray row first. Layouts also mix within a document.
    seen: set = set()
    deduped: list[PdfLabValue] = []
    for v in out:
        key = (v.label.lower(), v.raw_value, v.date, v.source_page)
        if key in seen:
            continue
        seen.add(key)
        deduped.append(v)
    out = deduped

    diag = {"pages": len(doc), "text_chars": total_chars,
            "header_rows": header_rows, "values": len(out),
            "method": ExtractionMethod.EMBEDDED_TEXT_LAYOUT.value}

    if out:
        return (LabExtractionState.PARSED, out, diag)
    if total_chars == 0:
        return (LabExtractionState.LABS_PRESENT_BUT_UNPARSEABLE, [],
                {**diag, "reason": "no extractable text layer; this document "
                                   "may be a scan. OCR is not attempted."})
    if header_rows:
        return (LabExtractionState.LABS_PRESENT_BUT_UNPARSEABLE, [],
                {**diag, "reason": f"{header_rows} laboratory header row(s) "
                                   f"found but no value recovered"})
    return (LabExtractionState.NO_LABS_PRESENT, [],
            {**diag, "reason": "text extracted, no laboratory table header "
                               "found"})


#: A run of letters long enough to be a word rather than a unit or flag.
_WORDY = re.compile(r"[A-Za-z]{3,}")


def _is_prose(items) -> bool:
    """Does this band contain narrative text rather than table cells?"""
    for _x, tok in items:
        if _DATE.match(tok) or _TIME.match(tok) or _RANGE.match(tok):
            continue
        if _WORDY.search(tok):
            return True
    return False


def _nearest(cols, x: float, tol: float = 34.0) -> str | None:
    best, bestd = None, tol
    for cx, name in cols:
        d = abs(cx - x)
        if d < bestd:
            best, bestd = name, d
    return best


def _flush(pending: dict, out: list, panel: str, page: int) -> None:
    for col, slot in list(pending.items()):
        if "raw" not in slot:
            continue
        out.append(PdfLabValue(
            label=col, raw_value=slot["raw"], value=slot.get("value"),
            operator=slot.get("operator", ""),
            ref_low=slot.get("ref_low"), ref_high=slot.get("ref_high"),
            abnormal_flag=slot.get("flag", ""), date=slot.get("date", ""),
            panel=panel, source_page=page,
            parser_confidence=0.9 if slot.get("ref_low") is not None else 0.75))
    pending.clear()


def _row_oriented(page, pno: int) -> list[PdfLabValue]:
    """Analyte-per-row layout: Tests | Result | Flag | Units | Reference.

    Columns are taken from the header's x positions and every token is
    assigned to the column whose span contains it, so a missing flag or a
    missing unit leaves a gap rather than shifting the row.
    """
    bands = _rows_by_band(page.get_text("words"), tol=4.0)
    hdr_i, cols = -1, {}
    for i, (_y, items) in enumerate(bands):
        low = {t.lower(): x for x, t in items}
        analyte = next((x for name, x in low.items()
                        if name in _ROW_ANALYTE_COL), None)
        result = next((x for name, x in low.items()
                       if name in _ROW_RESULT_COL), None)
        if analyte is None or result is None:
            continue
        hdr_i = i
        cols = {"analyte": analyte, "result": result}
        for key, names in (("flag", {"flag", "flags", "abnormal"}),
                           ("units", {"units", "unit"}),
                           ("ref", {"reference", "range", "ref"})):
            x = next((v for n, v in low.items() if n in names), None)
            if x is not None:
                cols[key] = x
        break
    if hdr_i < 0:
        return []

    bounds = sorted((x, k) for k, x in cols.items())
    def which(x: float) -> str:
        chosen = bounds[0][1]
        for bx, key in bounds:
            if x >= bx - 30:
                chosen = key
        return chosen

    out: list[PdfLabValue] = []
    for _y, items in bands[hdr_i + 1:]:
        cells: dict[str, list[str]] = {}
        for x, tok in items:
            cells.setdefault(which(x), []).append(tok)
        label = " ".join(cells.get("analyte", [])).strip()
        if not label or len(label) > 60 or not re.search(r"[A-Za-z]", label):
            continue
        raw = " ".join(cells.get("result", [])).strip()
        m = _VALUE.match(raw)
        if not m:
            continue
        lo = hi = None
        for tok in cells.get("ref", []):
            r = _BARE_RANGE.match(tok) or _RANGE.match(tok)
            if r:
                lo, hi = float(r.group("lo")), float(r.group("hi"))
                break
        unit = " ".join(cells.get("units", [])).strip()
        flag = _flag_of(m.group("flags")) or "".join(
            c for c in " ".join(cells.get("flag", [])) if c in _FLAG_CHARS)
        out.append(PdfLabValue(
            label=label, raw_value=raw, value=float(m.group("num")),
            operator=m.group("op") or "", unit=unit, ref_low=lo, ref_high=hi,
            abnormal_flag=flag, panel="", source_page=pno,
            parser_confidence=0.9 if lo is not None else 0.75))
    return out


def _headerless_rows(page, pno: int) -> list[PdfLabValue]:
    """Rows of `date [time] analyte value [unit] [reference]`, no header.

    Deliberately conservative: a row must open with a date and hold a
    label of real words followed by a number. Without the leading date
    this pattern would match ordinary prose containing a figure.
    """
    out: list[PdfLabValue] = []
    for _y, items in _rows_by_band(page.get_text("words"), tol=3.0):
        toks = [t for _x, t in items]
        if len(toks) < 3 or not _DATE.match(toks[0]):
            continue
        i = 1
        date = toks[0]
        if i < len(toks) and _TIME.match(toks[i]):
            i += 1
        label_parts: list[str] = []
        while i < len(toks) and not _VALUE.match(toks[i]):
            label_parts.append(toks[i])
            i += 1
        if i >= len(toks) or not label_parts:
            continue
        label = " ".join(label_parts).strip(" ,;:")
        if not re.search(r"[A-Za-z]{2,}", label) or len(label) > 60:
            continue
        m = _VALUE.match(toks[i])
        unit, lo, hi = "", None, None
        for tok in toks[i + 1:i + 5]:
            r = _BARE_RANGE.match(tok) or _RANGE.match(tok)
            if r and lo is None:
                lo, hi = float(r.group("lo")), float(r.group("hi"))
            elif not unit and re.match(r"^[A-Za-z%/][A-Za-z0-9%/^*.]*$", tok):
                unit = tok
        out.append(PdfLabValue(
            label=label, raw_value=toks[i], value=float(m.group("num")),
            operator=m.group("op") or "", unit=unit, ref_low=lo, ref_high=hi,
            abnormal_flag=_flag_of(m.group("flags")), date=date, panel="",
            source_page=pno,
            parser_confidence=0.85 if lo is not None else 0.7))
    return out
