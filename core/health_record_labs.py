# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Discover measured laboratory results in a patient health-record export.

Two real-world formats, both encountered in publicly shared Open Humans
records and both produced by ordinary US clinical systems:

  * ASTM/HL7 **CCR** -- ``<Test><TestResult><Value>`` with a sibling
    ``<Units><Unit>``. Values are structured; reference intervals are often
    absent entirely.
  * HL7 **CCDA / C-CDA** (``<ClinicalDocument xmlns="urn:hl7-org:v3">``) --
    the machine-readable ``<entry>`` blocks frequently carry codes but no
    numeric result, while the human-readable ``<text>`` narrative holds a
    Component / Value / Ref Range table that does. When the structured path
    yields nothing, the narrative table is parsed.

WHY THIS EXISTS AS A PARSER RATHER THAN A CONVERSION SCRIPT. The point of
validating against real records is to find out whether the software can
find the values, so the values must not be carried across by hand. Anything
transcribed by a person on the way in tests the person.

WHAT THIS DELIBERATELY DOES NOT DO. It does not map a label to a canonical
marker, decide whether a value is normal, or convert units. It reports what
the document says, with the label verbatim, and leaves interpretation to the
layers that already do it. A parser that silently renames things is a parser
whose misses are invisible.
"""
from __future__ import annotations

import pathlib
import re
import xml.etree.ElementTree as ET
from dataclasses import dataclass

#: Rows whose "value" is a word rather than a measurement. Kept out of the
#: numeric set rather than coerced, because "Negative" is a result and 0 is
#: not the same claim.
_NON_NUMERIC = re.compile(r"^[A-Za-z][A-Za-z /.'-]*$")

#: A reference interval as clinical systems print it.
_RANGE = re.compile(
    r"^\s*(?P<low>-?\d+(?:\.\d+)?)\s*[-–]\s*(?P<high>-?\d+(?:\.\d+)?)\s*"
    r"(?P<unit>[A-Za-z%/µu][A-Za-z0-9%/^*.\s-]*)?\s*$")

#: A bare value with an inequality, e.g. ">60". Recorded as a value with the
#: operator preserved: ">60" is censored data and rounding it to 60 invents
#: precision the laboratory declined to give.
_INEQ = re.compile(r"^\s*(?P<op>[<>]=?)\s*(?P<num>-?\d+(?:\.\d+)?)\s*$")


@dataclass(frozen=True)
class DiscoveredLab:
    """One laboratory result exactly as the document states it."""

    label: str
    raw_value: str
    value: float | None
    operator: str = ""
    unit: str = ""
    ref_low: float | None = None
    ref_high: float | None = None
    date: str = ""
    panel: str = ""
    source_format: str = ""

    @property
    def is_numeric(self) -> bool:
        return self.value is not None


def _clean(s: str | None) -> str:
    return re.sub(r"\s+", " ", (s or "")).strip()


def _num(s: str) -> tuple[float | None, str]:
    """(value, operator). None when the token is not a measurement."""
    s = _clean(s)
    if not s or _NON_NUMERIC.match(s):
        return (None, "")
    m = _INEQ.match(s)
    if m:
        return (float(m.group("num")), m.group("op"))
    try:
        return (float(s.replace(",", "")), "")
    except ValueError:
        return (None, "")


def _strip_ns(xml_text: str) -> str:
    return re.sub(r'\sxmlns(:\w+)?="[^"]*"', "", xml_text, count=0)


def _from_ccr(root) -> list[DiscoveredLab]:
    out: list[DiscoveredLab] = []
    for test in root.iter("Test"):
        label = _clean(test.findtext("./Description/Text"))
        raw = _clean(test.findtext("./TestResult/Value"))
        if not label or not raw:
            continue
        unit = _clean(test.findtext("./TestResult/Units/Unit"))
        date = _clean(test.findtext("./DateTime/ExactDateTime"))
        value, op = _num(raw)
        lo = hi = None
        rng = _clean(test.findtext("./NormalResult/Normal/Value"))
        if rng:
            m = _RANGE.match(rng)
            if m:
                lo, hi = float(m.group("low")), float(m.group("high"))
        out.append(DiscoveredLab(label=label, raw_value=raw, value=value,
                                 operator=op, unit=unit, ref_low=lo,
                                 ref_high=hi, date=date,
                                 source_format="CCR"))
    return out


def _from_ccda_narrative(xml_text: str) -> list[DiscoveredLab]:
    """Parse the Component / Value / Ref Range tables in the narrative.

    The structured entries in these documents routinely carry a LOINC code
    and a nullFlavor instead of a number, so the narrative is not a fallback
    of convenience -- for several real records it is the only place the
    measurement exists.
    """
    out: list[DiscoveredLab] = []
    body = xml_text[xml_text.find("<title>Results</title>"):] \
        if "<title>Results</title>" in xml_text else xml_text
    panel, date = "", ""
    for tbl in re.finditer(r"<table.*?</table>", body, re.S):
        block = tbl.group()
        head = body[:tbl.start()]
        pm = list(re.finditer(
            r"<caption[^>]*>(.*?)</caption>|<paragraph[^>]*>(.*?)</paragraph>",
            head, re.S))
        if pm:
            panel = _clean(re.sub(r"<[^>]+>", " ",
                                  pm[-1].group(1) or pm[-1].group(2) or ""))
            dm = re.search(r"\((\d{2}/\d{2}/\d{4})", panel)
            date = dm.group(1) if dm else date
        for row in re.finditer(r"<tr[^>]*>(.*?)</tr>", block, re.S):
            cells = [_clean(re.sub(r"<[^>]+>", " ", c))
                     for c in re.findall(r"<td[^>]*>(.*?)</td>",
                                         row.group(1), re.S)]
            if len(cells) < 2 or not cells[0]:
                continue
            label, raw = cells[0], cells[1]
            value, op = _num(raw)
            unit, lo, hi = "", None, None
            if len(cells) >= 3 and cells[2]:
                m = _RANGE.match(cells[2])
                if m:
                    lo = float(m.group("low"))
                    hi = float(m.group("high"))
                    unit = _clean(m.group("unit"))
                else:
                    unit = cells[2]
            out.append(DiscoveredLab(label=label, raw_value=raw, value=value,
                                     operator=op, unit=unit, ref_low=lo,
                                     ref_high=hi, date=date, panel=panel,
                                     source_format="CCDA"))
    return out


class UnsupportedRecordFormat(ValueError):
    """This document is not a format this parser can read.

    Raised instead of returning an empty list, because an empty list is a
    CLAIM -- it says the document contains no laboratory results -- and for
    a format the parser cannot read that claim is unfounded in the
    reassuring direction. Downstream, "no labs found" and "no labs exist"
    are the same value.

    Found by PUBLIC_HOLDOUT_001: a 50-page hospital PDF holding 212
    value/reference-range pairs across 17 laboratory tables returned []
    without a warning.
    """


#: Leading bytes that identify a format this parser cannot read. Listed by
#: signature rather than by extension: a .xml that is really a PDF should
#: refuse, and a correct CCDA with the wrong extension should not.
_BINARY_SIGNATURES: tuple[tuple[bytes, str], ...] = (
    (b"%PDF", "PDF"),
    (b"PK\x03\x04", "ZIP/OOXML"),
    (b"\xd0\xcf\x11\xe0", "legacy MS Office"),
    (b"\x1f\x8b", "gzip"),
    (b"{\rtf", "RTF"),
)


def _refuse_unreadable(path: str) -> None:
    with open(path, "rb") as fh:
        head = fh.read(8)
    for sig, name in _BINARY_SIGNATURES:
        if head.startswith(sig):
            raise UnsupportedRecordFormat(
                f"{pathlib.Path(path).name}: {name} is not a supported "
                f"health-record format. Returning no laboratory results "
                f"would assert this document contains none, which is not "
                f"something this parser is in a position to say.")


def discover_labs_with_state(path: str):
    """(LabExtractionState, [DiscoveredLab], diagnostics).

    The state is the point. Four outcomes that must never collapse:
    PARSED, NO_LABS_PRESENT, UNSUPPORTED_FORMAT and
    LABS_PRESENT_BUT_UNPARSEABLE. Only the first two justify acting on an
    empty list, and they say different things.
    """
    from core.pdf_lab_tables import (LabExtractionState,
                                     extract_pdf_lab_tables)
    with open(path, "rb") as fh:
        head = fh.read(8)
    if head.startswith(b"%PDF"):
        state, vals, diag = extract_pdf_lab_tables(path)
        return state, [DiscoveredLab(
            label=v.label, raw_value=v.raw_value, value=v.value,
            operator=v.operator, unit=v.unit, ref_low=v.ref_low,
            ref_high=v.ref_high, date=v.date, panel=v.panel,
            source_format="PDF") for v in vals], diag
    try:
        labs = discover_labs(path)
    except UnsupportedRecordFormat as exc:
        return LabExtractionState.UNSUPPORTED_FORMAT, [], {"reason": str(exc)}
    state = (LabExtractionState.PARSED if labs
             else LabExtractionState.NO_LABS_PRESENT)
    return state, labs, {"values": len(labs)}


def discover_labs(path: str) -> list[DiscoveredLab]:
    """Every laboratory result the document states, verbatim.

    Returns both numeric and non-numeric results. The caller decides what to
    do with "Negative"; this layer does not drop it, because a dropped row
    is a miss nobody can see.

    Raises ``UnsupportedRecordFormat`` rather than returning [] when the
    document is not a format it can read. An empty result must mean "I read
    this and found nothing", never "I could not read this".
    """
    _refuse_unreadable(path)
    text = open(path, encoding="utf-8", errors="replace").read()
    found: list[DiscoveredLab] = []
    try:
        root = ET.fromstring(_strip_ns(text))
    except ET.ParseError:
        root = None
    if root is not None and root.find(".//Test") is not None:
        found = _from_ccr(root)
    if not found and "urn:hl7-org:v3" in text:
        found = _from_ccda_narrative(text)
    elif not found:
        found = _from_ccda_narrative(text)
    if not found and not _looks_like_a_health_record(text):
        raise UnsupportedRecordFormat(
            f"{pathlib.Path(path).name}: no CCR <Test> elements and no CCDA "
            f"Results narrative. Refusing rather than reporting an empty "
            f"laboratory set for a document that may simply be in a format "
            f"this parser does not handle.")
    seen, uniq = set(), []
    for d in found:
        key = (d.label.lower(), d.raw_value, d.date)
        if key in seen:
            continue
        seen.add(key)
        uniq.append(d)
    return uniq


def _looks_like_a_health_record(text: str) -> bool:
    """Is this recognisably a record we read and legitimately found empty?

    Distinguishes "read it, no results in it" from "could not read it".
    Only the first justifies returning an empty list.
    """
    return ("urn:hl7-org:v3" in text
            or "ContinuityOfCareRecord" in text
            or "<ClinicalDocument" in text
            or "<Test>" in text)
