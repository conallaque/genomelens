# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""One ingestion boundary for `--bloodwork`, whatever the file actually is.

Layer: wellness. Moved from `core/` on 2026-11-15 because it reads `wellness.bloodwork` and `wellness.hormone_markers`;
`core.bloodwork_ingest` is an alias.

THE DEFECT THIS CLOSES. `--bloodwork` accepts any path, and
`wellness.bloodwork.compare_bloodwork` opened it with
`json.loads(Path(p).read_text())`. `read_text()` decodes UTF-8, so a PDF died
on its first non-ASCII byte:

    WARNING: Bloodwork comparison failed: 'utf-8' codec can't decode byte 0xe2

A PDF *was* readable by this repository the whole time -- `core.pdf_lab_tables`
extracts lab tables and `core.health_record_labs.discover_labs_with_state`
dispatches on magic bytes. There were simply two ingestion paths that never
met: JSON went through `wellness.bloodwork`, PDF through `core`, and the CLI
fed only the first. This module is the single boundary both now go through.

WHAT IT PRODUCES. `core.marker_provenance.MarkerValue`, which already existed
and already carries everything needed: canonical id, normalized value and
unit, the original value and unit so a conversion can be audited, source page,
assay method, and a `Provenance` distinguishing MEASURED from
SYNTHETIC_TEST_INPUT from DERIVED from MISSING. No parallel schema is
introduced.

UNITS ARE NOT CONVERTED HERE UNLESS THE DOCUMENT DISAGREES WITH THE CANON, and
CRP is the case that makes the rule matter. A report stating "CRP 0.7 mg/L"
alongside "0.7 mg/L = 0.07 mg/dL" invites normalizing to 0.07 -- but this
engine's canonical CRP unit IS mg/L, and `wellness.bloodwork._phenoage_core`
performs `crp_mgL / 10.0` itself. Storing 0.07 would convert twice and hand
Levine 0.007 mg/dL. Measured on the reference panel that is a PhenoAge of
12.01 against a correct 14.45 -- a 2.44-year error, in the flattering
direction, from a conversion that looked like diligence.
"""
from __future__ import annotations

import csv
import datetime as _dt
import io
import json
import pathlib
import re
from dataclasses import dataclass, field
from enum import Enum
from types import SimpleNamespace

from core.marker_provenance import (CLINICAL_ORIGINS, MarkerValue, Provenance,
                                    to_legacy_dict)
from wellness import lab_loinc as _loinc


class BloodworkState(str, Enum):
    """Four outcomes that must never collapse into one another."""

    PARSE_OK = "BLOODWORK_PARSE_OK"
    #: Read, and some markers recovered, but the document plainly holds more
    #: than the parser understood. Acting on it is fine; calling it complete
    #: is not.
    PARTIAL = "BLOODWORK_PARTIAL"
    #: Not a format this boundary reads. Distinct from PARSE_FAILED: nothing
    #: went wrong, the input is simply not bloodwork this code can open.
    INPUT_UNSUPPORTED = "BLOODWORK_INPUT_UNSUPPORTED"
    #: A format we should have been able to read, that we could not.
    PARSE_FAILED = "BLOODWORK_PARSE_FAILED"

    @property
    def usable(self) -> bool:
        return self in (BloodworkState.PARSE_OK, BloodworkState.PARTIAL)


class UnsupportedBloodworkInput(ValueError):
    """The path is not a bloodwork format this boundary can read."""


#: Document spellings the marker registry does not carry. Parsing knowledge,
#: deliberately kept here rather than added to the marker definitions: these
#: are how one laboratory prints a name, not new facts about the analyte.
_DOC_LABEL_ALIASES: dict[str, str] = {
    "alk phos": "alp",
    "alkaline phosphatase": "alp",
    "free testosterone direct": "free_testosterone",
    "free testosterone": "free_testosterone",
    "lymphocytes": "lymphocyte_pct",
    "lymphocyte": "lymphocyte_pct",
    "lymphs": "lymphocyte_pct",
    "c reactive protein": "crp",
    "hs crp": "crp",
    "hgb a1c": "hba1c",
    # `HgbA1c` flattens to "hgba1c" with no space, so the spaced spelling
    # above never matched it. Both forms appear in real portal exports.
    "hgba1c": "hba1c",
    # ALIASES RECOVERED FROM THE RETIRED SECOND PARSER. When
    # `tools/bloodwork_from_pdf.py` stopped carrying its own alias table on
    # 2026-09-23, anything it recognized and this boundary did not would
    # have been silently lost. Probing the two against the same labels found
    # these; they are here rather than there because there is now one table.
    "vitamin d 25 hydroxy": "vitamin_d",
    "25 hydroxy vitamin d": "vitamin_d",
    "vitamin d 25 oh": "vitamin_d",
    "est average glucose": "estimated_average_glucose",
    # the display names a FHIR blood-pressure panel's components carry (LOINC 8480-6 and 8462-4)
    "systolic blood pressure": "systolic_bp",
    "diastolic blood pressure": "diastolic_bp",
}

#: PhenoAge names the lymphocyte percentage `lymphocyte_pct`; the bloodwork
#: marker registry calls the same quantity `lymphocytes`. One measurement, two
#: vocabularies, so the legacy view emits both rather than picking a winner
#: and silently starving whichever consumer uses the other name.
_LEGACY_ALSO_AS: dict[str, str] = {"lymphocyte_pct": "lymphocytes"}

#: Applied AFTER the marker registry resolves a label. The registry calls the
#: lymphocyte percentage `lymphocytes`; `wellness.phenoage_provenance` calls
#: the same quantity `lymphocyte_pct`. Resolving to the PhenoAge id and
#: emitting the registry id alongside in `labs()` keeps both consumers fed
#: without either name silently winning.
_CANONICAL_REMAP: dict[str, str] = {"lymphocytes": "lymphocyte_pct"}

_UNIT_RX = r"(?:x?10[\^³ⁱI]?[0-9]*\s*/?\s*mcL|[A-Za-z%µ][A-Za-z0-9/%µ\.\^³²]*(?:/[A-Za-z0-9\.³²]+)*)"
_VALUE_LINE = re.compile(rf"^(?P<value>-?\d+(?:\.\d+)?)\s*(?P<unit>{_UNIT_RX})?\s*$")
_EQUALS_LINE = re.compile(
    rf"^(?P<label>[A-Za-z][A-Za-z0-9 ,()/\.\-]{{1,60}}?)\s*=\s*"
    rf"(?P<value>-?\d+(?:\.\d+)?)\s*(?P<unit>{_UNIT_RX})?\s*$")
_RANGE_LINE = re.compile(r"^[≥≤<>]?\s*\d|^No reference range|^—$")
_LABEL_OK = re.compile(r"^[A-Za-z][A-Za-z0-9 ,()/\.\-]{1,60}$")
#: A line that starts with a label and carries a number after whitespace: the
#: third layout, `Albumin   5.1 g/dL`. NOT a reader -- it only recognizes the
#: shape so a row the two implemented matchers cannot read is COUNTED. The
#: label is the shortest prefix followed by whitespace and a number, so a digit
#: inside the name (`Vitamin B12 733`, `Hemoglobin A1c 5.4`) is not taken for
#: the result.
_WHITESPACE_ROW = re.compile(
    r"^(?P<label>[A-Za-z][A-Za-z0-9 ,()/\.\-]{1,60}?)\s+[<>≤≥]?\s*-?\d+(?:\.\d+)?(?![A-Za-z0-9])")


def _resolve(label: str) -> str | None:
    """Document label -> canonical marker id, or None if unrecognized."""
    from wellness.bloodwork import _ALIAS_TO_ID, _normalize_key
    raw = label.strip().rstrip(".:").strip()
    for candidate in (raw, re.sub(r"\([^)]*\)", " ", raw)):
        key = _normalize_key(candidate)
        if not key:
            continue
        if key in _ALIAS_TO_ID:
            cid = _ALIAS_TO_ID[key]
            return _CANONICAL_REMAP.get(cid, cid)
        flat = re.sub(r"[^a-z0-9]+", " ", candidate.lower()).strip()
        if flat in _DOC_LABEL_ALIASES:
            cid = _DOC_LABEL_ALIASES[flat]
            return _CANONICAL_REMAP.get(cid, cid)
    return None


# ── the PDF text backends (D6, 2026-11-23) ──────────────────────────────────
#
# PyMuPDF is AGPL-3.0, so it stays optional and out of the pinned requirements (decision D-034): a build that is sold or
# served to others leaves it out or licenses it. Until D6, leaving it out meant every lab PDF was refused. Two
# permissively licensed readers now stand behind `_pdf_pages`, both already used here: pypdf (BSD-3-Clause) and
# pdfminer.six (MIT). PyMuPDF is still tried first where it is installed, so a run on this machine reads exactly as
# before; `GENOMELENS_PDF_BACKEND` pins one backend (a commercial build sets `pypdf`).

#: backend name -> its license, most faithful text order first
PDF_BACKENDS: dict[str, str] = {"pymupdf": "AGPL-3.0 (optional, D-034)", "pypdf": "BSD-3-Clause",
                                "pdfminer": "MIT"}


def _pages_pymupdf(path: str) -> list[str]:
    import fitz
    with fitz.open(path) as doc:
        return [page.get_text() for page in doc]


def _pages_pypdf(path: str) -> list[str]:
    from pypdf import PdfReader
    return [page.extract_text() or "" for page in PdfReader(path).pages]


def _pages_pdfminer(path: str) -> list[str]:
    from pdfminer.high_level import extract_pages
    from pdfminer.layout import LTTextContainer
    return ["".join(el.get_text() for el in layout if isinstance(el, LTTextContainer))
            for layout in extract_pages(path)]


_PDF_READERS = {"pymupdf": _pages_pymupdf, "pypdf": _pages_pypdf, "pdfminer": _pages_pdfminer}


def pdf_backend_order() -> tuple[str, ...]:
    """The backends to try, in order: the one `GENOMELENS_PDF_BACKEND` names, alone, or every backend in
    `PDF_BACKENDS` order. An unknown name raises rather than falling back to some other reader."""
    import os
    forced = str(os.environ.get("GENOMELENS_PDF_BACKEND") or "").strip().lower()
    if not forced:
        return tuple(PDF_BACKENDS)
    if forced not in PDF_BACKENDS:
        raise ValueError(f"GENOMELENS_PDF_BACKEND={forced!r} is not one of {', '.join(PDF_BACKENDS)}")
    return (forced,)


def _pdf_pages(path: str) -> list[str]:
    """Each page's text, from the first PDF backend in `pdf_backend_order` that is installed. Raises ImportError naming
    the permissive options when none is."""
    missing = []
    for name in pdf_backend_order():
        try:
            return _PDF_READERS[name](path)
        except ImportError:
            missing.append(name)
    raise ImportError(f"no PDF backend is installed (tried {', '.join(missing)}); install pypdf (BSD-3-Clause) or "
                      "pdfminer.six (MIT). PyMuPDF is optional and AGPL-3.0 (decision D-034)")


def _markers_from_pages(pages: list[str], source_file: str
                        ) -> tuple[dict[str, MarkerValue], int]:
    """Parse marker rows, attributing provenance PER PAGE.

    Page scope, not document scope: a report may append synthetic test
    material to genuine results, and demoting every measured value because one
    page is synthetic would be as wrong as promoting the synthetic ones. The
    page-level classifier is `wellness.hormone_markers.classify_provenance`,
    reused rather than reimplemented so the two parsers cannot disagree about
    what a synthetic declaration looks like.

    TWO layouts are implemented: label and value on separate lines (a portal
    table flattened by text extraction), and `label = value unit`.

    This docstring previously claimed a third -- label and value on one line
    separated by whitespace -- and no such matcher exists. Probed 2026-09-23:
    `"Albumin   5.1 g/dL"` is not read. The claim was found while porting
    invariants off the retired second parser, which is the kind of thing a
    docstring asserts unchallenged for as long as nobody tests it.

    KNOWN GAP, not fixed here. A whitespace-separated matcher is easy to
    write and easy to get wrong: any prose line containing a number becomes a
    candidate measurement, and this boundary's whole purpose is that an
    unread marker must never present as a measured one. Adding it needs the
    false-positive analysis, not a regex. Recorded in
    validation/open_blockers.md.

    THE GAP IS VISIBLE, AND THAT HAD TO BE MADE TRUE. This docstring said
    unreadable rows were counted in `unresolved`. Probed 2026-10-21 they were
    not: the counter only fired for a label line followed by a bare value
    line, so `Albumin   5.1 g/dL` and ten rows like it returned
    `unresolved == 0`. A document mixing layouts read as BLOODWORK_PARSE_OK
    with the whitespace rows silently absent -- a partial extraction presented
    as a complete one, which is what the counter exists to prevent. A line
    whose leading words RESOLVE to a known marker and which carries a number
    after whitespace is now counted, never read. Resolution is the filter: a
    prose line only counts if its words before the first number are a marker
    name this boundary already knows, so an ordinary sentence containing a
    number does not turn a clean document into BLOODWORK_PARTIAL.
    """
    from wellness.hormone_markers import classify_provenance

    out: dict[str, MarkerValue] = {}
    unresolved = 0

    def _add(cid, label, value, unit, prov, evidence, page_no):
        if cid in out and out[cid].provenance is Provenance.MEASURED:
            return                      # first measured reading wins
        out[cid] = MarkerValue(
            canonical_id=cid, original_label=label.strip(), value=value,
            unit=unit or "", provenance=prov, original_value=value,
            original_unit=unit or "", source_file=source_file,
            source_page=page_no, provenance_evidence=evidence)

    for page_no, page in enumerate(pages, start=1):
        prov, evidence = classify_provenance(page)
        lines = [ln.strip() for ln in page.splitlines()]
        for i, line in enumerate(lines):
            if not line:
                continue
            m = _EQUALS_LINE.match(line)
            if m and (cid := _resolve(m.group("label"))):
                _add(cid, m.group("label"), float(m.group("value")),
                     m.group("unit"), prov, evidence, page_no)
                continue
            # label on this line, value on the next
            if _LABEL_OK.match(line) and i + 1 < len(lines):
                nxt = _VALUE_LINE.match(lines[i + 1])
                if nxt and not _RANGE_LINE.match(line):
                    cid = _resolve(line)
                    if cid:
                        _add(cid, line, float(nxt.group("value")),
                             nxt.group("unit"), prov, evidence, page_no)
                        continue
                    unresolved += 1
                    continue
            # `label   value unit` on ONE line: a layout this boundary does not
            # read. Counted, so the document is PARTIAL rather than complete.
            ws = _WHITESPACE_ROW.match(line)
            if ws and _resolve(ws.group("label")):
                unresolved += 1
    return out, unresolved


#: The top-level keys of a labs JSON that say something ABOUT the values and are not values (E-951, 2026-12-08). `_synthetic_test_inputs` and `_user_supplied_inputs` name the markers they
#: cover, as a list of marker ids; the first also takes `true`, which covers every marker in the file. `_synthetic` is a sentence, read by the classifier the PDF path reads a page's own
#: declaration with (`wellness.hormone_markers.classify_provenance`), so a JSON and a PDF that say the same words are read the same way. The loader (`wellness.bloodwork._labs_from_mapping`) leaves
#: every key that starts with an underscore out of the values, so none of these is ever read as a lab (`true` would be the number 1).
SYNTHETIC_KEY = "_synthetic_test_inputs"
USER_SUPPLIED_KEY = "_user_supplied_inputs"
SYNTHETIC_TEXT_KEY = "_synthetic"
DECLARATION_KEYS = frozenset({SYNTHETIC_KEY, USER_SUPPLIED_KEY, SYNTHETIC_TEXT_KEY})


@dataclass(frozen=True)
class Declarations:
    """What a labs JSON says about where its values came from (`declared_origins`)."""

    #: marker id -> the words that make it a synthetic test input
    synthetic: dict[str, str] = field(default_factory=dict)
    user_supplied: frozenset = frozenset()
    #: how the whole file was declared synthetic ("" when it was not)
    whole_file: str = ""
    #: top-level keys that changed nothing: a key starting with an underscore that nothing reads, or a declaration in a form this does not read (the reason in brackets)
    unread: tuple = ()


def declared_origins(raw: dict, ids) -> Declarations:
    """Read the declarations of a labs JSON: which of its markers (`ids`) are synthetic test inputs, which were typed by the operator, and which top-level keys changed nothing.

    ONE READER FOR EVERY DOOR. The ingest and the raw-JSON path of `wellness.bloodwork.compare_bloodwork` both come here, so a file means the same whichever way it is opened.
    A marker is synthetic when it is listed in `_synthetic_test_inputs`, when that key is `true` (every marker), or when the file's `_synthetic` text declares it synthetic in words
    (the PDF path's classifier: "SYNTHETIC test labs", "simulated", "placeholder", with a negated mention, "NOT SYNTHETIC", read as no declaration). Everything else is a measurement,
    as it always was. A declaration of a form not read (`_synthetic_test_inputs` as text or a number, `_synthetic` as `true`) and any other top-level key that starts with an
    underscore are returned in `unread`, never raised: a mistaken declaration must be visible and must not stop a run."""
    ids = [str(i) for i in ids]
    synthetic: dict[str, str] = {}
    whole = ""
    ill_formed: list[str] = []
    listed = raw.get(SYNTHETIC_KEY)
    if listed is True:
        whole = f"{SYNTHETIC_KEY} is true"
        synthetic = {cid: "declared in _synthetic_test_inputs: true (every marker in the file)" for cid in ids}
    elif isinstance(listed, list | tuple | set | frozenset | dict):
        synthetic = {str(k): "declared in _synthetic_test_inputs" for k in listed}
    elif listed not in (None, False, "", 0):
        ill_formed.append(f"{SYNTHETIC_KEY} (a {type(listed).__name__}; a list of marker ids or true is read)")
    text = raw.get(SYNTHETIC_TEXT_KEY)
    if isinstance(text, str):
        from wellness.hormone_markers import classify_provenance
        prov, evidence = classify_provenance(text)
        if prov is Provenance.SYNTHETIC_TEST_INPUT:
            whole = whole or f"the _synthetic text says: {evidence}"
            for cid in ids:
                synthetic.setdefault(cid, f"declared in the file's _synthetic text: {evidence}")
    elif text is not None:
        ill_formed.append(f"{SYNTHETIC_TEXT_KEY} (a {type(text).__name__}; a sentence is read, or use {SYNTHETIC_KEY}: true)")
    supplied = raw.get(USER_SUPPLIED_KEY)
    if isinstance(supplied, list | tuple | set | frozenset | dict):
        user_supplied = frozenset(str(k) for k in supplied)
    else:
        user_supplied = frozenset()
        if supplied not in (None, False, "", 0):
            ill_formed.append(f"{USER_SUPPLIED_KEY} (a {type(supplied).__name__}; a list of marker ids is read)")
    plain = [k for k in raw if isinstance(k, str) and k.startswith("_") and k not in DECLARATION_KEYS]
    return Declarations(synthetic, user_supplied, whole, tuple(plain + ill_formed))


def _markers_from_json(path: str, source_file: str, report: dict | None = None, notes: dict | None = None) -> dict[str, MarkerValue]:
    """JSON keeps its existing loader, so declared units still convert. `report` collects what the loader did with the
    catalog markers' declared units (`wellness.bloodwork.convert_units`). `notes`, when given, collects what the file's
    declarations did that is worth saying: `unread_keys` (top-level keys that changed nothing) and `whole_file_declaration`
    (how the whole file was declared synthetic); a key is added only when there is something to say."""
    from wellness.bloodwork import load_bloodwork
    raw = json.loads(pathlib.Path(path).expanduser().read_text())
    labs = load_bloodwork(path, report=report)
    # SYMMETRIC WITH THE SYNTHETIC DECLARATION, and needed for the same reason: a chronological age written into a bloodwork JSON by
    # `tools/bloodwork_from_pdf --age 24` is not a laboratory result, but everything not declared otherwise was read as MEASURED -- so
    # the round trip PDF -> JSON -> ingest silently promoted an operator-typed number to a measurement. Writing the origin is the only
    # way a flat value file can carry it.
    decl = declared_origins(raw, labs) if isinstance(raw, dict) else Declarations()
    if notes is not None:
        if decl.unread:
            notes["unread_keys"] = list(decl.unread)
        if decl.whole_file:
            notes["whole_file_declaration"] = decl.whole_file
    out: dict[str, MarkerValue] = {}
    for cid, value in labs.items():
        synthetic = cid in decl.synthetic
        user_supplied = cid in decl.user_supplied
        if synthetic:
            prov, why = (Provenance.SYNTHETIC_TEST_INPUT, decl.synthetic[cid])
        elif user_supplied:
            # No USER_SUPPLIED member exists in `Provenance`; DERIVED is the
            # closest honest fit -- it is a real value that is not a lab
            # measurement -- and the evidence string names what it actually
            # is so nothing has to infer it.
            prov, why = (Provenance.DERIVED,
                         "declared in _user_supplied_inputs (operator-typed, "
                         "not a laboratory measurement)")
        else:
            prov, why = Provenance.MEASURED, ""
        out[cid] = MarkerValue(
            canonical_id=cid, original_label=cid, value=float(value), unit="",
            provenance=prov, original_value=float(value),
            source_file=source_file, provenance_evidence=why)
    return out


@dataclass(frozen=True)
class BloodworkIngestion:
    """The canonical bloodwork object every consumer reads."""

    state: BloodworkState
    markers: dict[str, MarkerValue] = field(default_factory=dict)
    source_path: str = ""
    source_format: str = ""
    diagnostics: dict = field(default_factory=dict)

    def labs(self, *, allow=CLINICAL_ORIGINS) -> dict[str, float]:
        """Legacy `{canonical_id: value}` view for existing consumers.

        Defaults to clinical origins only, so a synthetic test input cannot
        reach a clinical interpretation by accident. Pass a wider `allow` to
        exercise a test-mode pathway deliberately.
        """
        d = to_legacy_dict(self.markers.values(), allow=allow)
        # EVERY CATALOG MARKER IS HANDED ON IN THE CATALOG'S UNIT, OR NOT AT ALL. A PDF or health-record row keeps the
        # unit it was printed with, and this flat view used to drop it, so 25(OH)D at 40 nmol/L arrived as 40 and was
        # read as 40 ng/mL, and a glucose of 5.4 mmol/L as a critical low of 5.4 mg/dL. `wellness.lab_units` converts a
        # unit it knows and refuses one it does not; `unit_report` says which. A value already in the catalog's unit is
        # untouched, so CRP in mg/L is converted no times, never twice (see the module docstring).
        for decision in _unit_decisions(self.markers.values(), allow):
            if decision.value is None:
                d.pop(decision.marker, None)
            else:
                d[decision.marker] = decision.value
        for cid, also in _LEGACY_ALSO_AS.items():
            if cid in d and also not in d:
                d[also] = d[cid]
        return d

    def unit_report(self) -> dict:
        """What happened to each catalog marker's unit: `conversions` (value reported, value handed on) and
        `problems` (a unit `wellness.lab_units` does not know for the marker, so the value is not used). JSON's own
        loader converts declared units before the markers are built; its record is kept in `diagnostics`."""
        conversions, problems = [], []
        for decision in _unit_decisions(self.markers.values(), CLINICAL_ORIGINS):
            if decision.value is None:
                problems.append(decision.as_problem())
            elif decision.converted:
                conversions.append(decision.as_conversion())
        loader = self.diagnostics.get("lab_units") or {}
        return {"conversions": conversions + list(loader.get("conversions", [])),
                "problems": problems + list(loader.get("problems", []))}

    def synthetic_labs(self) -> dict[str, float]:
        """`{canonical_id: value}` for inputs DECLARED synthetic test data.

        A separate channel, never merged into `labs()`. Two callers need
        different things from the same file: a clinical interpretation must
        not see a placeholder at all, while the PhenoAge layer needs to know
        a placeholder EXISTS so it can compute a result explicitly marked as
        test-mode rather than reporting the marker missing. A file declaring
        `_synthetic_test_inputs: ["crp", "lymphocyte_pct"]` was previously
        reported as lacking both.

        This lives here rather than at the call site because
        `core.marker_provenance` sits inside the hormone subsystem's import
        boundary, and this module is its one declared production consumer.
        Reaching for the enum from `wellness/bloodwork.py` would widen an
        exemption the boundary test calls "one path, not an open door".
        """
        return to_legacy_dict(self.markers.values(),
                              allow=frozenset({Provenance.SYNTHETIC_TEST_INPUT}))

    def provenance_of(self, canonical_id: str) -> Provenance:
        m = self.markers.get(canonical_id)
        return m.provenance if m else Provenance.MISSING

    @property
    def n_measured(self) -> int:
        return sum(1 for m in self.markers.values()
                   if m.provenance is Provenance.MEASURED)

    @property
    def n_synthetic(self) -> int:
        return sum(1 for m in self.markers.values()
                   if m.provenance is Provenance.SYNTHETIC_TEST_INPUT)


def _unit_decisions(markers, allow) -> list:
    """`wellness.lab_units` decisions for the catalog markers that carry a unit (PDF and health-record rows)."""
    from wellness import lab_units
    allow = frozenset(allow)
    out = []
    for m in markers:
        if m.provenance in allow and m.value is not None:
            decision = lab_units.decide(m.canonical_id, m.value, m.unit)
            if decision is not None:
                out.append(decision)
    return out


def _markers_from_lab_values(vals, source_file: str, *, fmt: str
                             ) -> tuple[dict, int]:
    """Build markers from the `DiscoveredLab`/`PdfLabValue` shape.

    Shared so that health-record XML and table-extracted PDFs resolve labels
    and assign provenance THE SAME WAY. `validation/real_data_parity.py`
    previously did this itself and hardcoded `Provenance.MEASURED`, which
    meant a document declaring an input synthetic was recorded as measured
    by the very harness meant to check that distinction.

    Provenance here is MEASURED because a structured health record states
    observed results; a synthetic declaration is a free-text convention that
    `classify_provenance` reads off PDF pages, and a record format carrying
    no such prose cannot express one. If that changes, it changes here, once.
    """
    # `_resolve`, THE BOUNDARY'S OWN RESOLVER -- not
    # `wellness.hormone_markers.resolve_marker`, which is what this helper
    # first used and which is hormone-specific: measured against the same
    # ten labels the two disagreed on NINE. It returns None for CRP, WBC,
    # MCV, creatinine, ALP and RDW, and names testosterone
    # `testosterone_total` where the PDF path calls it `testosterone`.
    #
    # Using it here would have produced two canonical vocabularies inside
    # one boundary -- the precise defect this boundary exists to prevent,
    # reintroduced while removing it somewhere else.
    out: dict[str, MarkerValue] = {}
    unresolved = 0
    for v in vals:
        cid = _resolve(getattr(v, "label", "") or "")
        by_code = None
        if not cid:
            by_code = cid = getattr(v, "marker_id", None)            # a LOINC code names a marker only when the label named none (D14)
        value = getattr(v, "value", None)
        if not cid or value is None:
            unresolved += 1
            continue
        if cid in out:
            continue
        out[cid] = MarkerValue(
            canonical_id=cid, original_label=getattr(v, "label", ""),
            value=float(value), unit=getattr(v, "unit", "") or "",
            provenance=Provenance.MEASURED,
            original_value=float(value),
            original_unit=getattr(v, "unit", "") or "",
            reference_low=getattr(v, "ref_low", None),
            reference_high=getattr(v, "ref_high", None),
            source_file=source_file,
            source_page=getattr(v, "source_page", None),
            provenance_evidence=f"observed result in a {fmt} record"
            + (f"; the marker was named by its LOINC code {getattr(v, 'loinc', '')}, not by its label" if by_code else ""))
    return out, unresolved


# ── FHIR Observation and CSV lab tables (D4, 2026-11-22) ────────────────────
#
# Both read into the `DiscoveredLab` shape `_markers_from_lab_values` already takes, so a result's name is resolved and
# its provenance assigned exactly as for a health record, and its printed unit reaches `labs()`, which converts it to
# the catalog's unit or refuses it (`wellness.lab_units`). A result is read only when it is a measurement:
#   - a censored value ("<0.5", or FHIR's `comparator`) is a bound, not a measurement, and is skipped and counted;
#   - a FHIR result whose `status` is not `final`, `amended` or `corrected` (`preliminary`, `cancelled`, ...) is
#     skipped and counted, as is one that carries a `dataAbsentReason` instead of a value;
#   - when one marker has several dated results, the latest is the current one, the rule a JSON history follows.
# FHIR names are read from `code.text` and each coding's `display`, and from the component part of a LOINC-style display
# ("Glucose [Mass/volume] in Serum or Plasma" -> "Glucose"). The LOINC code is kept as provenance, and since D14 (2026-11-23) it
# also names the marker when the label could not (`wellness.lab_loinc`): a lab's own code says which test it ran. It never
# overrides a label that already names a marker; when the two disagree the label's marker stands and the row is counted as a
# disagreement. A name that does not resolve and has no known code is counted, and the result is PARTIAL.

#: FHIR result statuses that state a measurement
_FHIR_MEASURED = frozenset({"final", "amended", "corrected"})
#: CSV header names, lowercase with spaces collapsed, for each column this reader needs or uses
_CSV_NAME = ("test", "test name", "name", "marker", "analyte", "component", "lab", "lab test", "biomarker", "parameter")
_CSV_VALUE = ("value", "result", "result value", "value numeric", "measurement")
_CSV_UNIT = ("unit", "units", "uom", "unit of measure")
_CSV_DATE = ("date", "collected", "collection date", "collection_date", "effective date", "date collected", "drawn")
_CSV_RANGE = ("reference range", "ref range", "range", "normal range", "reference interval")
_CSV_LOW = ("low", "ref low", "reference low", "range low")
_CSV_HIGH = ("high", "ref high", "reference high", "range high")
_CSV_LOINC = ("loinc", "loinc code", "loinc num", "loinc number", "loinc num")
#: the laboratory that ran the test (not "lab" or "lab test", which some exports use for the TEST's name)
_CSV_LAB = ("laboratory", "lab name", "performing lab", "performing laboratory", "source lab", "performer")
_DATE_FORMATS = ("%Y-%m-%d", "%Y-%m-%dT%H:%M:%S", "%Y/%m/%d", "%m/%d/%Y", "%d.%m.%Y")


def _when(text) -> str:
    """A sortable date (YYYY-MM-DD...) from an ISO timestamp or a common date format, or "" when it cannot be read.
    A day-first date with slashes (05/01/2026) is ambiguous and not read."""
    raw = str(text or "").strip()
    if not raw:
        return ""
    if re.match(r"^\d{4}-\d{2}-\d{2}", raw):
        return raw[:19]
    for fmt in _DATE_FORMATS:
        try:
            return _dt.datetime.strptime(raw[:19], fmt).strftime("%Y-%m-%dT%H:%M:%S")
        except ValueError:
            continue
    return ""


def _latest_first(rows: list) -> list:
    """Rows ordered so the latest dated result of a marker comes first (`_markers_from_lab_values` keeps the first);
    undated rows keep their order after the dated ones."""
    return sorted(rows, key=lambda r: getattr(r, "date", "") or "", reverse=True)


def _fhir_resources(text: str) -> list[dict] | None:
    """The FHIR resources in `text` (one resource, a Bundle, a JSON array of resources, or newline-delimited JSON), or
    None when it is not FHIR."""
    def unwrap(doc) -> list[dict] | None:
        if isinstance(doc, dict) and doc.get("resourceType"):
            if doc["resourceType"] == "Bundle":
                return [e.get("resource") for e in doc.get("entry") or [] if isinstance(e, dict)
                        and isinstance(e.get("resource"), dict)]
            return [doc]
        if isinstance(doc, list) and doc and all(isinstance(d, dict) and d.get("resourceType") for d in doc):
            return [r for d in doc for r in (unwrap(d) or [])]
        return None
    try:
        return unwrap(json.loads(text))
    except ValueError:
        pass
    lines = [ln for ln in text.splitlines() if ln.strip()]
    try:
        docs = [json.loads(ln) for ln in lines]
    except ValueError:
        return None
    return unwrap(docs) if docs else None


def _fhir_name(code: dict) -> tuple[str, str]:
    """(the label that resolves, or the best one to report; the LOINC code or "") for a FHIR CodeableConcept."""
    code = code or {}
    codings = [c for c in code.get("coding") or [] if isinstance(c, dict)]
    candidates = [code.get("text")] + [c.get("display") for c in codings]
    candidates += [re.split(r"\s*\[", str(d))[0].split("/")[0] for d in candidates if d]
    candidates = [str(c).strip() for c in candidates if c and str(c).strip()]
    loinc = next((str(c.get("code")) for c in codings if "loinc" in str(c.get("system", "")).lower()), "")
    label = next((c for c in candidates if _resolve(c)), candidates[0] if candidates else "")
    return label, loinc


def _fhir_rows(resources: list[dict]) -> tuple[list, dict]:
    """`DiscoveredLab`-shaped rows from FHIR Observations, and the counts of what was skipped and why."""
    rows, skipped = [], {"not_final": 0, "censored": 0, "no_value": 0}

    def quantity(q: dict | None):
        return q if isinstance(q, dict) and isinstance(q.get("value"), int | float) else None

    def ref(ranges) -> tuple:
        for r in ranges or []:
            low, high = (r or {}).get("low") or {}, (r or {}).get("high") or {}
            if low.get("value") is not None or high.get("value") is not None:
                return low.get("value"), high.get("value")
        return None, None

    for obs in resources:
        if not isinstance(obs, dict) or obs.get("resourceType") != "Observation":
            continue
        status = str(obs.get("status") or "").lower()
        when = _when(obs.get("effectiveDateTime") or (obs.get("effectivePeriod") or {}).get("start")
                     or obs.get("issued"))
        top = (obs.get("code"), obs.get("valueQuantity"), obs.get("dataAbsentReason"), obs.get("referenceRange"))
        comps = [(c.get("code"), c.get("valueQuantity"), c.get("dataAbsentReason"), c.get("referenceRange"))
                 for c in obs.get("component") or [] if isinstance(c, dict)]
        # a panel (blood pressure) carries its values in components: its own entry counts only when it has a value
        parts = ([top] if (top[1] is not None or top[2] is not None or not comps) else []) + comps
        for code, value, absent, ranges in parts:
            if code is None:
                continue
            if status not in _FHIR_MEASURED:
                skipped["not_final"] += 1
                continue
            q = quantity(value)
            if absent is not None or q is None:
                skipped["no_value"] += 1
                continue
            if q.get("comparator"):
                skipped["censored"] += 1
                continue
            label, loinc = _fhir_name(code)
            unit = q.get("code") if "unitsofmeasure" in str(q.get("system", "")) and q.get("code") else q.get("unit")
            low, high = ref(ranges)
            by_label = _resolve(label)
            by_code = _loinc.marker_for(loinc) if loinc else None
            lab = next((str(pf.get("display")) for pf in obs.get("performer") or []
                        if isinstance(pf, dict) and pf.get("display")), "")
            rows.append(SimpleNamespace(label=label, value=float(q["value"]), unit=str(unit or ""), ref_low=low,
                                        ref_high=high, date=when, loinc=loinc, lab=lab,
                                        marker_id=by_code if by_code and not by_label else None,
                                        code_disagrees=bool(by_code and by_label and by_code != by_label),
                                        source_page=None))
    return _latest_first(rows), skipped


def _csv_rows(text: str) -> tuple[list, dict] | None:
    """`DiscoveredLab`-shaped rows from a lab table in CSV, and the counts of what was skipped, or None when the text is
    not a table with a name column and a value column."""
    sample = text[:4096]
    try:
        dialect = csv.Sniffer().sniff(sample, delimiters=",;\t|")
        delimiter = dialect.delimiter
    except csv.Error:
        delimiter = ","
    reader = csv.reader(io.StringIO(text), delimiter=delimiter)
    try:
        header = next(reader)
    except StopIteration:
        return None
    cols = {re.sub(r"[\s_]+", " ", h.strip().lower()): i for i, h in enumerate(header)}

    def col(names):
        return next((cols[n] for n in names if n in cols), None)

    i_name, i_value = col(_CSV_NAME), col(_CSV_VALUE)
    if i_name is None or i_value is None:
        return None
    i_unit, i_date, i_range, i_low, i_high = (col(_CSV_UNIT), col(_CSV_DATE), col(_CSV_RANGE), col(_CSV_LOW),
                                              col(_CSV_HIGH))
    i_loinc, i_lab = col(_CSV_LOINC), col(_CSV_LAB)

    def cell(row, i):
        return row[i].strip() if i is not None and i < len(row) else ""

    def number(raw: str):
        raw = raw.replace("\u2212", "-").strip()
        if delimiter != "," and re.fullmatch(r"-?\d+,\d+", raw):
            raw = raw.replace(",", ".")
        try:
            return float(raw)
        except ValueError:
            return None

    rows, skipped = [], {"censored": 0, "no_value": 0}
    for row in reader:
        if not row or not cell(row, i_name):
            continue
        raw = cell(row, i_value)
        if raw[:1] in "<>\u2264\u2265":
            skipped["censored"] += 1
            continue
        value = number(raw)
        if value is None:
            skipped["no_value"] += 1
            continue
        low, high = number(cell(row, i_low)), number(cell(row, i_high))
        rng = re.match(r"^\s*(-?[\d.,]+)\s*[-\u2013]\s*(-?[\d.,]+)", cell(row, i_range))
        if rng and low is None and high is None:
            low, high = number(rng.group(1)), number(rng.group(2))
        label, loinc = cell(row, i_name), cell(row, i_loinc)
        by_label = _resolve(label)
        by_code = _loinc.marker_for(loinc) if loinc else None
        rows.append(SimpleNamespace(label=label, value=value, unit=cell(row, i_unit), ref_low=low,
                                    ref_high=high, date=_when(cell(row, i_date)), loinc=loinc, lab=cell(row, i_lab),
                                    marker_id=by_code if by_code and not by_label else None,
                                    code_disagrees=bool(by_code and by_label and by_code != by_label),
                                    source_page=None))
    return _latest_first(rows), skipped


def _ingest_rows(rows: list, skipped: dict, source: pathlib.Path, fmt: str) -> BloodworkIngestion:
    """The ingestion of rows already read from a FHIR or CSV document."""
    markers, unresolved = _markers_from_lab_values(rows, source.name, fmt=fmt)
    state = BloodworkState.PARSE_OK if markers else BloodworkState.PARSE_FAILED
    if markers and unresolved:
        state = BloodworkState.PARTIAL
    detail = {"markers": len(markers), "unresolved_rows": unresolved,
              "skipped": {k: v for k, v in skipped.items() if v}}
    named = sum(1 for r in rows if getattr(r, "marker_id", None))
    disagree = sum(1 for r in rows if getattr(r, "code_disagrees", False))
    if named:
        detail["named_by_loinc_code"] = named
    if disagree:
        detail["code_label_disagreements"] = disagree        # the label's marker was kept; which is wrong is not knowable here
    return BloodworkIngestion(state, markers, str(source), fmt, detail)


def ingest_bloodwork(path: str) -> BloodworkIngestion:
    """Detect the input, parse it, and return one normalized object.

    DISPATCHES ON CONTENT, NOT EXTENSION, matching
    `core.health_record_labs`: a .json that is really a PDF must not be handed
    to `json.load`, which is the whole defect.
    """
    p = pathlib.Path(path).expanduser()
    if not p.exists():
        raise FileNotFoundError(f"Bloodwork file not found: {p}")
    with open(p, "rb") as fh:
        head = fh.read(8)

    if head.startswith(b"%PDF"):
        try:
            pages = _pdf_pages(str(p))
        except Exception as exc:
            return BloodworkIngestion(
                BloodworkState.PARSE_FAILED, {}, str(p), "PDF",
                {"error": f"{type(exc).__name__}: {exc}"})
        markers, unresolved = _markers_from_pages(pages, p.name)
        state = BloodworkState.PARSE_OK if markers else BloodworkState.PARSE_FAILED
        if markers and unresolved:
            state = BloodworkState.PARTIAL
        return BloodworkIngestion(state, markers, str(p), "PDF",
                                  {"pages": len(pages), "markers": len(markers),
                                   "unresolved_rows": unresolved})

    for sig, name in ((b"PK\x03\x04", "ZIP/OOXML"),
                      (b"\xd0\xcf\x11\xe0", "legacy MS Office"),
                      (b"\x1f\x8b", "gzip")):
        if head.startswith(sig):
            return BloodworkIngestion(
                BloodworkState.INPUT_UNSUPPORTED, {}, str(p), name,
                {"reason": f"{name} is not a bloodwork format this reads. "
                           f"Returning no markers would assert this document "
                           f"contains none."})

    # STRUCTURED HEALTH RECORDS (XML/CCDA). Routed through
    # `core.health_record_labs.discover_labs_with_state`, which this module's
    # own docstring already names as the reader that "dispatches on magic
    # bytes" -- it was referenced and never wired in, so health records had
    # no path through the single boundary and every caller that needed one
    # built its own. That is how the parity harness came to hardcode
    # provenance.
    if head.lstrip().startswith(b"<"):
        try:
            from core.health_record_labs import discover_labs_with_state
            _st, vals, diag = discover_labs_with_state(str(p))
        except Exception as exc:
            return BloodworkIngestion(
                BloodworkState.PARSE_FAILED, {}, str(p), "health record",
                {"error": f"{type(exc).__name__}: {exc}"})
        markers, unresolved = _markers_from_lab_values(
            vals, p.name, fmt="health record")
        state = (BloodworkState.PARSE_OK if markers
                 else BloodworkState.PARSE_FAILED)
        if markers and unresolved:
            state = BloodworkState.PARTIAL
        return BloodworkIngestion(
            state, markers, str(p), "health record",
            {"extraction_state": getattr(_st, "value", str(_st)),
             "markers": len(markers), "unresolved_rows": unresolved})

    # FHIR (a resource, a Bundle, an array or newline-delimited JSON) and CSV lab tables, read before the JSON loader:
    # a FHIR document is JSON too, and the flat loader would find no numbers in it and call the file empty.
    try:
        text = p.read_text(encoding="utf-8-sig")
    except UnicodeDecodeError:
        text = None
    if text is not None:
        resources = _fhir_resources(text)
        if resources is not None:
            rows, skipped = _fhir_rows(resources)
            return _ingest_rows(rows, skipped, p, "FHIR")
        try:
            json.loads(text)
        except ValueError:
            table = _csv_rows(text)
            if table is not None:
                return _ingest_rows(table[0], table[1], p, "CSV")

    unit_record: dict = {}
    notes: dict = {}
    try:
        markers = _markers_from_json(str(p), p.name, report=unit_record, notes=notes)
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        return BloodworkIngestion(
            BloodworkState.INPUT_UNSUPPORTED, {}, str(p), "unknown",
            {"reason": f"not JSON and not a recognized binary format: {exc}"})
    except Exception as exc:
        return BloodworkIngestion(
            BloodworkState.PARSE_FAILED, {}, str(p), "JSON",
            {"error": f"{type(exc).__name__}: {exc}"})
    return BloodworkIngestion(
        BloodworkState.PARSE_OK if markers else BloodworkState.PARSE_FAILED,
        markers, str(p), "JSON", {"markers": len(markers), **({"lab_units": unit_record} if unit_record else {}), **notes})
