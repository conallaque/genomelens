# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Hormone marker canon, aliases, and CONTENT-BASED provenance detection.

The supported-marker list below says what this module can RECOGNIZE. It says
nothing about what any particular document contains; availability is
discovered by parsing, never assumed.
"""
from __future__ import annotations

import re

from core.marker_provenance import MarkerValue, Provenance

#: canonical_id -> (display, canonical unit, alias strings)
#:
#: Aliases are matched after normalization (lowercase, punctuation to space,
#: whitespace collapsed), so "Testosterone, Total", "TESTOSTERONE TOTAL" and
#: "testosterone-total" all land on one id without needing separate entries.
HORMONE_MARKERS: dict[str, tuple[str, str, tuple[str, ...]]] = {
    "testosterone_total": ("Total testosterone", "ng/dL", (
        "testosterone", "total testosterone", "testosterone total",
        "testosterone serum", "testosterone total serum", "test total")),
    # BIOAVAILABLE IS A THIRD ANALYTE, NOT A SYNONYM FOR EITHER OTHER ONE.
    # Found against a real public health record: "TESTOSTERONE,BIOAVAIL" =
    # 121 ng/dL against the laboratory's own 50-190 interval resolved to
    # total testosterone, whose interval is roughly 300-1000. A normal
    # bioavailable result would have been reported as profoundly low total
    # testosterone -- a confident false abnormality produced entirely by the
    # alias table. Bioavailable is free plus the albumin-bound fraction; the
    # registry's SHBG variants predict TOTAL testosterone specifically, so
    # the distinction also decides whether a genotype may be reconciled
    # against a measurement at all.
    "testosterone_bioavailable": ("Bioavailable testosterone", "ng/dL", (
        "bioavailable testosterone", "testosterone bioavailable",
        "testosterone bioavail", "bioavail testosterone", "bioavailable t",
        "testosterone non-shbg bound", "non-shbg bound testosterone")),
    "testosterone_free": ("Free testosterone", "pg/mL", (
        "free testosterone", "testosterone free", "free testosterone direct",
        "testosterone free direct", "free testosterone serum",
        # "free t" IS NOT AN ALIAS. It is a prefix of free T3, free T4 and
        # free thyroxine, and it matched "Free Thyroxine Index" on a real
        # public laboratory panel -- resolving a thyroid index to free
        # testosterone, which would then have been classified against a
        # testosterone reference interval and reconciled against a
        # testosterone genotype. An abbreviation that cannot distinguish
        # two hormone axes is not an abbreviation for either.
        )),
    "shbg": ("SHBG", "nmol/L", (
        "shbg", "sex hormone binding globulin",
        "sex hormone binding globulin shbg", "sex hormone-binding globulin")),
    "albumin": ("Albumin", "g/dL", ("albumin", "serum albumin", "alb")),
    "estradiol": ("Estradiol", "pg/mL", (
        "estradiol", "e2", "estradiol e2", "estradiol", "estradiol serum")),
    "lh": ("LH", "mIU/mL", (
        "lh", "luteinizing hormone", "luteinising hormone", "lutropin")),
    "fsh": ("FSH", "mIU/mL", (
        "fsh", "follicle stimulating hormone", "follicle-stimulating hormone")),
    "prolactin": ("Prolactin", "ng/mL", ("prolactin", "prl")),
    "dhea_s": ("DHEA-S", "mcg/dL", (
        "dhea s", "dhea sulfate", "dheas", "dhea sulfate",
        "dehydroepiandrosterone sulfate", "dhea so4")),
}

#: Free testosterone by direct immunoassay, equilibrium dialysis and
#: calculation are DIFFERENT QUANTITIES with different reference intervals.
#: Recognized so the method can travel with the value; never used to convert
#: between them.
ASSAY_METHODS: tuple[tuple[str, str], ...] = (
    (r"equilibrium\s+dialysis", "equilibrium dialysis"),
    (r"\bdialysis\b", "equilibrium dialysis"),
    (r"\bcalculated\b", "calculated"),
    (r"\bdirect\b", "direct"),
    (r"\blc[/\s-]?ms(?:/ms)?\b", "LC-MS/MS"),
    (r"mass\s+spec", "LC-MS/MS"),
)

#: A document declares a value synthetic IN WORDS or it does not declare it.
#:
#: Every pattern here is an explicit statement of origin. None is a heuristic
#: about appearance, position or plausibility -- a value on an appended page,
#: without a familiar laboratory header, or with a suspiciously round number,
#: is NOT synthetic on that evidence. Getting this wrong in either direction
#: is worse than returning UNKNOWN.
SYNTHETIC_DECLARATIONS: tuple[str, ...] = (
    r"\bsynthetic\b",
    r"\btest\s+input\b",
    r"\btest\s+value\b",
    r"\bsimulated\b",
    r"\bfabricated\b",
    r"\bnot\s+a\s+measured\s+laboratory\s+result\b",
    r"\bnot\s+part\s+of\s+the\s+original\s+medical\s+record\b",
    r"\bnot\s+an\s+actual\s+(?:lab|laboratory|measurement|result)\b",
    r"\bfor\s+(?:software\s+)?testing\s+(?:only|purposes)\b",
    r"\bexample\s+(?:value|data)\b",
    r"\bplaceholder\b",
)
_SYNTH_RX = re.compile("|".join(SYNTHETIC_DECLARATIONS), re.I)

#: Spans where the word "synthetic" DENIES synthetic status rather than
#: asserting it, or attributes it to values on another page.
#:
#: A real report made this concrete. Its measured-hormone page is headed
#: "MEASURED RESULTS - NOT SYNTHETIC" and says the values "are separate from
#: the synthetic PhenoAge inputs" on the preceding page. Both sentences exist
#: to mark the page as measured; a bare `\bsynthetic\b` search read them as
#: declarations and demoted two real Labcorp results to test inputs.
#:
#: Demoting a measurement is not the safe direction. A synthetic value
#: mistaken for measured makes a false clinical claim; a measurement mistaken
#: for synthetic silently deletes a real result from the clinical layer, and
#: the reader cannot see what is missing.
NEGATED_SYNTHETIC: tuple[str, ...] = (
    r"\bnot\s+synthetic\b",
    r"\bnon-?\s*synthetic\b",
    r"\bseparate\s+from\s+the\s+synthetic\b",
    r"\bare\s+not\s+(?:\w+\s+){0,3}synthetic\b",
    r"\bis\s+not\s+(?:\w+\s+){0,3}synthetic\b",
)
_NEGATED_RX = re.compile("|".join(NEGATED_SYNTHETIC), re.I)


def normalise_label(raw: str) -> str:
    """Lowercase, punctuation to space, whitespace collapsed."""
    return re.sub(r"\s+", " ", re.sub(r"[^a-z0-9]+", " ", (raw or "").lower())).strip()


_ALIAS: dict[str, str] = {}
for _cid, (_disp, _unit, _aliases) in HORMONE_MARKERS.items():
    _ALIAS[normalise_label(_cid)] = _cid
    for _a in _aliases:
        _ALIAS[normalise_label(_a)] = _cid


def resolve_marker(raw_label: str) -> str | None:
    """Canonical id for a document label, or None.

    Exact normalized match first, then longest-alias containment so
    "Testosterone, Total (serum)" resolves while "Testosterone" alone still
    reaches the total-testosterone id. Longest-first matters: "free
    testosterone" must win over "testosterone" on the same string.
    """
    n = normalise_label(raw_label)
    if not n:
        return None
    if n in _ALIAS:
        return _ALIAS[n]
    tokens = n.split()
    for alias in sorted(_ALIAS, key=len, reverse=True):
        if alias and _tokens_contain(tokens, alias.split()):
            cid = _ALIAS[alias]
            if _is_foreign_analyte(tokens, cid):
                return None
            return cid
    return None


def _tokens_contain(tokens: list[str], alias: list[str]) -> bool:
    """Is `alias` a contiguous run of whole tokens inside `tokens`?

    SUBSTRING CONTAINMENT WAS THE BUG, three times. "free t" sat inside
    "free thyroxine index"; "testosterone" sat inside "testosterone,
    bioavail". Each collision resolved one analyte to another whose
    reference interval differs by several fold, which then classified a
    normal value as grossly abnormal and offered it to a genotype for
    reconciliation. Matching whole tokens removes the entire class.
    """
    if not alias or len(alias) > len(tokens):
        return False
    first = alias[0]
    for i in range(len(tokens) - len(alias) + 1):
        if tokens[i] == first and tokens[i:i + len(alias)] == alias:
            return True
    return False


#: Tokens that name a DIFFERENT endocrine axis. A label carrying one of
#: these is not a sex-hormone measurement, however its words happen to
#: overlap a sex-hormone alias.
_THYROID_TOKENS = frozenset({
    "thyroxine", "thyroid", "tsh", "t3", "t4", "triiodothyronine",
    "thyrotropin", "thyroglobulin", "tpo", "reverse",
})

#: Sex-hormone ids that a thyroid label must never resolve to.
_SEX_HORMONE_IDS = frozenset({
    "testosterone_total", "testosterone_free", "testosterone_bioavailable",
    "estradiol", "shbg", "lh", "fsh", "prolactin", "dhea_s",
})


def _is_foreign_analyte(tokens: list[str], cid: str) -> bool:
    """Defense in depth behind token matching.

    Token matching already stops "free thyroxine index" reaching free
    testosterone. This refuses the whole class regardless of how the alias
    table changes later: a thyroid label may not become a sex hormone.
    """
    if cid not in _SEX_HORMONE_IDS:
        return False
    return any(tok in _THYROID_TOKENS for tok in tokens)


def detect_assay_method(context: str) -> str:
    for rx, name in ASSAY_METHODS:
        if re.search(rx, context or "", re.I):
            return name
    return ""


def classify_provenance(context: str) -> tuple[Provenance, str]:
    """MEASURED or SYNTHETIC_TEST_INPUT, from the document's own words.

    Returns the matched sentence as evidence when synthetic, so a reader can
    see what the classification rests on. Absent an explicit declaration the
    answer is MEASURED -- a laboratory document asserting nothing about
    origin is reporting measurements, which is what such documents are for.
    Callers that cannot establish even that should pass UNKNOWN themselves
    rather than expect this function to guess.
    """
    text = context or ""
    # A negated mention is not a declaration. Blanked rather than deleted so
    # every surviving offset still indexes into the original string, which is
    # what the evidence window is sliced from.
    masked = _NEGATED_RX.sub(lambda m: " " * (m.end() - m.start()), text)
    m = _SYNTH_RX.search(masked)
    if m:
        s = text[max(0, m.start() - 90): m.end() + 90].strip()
        return Provenance.SYNTHETIC_TEST_INPUT, re.sub(r"\s+", " ", s)
    return Provenance.MEASURED, ""


def classify_document(pages: list[str], *, source_file: str = "") -> list[MarkerValue]:
    """Parse marker rows from page text, attributing provenance per page.

    A synthetic declaration governs the page that carries it. Scope is the
    page and not the document because a report may append test material to
    genuine results, and demoting every measured value because one page is
    synthetic would be as wrong as promoting the synthetic ones.

    THIS MODULE NEVER READS THE FILENAME, THE PAGE NUMBER, OR THE PAGE ORDER.
    `source_file` and the page index are recorded as provenance metadata and
    are never consulted in a decision. Reordering the pages or renaming the
    file must produce identical output, which is asserted in the tests.
    """
    import re as _re

    rows: list[MarkerValue] = []
    # value, optional unit, optional (low-high) reference interval
    line_rx = _re.compile(
        r"^(?P<label>[A-Za-z][A-Za-z0-9 ,()/\.\-]{2,60}?)\s{2,}"
        r"(?P<value>-?\d+(?:\.\d+)?)\s*"
        r"(?P<unit>[A-Za-z/%µ]+(?:/[A-Za-z]+)?)?\s*"
        r"(?:\(?\s*(?P<lo>\d+(?:\.\d+)?)\s*[-–]\s*(?P<hi>\d+(?:\.\d+)?)\s*\)?)?\s*$")

    for idx, page in enumerate(pages, start=1):
        page_prov, page_ev = classify_provenance(page)
        for line in page.splitlines():
            m = line_rx.match(line.strip())
            if not m:
                continue
            cid = resolve_marker(m.group("label"))
            if cid is None:
                continue
            lo, hi = m.group("lo"), m.group("hi")
            rows.append(MarkerValue(
                canonical_id=cid,
                original_label=m.group("label").strip(),
                value=float(m.group("value")),
                unit=(m.group("unit") or HORMONE_MARKERS[cid][1]),
                provenance=page_prov,
                original_value=float(m.group("value")),
                original_unit=(m.group("unit") or ""),
                reference_low=float(lo) if lo else None,
                reference_high=float(hi) if hi else None,
                source_file=source_file,
                source_page=idx,
                parser_confidence=1.0 if (lo and hi) else 0.8,
                assay_method=detect_assay_method(line),
                provenance_evidence=page_ev,
            ))
    return rows
