# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A claim ledger for reports, and the checks that keep a report honest.

Every material number a report shows must trace back:

    REPORT NUMBER -> CLAIM (ledger entry) -> MODEL OUTPUT -> PARAMETER SOURCES

`validate_report` extracts each money, QALY and percentage figure from a
report's text and requires a claim whose displayed text contains it; each
claim must name its model output key and parameters, and each parameter must
exist in the registry with a source. A break anywhere fails the build.

`lint_language` flags wording that claims more than a model can support
("proves", "will save", "guaranteed", "worth $X", "prevents", "clinically
validated", "cost-effective", "ROI"), unless the line carries an explicit
`lint-ok:` justification.
"""
from __future__ import annotations

import re
from dataclasses import dataclass

CLAIM_TYPES = ("DIRECTLY_OBSERVED", "DERIVED_FROM_INPUT", "EXTERNALLY_EVIDENCED",
               "MODELED", "ASSUMED", "SCENARIO", "EXTRAPOLATED", "UNKNOWN",
               "NOT_ESTABLISHED")


@dataclass(frozen=True)
class Claim:
    claim_id: str
    case_id: str
    claim: str
    claim_type: str
    display: tuple[str, ...]            # the exact strings the report prints
    model_output: str = ""              # key into the run's model outputs
    parameters: tuple[str, ...] = ()    # parameter_ids in the registry
    formula: str = ""
    sources: tuple[str, ...] = ()
    source_population: str = ""
    source_age_range: str = ""
    applicability: str = ""
    transformation: str = ""
    discounting: str = ""
    uncertainty: str = ""
    model_version: str = ""
    evidence_version: str = ""
    review_status: str = "unreviewed"

    def __post_init__(self):
        if self.claim_type not in CLAIM_TYPES:
            raise ValueError(f"{self.claim_id}: claim_type must be one of {CLAIM_TYPES}")
        if not self.display:
            raise ValueError(f"{self.claim_id}: a claim must state what the report prints")


_MONEY = re.compile(r"(?<![\w.])-?\$\s?\d(?:[\d,]*\d)?(?:\.\d+)?(?:\s?(?:k|K|thousand|million|M)\b)?")
_QALY = re.compile(r"(?<![\w.])-?\d+(?:\.\d+)?\s?(?:QALYs?|quality-adjusted life[- ]years?)", re.I)
_PCT = re.compile(r"(?<![\w.])\d+(?:\.\d+)?\s?%")


def extract_figures(text: str) -> list[dict]:
    out = []
    for kind, rx in (("money", _MONEY), ("qaly", _QALY), ("percent", _PCT)):
        for m in rx.finditer(text):
            line_start = text.rfind("\n", 0, m.start()) + 1
            line_end = text.find("\n", m.end())
            line = text[line_start: line_end if line_end >= 0 else len(text)]
            out.append({"kind": kind, "text": m.group(0).strip(), "line": line.strip()})
    return out


def _norm(s: str) -> str:
    return re.sub(r"\s+", "", s)


def validate_report(text: str, claims: list[Claim], *, outputs: dict,
                    registry: dict, kinds=("money", "qaly")) -> list[str]:
    """Problems that break the chain; empty when every figure traces."""
    problems = []
    # Figures are matched WHOLE: the claim's display strings are parsed with
    # the same patterns, so an untraced "$3,000" cannot borrow the trace of a
    # claim that prints "$63,000".
    traced: dict[str, list[Claim]] = {}
    for c in claims:
        for d in c.display:
            for g in extract_figures(d):
                traced.setdefault(_norm(g["text"]), []).append(c)
    ids = [c.claim_id for c in claims]
    if len(ids) != len(set(ids)):
        problems.append("duplicate claim_id in the ledger")
    for f in extract_figures(text):
        if f["kind"] not in kinds:
            continue
        if "lint-ok" in f["line"] or "trace-ok" in f["line"]:
            continue
        hit = traced.get(_norm(f["text"]), [])
        if not hit:
            problems.append(f"untraced {f['kind']} figure {f['text']!r} in: {f['line'][:140]}")
    for c in claims:
        if c.claim_type in ("MODELED", "SCENARIO", "DERIVED_FROM_INPUT", "EXTRAPOLATED"):
            if not c.model_output:
                problems.append(f"{c.claim_id}: modeled claim with no model output key")
            elif c.model_output not in outputs:
                problems.append(f"{c.claim_id}: model output {c.model_output!r} not in the run's outputs")
            for p in c.parameters:
                if p not in registry:
                    problems.append(f"{c.claim_id}: parameter {p!r} not in the registry")
                elif not str(registry[p].get("source", "")).strip():
                    problems.append(f"{c.claim_id}: parameter {p!r} has no source")
        if c.claim_type == "EXTERNALLY_EVIDENCED" and not c.sources:
            problems.append(f"{c.claim_id}: externally evidenced claim with no source")
    return problems


#: (pattern, why) -- wording a model of selected cases cannot support.
LINT_RULES = (
    (r"\bprov(?:e|es|ed|en|ing)\b", "a model does not prove"),
    (r"\bguarantee[sd]?\b", "nothing here is guaranteed"),
    (r"\bwill (?:save|prevent|reduce|avoid|eliminate)\b", "say 'is modeled to' / 'may'"),
    (r"\bsaves?\s+\$", "a modeled value is not a saving that has happened"),
    (r"\bworth\s+(?:(?:about|approximately|roughly|around|nearly|over|up to|at least|"
     r"some|almost)\s+)?\$", "'worth $X' reads as a price for a person or genome"),
    (r"\bprevents?\b(?! the)", "prevention is not shown; say 'may delay' / 'modeled'"),
    (r"\bclinically validated\b", "GenomeLens is not clinically validated"),
    (r"\bvalidated\b", "say what was validated and how"),
    (r"\bcost[- ]effective\b", "cost-effectiveness of a program is not shown by selected cases"),
    (r"\bROI\b|\breturn on investment\b", "financial return is not net monetary benefit"),
    (r"\bdiagnos(?:e|es|ed|tic) (?:the|this) (?:child|patient)\b", "not a diagnostic system"),
)


def lint_language(text: str) -> list[dict]:
    out = []
    for n, line in enumerate(text.splitlines(), 1):
        if "lint-ok:" in line:
            continue
        for pat, why in LINT_RULES:
            m = re.search(pat, line, re.I)
            if m:
                out.append({"line_no": n, "match": m.group(0), "why": why,
                            "line": line.strip()[:200]})
    return out
