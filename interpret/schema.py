# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The contract for what a local model may return, and what it may not.

Two rules govern this file.

RULE 1 -- THE MODEL RETURNS STRUCTURED DATA. The path this replaces asked
for free-form markdown and handed it straight to an HTML renderer, so there
was nothing to validate and no way to tell a good answer from a broken one.
Every response here is parsed and validated; an invalid response is retried
or split, never accepted.

RULE 2 -- THE MODEL MAY NOT OVERWRITE DETERMINISTIC FIELDS. Identity,
genotype, zygosity, star allele, gene symbol, clinical significance and
economics are computed by software that can be audited. The model's job is
interpretation: what this means in plain language, why it matters, how
confident the wording should be. If a response carries a key that belongs to
the deterministic layer it is rejected rather than merged, because a model
silently correcting a genotype is far worse than a model failing.
"""
from __future__ import annotations

import json
import re
from dataclasses import dataclass, field

SCHEMA_VERSION = "interp-1"

#: Fields the deterministic layer owns. A response containing any of these
#: is invalid -- see RULE 2. Kept explicit rather than inferred so that
#: adding a deterministic field is a deliberate act.
PROTECTED_FIELDS = frozenset({
    "gene", "genotype", "zygosity", "star_allele", "diplotype", "rsid",
    "variant_name", "chrom", "pos", "ref", "alt", "risk_copies",
    "significance", "clinical_significance", "clinvar", "identity",
    "identity_state", "allele_frequency", "af", "phenotype",
    "payoff_if_triggered", "expected_present_value", "total_management_value",
    "genomic_incremental_value", "trigger_probability", "qaly", "cost",
    "beneficiary", "mechanism", "economic_benefit_id",
})

#: What the model IS responsible for.
REQUIRED_FIELDS = ("finding_id", "plain_summary", "why_it_matters")
OPTIONAL_FIELDS = ("when_it_becomes_useful", "what_could_change",
                   "confidence", "caveats")

ALLOWED_CONFIDENCE = ("high", "moderate", "low", "insufficient")

#: Currency in any form the model might reach for. The previous pattern
#: was `\$\s?\d`, which 11 of 13 tested forms evaded: "4000 dollars",
#: "USD 4000", "4,000 USD", fullwidth "＄4000", euro and sterling symbols,
#: "4000$", and even "$  4000" (because `\s?` matches at most one space).
#: The economic engine is authoritative and its figures reconcile to the
#: cent; an unauditable amount in model prose would reach a reader looking
#: exactly like a modeled one.
MONEY = re.compile(
    r"[$€£¥＄]\s*\d"                      # symbol then digits
    r"|\d[\d,. ]*\s*[$€£¥＄]"              # digits then symbol
    r"|\b(?:usd|eur|gbp|aud|cad)\s*\d"    # code then digits, "USD4000" too
    r"|\d[\d,. ]*\s*\b(?:usd|eur|gbp|aud|cad)\b"
    r"|\b(?:dollars?|euros?|pounds?|cents?)\b",
    re.IGNORECASE)

_MONEY = MONEY   # retained name for existing references


class SchemaValidationError(ValueError):
    """A response did not satisfy the contract. Triggers retry/split."""


@dataclass(frozen=True)
class FindingInterpretation:
    """One model-authored interpretation of one canonical finding."""

    finding_id: str
    plain_summary: str
    why_it_matters: str
    when_it_becomes_useful: str = ""
    what_could_change: str = ""
    confidence: str = "moderate"
    caveats: str = ""
    schema_version: str = SCHEMA_VERSION

    def as_dict(self) -> dict:
        return {
            "finding_id": self.finding_id,
            "plain_summary": self.plain_summary,
            "why_it_matters": self.why_it_matters,
            "when_it_becomes_useful": self.when_it_becomes_useful,
            "what_could_change": self.what_could_change,
            "confidence": self.confidence,
            "caveats": self.caveats,
            "schema_version": self.schema_version,
        }


def _strip_fences(text: str) -> str:
    """Local models wrap JSON in prose and code fences with some enthusiasm.

    Recovering the JSON is formatting tolerance, not validation tolerance:
    what is inside still has to satisfy the contract.
    """
    t = re.sub(r"<think>.*?</think>", "", text or "", flags=re.DOTALL)
    fence = re.search(r"```(?:json)?\s*(.+?)```", t, flags=re.DOTALL)
    if fence:
        return fence.group(1).strip()
    start = t.find("[")
    obj = t.find("{")
    if start < 0 or (0 <= obj < start):
        start = obj
    if start < 0:
        return t.strip()
    end = max(t.rfind("]"), t.rfind("}"))
    return t[start:end + 1].strip() if end > start else t[start:].strip()


def parse_interpretations(raw: str, expected_ids: list[str] | set[str]
                          ) -> list[FindingInterpretation]:
    """Parse and validate a batch response.

    Raises SchemaValidationError on anything the caller should retry or
    split. Every expected finding must be answered exactly once: a response
    that quietly drops a finding is the silent-truncation failure this
    engine exists to remove, so a short answer is an error rather than a
    partial success.
    """
    expected = set(expected_ids)
    body = _strip_fences(raw)
    if not body:
        raise SchemaValidationError("empty response")
    try:
        data = json.loads(body)
    except json.JSONDecodeError as exc:
        raise SchemaValidationError(f"not JSON: {exc}") from exc

    if isinstance(data, dict):
        # tolerate {"interpretations": [...]} and a bare single object
        for key in ("interpretations", "findings", "results"):
            if isinstance(data.get(key), list):
                data = data[key]
                break
        else:
            data = [data]
    if not isinstance(data, list):
        raise SchemaValidationError(
            f"expected a list of interpretations, got {type(data).__name__}")

    out: list[FindingInterpretation] = []
    seen: set[str] = set()
    for i, item in enumerate(data):
        if not isinstance(item, dict):
            raise SchemaValidationError(
                f"item {i} is {type(item).__name__}, not an object")
        leaked = PROTECTED_FIELDS.intersection(item)
        if leaked:
            # RULE 2. Refuse the whole response: a model that is rewriting
            # deterministic fields cannot be trusted on the rest of it.
            raise SchemaValidationError(
                f"item {i} returns deterministic field(s) "
                f"{sorted(leaked)}; the model may not author these")
        missing = [f for f in REQUIRED_FIELDS
                   if not str(item.get(f, "")).strip()]
        if missing:
            raise SchemaValidationError(f"item {i} missing {missing}")
        fid = str(item["finding_id"]).strip()
        if fid not in expected:
            raise SchemaValidationError(
                f"item {i} answers unknown finding_id {fid!r}; the batch "
                f"asked about {sorted(expected)[:4]}...")
        if fid in seen:
            raise SchemaValidationError(f"finding_id {fid!r} answered twice")
        seen.add(fid)
        conf = str(item.get("confidence", "moderate")).strip().lower()
        if conf not in ALLOWED_CONFIDENCE:
            raise SchemaValidationError(
                f"item {i} confidence {conf!r} not in {ALLOWED_CONFIDENCE}")
        # EVERY free-text field, derived from the output shape rather than
        # named here: `caveats`, `what_could_change` and
        # `when_it_becomes_useful` were unguarded while being carried
        # straight into output, so "worth about $4,000 in expected value"
        # was accepted verbatim in a caveat.
        for f in REQUIRED_FIELDS + OPTIONAL_FIELDS:
            if f == "finding_id":
                continue
            if MONEY.search(str(item.get(f, ""))):
                raise SchemaValidationError(
                    f"item {i} field {f!r} contains a currency amount; "
                    f"economics is not the model's to author")
        out.append(FindingInterpretation(
            finding_id=fid,
            plain_summary=str(item["plain_summary"]).strip(),
            why_it_matters=str(item["why_it_matters"]).strip(),
            when_it_becomes_useful=str(
                item.get("when_it_becomes_useful", "")).strip(),
            what_could_change=str(item.get("what_could_change", "")).strip(),
            confidence=conf,
            caveats=str(item.get("caveats", "")).strip(),
        ))

    unanswered = expected - seen
    if unanswered:
        raise SchemaValidationError(
            f"response omitted {len(unanswered)} of {len(expected)} "
            f"findings: {sorted(unanswered)[:4]}")
    return out


@dataclass
class ValidationOutcome:
    """Kept for the manifest so schema failures are countable, not anecdotal."""

    attempts: int = 0
    schema_failures: list[str] = field(default_factory=list)

    def record_failure(self, message: str) -> None:
        self.schema_failures.append(message)

    def describe(self) -> dict:
        return {"attempts": self.attempts,
                "schema_failures": len(self.schema_failures),
                "messages": self.schema_failures[:5]}
