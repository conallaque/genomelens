# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Global synthesis: cross-section reasoning, and nothing else.

WHAT IT CONSUMES. Canonical findings plus one SectionInterpretationSummary
per section. Not the genome, not every interpretation, not raw records. The
summaries are small by design precisely so that every section fits in one
bounded request -- assembling the full set of interpretations here would
rebuild the single oversized prompt this engine exists to replace.

WHAT IT IS FOR. Only the questions that cannot be answered inside one
section:

    one variant carrying several legitimate clinical meanings
    a gene-level or compound state assembled across sections
    two findings that are really one clinical decision
    which route owns a pathway
    a genome finding whose meaning changes given a phenotype

WHAT IT MAY NOT DO, enforced by validation rather than by instruction:

    alter deterministic variant identity
    invent genomic evidence -- every finding_id it cites must already exist
    recompute or author economics
    override canonical economics

The last two matter because the economic engine is authoritative and its
figures are reconciled to the cent elsewhere. A synthesis model that
produced its own dollar amount would put an unauditable number in front of
a reader, so any currency in its output invalidates the response.
"""
from __future__ import annotations

import json
from dataclasses import dataclass
from enum import Enum

from .reconcile import SectionInterpretationSummary
from .schema import (MONEY, PROTECTED_FIELDS, SchemaValidationError,
                     _strip_fences)

SYNTHESIS_SCHEMA_VERSION = "synth-1"


class CrossSectionKind(str, Enum):
    OVERLAPPING_INTERPRETATION = "overlapping_interpretation"
    ONE_VARIANT_MULTIPLE_CONTEXTS = "one_variant_multiple_contexts"
    GENE_LEVEL_STATE = "gene_level_state"
    ROUTE_OWNERSHIP = "route_ownership"
    DUPLICATED_CLINICAL_DECISION = "duplicated_clinical_decision"
    PHENOTYPE_INTERACTION = "phenotype_interaction"


@dataclass(frozen=True)
class CrossSectionObservation:
    kind: CrossSectionKind
    section_ids: tuple[str, ...]
    finding_ids: tuple[str, ...]
    note: str
    schema_version: str = SYNTHESIS_SCHEMA_VERSION

    def as_dict(self) -> dict:
        return {"kind": self.kind.value, "section_ids": list(self.section_ids),
                "finding_ids": list(self.finding_ids), "note": self.note,
                "schema_version": self.schema_version}


SYNTHESIS_INSTRUCTIONS = """\
You are reviewing per-section summaries of an ALREADY-COMPLETED genomic \
analysis. Every genotype, gene state, identity decision and economic figure \
has been computed by validated software and is final. Your only job is to \
notice relationships BETWEEN sections.

Report only these kinds:
  one_variant_multiple_contexts  one finding legitimately means two things
  overlapping_interpretation     two sections describe the same biology
  gene_level_state               findings that together form a gene state
  route_ownership                two sections claim the same decision
  duplicated_clinical_decision   two findings, one decision
  phenotype_interaction          a lab result changes a genomic meaning

Return ONLY a JSON array of objects with keys:
  kind          one of the above
  section_ids   the sections involved
  finding_ids   finding ids, copied EXACTLY from the summaries given
  note          one or two sentences

Cite no finding_id that does not appear below. Do not restate genotypes. Do \
not mention any monetary amount. No prose outside the JSON array.
"""


def build_synthesis_prompt(summaries: list[SectionInterpretationSummary],
                           canonical_finding_ids: list[str] | set[str],
                           max_ids_per_section: int = 40) -> str:
    """Assemble the synthesis request from summaries only.

    `max_ids_per_section` bounds the prompt. It is a genuine cap rather
    than a silent truncation: the count of omitted ids is stated in the
    prompt so the model knows it is seeing a sample, and the section
    summaries carry the full totals regardless.
    """
    parts = [SYNTHESIS_INSTRUCTIONS, "", "SECTION SUMMARIES:"]
    for s in summaries:
        parts.append(
            f"  {s.section_id}: status={s.status.value} "
            f"expected={s.expected_pairs} interpreted={s.interpreted} "
            f"failed={s.failed} unsupported={s.unsupported} "
            f"excluded={s.excluded} missing={s.missing} "
            f"may_report_absence={s.may_report_absence} "
            f"grouped_by={s.grouping_key}")
        for issue in s.issues:
            parts.append(f"      issue[{issue.severity.value}]: {issue.code}")
        shown = list(s.headline_finding_ids)[:max_ids_per_section]
        if shown:
            parts.append(f"      findings: {', '.join(shown)}")
            omitted = len(s.headline_finding_ids) - len(shown)
            if omitted > 0:
                parts.append(f"      (+{omitted} further findings in this "
                             f"section, not listed here)")
    parts.append("")
    parts.append(f"CANONICAL FINDING IDS IN SCOPE: "
                 f"{len(set(canonical_finding_ids))}")
    return "\n".join(parts)


def parse_synthesis(raw: str, known_finding_ids: set[str] | list[str],
                    known_section_ids: set[str] | list[str]
                    ) -> list[CrossSectionObservation]:
    """Validate a synthesis response.

    Rejects, rather than repairs:
      a cited finding that does not exist        (inventing evidence)
      a deterministic field                      (overwriting software)
      any currency amount                        (authoring economics)
      an unknown section or kind                 (unparseable claim)
    """
    known_f = set(known_finding_ids)
    known_s = set(known_section_ids)
    body = _strip_fences(raw)
    if not body:
        raise SchemaValidationError("empty synthesis response")
    try:
        data = json.loads(body)
    except json.JSONDecodeError as exc:
        raise SchemaValidationError(f"synthesis is not JSON: {exc}") from exc
    if isinstance(data, dict):
        for key in ("observations", "cross_section", "results"):
            if isinstance(data.get(key), list):
                data = data[key]
                break
        else:
            data = [data]
    if not isinstance(data, list):
        raise SchemaValidationError(
            f"expected a list, got {type(data).__name__}")

    out: list[CrossSectionObservation] = []
    for i, item in enumerate(data):
        if not isinstance(item, dict):
            raise SchemaValidationError(f"item {i} is not an object")
        leaked = PROTECTED_FIELDS.intersection(item)
        if leaked:
            raise SchemaValidationError(
                f"item {i} returns deterministic field(s) {sorted(leaked)}; "
                f"synthesis may not author these")
        kind_raw = str(item.get("kind", "")).strip().lower()
        try:
            kind = CrossSectionKind(kind_raw)
        except ValueError:
            raise SchemaValidationError(
                f"item {i} has unknown kind {kind_raw!r}") from None
        note = str(item.get("note", "")).strip()
        if not note:
            raise SchemaValidationError(f"item {i} has no note")
        # the shared, case-insensitive guard: the previous check was
        # case-SENSITIVE, so "Dollars", "usd", "EUR" and every symbol other
        # than "$" passed a module whose docstring promises that "any
        # currency in its output invalidates the response"
        if MONEY.search(note):
            raise SchemaValidationError(
                f"item {i} note mentions money; economics is authoritative "
                f"elsewhere and synthesis may not author it")
        fids = tuple(str(f).strip() for f in (item.get("finding_ids") or []))
        unknown = [f for f in fids if f not in known_f]
        if unknown:
            raise SchemaValidationError(
                f"item {i} cites finding id(s) not in scope: "
                f"{unknown[:4]} -- synthesis may not invent evidence")
        sids = tuple(str(s).strip() for s in (item.get("section_ids") or []))
        bad_s = [s for s in sids if s not in known_s]
        if bad_s:
            raise SchemaValidationError(
                f"item {i} cites unknown section(s): {bad_s[:4]}")
        out.append(CrossSectionObservation(kind=kind, section_ids=sids,
                                           finding_ids=fids, note=note))
    return out


def deterministic_cross_section_facts(
        summaries: list[SectionInterpretationSummary]) -> list[dict]:
    """Cross-section facts computed WITHOUT a model.

    A finding appearing in two sections is arithmetic, not interpretation,
    so it is derived here and merely described by the model. That keeps the
    load-bearing observation -- one variant, several clinical meanings --
    available even when the synthesis call fails entirely.
    """
    seen: dict[str, list[str]] = {}
    for s in summaries:
        for fid in s.headline_finding_ids:
            seen.setdefault(fid, []).append(s.section_id)
    return [{
        "kind": CrossSectionKind.ONE_VARIANT_MULTIPLE_CONTEXTS.value,
        "finding_ids": [fid],
        "section_ids": sorted(sections),
        "note": (f"{fid} carries a clinical meaning in "
                 f"{len(sections)} sections; both are legitimate and "
                 f"neither supersedes the other"),
        "source": "deterministic",
    } for fid, sections in sorted(seen.items()) if len(set(sections)) > 1]


def run_global_synthesis(
    summaries: list[SectionInterpretationSummary],
    canonical_finding_ids: set[str] | list[str],
    call=None,
    *,
    max_retries: int = 1,
) -> dict:
    """Cross-section synthesis with a deterministic floor.

    The deterministic facts are computed first and always returned. The
    model's observations are added if and only if they validate; a failed
    or invalid synthesis degrades to the deterministic floor and records
    why, rather than blocking the run or emitting prose as a result.
    """
    facts = deterministic_cross_section_facts(summaries)
    section_ids = [s.section_id for s in summaries]
    out = {
        "schema_version": SYNTHESIS_SCHEMA_VERSION,
        "deterministic_observations": facts,
        "model_observations": [],
        "status": "skipped",
        "error": "",
    }
    if call is None:
        out["status"] = "not_requested"
        return out

    prompt = build_synthesis_prompt(summaries, canonical_finding_ids)
    last_error = ""
    for _ in range(max_retries + 1):
        try:
            raw, _tokens = call(prompt)
            obs = parse_synthesis(raw, canonical_finding_ids, section_ids)
        except SchemaValidationError as exc:
            last_error = f"schema: {exc}"
            continue
        except Exception as exc:
            last_error = f"{type(exc).__name__}: {exc}"
            continue
        out["model_observations"] = [o.as_dict() for o in obs]
        out["status"] = "completed"
        return out

    out["status"] = "failed"
    out["error"] = last_error
    return out
