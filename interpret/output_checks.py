# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Checks on free text a local model writes outside the batched engine: the chat's answers and the narrative report.

Layer: interpret. Added 2026-11-23 (D7). The batched engine checks each interpretation against its finding's unit before
accepting it (`truth_envelope.enforce_for_unit`). The chat mode and the narrative report write prose about many findings
at once, and nothing checked it. This module splits such text into clauses and checks each clause that names a finding
against that finding's unit: presence without authority, absence without authority, and an inferred call described as
direct typing.

THE UNITS ARE THE ENGINE'S. They come from `interpret.candidates.extract_all` over the same deterministic results the
caller already holds, so a clause is held to the authority the batched engine would apply to the same finding. A clause
is about a finding when it names the finding's gene, HLA allele or rsID; a clause that names nothing is not checked,
because no envelope can be attributed to it.

WHAT A CALLER DOES WITH A CONTRADICTION is its own choice, decided by the coordinator on the project's delegation
(2026-11-23; label the evidence, do not hide it): the narrative report fails closed and is not written, and the chat
shows the answer followed by a warning that names the contradiction, and keeps the answer out of its history.
"""
from __future__ import annotations

import re

from .truth_envelope import TAG_PROXY, envelope_for_unit, validate, validate_typing_method_claim

#: an HLA allele as the producers write it (HLA-B*57:01), a gene symbol, or an rsID
_NAME = re.compile(r"HLA-[A-Z0-9]+\*\d{2,3}(?::\d{2,3})*|\b[A-Z][A-Z0-9]{2,9}\b|\brs\d{3,}\b")
#: upper-case tokens that are words, not genes
_NOT_A_NAME = frozenset({"HLA", "DNA", "RNA", "SNP", "PGX", "CPIC", "FDA", "ACMG", "AND", "THE", "NOT", "VUS", "LOW"})
_CLAUSE = re.compile(r"(?<=[.;!?])\s+|\n+")


def units_from_results(**results) -> list:
    """Every unit that interprets at least one finding, from the deterministic results the caller holds
    (`tier1_results`, `pgx_result`, `carrier_result`, `hla_result`, `prs_result`, `interactions_result`)."""
    from .candidates import extract_all
    out = []
    for units in extract_all(**results).values():
        out.extend(u for u in units if u.finding_ids)
    return out


def names_of(unit) -> set[str]:
    """The names a sentence would use for this unit's finding: gene symbols, HLA alleles and rsIDs in its ids."""
    text = " ".join([str(getattr(unit, "unit_id", ""))] + [str(f) for f in getattr(unit, "finding_ids", ())])
    return {n for n in _NAME.findall(text) if n not in _NOT_A_NAME}


def check_text(text: str, units: list) -> list[str]:
    """Every contradiction between a clause of `text` and the unit of a finding the clause names."""
    named = [(u, names_of(u)) for u in units]
    problems: list[str] = []
    for clause in (c.strip() for c in _CLAUSE.split(text or "")):
        if not clause:
            continue
        for unit, names in named:
            if not any(re.search(rf"(?<![A-Za-z0-9*:]){re.escape(n)}(?![A-Za-z0-9])", clause) for n in names):
                continue
            fid = unit.finding_ids[0]
            interpretation = {"plain_summary": clause}
            envelope = envelope_for_unit(unit, fid)
            found = validate(envelope, interpretation)
            if envelope.capability != TAG_PROXY:
                found += validate_typing_method_claim(getattr(unit, "capability", ""), interpretation)
            problems += [f"{fid}: {p} (in: {clause[:160]!r})" for p in found]
    return list(dict.fromkeys(problems))


__all__ = ["check_text", "names_of", "units_from_results"]
