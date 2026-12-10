# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Opaque model-facing work IDs.

WHY THIS EXISTS. Run 02 lost 16 of 358 findings to one failure mode: the model
was asked to echo a canonical finding id and returned it with the trailing
human-readable annotation stripped.

    asked:    small:CHRNA3:rs1051730:rs1051730 (nicotine)
    answered: small:CHRNA3:rs1051730:rs1051730

16 of 16 identity failures were exactly that. A 116B model reproduced the
semantically load-bearing prefix perfectly every time and discarded only the
prose. The defect is the contract, not the model: display text was being used
as a machine identity.

The fix is not fuzzy matching. Fuzzy matching on biological identifiers is how
an interpretation gets attached to the wrong variant, which is far worse than
a failed batch. Instead the model never sees the canonical id at all. It sees
an opaque token, and the mapping back is deterministic.

    canonical finding id  ->  F0001  ->  model  ->  F0001  ->  canonical id

Normalization is limited to case and surrounding whitespace. Nothing about the
biological content of an id participates in matching, so no display change can
move an identity and no two findings can be confused for one another.
"""
from __future__ import annotations

import re

#: `F` + 4+ digits. Deliberately unlike any biological identifier, so a model
#: echoing an rsID or a gene symbol cannot accidentally produce a valid one.
_WORK_ID_RE = re.compile(r"^F(\d{4,})$")

WORK_ID_PREFIX = "F"


class WorkIdError(Exception):
    """Raised when a returned token cannot be mapped. Always fails closed."""


def make_work_id(index: int) -> str:
    return f"{WORK_ID_PREFIX}{index:04d}"


def normalize(token: object) -> str:
    """Case and whitespace only. Never content."""
    return str(token or "").strip().upper()


def is_work_id(token: object) -> bool:
    return bool(_WORK_ID_RE.match(normalize(token)))


class WorkIdMap:
    """Deterministic two-way map between canonical finding ids and work ids.

    Ordering is by the canonical id, so the same batch always produces the
    same assignment regardless of how the findings were collected.
    """

    __slots__ = ("_to_work", "_to_finding")

    def __init__(self, finding_ids):
        ordered = sorted({str(f) for f in finding_ids})
        self._to_work: dict[str, str] = {}
        self._to_finding: dict[str, str] = {}
        for i, fid in enumerate(ordered, start=1):
            wid = make_work_id(i)
            self._to_work[fid] = wid
            self._to_finding[wid] = fid

    def __len__(self) -> int:
        return len(self._to_work)

    @property
    def work_ids(self) -> list[str]:
        return [self._to_work[f] for f in sorted(self._to_work)]

    @property
    def finding_ids(self) -> list[str]:
        return sorted(self._to_work)

    def to_work(self, finding_id: str) -> str:
        try:
            return self._to_work[str(finding_id)]
        except KeyError:
            raise WorkIdError(
                f"no work id for finding {finding_id!r}") from None

    def to_finding(self, token: object) -> str:
        """Map a returned token back. Raises rather than guessing.

        An unknown token is a protocol failure, not a hint. There is
        deliberately no nearest-match, no prefix match and no substring
        search: those are the mechanisms by which an interpretation gets
        attached to the wrong biology.
        """
        norm = normalize(token)
        if not norm:
            raise WorkIdError("empty work id")
        if not _WORK_ID_RE.match(norm):
            raise WorkIdError(
                f"{token!r} is not a work id; expected a token like "
                f"{make_work_id(1)}")
        fid = self._to_finding.get(norm)
        if fid is None:
            raise WorkIdError(
                f"work id {norm} was not issued for this batch "
                f"(issued {len(self._to_finding)})")
        return fid

    def resolve_all(self, tokens) -> tuple[dict[str, str], list[str]]:
        """Map every returned token. Returns (work_id -> finding_id, missing).

        Duplicates raise: two answers for one finding means the model lost
        track of which item it was on, and neither answer can be trusted.
        """
        seen: dict[str, str] = {}
        for t in tokens:
            wid = normalize(t)
            fid = self.to_finding(wid)
            if wid in seen:
                raise WorkIdError(f"work id {wid} answered twice")
            seen[wid] = fid
        missing = [w for w in self.work_ids if w not in seen]
        return seen, missing
