# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Typed reason codes for why an analysis produced nothing.

Status: used by tests only; not on the production path (`validation/production_reachability.json`).

WHY CODES AND NOT SENTENCES. Prose reasons are already specific throughout
this codebase and they stay -- a reader needs the sentence. What a sentence
cannot do is let a caller GROUP failures: "how much of this report is blocked
on coverage versus on license versus on a missing capability?" is answered by
counting codes, and answering it by matching English silently misclassifies
every phrasing the matcher has not seen.

WHAT MUST NOT GO IN A REASON. No genomic content. A code and a locus
identifier are diagnostics; a genotype, an allele string or a coordinate
range is personal data, and a log is the wrong place for it. `redacted`
enforces that on the way out rather than trusting each call site.
"""
from __future__ import annotations

import re
from enum import Enum


class ReasonCode(Enum):
    """Why a result is absent. Not a severity ordering."""

    MISSING_LOCUS = "MISSING_LOCUS"
    """The position was never examined by this assay."""

    UNCALLABLE = "UNCALLABLE"
    """Examined and the caller could not decide."""

    LOW_COVERAGE = "LOW_COVERAGE"
    """Examined with too little read support to decide."""

    NORMALIZATION_FAILED = "NORMALIZATION_FAILED"
    """The record could not be reduced to a canonical representation, so it
    cannot be compared to anything."""

    CONFLICTING_EVIDENCE = "CONFLICTING_EVIDENCE"
    """Two sources disagree and neither was silently preferred."""

    SPECIALIZED_CALLER_REQUIRED = "SPECIALIZED_CALLER_REQUIRED"
    """The variant class needs a caller this pipeline does not run. Not a
    coverage problem and not fixable by more reads."""

    POLICY_BLOCKED = "POLICY_BLOCKED"
    """A deliberate refusal -- reproductive outcomes left unpriced, an
    asymptomatic incidental with no pathway."""

    LICENSE_DISABLED = "LICENSE_DISABLED"
    """A data asset this build may not use."""

    ECONOMIC_EVIDENCE_GAP = "ECONOMIC_EVIDENCE_GAP"
    """A named economic parameter is unsourced."""

    MODEL_GAP = "MODEL_GAP"
    """Parameters exist; no defensible model connects them to a value."""

    NO_GENOTYPE_DATA = "NO_GENOTYPE_DATA"
    MISSING_DATASET = "MISSING_DATASET"

    @property
    def is_data_quality(self) -> bool:
        """Whether more or better sequencing would change the answer.

        The three that would are worth separating from the rest: everything
        else is a capability, policy, license or evidence limit that no
        amount of additional read depth touches.
        """
        return self in (ReasonCode.MISSING_LOCUS, ReasonCode.UNCALLABLE,
                        ReasonCode.LOW_COVERAGE)


#: Patterns that must never appear in a diagnostic message.
_GENOTYPE_LIKE = re.compile(
    r"\b(?:[ACGT]{2,}/[ACGT]{2,}|[ACGT]{6,})\b")


def redacted(message: str) -> str:
    """Strip anything genotype-shaped from a diagnostic message.

    Applied centrally because a rule enforced at each call site is a rule
    that holds until someone adds a call site. An rsID or a gene symbol is
    an identifier and stays; an allele string is content and goes.
    """
    return _GENOTYPE_LIKE.sub("[redacted]", message or "")
