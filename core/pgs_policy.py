# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Per-score PGS handling policy, consulted at runtime.

Status: used by tests only; not on the production path (`validation/production_reachability.json`).

THREE QUESTIONS, THREE ANSWERS. Bundling, runtime use and commercial use
are independent, and an earlier disposition here collapsed them: a score was
marked USER_SUPPLIED_ONLY as though that settled everything. It settles
BUNDLING. That an end user downloaded the weights themselves establishes
nothing about whether this software may operate the model commercially, and
using it as a workaround for a permission requirement would be precisely
that.

WHY PER SCORE. The PGS Catalog publishes no blanket license and defers to
each score's authors. Of the sixteen scores this pipeline names, three carry
a materially different license from the other twelve -- the Khera scores say
in terms that they are free for academic research and that commercial users
should contact the Broad. One global policy would be wrong for one group or
the other.

FAILING CLOSED IS NOT THE SAME AS FAILING. A score withheld for licensing
must never be reported as a score that could not be computed: the first is
a policy state, the second is a statement about the person's genome. The
reason codes here keep them apart.
"""
from __future__ import annotations

import functools
import json
import pathlib
from dataclasses import dataclass

_REGISTRY_PATH = (pathlib.Path(__file__).resolve().parent.parent
                  / "data" / "provenance" / "pgs_licenses.json")

#: Typed refusals. None of these means the genome was inadequate.
LICENSE_DISABLED = "LICENSE_DISABLED"
COMMERCIAL_PERMISSION_REQUIRED = "COMMERCIAL_PERMISSION_REQUIRED"
LICENSE_UNREVIEWED = "LICENSE_UNREVIEWED"
NOT_IN_REGISTRY = "LICENSE_UNREVIEWED_NOT_IN_REGISTRY"


@dataclass(frozen=True)
class PgsDecision:
    """Whether a score may be used, and why not when it may not."""

    pgs_id: str
    allowed: bool
    reason_code: str = ""
    reason: str = ""

    @property
    def is_licensing_refusal(self) -> bool:
        """True for every refusal this module can produce.

        Exists so a renderer can say 'withheld under build policy' instead
        of 'insufficient genomic evidence' without pattern-matching the
        reason string.
        """
        return not self.allowed


@functools.lru_cache(maxsize=1)
def registry() -> dict:
    if not _REGISTRY_PATH.exists():
        return {}
    out = dict(json.loads(_REGISTRY_PATH.read_text()).get("scores", {}))
    for f in sorted(_REGISTRY_PATH.parent.glob("pgs_licenses_*.json")):      # one file per RC8 batch (data/provenance/pgs_licenses_cancers.json)
        out.update(json.loads(f.read_text()).get("scores", {}))
    return out


def decide(pgs_id: str, *, commercial: bool) -> PgsDecision:
    """Policy for one score under one build kind.

    An unregistered score is refused in a commercial build. The default
    answer to "may we operate a model whose terms nobody has read?" is no.
    """
    row = registry().get(pgs_id)
    if row is None:
        if not commercial:
            return PgsDecision(pgs_id, True)
        return PgsDecision(
            pgs_id, False, NOT_IN_REGISTRY,
            f"{pgs_id} has no entry in the PGS license registry, so its "
            "terms have not been read. Commercial builds fail closed.")

    if not commercial:
        # Academic research use is allowed by every score currently
        # registered. This is NOT inferred from the user being an
        # individual -- it is read from the score's own licence text.
        if row.get("academic_research_use") == "allowed":
            return PgsDecision(pgs_id, True)
        return PgsDecision(pgs_id, False, LICENSE_DISABLED,
                           f"{pgs_id}: {row.get('license_text','')[:200]}")

    policy = (row.get("build_policy") or {}).get("commercial", LICENSE_DISABLED)
    if policy == "USER_SUPPLIED_ALLOWED":
        return PgsDecision(pgs_id, True)
    code = row.get("reason_code_commercial") or LICENSE_DISABLED
    contact = row.get("commercial_contact")
    detail = (f" Commercial use requires permission from {contact}."
              if contact else
              " The score's terms defer to its authors and have not been"
              " affirmatively reviewed, which is not the same as permitted.")
    return PgsDecision(
        pgs_id, False, code,
        f"{pgs_id} ({row.get('name')}) is withheld under build policy, not "
        f"for want of genomic evidence.{detail}")


def restricted_ids(*, commercial: bool = True) -> list[str]:
    return sorted(p for p in registry() if not decide(p, commercial=commercial).allowed)


# ── user-supplied weight verification ─────────────────────────────────────

@dataclass(frozen=True)
class WeightCheck:
    ok: bool
    problems: tuple[str, ...] = ()


def verify_weights(pgs_id: str, *, header_id: str | None,
                   variant_count: int | None,
                   tolerance: float = 0.02) -> WeightCheck:
    """Check a user-supplied scoring file is the score it claims to be.

    A FILENAME IS NOT PROVENANCE. Accepting a file because its name matches
    the expected accession would let any content be scored under any
    score's identity, and the result would carry that score's published
    performance claims. The header accession and the variant count are both
    checked against the registry.

    The tolerance exists because harmonized builds legitimately drop a small
    number of variants that do not lift over; it is deliberately tight
    enough that a different score cannot pass.
    """
    row = registry().get(pgs_id)
    problems: list[str] = []
    if row is None:
        return WeightCheck(False, (f"{pgs_id} is not in the license registry",))
    if header_id is not None and header_id != pgs_id:
        problems.append(
            f"header declares {header_id}, file was offered as {pgs_id}")
    expected = row.get("variants_number")
    if variant_count is not None and expected:
        drift = abs(variant_count - expected) / expected
        if drift > tolerance:
            problems.append(
                f"variant count {variant_count:,} differs from the "
                f"registry's {expected:,} by {drift:.1%}, beyond the "
                f"{tolerance:.0%} harmonization tolerance")
    return WeightCheck(not problems, tuple(problems))
