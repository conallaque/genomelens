# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""What KIND of genome this run analyzed.

WHY THIS EXISTS. The economics report decides between two labels --
"Synthetic input" and "Personal genomic input" -- from a single boolean. WGS
benchmark runs 02 and 03 were neither: they are an operator-attested public
benchmark genome. Both runs therefore printed "Personal genomic input. Treat
it as health information", which is wrong in a way that matters twice over.
It misdescribes the run, and it would misdescribe it inside an artifact whose
whole purpose is to be shown to other people.

Provenance is an input property. It must be declared, never inferred from a
filename -- a file whose name claimed public status carried a commercial sequencing
provider's header
with no public-cohort identifier anywhere in it, and the only reason its
public status is known at all is that the operator attested to it from an
external listing.

This metadata never touches biological analysis. It selects wording and
governs what may be published.
"""
from __future__ import annotations

from dataclasses import dataclass

PERSONAL = "personal"
PUBLIC_BENCHMARK = "public_benchmark"
SYNTHETIC = "synthetic"
UNKNOWN = "unknown"

KINDS = (PERSONAL, PUBLIC_BENCHMARK, SYNTHETIC, UNKNOWN)


@dataclass(frozen=True)
class InputProvenance:
    kind: str = UNKNOWN
    attested_by: str = ""
    source_note: str = ""

    def __post_init__(self) -> None:
        if self.kind not in KINDS:
            raise ValueError(f"unknown input provenance kind: {self.kind!r}")

    # ── the conservative default matters ────────────────────────────────
    @property
    def treat_as_personal(self) -> bool:
        """UNKNOWN is treated as personal. Downgrading an unlabelled genome
        to "public" is the failure that cannot be walked back."""
        return self.kind in (PERSONAL, UNKNOWN)

    @property
    def publishable(self) -> bool:
        return self.kind in (PUBLIC_BENCHMARK, SYNTHETIC)

    @property
    def label(self) -> str:
        if self.kind == SYNTHETIC:
            return "Synthetic input — no human genome was used."
        if self.kind == PUBLIC_BENCHMARK:
            return "Public benchmark genome — a published research genome, not a personal one."
        if self.kind == PERSONAL:
            return "Personal genomic input."
        return "Input provenance not declared — treated as personal."

    @property
    def note(self) -> str:
        if self.kind == SYNTHETIC:
            return ("Every finding was produced from a purpose-built "
                    "synthetic genome. No personal genomic or health data "
                    "was read to produce it.")
        if self.kind == PUBLIC_BENCHMARK:
            n = ("This run analyzed a genome designated a public benchmark"
                 + (f", attested by {self.attested_by}" if self.attested_by
                    else "") + ". It is still a real human genome: findings "
                 "describe a real person and should be curated, not "
                 "republished wholesale.")
            return n + (f" {self.source_note}" if self.source_note else "")
        if self.kind == PERSONAL:
            return ("Treat this as health information about the person whose "
                    "genome was analyzed.")
        return ("No provenance was declared for this input, so it is handled "
                "as personal health information.")

    def as_dict(self) -> dict:
        return {"kind": self.kind, "attested_by": self.attested_by,
                "source_note": self.source_note,
                "treat_as_personal": self.treat_as_personal,
                "publishable": self.publishable}


# ── the run's declared input ─────────────────────────────────────────────
_CURRENT = InputProvenance()


def record(p: InputProvenance) -> None:
    global _CURRENT
    _CURRENT = p


def current() -> InputProvenance:
    return _CURRENT


def reset() -> None:
    global _CURRENT
    _CURRENT = InputProvenance()


def from_env(env: dict | None = None) -> InputProvenance:
    """Read a declared provenance from the environment.

    Declaration is explicit and opt-in: absent or unrecognized values stay
    UNKNOWN, which is treated as personal.
    """
    import os
    e = env if env is not None else os.environ
    kind = str(e.get("GENOMELENS_INPUT_PROVENANCE", "")).strip().lower()
    if kind not in KINDS or kind == UNKNOWN:
        return InputProvenance()
    return InputProvenance(
        kind=kind,
        attested_by=str(e.get("GENOMELENS_INPUT_ATTESTED_BY", "")).strip(),
        source_note=str(e.get("GENOMELENS_INPUT_SOURCE_NOTE", "")).strip())
