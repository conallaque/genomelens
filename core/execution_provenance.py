# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Where this run actually executed, and on whose machine the data landed.

WHY THIS EXISTS. WGS benchmark run 02 produced a report whose cover read
"Professional-grade local genomic analysis" and whose privacy section read
"All analysis runs entirely on your local machine", while interpretation was
performed by `gpt-oss:120b-cloud` -- a remote endpoint that received derived
clinical findings for every interpreted variant.

Both statements were false for that run, and neither was a rendering bug: the
report had no way to know. Execution mode was never carried as data, so the
privacy claim was a constant in a template rather than a fact about the run.

A local-first product cannot get this wrong. The claim is the differentiator.
"""
from __future__ import annotations

from dataclasses import dataclass

FULLY_LOCAL = "fully_local"
LOCAL_WITH_CLOUD_INTERPRETATION = "local_processing_cloud_interpretation"
DETERMINISTIC_ONLY = "deterministic_only"

#: Substrings that mark an Ollama model name as a remote endpoint.
_CLOUD_MARKERS = ("-cloud", ":cloud", "cloud/")


def model_is_cloud(model: str | None) -> bool:
    m = str(model or "").lower()
    return any(mark in m for mark in _CLOUD_MARKERS)


@dataclass(frozen=True)
class ExecutionProvenance:
    mode: str
    model: str | None = None
    interpretation_used: bool = False

    @property
    def fully_local(self) -> bool:
        return self.mode in (FULLY_LOCAL, DETERMINISTIC_ONLY)

    @property
    def cover_tagline(self) -> str:
        if self.mode == LOCAL_WITH_CLOUD_INTERPRETATION:
            return ("Local genomic processing · cloud-model interpretation "
                    f"({self.model})")
        if self.mode == DETERMINISTIC_ONLY:
            return "Fully local genomic analysis · no model interpretation"
        return "Fully local, private genomic analysis"

    @property
    def privacy_statement(self) -> str:
        if self.mode == LOCAL_WITH_CLOUD_INTERPRETATION:
            return (
                "<strong>Privacy — this run was NOT fully local.</strong> "
                "Genomic processing ran on this machine, but interpretation "
                f"used <code>{self.model}</code>, a remote model endpoint. "
                "Derived clinical findings for interpreted variants were sent "
                "to that service. Your raw genome file was not uploaded. "
                "For a fully local run, use a locally installed model.")
        if self.mode == DETERMINISTIC_ONLY:
            return ("<strong>Privacy:</strong> all analysis ran entirely on "
                    "your local machine. No model interpretation was "
                    "performed, so nothing left this computer.")
        return ("<strong>Privacy:</strong> all analysis ran entirely on your "
                "local machine, including model interpretation. No genomic "
                "data or derived finding left this computer.")

    def as_dict(self) -> dict:
        return {"mode": self.mode, "model": self.model,
                "interpretation_used": self.interpretation_used,
                "fully_local": self.fully_local}


def detect(model: str | None, *, interpretation_used: bool
           ) -> ExecutionProvenance:
    """Derive execution mode from what the run actually did.

    Conservative: anything that looks like a remote endpoint is treated as
    remote. A wrong "fully local" claim is far more damaging than a wrong
    "cloud" one.
    """
    if not interpretation_used:
        return ExecutionProvenance(DETERMINISTIC_ONLY, model, False)
    if model_is_cloud(model):
        return ExecutionProvenance(LOCAL_WITH_CLOUD_INTERPRETATION, model, True)
    return ExecutionProvenance(FULLY_LOCAL, model, True)


# ── the run's recorded mode ───────────────────────────────────────────────
# Set once by the pipeline, read by renderers. A module-level record rather
# than a threaded parameter because the privacy claim appears in many
# templates and every one of them must agree; threading it would guarantee
# that one site got missed, which is exactly how Run 02 shipped a false
# local-only claim.
_CURRENT: ExecutionProvenance | None = None


def record(prov: ExecutionProvenance) -> None:
    global _CURRENT
    _CURRENT = prov


def current_provenance() -> ExecutionProvenance | None:
    return _CURRENT


def reset() -> None:
    """For tests -- an unset provenance must never imply "local"."""
    global _CURRENT
    _CURRENT = None
